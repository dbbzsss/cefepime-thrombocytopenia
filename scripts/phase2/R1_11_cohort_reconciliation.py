from __future__ import annotations

from public_config import *  # portable path configuration

"""Aggregate-only audit of 24h landmark exposure and the Phase 1 R1-03 cohort."""

import hashlib
import json
import logging
from pathlib import Path

import numpy as np
import pandas as pd

from phase2_common import ADM_PATH, S4_PATH, STEP1, PHASE1, RES, GROUPS, safe_count

OUT = PHASE2_OUTPUT
LANDMARK = 24.0
ENDPOINTS = {
    "broad_any_lt100": ("any_lt100_time_hours", "any_lt100_status"),
    "strict_late": ("strict_late_time_hours", "strict_late_status"),
    "severe_lt50": ("severe_time_hours", "severe_status"),
}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def main() -> None:
    (OUT / "logs").mkdir(parents=True, exist_ok=True)
    logging.basicConfig(filename=OUT / "logs" / "R1_11_COHORT_RECONCILIATION.log", level=logging.INFO, encoding="utf-8", force=True,
                        format="%(asctime)s %(levelname)s %(message)s")
    s4 = pd.read_parquet(S4_PATH).reset_index(drop=True)
    if len(s4) != 10257 or s4.subject_id.duplicated().any():
        raise RuntimeError("Step4B source population changed or repeated subject rows")
    admin = pd.read_parquet(ADM_PATH)
    admin = admin.loc[admin.study_drug.isin(GROUPS), ["subject_id", "hadm_id", "study_drug", "charttime"]].copy()
    admin["charttime"] = pd.to_datetime(admin.charttime, errors="coerce")
    keys = s4[["subject_id", "hadm_id", "index_time", "index_drug"]].copy()
    keys["index_time"] = pd.to_datetime(keys.index_time, errors="coerce")
    joined = keys.merge(admin, on=["subject_id", "hadm_id"], how="left", validate="one_to_many")
    joined["hours"] = (joined.charttime - joined.index_time).dt.total_seconds() / 3600.0
    within = joined.hours.ge(0) & joined.hours.le(LANDMARK)
    same = within & joined.study_drug.eq(joined.index_drug)
    other = within & joined.study_drug.ne(joined.index_drug)
    # Aggregate by row position before the subject key is discarded.
    joined["same_admin"] = same.astype(int)
    joined["other_admin"] = other.astype(int)
    counts = joined.groupby(["subject_id", "hadm_id", "index_drug"], as_index=False).agg(
        same_admin_n=("same_admin", "sum"), other_admin_n=("other_admin", "sum"))
    s4 = s4.merge(counts, on=["subject_id", "hadm_id", "index_drug"], how="left", validate="one_to_one")
    s4[["same_admin_n", "other_admin_n"]] = s4[["same_admin_n", "other_admin_n"]].fillna(0).astype(int)
    death = pd.to_numeric(s4.death_hours, errors="coerce")
    discharge = pd.to_numeric(s4.discharge_hours, errors="coerce")
    alive_inpatient_24 = ~(death.le(LANDMARK).fillna(False) | discharge.le(LANDMARK).fillna(False))
    med_rows: list[dict] = []
    reconcile_rows: list[dict] = []
    prev_flow = pd.read_csv(PHASE1 / "results" / "R1_03_COHORT_FLOW.csv", low_memory=False)
    prev_persist = prev_flow.loc[prev_flow.stage.str.contains("meeting >=2 administrations and span >=24h", na=False)].copy()
    prev_map = {str(r.group): int(r.n) for _, r in prev_persist.iterrows()}

    for group in GROUPS:
        arm = s4.loc[s4.index_drug.eq(group)].copy()
        med_rows.append({"group": group, "metric": "Step4B cohort", "n": safe_count(len(arm)), "window": "index to 24h inclusive"})
        med_rows.append({"group": group, "metric": "death by 24h", "n": safe_count(int(death.loc[arm.index].le(24).sum())), "window": "index to 24h inclusive"})
        med_rows.append({"group": group, "metric": "hospital discharge by 24h", "n": safe_count(int(discharge.loc[arm.index].le(24).sum())), "window": "index to 24h inclusive"})
        med_rows.append({"group": group, "metric": "at least one same study-drug administration", "n": safe_count(int(arm.same_admin_n.ge(1).sum())), "window": "index to 24h inclusive"})
        med_rows.append({"group": group, "metric": "at least two same study-drug administrations", "n": safe_count(int(arm.same_admin_n.ge(2).sum())), "window": "index to 24h inclusive"})
        med_rows.append({"group": group, "metric": "any other study-drug administration (switch/crossover proxy)", "n": safe_count(int(arm.other_admin_n.gt(0).sum())), "window": "index to 24h inclusive"})
        med_rows.append({"group": group, "metric": "no same-drug repeat administration by landmark", "n": safe_count(int(arm.same_admin_n.lt(2).sum())), "window": "index to 24h inclusive"})
        med_rows.append({"group": group, "metric": "no platelet test during first 24h", "n": safe_count(int(pd.to_numeric(arm.platelet_test_n_0_24h, errors="coerce").fillna(0).eq(0).sum())), "window": "index to 24h inclusive"})
        med_rows.append({"group": group, "metric": "at least one platelet test during first 24h", "n": safe_count(int(pd.to_numeric(arm.platelet_test_n_0_24h, errors="coerce").fillna(0).gt(0).sum())), "window": "index to 24h inclusive"})
        med_rows.append({"group": group, "metric": "explicit drug stop order", "n": "not available", "window": "source does not contain stop-order/course-end field"})
        phase1_n = prev_map.get(group, None)
        reconcile_rows.append({"group": group, "phase1_R1_03_definition": ">=2 administrations with observed span >=24h", "phase1_R1_03_n": safe_count(phase1_n) if phase1_n is not None else "not found",
                              "phase2_pre24_repeat_switch_rule": ">=2 assigned-drug administrations by 24h; no other study-drug administration through 24h",
                              "note": "Definitions differ. Phase 1 persistence uses post-index future dosing over a >=24h span; Phase 2 Strategy B eligibility uses only records at/before the landmark."})
        for phen, (tc, sc) in ENDPOINTS.items():
            status = pd.to_numeric(arm[sc], errors="coerce").fillna(0).astype(int)
            times = pd.to_numeric(arm[tc], errors="coerce")
            early = (status.eq(2) & times.le(24)) if phen == "strict_late" else (status.eq(1) & times.le(24))
            risk = alive_inpatient_24.loc[arm.index] & ~early
            b = risk & arm.strategy_B_persistent_by24.eq(1) if "strategy_B_persistent_by24" in arm else risk & arm.same_admin_n.ge(2) & arm.other_admin_n.eq(0)
            reconcile_rows.append({"group": group, "phase1_R1_03_definition": ">=2 administrations with observed span >=24h", "phase1_R1_03_n": safe_count(phase1_n) if phase1_n is not None else "not found",
                                  "phase2_endpoint": phen, "phase2_alive_inpatient_event_free_n": safe_count(int(risk.sum())),
                                  "phase2_strategy_B_landmark_n": safe_count(int(b.sum())),
                                  "phase2_24h_death_n": safe_count(int(death.loc[arm.index].le(24).sum())),
                                  "phase2_24h_discharge_n": safe_count(int(discharge.loc[arm.index].le(24).sum())),
                                  "phase2_endpoint_event_or_early_strict_by24_n": safe_count(int(early.sum())),
                                  "note": "Endpoint-specific landmark risk set; missing early platelet measurement is not interpreted as no early event."})

    med = pd.DataFrame(med_rows)
    reconciliation = pd.DataFrame(reconcile_rows)
    med.to_csv(RES / "R1_11_MEDICATION_EARLY_FOLLOWUP_AUDIT.csv", index=False, encoding="utf-8-sig")
    reconciliation.to_csv(RES / "R1_11_R1_03_PERSISTENCE_RECONCILIATION.csv", index=False, encoding="utf-8-sig")
    inputs = [S4_PATH, ADM_PATH, STEP1 / "05_FOUR_DRUG_FIRST_INITIATOR_MASTER.parquet", STEP1 / "build_four_drug_tte_step1.py",
              PHASE1 / "results" / "R1_03_COHORT_FLOW.csv", PHASE1 / "results" / "R1_03_COHORT_RISK_CONTRASTS.csv",
              PHASE1 / "results" / "R1_03_QA.json"]
    pd.DataFrame([{"analysis": "R1-11", "path": str(p), "bytes": p.stat().st_size, "sha256": sha256(p), "role": "frozen_input_or_phase1_reference"}
                  for p in inputs]).to_csv(RES / "R1_11_RECONCILIATION_INPUTS.csv", index=False, encoding="utf-8-sig")
    flow_path = RES / "R1_11_LANDMARK_FLOW.csv"
    if flow_path.is_file():
        flow = pd.read_csv(flow_path, low_memory=False)
        appendix = []
        for r in med_rows:
            appendix.append({"strategy": "all", "phenotype": "all", "group": r["group"], "flow_stage": f"24h_audit: {r['metric']}", "n": r["n"]})
        flow = pd.concat([flow, pd.DataFrame(appendix)], ignore_index=True, sort=False)
        flow.to_csv(flow_path, index=False, encoding="utf-8-sig")
    qa = {"Step4B_n": len(s4), "unique_subject_rows": bool(not s4.subject_id.duplicated().any()),
          "phase1_R1_03_persistence_group_n": {g: prev_map.get(g) for g in GROUPS},
          "phase2_repeat_and_switch_counts_written": True,
          "drug_stop_order_identifiable": False,
          "drug_stop_limitation": "administration records do not identify a prescribing stop order or course discontinuation",
          "no_patient_level_output": True,
          "input_hashes_recorded": True}
    (RES / "R1_11_RECONCILIATION_QA.json").write_text(json.dumps(qa, ensure_ascii=False, indent=2), encoding="utf-8")
    (RES / "R1_11_RECONCILIATION_QA.md").write_text("# R1-11 cohort reconciliation QA\n\n" + "\n".join(f"- {k}: `{v}`" for k, v in qa.items()) + "\n", encoding="utf-8")
    methods_path = RES / "R1_11_METHODS.md"
    if methods_path.is_file():
        methods = methods_path.read_text(encoding="utf-8")
        methods = methods.replace(
            "Stop, repeat-dose, and crossover counts are reported from confirmed strict-IV administrations.",
            "Repeat-dose and other-study-drug administration (switch/crossover proxy) counts are reported from confirmed strict-IV administrations. Explicit medication stop orders or course-end times are not available; absence of a repeat administration is not interpreted as a documented discontinuation."
        )
        if "Explicit medication stop orders or course-end times are not available" not in methods:
            methods += "\n\n## Medication stop and persistence reconciliation\n\n" + "Repeat-dose and other-study-drug administration (switch/crossover proxy) counts are tabulated in `R1_11_MEDICATION_EARLY_FOLLOWUP_AUDIT.csv`. The Phase 1 R1-03 persistence cohort required at least two administrations spanning at least 24 hours; Phase 2 Strategy B requires at least two assigned-drug administrations by 24 hours and no other study-drug administration through 24 hours. These definitions and their denominators are not interchangeable. Explicit medication stop orders or course-end times are not available; absence of a repeat administration is not interpreted as a documented discontinuation.\n"
        methods_path.write_text(methods, encoding="utf-8")
    print(json.dumps({"analysis": "R1-11 cohort reconciliation", "med_rows": len(med), "reconciliation_rows": len(reconciliation), "stop_order_identifiable": False}, ensure_ascii=False))
    logging.info("completed R1-11 cohort reconciliation med_rows=%d reconciliation_rows=%d step4b_n=%d stop_order_identifiable=false",
                 len(med), len(reconciliation), len(s4))


if __name__ == "__main__":
    main()
