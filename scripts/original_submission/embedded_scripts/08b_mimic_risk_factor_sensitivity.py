from __future__ import annotations

# Supplementary-code presentation copy.
# Source script: analyze_cefepime_formal_risk_factors_v3.py; SHA256: 5D4C69CEFD71091E0E6A1703E3C3C2FB45F3D688057DD1EBA82C7BCADC187BCA.
# Manuscript scope: MIMIC-IV V3 risk-factor dataset, main model, diagnostics, and prespecified sensitivities.
# Only local absolute path literals were replaced with generic placeholders.

import json
import math
import shutil
from pathlib import Path

import numpy as np
import pandas as pd
import patsy
import scipy.stats as st
import statsmodels.api as sm
from statsmodels.stats.outliers_influence import variance_inflation_factor


INPUT = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_CEFEPIME_FORMAL_RISK_FACTOR_ANALYSIS_V2_20260808_2130/formal_analysis_dataset_V2.csv")
OUTPUT = Path(r"/path/to/derived-data/MIMIC-IV/MIMIC_CEFEPIME_FORMAL_RISK_FACTOR_ANALYSIS_V3_FINAL_20260808_2240")

TERMS = [
    "age_per10", "male", "baseline_platelet_per50", "log2_creatinine", "RRT_before_or_at_index",
    "chronic_liver_disease", "solid_malignancy", "hematologic_malignancy", "ICU_status_at_index",
    "vasopressor_use_prior24h", "mechanical_ventilation_prior24h", "wbc_per5", "RBC_transfusion_preindex24h",
    "vancomycin_minus24_plus24h", "heparin_or_lmwh_minus24_plus24h", "linezolid_minus24_plus24h",
]
S8_TERMS = [term for term in TERMS if term not in {"age_per10", "male", "log2_creatinine"}] + ["egfr_per10"]
V2_TERMS = [
    "age_per10", "male", "baseline_platelet_per50", "log2_creatinine", "RRT_before_or_at_index",
    "chronic_liver_disease", "malignancy", "vasopressor_use_prior24h", "mechanical_ventilation_prior24h",
    "wbc_per5", "RBC_transfusion_preindex24h", "vancomycin_minus24_plus24h",
    "heparin_or_lmwh_minus24_plus24h", "linezolid_minus24_plus24h",
]
LABELS = {
    "age_per10":"Age (per 10 years)", "male":"Male sex", "baseline_platelet_per50":"Baseline platelet count (per 50 x10^9/L)",
    "log2_creatinine":"Creatinine (per doubling)", "RRT_before_or_at_index":"RRT before or at index", "chronic_liver_disease":"Chronic liver disease",
    "solid_malignancy":"Solid malignancy", "hematologic_malignancy":"Hematologic malignancy", "ICU_status_at_index":"ICU status at cefepime initiation",
    "vasopressor_use_prior24h":"Vasopressor use in prior 24 h", "mechanical_ventilation_prior24h":"Mechanical ventilation in prior 24 h",
    "wbc_per5":"WBC (per 5 x10^9/L)", "RBC_transfusion_preindex24h":"RBC transfusion in prior 24 h",
    "vancomycin_minus24_plus24h":"Vancomycin exposure (-24 to +24 h)", "heparin_or_lmwh_minus24_plus24h":"Heparin or LMWH exposure (-24 to +24 h)",
    "linezolid_minus24_plus24h":"Linezolid exposure (-24 to +24 h)", "egfr_per10":"eGFR (per 10 mL/min/1.73m2)",
}


def fit(frame: pd.DataFrame, outcome: str, terms: list[str], analysis: str) -> tuple[sm.GLM, pd.DataFrame, pd.DataFrame]:
    used=frame[[outcome]+terms].dropna().copy(); design=sm.add_constant(used[terms],has_constant='add').astype(float)
    model=sm.GLM(used[outcome].astype(float),design,family=sm.families.Binomial()).fit(); ci=model.conf_int(); rows=[]
    for term in terms:
        rows.append({"analysis":analysis,"variable":term,"display_name":LABELS.get(term,term),"OR":np.exp(model.params[term]),"CI_lower":np.exp(ci.loc[term,0]),"CI_upper":np.exp(ci.loc[term,1]),"P":model.pvalues[term],"N_used":len(used),"event_n":int(used[outcome].sum()),"missing_n":len(frame)-len(used)})
    result=pd.DataFrame(rows); result["OR_95CI"]=result.apply(lambda r:f"{r.OR:.2f} ({r.CI_lower:.2f}-{r.CI_upper:.2f})",axis=1); result["P_display"]=result.P.map(lambda x:"<0.001" if x<.001 else f"{x:.3f}")
    return model,result,used


def table1(data: pd.DataFrame) -> pd.DataFrame:
    risk=data.loc[data.primary_analysis_flag_v2.eq(1)].copy(); event=risk.loc[risk.incident_platelet_lt100_after24h_flag.eq(1)]; nonevent=risk.loc[risk.incident_platelet_lt100_after24h_flag.eq(0)]
    continuous=["age","baseline_platelet","creatinine","wbc","charlson_comorbidity_index"]
    categorical=["male","race_group","ICU_status_at_index","emergency_admission_flag","chronic_kidney_disease","chronic_liver_disease","heart_failure","diabetes","solid_malignancy","hematologic_malignancy","chronic_pulmonary_disease","RRT_before_or_at_index","vasopressor_use_prior24h","mechanical_ventilation_prior24h","RBC_transfusion_preindex24h","vancomycin_minus24_plus24h","heparin_or_lmwh_minus24_plus24h","linezolid_minus24_plus24h"]
    rows=[]
    for variable in continuous:
        allv=pd.to_numeric(risk[variable],errors='coerce'); a=pd.to_numeric(event[variable],errors='coerce').dropna(); b=pd.to_numeric(nonevent[variable],errors='coerce').dropna(); pooled=np.sqrt((a.var()+b.var())/2); smd=(a.mean()-b.mean())/pooled if pooled else np.nan
        fmt=lambda x:f"{x.median():.1f} [{x.quantile(.25):.1f}, {x.quantile(.75):.1f}]" if len(x) else ""
        rows.append({"section":"Continuous","variable":variable,"level":"","overall":fmt(allv.dropna()),"event":fmt(a),"non_event":fmt(b),"missing_n":int(allv.isna().sum()),"SMD":smd,"P":st.mannwhitneyu(a,b).pvalue})
    for variable in categorical:
        levels=sorted(risk[variable].dropna().unique(),key=str); ct=pd.crosstab(risk[variable],risk.incident_platelet_lt100_after24h_flag); p=st.chi2_contingency(ct,correction=False).pvalue if ct.shape[0]>1 else np.nan
        for i,level in enumerate(levels):
            pa=(event[variable]==level).mean(); pb=(nonevent[variable]==level).mean(); pooled=np.sqrt((pa*(1-pa)+pb*(1-pb))/2); smd=(pa-pb)/pooled if pooled else 0
            fmt=lambda x:f"{int((x[variable]==level).sum())} ({100*(x[variable]==level).mean():.1f}%)"
            rows.append({"section":"Categorical","variable":variable,"level":level,"overall":fmt(risk),"event":fmt(event),"non_event":fmt(nonevent),"missing_n":int(risk[variable].isna().sum()),"SMD":smd,"P":p if i==0 else np.nan})
    return pd.DataFrame(rows)


def main() -> None:
    OUTPUT.mkdir(parents=True,exist_ok=True)
    data=pd.read_csv(INPUT)
    if len(data)!=6125 or data.subject_id.nunique()!=6125: raise AssertionError("V2 fixed cohort changed")
    data["solid_malignancy"]=(data.malignancy.eq(1)&data.hematologic_malignancy.eq(0)).astype(int)
    if int((data.solid_malignancy.eq(1)&data.hematologic_malignancy.eq(1)).sum())!=0: raise AssertionError("Malignancy split is not mutually exclusive")
    if (int(data.primary_analysis_flag_v2.sum()),int(data.incident_platelet_lt100_after24h_flag.loc[data.primary_analysis_flag_v2.eq(1)].sum()))!=(5970,252): raise AssertionError("V3 risk set changed")
    data.to_csv(OUTPUT/"formal_analysis_dataset_V3.csv",index=False,encoding='utf-8-sig'); data.to_parquet(OUTPUT/"formal_analysis_dataset_V3.parquet",index=False)
    risk=data.loc[data.primary_analysis_flag_v2.eq(1)].copy(); model,primary,used=fit(risk,"incident_platelet_lt100_after24h_flag",TERMS,"Primary V3: platelet <100 after 24h")
    primary.to_csv(OUTPUT/"Table_3_multivariable_risk_factors_V3.csv",index=False,encoding='utf-8-sig')
    table1(data).to_csv(OUTPUT/"Table_1_baseline_characteristics_V3.csv",index=False,encoding='utf-8-sig')
    uni=[]
    for term in TERMS:
        _,result,_=fit(risk,"incident_platelet_lt100_after24h_flag",[term],"Univariable V3"); uni.append(result)
    pd.concat(uni,ignore_index=True).to_csv(OUTPUT/"Table_2_univariable_analysis_V3.csv",index=False,encoding='utf-8-sig')

    specs=[
      ("S1 Exclude unclassified antineoplastic","incident_platelet_lt100_after24h_flag",data.primary_analysis_flag_v2.eq(1)&data.unclassified_antineoplastic_flag.eq(0),TERMS),
      ("S2 Platelet <100 after 48h","lt100_event_after48h",data.lt100_eligible_after48h.eq(1),TERMS),
      ("S3 Platelet <100 AND decline >=50%","strict_event_after24h",data.strict_eligible_after24h.eq(1),TERMS),
      ("S4 Decline >=50%","decline50_event_after24h",data.decline50_eligible_after24h.eq(1),TERMS),
      ("S5 Original template composite","template_event_after24h",data.template_eligible_after24h.eq(1),TERMS),
      ("S6 Exclude major bleeding/massive transfusion","incident_platelet_lt100_after24h_flag",data.primary_analysis_flag_v2.eq(1)&data.major_bleeding_or_massive_transfusion_flag.eq(0),TERMS),
      ("S7 Censor at platelet transfusion after +6h","lt100_censor_transfusion_event",data.lt100_censor_transfusion_eligible.eq(1),TERMS),
      ("S8 eGFR renal-function model","incident_platelet_lt100_after24h_flag",data.primary_analysis_flag_v2.eq(1),S8_TERMS),
    ]
    sensitivity=[]
    for name,outcome,mask,terms in specs:
        _,result,_=fit(data.loc[mask].copy(),outcome,terms,name); sensitivity.append(result)
    sensitivity=pd.concat(sensitivity,ignore_index=True); sensitivity.to_csv(OUTPUT/"Table_S1_sensitivity_analyses_V3.csv",index=False,encoding='utf-8-sig')

    focus=["ICU_status_at_index","hematologic_malignancy","solid_malignancy","chronic_liver_disease","log2_creatinine","vasopressor_use_prior24h","wbc_per5","age_per10","RBC_transfusion_preindex24h"]
    stability=[]
    for term in focus:
        prow=primary.loc[primary.variable.eq(term)].iloc[0]; subset=sensitivity.loc[sensitivity.variable.eq(term)&~sensitivity.analysis.str.startswith('S8')]
        stability.append({"variable":term,"display_name":LABELS[term],"primary_OR":prow.OR,"primary_CI_lower":prow.CI_lower,"primary_CI_upper":prow.CI_upper,"primary_P":prow.P,"sensitivity_OR_min":subset.OR.min(),"sensitivity_OR_max":subset.OR.max(),"direction_consistent":bool(subset.OR.gt(1).all() or subset.OR.lt(1).all()),"significant_n":int(subset.P.lt(.05).sum()),"sensitivity_n":subset.analysis.nunique()})
    stability=pd.DataFrame(stability); stability.to_csv(OUTPUT/"V3_FACTOR_STABILITY_ACROSS_OUTCOMES.csv",index=False,encoding='utf-8-sig')

    spline_rows=[]
    for term in ["age_per10","log2_creatinine","wbc_per5"]:
        base=[x for x in TERMS if x!=term]; subset=risk[["incident_platelet_lt100_after24h_flag"]+base+[term]].dropna().reset_index(drop=True)
        linear=sm.GLM(subset.iloc[:,0],sm.add_constant(subset[base+[term]],has_constant='add'),family=sm.families.Binomial()).fit(); spline=patsy.dmatrix("cr(x,df=4)-1",{"x":subset[term]},return_type='dataframe'); design=sm.add_constant(pd.concat([subset[base],spline],axis=1),has_constant='add'); nonlinear=sm.GLM(subset.iloc[:,0],design,family=sm.families.Binomial()).fit(); lr=2*(nonlinear.llf-linear.llf); df=nonlinear.df_model-linear.df_model
        spline_rows.append({"variable":term,"N":len(subset),"event_n":int(subset.iloc[:,0].sum()),"linear_AIC":linear.aic,"spline_AIC":nonlinear.aic,"LR":lr,"df":df,"P_nonlinearity":st.chi2.sf(lr,df)})
    pd.DataFrame(spline_rows).to_csv(OUTPUT/"V3_SPLINE_FUNCTIONAL_FORM_CHECKS.csv",index=False,encoding='utf-8-sig')

    design=sm.add_constant(used[TERMS],has_constant='add'); diagnostics=[{"diagnostic":"N","value":len(used)},{"diagnostic":"events","value":int(used.incident_platelet_lt100_after24h_flag.sum())},{"diagnostic":"AIC","value":model.aic},{"diagnostic":"McFadden pseudo-R2","value":1-model.llf/model.llnull}]
    for i,term in enumerate(TERMS,1): diagnostics.append({"diagnostic":f"VIF:{term}","value":variance_inflation_factor(design.values,i)})
    pd.DataFrame(diagnostics).to_csv(OUTPUT/"V3_MODEL_DIAGNOSTICS.csv",index=False,encoding='utf-8-sig')

    v2_model,v2,v2_used=fit(risk,"incident_platelet_lt100_after24h_flag",V2_TERMS,"Re-fitted V2 specification")
    rows=[{"metric":"AIC","V2":v2_model.aic,"V3":model.aic},{"metric":"N","V2":len(v2_used),"V3":len(used)},{"metric":"event_n","V2":int(v2_used.incident_platelet_lt100_after24h_flag.sum()),"V3":int(used.incident_platelet_lt100_after24h_flag.sum())}]
    mappings=[("age","age_per10","age_per10"),("baseline_platelet","baseline_platelet_per50","baseline_platelet_per50"),("creatinine","log2_creatinine","log2_creatinine"),("chronic_liver_disease","chronic_liver_disease","chronic_liver_disease"),("malignancy","malignancy","solid_malignancy"),("hematologic_malignancy",None,"hematologic_malignancy"),("ICU_status_at_index",None,"ICU_status_at_index"),("vasopressor","vasopressor_use_prior24h","vasopressor_use_prior24h"),("WBC","wbc_per5","wbc_per5"),("RBC_transfusion","RBC_transfusion_preindex24h","RBC_transfusion_preindex24h")]
    for label,v2term,v3term in mappings:
        a=v2.loc[v2.variable.eq(v2term)].iloc[0] if v2term else None; b=primary.loc[primary.variable.eq(v3term)].iloc[0]
        rows.append({"metric":label,"V2_OR":a.OR if a is not None else np.nan,"V3_OR":b.OR,"V2_P":a.P if a is not None else np.nan,"V3_P":b.P,"OR_relative_change_pct":100*(b.OR/a.OR-1) if a is not None else np.nan,"note":"V2 total malignancy compared with V3 solid malignancy" if label=='malignancy' else "New V3 term" if a is None else "Same clinical term"})
    comparison=pd.DataFrame(rows); comparison["AIC_improved"] = np.where(comparison.metric.eq('AIC'),comparison.V3<comparison.V2,np.nan); comparison.to_csv(OUTPUT/"V2_VS_V3_MODEL_COMPARISON.csv",index=False,encoding='utf-8-sig')

    stable=stability.loc[stability.primary_CI_lower.gt(1)|stability.primary_CI_upper.lt(1)].loc[lambda x:x.direction_consistent]
    summary=f"""# Formal Risk Factor Analysis V3 Final Summary

- Input was exclusively `formal_analysis_dataset_V2.csv`; no raw MIMIC table or exposure-cleaning source was read.
- Fixed cohort: 6,125; primary risk set: 5,970; events: 252. Complete-case model: {len(used)}/{int(used.incident_platelet_lt100_after24h_flag.sum())}.
- V3 AIC: {model.aic:.2f}; re-fitted V2-specification AIC: {v2_model.aic:.2f}.
- Maximum VIF: {max(x['value'] for x in diagnostics if x['diagnostic'].startswith('VIF:')):.2f}; ICU status, vasopressor use, and ventilation were retained together.

## Stable Candidate Associations

{stable.to_markdown(index=False)}

## Interpretation Rules

- Baseline platelet count remains an adjustment variable and is not interpreted as protection from cefepime toxicity.
- If age spline nonlinearity remains present, interpretation is limited to a nonlinear association with lower observed risk at older ranges, not a simple protective effect.
- RBC transfusion is excluded from the stable-factor narrative if direction or significance varies across outcomes.
- Vancomycin, heparin/LMWH, and linezolid are concomitant medication exposures; none is a cefepime-specific toxicity factor.
"""
    (OUTPUT/"FORMAL_RISK_FACTOR_ANALYSIS_V3_FINAL_SUMMARY.md").write_text(summary,encoding='utf-8')
    methods=f"""# Audit Methods — V3 Final Model Refit

The sole input was `{INPUT}`. No MIMIC-IV raw table, cefepime administration source, or cohort construction file was read. The fixed 6,125-patient cohort and V2 outcomes were preserved. `solid_malignancy` was computed as `malignancy == 1 AND hematologic_malignancy == 0`; total malignancy was excluded from all V3 models.

The primary model used exactly: {', '.join(TERMS)}. No variable selection was performed. The same specification was used in S1-S7. S8 replaced age, sex, and log2 creatinine with eGFR while retaining ICU status and both malignancy subtypes. VIF was calculated for all primary terms. Age, log2 creatinine, and WBC retained V2 scaling and restricted cubic spline functional-form checks.
"""
    (OUTPUT/"AUDIT_METHODS_FORMAL_RISK_FACTOR_ANALYSIS_V3.md").write_text(methods,encoding='utf-8')
    shutil.copy2(__file__,OUTPUT/Path(__file__).name)
    print(json.dumps({"output_dir":str(OUTPUT),"cohort_n":len(data),"risk_set_n":int(data.primary_analysis_flag_v2.sum()),"event_n":int(data.loc[data.primary_analysis_flag_v2.eq(1),'incident_platelet_lt100_after24h_flag'].sum()),"model_n":len(used),"model_events":int(used.incident_platelet_lt100_after24h_flag.sum()),"AIC":model.aic},indent=2))


if __name__=='__main__':main()
