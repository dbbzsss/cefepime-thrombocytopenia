import pandas as pd, zipfile, io
from pathlib import Path
import argparse
parser=argparse.ArgumentParser(description='Recreate derived aggregate plotting CSVs from authorized frozen R1 analysis-result archives. No statistical refitting.')
parser.add_argument('--source-dir', type=Path, required=True)
args=parser.parse_args();root=args.source_dir;out=Path(__file__).resolve().parents[1]/'data'
phase1=zipfile.ZipFile(root/'Scientific_Reports_R1_Analysis_Results.zip'); phase2=zipfile.ZipFile(root/'Scientific_Reports_R1_Final_Correction_Results.zip')
provenance=[]
def source(z,name):
 n=next(n for n in z.namelist() if n.endswith('/'+name) and ('historical' not in n) and ('supporting_audits' not in n))
 provenance.append((name,Path(z.filename).name,n));return pd.read_csv(io.BytesIO(z.read(n)))
def save(d,n):d.to_csv(out/n,index=False,float_format='%.16g')
land=source(phase2,'R1_11_LANDMARK_EFFECTS.csv'); land=land[(land.phenotype=='strict_late')&(land.day_from_first_dose==7)&land.RR.notna()]; land=land[land.analysis.isin(['A_first_dose__strict_late','B_persistent_by24__strict_late'])]
save(land[['analysis','n_cefepime','n_piptazo']], 'landmark_counts.csv')
rec=source(phase1,'R1_07_DENOMINATOR_BRIDGE_GE100.csv');rec=rec[rec.subgroup=='all_dechallenge_evaluable'];save(rec[['horizon_hours','fixed_initial_cohort_n','recovered_by_horizon_fixed_cohort_n','fully_observable_to_horizon_n','recovered_among_fully_observable_n']], 'recovery.csv')
cov=source(phase1,'R1_09_EICU_COVERAGE_AND_MONITORING.csv');save(cov[['group','day','n','continuous_unit_observation_reached_horizon_n','continuous_unit_observation_reached_horizon_percent']], 'coverage.csv')
qa=source(phase2,'R1_11_LANDMARK_PS_WEIGHT_QA.csv'); extqa=source(phase2,'R1_13_EXTENDED_BASELINE_PS_QA.csv').iloc[0];b=pd.read_csv(out/'figure_s2_balance.csv'); groups=['MIMIC: cefepime vs piperacillin/tazobactam','MIMIC: cefepime vs ceftazidime','eICU: cefepime vs piperacillin/tazobactam']; labels=['MIMIC CEF/PTZ','MIMIC CEF/CAZ','eICU CEF/PTZ']; rows=[]
for g,l in zip(groups,labels):
 q=b[b.comparison==g];rows.append((l,q.absolute_smd_before.max(),q.absolute_smd_after.max()))
for a,l in [('A_first_dose__strict_late','24-h landmark'),('B_persistent_by24__strict_late','Persistent landmark')]:
 q=qa[qa.analysis==a].iloc[0];rows.append((l,q.max_abs_SMD_unweighted,q.max_abs_SMD_overlap_weighted))
rows.append(('Expanded baseline PS',extqa.max_abs_SMD_before,extqa.max_abs_SMD_after));save(pd.DataFrame(rows,columns=['analysis','before','after']),'balance_max.csv')
old=pd.read_csv(out/'figure_s3_sensitivity.csv'); refit=source(phase1,'R1_01_PSFIT_BOOTSTRAP_ESTIMATES.csv'); refit=refit[(refit.day==7)&(refit.imputation_mode=='fixed_original_imputation')]; miss=source(phase2,'R1_12_STRICT_LATE_IMPUTATION_EFFECTS.csv');miss=miss[miss.day==7];ext=source(phase2,'R1_13_EXTENDED_BASELINE_PS_EFFECTS.csv');ext=ext[(ext.day==7)&(ext.endpoint=='strict_late')&ext.RR.notna()].iloc[0]
rows=[]
def older(i,g,l):
 q=old.iloc[i];rows.append((g,l,q.risk_ratio,q.rr_ci_low,q.rr_ci_high,q.risk_difference_pp,q.rd_ci_low_pp,q.rd_ci_high_pp))
def newer(q,g,l):rows.append((g,l,q.RR,q.RR_lo,q.RR_hi,q.RD*100,q.RD_lo*100,q.RD_hi*100))
g='MIMIC-IV: CEF vs PTZ';older(0,g,'Original late strict');older(1,g,'Original including early events')
for p,l in [('strict_late','PS refit: late strict'),('strict_any','PS refit: including early events')]:newer(refit[refit.phenotype==p].iloc[0],g,l)
for a,l in [('A_first_dose__strict_late','24-h landmark'),('B_persistent_by24__strict_late','Persistent-treatment landmark')]:newer(land[land.analysis==a].iloc[0],g,l)
for p,l in [('original_median_imputation_plus_missing_indicators','Median imputation'),('mean_imputation_plus_missing_indicators','Mean imputation'),('complete_case_refit_no_imputation','Complete-case analysis')]:newer(miss[miss.model==p].iloc[0],g,l)
newer(ext,g,'Expanded baseline PS (corrected)');g='MIMIC-IV: CEF vs CAZ';older(2,g,'Original late strict');older(3,g,'Including early events');g='eICU: CEF vs PTZ'
for i,l in enumerate(['Original late strict','Platelet monitored after 24 h','Continuous observation to 72 h (Day 3)','One ICU stay per patient','No transfer-gap tolerance','Hospitals with ≥5 patients per arm','Higher-specificity IV medication subset'],4):older(i,g,l)
cols=['group','analysis','rr','rr_lo','rr_hi','rd','rd_lo','rd_hi'];save(pd.DataFrame(rows,columns=cols),'sensitivity.csv')
# Final comparative forest uses late broad primary, late strict, severe; PS-refit fixed imputation.
d=pd.read_csv(out/'figure3_day7_effects.csv'); rows=[]
for _,q in d.iterrows():
 g=q.comparison.replace(' · ',' / '); l=q.outcome.split(':')[0];rows.append((g,l,q.risk_ratio,q.risk_ratio_ci_low,q.risk_ratio_ci_high,q.risk_difference_pp,q.risk_difference_ci_low_pp,q.risk_difference_ci_high_pp,False))
 if 'MIMIC-IV' in g and 'PTZ' in g:
  p={'Broad':'primary','Strict':'strict_late','Severe':'severe'}[l];r=refit[refit.phenotype==p].iloc[0];rows.append((g,l+' — PS refit',r.RR,r.RR_lo,r.RR_hi,100*r.RD,100*r.RD_lo,100*r.RD_hi,True))
save(pd.DataFrame(rows,columns=cols+['refit']),'day7_final.csv')
# source provenance for reconstructed (not original hash-identical) inputs
pd.DataFrame(provenance,columns=['source_file','source_archive','member']).drop_duplicates().to_csv(out.parent/'DERIVED_INPUT_PROVENANCE.csv',index=False)
print('reconstructed', [p.name for p in out.glob('*.csv')]);print(pd.read_csv(out/'balance_max.csv'));print(pd.read_csv(out/'sensitivity.csv').to_string(index=False))
