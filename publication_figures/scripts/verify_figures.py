"""Check generated figure annotations and aggregate input structure against submitted reference PDFs."""
from pathlib import Path
from collections import Counter
import re, hashlib, csv, argparse
import pandas as pd
import fitz
ROOT=Path(__file__).resolve().parents[1]
D=ROOT/'data'; F=ROOT/'figures'
parser=argparse.ArgumentParser()
parser.add_argument('--render-dir',type=Path,default=ROOT/'rendered_outputs')
R=parser.parse_args().render_dir
NAMES=['Figure_1','Figure_2','Figure_3']+[f'Figure_S{i}' for i in range(1,6)]
def text(p):
    with fitz.open(p) as d:
        assert len(d)==1,p
        return d[0].get_text()
pat=r'[-+]?\d+\.\d+\s*\([-+]?\d+\.\d+\s*[–,-]\s*[-+]?\d+\.\d+\)'
for n in NAMES:
    a=text(F/(n+'.pdf'));b=text(R/(n+'.pdf'))
    assert a and b,n
    if n in ('Figure_3','Figure_S3'):
        c=Counter(re.findall(pat,a));d=Counter(re.findall(pat,b));assert c==d,(n,c-d,d-c)
        assert sum(c.values())==(24 if n=='Figure_3' else 38)
        print(n, 'all RR/RD interval annotations match final PDF:',sum(c.values()))
    elif n in ('Figure_1','Figure_S4','Figure_S5'):
        assert Counter(a.splitlines())==Counter(b.splitlines()) or Counter(a.split())==Counter(b.split()),n
        print(n,'annotation text matches (ignoring order)')
    else:print(n,'PDF rendered; numerical inputs checked below')
assert pd.read_csv(D/'figure2_event_time_bins.csv').first_strict_event_n.sum()==193
assert list(pd.read_csv(D/'figure2_outcome_spectrum.csv').events)==[226,193,43]
q=pd.read_csv(D/'figure2_platelet_trajectory.csv');assert len(q)==12
q=pd.read_csv(D/'figure_s2_balance.csv');assert sorted(q.groupby('comparison').size())==[36,56,56]
q=pd.read_csv(D/'day7_final.csv');assert len(q)==12 and q.refit.sum()==3
q=pd.read_csv(D/'sensitivity.csv');assert len(q)==19 and (q.rr_lo==0).sum()==1
q=pd.read_csv(D/'recovery.csv');assert q.recovered_by_horizon_fixed_cohort_n.tolist()==[43,48] and q.recovered_among_fully_observable_n.tolist()==[32,30]
q=pd.read_csv(D/'coverage.csv');assert q.continuous_unit_observation_reached_horizon_n.tolist()==[465,311,246,1119,721,514]
for row in csv.DictReader((ROOT/'historical_metadata/ORIGINAL_SHA256_MANIFEST.csv').open()):
    p=ROOT/row['file']
    if row['file'].startswith('figures/') and p.suffix=='.pdf':assert hashlib.sha256(p.read_bytes()).hexdigest()==row['sha256'],p
print('Aggregate structure checks and all eight original PDF SHA256 checks passed.')
print('Generated PDFs are separate from the submitted originals; no patient-level analysis was rerun.')
