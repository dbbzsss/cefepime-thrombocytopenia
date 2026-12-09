"""Figure generation code for the study. Reads aggregate CSVs and does not refit statistical models."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, FixedFormatter, NullLocator
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
BLUE, ORANGE, GREY, INK = '#2166ac', '#bd6619', '#aaaaaa', '#263645'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.titlesize':10,'axes.labelsize':8,'xtick.labelsize':7,'ytick.labelsize':7,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.7,'text.color':INK,'axes.labelcolor':INK,'xtick.color':INK,'ytick.color':INK,'pdf.fonttype':42,'ps.fonttype':42,'savefig.facecolor':'white','figure.facecolor':'white','legend.frameon':False,'legend.fontsize':7})
def read(name): return pd.read_csv(ROOT/'data'/name)
def title(ax, s): ax.set_title(s,loc='left',fontweight='bold',pad=8)
def grid(ax,axis='y'): ax.grid(axis=axis,color='#e4e4e4',lw=.6);ax.set_axisbelow(True)
def logaxis(ax,lim,ticks):
    ax.set_xscale('log');ax.set_xlim(lim);ax.xaxis.set_major_locator(FixedLocator(ticks));ax.xaxis.set_major_formatter(FixedFormatter([f'{x:g}' for x in ticks]));ax.xaxis.set_minor_locator(NullLocator())
def plot_ci(ax,x,y,lo,hi,refit=False,zero_arrow=False):
    marker='D' if refit else 'o'; low=max(lo,ax.get_xlim()[0]) if zero_arrow else lo
    ax.plot([low,hi],[y,y],color=BLUE,lw=1.0,zorder=2);ax.plot(x,y,marker=marker,ms=4.4,mec=BLUE,mfc='white' if refit else BLUE,color=BLUE,zorder=3)
    if zero_arrow:ax.annotate('',(ax.get_xlim()[0],y),(ax.get_xlim()[0]*1.22,y),arrowprops={'arrowstyle':'->','color':BLUE,'lw':1})
def blank(ax):ax.set_axis_off()

def figure1():
    d=read('figure1_flow_aggregate.csv');l=read('landmark_counts.csv'); f=plt.figure(figsize=(9.8,6.1));a=f.add_axes([.025,.035,.95,.93]);a.set_xlim(0,1);a.set_ylim(0,1);blank(a)
    def box(x,y,w,h,heading,body):
        a.add_patch(Rectangle((x,y),w,h,fill=False,lw=.8,ec='#333333'));a.text(x+w/2,y+h*.73,heading,ha='center',va='center',fontweight='bold',fontsize=8);a.text(x+w/2,y+h*.34,body,ha='center',va='center',fontsize=7.6,linespacing=1.35)
    def arrow(x1,y1,x2,y2): a.annotate('',(x2,y2),(x1,y1),arrowprops=dict(arrowstyle='->',color='#444444',lw=.8,shrinkA=0,shrinkB=0))
    def counts(stage,panel='A'):
        q=d[(d.panel==panel)&(d.stage==stage)];return {r.arm:int(r.n) for _,r in q.iterrows()}
    c='Cefepime';p='Piperacillin/tazobactam'; a.text(.0,.99,'A  MIMIC-IV (2008–2022)',va='top',fontweight='bold',fontsize=11);a.text(.69,.99,'B  eICU (2014–2015)',va='top',fontweight='bold',fontsize=11)
    box(0,.81,.65,.13,'Antibiotic-exposed source populations','Eligibility applied separately; populations may overlap');q=counts('Standalone cefepime cohort');box(0,.60,.30,.16,'Clinical course cohort',f'CEF {q[c]:,}\n≥2 IV doses spanning ≥24 h\nIndex: first dose');q=counts('Step 2 eligible initiators');box(.325,.60,.325,.16,'Eligible treatment initiators',f'Total {sum(q.values()):,}\nCEF {q[c]:,} | PTZ {q[p]:,}\nMEM {q["Meropenem"]:,} | CAZ {q["Ceftazidime"]:,}');arrow(.15,.81,.15,.76);arrow(.4875,.81,.4875,.76)
    box(.325,.41,.325,.13,'Active-comparator eligibility','Two pairs; first-dose index');arrow(.4875,.60,.4875,.54);q=counts('Step 4B primary analytic cohort');box(.275,.20,.18,.13,'CEF vs PTZ',f'{q[c]:,} vs {q[p]:,}');q=counts('Step 4C secondary analytic cohort');box(.475,.20,.175,.13,'CEF vs CAZ',f'{q[c]:,} vs {q["Ceftazidime"]:,}');arrow(.365,.41,.365,.33);arrow(.5625,.41,.5625,.33)
    lm=l.set_index('analysis');r=lm.loc['A_first_dose__strict_late'];s=lm.loc['B_persistent_by24__strict_late'];box(0,.025,.65,.13,'C  Strict-phenotype risk sets at 24 h',f'First-dose landmark: {int(r.n_cefepime):,} CEF vs {int(r.n_piptazo):,} PTZ\nPersistent by 24 h: {int(s.n_cefepime):,} CEF vs {int(s.n_piptazo):,} PTZ\nConditional populations; follow-up ends at 168 h')
    stages=['Documented in-unit starts','ICU-observed eligible starts','Common-treatment hospitals','Baseline platelet available','Baseline platelet ≥150','Final analytic cohort']; heads=stages[:4]+['Baseline platelet ≥150 × 10⁹/L','Final multicenter cohort']
    for i,(stage,h) in enumerate(zip(stages,heads)):
        q=counts(stage,'B');y=.81-i*.145;body=f'CEF {q[c]:,} | PTZ {q[p]:,}';body=('37 hospitals\n'+body) if i==2 else body;body+= '\nNo eligible CAZ records' if i==5 else '';box(.69,y,.30,.13,h,body)
        if i:arrow(.84,y+.145,.84,y+.13)
    return f

def figure2():
    f=plt.figure(figsize=(9.65,7.2));a=f.add_axes([.22,.57,.30,.36]);b=f.add_axes([.62,.57,.35,.36]);c=f.add_axes([.09,.115,.88,.32]);d=read('figure2_outcome_spectrum.csv');ys=np.arange(3)[::-1];a.set_xlim(0,6.2);a.set_ylim(-.7,2.7);a.set_yticks(ys,['Broad (<100)','Strict (<100 + ≥50% decline)','Severe (<50)']);grid(a,'x');title(a,'A  Observed risk by phenotype');a.set_xlabel('Observed risk (%) and Wilson 95% CI')
    for y,(_,r) in zip(ys,d.iterrows()):
        plot_ci(a,r.risk_pct,y,r.ci_lower_pct,r.ci_upper_pct);a.text(4.65,y,f'{int(r.events):,}/{int(r.eligible):,}\n{6125-int(r.eligible):,} not evaluable',va='center',fontsize=6.7)
    d=read('figure2_event_time_bins.csv');b.bar(d.bin_start_hours,d.first_strict_event_n,width=21,align='edge',color=BLUE);b.set_xticks(np.arange(24,169,24));b.set_xlim(24,168);b.set_ylim(0,61);grid(b);title(b,'B  Time of first strict event');b.set_ylabel('First strict events');b.set_xlabel('Hours after first dose');m=read('figure2_event_time_summary.csv').median_hours.iloc[0];b.axvline(m,color=ORANGE,ls='--',lw=1,label=f'Median {m:.1f} h');b.legend(loc='upper right')
    d=read('figure2_platelet_trajectory.csv');groups=list(d.trajectory_group.unique());xs=np.arange(6);ns=[]
    for g,col,mark in zip(groups,[BLUE,ORANGE],['o','s']):
        q=d[d.trajectory_group==g];ns.append(q.n_measured.to_list());c.fill_between(xs,q.iqr_q1_pct_baseline.to_numpy(),q.iqr_q3_pct_baseline.to_numpy(),color=col,alpha=.15,lw=0);c.plot(xs,q.median_pct_baseline,marker=mark,ms=3.5,color=col,label=g)
    c.set_xticks(xs,[f'{w}\n{n:,} / {m:,}' for w,n,m in zip(q.time_window,ns[0],ns[1])]);c.set_ylim(0,145);c.set_ylabel('Platelet count (% of baseline)');c.set_xlabel('Measurement window (h); measured n (no strict / strict)');grid(c);title(c,'C  Platelet trajectories (median and IQR)');c.legend(loc='upper right',ncol=2,fontsize=7);return f

def forest(f,box,d,heading=None):
    x,y,w,h=box; parts=[.295,.18,.145,.18,.16]; left=np.cumsum([0]+parts[:-1]); axes=[f.add_axes([x+w*p,y,w*q*.95,h]) for p,q in zip(left,parts)]; names,rra,rrt,rda,rdt=axes
    rows=[];last=None
    for _,r in d.iterrows():
        if r.group!=last:rows.append(('group',r.group));last=r.group
        rows.append(('data',r))
    ymax=len(rows)-.35
    for a in axes:a.set_ylim(-.65,ymax);a.set_yticks([])
    for a in [names,rrt,rdt]:blank(a)
    logaxis(rra,(.18,3.2),[.25,.5,1,2,3]);rda.set_xlim(-6.5,7.6);rda.set_xticks([-5,0,5]);rra.axvline(1,ls='--',lw=.8,color=GREY);rda.axvline(0,ls='--',lw=.8,color=GREY);grid(rra,'x');grid(rda,'x');rra.set_xlabel('Risk ratio');rda.set_xlabel('Risk difference (pp)');rrt.set_title('RR (95% CI)',loc='left',fontsize=8);rdt.set_title('RD (95% CI)',loc='left',fontsize=8)
    for j,(kind,val) in enumerate(rows):
        yy=len(rows)-1-j
        if kind=='group':
            names.text(.01,yy,val,va='center',fontweight='bold',fontsize=8); 
            for a in axes:a.axhline(yy-.45,color='#d3d3d3',lw=.55)
        else:
            r=val;names.text(.02,yy,r.analysis,va='center',fontsize=7.1);ref=bool(r.get('refit',False));plot_ci(rra,r.rr,yy,r.rr_lo,r.rr_hi,ref,r.rr_lo==0);plot_ci(rda,r.rd,yy,r.rd_lo,r.rd_hi,ref);lo=f'{r.rr_lo:.3f}' if .995<=r.rr_lo<1 else f'{r.rr_lo:.2f}';rrt.text(.01,yy,f'{r.rr:.2f} ({lo}–{r.rr_hi:.2f})',va='center',fontsize=7.1);rdt.text(.01,yy,f'{r.rd:+.2f} ({r.rd_lo:+.2f}, {r.rd_hi:+.2f})',va='center',fontsize=7.1)
    if heading:f.text(x,y+h+.055,heading,fontweight='bold',fontsize=11)
    return axes

def figure3():
    f=plt.figure(figsize=(9.8,8.0));d=read('day7_final.csv');forest(f,(.045,.53,.95,.385),d,'A  Day-7 comparative safety estimates');f.legend(handles=[Line2D([],[],marker='o',color=BLUE,ls='',label='Original'),Line2D([],[],marker='D',mfc='white',color=BLUE,ls='',label='PS refit (fixed imputation; 1,000 replicates)')],loc='upper left',bbox_to_anchor=(.038,.95),ncol=2)
    curve=read('figure3_aj_curve_hourly_aggregate.csv');ci=read('figure3_landmark_pointwise_ci.csv');
    for i,db in enumerate(['MIMIC-IV','eICU-CRD']):
        a=f.add_axes([.07+i*.49,.10,.40,.28]);q=curve[curve.database==db];
        for j,(tr,g) in enumerate(q.groupby('treatment',sort=True)):
            color,mark,ls=(BLUE,'o','-') if 'cefepime'==tr else (ORANGE,'s','--');a.step(g.time_hours/24,g.cif*100,where='post',color=color,ls=ls,label='Cefepime' if tr=='cefepime' else 'PTZ');c=ci[(ci.database==db)&(ci.treatment==tr)];
            if c.empty and tr!='cefepime':c=ci[(ci.database==db)&(ci.treatment!='cefepime')]
            a.errorbar(c.day,c.risk_pct,yerr=[c.risk_pct-c.ci_low_pct,c.ci_high_pct-c.risk_pct],fmt=mark,color=color,ms=3.5,capsize=2,lw=.8)
        a.set_xlim(0,7.1);a.set_ylim(0,3.8 if i==0 else 13.2);a.set_xticks(range(8));grid(a);title(a,('B  ' if i==0 else 'C  ')+db+': strict phenotype');a.set_xlabel('Days from first dose');a.set_ylabel('Cumulative incidence (%)');a.legend(loc='upper left')
    f.text(.05,.025,'Hourly grid; pointwise 95% confidence intervals at Days 3, 5 and 7.',fontsize=7.5);return f

def figure_s1():
    f=plt.figure(figsize=(10,7.2));d=read('figure_s1_forest.csv');a=f.add_axes([.35,.55,.27,.38]);b=f.add_axes([.025,.55,.31,.38]);c=f.add_axes([.64,.55,.34,.38]);blank(b);blank(c);ys=np.arange(len(d))[::-1];
    for ax in [a,b,c]:ax.set_ylim(-.6,len(d)-.4)
    a.set_yticks([]);logaxis(a,(.45,5.3),[.5,1,2,4]);grid(a,'x');a.axvline(1,color=GREY,ls='--');a.set_xlabel('Adjusted OR (95% CI)');c.set_title('Estimate or spline test',loc='left',fontsize=8);f.text(.025,.975,'A  Fully adjusted associated-factor model',fontweight='bold',fontsize=11)
    for y,(_,r) in zip(ys,d.iterrows()):
        b.text(0,y,r.display_name,va='center',fontsize=7.1)
        if pd.notna(r['or']):plot_ci(a,r['or'],y,r.ci_lower,r.ci_upper);txt=f"{r['or']:.2f} ({r.ci_lower:.2f}–{r.ci_upper:.2f})"
        else:txt=f'RCS; P overall {r.p_value:.3g}; P nonlinear {r.p_nonlinearity:.3g}'
        c.text(0,y,txt,va='center',fontsize=7.1)
    rcs=read('figure_s1_rcs.csv');
    for i,(var,head,unit) in enumerate([('age_per10','B  Age','Years'),('log2_creatinine','C  Creatinine','mg/dL'),('wbc_per5','D  White blood cell count','×10⁹/L')]):
        ax=f.add_axes([.075+i*.326,.105,.245,.30]);q=rcs[rcs.variable==var];ax.fill_between(q.x.to_numpy(),q.ci_lower.to_numpy(),q.ci_upper.to_numpy(),color=BLUE,alpha=.15,lw=0);ax.plot(q.x,q.adjusted_or,color=BLUE);ax.set_yscale('log');ticks=[[.25,.5,1,2],[.5,1,2,4],[1,2]][i];ax.yaxis.set_major_locator(FixedLocator(ticks));ax.yaxis.set_major_formatter(FixedFormatter([f'{v:g}' for v in ticks]));ax.yaxis.set_minor_locator(NullLocator());ax.axhline(1,color=GREY,ls='--',lw=.8);ax.set_xlabel(unit);ax.set_ylabel('Adjusted OR');title(ax,head);r=d[d.variable==var].iloc[0];ax.text(.02,.97,f'Ref. {q.reference_x.iloc[0]:g}; nonlinear P = {r.p_nonlinearity:.3g}',transform=ax.transAxes,va='top',fontsize=6.8);grid(ax)
    return f

def figure_s2():
    f=plt.figure(figsize=(8.5,12.1));d=read('figure_s2_balance.csv');groups=['MIMIC: cefepime vs piperacillin/tazobactam','MIMIC: cefepime vs ceftazidime','eICU: cefepime vs piperacillin/tazobactam'];heads=['A  MIMIC-IV: CEF vs PTZ','B  MIMIC-IV: CEF vs CAZ','C  eICU: CEF vs PTZ'];order=d[d.comparison==groups[0]].sort_values('absolute_smd_before',ascending=False).variable.to_list();
    for i,(g,head) in enumerate(zip(groups,heads)):
        ax=f.add_axes([.29 if i!=1 else .70,.43 if i<2 else .075,.27,.49 if i<2 else .275]);q=d[d.comparison==g].set_index('variable');q=q.loc[order] if i<2 else q.sort_values('absolute_smd_before',ascending=False);ys=np.arange(len(q))[::-1];ax.set_yticks(ys, q.display_name if i!=1 else ['']*len(q));ax.tick_params(axis='y',labelsize=5.5,length=0);ax.set_ylim(-.7,len(q)-.3);ax.set_xlim(-.015,.65);ax.set_xticks(np.arange(0,.7,.1));ax.scatter(q.absolute_smd_before,ys,s=12,facecolors='none',edgecolors=GREY,lw=.8);ax.scatter(q.absolute_smd_after,ys,s=10,marker='D',color=BLUE);ax.axvline(.1,ls='--',color=GREY,lw=.7);grid(ax,'x');title(ax,head);ax.set_xlabel('Absolute SMD')
    ax=f.add_axes([.70,.075,.27,.275]);q=read('balance_max.csv');ys=np.arange(len(q))[::-1];ax.set_ylim(-.7,len(q)-.3);ax.set_yticks([]);ax.set_xlim(-.015,.65);ax.set_xticks(np.arange(0,.7,.1));
    for y,(_,r) in zip(ys,q.iterrows()):ax.plot([r.after,r.before],[y,y],color='#d0d0d0',lw=.8);ax.scatter(r.before,y,s=18,facecolors='none',edgecolors=GREY);ax.scatter(r.after,y,s=15,marker='D',color=BLUE);ax.text(.006,y+.22,r.analysis,fontsize=6.4)
    ax.axvline(.1,ls='--',color=GREY,lw=.7);grid(ax,'x');title(ax,'D  Maximum imbalance');ax.set_xlabel('Maximum absolute SMD');f.legend(handles=[Line2D([],[],marker='o',mfc='none',mec=GREY,ls='',label='Before weighting'),Line2D([],[],marker='D',color=BLUE,ls='',label='After weighting'),Line2D([],[],ls='--',color=GREY,label='0.10 threshold')],loc='upper center',ncol=3,bbox_to_anchor=(.60,.995));return f

def figure_s3():
    f=plt.figure(figsize=(10.6,6.8));d=read('sensitivity.csv');d['group']=d.group.map({'MIMIC-IV: CEF vs PTZ':'A  MIMIC-IV: CEF vs PTZ','MIMIC-IV: CEF vs CAZ':'B  MIMIC-IV: CEF vs CAZ','eICU: CEF vs PTZ':'C  eICU: CEF vs PTZ'});forest(f,(.025,.12,.97,.80),d);f.text(.025,.025,'Arrow: lower confidence limit of 0 (logarithmic RR axis).',fontsize=7.5);return f

def figure_s4():
    f,axes=plt.subplots(1,2,figsize=(8.6,3.45),sharey=True);f.subplots_adjust(left=.095,right=.98,top=.85,bottom=.20,wspace=.23);d=read('recovery.csv');
    for ax,(num,den,head) in zip(axes,[('recovered_by_horizon_fixed_cohort_n','fixed_initial_cohort_n','A  Fixed initial cohort'),('recovered_among_fully_observable_n','fully_observable_to_horizon_n','B  Fully observable at horizon')]):
        n=d[num];N=d[den];p=100*n/N;xs=np.arange(len(d));ax.bar(xs,p,color=BLUE,width=.55);ax.set_ylim(0,100);ax.set_xticks(xs,[f'{v:g} h' for v in d.horizon_hours]);grid(ax);title(ax,head)
        for x,r,a,b in zip(xs,p,n,N):ax.text(x,r+2.2,f'{a:g}/{b:g}\n{r:.1f}%',ha='center',va='bottom',fontsize=8)
    axes[0].set_ylabel('Documented recovery (%)');f.text(.095,.025,'Recovery threshold: platelet count ≥100 × 10⁹/L.',fontsize=7.5);return f

def figure_s5():
    f,axes=plt.subplots(1,2,figsize=(8.3,3.35));f.subplots_adjust(left=.105,right=.98,top=.79,bottom=.18,wspace=.40);d=read('figure_s5_daily_monitoring.csv');d=d[d.dataset=='MIMIC'];e=read('coverage.csv');
    for ax,q,x,y,head,yl in [(axes[0],d,'day','tests_per_24_observed_hours','A  MIMIC-IV monitoring','Platelet tests / 24 observed hours'),(axes[1],e,'day','continuous_unit_observation_reached_horizon_percent','B  eICU observation coverage','Continuous unit observation (%)')]:
        for tr,g in q.groupby('group'):
            g=g.sort_values(x);cef=tr=='cefepime';ax.plot(g[x],g[y],marker='o' if cef else 's',ms=3.6,ls='-' if cef else '--',color=BLUE if cef else ORANGE,label='Cefepime' if cef else 'PTZ')
        ax.set_xticks(sorted(q[x].unique()));ax.set_xlabel('Day after first dose');ax.set_ylabel(yl);grid(ax);title(ax,head)
    axes[0].set_ylim(0,1.5);axes[1].set_ylim(0,100);f.legend(*axes[0].get_legend_handles_labels(),loc='upper center',ncol=2,bbox_to_anchor=(.5,.99));return f

PLOTS={'Figure_1':figure1,'Figure_2':figure2,'Figure_3':figure3,'Figure_S1':figure_s1,'Figure_S2':figure_s2,'Figure_S3':figure_s3,'Figure_S4':figure_s4,'Figure_S5':figure_s5}
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out',type=Path,default=ROOT/'rendered_outputs');p.add_argument('--formats',nargs='+',default=['pdf','png','tiff'],choices=['pdf','png','tiff','eps']);p.add_argument('--figures',nargs='+',choices=list(PLOTS),default=list(PLOTS));args=p.parse_args();args.out.mkdir(parents=True,exist_ok=True)
    for name in args.figures:
        f=PLOTS[name]()
        for ext in args.formats:
            opts={'dpi':600,'pil_kwargs':{'compression':'tiff_lzw'}} if ext=='tiff' else {'dpi':160} if ext=='png' else {}
            f.savefig(args.out/f'{name}.{ext}',**opts)
        plt.close(f);print(name,'OK',flush=True)
if __name__=='__main__': main()
