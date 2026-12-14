"""Generate figures, panel source tables and the offline centroid atlas."""
import argparse, json
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator, FormatStrFormatter
from figure_style import configure,figure,axis,letter,save,BLUE,ORANGE,GREEN,PURPLE,GREY,INK

def build(k,b,c,audit,cv,coeff,out):
    for d in ('figures','docs','results','figure_data'): (out/d).mkdir(parents=True,exist_ok=True)
    fdir=out/'figures'; src=out/'figure_data'; configure()
    def write(df,name): df.to_csv(src/f'{name}.csv',index=False)
    rng=np.random.default_rng(20261213)
    groups=[('MIBI · TNBC',k.r100_oe.to_numpy()),('IMC · all',b['r39.0625_oe'].to_numpy()),('IMC · TNBC',b.loc[b.tumor_clinical_type=='TripleNeg','r39.0625_oe'].to_numpy())]
    summary=[]
    for label,x in groups:
        lo,hi=np.quantile(np.median(rng.choice(x,(10000,len(x)),replace=True),axis=1),[.025,.975])
        summary.append(dict(cohort=label,n=len(x),median=float(np.median(x)),lo=lo,hi=hi,below_random=int((x<1).sum())))
    s=pd.DataFrame(summary); s.to_csv(out/'results/cohort_summary.csv',index=False); write(s,'01_cross_cohort')
    def forest(ax):
        for j,row in enumerate(s.itertuples()):
            col=ORANGE if j==0 else BLUE
            ax.errorbar(row.median,j,xerr=[[row.median-row.lo],[row.hi-row.median]],fmt=['o','s','D'][j],color=col,capsize=2,lw=1.2,ms=4)
        ax.axvline(1,color=GREY,ls='--',lw=.7); ax.set(yticks=range(3),yticklabels=[f'{r.cohort} (n={r.n})' for r in s.itertuples()],ylim=(2.55,-.55),xlim=(0,1.12),xlabel='Tumour–immune edges (O/E)'); ax.xaxis.set_major_locator(MultipleLocator(.25))
    fig=figure(120,54); forest(axis(fig,34,5,80,36)); save(fig,fdir,'01_cross_cohort')
    # Multiscale lines: exact medians, both cohorts, fixed branch.
    r=np.array([25,50,100,200]); scale=800/2048
    curves=[]
    styles=[('MIBI mixed',ORANGE,'o','-'),('MIBI compartmentalized',BLUE,'s','-'),('MIBI cold',GREY,'^',':'),('IMC TNBC',GREEN,'D','--')]
    for code,(label,col,m,ls) in enumerate(styles[:3]):
        g=k.loc[k.class_code==code]
        for x,y in zip(r*scale,g[[f'r{x}_oe' for x in r]].median()):curves.append(dict(group=label,n=len(g),radius=x,median=y))
    g=b.loc[b.tumor_clinical_type=='TripleNeg']
    for x,y in zip(r*scale,g[[f'r{x:g}_oe' for x in r*scale]].median()):curves.append(dict(group='IMC TNBC',n=len(g),radius=x,median=y))
    curves=pd.DataFrame(curves);write(curves,'02_multiscale')
    def multiscale(ax):
        for label,col,m,ls in styles:
            z=curves[curves.group==label];ax.plot(z.radius,z['median'],color=col,marker=m,ls=ls,label=f'{label} (n={z.n.iloc[0]})')
        ax.axhline(1,color=GREY,ls='--',lw=.7);ax.set(xlabel='Radius (µm; assumed spacing)',ylabel='Median tumour–immune edges (O/E)',xlim=(5,83),ylim=(0,1.06));ax.legend(loc='lower right',fontsize=6,handlelength=1.5)
    fig=figure(120,83);multiscale(axis(fig,18,5,96,64));save(fig,fdir,'02_multiscale')
    met=pd.read_csv(audit/'benchmark_metrics.csv'); boot=pd.read_csv(audit/'paired_bootstrap.csv')
    names={'abundance':'Abundance','spatial':'Mixing','combined':'Abundance + mixing','perm_z':'Permutation Z','nearest':'Nearest distance','abundance_z':'Abundance + Z','abundance_nearest':'Abundance + distance'}
    order=['abundance','spatial','nearest','perm_z','combined','abundance_nearest','abundance_z'];met=met.set_index('model').loc[order].reset_index();write(met,'03a_classification');write(boot,'03b_paired_bootstrap')
    fig=figure(180,76);letter(fig,2,2,'a');letter(fig,105,2,'b')
    ax=axis(fig,34,7,66,54)
    for j,row in enumerate(met.itertuples()):
        col=ORANGE if row.model=='combined' else BLUE if row.model=='nearest' else GREY
        ax.plot(row.auroc,j,marker='s' if row.model=='combined' else 'o',ls='',color=col,ms=4);ax.annotate(f'{row.auroc:.3f}',(row.auroc,j),xytext=(-5,0) if row.auroc>.93 else (4,0),ha='right' if row.auroc>.93 else 'left',textcoords='offset points',va='center',fontsize=6)
    ax.set(yticks=range(len(met)),yticklabels=[names[x] for x in met.model],ylim=(6.6,-.6),xlim=(0.5,1.02),xlabel='LOPO AUROC');ax.axvline(.5,color=GREY,lw=.6,ls=':');ax.xaxis.set_major_locator(MultipleLocator(.2))
    ax=axis(fig,131,7,43,54)
    short=['Mix + abun.\n− abun.','Distance\n− mixing','Mix + abun.\n− dist. + abun.']
    for j,row in enumerate(boot.itertuples()):ax.errorbar(row.delta,j,xerr=[[row.delta-row.ci_lower],[row.ci_upper-row.delta]],fmt='o',ms=3.8,capsize=2,color=ORANGE if j==0 else BLUE if j==1 else GREY,lw=1.1)
    ax.axvline(0,color=GREY,ls='--',lw=.7);ax.set(yticks=range(len(boot)),yticklabels=short,ylim=(2.55,-.55),xlim=(-.06,.24),xlabel='AUROC difference (Δ)');ax.xaxis.set_major_locator(MultipleLocator(.1));save(fig,fdir,'03_spatial_benchmark')
    v=cv.groupby('model')[['concordant','comparable']].sum();v['cindex']=v.concordant/v.comparable;v=v.loc[['clinical','abundance','mix','proximity','both']].reset_index();write(v,'04a_survival_cv')
    hr=coeff[((coeff.model=='mix')&(coeff.feature=='mix'))|((coeff.model=='mix_radius50')&(coeff.feature=='mix50'))].copy()
    if len(hr)!=2: raise ValueError(f'Expected 2 mixing coefficients, found {hr}')
    write(hr,'04b_survival_hr')
    fig=figure(180,65);letter(fig,2,2,'a');letter(fig,103,2,'b')
    ax=axis(fig,34,6,64,45)
    for j,row in enumerate(v.itertuples()):ax.plot(row.cindex,j,marker='o',color=BLUE if j==0 else GREY,ms=4);ax.annotate(f'{row.cindex:.3f}',(row.cindex,j),xytext=(4,0),textcoords='offset points',va='center',fontsize=6)
    ax.set(yticks=range(5),yticklabels=['Clinical','+ abundance','+ abundance, mixing','+ abundance, distance','+ abundance, both'],ylim=(4.6,-.6),xlim=(.5,.88),xlabel='Held-out C-index');ax.xaxis.set_major_locator(MultipleLocator(.1))
    ax=axis(fig,129,6,45,45)
    for j,row in enumerate(hr.itertuples()):ax.errorbar(row.HR,j,xerr=[[row.HR-row.lo],[row.hi-row.HR]],fmt=['o','s'][j],color=ORANGE,capsize=2,lw=1.2,ms=4)
    ax.axvline(1,color=GREY,ls='--',lw=.7);ax.set(yticks=[0,1],yticklabels=['39.0625 units','50 units'],ylim=(1.65,-.65),xlim=(.75,2.6),xlabel='Adjusted HR (95% CI)');ax.xaxis.set_major_locator(MultipleLocator(.5));save(fig,fdir,'04_survival_benchmark')
    points=[];lookup=b.set_index('patient_id');radii=sorted([9.765625,12.5,19.53125,25,39.0625,50,78.125,100])
    for j,(pid,g) in enumerate(c.groupby('patient_id',sort=True),1):
        q=lookup.loc[pid];gp=np.where(g.cell_metacluster.to_numpy()<=6,1,np.where(g.cell_metacluster.to_numpy()>=14,2,0));xy=g[['cell_x','cell_y']].to_numpy();pts=np.column_stack([xy,gp]).round(3).tolist()
        points.append(dict(id=f'B{j:03d}',n=len(g),immune=float(q.immune_fraction),tumour=float(q.epithelial_fraction),distance=float(q.nearest_median),mix=[float(q[f'r{r:g}_oe']) for r in radii],pts=pts))
    eligible=[q for q in points if q['n']>=2000 and q['immune']*q['n']>=200 and q['tumour']*q['n']>=500]
    pairs=[(lo,hi) for lo in eligible for hi in eligible if abs(lo['immune']-hi['immune'])<=.025 and hi['mix'][4]>lo['mix'][4]]
    examples=max(pairs,key=lambda pair:pair[1]['mix'][4]-pair[0]['mix'][4]);write(pd.DataFrame([{key:q[key] for key in ('id','n','immune','tumour','distance')}|{'oe_39.0625':q['mix'][4]} for q in examples]),'05_tissue_atlas')
    # Common data scale for each map pair; centroid glyphs are not cell boundaries.
    extent=max(np.ptp(np.asarray(q['pts'])[:,:2],axis=0).max() for q in examples)*1.04
    colors=['#B9B9B9',BLUE,ORANGE]; markers=['.','o','s']
    def tissue(ax,q):
        pts=np.asarray(q['pts']);center=(pts[:,:2].max(0)+pts[:,:2].min(0))/2
        for gp in (0,2,1):
            m=pts[:,2]==gp;ax.scatter(pts[m,0],pts[m,1],s=2.8 if gp else 1.7,c=colors[gp],marker=markers[gp],alpha=.82,linewidths=0,rasterized=True)
        ax.set(xlim=(center[0]-extent/2,center[0]+extent/2),ylim=(center[1]+extent/2,center[1]-extent/2),xticks=[],yticks=[]);ax.set_aspect('equal');ax.set_title(f'{q["id"]}  |  O/E {q["mix"][4]:.3f}  |  immune {q["immune"]*100:.1f}%',pad=3)
        # Native coordinate scale, not assumed micrometres.
        end=.98; start=end-100/extent; ax.plot([start,end],[-.035,-.035],transform=ax.transAxes,color=INK,lw=1.3,clip_on=False);ax.text((start+end)/2,-.055,'100 units',transform=ax.transAxes,ha='center',va='top',fontsize=6,clip_on=False)
    handles=[Line2D([],[],marker=markers[i],ls='',color=colors[i],label=n,ms=4) for i,n in [(1,'Immune'),(2,'Epithelial'),(0,'Other')]]
    fig=figure(180,102)
    for j,q in enumerate(examples):letter(fig,2+90*j,2,'ab'[j]);tissue(axis(fig,9+90*j,9,72,72),q)
    fig.legend(handles=handles,loc='lower center',bbox_to_anchor=(.5,.035),ncol=3);save(fig,fdir,'05_tissue_atlas')
    # Overview: centroid maps, cohort estimates and multiscale connectivity.
    fig=figure(180,150);letter(fig,2,2,'a');letter(fig,91,2,'b');letter(fig,2,87,'c');letter(fig,91,87,'d')
    for j,q in enumerate(examples):tissue(axis(fig,14+90*j,9,60,60),q)
    fig.legend(handles=handles,loc='center',bbox_to_anchor=(.5,.465),ncol=3)
    forest(axis(fig,32,94,55,40));multiscale(axis(fig,111,94,63,40));save(fig,fdir,'study_overview')
    payload=json.dumps({'radii':radii,'tissues':points},separators=(',',':'),allow_nan=False)
    template=(Path(__file__).resolve().parent/'explorer_template.html').read_text(encoding='utf-8')
    (out/'docs/index.html').write_text(template.replace('/*DATA*/null',payload),encoding='utf-8')
    pd.DataFrame([{k:v for k,v in q.items() if k not in ('pts','mix')}|{f'oe_{str(r)}':x for r,x in zip(radii,q['mix'])} for q in points]).to_csv(out/'results/basel_spatial_metrics.csv',index=False)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    for n in ['keren','basel','cells','audit','cv','out']:p.add_argument('--'+n,type=Path,required=True)
    a=p.parse_args();build(pd.read_csv(a.keren),pd.read_csv(a.basel),pd.read_csv(a.cells),a.audit,pd.read_csv(a.cv),pd.read_csv(a.cv.parent/'survival_coefficients.csv'),a.out)
