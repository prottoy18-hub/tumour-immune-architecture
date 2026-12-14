"""Calculate Basel spatial metrics and exploratory survival models."""
import argparse, pathlib, time
import numpy as np
import pandas as pd
p=argparse.ArgumentParser()
p.add_argument("--metadata",type=pathlib.Path,required=True)
p.add_argument("--keren-metrics",type=pathlib.Path,required=True)
p.add_argument("--out",type=pathlib.Path,required=True)
args=p.parse_args()
args.out.mkdir(exist_ok=True,parents=True)
df=pd.read_csv(args.metadata,low_memory=False)
df["tumor_clinical_type"]=df["tumor_clinical_type"].fillna("")
assert len(df)==285851 and df.patient_id.nunique()==100
assert not df.duplicated(["image_name","cell_number"]).any()
if not np.isfinite(df[["cell_x","cell_y"]].to_numpy(dtype=float)).all():
    raise ValueError("Invalid spatial coordinates")
if not df.cell_metacluster.isin(range(1,28)).all():
    raise ValueError("Invalid metacluster code")
assert df.groupby("patient_id").image_name.nunique().eq(1).all()
pt=df.groupby("patient_id").first()
from scipy.spatial import cKDTree
from scipy.stats import spearmanr
# harmonization branches fixed before looking at outcomes
scales=[800/2048, .5]
radii=sorted(set(r*s for s in scales for r in (25,50,100,200)))
print(radii)
# compute both calibration branches with exact graph expectation and nearest distances
def spatial_one(xy,group,radii,perm=0,rng=None):
    i=group==1;t=group==2
    n=len(xy); ni=int(i.sum()); nt=int(t.sum())
    res={'n_cells':n,'n_immune':ni,'n_epithelial':nt,'immune_fraction':ni/n,'epithelial_fraction':nt/n}
    xy2=xy[i|t]; labels=i[i|t]; m=len(labels)
    res['nearest_median']=float(np.median(cKDTree(xy[t]).query(xy[i])[0])) if ni and nt else np.nan
    res['nn_all_median']=float(np.median(cKDTree(xy).query(xy,k=2)[0][:,1])) if n>1 else np.nan
    if perm and rng is None:
        raise ValueError("Permutation RNG required")
    edges=cKDTree(xy2).query_pairs(max(radii),output_type='ndarray')
    dd=np.sum((xy2[edges[:,0]]-xy2[edges[:,1]])**2,axis=1)
    for r in radii:
        e=edges[dd<=r*r]; u,v=e.T
        obs=int(np.count_nonzero(labels[u]!=labels[v]))
        expected=len(e)*2*ni*nt/(m*(m-1)) if m>1 else 0.0
        key=f'r{r:g}'
        res[key+'_edges']=len(e);res[key+'_cross']=obs;res[key+'_expected']=expected;res[key+'_oe']=obs/expected if expected else np.nan
        if perm and abs(r-39.0625)<1e-6:
            res.update(null_mean=np.nan, null_sd=np.nan, null_relerr=np.nan, p_lower=np.nan)
        if perm and expected>0 and abs(r-39.0625)<1e-6:
            null=np.array([np.count_nonzero((lab:=rng.permutation(labels))[u]!=lab[v]) for _ in range(perm)])
            res['null_mean']=null.mean();res['null_sd']=null.std(ddof=1) if perm>1 else np.nan
            res['null_relerr']=abs(null.mean()-expected)/expected
            res['p_lower']=(1+np.count_nonzero(null<=obs))/(perm+1)
    return res
rng=np.random.default_rng(20261213)
start=time.time()
rows=[]
for pid,g in df.groupby('patient_id'):
    xy=g[['cell_x','cell_y']].to_numpy()
    mc=g.cell_metacluster.to_numpy()
    gp=np.where(mc<=6,1,np.where(mc>=14,2,0))
    a=spatial_one(xy,gp,radii,99,rng)
    a['patient_id']=pid
    a['image_name']=g.image_name.iloc[0]
    rows.append(a)
ext=pd.DataFrame(rows).merge(pt.reset_index()[['patient_id','tumor_clinical_type','tumor_grade','patient_age','patient_status','patient_OS_months','image_percent_inflammatory_cells','image_percent_tumor_cells','tumor_size']],on='patient_id',validate='one_to_one')
print('elapsed',time.time()-start)
print(ext[['n_cells','n_immune','n_epithelial','immune_fraction','nearest_median','r39.0625_oe','r50_oe','null_relerr','p_lower']].describe())
print('all less than expected',(ext['r39.0625_oe']<1).sum(),'TNBC',(ext.loc[ext.tumor_clinical_type=='TripleNeg','r39.0625_oe']<1).sum())
print(ext.groupby('tumor_clinical_type')[['immune_fraction','nearest_median','r39.0625_oe','r50_oe']].median())
from scipy.stats import spearmanr, chi2, beta, mannwhitneyu
from statsmodels.duration.hazard_regression import PHReg
from sklearn.linear_model import LinearRegression
pilot=pd.read_csv(args.keren_metrics)
key='r39.0625_oe'
print('n counts',ext[['n_immune','n_epithelial']].sum(), 'others',285851-ext.n_immune.sum()-ext.n_epithelial.sum())
print('below and p',[(r,int((ext[f'r{r:g}_oe']<1).sum()),float(ext[f'r{r:g}_oe'].median())) for r in radii],(ext.p_lower<=.05).sum())
for label,g in [('All',ext),('TNBC',ext[ext.tumor_clinical_type=='TripleNeg'])]:
    print(label, len(g),g[['immune_fraction','nearest_median',key,'r50_oe']].quantile([.25,.5,.75]).to_string(), 'corr mix abundance',spearmanr(g[key],g.immune_fraction),'mix dist',spearmanr(g[key],g.nearest_median))
print('Keren',pilot[['immune_fraction','immune_median_distance_px','r100_oe']].quantile([.25,.5,.75]))
print('sensitivity rho',spearmanr(ext[key],ext.r50_oe))
# independent pathology estimates
a=ext.dropna(subset=['image_percent_inflammatory_cells','image_percent_tumor_cells'])
for x,y in [('immune_fraction','image_percent_inflammatory_cells'),('epithelial_fraction','image_percent_tumor_cells'),(key,'image_percent_inflammatory_cells'),('nearest_median','image_percent_inflammatory_cells')]:
    print(x,y,len(a),spearmanr(a[x],a[y]))
# survival fixed exploratory models; complete known subtype (99)
q=ext[ext.tumor_clinical_type!=''].copy()
q['death']=q.patient_status.isin(['death','death by primary disease']).astype(int)
q['grade']=q.tumor_grade.astype(int)
q['tnbc']=(q.tumor_clinical_type=='TripleNeg').astype(int)
q['logdist']=np.log(q.nearest_median)
q['mix']=q[key]
base=['patient_age','grade','tnbc','immune_fraction']
colslist={'clinical':['patient_age','grade','tnbc'],'abundance':base,'mix':base+['mix'],'proximity':base+['logdist'],'both':base+['mix','logdist']}
fitrows=[]; coefrows=[]; fits={}
for name,cols in colslist.items():
    X=q[cols].copy()
    for c in cols:
        if c!='tnbc': X[c]=(X[c]-X[c].mean())/X[c].std(ddof=0)
    mod=PHReg(q.patient_OS_months,X,status=q.death,ties='efron').fit(disp=False)
    fits[name]=mod
    fitrows.append(dict(model=name,n=len(q),events=q.death.sum(),loglik=mod.llf,k=len(cols),AIC=-2*mod.llf+2*len(cols)))
    for c,b,pv,ci in zip(cols,mod.params,mod.pvalues,mod.conf_int()):
        coefrows.append(dict(model=name,feature=c,HR=np.exp(b),lo=np.exp(ci[0]),hi=np.exp(ci[1]),p=pv))
print(pd.DataFrame(fitrows).to_string(index=False))
print(pd.DataFrame(coefrows).query("feature in ['mix','logdist','immune_fraction']").to_string(index=False))
print('LRT vs abundance',[(n,2*(fits[n].llf-fits['abundance'].llf),chi2.sf(2*(fits[n].llf-fits['abundance'].llf),len(colslist[n])-len(base))) for n in ['mix','proximity','both']])
from sklearn.model_selection import StratifiedKFold
from scipy.stats import norm
def concord(t,e,s):
    t=np.asarray(t);e=np.asarray(e);s=np.asarray(s)
    good=(t[:,None]<t[None,:]) & (e[:,None]==1)
    delta=s[:,None]-s[None,:]
    return (float((good&(delta>0)).sum()+.5*(good&(delta==0)).sum()),int(good.sum()))
# fixed CV split, 5 folds, clinical subtype indicator only, scaled numeric in training
cvrows=[]
for fold,(tr,te) in enumerate(StratifiedKFold(5,shuffle=True,random_state=20261213).split(q,q.death)):
    for name,cols in colslist.items():
        X=q[cols].copy().astype(float)
        for c in cols:
            if c!='tnbc': X[c]=(X[c]-X.iloc[tr][c].mean())/X.iloc[tr][c].std(ddof=0)
        fit=PHReg(q.patient_OS_months.iloc[tr],X.iloc[tr],status=q.death.iloc[tr],ties='efron').fit(disp=False)
        score=X.iloc[te].to_numpy()@fit.params
        win,n=concord(q.patient_OS_months.iloc[te],q.death.iloc[te],score)
        cvrows.append(dict(fold=fold,model=name,n=len(te),events=int(q.death.iloc[te].sum()),concordant=win,comparable=n,cindex=win/n))
cv=pd.DataFrame(cvrows)
print(cv.groupby('model')[['concordant','comparable']].sum().assign(cindex=lambda d:d.concordant/d.comparable))
# check other calibration association fixed model
X=q[base].copy().assign(mix50=q.r50_oe)
for c in X:
    if c!='tnbc':X[c]=(X[c]-X[c].mean())/X[c].std(ddof=0)
fit=PHReg(q.patient_OS_months,X,status=q.death,ties='efron').fit(disp=False)
print('50',np.exp(fit.params[-1]),np.exp(fit.conf_int()[-1]),fit.pvalues[-1])
# Export this sensitivity fit as a distinct model; no CV was conducted for it.
fitrows.append(dict(model="mix_radius50",n=len(q),events=q.death.sum(),
                    loglik=fit.llf,k=X.shape[1],AIC=-2*fit.llf+2*X.shape[1]))
for c,b,pv,ci in zip(X.columns,fit.params,fit.pvalues,fit.conf_int()):
    coefrows.append(dict(model="mix_radius50",feature=c,HR=np.exp(b),
                         lo=np.exp(ci[0]),hi=np.exp(ci[1]),p=pv))
# bootstrap patient median and correlation for independent cohorts
rng2=np.random.default_rng(20261213)
for label,g in [('Keren all',pilot),('Basel all',ext),('Basel TNBC',ext[ext.tumor_clinical_type=='TripleNeg'])]:
    x=g['r100_oe' if label.startswith('Keren') else key].to_numpy()
    ci=np.quantile(np.median(rng2.choice(x,(10000,len(x)),replace=True),axis=1),[.025,.975])
    print(label,len(x),np.median(x),ci)
ext.to_csv(args.out/"basel_patient_metrics.csv",index=False)
pd.DataFrame(fitrows).to_csv(args.out/"survival_model_fit.csv",index=False)
pd.DataFrame(coefrows).to_csv(args.out/"survival_coefficients.csv",index=False)
cv.to_csv(args.out/"survival_cv_folds.csv",index=False)
