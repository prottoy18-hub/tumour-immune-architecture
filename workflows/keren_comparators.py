import argparse, zipfile
from pathlib import Path
import pandas as pd, numpy as np
parser=argparse.ArgumentParser()
parser.add_argument("pilot_zip",type=Path)
parser.add_argument("--out",type=Path,default=Path("validation_audit"))
args=parser.parse_args()
z=zipfile.ZipFile(args.pilot_zip)
pfx="mibi_reconstruction/"
c=pd.read_csv(z.open(pfx+"results/cell_coordinates.csv.gz"),compression="gzip")
m=pd.read_csv(z.open(pfx+"results/patient_metrics.csv"))
pred=pd.read_csv(z.open(pfx+"results/benchmark_predictions.csv"))
from scipy.spatial import cKDTree
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score, balanced_accuracy_score, log_loss
from sklearn.model_selection import cross_val_predict, LeaveOneOut
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
import time
t0=time.time()
rng=np.random.default_rng(20261213)
rows=[]
for sid,g in c.groupby('SampleID'):
    g=g[g.Group.isin([2,5,6])]
    xy=g[['x_px','y_px']].to_numpy()
    lab=g.Group.to_numpy()==2
    n=len(lab); I=int(lab.sum()); T=n-I
    e=cKDTree(xy).query_pairs(100,output_type='ndarray')
    u,v=e.T; E=len(e); obs=int(np.count_nonzero(lab[u]!=lab[v]))
    exp=E*2*I*T/(n*(n-1))
    perm=np.array([np.count_nonzero((l:=rng.permutation(lab))[u]!=l[v]) for _ in range(199)])
    dist=cKDTree(xy[~lab]).query(xy[lab])[0]
    rows.append(dict(SampleID=sid,edges=E,observed=obs,expected=exp,oe=obs/exp,perm_mean=perm.mean(),perm_sd=perm.std(ddof=0),z=(obs-perm.mean())/perm.std(ddof=0),p_lower=(1+(perm<=obs).sum())/200,median_nearest_tumor_px=np.median(dist)))
r=pd.DataFrame(rows).merge(m[['SampleID','class_code','immune_fraction','r100_oe']],on='SampleID')
print('runtime',time.time()-t0,'max OE difference',np.max(abs(r.oe-r.r100_oe)))
print('perm relative mean error max, median',abs(r.perm_mean/r.expected-1).max(),abs(r.perm_mean/r.expected-1).median())
print('lower p',r.p_lower.value_counts(),'correlation',spearmanr(r.oe,r.z),spearmanr(r.oe,r.median_nearest_tumor_px))
h=r[r.class_code.isin([0,1])].copy(); y=(h.class_code==0).astype(int).to_numpy()
for name,cols in [('perm_z',['z']),('nearest',['median_nearest_tumor_px']),('abundance_z',['immune_fraction','z']),('abundance_nearest',['immune_fraction','median_nearest_tumor_px'])]:
    pr=cross_val_predict(make_pipeline(StandardScaler(),LogisticRegression(C=1,solver='lbfgs')),h[cols],y,cv=LeaveOneOut(),method='predict_proba')[:,1]
    print(name,roc_auc_score(y,pr),balanced_accuracy_score(y,pr>=.5),log_loss(y,pr))
    h[name]=pr
from scipy.stats import rankdata
from sklearn.metrics import roc_auc_score
h=h.merge(pred,on=['SampleID','class_code'])
names=['abundance','spatial','combined','perm_z','nearest','abundance_z','abundance_nearest']
pos=np.flatnonzero(h.class_code==0); neg=np.flatnonzero(h.class_code==1)
rngb=np.random.default_rng(20261214)
pi=rngb.choice(pos,(10000,len(pos)),replace=True); ni=rngb.choice(neg,(10000,len(neg)),replace=True)
boot={}
for k in names:
 a=h[k].to_numpy(); d=a[pi][:,:,None]-a[ni][:,None,:]; boot[k]=((d>0)+.5*(d==0)).mean(axis=(1,2))
for a,b in [('combined','abundance'),('nearest','spatial'),('combined','abundance_nearest')]:
 print(a,b,roc_auc_score(h.class_code==0,h[a])-roc_auc_score(h.class_code==0,h[b]),np.quantile(boot[a]-boot[b],[.025,.975]))
print('median nearest by class',r.groupby('class_code').median_nearest_tumor_px.median().to_dict())
print('class counts',r.class_code.value_counts().to_dict())

out=args.out; out.mkdir(parents=True,exist_ok=True)
r.to_csv(out/'patient_comparators.csv',index=False)
h.to_csv(out/'out_of_fold_predictions.csv',index=False)
mets=[]
for k in names:
    a=h[k].to_numpy(); yy=(h.class_code==0).astype(int)
    mets.append(dict(model=k,auroc=roc_auc_score(yy,a),balanced_accuracy=balanced_accuracy_score(yy,a>=.5),log_loss=log_loss(yy,a)))
pd.DataFrame(mets).to_csv(out/'benchmark_metrics.csv',index=False)
deltas=[]
for a,b in [('combined','abundance'),('nearest','spatial'),('combined','abundance_nearest')]:
    lo,hi=np.quantile(boot[a]-boot[b],[.025,.975]); deltas.append(dict(comparison=f'{a} minus {b}',delta=roc_auc_score(h.class_code==0,h[a])-roc_auc_score(h.class_code==0,h[b]),ci_lower=lo,ci_upper=hi))
pd.DataFrame(deltas).to_csv(out/'paired_bootstrap.csv',index=False)
