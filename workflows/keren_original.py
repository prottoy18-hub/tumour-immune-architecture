"""Tumour–immune spatial architecture: CPU-only analysis of Keren et al. segmented MIBI-TOF data."""
import argparse, hashlib, io, json, platform, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import scipy, sklearn, tifffile
from scipy.spatial import cKDTree
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import LeaveOneOut, cross_val_predict
from sklearn.metrics import roc_auc_score, balanced_accuracy_score, log_loss

RADII = (25, 50, 100, 200)
CLASSES = {0: "Mixed", 1: "Compartmentalized", 2: "Cold"}

def spatial_extract(mask,g):
    flat=mask.ravel().astype(np.int32)
    ids=g.cellLabelInImage.to_numpy()
    n=int(flat.max())+1
    count=np.bincount(flat,minlength=n)
    iy,ix=np.indices(mask.shape,sparse=True)
    xs=np.bincount(flat,weights=np.broadcast_to(ix,mask.shape).ravel(),minlength=n)
    ys=np.bincount(flat,weights=np.broadcast_to(iy,mask.shape).ravel(),minlength=n)
    if (ids <= 0).any() or not (count[ids]>0).all():
        raise ValueError("Absent or invalid label")
    coords=np.column_stack([xs[ids]/count[ids],ys[ids]/count[ids]])
    lookup=np.full(n,-1,dtype=np.int32);lookup[ids]=np.arange(len(ids))
    codes=[]
    for l,r in [(mask[:,:-1],mask[:,1:]),(mask[:-1,:],mask[1:,:])]:
        use=(l!=r)&(l!=0)&(r!=0)
        v=lookup[l[use]];w=lookup[r[use]]
        ok=(v>=0)&(w>=0)
        v,w=v[ok],w[ok]
        codes.append(np.minimum(v,w).astype(np.int64)*len(ids)+np.maximum(v,w))
    u=np.unique(np.concatenate(codes))
    edges=np.column_stack([u//len(ids),u%len(ids)])
    return coords,count[ids],edges,n-1

def graph_stats(edges,group):
    i=group==2;t=np.isin(group,[5,6]);n=i.sum()+t.sum()
    if len(edges):
        u,v=edges.T
        cross=np.count_nonzero((i[u]&t[v])|(t[u]&i[v]))
        ii=np.count_nonzero(i[u]&i[v]);tt=np.count_nonzero(t[u]&t[v])
    else: cross=ii=tt=0
    expected=(cross+ii+tt)*2*float(i.sum())*float(t.sum())/(n*(n-1)) if n>1 else 0
    return dict(cross=int(cross),ii=int(ii),tt=int(tt),mix=cross/ii if ii else np.nan,oe=cross/expected if expected else np.nan,expected=expected)

def benchmark(res):
    hot = res[res.class_code.isin([0,1])].copy()
    y = (hot.class_code==0).astype(int).to_numpy()
    pred = hot[["SampleID","class_code"]].copy()
    metrics = []
    for name, cols in [('abundance',['immune_fraction']),('spatial',['r100_oe']),('combined',['immune_fraction','r100_oe'])]:
        prob = cross_val_predict(make_pipeline(StandardScaler(),LogisticRegression(C=1,solver='lbfgs')),hot[cols],y,cv=LeaveOneOut(),method='predict_proba')[:,1]
        pred[name] = prob
        metrics.append(dict(model=name,n=len(y),auroc=roc_auc_score(y,prob),balanced_accuracy=balanced_accuracy_score(y,prob>=.5),log_loss=log_loss(y,prob)))
    return pd.DataFrame(metrics), pred

def run(archive, output):
    output = Path(output)
    output.mkdir(parents=True,exist_ok=True)
    rows, cells, exclusions = [], [], []
    with zipfile.ZipFile(archive) as z:
        df = pd.read_csv(z.open("cellData.csv"))
        meta = pd.read_csv(z.open("patient_class.csv"),header=None,names=["SampleID","class_code"])
        if df[["SampleID","cellLabelInImage","cellSize","Group","immuneGroup"]].isna().any().any():
            raise ValueError("Missing critical metadata")
        if df.duplicated(["SampleID","cellLabelInImage"]).any() or meta.SampleID.duplicated().any():
            raise ValueError("Duplicate identifiers")
        if not df.Group.isin(range(1,7)).all() or not df.immuneGroup.isin(range(13)).all():
            raise ValueError("Unexpected phenotype code")
        if not meta.class_code.isin(CLASSES).all():
            raise ValueError("Unexpected class code")
        classes = meta.set_index("SampleID").class_code.to_dict()
        names = set(z.namelist())
        for sid in sorted(set(df.SampleID) | set(classes)):
            g = df[df.SampleID==sid].reset_index(drop=True)
            name = f"p{sid}_labeledcellData.tiff"
            reason = ("Original publication excludes noisy patient 30" if sid==30 else
                      "No matching image and/or class record" if name not in names or sid not in classes else
                      "No cell records" if g.empty else "")
            if reason:
                exclusions.append(dict(SampleID=int(sid),n_cells=len(g),reason=reason))
                continue
            mask = tifffile.imread(io.BytesIO(z.read(name)))
            if mask.ndim != 2 or not np.issubdtype(mask.dtype,np.integer) or mask.min()<0:
                raise ValueError(f"Invalid segmentation: {sid}")
            xy,area,edges,maxlabel=spatial_extract(mask,g)
            group=g.Group.to_numpy()
            mismatch=int((area!=g.cellSize.to_numpy()).sum())
            if mismatch:
                raise ValueError(f"Area mismatch for sample {sid}: {mismatch}")
            row=dict(SampleID=sid,class_code=classes[sid],n_cells=len(g),n_immune=int((group==2).sum()),n_tumor=int(np.isin(group,[5,6]).sum()),area_mismatch=mismatch,image_height=mask.shape[0],image_width=mask.shape[1],maxlabel=maxlabel)
            row.update({f'contact_{k}':v for k,v in graph_stats(edges,group).items()})
            ep=cKDTree(xy).query_pairs(max(RADII),output_type='ndarray')
            d2=np.sum((xy[ep[:,0]]-xy[ep[:,1]])**2,axis=1)
            for r in RADII:
                row.update({f'r{r}_{k}':v for k,v in graph_stats(ep[d2<=r*r],group).items()})
            tumor=xy[np.isin(group,[5,6])]
            dd=cKDTree(tumor).query(xy)[0] if len(tumor) else np.full(len(g),np.nan)
            row['immune_median_distance_px']=np.median(dd[group==2]) if (group==2).any() else np.nan
            row['immune_fraction']=row['n_immune']/len(g)
            rows.append(row)
            cells.append(g[['SampleID','cellLabelInImage','cellSize','Group','immuneGroup']].assign(x_px=xy[:,0],y_px=xy[:,1],nearest_tumor_px=dd))
    res=pd.DataFrame(rows)
    coords=pd.concat(cells,ignore_index=True)
    metrics,pred=benchmark(res)
    res.to_csv(output/"patient_metrics.csv",index=False)
    coords.to_csv(output/"cell_coordinates.csv.gz",index=False,compression={"method":"gzip","mtime":0})
    pd.DataFrame(exclusions).to_csv(output/"excluded_samples.csv",index=False)
    metrics.to_csv(output/"benchmark_metrics.csv",index=False)
    pred.to_csv(output/"benchmark_predictions.csv",index=False)
    res.groupby("class_code")[[f"r{r}_oe" for r in RADII]].median().to_csv(output/"class_medians.csv")
    subtype=coords[coords.Group==2].groupby(["SampleID","immuneGroup"]).nearest_tumor_px.agg(["size","median"]).reset_index()
    subtype.to_csv(output/"immune_subtype_distances.csv",index=False)
    provenance=dict(source=Path(archive).name,sha256=hashlib.file_digest(open(archive,"rb"),"sha256").hexdigest(),raw_rows=len(df),raw_sample_ids=int(df.SampleID.nunique()),eligible_samples=len(res),eligible_cells=len(coords),area_mismatches=int(res.area_mismatch.sum()),python=platform.python_version(),numpy=np.__version__,pandas=pd.__version__,scipy=scipy.__version__,sklearn=sklearn.__version__,tifffile=tifffile.__version__,radii_px=list(RADII),classification_codes=CLASSES)
    (output/"provenance.json").write_text(json.dumps(provenance,indent=2),encoding="utf-8")
    print(json.dumps(provenance,indent=2))
    print(metrics.to_string(index=False))
    return res,coords

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive",type=Path)
    parser.add_argument("--out",type=Path,default=Path("results"))
    args=parser.parse_args()
    run(args.archive,args.out)
