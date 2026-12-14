"""Fixed-radius undirected graphs with a conditional random-label reference."""
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

def analyze(xy, labels, radii, *, permutations=0, seed=20261213, max_edges=5000000):
    """Return composition, immune-to-tumour distance and graph metrics.

    labels are exactly 'immune', 'tumour', or 'other'. Coordinates and radii
    must share units; other cells are excluded from the graph but retained
    in the abundance denominator. Undefined measures are NaN, not zero.
    Permutations preserve both group counts on the induced target graph.
    """
    xy = np.asarray(xy, dtype=float)
    labels = np.asarray(labels)
    radii = np.asarray(radii, dtype=float)
    if xy.ndim != 2 or xy.shape[1] != 2 or len(xy) != len(labels) or labels.ndim != 1 or not len(xy):
        raise ValueError("Expected nonempty n x 2 coordinates and n labels")
    if not np.isfinite(xy).all() or not np.isin(labels, ["immune","tumour","other"]).all():
        raise ValueError("Invalid coordinates or phenotype")
    if radii.ndim != 1 or not len(radii) or not np.isfinite(radii).all() or (radii <= 0).any() or len(set(radii)) != len(radii):
        raise ValueError("Radii must be unique, positive and finite")
    if not isinstance(permutations, (int,np.integer)) or permutations < 0:
        raise ValueError("Invalid permutation count")
    if isinstance(max_edges, (bool, np.bool_)) or not isinstance(max_edges, (int, np.integer)) or max_edges < 1:
        raise ValueError("max_edges must be a positive integer")
    i, t = labels == "immune", labels == "tumour"
    ni, nt, n = int(i.sum()), int(t.sum()), len(xy)
    n_target = ni + nt
    dist = float(np.median(cKDTree(xy[t]).query(xy[i])[0])) if ni and nt else np.nan
    graph = cKDTree(xy[i|t])
    lab = i[i|t]
    edge_count = (int(graph.count_neighbors(graph, float(max(radii))))-n_target)//2
    if edge_count > max_edges:
        raise ValueError(f"Graph has {edge_count} edges; reduce maximum radius or explicitly raise max_edges")
    e = graph.query_pairs(float(max(radii)),output_type="ndarray")
    d2 = np.sum((xy[i|t][e[:,0]]-xy[i|t][e[:,1]])**2,axis=1)
    rng = np.random.default_rng(seed)
    out=[]
    for r in sorted(radii):
        u,v=e[d2<=r*r].T
        obs=int(np.count_nonzero(lab[u]!=lab[v]))
        exp=len(u)*2*ni*nt/(n_target*(n_target-1)) if n_target>1 else 0.
        row=dict(radius=float(r),n_cells=n,n_immune=ni,n_tumour=nt,immune_fraction=ni/n,tumour_fraction=nt/n,
                 nearest_median=dist,edges=len(u),cross=obs,expected=exp,oe=obs/exp if exp else np.nan,
                 null_mean=np.nan,null_sd=np.nan,z=np.nan,p_lower=np.nan)
        if permutations and exp:
            null=np.array([np.count_nonzero((shuffled:=rng.permutation(lab))[u]!=shuffled[v]) for _ in range(permutations)])
            sd=null.std(ddof=1) if permutations>1 else np.nan
            row.update(null_mean=float(null.mean()),null_sd=sd,z=(obs-null.mean())/sd if sd>0 else np.nan,
                       p_lower=(1+np.count_nonzero(null<=obs))/(permutations+1))
        out.append(row)
    return pd.DataFrame(out)

def analyze_table(frame, radii, *, scale=1., permutations=0, seed=20261213, max_edges=5000000):
    """Analyze each independent image separately. No cross-image edges.

    Required columns: image_id, cell_id, x, y, phenotype.
    scale converts source coordinates to requested radius units.
    """
    needed=["image_id","cell_id","x","y","phenotype"]
    if not set(needed)<=set(frame.columns) or frame.empty or frame[needed].isna().any().any():
        raise ValueError("Missing required cell data")
    if frame.duplicated(["image_id","cell_id"]).any():
        raise ValueError("Duplicate image/cell identifiers")
    if not np.isfinite(scale) or scale<=0: raise ValueError("Invalid coordinate scale")
    rows=[]
    for j,(key,g) in enumerate(frame.groupby("image_id",sort=True,observed=True)):
        r=analyze(g[["x","y"]].to_numpy(dtype=float)*scale,g.phenotype.to_numpy(),radii,
                  permutations=permutations,seed=seed+j,max_edges=max_edges)
        r.insert(0,"image_id",key)
        rows.append(r)
    return pd.concat(rows,ignore_index=True)
