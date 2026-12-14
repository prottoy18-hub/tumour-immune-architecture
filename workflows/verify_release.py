"""Compare graph metrics with reconstructed cohort results."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from tumourimmune import analyze

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--local-results",type=Path,required=True)
    a=p.parse_args(); d=a.local_results
    pairs=[
        (pd.read_csv(d/"keren/cell_coordinates.csv.gz"),pd.read_csv(d/"keren/patient_metrics.csv"),"SampleID",["x_px","y_px"],"Group",[25,50,100,200],"immune_median_distance_px"),
        (pd.read_csv(d/"basel/basel_metadata.csv.gz"),pd.read_csv(d/"basel/basel_patient_metrics.csv"),"patient_id",["cell_x","cell_y"],"cell_metacluster",[9.765625,12.5,19.53125,25,39.0625,50,78.125,100],"nearest_median")]
    n=0;maxerr=0.
    for cells,ref,key,xy,col,radii,dist in pairs:
        ref=ref.set_index(key)
        for sid,g in cells.groupby(key):
            q=ref.loc[sid]
            lab=np.where(g[col]==2,"immune",np.where(g[col].isin([5,6]),"tumour","other")) if col=="Group" else np.where(g[col]<=6,"immune",np.where(g[col]>=14,"tumour","other"))
            rs=analyze(g[xy].to_numpy(),lab,radii)
            np.testing.assert_allclose(rs.nearest_median,q[dist],rtol=0,atol=1e-9)
            for _,v in rs.iterrows():
                k=f"r{v.radius:g}"
                assert v.cross==q[k+"_cross"]
                if k+"_edges" in q: assert v.edges==q[k+"_edges"]
                np.testing.assert_allclose(v.oe,q[k+"_oe"],rtol=0,atol=1e-12)
                maxerr=max(maxerr,abs(v.oe-q[k+"_oe"]));n+=1
    if n != 960:
        raise ValueError(f"Expected 960 image-radius records, verified {n}")
    print(f"Verified {n} graph-radius records; maximum O/E difference {maxerr:.3g}")
if __name__=="__main__":main()
