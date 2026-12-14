import argparse
from pathlib import Path
import pandas as pd
from .spatial import analyze_table

def main(argv=None):
    p=argparse.ArgumentParser(description="Quantify tumour–immune spatial architecture from a cell table")
    p.add_argument("input",type=Path,help="CSV or CSV.GZ with image_id,cell_id,x,y,phenotype")
    p.add_argument("--radii",type=float,nargs="+",required=True)
    p.add_argument("--unit",required=True,help="Explicit output distance unit (e.g. px or um)")
    p.add_argument("--scale",type=float,default=1.,help="Multiply source coordinates by this factor")
    p.add_argument("--permutations",type=int,default=0)
    p.add_argument("--seed",type=int,default=20261213)
    p.add_argument("--max-edges",type=int,default=5000000)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args(argv)
    d=pd.read_csv(a.input,dtype={"image_id":str,"cell_id":str})
    r=analyze_table(d,a.radii,scale=a.scale,permutations=a.permutations,seed=a.seed,max_edges=a.max_edges)
    r["unit"]=a.unit
    r["coordinate_scale"]=a.scale
    r["permutations_requested"]=a.permutations
    r["seed"]=a.seed
    a.out.parent.mkdir(parents=True,exist_ok=True)
    r.to_csv(a.out,index=False)
    print(f"{r.image_id.nunique()} images; {len(r)} image-radius records -> {a.out}")
if __name__=="__main__": main()
