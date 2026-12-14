"""Restricted XDR RDS v3 metadata reader for the verified Basel deposit.
Not a general-purpose R reader. Unsupported serialization types fail explicitly.
Large numeric arrays are skipped; first assay is optionally read for marker checks.
"""
import argparse, gzip, hashlib, struct, pathlib
import numpy as np
import pandas as pd
import sys, collections
sys.setrecursionlimit(10000)
class RNode:
    def __init__(self,t,v=None,a=None): self.t=t;self.v=v;self.a=a
class RReader:
    def __init__(self,f):
        self.f=f;self.refs=[];self.types=collections.Counter();self.slots={};self.large=[]
    def read(self,n):
        b=self.f.read(n)
        if len(b)!=n: raise EOFError((n,len(b),self.f.tell()))
        return b
    def i(self): return struct.unpack('>i',self.read(4))[0]
    def length(self):
        n=self.i()
        if n==-1: n=(self.i()<<32)+self.i()
        if n<0: raise ValueError(n)
        return n
    def obj(self,depth=0):
        fl=self.i();t=fl&255; a=bool(fl&512);tag=bool(fl&1024)
        self.types[t]+=1
        if t==255: return self.refs[(fl>>8 or self.i())-1]
        if t == 254: return None
        if t in (0,253,252,251,250,242): raise ValueError(f'Unexpected special object {t}')
        if t==1:
            x=self.obj(depth+1)
            self.refs.append(x)
            return x
        if t==9:
            n=self.i()
            return None if n==-1 else sys.intern(self.read(n).decode('utf-8',errors='strict'))
        if t in (2,6,17):
            att=self.obj(depth+1) if a else None
            k=self.obj(depth+1) if tag else None
            v=self.obj(depth+1)
            tail=self.obj(depth+1)
            return RNode(t,(k,v,tail),att)
        if t in (10,13,14,15,24):
            n=self.length(); dt={10:'>i4',13:'>i4',14:'>f8',15:'>c16',24:'u1'}[t]
            size=np.dtype(dt).itemsize
            if n>1000000:
                self.large.append((self.f.tell(),n,dt))
                for j in range(0,n*size,2**20): self.read(min(2**20,n*size-j))
                v=('skipped',n)
            else: v=np.frombuffer(self.read(n*size),dtype=dt).copy()
        elif t in (16,19,20):
            n=self.length()
            v=[self.obj(depth+1) for _ in range(n)]
        elif t==25: v=None
        elif t==238:
            v=(self.obj(depth+1),self.obj(depth+1),self.obj(depth+1))
            return RNode(t,v)
        else: raise ValueError(('unsupported',t,hex(fl),self.f.tell(),depth,self.types))
        att=self.obj(depth+1) if a else None
        return RNode(t,v,att)
def pairs(n):
    out={}
    while n is not None:
        assert n.t==2,n.t
        k,v,n=n.v;out[k]=v
    return out

def extract(path, output):
    expected="c704430733435c8866438362edec4274"
    with open(path,"rb") as h:
        digest=hashlib.file_digest(h,"md5").hexdigest()
    if digest != expected: raise ValueError("Unexpected Basel source checksum")
    with gzip.open(path,"rb") as f:
        if f.read(2)!=b"X\n": raise ValueError("Expected XDR serialization")
        version,writer,minimum=struct.unpack(">iii",f.read(12))
        if version!=3: raise ValueError("Expected serialization version 3")
        encoding=f.read(struct.unpack(">i",f.read(4))[0])
        if encoding!=b"UTF-8": raise ValueError("Unexpected encoding")
        rr=RReader(f); obj=rr.obj()
        if f.read(1): raise ValueError("Trailing serialized data")
        slots=pairs(obj.a); cd=pairs(slots["colData"].a); ld=cd["listData"]
        names=pairs(ld.a)["names"].v
        d={}
        for k,v in zip(names,ld.v):
            if v.t in (10,13): d[k]=pd.Series(v.v.astype("int32")).replace(-2147483648,np.nan)
            elif v.t==14: d[k]=v.v.astype("float64")
            elif v.t==16: d[k]=v.v
            else: raise ValueError(f"Unsupported column {k}")
        df=pd.DataFrame(d)
        if df.shape!=(285851,74): raise ValueError(f"Unexpected shape: {df.shape}")
        ass=pairs(pairs(slots["assays"].a)["data"].a)["listData"]
        if pairs(ass.a)["names"].v[0]!="counts": raise ValueError("Missing count assay")
        dims=pairs(ass.v[0].a)
        marker_names,cell_names=[v.v for v in dims["dimnames"].v]
        if cell_names!=df.cell_id.tolist() or list(dims["dim"].v)!=[45,len(df)]:
            raise ValueError("Assay cell order or dimensions differ")
        f.seek(rr.large[0][0])
        mat=np.frombuffer(f.read(rr.large[0][1]*8),dtype=">f8").reshape(-1,45)
        markers=["CD45","CD3e","CD20","CD68","vWF","SMA","VIM","PanCK","EpCAM","KRT8_18"]
        midx=[marker_names.index(m) for m in markers]
        with np.errstate(invalid="ignore"):
            ms=pd.DataFrame(np.arcsinh(mat[:,midx]/5),columns=markers).assign(mc=df.cell_metacluster.to_numpy()).groupby("mc").mean()
        output.mkdir(exist_ok=True,parents=True)
        ms.to_csv(output/"marker_audit.csv")
        cols=["image_name","cell_id","cell_number","cell_x","cell_y","cell_metacluster","patient_id",
              "tumor_clinical_type","tumor_grade","patient_age","patient_status","patient_OS_months",
              "image_percent_inflammatory_cells","image_percent_tumor_cells","tumor_size"]
        df[cols].to_csv(output/"basel_metadata.csv.gz",index=False,compression={"method":"gzip","mtime":0})
        print(df.shape, digest)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("rds",type=pathlib.Path);p.add_argument("--out",type=pathlib.Path,default=pathlib.Path("results"))
    a=p.parse_args();extract(a.rds,a.out)
