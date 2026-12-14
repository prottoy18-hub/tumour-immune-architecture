"""Check manifest hashes and, optionally, the actual Git index before publication."""
import argparse, hashlib, subprocess
from pathlib import Path

def main():
    p=argparse.ArgumentParser();p.add_argument('--staged',action='store_true');a=p.parse_args()
    root=Path(__file__).resolve().parents[1];manifest='provenance/release_sha256.txt'
    entries={}
    for line in (root/manifest).read_text(encoding='utf-8').splitlines():
        h,n=line.split('  ',1);f=Path(n)
        if n in entries or len(h)!=64 or f.is_absolute() or '..' in f.parts:raise ValueError(f'Invalid manifest entry: {n}')
        entries[n]=h
    for n,h in entries.items():
        b=(root/n).read_bytes()
        if hashlib.sha256(b).hexdigest()!=h:raise ValueError(f'Hash mismatch: {n}')
    if a.staged:
        def git(*args):return subprocess.check_output(['git','-C',str(root),*args])
        names=set(git('ls-files','-z').decode('utf-8').rstrip('\0').split('\0'))
        if names!=set(entries)|{manifest}:raise ValueError(f'Unexpected index contents: {names^(set(entries)|{manifest})}')
        for n,h in entries.items():
            if hashlib.sha256(git('show',':'+n)).hexdigest()!=h:raise ValueError(f'Index hash mismatch: {n}')
        if git('show',':'+manifest)!=(root/manifest).read_bytes():raise ValueError('Staged manifest mismatch')
    print(f'Verified {len(entries)} manifest entries'+(' and exact Git index' if a.staged else ''))
if __name__=='__main__':main()
