#!/usr/bin/env python3
"""R2 portable independent coefficient audit and optional two-mode Lean replay."""
import argparse, functools, hashlib, io, json, os, pathlib, subprocess, sys, tarfile, tempfile
ARCHIVE="TangWangLorentzianConj16_R2_Lean4.tar.gz"
EXPECTED="dd0832ce1cfd960cb77eda1d564e25ec7e6886901769dd0e408596572285a383"
def need(v,msg):
    if not v: raise ValueError(msg)
def sha(b): return hashlib.sha256(b).hexdigest()
def acc(p,m,v):
    c=p.get(m,0)+v
    if c:p[m]=c
    elif m in p:del p[m]
def add(p,q,sign=1):
    r=p.copy()
    for m,v in q.items():acc(r,m,sign*v)
    return r
def mul(p,q):
    r={}
    for i,a in p.items():
        for j,b in q.items():acc(r,i+j,a*b)
    return r
def prod(xs):
    r={0:1}
    for x in xs:r=mul(r,x)
    return r
def identity(n):
    # Four exponent bits per independent matrix entry; degree per form <= n+1 <=5, so addition has no carries.
    var=[[{1<<(4*(4*i+j)):1} for j in range(4)] for i in range(n)]
    d=[add(mul(a,d),mul(b,c),-1) for a,b,c,d in var]
    mix={}
    for i in range(n):
        for j in range(i+1,n):
            a,b,c,e=var[i];A,B,C,E=var[j]
            mix[i,j]=add(add(mul(a,E),mul(e,A)),add(mul(b,C),mul(c,B)),-1)
    D=prod(d); M=prod(mix.values())
    if n==3:rhs=mul(D,add(M,D))
    else:
        tails={}
        for i in range(n):
            tails=add(tails,prod(mul(d[j],mix[tuple(sorted((i,j)))]) for j in range(n) if i!=j))
        rhs=mul(D,add(M,tails))
    W=[[{} for _ in range(n+1)] for _ in range(n+1)]
    for x in range(1<<n):
        for y in range(1<<n):
            k=sum(next(iter(var[i][2*((x>>i)&1)+((y>>i)&1)])) for i in range(n))
            acc(W[bin(x).count("1")][bin(y).count("1")],k,1)
    @functools.lru_cache(None)
    def det(row,cols):
        if not cols:return {0:1}
        t={}
        for j,c in enumerate(cols):
            t=add(t,mul(W[row][c],det(row+1,cols[:j]+cols[j+1:])),(-1)**j)
        return t
    lhs=det(0,tuple(range(n+1)))
    need(lhs==rhs and len(lhs)=={3:459,4:38508}[n],"coefficient mismatch")
    print("Q-linear generic %dx%d determinant: %d exact nonzero monomials"%(n+1,n+1,len(lhs)))
def unpack(archive,root):
    with tarfile.open(archive,"r:gz") as t:
        seen=set(); total=0
        for m in t.getmembers():
            p=pathlib.PurePosixPath(m.name)
            need(m.isfile() and not p.is_absolute() and m.name==p.as_posix() and not set(p.parts)&{"..",".",""} and ":" not in m.name and "\\" not in m.name and p not in seen,"invalid member")
            total+=m.size;need(total<=4000000,"archive too large");seen.add(p)
            out=root.joinpath(*p.parts);out.parent.mkdir(parents=True,exist_ok=True);out.write_bytes(t.extractfile(m).read())
    mf=(root/"SHA256SUMS.txt").read_text(encoding="utf-8").splitlines()
    ms={name:h for h,name in [x.split("  ",1) for x in mf]}
    need(len(mf)==len(ms) and set(ms)=={str(p) for p in seen if str(p)!="SHA256SUMS.txt"},"manifest membership")
    for n,h in ms.items():need(sha((root/n).read_bytes())==h,n)
    need(len(list((root/"TangWang").glob("*.lean")))==13,"module count")
    need(json.loads((root/"lake-manifest.json").read_text())["packages"]==[],"dependencies")
def subprocess_bytes(args):
    v=subprocess.run(args,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
    need(v.returncode==0 and not v.stderr,repr(args)+"\n"+(v.stdout+v.stderr).decode("utf-8","replace")[-4000:])
    return v.stdout
def main():
    sys.stdout.reconfigure(encoding="utf-8",newline="\n")
    sys.stderr.reconfigure(encoding="utf-8",newline="\n")
    p=argparse.ArgumentParser();p.add_argument("--kernel",action="store_true");p.add_argument("--archive",type=pathlib.Path,default=pathlib.Path(__file__).resolve().with_name(ARCHIVE));p.add_argument("--inner",action="store_true",help=argparse.SUPPRESS)
    a=p.parse_args();need(sha(a.archive.read_bytes())==EXPECTED,"archive SHA mismatch")
    if a.inner:
        with tempfile.TemporaryDirectory() as td:unpack(a.archive,pathlib.Path(td))
        identity(3);identity(4)
        print("Exact symbolic audit (not kernel replay); s=0 singleton ratio=1, not <1.")
        return
    modes=[[],["-O"]]
    runs=[subprocess_bytes([sys.executable]+m+[__file__,"--inner","--archive",str(a.archive)]) for m in modes]
    need(runs[0]==runs[1],"unequal symbolic output")
    print(runs[0].decode().rstrip());print("DOUBLE exact: "+sha(runs[0]))
    if a.kernel:
        kk=[]
        for m in modes:
            with tempfile.TemporaryDirectory() as td:
                root=pathlib.Path(td);unpack(a.archive,root)
                kk.append(subprocess_bytes([sys.executable]+m+[str(root/"Accept.py")]))
        need(kk[0]==kk[1],"unequal kernel audit output")
        print(kk[0].decode().rstrip());print("DOUBLE kernel: "+sha(kk[0]))
if __name__=="__main__":main()

