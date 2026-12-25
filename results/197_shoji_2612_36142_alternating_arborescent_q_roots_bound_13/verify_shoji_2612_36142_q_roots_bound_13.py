import ast
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from pathlib import Path


def need(v):
    if not v:
        raise ValueError("certificate disagreement")


ROWS = {
    "eee": ((0,1,0,0,0,0),(0,0,0,0,0,0),(0,0,0,0,0,0)),
    "eev": ((0,0,0,0,0,0),(0,0,0,0,0,0),(0,1,0,0,0,0)),
    "eeg": ((0,0,1,0,0,0),(0,-1,0,0,0,0),(0,0,1,0,0,0)),
    "eve": ((0,0,1,0,0,0),(0,-1,0,0,0,0),(0,0,1,0,0,0)),
    "evv": ((0,0,0,0,0,0),(0,0,0,0,0,0),(0,1,0,0,0,0)),
    "evg": ((0,-1,0,1,0,0),(0,0,-1,0,0,0),(0,0,1,1,0,0)),
    "ege": ((0,0,1,1,0,0),(0,0,-1,0,0,0),(0,-1,0,1,0,0)),
    "egv": ((0,0,0,0,0,0),(0,0,0,0,0,0),(-2,1,2,0,0,0)),
    "egg": ((0,0,-1,1,1,0),(0,0,-1,-1,0,0),(0,-1,0,2,1,0)),
    "vee": ((0,0,0,0,0,0),(0,0,0,0,0,0),(0,1,0,0,0,0)),
    "vev": ((0,-1,0,0,0,0),(0,0,1,0,0,0),(0,0,1,0,0,0)),
    "veg": ((0,0,-1,0,0,0),(0,-1,0,1,0,0),(0,0,1,1,0,0)),
    "vve": ((0,0,0,0,0,0),(0,0,0,0,0,0),(0,1,0,0,0,0)),
    "vvv": ((0,0,0,0,0,0),(0,1,0,0,0,0),(0,0,0,0,0,0)),
    "vvg": ((0,-1,0,0,0,0),(0,0,1,0,0,0),(0,0,1,0,0,0)),
    "vge": ((0,0,0,0,0,0),(0,0,0,0,0,0),(-2,1,2,0,0,0)),
    "vgv": ((0,0,-1,0,0,0),(0,0,1,1,0,0),(0,-1,0,1,0,0)),
    "vgg": ((0,0,-1,-1,0,0),(0,0,-1,1,1,0),(0,-1,0,2,1,0)),
    "gee": ((0,0,1,0,0,0),(0,-1,0,0,0,0),(0,0,1,0,0,0)),
    "gev": ((0,0,-1,0,0,0),(0,-1,0,1,0,0),(0,0,1,1,0,0)),
    "geg": ((0,0,0,0,0,0),(2,-1,-4,0,1,0),(0,0,0,2,1,0)),
    "gve": ((0,-1,0,1,0,0),(0,0,-1,0,0,0),(0,0,1,1,0,0)),
    "gvv": ((0,-1,0,0,0,0),(0,0,1,0,0,0),(0,0,1,0,0,0)),
    "gvg": ((2,-1,-4,0,1,0),(0,0,0,0,0,0),(0,0,0,2,1,0)),
    "gge": ((0,0,-1,1,1,0),(0,0,-1,-1,0,0),(0,-1,0,2,1,0)),
    "ggv": ((0,0,-1,-1,0,0),(0,0,-1,1,1,0),(0,-1,0,2,1,0)),
    "ggg": ((0,2,-1,-4,0,1),(0,2,-1,-4,0,1),(-2,1,0,0,4,2)),
}


def wiring():
    links={}
    for j in range(3):
        ls=[i for i in range(6) if i%2<=j<=i%2+1]
        for i,k in zip(ls,ls[1:]+ls[:1]):
            a=4*i+3-(j-i%2)
            b=4*k+(j-k%2)
            links[a]=b
            links[b]=a
    return links


def skein(x):
    d=F(2,x)-1 if isinstance(x,int) else x.delta()
    links=wiring()
    @lru_cache(None)
    def val(t):
        mate={}
        for i,lab in enumerate(t):
            perm={"I":(3,2,1,0),"E":(1,0,3,2),"P":(2,3,0,1),"M":(2,3,0,1)}[lab]
            for j in range(4):
                mate[4*i+j]=4*i+perm[j]
        seen=set()
        met=set()
        bad=[]
        k=0
        for a in range(24):
            if a in seen:
                continue
            k+=1
            b=a
            while b not in seen:
                i,j=divmod(b,4)
                if t[i] in "PM" and i not in met:
                    met.add(i)
                    if (j%2==1)==(t[i]=="P"):
                        bad.append(i)
                seen.update((b,mate[b]))
                b=links[mate[b]]
        if not bad:
            return pow(d,k-1)
        i=bad[0]
        def f(ch):
            return val(t[:i]+ch+t[i+1:])
        return x*(f("I")+f("E"))-f("M" if t[i]=="P" else "P")
    return val


class Laurent:
    def __init__(self,table):
        self.t={i:j for i,j in table.items() if j}

    def delta(self):
        return Laurent({-1:2,0:-1})

    def __add__(self,v):
        s=self.t.copy()
        for i,j in v.t.items():
            s[i]=s.get(i,0)+j
        return Laurent(s)

    def __sub__(self,v):
        return self+Laurent({i:-j for i,j in v.t.items()})

    def __mul__(self,v):
        s={}
        for i,j in self.t.items():
            for k,l in v.t.items():
                s[i+k]=s.get(i+k,0)+j*l
        return Laurent(s)

    def __pow__(self,n):
        s=Laurent({0:1})
        for _ in range(n):
            s=s*self
        return s


def six():
    val=skein(Laurent({1:1}))
    sums={}
    for k in product("evg",repeat=6):
        t="".join(dict(zip("evg","IEM" if i%2 else "EIP"))[ch] for i,ch in enumerate(k))
        q=val(t)
        mask=tuple(ch!="g" for ch in k)
        if not any(mask):
            need(q.t=={-2:4,-1:-4,0:1,2:-16,4:12,5:4})
            q=q-Laurent({5:4})
        need(max(q.t,default=0)<5)
        val14=sum(abs(v)*pow(F(14),j) for j,v in q.t.items())
        sums[mask]=max(sums.get(mask,0),val14)
    err=sum(pow(2,sum(mask))*v for mask,v in sums.items())
    need(err==F(697850000,343) and err<4*pow(14,5))


def rows():
    for x in range(3,21):
        val=skein(x)
        for k,r in ROWS.items():
            a,b,c=k
            tail="M"+dict(zip("evg","EIP"))[a]+dict(zip("evg","IEM"))[b]+"P"+dict(zip("evg","IEM"))[c]
            h,v,g=[sum(y*pow(F(x),j-1) for j,y in enumerate(t)) for t in r]
            d=F(2,x)-1
            expected=(h+d*v+g,d*h+v+g,h+v+(2*x-d)*g)
            need(expected==tuple(val(z+tail) for z in "IEP"))


def cone():
    x=13
    def norm(t):
        return sum(abs(y)*pow(F(x),j-1) for j,y in enumerate(t))
    def sub(A,B):
        return tuple(2*a-b for a,b in zip(A,B))
    lower=2*pow(x,4)
    error=F(0)
    for m in product((False,True),repeat=3):
        cmax=F(0)
        emax=F(0)
        for key,(h,v,c) in ROWS.items():
            if tuple(z!="g" for z in key)!=m:
                continue
            err=norm(sub(h,c))+norm(sub(v,c))
            if not any(m):
                c=tuple(y-(2 if j==5 else 0) for j,y in enumerate(c))
            cmax=max(cmax,norm(c))
            emax=max(emax,err)
        factor=pow(2,sum(m))
        lower-=factor*cmax
        error+=factor*emax
    need(lower==F(401425,13) and error==F(729494,13))
    need(error<2*lower)


SUITES={"six":six,"rows":rows,"cone":cone}


def selfscan(src):
    bb=src.encode("ascii")
    need(13 not in bb and bb.endswith(bytes([10])))
    need(all(len(s)<=115 for s in bb.splitlines()))
    need(not any(chr(i) in src for i in (47,92)) and chr(42)*2 not in src)
    tree=ast.parse(src)
    need(not any(isinstance(z,ast.Assert) for z in ast.walk(tree)))
    constants=(z.value for z in ast.walk(tree) if isinstance(z,ast.Constant))
    need(not any(type(v).__name__ in ("fl"+"oat","complex") for v in constants))


def mutation(src):
    ca=[]
    for k in map("".join,product("evg",repeat=3)):
        a=chr(34)+k+chr(34)+": (("+str(ROWS[k][0][0])+","
        b=chr(34)+k+chr(34)+": (("+str(ROWS[k][0][0]+1)+","
        ca.append(("rows",a,b))
    for tag,a,b,c,d in [
        ("six","q=q-Laurent(","{5:4})","q=q-Laurent(","{5:3})"),
        ("cone","factor=pow(2,","sum(m))","factor=pow(3,","sum(m))"),
    ]:
        ca.append((tag,a+b,c+d))
    need(len({a for _,a,_ in ca})==len(ca))
    with tempfile.TemporaryDirectory() as tmp:
        fn=os.path.join(tmp,"changed.py")
        for tag,a,b in ca:
            need(a!=b and src.count(a)==1)
            changed=src.replace(a,b)
            selfscan(changed)
            Path(fn).write_bytes(changed.encode("ascii"))
            for opt in [[],["-O"]]:
                rr=subprocess.run([sys.executable]+opt+[fn,"--unit",tag],capture_output=True,timeout=40)
                need(rr.returncode==17 and rr.stdout==b"SEMANTIC_KILL"+bytes([10]) and not rr.stderr)
    return len(ca)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if len(sys.argv)==3 and sys.argv[1]=="--unit":
        try:
            SUITES[sys.argv[2]]()
        except (ValueError,KeyError,IndexError):
            print("SEMANTIC_KILL")
            return 17
        return 0
    src=Path(__file__).read_bytes().decode("ascii")
    selfscan(src)
    for f in SUITES.values():
        f()
    count=mutation(src)
    print("WHEATSTONE_TENSOR=27x18 CONE_RADIUS=13")
    print("SIX_SLOT_SCALAR=729 RADIUS=14")
    print("MUTANTS="+str(count)+" BOTH_MODES=PASS")
    return 0


if __name__=="__main__":
    sys.exit(main())
