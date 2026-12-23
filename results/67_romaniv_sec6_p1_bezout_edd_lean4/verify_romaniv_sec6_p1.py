"""Independent exact finite checks and archive integrity, Python >= 3.9, stdlib only."""
import ast
import copy
import hashlib
import itertools
import sys
import tarfile
from fractions import Fraction as Q
from pathlib import Path, PurePosixPath

ARCHIVE = "RomanivSec6P1_Lean4.tar.gz"
ARCHIVE_SHA = "f3f1e6a0245ed134436486b660c3154fbdc72749fe1e1c1d7ea0c989656654cc"
class CheckError(Exception):
    pass

def ck(condition, message):
    if not condition:
        raise CheckError(message)

# Bit j encodes the coefficient of X^j over F2. Coefficients are REAL
# rational functions in X = z^(1/4), represented by exact polynomial pairs.
def pm(a,b):
    r=0
    while b:
        if b & 1:
            r ^= a
        a <<= 1
        b >>= 1
    return r

def qr(a,b):
    if b == 0:
        raise CheckError("zero polynomial denominator")
    s=0
    while a and a.bit_length() >= b.bit_length():
        i=a.bit_length()-b.bit_length()
        s ^= 1 << i
        a ^= b << i
    return s,a

def red(a,b):
    x,y=a,b
    while y:
        x,y=y,qr(x,y)[1]
    return qr(a,x)[0],qr(b,x)[0]

def add(a,b):
    return red(pm(a[0],b[1]) ^ pm(a[1],b[0]),pm(a[1],b[1]))

def mul(a,b):
    return red(pm(a[0],b[0]),pm(a[1],b[1]))

def twist(a,n):
    for _ in range(n):
        a=mul(a,a)
    return a

def val(a):
    m,n=a
    return Q((m & -m).bit_length()-(n & -n).bit_length(),4)

def skew(P,H):
    out={}
    for i,a in P.items():
        for j,b in H.items():
            t=mul(a,twist(b,i))
            out[i+j]=add(out.get(i+j,(0,1)),t)
    return {i:t for i,t in out.items() if t[0]}

def h(P,x):
    return min(val(a)+(2**i)*x for i,a in P.items())

def kernel_tests():
    ck(pm(3,3)==5 and pm(3,6)==10 and qr(10,3)==(6,0),"F2 multiplication")
    ck(qr(14,5)==(3,1) and red(6,5)==(2,3),"F2 division and gcd")
    ck(add((1,2),(1,2))==(0,1) and add((1,2),(1,3))==(1,6),"add rationals")
    ck(mul((1,2),(2,3))==(1,3) and twist((1,3),2)==(1,17),"multiplication and Frobenius")
    ck(val((1,2))==Q(-1,4) and val((4,3))==Q(1,2),"normalized valuation")
    x,y=(2,1),(1,1)
    ck(skew({1:y},{0:x})=={1:(4,1)} and skew({0:x},{1:y})=={1:x},"Tz != zT")
    fs=[(1,2),(2,3),(4,7),(5,3),(3,1),(7,4),(1,1)]
    polys=[{i:a} for i in range(3) for a in fs[:3]]+[{0:a,1:b,2:c} for a,b,c in itertools.islice(itertools.product(fs,repeat=3),15)]
    nonzero=0
    for P,H in itertools.product(polys,repeat=2):
        J=skew(P,H)
        ck(J,"nonzero skew product")
        # Include EVERY crossing of distinct affine pieces of P, H or J,
        # every pullback of a crossing of P under any piece of H, and one
        # rational midpoint in each cell. This includes multiple minima.
        def breaks(U):
            return {Q(val(v)-val(w),(2**j)-(2**i)) for i,v in U.items() for j,w in U.items() if i!=j}
        xs=breaks(H)|breaks(J)|{(q-val(v))/(2**i) for q in breaks(P) for i,v in H.items()}|{Q(0)}
        pts=sorted(xs)
        xs.update((p+q)/2 for p,q in zip(pts,pts[1:]))
        xs.update([pts[0]-1,pts[-1]+1])
        ck(all(h(J,z)==h(P,h(H,z)) for z in xs),"exact composed minimum")
        nonzero+=1
    return nonzero

def grid_test():
    L=[(0,Q(-3,2)),(2,Q(1,4)),(1,Q(-1,8))]
    # Check every cell, not just a random selection of addressing formulas.
    N,M,B=6,2,12
    C=max(abs(int(a*(2**(B-i-j)))) for i,a in L for j in range(N))
    # Only a small horizontal input is needed to test coordinate containment.
    for side in (0,1):
        for (i,a),j,u in itertools.product(L,range(N),range(11)):
            if side==0:
                x=Q(u,2**(B-j)); shift=a+(2**i)*x; idx=shift*2**(B-i-j)
                ck(idx.denominator==1 and -C<=idx<=10+C,"right box")
            else:
                x=Q(u,2**B); shift=x+(2**j)*a; idx=shift*2**B
                ck(idx==u+a*2**(B+j) and idx.denominator==1,"left box")
            ck(i+j<N+M,"vertical box")
    K=M+N;H=K*(2*C)+1
    ck(K*(H+2*C)<2*N*H,"pigeonhole dimension")
    return 2*len(L)*N*11

def mutations():
    source=Path(__file__).read_text(encoding="utf-8")
    tree=ast.parse(source)
    ck(not any(isinstance(n,ast.Assert) for n in ast.walk(tree)),"no assert")
    pairs=[("pm","r ^= a","r |= a"),("qr","return s,a","return a,s"),
           ("red","qr(a,x)[0],qr(b,x)[0]","a,b"),
           ("add"," ^ pm(a[1],b[0])"," | pm(a[1],b[0])"),
           ("mul","pm(a[0],b[0])","pm(a[0],b[1])"),
           ("twist","for _ in range(n):","for _ in range(n+1):"),
           ("val","bit_length(),4)","bit_length(),2)"),
           ("skew","twist(b,i)","twist(b,j)"),
           ("h","return min(","return max(")]
    observed=set()
    def prof(frame,event,arg):
        if event=="call" and frame.f_code.co_filename==__file__:
            observed.add(frame.f_code.co_name)
    sys.setprofile(prof)
    try:
        n=kernel_tests()
    finally:
        sys.setprofile(None)
    ck(set(p[0] for p in pairs)<=observed,"production function coverage")
    for name,old,new in pairs:
        nt=copy.deepcopy(tree)
        idx=next(i for i,x in enumerate(nt.body) if isinstance(x,ast.FunctionDef) and x.name==name)
        s=ast.get_source_segment(source,nt.body[idx])
        ck(s.count(old)==1,"mutation anchor: "+name)
        nt.body[idx]=ast.parse(s.replace(old,new)).body[0]
        g={"__name__":"mutant","__file__":__file__}
        exec(compile(ast.fix_missing_locations(nt),"<physical-source-mutant>","exec"),g)
        try:
            g["kernel_tests"]()
        except g["CheckError"]:
            continue
        raise CheckError("mutation survived: "+name)
    return n,len(pairs)

def archive_check():
    path=Path(__file__).with_name(ARCHIVE)
    ck(hashlib.sha256(path.read_bytes()).hexdigest()==ARCHIVE_SHA,"archive SHA256 mismatch")
    with tarfile.open(str(path),"r:gz") as tar:
        files={}
        for m in tar.getmembers():
            p=PurePosixPath(m.name)
            ck(m.isfile() and not p.is_absolute() and ".." not in p.parts and p.parts[0]=="RomanivSec6P1","unsafe entry")
            k="/".join(p.parts[1:])
            ck(k not in files and "\\" not in k and k,"duplicate entry")
            files[k]=tar.extractfile(m).read()
    manifest=files.pop("SHA256SUMS.txt")
    items={}
    for line in manifest.decode("utf-8").splitlines():
        digest,name=line.split("  ",1)
        ck(name not in items,"duplicate SHA entry")
        items[name]=digest
    ck(items=={n:hashlib.sha256(b).hexdigest() for n,b in files.items()},"archive file scope/hash")
    ck(all(b"\r" not in b for b in files.values()),"non-LF file")
    return len(files)

def main():
    sys.stdout.reconfigure(encoding='utf-8',newline='\n')
    sys.stderr.reconfigure(encoding='utf-8',newline='\n')
    ck(sys.version_info[:2] >= (3,9),"Python >= 3.9")
    n=archive_check()
    count,mut=mutations()
    print("Archive: {} files plus SHA256SUMS; SHA256 OK".format(n))
    print("Finite: {} rational-function skew products; {} two-sided grid cells; {}/{} CheckError-only mutants".format(count,grid_test(),mut,mut))
    print("FINITE_AND_ARCHIVE_OK (Lean acceptance is a separate check)")
if __name__=="__main__":
    main()

