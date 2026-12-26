"""Integer certificate for the Gaussian diagonal criterion (Python 3.9+)."""
import sys
sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")

import ast
import hashlib
import math
import pathlib
import subprocess
import tempfile
from collections import Counter
from functools import lru_cache

BOUND = 2000000
BASE = 720000


def need(ok, tag):
    if not ok:
        raise ValueError("CHECK:" + tag)


@lru_cache(None)
def fac(n):
    out = []
    d = 2
    while d * d <= n:
        e = 0
        while n % d == 0:
            n //= d
            e += 1
        if e:
            out.append((d, e))
        d = 3 if d == 2 else d + 2
    if n > 1:
        out.append((n, 1))
    return tuple(out)


def vp(n, p):
    need(n > 0 and p >= 2, "valuation-domain")
    e = 0
    while n % p == 0:
        e += 1
        n //= p
    return e


def gp(u, v, k, mod=0):
    a, b = 1, 0
    while k:
        if k & 1:
            a, b = a*u-b*v, a*v+b*u
            if mod:
                a, b = a % mod, b % mod
        u, v = u*u-v*v, 2*u*v
        if mod:
            u, v = u % mod, v % mod
        k >>= 1
    return a, b


def candidates(b, c, D, fD):
    r = 3
    out = []
    while 3**r < 2*r*c:
        L = 1
        allowed = True
        for p,t in fD:
            h = r*vp(b, p)-t
            if h < 0:
                allowed = False
                break
            L *= p**h
        if allowed:
            for k in range(3, 2*r, 2):
                if k % L == 0 and all(vp(k,p) == r*vp(b,p)-t for p,t in fD):
                    if b**r < c**k < b**(2*r):
                        out.append((r,k))
        r += 2
    return out


def rank(u, v, q):
    need(q % 2 == 1 and (u*u+v*v) % q != 0, "rank-domain")
    if u % q == 0:
        return q
    x = q - (1 if q % 4 == 1 else -1)
    for p, e in fac(x):
        for _ in range(e):
            if gp(-v,u,x//p,q)[1] != 0:
                break
            x //= p
    need(gp(-v,u,x,q)[1] == 0, "rank-end")
    need(all(gp(-v,u,x//p,q)[1] != 0 for p,e in fac(x)), "rank-min")
    return x


def inert(q):
    n = q - (1 if q % 4 == 1 else -1)
    while n % 2 == 0:
        n //= 2
    return n <= 3


def oddpower(w,b):
    if w <= 0:
        return False
    r = 0
    while w % b == 0:
        w //= b
        r += 1
    return w == 1 and r % 2 == 1


def diagonals(limit):
    groups, pcs = {}, {}
    for u in range(2, math.isqrt(limit)+1):
        top = min(u-1, math.isqrt(limit-u*u))
        for v in range(1 if u % 2 == 0 else 2, top+1, 2):
            if math.gcd(u,v) != 1:
                continue
            c = u*u+v*v
            if c <= BASE//5:
                fs = fac(c)
                if len(fs) == 1:
                    pcs[c] = (u*u-v*v, 2*u*v)
            if c % 8 == 5:
                fs = tuple(sorted(fac(u-v)+fac(u+v)))
                groups.setdefault(c, []).append((u,v,u*u-v*v,fs))
    return groups,pcs


def source_style(path):
    raw = path.read_bytes()
    need(raw.isascii() and b"\r" not in raw and raw.endswith(b"\n"),"source-bytes")
    nodes = tuple(ast.walk(ast.parse(raw)))
    need(not any(isinstance(n,(ast.Div,ast.Assert)) or
                 (isinstance(n, ast.Constant) and isinstance(n.value,(float,complex)))
                 for n in nodes),"source-ast")



def box(b,c):
    # Every possible Gaussian diagonal is covered; no rank or lifting filters.
    r,n = 3,0
    while 3**r < 2*r*c:
        for k in range(3,2*r,2):
            t = c**(2*k)-b**(2*r)
            if t > 0:
                need(math.isqrt(t)**2 != t, "independent-square")
                n += 1
        r += 2
    return n


def det13(D,c,b,r,k):
    a,t = 1,D
    for j in range(1,k):
        a,t = t,(2*D*t-c*c*a)%13
    return (t*t-pow(b,2*r,13))%13


def orbitcheck(B):
    groups,pcs = diagonals(B)
    need(groups[365] == [(14,13,27,((3,3),)),
                          (19,2,357,((3,1),(7,1),(17,1)))], "group-sentinel")
    need(65 not in groups and (8,5,39,((3,1),(13,1))) not in groups.get(89,[]),
         "residue-domain")
    need(all(math.gcd(u,v)==1 and u>v and c == u*u+v*v and c%8==5
             for c,rows in groups.items() for u,v,D,fd in rows),"primitive-sentinel")
    need(pcs[5] == (3,4) and pcs[17] == (15,8),"prime-power-axes")


def proper(Sd,Sb):
    return Sd < Sb


def probes():
    need(not proper({3},{3}) and proper({3},{3,5}), "proper-sentinel")
    need(gp(2,1,3) == (2,11), "gaussian-power")
    need(fac(1575) == ((3,2),(5,2),(7,1)), "factor")
    need(vp(567,3) == 4, "valuation")
    need(oddpower(125,5) and not oddpower(625,5), "odd-power")
    need(rank(14,13,7)==7 and rank(14,13,17)==8, "rank-examples")
    need(inert(257) and inert(31) and not inert(19) and not inert(37), "inert")
    orbitcheck(365)
    need(det13(27,365,357,3,5) == 2, "residue13-example")
    # Compare valuations and ranks against their definitions.
    for u in range(2,20):
        for v in range(1,u):
            c,D = u*u+v*v,u*u-v*v
            if c % 8 != 5 or math.gcd(u,v) != 1:
                continue
            for k in (1,3,5,7,9,15,25):
                T = abs(gp(D,2*u*v,k)[0])
                for p,t in fac(D):
                    need(vp(T,p) == t+vp(k,p),"local-lifting")
            for q in (3,5,7,11,13,17,19,23,29,31,37,41):
                if c % q:
                    a,b = 0,1
                    for n in range(1,q+2):
                        if b % q == 0:
                            break
                        a,b = b,(-2*v*b-c*a)%q
                    need(b%q==0 and n == rank(u,v,q),"rank-independent")
    need(candidates(357,365,27,fac(27)) == [(3,5),(5,9)], "candidate-example")


def verify():
    probes()
    groups,pcs = diagonals(BOUND)
    C = {B: Counter() for B in (BASE,BOUND)}
    digest = {B: hashlib.sha256() for B in C}
    surv = {B: [] for B in C}
    # Independent hypotenuse-oriented count from rational prime factorization.
    for c in range(5,BOUND+1,8):
        f = fac(c)
        count = 0 if any(p%4 != 1 for p,e in f) else 1 << (len(f)-1)
        rows = groups.get(c,())
        need(len(rows) == count, "orbit-count")
        if not rows:
            continue
        Bs = [B for B in C if c <= B]
        for B in Bs:
            C[B]["norms"] += 1
            C[B]["triples"] += len(rows)
        if c <= BASE and len(f) == 2:
            (p,e),(q,j) = f
            A,H = pcs[p**e]
            E,F = pcs[q**j]
            lo,hi = abs(A*E-H*F),A*E+H*F
            need(sorted(a[2] for a in rows) == [lo,hi], "two-orbits")
            if math.gcd(A,F)*math.gcd(E,H) == 1:
                need(lo >= 13 and math.gcd(lo,hi) == 1, "cross-gcd")
                for _,_,b,fb in rows:
                    if len(fb) >= 3:
                        C[BASE]["sum" if b == hi else "diff"] += 1
        for _,_,b,fb in rows:
            Sb = {p for p,e in fb}
            deg = False
            for u,v,D,fd in rows:
                Sd = {p for p,e in fd}
                if not proper(Sd,Sb):
                    continue
                deg = True
                for B in Bs:
                    C[B]["pairs"] += 1
                    digest[B].update(("%d %d %d %d\n"%(c,b,u,v)).encode("ascii"))
                rc = candidates(b,c,D,fd)
                for r,k in rc:
                    T = abs(gp(D,2*u*v,k)[0])
                    need(T != b**r and det13(D,c,b,r,k) != 0, "power-match")
                    for B in Bs:
                        surv[B].append((c,b,D,r,k))
                if c <= BASE:
                    need(not oddpower(D*abs(4*D*D-3*c*c),b),"legacy-k3")
                    extra = sorted(Sb-Sd)
                    qi = all(inert(q) for q in extra)
                    active = 0
                    for q in extra:
                        n = rank(u,v,q)
                        if n % 8 == 4 and n >= 20:
                            k = n//4
                            need(not oddpower(abs(gp(D,2*u*v,k)[0]),b),"legacy-4k")
                            active += 1
                    C[BASE]["pure"] += int(qi)
                    C[BASE]["inactive-other"] += int(not qi and not active)
                    C[BASE]["active"] += active
            if deg:
                sq = box(b,c)
                for B in Bs:
                    C[B]["squares"] += sq
                    C[B]["degenerate"] += 1
    expected = {BASE:(32025,57302,46,46,10), BOUND:(85810,159158,77,77,15)}
    expected_hash = {BASE:"ff2b4f6dc4c97e0ebbd0df783f8959ea321bab06bb6714a3c769d671e7cf1093",
                     BOUND:"dd60757680e693ed7305b46bd848d45bed3f55165139dd6f0ab41701673e1066"}
    need([C[BASE][x] for x in ("diff","sum","pure","inactive-other","active")] ==
         [1836,2204,11,10,29],"baseline")
    for B in sorted(C):
        cc = C[B]
        need((cc["norms"],cc["triples"],cc["degenerate"],cc["pairs"],len(surv[B])) ==
             expected[B], "full-count")
        need(digest[B].hexdigest() == expected_hash[B],"full-digest")
        print(B,sorted(C[B].items()))
        print("proper rows SHA256", digest[B].hexdigest())
        print("survivors",len(surv[B]),surv[B])
        print("residues mod 13",[det13(D,c,b,r,k) for c,b,D,r,k in surv[B]])
    return C,surv,digest



def mutations(path):
    # Split at a sentinel so edits target executable definitions, not their specs.
    source = path.read_text(encoding="ascii")
    front, rest = source.split("def mutations(path):", 1)
    edits = (
        ("gaussian-product","a*u-b*v, a*v+b*u","a*u+b*v, a*v+b*u","gaussian-power"),
        ("valuation","        e += 1\n        n //= p","        e += 2\n        n //= p","valuation"),
        ("factor-exponent","out.append((d, e))","out.append((d, e+1))","factor"),
        ("norm-sign","and (u*u+v*v) % q","and (u*u-v*v) % q","rank-domain"),
        ("ramification","if u % q == 0:\n        return q","if u % q == 0:\n        return 1","rank-examples"),
        ("inert-nine","return n <= 3","return n <= 9","inert"),
        ("odd-power","w == 1 and r % 2 == 1","w == 1 and r % 2 == 0","odd-power"),
        ("range-lower","    r = 3\n    out = []","    r = 5\n    out = []","candidate-example"),
        ("size-upper","for k in range(3, 2*r, 2)","for k in range(3, r+1, 2)","candidate-example"),
        ("lifting-sign","r*vp(b,p)-t for p,t","r*vp(b,p)+t for p,t","candidate-example"),
        ("modulus-sign","2*D*t-c*c*a)%13","2*D*t+c*c*a)%13","residue13-example"),
        ("primitive","if math.gcd(u,v) != 1:","if math.gcd(u,v) > 3:","primitive-sentinel"),
        ("proper-subset","return Sd < Sb","return Sd <= Sb","proper-sentinel"),
        ("sum-branch-label",'"sum" if b == hi else "diff"','"sum" if b == lo else "diff"',"baseline"),
        ("extra-rank","n % 8 == 4 and n >= 20","n % 8 == 4 and n >= 28","baseline"),
        ("upper-bound","BOUND = 2000000","BOUND = 1990000","full-count"),
    )
    with tempfile.TemporaryDirectory() as temp:
        for i,(tag,old,new,err) in enumerate(edits):
            need(front.count(old)==1, "edit-location:"+tag)
            txt = front.replace(old,new)+"def mutations(path):"+rest
            child = pathlib.Path(temp).joinpath("m%02d.py"%i)
            child.write_bytes(txt.encode("ascii"))
            need(child.read_bytes()!=source.encode("ascii"),"edit-not-written")
            for flags in (["-B","-S"],["-B","-S","-O"]):
                run = subprocess.run([sys.executable]+flags+[str(child)],
                                     stdout=subprocess.PIPE,stderr=subprocess.PIPE)
                diag = run.stderr.decode("utf-8").splitlines()
                need(run.returncode != 0 and diag and
                     diag[-1]=="ValueError: CHECK:"+err,"mutant:"+tag+":"+str(diag[-1:]))
            print("KILLED",tag,"both")
        print("physical mutation pairs",len(edits))


if __name__ == "__main__":
    path = pathlib.Path(__file__)
    source_style(path)
    if sys.argv[1:] == ["--mutate"]:
        mutations(path)
    else:
        need(not sys.argv[1:],"arguments")
        verify()
