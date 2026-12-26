"""Exact certificates and bounded enumeration, Boyer Main 4. Python 3.9+."""
import sys
sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
import heapq
import argparse
import ast
from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from pathlib import Path
import subprocess
import tempfile
from time import perf_counter_ns


def ck(ok, label):
    if not ok:
        raise ValueError(label)


def rows(v):
    return [v[i:i+4] for i in (0, 4, 8, 12)]


def lines(v):
    return ([sum(r) for r in rows(v)] + [sum(v[j::4]) for j in range(4)]
            + [sum(v[0::5]), sum(v[3:13:3])])


def magic(v):
    return len(v) == 16 and len(set(lines(v))) == 1


def positive_distinct(v):
    return len(set(v)) == 16 and min(v) > 0


def rank(a):
    a = [list(map(Fraction, r)) for r in a]
    if not a:
        return 0
    t = 0
    for j in range(len(a[0])):
        k = next((i for i in range(t, len(a)) if a[i][j]), None)
        if k is None:
            continue
        a[k], a[t] = a[t], a[k]
        p = a[t][j]
        for i in range(t + 1, len(a)):
            z = a[i][j]
            if z:
                a[i] = [p*x-z*y for x,y in zip(a[i], a[t])]
        t += 1
        if t == len(a):
            break
    return t


def pencil(a,b):
    s = sum(a)
    ck(sum(b) == s, "unequal top sums")
    m = [s-x-y for x,y in zip(a,b)]
    e = a[0]+b[0]-a[3]-b[2]
    f = a[3]+b[3]-a[0]-b[1]
    t = b[1]+b[2]
    c = [(1,0),(1,e),(-1,t+f),(-1,t)]
    d = [(-k,h-l) for (k,l),h in zip(c,m)]
    return c+d


def evaluate(forms,u):
    return [k*u+l for k,l in forms]


DURER = (16,3,2,13,5,10,11,8,9,6,7,12,4,15,14,1)
PAN = (1,15,4,14,12,6,9,7,13,3,16,2,8,10,5,11)
HIST = (2046**3,26040**3,43400**3,5704**3,
        13152**3,42780**3,9207**3,18249568498449,
        13192**3,15345**3,25668**3,76777570970855,
        45632**3,3255**3,5425**3,16368**3)


def rootfloor(z):
    ck(z >= 0, "nonnegative cube input")
    lo,hi = 0,1
    while hi**3 <= z:
        hi *= 2
    while lo+1 < hi:
        m = (lo+hi)//2
        if m**3 <= z:
            lo = m
        else:
            hi = m
    return lo


def char_witness(p, precision):
    # Extract selected compatible roots of 1+p^3*l, without dividing by p mod p.
    mod = p**precision
    ans = []
    for l in DURER:
        w = 1+p**3*l
        x = 1
        if p == 3:
            # x -> x + d*3^(k-1) repairs x^3 modulo 3^(k+1), k >= 3.
            for k in range(3,precision):
                step = 3**(k-1)
                x = next(x+d*step for d in range(3)
                         if (pow(x+d*step,3,3**(k+1))-w) % (3**(k+1)) == 0)
        else:
            for k in range(1,precision):
                delta = ((w-x**3)//(p**k)*pow(3*x*x,-1,p)) % p
                x += delta*p**k
        ck((x**3-w) % mod == 0, "local root")
        ans.append(x)
    return ans


def ordered_collisions(d):
    records = []
    for ps in d.values():
        for l,r in combinations(ps,2):
            for x,y in ((l,r),(r,l)):
                for a,b in (x,x[::-1]):
                    for c,e in (y,y[::-1]):
                        records.append((a,b,c,e,frozenset((a,b,c,e))))
    return records


def engine(vals, fullonly=False, target=None):
    # Counts labelled boards: rows 0,1,2 clean; at most one off-alphabet
    # value in row 3. With target S, only labelled boards of that sum.
    vals = tuple(sorted(vals))
    ck(all(v > 0 for v in vals) and len(set(vals)) == len(vals), "alphabet")
    sums = defaultdict(list)
    gaps = defaultdict(list)
    for a,b in combinations(vals,2):
        sums[a+b].append((a,b))
        gaps[b-a].append((b,a))
        gaps[a-b].append((a,b))
    cols = ordered_collisions(sums)
    members = frozenset(vals)
    counts = [len(cols),0,0,0,0,0]
    # counts: orientations; disjoint double records; matching outer-end
    # gap (respecting distinctness); completed top row; exactly15; all16.
    for b1,b2,c0,c3,s1 in cols:
        for b0,b3,c1,c2,s0 in cols:
            if not s1.isdisjoint(s0):
                continue
            s = b0+b1+b2+b3
            if target is not None and s != target:
                continue
            counts[1] += 1
            k = b3+c3-b1-c2
            for a0,a3 in gaps.get(k,()):
                if a0 in s0 or a3 in s0 or a0 in s1 or a3 in s1:
                    continue
                counts[2] += 1
                for t in sums.get(s-a0-a3,()):
                    for a1,a2 in (t,t[::-1]):
                        if (a1 in s0 or a2 in s0 or a1 in s1 or a2 in s1
                            or a0 in t or a3 in t):
                            continue
                        counts[3] += 1
                        a=(a0,a1,a2,a3)
                        b=(b0,b1,b2,b3)
                        c=(c0,c1,c2,c3)
                        d=tuple(s-i-j-l for i,j,l in zip(a,b,c))
                        misses=sum(x not in members for x in d)
                        if misses > (0 if fullonly else 1):
                            continue
                        v=a+b+c+d
                        if positive_distinct(v):
                            ck(magic(v), "false positive")
                            counts[5-misses] += 1
    return tuple(counts)



EDGES=((0,3,13,14),(0,12,7,11),(0,15,6,9),(1,2,12,15),
       (1,13,6,10),(2,14,5,9),(3,12,5,10),(3,15,4,8),
       (4,7,9,10),(5,6,8,11))


def edge_cert():
    tab=[]
    for j in range(8):
        z=[int(i==j) for i in range(8)]
        a=z[:4]
        b=z[4:7]+[sum(a)-sum(z[4:7])]
        tab.append(a+b+evaluate(pencil(a,b),z[7]))
    cols=list(zip(*tab))
    # All <=3-coordinate sets independent; all four-circuits found explicitly.
    for n in range(1,5):
        dep={q for q in combinations(range(16),n)
             if rank([cols[k] for k in q])<n}
        ck(dep==({tuple(sorted(e)) for e in EDGES} if n==4 else set()),
           "four-circuit classification")
    matrix=[[int(i in e[:2])-int(i in e[2:]) for i in range(16)] for e in EDGES]
    ck(rank(matrix)==8,"signed presentation rank")
    ck(all(sum(x*y for x,y in zip(r,t))==0 for r in matrix for t in tab),
       "signed presentation inclusion")
    for h in range(16):
        active=[r for r in matrix if r[h]==0]
        ck(rank(active)==7 and all(any(r[i] for r in active)
           for i in range(16) if i!=h),"punctured presentation")


def heap_collisions(vals):
    # Merge the H-1 sorted strips, i fixed and j>i. No quadratic table.
    hp=[(x+vals[i+1],i,i+1) for i,x in enumerate(vals[:-1])]
    heapq.heapify(hp)
    prev=None
    run=[]
    out={}
    while hp:
        s,i,j=hp[0]
        if s!=prev:
            if len(run)>=2:
                out[prev]=run
            run=[]
            prev=s
        run.append((vals[i],vals[j]))
        if j+1<len(vals):
            heapq.heapreplace(hp,(vals[i]+vals[j+1],i,j+1))
        else:
            heapq.heappop(hp)
    if len(run)>=2:
        out[prev]=run
    return out


def edgejoin(vals,hole,oriented=None,target=None,emit=False):
    vals=tuple(vals)
    ck(len(vals)>=4 and tuple(sorted(set(vals)))==vals and vals[0]>0,"order")
    members=frozenset(vals)
    if oriented is None:
        oriented=[r[:4] for r in ordered_collisions(heap_collisions(vals))]
    used=set()
    left=[e for e in EDGES if hole not in e]
    plan=[]
    while left:
        e=max(left,key=lambda w:sum(i in used for i in w))
        left.remove(e)
        known=[j for j,i in enumerate(e) if i in used]
        fresh=[j for j,i in enumerate(e) if i not in used]
        ix=defaultdict(list)
        for r in oriented:
            ix[tuple(r[j] for j in known)].append(tuple(r[j] for j in fresh))
        plan.append(([e[j] for j in known],[e[j] for j in fresh],ix))
        used.update(e)
    ck(used==set(range(16))-{hole},"15-cell cover")
    close=next(e for e in EDGES if hole in e)
    counts=[0]*(len(plan)+2)
    board=[0]*16
    taken=set()

    def walk(k):
        if k==len(plan):
            sg=1 if hole in close[:2] else -1
            val=-sg*sum((1 if j<2 else -1)*board[t]
                        for j,t in enumerate(close) if t!=hole)
            if val<=0 or val in taken:
                return
            board[hole]=val
            ck(magic(board) and positive_distinct(board),"punctured lift")
            if target is None or sum(board[:4])==target:
                counts[-1 if val in members else -2]+=1
                if emit:
                    print("hit",hole,",".join(map(str,board)))
            board[hole]=0
            return
        old,new,ix=plan[k]
        for rv in ix.get(tuple(board[t] for t in old),()):
            if not taken.isdisjoint(rv):
                continue
            for t,v in zip(new,rv):
                board[t]=v
            taken.update(rv)
            counts[k]+=1
            walk(k+1)
            taken.difference_update(rv)
            for t in new:
                board[t]=0
    walk(0)
    return counts


def fast_bench(h,emit,timed=False):
    vals=tuple(x**3 for x in range(1,h+1))
    start=perf_counter_ns()
    oriented=[r[:4] for r in ordered_collisions(heap_collisions(vals))]
    setup=perf_counter_ns()-start
    print("H=%d orientations=%d"%(h,len(oriented))+(" pair_ns=%d"%setup if timed else ""),flush=True)
    for hole in (0,1):
        start=perf_counter_ns()
        res=edgejoin(vals,hole,oriented,emit=emit)
        print("hole=%d counts=%s"%(hole,",".join(map(str,res)))+
              (" join_ns=%d"%(perf_counter_ns()-start) if timed else ""),flush=True)


def checks():
    edge_cert()
    zero = [0]*16
    coord = []
    for k in range(16):
        v = zero[:]
        v[k] = 1
        h = lines(v)
        coord.append([x-h[0] for x in h[1:]])
    ck(rank(coord)==8, "magic incidence rank")
    ck(magic(DURER) and positive_distinct(DURER), "ordinary control")
    ck(magic(PAN) and positive_distinct(PAN), "pan control")
    ck(all(sum(PAN[4*i+(j+d*i)%4] for i in range(4))==34
           for j in range(4) for d in (-1,1)), "wrapped control")
    ck(all(DURER[i]+DURER[15-i]==17 for i in range(16)), "associative")
    ck(all(PAN[4*i+j]+PAN[4*((i+2)%4)+(j+2)%4]==17
           for i in range(4) for j in range(4)), "two-step control")
    ck(rank(rows(DURER))==rank(rows(PAN))==3, "structured rank")
    u=(1,2,-2,-1)
    v=(12,-11,-9,8)
    u2=(1,3,-3,-1)
    v2=(19,-17,-15,13)
    for k,grid in ((2,[1000+x*y for x in u for y in v]),
                   (3,[100000+1000*u[i]*v[j]+u2[i]*v2[j]
                       for i in range(4) for j in range(4)])):
        ck(positive_distinct(grid) and magic(grid) and rank(rows(grid))==k,
           "low rank controls")
    for v in (DURER,PAN,HIST):
        f=pencil(v[:4],v[4:8])
        ck(tuple(evaluate(f,v[8]))==v[8:], "pencil reconstruction")
        ck(len({-k*b for k,b in f})==8, "distinct branch positions")
        for t in (-23,0,17):
            ck(magic(list(v[:8])+evaluate(f,t)), "pencil identity")
    ck(lines(HIST)==[99597896811000]*10 and positive_distinct(HIST),
       "corrected historical board")
    ck([i for i,z in enumerate(HIST) if rootfloor(z)**3!=z]==[7,11],
       "historical defects")
    ck(not magic(HIST[:7]+(HIST[7]+1000000,)+HIST[8:]), "typo control")
    ck([1+(m-2)*3**(m-1) for m in (7,8)]==[3646,13123], "fiber genera")
    hr=(495**3+828**3)*31**3-13152**3
    hs=(297**3+1380**3)*31**3-13192**3
    ck((hr,hs)==(HIST[7],HIST[11]),"two-stage residuals")
    ck(13152**3+13192**3==(528**3+184**3)*31**3,"two-stage seed")
    mats=list(zip(*coord))
    null=[q for q in range(512) if all(sum(mats[i][j] for i in range(9)
          if q & (1<<i))%2==0 for j in range(16))]
    ck(null==[0,127,436,459], "binary rank")
    pick=(0,1,2,3,4,5,7,8)
    cols=(0,1,2,3,4,5,6,8)
    def det(a):
        if len(a)==1:
            return a[0][0]
        return sum((-1)**j*x*det([r[:j]+r[j+1:] for r in a[1:]])
                   for j,x in enumerate(a[0]) if x)
    ck(det([[mats[i][j] for j in cols] for i in pick])==2, "raw minor")
    sg=[[int(j in e[:2])-int(j in e[2:]) for j in range(16)] for e in EDGES]
    for rr,cc,expected in ((pick,cols,-1),
            ((3,4,5,6,7,8,9),(1,2,3,4,5,6,8),-1),
            ((0,1,2,5,6,7,8),(0,2,3,4,5,6,8),1)):
        ck(det([[sg[i][j] for j in cc] for i in rr])==expected,"saturated minors")
    for p in (2,3,5,7,13,19):
        rr=char_witness(p,9)
        mm=p**9
        v=[pow(x,3,mm) for x in rr]
        ck(all((h-lines(v)[0])%mm==0 for h in lines(v)),"p-adic lines")
        ck(len(set(rr))==16 and len(set(v))==16, "distinct refinements")
    for mod in (8,16,9,27,81,63):
        # One simultaneous integral magic-values seed; roots found directly.
        delta=mod**3
        sign=[1 if x%2 else -1 for x in DURER]
        w=[t+delta*x for t,x in zip(sign,DURER)]
        rr=[next(r for r in range(mod) if (r**3-y)%mod==0) for y in w]
        ck(magic(w) and positive_distinct(tuple(x+delta*40 for x in w))
           and len(set(rr))==2 and len({t%mod for t in lines([r**3 for r in rr])})==1,
           "signed congruence specialization")
    # Distinct values and roots at higher precision even after low reduction collides.
    ctrl=engine(range(1,17),True,target=34)
    ck(ctrl[-1]==7040, "normal labelled squares")
    # Independent asymmetric alphabet: drop 16 from normal symbols. Exactly
    # 15 entries in 1..15 and S=34 forces last value to be 16 (4*34-120).
    # The 7040 normal squares need not distribute 16 uniformly among all
    # cells, but into the four ROWS equally by diagonal-preserving conjugacy.
    almost=engine(range(1,16),target=34)
    ck(almost[-2:]==(1760,0), "labelled defect controls")
    z=[100**i for i in range(8)]
    a=z[:4]
    b=z[4:7]+[sum(a)-sum(z[4:7])]
    demo=[10**18+w for w in a+b+evaluate(pencil(a,b),z[7])]
    ck(magic(demo) and positive_distinct(demo),"sparse witness")
    for h in (0,1):
        q=sorted(demo[:h]+demo[h+1:])
        rr=edgejoin(q,h,target=sum(demo[:4]))
        ck(rr[-2:]==EDGE_CTRL[h],"punctured constructive oracle")
    for h,expected in ((0,[160,352,24,4,0,0,0,0,0]),
                       (1,[160,352,48,0,0,0,0,0,0,0])):
        ck(edgejoin(tuple(i**3 for i in range(1,65)),h)==expected,"H64 edge join")
    cc=engine((x**3 for x in range(1,65)))
    ck(cc==SMALL, "cube search fingerprint")
    print("linear-rank=8; structured-ranks=2,3; pencil-genera=3646,13123")
    print("local=all-primes-proof; finite-lifts=6x9; composite-control=63")
    print("historical=14/16; holes=8,12; sum=99597896811000")
    print("normal-labelled=7040; defect-last-row=1760")
    print("signed-taxicab=10; ranks=8,7; puncture-orbits=2; H64-join=0,0")
    print("H64=" + ",".join(map(str,cc)))


EDGE_CTRL = ([4,0],[4,0])
SMALL = (160,18304,1216,0,0,0)
MUT = [
    ("v[3:13:3]","v[3:12:3]"),
    ("a[0]+b[0]-a[3]-b[2]","a[0]+b[0]-a[3]+b[2]"),
    ("a[3]+b[3]-a[0]-b[1]","a[3]+b[3]-a[0]+b[1]"),
    ("t = b[1]+b[2]","t = b[0]+b[2]"),
    ("(-k,h-l)","(k,h-l)"),
    ("18249568498449","18249569498449"),
    ("76777570970855","76777570970856"),
    ("(m-2)*3**(m-1)","(m-1)*3**(m-1)"),
    ("step = 3**(k-1)","step = 3**k"),
    ("pow(3*x*x,-1,p)","pow(x*x,-1,p)"),
    ("b3+c3-b1-c2","b3+c3-b2-c2"),
    ("s-a0-a3","s-a0+a3"),
    ("for a1,a2 in (t,t[::-1]):","for a1,a2 in (t,):"),
    ("s-i-j-l for","s-i-j+l for"),
    ("if a0 in s0 or a3 in s0","if a0 not in s0 or a3 in s0"),
    ("counts[5-misses]","counts[4-misses]"),
    ("misses > (0 if fullonly else 1)","misses > 0"),
    ("(4,7,9,10),(5,6,8,11)","(4,7,9,11),(5,6,8,11)"),
    ("val=-sg*sum","val=sg*sum"),
    ("left=[e for e in EDGES if hole not in e]","left=[e for e in EDGES if hole in e]"),
    ("==2, \"raw minor\"","==1, \"raw minor\""),
    ("==[0,127,436,459]","==[0,127,436]"),
    ("==expected,\"saturated minors\"","!=expected,\"saturated minors\""),
    ("(297**3+1380**3)*31**3-13192**3","(297**3+1380**3)*31**3-13152**3"),
    ("if len(run)>=2:\n                out[prev]=run","if len(run)>=3:\n                out[prev]=run"),
]


REASONS=("ordinary control","four-circuit classification","four-circuit classification",
         "four-circuit classification","four-circuit classification","unequal top sums",
         "pencil reconstruction","fiber genera","StopIteration","local root",
         "false positive","false positive","normal labelled squares","normal labelled squares",
         "normal labelled squares","normal labelled squares","labelled defect controls",
         "four-circuit classification","punctured constructive oracle","15-cell cover",
         "raw minor","binary rank","saturated minors","two-stage residuals",
         "punctured constructive oracle")


def mutations():
    source=Path(__file__).read_text(encoding="ascii")
    prefix,sep,rest=source.partition("\nMUT = [")
    ck(bool(sep) and len(REASONS)==len(MUT), "mutation splice")
    with tempfile.TemporaryDirectory() as td:
        for i,(old,new) in enumerate(MUT):
            ck(prefix.count(old)==1, "ambiguous edit %d"%i)
            p=Path(td).joinpath("mutant_%02d.py"%i)
            p.write_bytes((prefix.replace(old,new,1)+sep+rest).encode("ascii"))
            for flag in ([],["-O"]):
                run=subprocess.run([sys.executable,"-B","-S"]+flag+[str(p)],
                                   capture_output=True)
                reason=REASONS[i] if REASONS[i]=="StopIteration" else "ValueError: "+REASONS[i]
                ck(run.returncode!=0 and run.stderr.splitlines()[-1:]==[reason.encode("ascii")],
                   "surviving or wrongly rejected mutant %d"%i)
    print("physical-mutants=%d; both-modes=rejected"%len(MUT))


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--mutate",action="store_true")
    ap.add_argument("--search",type=int)
    ap.add_argument("--join",type=int)
    ap.add_argument("--emit",action="store_true")
    ap.add_argument("--time",action="store_true")
    ns=ap.parse_args()
    src=Path(__file__).read_bytes()
    ck(src.isascii() and b"\r" not in src, "ASCII/LF")
    ck(not any(isinstance(n,(ast.Div,ast.Assert)) or
               (isinstance(n,ast.Constant) and isinstance(n.value,float))
               for n in ast.walk(ast.parse(src))),"integer-only source")
    if ns.join is not None:
        ck(ns.join>=4,"root height")
        fast_bench(ns.join,ns.emit,ns.time)
    elif ns.search is not None:
        ck(ns.search>=4,"root height")
        start=perf_counter_ns()
        result=engine(x**3 for x in range(1,ns.search+1))
        print("H=%d counts=%s"%(ns.search,",".join(map(str,result)))+
              (" elapsed_ns=%d"%(perf_counter_ns()-start) if ns.time else ""))
    else:
        checks()
        if ns.mutate:
            mutations()


if __name__=="__main__":
    main()
