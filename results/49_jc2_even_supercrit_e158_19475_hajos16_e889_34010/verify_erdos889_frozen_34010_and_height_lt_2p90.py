# -*- coding: utf-8 -*-
"""Frozen-parent audit, CPython 3.9, standard library only."""
import argparse
import ast
import hashlib
import itertools
import sys
from collections import Counter
from functools import lru_cache
from itertools import product
from math import factorial, gcd, isqrt
from fractions import Fraction
from pathlib import Path

H = 30**7
M = 223092870
CENTERS = (1, 9699691, 38798761, 58198141)
INPUT_SHA = "388af8b2471533b640ecff5ba6b87ea4a0fa7bc72d70ef37abf2083ff471c897"
GATES = (
    (-29,(31,43,449)), (3,(3,11,449)), (3,(3,11,4481)), (-3,(3,37,4481)), (240,(673,2689)),
    (-15,(3,5,433)), (-29,(43,271,449)), (1,(23,31,271)), (-6,(2,3,4481)), (28,(29,113,271)), (6,(2,3,4481))
)
ROWS = {(742,314,348):2, (532,734,768):2, (322,314,348):2, (112,734,768):2,
        (771,498,414):4, (351,498,834):4, (294,744,270):12, (714,744,690):12}
PRIMES = tuple(n for n in range(2,501) if all(n%j for j in range(2,isqrt(n)+1)))


class CheckError(RuntimeError):
    pass


# BEGIN MATH
def parse_rows(raw):
    data = tuple(tuple(map(int,line.split())) for line in raw.splitlines())
    for row in data:
        if len(row) != 4 or not all(0 <= x < 840 for x in row[:3]) or row[3] not in CENTERS:
            raise CheckError("row domain")
    if len(set(data)) != len(data):
        raise CheckError("duplicate row")
    return data


def encode(row):
    return (" ".join(str(x) for x in row) + "\n").encode("ascii")


def distribution(rows,modulus,center):
    return Counter(tuple(n%modulus for n in row[:3]) for row in rows if center is None or row[3]==center)


def tower(row,q):
    u,v,t,r = row
    return ((1+2*u)%q, (1+4*v)%q, (1+2*t)%q) == (0,0,0)


@lru_cache(None)
def residue(a,b,mod):
    base=a%mod
    return pow(base,b,mod)


def primitive(row):
    u,v,t,r = row
    for j in range(2):
        z = v+840*j
        front = H*residue(2,12*u,M)*residue(3,12*z,M)
        for k in range(11):
            y = t+840*k
            if (front*residue(5,12*y,M)-29)%M == r and gcd(gcd(1+2*u,1+4*z),1+2*y) == 1:
                return u,z,y,r
    raise CheckError("no center-compatible primitive lift")


@lru_cache(None)
def group(p,ex):
    pool={1}
    for b in (2,3,5):
        gen=pow(b,ex,p)
        elem=gen
        old=set(pool)
        while elem not in old:
            pool.update((elem*y)%p for y in old)
            elem=elem*gen%p
    return tuple(sorted(pool))


def wmod(row,p,k):
    a,b,c=row
    return residue(2,a*k%(p-1),p)*residue(3,b*k%(p-1),p)*residue(5,c*k%(p-1),p)%p


def local(d,part,x):
    if part==1:
        return 450*x+1
    if part==2:
        return (450*x)**2-450*x+1
    g=gcd(H,abs(d))
    return (H//g)*x+d//g


def support(row,N,d,marks,part):
    k=4 if part else 12
    ss=[]
    small=tuple(pp for pp in PRIMES if pp<=d-10)
    for p in sorted(set(small)|set(marks)):
        if p<=5:
            poss=local(d,part,0)%p==0
        else:
            w=wmod(row,p,k)
            poss=any(local(d,part,w*t)%p==0 for t in group(p,N*k))
        if poss:
            ss.append(p)
    return tuple(ss)


@lru_cache(None)
def binary_codes(q,ss):
    chars=[pow(t,(q-1)//2,q) for t in ss]
    out=[1]
    for v in chars:
        out += [x*v%q for x in out]
    return tuple(out)


@lru_cache(None)
def stable(q,N,k):
    period=N*k
    return all(pow(b,period,q)==1 for b in (2,3,5))


def parity(row,N,d,marks,part):
    ss=support(row,N,d,marks,part)
    k=4 if part else 12
    choices=list(range(2**len(ss)))
    tests=[]
    for q in PRIMES:
        if q<7 or q in ss or not stable(q,N,k):
            continue
        actual=pow(local(d,part,wmod(row,q,k)),(q-1)//2,q)
        codes=binary_codes(q,ss)
        keep=[idx for idx in choices if codes[idx]==actual]
        if len(keep)<len(choices):
            tests.append(q)
        choices=keep
        if not choices:
            return ss,tuple(tests)
    return None


def ticket(row,r,N,d,marks):
    for p in marks:
        if p<=5:
            hit=(d%p==0)
        elif p==23:
            hit=(r+29+d)%23==0
        else:
            hit=stable(p,N,12) and (H*wmod(row,p,12)+d)%p==0
        if not hit:
            return False
    return True


def prove(triple,r,s):
    if min(triple)<=0:
        raise CheckError("zero coordinate outside support guard")
    N=840*s
    tally=Counter()
    seen=set()
    for offsets in product(range(s),repeat=3):
        cell=tuple(u+840*i for u,i in zip(triple,offsets))
        for d,marks in GATES:
            if not ticket(cell,r,N,d,marks):
                continue
            parts=(1,2) if d==240 else (0,)
            cert=[parity(cell,N,d,marks,k) for k in parts]
            if all(v is not None for v in cert):
                seen.update(zip((d,)*len(parts),(marks,)*len(parts),parts,cert))
                tally[(d,marks)]+=1
                break
        else:
            return None
    return tally,seen


def ledger(rows):
    left=[]
    gone=[]
    certs=set()
    tally=Counter()
    for ix,row in enumerate(rows,1):
        tri=row[:3]
        s=ROWS.get(tri)
        result=prove(tri,row[3],s) if s else None
        if result is None:
            left.append(row)
        else:
            counts,trace=result
            tally.update(counts)
            certs.update(trace)
            gone.append((ix,)+row)
    return left,gone,certs,tally


def phase_smoke(limit,level,rows):
    totals=[[4,4,0] for row in rows]
    pcount=1
    for p in range(9,limit+1,4):
        if any(p%k==0 for k in range(2,isqrt(p)+1)):
            continue
        pcount+=1
        e=(p-1)//gcd(p-1,level)
        roots=[x for x in range(1,p) if (2*x*x+2*x+1)%p==0]
        pos={pow(x,e,p) for x in roots}
        neg={pow(-x,e,p) for x in roots}
        quart={pow(y,e,p) for y in range(1,p) if pow(y,6,p)==p-1 and (y*y+1)%p!=0} if p%12==1 else set()
        b=p.bit_length()-1
        lb=693*b+1000*(p-(1<<b))//p
        fee=(1000*p+lb-1)//lb
        for i,row in enumerate(rows):
            w=wmod(row,p,1)
            j=pow(w,e,p)
            totals[i][0]+=fee*(j in pos)
            totals[i][1]+=fee*(j in neg)
            totals[i][2]+=fee*(pow(2*w*w,e,p) in quart)
    return pcount,tuple(max(v[i] for v in totals) for i in range(3))


def log_both(n):
    t=Fraction(n-1,n+1)
    partial=Fraction()
    for j in range(32):
        partial+=Fraction(2,2*j+1)*t**(2*j+1)
    return partial,partial+Fraction(2,65)*t**65*Fraction(1,1-t*t)


def gy_constants():
    eu=Fraction(2718282,1000000)
    ee=sum(Fraction(1,factorial(i)) for i in range(16))+Fraction(17,16*factorial(16))
    u2,u3,u5,u6=(Fraction(i,1000000) for i in (693148,1098613,1609438,1791760))
    logs=all(log_both(n)[1]<u for n,u in zip((2,3,5,6),(u2,u3,u5,u6)))
    l2=log_both(2)[0]>Fraction(693,1000)
    r2=Fraction(2828428,1000000)
    r3=Fraction(5196153,1000000)
    qq=1692*(48*eu*eu)**2*r2*(2*u2)*u2*u3*u5
    qr=1692*(48*eu*eu)**3*r3*u6*u2*(u2*u3*u5)
    small=(2*eu**92*u2)**4 < 2**533 and (u3*u5)**6 < 2**5
    last=341718750**20 < 2**567 and 7+Fraction(533,4)+Fraction(5,6)+Fraction(567,5)<Fraction(509,2)
    return ee<eu and logs and l2 and r2*r2>8 and r3*r3>27, max(qq,qr)<597070000000, small and last


def height(wtwo,wfour,coef):
    numerator=597070000000*coef*max(2*wtwo,wfour)
    return (numerator+7)//8
# END MATH

def check(value,msg):
    if not value:
        raise CheckError(msg)


def check_fixtures(ns):
    parser=ns["parse_rows"]
    row=(742,314,348,1)
    raw=b"742 314 348 1\n"
    check(parser(raw)==(row,),"parse positive")
    for bad in (raw+raw,b"840 314 348 1\n"):
        try:
            parser(bad)
        except CheckError:
            pass
        else:
            raise CheckError("invalid parent accepted")
    check(ns["encode"](row)==raw,"canonical source row")
    check(ns["distribution"]((row,(13,22,9,9699691)),5,1)=={(2,4,3):1},"center histogram")
    check(ns["tower"]((1,2,1,1),3) and ns["tower"]((2,1,2,1),5),"true 3,5 towers")
    check(not ns["tower"]((1,1,1,1),3) and not ns["tower"]((1,2,2,1),3),"false 3 towers")
    check(ns["residue"](3,4,7)==4,"integer power residue")
    check(ns["primitive"]((240,630,264,1))==(240,630,8664,1),"primitive witness")
    check(ns["group"](73,1)==tuple(range(1,73)) and ns["group"](7,1)==tuple(range(1,7)),"smooth subgroup")
    check(ns["wmod"]((13,22,9),43,4)==24,"twelfth/fourth power phases")
    check(tuple(ns["local"](-3,i,2) for i in (0,1,2))==(14579999999,901,809101),"normalized factors")
    S1=(59,83,107,179,227)
    check(ns["support"](row[:3],1680,240,(673,2689),1)==S1,"full possible support")
    check(ns["binary_codes"](11,(3,7,13))==(1,1,10,10,10,10,1,1),"joint character code")
    check(ns["stable"](13,1,12) and not ns["stable"](31,1,12),"all three periods")
    check(ns["parity"](row[:3],1680,240,(673,2689),1)==(S1,(7,11,17,31,41,71)),"contradictory local characters")
    check(ns["ticket"]((294,2424,270),9699691,10080,1,(23,31,271)),"center-dependent ticket")
    result=ns["prove"](row[:3],1,2)
    check(result is not None and sorted(result[0].values())==[4,4] and len(result[1])==3,"full eight lifts, both factors")
    other=(0,240,774,1)
    left,gone,trace,counts=ns["ledger"]((other,row))
    check(left==[other] and gone==[(2,)+row] and len(trace)==3 and sum(counts.values())==8,"line ledger")
    sr=((0,240,774),(742,314,348),(60,670,224),(270,670,224),(87,64,608),(360,480,174))
    check(ns["phase_smoke"](100,840,sr)==(11,(20,24,16)),"field element root check")
    lo,hi=ns["log_both"](3)
    check(lo<Fraction(1098613,1000000) and hi>Fraction(1098612,1000000) and lo<hi,"positive log tail")
    check(ns["gy_constants"]()==(True,True,True),"rational GY receipts")
    check(ns["height"](153,38,689)==15735332047500000 and ns["height"](1,11,5)==4104856250000,"strict integer height")


def check_mutants(src):
    core=src.split("# BEGIN MATH\n",1)[1].split("# END MATH\n",1)[0]
    cases={
        "parse_rows":(("0 <= x < 840","0 <= x <= 840"),("len(set(data)) != len(data)","len(set(data)) > len(data)")),
        "encode":(("in row) +","in row[:-1]) +"),('str(x) for x','str(x+1) for x')),
        "distribution":(("n%modulus for n in row","n%(modulus+1) for n in row"),("center is None or row[3]==center","center is not None or row[3]==center")),
        "tower":(("1+4*v","1+2*v"),("1+2*t)%q","2+2*t)%q")),
        "residue":(("base=a%mod","base=(a+1)%mod"),("pow(base,b,mod)","pow(base,b+1,mod)")),
        "primitive":(("1+4*z","1+2*z"),("12*y,M)-29","12*y,M)+29")),
        "group":(("for b in (2,3,5):","for b in (2,3):"),("pool.update((elem*y)%p for y in old)","pool.add(elem)")),
        "wmod":(("residue(3,b*k%(p-1),p)","residue(3,b%(p-1),p)"),("residue(5,c*k%(p-1),p)","residue(5,(c+1)*k%(p-1),p)")),
        "local":(("return 450*x+1","return 450*x-1"),("**2-450*x+1","**2+450*x+1")),
        "support":(("pp<=d-10","pp<=d-30"),("poss=any(local","poss=all(local")),
        "binary_codes":(("out=[1]","out=[q-1]"),("x*v%q for x in out","x for x in out")),
        "stable":(("all(pow(b,period,q)==1","any(pow(b,period,q)==1"),("period=N*k","period=N")),
        "parity":(("codes[idx]==actual","codes[idx]!=actual"),("choices=keep\n","choices=choices if keep else keep\n")),
        "ticket":(("hit=(r+29+d)%23==0","hit=(r+d)%23==0"),("(H*wmod(row,p,12)+d)%p==0","(H*wmod(row,p,12)-d)%p==0")),
        "prove":(("parts=(1,2) if","parts=(1,) if"),("product(range(s),repeat=3)","product(range(s-1),repeat=3)")),
        "ledger":(("s=ROWS.get(tri)","s=None"),("tally.update(counts)","tally.update(counts.keys())")),
        "phase_smoke":(("(2*x*x+2*x+1)%p==0","(2*x*x+2*x-1)%p==0"),("pow(2*w*w,e,p) in quart","pow(w*w,e,p) in quart")),
        "log_both":(("Fraction(n-1,n+1)","Fraction(n-1,n+2)"),("partial+Fraction(2,65)","partial-Fraction(2,65)")),
        "gy_constants":(("max(qq,qr)<597070000000","max(qq,qr)<500000000000"),("2**533 and (u3*u5)","2**510 and (u3*u5)")),
        "height":(("597070000000*coef","600000000000*coef"),("max(2*wtwo,wfour)","max(wtwo,2*wfour)"))
    }
    tree=ast.parse(core)
    nodes={f.name:f for f in tree.body if isinstance(f,ast.FunctionDef)}
    anchor_list=[old for mutations in cases.values() for old,new in mutations]
    check(len(anchor_list)==len(set(anchor_list)),"reused anchor across mutants")
    check(set(cases)==set(nodes),"AST coverage")
    check_fixtures(globals())
    kills=0
    for name,changes in cases.items():
        f=nodes[name]
        body=ast.get_source_segment(core,f)
        for old,new in changes:
            check(core.count(old)==1 and body.count(old)==1 and old!=new,"nonunique mutation anchor: "+old)
            ns=globals().copy()
            exec(compile(core.replace(old,new),"<math mutant>","exec"),ns)
            try:
                check_fixtures(ns)
            except CheckError:
                kills+=1
            else:
                raise CheckError("surviving mutant: "+old)
    return len(nodes),kills


def check_hygiene(raw,src):
    check(not raw.startswith(b"\xef\xbb\xbf") and b"\r" not in raw and raw.endswith(b"\n"),"encoding/LF")
    check(max(map(len,raw.splitlines()))<=240,"byte width")
    for node in ast.walk(ast.parse(src)):
        check(not isinstance(node,(ast.Assert,ast.Div)),"assert or floating division")
        check(not (isinstance(node,ast.Constant) and isinstance(node.value,float)),"float")
        check(not (isinstance(node,ast.Attribute) and node.attr=="bit_count"),"3.10 method")
        if isinstance(node,ast.BinOp) and isinstance(node.op,ast.Pow):
            check(not (isinstance(node.right,ast.UnaryOp) and isinstance(node.right.op,ast.USub)),"negative power")
        if isinstance(node,ast.Call) and isinstance(node.func,ast.Name) and node.func.id=="pow" and len(node.args)>=2:
            check(not (isinstance(node.args[1],ast.UnaryOp) and isinstance(node.args[1].op,ast.USub)),"negative pow")
    for d,marks in GATES:
        check(-29<=d<=240 and len(set(marks))==len(marks)==(2 if d==240 else 3),"threshold or ticket count")
        for p in marks:
            check(p>max(0,d-10) and all(p%i for i in range(2,isqrt(p)+1)),"invalid marked prime")


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--parents",type=Path,default=Path("parents_34028_frozen.txt"))
    cli.add_argument("--remaining-stdout",action="store_true",help="only print the full canonical remaining parent table")
    args=cli.parse_args()
    own=Path(__file__).read_bytes()
    src=own.decode("utf-8")
    check_hygiene(own,src)
    knobs,kills=check_mutants(src)
    data=args.parents.read_bytes()
    check(hashlib.sha256(data).hexdigest()==INPUT_SHA,"frozen input SHA-256 mismatch")
    rows=parse_rows(data)
    check(b"".join(map(encode,rows))==data,"noncanonical input")
    check(tuple(Counter(r[3] for r in rows)[c] for c in CENTERS)==(10560,10408,4940,8120),"centers")
    check(distribution(rows,3,None)=={(0,0,0):15328,(0,1,2):11668,(1,2,0):7032},"full mod3 histogram")
    check(distribution(rows,5,38798761)=={(1,1,3):2688,(0,0,4):1384,(4,4,0):868},"third center mod5 histogram")
    sizes=tuple(len(distribution(rows,h,None)) for h in (4,5,7,8,12))
    check(sizes==(16,6,49,128,48),"occupied exponent phases")
    for q in (3,5,7):
        check(not any(tower(row,q) for row in rows),"unexpected L-q entire parent")
    lifted=b"".join(encode(primitive(row)) for row in rows)
    ph=hashlib.sha256(lifted).hexdigest()
    check(len(lifted)==650879 and ph=="4b3d928b2eae6452b9707f05c021a98bcb7065cd48e28892c712846e9b1197da","primitive lift archive")
    check(H*(pow(5,110880,M)-1)%M==0,"infinite primitive progression")
    sr=((0,240,774),(742,314,348),(60,670,224),(270,670,224),(87,64,608),(360,480,174))
    check(phase_smoke(5000,840,sr)==(329,(17958,17315,14888)),"independent 5000 finite field check")
    wtwo=11425602317556+538482516586
    wfour=8207977646518+1705761884904
    upper=height(wtwo,wfour,687)
    check(height(wtwo,wfour,691)==1234021681789381070635000000 < 2**90,"high band decrease")
    check(2**89 < upper==1226878285657459906695000000 < 2**90,"final global height")
    left,gone,certs,tally=ledger(rows)
    out=b"".join(map(encode,left))
    lh=hashlib.sha256(out).hexdigest()
    gh=hashlib.sha256(b"".join(map(encode,gone))).hexdigest()
    check(lh=="0815ba188a6e2c52f717b2b76b8149ba86db8c99c48ca5baa7c9d5e0802be21d","remaining table")
    check(gh=="cd4cf6f2d876c82ec88f189a005cf09657f154275c1bef53cefe1ecf923fe3c8","removed table")
    check(len(gone)==18 and len(certs)==12 and sum(tally.values())==3808,"certified full lifts")
    if args.remaining_stdout:
        sys.stdout.buffer.write(out)
        return
    print("parents=34028 removed=18 by_center=6,8,0,4 remaining=34010")
    print("remaining_sha256="+lh+" removed_1based_sha256="+gh)
    print("tower_3,5,7=0,0,0 primitive_witnesses=34028 sha256="+ph)
    print("verified_lifts=3808 certificate_shapes=12 production_functions=%s killed_mutants=%s"%(knobs,kills))
    print("height_local_smoke=5000 weights=17958,17315,14888; full_weights_source=training_engine")
    print("split9_weight_bounds=%s,%s strict_T_lt=%s"%(wtwo,wfour,upper))
    print("removed_rows="+",".join(str(r[0]) for r in gone))


if __name__=="__main__":
    main()
