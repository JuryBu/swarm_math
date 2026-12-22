from math import gcd, isqrt
from collections import Counter,defaultdict
from functools import lru_cache
S7_T=7920
def s7_ptest(p):return all(p%d for d in range(2,isqrt(p)+1))
S7_P=[p for p in range(2,27001) if s7_ptest(p)]
@lru_cache(None)
def s7_fixed(S7_T):return tuple(p for p in S7_P if p>3 and pow(2,S7_T,p)==pow(3,S7_T,p)==1)
def s7_sat(d,ps):
    if not d:return False
    d=abs(d)
    for p in ps:
        while d%p==0:d//=p
    return d==1
def s7_find_base(S7_T, short):
    old = tuple((n,(-n)%6) for n in initial(short)[1])
    M=223092870
    p=S7_P[:9]
    a=[pow(2,i,M) for i in range(S7_T+1)]
    b=[pow(3,i,M) for i in range(S7_T+1)]
    index=defaultdict(list)
    for n,x in old:index[n+x].append((n,x))
    templates={i:[] for i in index}
    for i in range(1,61):
        for j in range(1,61):
            m=a[i]*b[j]%30030
            if m in templates:templates[m].append((i,j))
    out=[]
    old_bad=defaultdict(Counter)
    for m0,v in templates.items():
        for n,x in index[m0]:
            maxD=short-1-x
            dlist=range(-x,maxD+23)
            good=set()
            for m in range(m0,M,30030):
                for d in dlist:
                    w=sum((m+d)%p1==0 and p1>max(0,d-maxD) for p1 in p)
                    if w>=3 or (w==2 and s7_sat(d,p)):break
                else:good.add(m)
            for i,j in v:
                for k in range(i,S7_T+1,60):
                    for l in range(j,S7_T+1,60):
                        old_bad[n]['before']+=1
                        if a[k]*b[l]%M in good:
                            old_bad[n]['after']+=1;out.append((n,x,k,l))
    return out,old_bad
def s7_val2(x):
    while x%2==0:x//=2
    return x
@lru_cache(None)
def s7_ls(n,ps):return sum(1<<j for j,p in enumerate(ps) if pow(n%p,(p-1)//2,p)==p-1)
def s7_impossible(vals,qs,allowed):
    mask=sum(1<<j for j,p in enumerate(qs) if vals.get(p,0))
    target=sum(1<<j for j,p in enumerate(qs) if sqflags(p)[vals.get(p,0)%p])
    piv={}
    for p in allowed:
        v=s7_ls(p,qs)&mask
        while v:
            j=v.bit_length()
            if j not in piv:piv[j]=v;break
            v^=piv[j]
    while target:
        j=target.bit_length()
        if j not in piv:return True
        target^=piv[j]
    return False
@lru_cache(None)
def sqflags(p):
    a=bytearray(b'\x01'*p)
    for k in range(p//2+1):a[k*k%p]=0
    return bytes(a)
@lru_cache(None)
def circle(q,p):
    v=q%p; a=[1]
    while v!=1:a.append(v);v=v*q%p
    return tuple(a)
def mres(a,b,p):
    A=circle(2,p); B=circle(3,p)
    return A[a%len(A)]*B[b%len(B)]%p
def s7_ordinary(a,b,x,short,S7_T):
    qs=s7_fixed(S7_T)
    res={2:0,3:0};res.update((p,mres(a,b,p)) for p in qs)
    k0=short-1-x
    cols=defaultdict(list)
    for p,r in res.items():
        for d in range((-r+x)%p-x,min(350,p+k0),p):cols[d].append(p)
    if any(len(z)>=3 for z in cols.values()):return "ordinary"
    for d,z in cols.items():
        if len(z)!=2:continue
        allow=z+[p for p in S7_P[:bisect_right(S7_P,d-k0)] if (p not in res or (res[p]+d)%p==0)]
        if s7_impossible({p:(res[p]+d)%p for p in qs},qs,allow):return "char"
    return None
def s7_cyclo(a,b,x,short,S7_T):
    if (a-1)%6 or (b-1)%6:return None
    k=6-(short-1-x)
    # For >=3 distinct order witnesses, the first (order 4) may now be ineligible.
    s=s7_val2(gcd(gcd(a-1,b-1),S7_T))
    if sum(s % d == 0 and 4*d+1 > k for d in range(1, s+1, 2)) >= 3:
        return "zsig"
    qs=s7_fixed(S7_T//3)
    R={p:pow(2,(a-1)//3,p)*pow(3,(b-1)//3,p)%p for p in qs}
    # This uses an unconditionally >4 second factor, and missing p=5 for first when k>=5.
    second={p:(y*y-y+1)%p for p,y in R.items()}
    first={p:(y+1)%p for p,y in R.items()}
    if k>=5: # second already always contributes; first can be declared only via support over primes <=k.
        first_yes=[p for p,z in first.items() if p>k and z==0]
        if len(first_yes)>=2:return "cyclo"
        # if 1 known and no additional, first only supported by 2,5,p; second always disjoint and eligible (order12).
        if first_yes and s7_impossible(first,qs,[2,3,5]+first_yes):return "cyclo2"
        # if second has 2 and first is not <=k smooth, or second has 3 known.
        y=[p for p,z in second.items() if p>k and z==0]
        if len(y)>=3:return "cyclo"
        if len(y)>=2 and (first_yes or s7_impossible(first,qs,[2,3,5])):return "cyclo2"
    elif k<=4:
        for f in (first,second):
            y=[p for p,z in f.items() if z==0]
            if len(y)>=2:return "cyclo"
            if y and s7_impossible(f,qs,[2]+y):return "cyclo2"
    return None

def s7_ff(w):return (w*w-2*w+2,w*w+2*w+2,w**4-2*w**3+2*w*w-4*w+4,w**4+2*w**3+2*w*w+4*w+4)
@lru_cache(None)
def s7_poss(p,e):
    gs=(pow(2,e,p),pow(3,e,p))
    b=[1];seen={1}
    for x in b:
        for y in gs:
            z=x*y%p
            if z not in seen:seen.add(z);b.append(z)
    return tuple({i*h%p for i in range(p) if s7_ff(i)[k]%p==0 for h in b} for k in range(4))
def s7_aur(a,b,x,short,S7_T):
    # m=h u^12; evaluate large-offset 64h; check root possibility for all small p.
    aa=1+(a-1)%12;bb=1+(b-1)%12
    h=2**aa*3**bb
    if h!=6:return None
    e=S7_T//12
    k=64*h-(short-1-x)
    ps=[p for p in S7_P if 5<=p<=k]
    qs=s7_fixed(e)
    now={p:pow(2,(a-aa)//12,p)*pow(3,(b-bb)//12,p)%p for p in set(ps+list(qs))}
    good=0
    for i in range(4):
        vals={p:s7_ff(now[p])[i]%p for p in qs}
        if any(p>k and z==0 for p,z in vals.items()):good+=1;continue
        cand=[2,3]+[p for p in ps if now[p] in s7_poss(p,e)[i]]
        if s7_impossible(vals,qs,cand):good+=1
    if good>=3:return "aur"
    return None

def s7_spec(a,b,x,w,S7_T):
    j1,j2=(a-1)%12+1,(b-1)%12+1
    if j1!=j2:return None
    if j1==7:
        # m≡6936 mod 30030 implies m+6≡2 mod 5. Three factors odd, 1 mod 3, all >1.
        if (pow(2,a,5)*pow(3,b,5)+6)%5 and 6-(w-1-x)<=5:
            return 'triple6'
    if j1==9:
        e=S7_T//12; qs=s7_fixed(e)
        for A, B, power, shift in ((108, 18, 2, 8),):
            k=shift-(w-1-x)
            def trip(z):
                v = A*z**4+1
                return (v-B*z**power, v, v+B*z**power)
            def may(p,j):
                wp=pow(2,(a-9)//12,p)*pow(3,(b-9)//12,p)%p
                gs=pow(2,e,p),pow(3,e,p); vals=[wp]; seen={wp}
                for v in vals:
                    if trip(v)[j]%p==0:return True
                    for g in gs:
                        z=v*g%p
                        if z not in seen:seen.add(z);vals.append(z)
                return False
            target={p:trip(pow(2,(a-9)//12,p)*pow(3,(b-9)//12,p)%p) for p in qs}
            successes=[]
            for j in range(3):
                vals={p:z[j]%p for p,z in target.items()}
                if any(p>k and v==0 for p,v in vals.items()):
                    successes.append(True);continue
                allowed=[2,3]+[p for p in S7_P if 5<=p<=k and may(p,j)]
                successes.append(s7_impossible(vals,qs,allowed) or (shift==8 and not (set(allowed)-{2,3})))
            if all(successes):return 'triple8'
    return None

from math import prod
from itertools import product
import ast
import hashlib
import sys
from pathlib import Path

C40=6313843404
MOD40=223092870
BASE40=(1,9699691,24272431,38798761,58198141,93933841,103633531,152131981)

def powers40(p,bound):
    a=1
    while a<=bound:
        yield a
        a*=p

def witness40(v,k,r):
    count=0
    for p in S7_P:
        if v%p==0:
            count+=int(p>k)
            while v%p==0:
                v//=p
        if count>=r or (count==r-1 and v>1 and p>=k):
            return True
        if v<=1:
            break
    return False

def exact_low(start,width,r):
    for b in range(start,start+width):
        k=0
        while (k+1)**r<=b+k:
            v=b+k
            votes=0
            for p in S7_P:
                if p*p>v:
                    votes+=int(v>1 and v>k)
                    break
                if v%p==0:
                    votes+=int(p>k)
                    while v%p==0:v//=p
            if votes>=r:return False
            k+=1
    return True

def patch_width(width,start,cap):
    seen=0
    largest=-1
    for a in powers40(2,(cap+5)//6):
        for b in powers40(3,(cap+5)//(6*a)):
            m=6*a*b
            for n in range(max(start,m-5),min(cap,m)+1):
                seen+=1
                for j in range(width+5):
                    k=max(0,j-width+1)
                    if witness40(n+j,k,3):
                        largest=max(largest,k)
                        break
                else:raise ValueError(('finite_width',width,n))
    return seen,largest

def initial(width):
    ps=(2,3,5,7,11,13)
    eligible=set()
    for a in range(1,61):
        for b in range(1,61):
            eligible.add(pow(2,a,30030)*pow(3,b,30030)%30030)
    winners=[]
    raw=0
    for n in range(30030):
        c=(-n)%6
        for j in range(width+12):
            k=max(0,j-width+1)
            votes=sum((n+j)%p==0 and p>k for p in ps)
            if votes>=3 or (votes==2 and s7_sat(j-c,ps)):
                break
        else:
            raw+=1
            if (n+c)%30030 in eligible:
                winners.append(n)
    return raw,tuple(winners)


from bisect import bisect_right
from math import comb
CAT={
(1, 1):(
    (6, 6, ((1, 0, 0, 0, 1), (1, 0, 0, 0, -1, 0, 0, 0, 1))),
    (24, 6, ((2, 0, 0, -2, 0, 0, 1), (2, 0, 0, 2, 0, 0, 1))),
    (48, 6, ((2, 0, 0, 0, 1), (4, 0, 0, 0, -2, 0, 0, 0, 1))),
    (162, 6, ((3, 0, -3, 0, 1), (3, 0, 0, 0, 1), (3, 0, 3, 0, 1))),
    (384, 6, ((2, -2, 1), (2, 2, 1), (4, -4, 2, -2, 1), (4, 4, 2, 2, 1))),
),
(7, 7):(
    (6, 6, ((1, -6, 18, -36, 36), (1, 0, 0, 0, 36), (1, 6, 18, 36, 36))),
    (48, 48, ((1, 0, 0, 0, 18), (1, 0, 0, 0, -18, 0, 0, 0, 324))),
    (54, 54, ((1, 0, 0, -12, 0, 0, 72), (1, 0, 0, 12, 0, 0, 72))),
    (162, 162, ((1, 0, -6, 0, 12), (1, 0, 0, 0, 12), (1, 0, 6, 0, 12))),
),
(3, 3):(
    (-1, 1, ((-1, 0, 0, 0, 6), (1, 0, 0, 0, 6, 0, 0, 0, 36))),
    (1, 1, ((1, 0, 0, 0, 6), (1, 0, 0, 0, -6, 0, 0, 0, 36))),
    (8, 8, ((1, 0, -3, 0, 3), (1, 0, 0, 0, 3), (1, 0, 3, 0, 3))),
    (27, 27, ((1, 0, 0, 0, 2), (1, 0, 0, 0, -2, 0, 0, 0, 4))),
    (54, 54, ((1, 0, 0, -2, 0, 0, 2), (1, 0, 0, 2, 0, 0, 2))),
    (64, 8, ((2, 0, 0, 0, 3), (4, 0, 0, 0, -6, 0, 0, 0, 9))),
),
(9, 9):(
    (-1, 1, ((-1, 0, 0, 0, 216), (1, 0, 0, 0, 216, 0, 0, 0, 46656))),
    (1, 1, ((1, 0, 0, 0, 216), (1, 0, 0, 0, -216, 0, 0, 0, 46656))),
    (8, 8, ((1, 0, -18, 0, 108), (1, 0, 0, 0, 108), (1, 0, 18, 0, 108))),
    (24, 24, ((1, 0, 0, -36, 0, 0, 648), (1, 0, 0, 36, 0, 0, 648))),
    (27, 27, ((1, 0, 0, 0, 72), (1, 0, 0, 0, -72, 0, 0, 0, 5184))),
    (64, 64, ((1, 0, 0, 0, 54), (1, 0, 0, 0, -54, 0, 0, 0, 2916))),
    (216, 216, ((1, -6, 18, -36, 36), (1, 0, 0, 0, 36), (1, 6, 18, 36, 36))),
),
(9, 5):(
    (9, 9, ((1, 0, 0, 0, 24), (1, 0, 0, 0, -24, 0, 0, 0, 576))),
    (24, 24, ((1, 0, 0, -12, 0, 0, 72), (1, 0, 0, 12, 0, 0, 72))),
    (72, 72, ((1, 0, -6, 0, 12), (1, 0, 0, 0, 12), (1, 0, 6, 0, 12))),
),
(3, 11):(
    (9, 9, ((1, 0, 0, 0, 54), (1, 0, 0, 0, -54, 0, 0, 0, 2916))),
    (54, 54, ((1, 0, 0, -18, 0, 0, 162), (1, 0, 0, 18, 0, 0, 162))),
    (72, 72, ((1, 0, -9, 0, 27), (1, 0, 0, 0, 27), (1, 0, 9, 0, 27))),
),
(11, 11):(
    (36, 36, ((1, 0, 0, 0, 216), (1, 0, 0, 0, -216, 0, 0, 0, 46656))),
    (54, 54, ((1, 0, 0, -72, 0, 0, 2592), (1, 0, 0, 72, 0, 0, 2592))),
    (288, 288, ((1, 0, -18, 0, 108), (1, 0, 0, 0, 108), (1, 0, 18, 0, 108))),
),
(11, 7):(
    (12, 12, ((1, 0, 0, 0, 72), (1, 0, 0, 0, -72, 0, 0, 0, 5184))),
    (54, 54, ((1, 0, 0, -24, 0, 0, 288), (1, 0, 0, 24, 0, 0, 288))),
    (96, 96, ((1, -6, 18, -36, 36), (1, 0, 0, 0, 36), (1, 6, 18, 36, 36))),
),
}
CAT.update({
(6, 8):(
    (-4, 4, ((-1, 0, 0, 18), (1, 0, 0, 18), (1, 0, 0, 0, 0, 0, 324))),
    (-1, 1, ((-1, 0, 0, 0, 0, 0, 648), (1, 0, 0, 0, 0, 0, 648))),
    (1, 1, ((1, 0, 0, -36, 0, 0, 648), (1, 0, 0, 36, 0, 0, 648))),
    (9, 9, ((1, -6, 18, -36, 36), (1, 0, 0, 0, 36), (1, 6, 18, 36, 36))),
    (16, 16, ((1, 0, 0, -18, 0, 0, 162), (1, 0, 0, 18, 0, 0, 162))),
    (72, 72, ((1, 0, 0, 0, 18), (1, 0, 0, 0, -18, 0, 0, 0, 324))),
    (81, 81, ((1, 0, 0, -12, 0, 0, 72), (1, 0, 0, 12, 0, 0, 72))),
    (243, 243, ((1, 0, -6, 0, 12), (1, 0, 0, 0, 12), (1, 0, 6, 0, 12))),
),
(5, 1):(
    (12, 12, ((1, 0, 0, 0, 2), (1, 0, 0, 0, -2, 0, 0, 0, 4))),
    (24, 24, ((1, 0, 0, -2, 0, 0, 2), (1, 0, 0, 2, 0, 0, 2))),
    (96, 96, ((1, 0, 0, 0, 1), (1, 0, 0, 0, -1, 0, 0, 0, 1))),
),
(5, 3):(
    (-4, 4, ((-1, 0, 0, 0, 6), (1, 0, 0, 0, 6, 0, 0, 0, 36))),
    (4, 4, ((1, 0, 0, 0, 6), (1, 0, 0, 0, -6, 0, 0, 0, 36))),
    (32, 32, ((1, 0, -3, 0, 3), (1, 0, 0, 0, 3), (1, 0, 3, 0, 3))),
),
(4, 10):(
    (-4, 4, ((-1, 0, 0, 0, 0, 0, 486), (1, 0, 0, 0, 0, 0, 486))),
    (-1, 1, ((-1, 0, 0, 0, 0, 0, 972), (1, 0, 0, 0, 0, 0, 972))),
    (6, 6, ((1, 0, 0, 0, 54), (1, 0, 0, 0, -54, 0, 0, 0, 2916))),
    (36, 36, ((1, 0, 0, -18, 0, 0, 162), (1, 0, 0, 18, 0, 0, 162))),
    (48, 48, ((1, 0, -9, 0, 27), (1, 0, 0, 0, 27), (1, 0, 9, 0, 27))),
),
(4, 6):(
    (-4, 4, ((-1, 0, 0, 0, 0, 0, 54), (1, 0, 0, 0, 0, 0, 54))),
    (-2, 2, ((-1, 0, 0, 0, 18), (1, 0, 0, 0, 18, 0, 0, 0, 324))),
    (-1, 1, ((-1, 0, 0, 0, 0, 0, 108), (1, 0, 0, 0, 0, 0, 108))),
    (2, 2, ((1, 0, 0, 0, 18), (1, 0, 0, 0, -18, 0, 0, 0, 324))),
    (16, 16, ((1, 0, 0, 0, 9), (1, 0, 0, 0, -9, 0, 0, 0, 81))),
    (36, 36, ((1, 0, 0, -6, 0, 0, 18), (1, 0, 0, 6, 0, 0, 18))),
    (54, 54, ((1, 0, 0, 0, 6), (1, 0, 0, 0, -6, 0, 0, 0, 36))),
),
(10, 4):(
    (-4, 4, ((-1, 0, 0, 12), (1, 0, 0, 12), (1, 0, 0, 0, 0, 0, 144))),
    (-1, 1, ((-1, 0, 0, 0, 0, 0, 288), (1, 0, 0, 0, 0, 0, 288))),
    (1, 1, ((1, 0, 0, -24, 0, 0, 288), (1, 0, 0, 24, 0, 0, 288))),
    (6, 6, ((1, 0, 0, 0, 24), (1, 0, 0, 0, -24, 0, 0, 0, 576))),
    (16, 16, ((1, 0, 0, -12, 0, 0, 72), (1, 0, 0, 12, 0, 0, 72))),
    (48, 48, ((1, 0, -6, 0, 12), (1, 0, 0, 0, 12), (1, 0, 6, 0, 12))),
    (81, 81, ((1, 0, 0, -8, 0, 0, 32), (1, 0, 0, 8, 0, 0, 32))),
),
(1, 11):(
    (18, 18, ((1, 0, -9, 0, 27), (1, 0, 0, 0, 27), (1, 0, 9, 0, 27))),
),
(8, 10):(
    (-4, 4, ((-1, 0, 0, 0, 0, 0, 1944), (1, 0, 0, 0, 0, 0, 1944))),
    (-1, 1, ((-1, 0, 0, 0, 0, 0, 3888), (1, 0, 0, 0, 0, 0, 3888))),
    (12, 12, ((1, 0, -18, 0, 108), (1, 0, 0, 0, 108), (1, 0, 18, 0, 108))),
    (36, 36, ((1, 0, 0, -36, 0, 0, 648), (1, 0, 0, 36, 0, 0, 648))),
    (96, 96, ((1, 0, 0, 0, 54), (1, 0, 0, 0, -54, 0, 0, 0, 2916))),
    (324, 324, ((1, -6, 18, -36, 36), (1, 0, 0, 0, 36), (1, 6, 18, 36, 36))),
),
})
@lru_cache(None)
def roots(f,p):
 return tuple(i for i in range(p) if poly(f,i,p)==0)
def poly(f,x,p):
 y=0
 for a in reversed(f): y=(y*x+a)%p
 return y
@lru_cache(None)
def poss(f,p,e):
 R=roots(f,p)
 if not R:return frozenset()
 if p<=3:return frozenset(range(p))
 gs=pow(2,e,p),pow(3,e,p)
 V=set(R);Q=list(R)
 for x in Q:
  for g in gs:
   y=x*g%p
   if y not in V:Q.append(y);V.add(y)
 return frozenset(V)
@lru_cache(None)
def pow0(q,a,p):return pow(q,a,p)
@lru_cache(None)
def small(f,k,e):
 return tuple((p,b) for p in S7_P[:bisect_right(S7_P,k)] for b in [poss(f,p,e)] if b)
@lru_cache(None)
def smoothbin(f):
 return len([v for v in f if v])==2 and s7_sat(f[0],S7_P[:9]) and s7_sat(f[-1],S7_P[:9])
def analyse(n,c,a,b,T,w=6):
 i,j=(a-1)%12+1,(b-1)%12+1
 e=T//12; A=(a-i)//12;B=(b-j)//12; u=w-1-c
 Q=s7_fixed(e)
 rs={}
 def rr(p):
  if p not in rs:rs[p]=pow0(2,A,p)*pow0(3,B,p)%p
  return rs[p]
 for d,content,fs in CAT[i,j]:
  if d< -c:continue
  k=max(0,d-u)
  votes=sum(content%p==0 and p>k for p in (2,3))
  for pos,f in enumerate(fs):
   vals={p:poly(f,rr(p),p) for p in Q}
   known=[p for p,v in vals.items() if p>k and not v]
   votes+=len(known)
   if votes>=3:return d
   candidates=[p for p,v in small(f,max(3,k),e) if p<=3 or rr(p) in v]
   S=candidates+known
   if not S or (smoothbin(f) and max(S)<=23) or s7_impossible(vals,Q,S):votes+=1
   if votes>=3:return d
 return None
def lattice_bound(k):
    wheel=4620
    rem=[v for v in range(1,wheel+1,4) if gcd(v,1155)==1]
    quo,part=divmod(k,wheel)
    t=3+quo*len(rem)+sum(v<=part for v in rem)-1
    L=k.bit_length()
    E=1+5*(t+3)+5*t.bit_length()+t*L.bit_length()
    J=E+(16*(E+8)).bit_length()
    return t,E,J

def rough_factors(x,t):
    rows=[x+1]
    y=x
    for _ in range(t):
        rows.append(y*y-y+1)
        y=y**3
    return tuple(rows)

def finite_patch(w,lo,cap,unfiltered,jcap):
    residues=set(initial(w)[1])
    found=Counter()
    for p2 in powers40(2,(cap+5)//6):
        for p3 in powers40(3,(cap+5)//(6*p2)):
            m=6*p2*p3
            for c in range(6):
                n=m-c
                if not lo<=n<=cap or (n>unfiltered and n%30030 not in residues):continue
                for j in range(jcap+1):
                    k=max(0,j-w+1)
                    if witness40(n+j,k,3):
                        found[k]+=1
                        break
                else:raise ValueError(('no finite witness',w,n))
    return tuple(sorted(found.items()))

def shifted_coeff(f,r):
    return tuple(sum(comb(k,j)*f[k]*r**(k-j) for k in range(j,len(f))) for j in range(len(f)))

def catalog_ok():
    total=0;top=0
    for (a,b),rows in CAT.items():
        h=2**a*3**b
        for d,s,fs in rows:
            if not s7_sat(d,(2,3)) or not s7_sat(s,(2,3)):return False,0
            for x in range(13):
                if s*prod(sum(v*x**j for j,v in enumerate(f)) for f in fs)!=h*x**12+d:return False,0
            if sum(len(f)-1 for f in fs)!=12:return False,0
            for f in fs:
                sh=shifted_coeff(f,2)
                if sh[0]<=1 or min(sh)<0:return False,0
                if smoothbin(f):
                    deg=len(f)-1
                    if 12%deg:return False,0
                    top=max(top,h*(C40*abs(f[0]))**(12//deg))
            total+=1
    return total,top

def lifted(rows,T,factor):
    for n,c,a,b in rows:
        for i in range(factor):
            for j in range(factor):
                yield n,c,a+T*i,b+T*j

def one_level(rows,T,factor,first,w=6):
    rem=[]; counts=Counter(); modes=Counter()
    for n,c,a,b in lifted(rows,T,factor):
        H=T*factor
        reason=s7_ordinary(a,b,c,w,H)
        if first:
            reason=reason or s7_cyclo(a,b,c,w,H) or s7_aur(a,b,c,w,H) or s7_spec(a,b,c,w,H)
        if not reason:
            d=analyse(n,c,a,b,H,w)
            if d is not None:
                reason='split:%d'%d
                modes[max(0,d-(w-1-c))]+=1
        if reason=='aur':modes[384-(w-1-c)]+=1
        counts[reason]+=1
        if reason is None:rem.append((n,c,a,b))
    return rem,counts,modes

def replay_width(width):
    T=7920
    rows=s7_find_base(T,width)[0]
    labels=initial(width)[1]
    return cover(rows,T,labels,(1,2,3,5,2),width)

def cover(rows,T,labels,factors,w=6):
    def vector(rows):
        r=Counter(n for n,c,a,b in rows)
        return tuple(r[n] for n in labels)
    stats=[vector(rows)]; reasons=[]; detail=[];last=(); used=Counter()
    for factor in factors:
        first=not reasons
        rows,cnt,km=one_level(rows,T,factor,first,w)
        T*=factor
        stats.append(vector(rows));reasons.append(tuple(sorted((str(k),v) for k,v in cnt.items())))
        detail.append((T,len(rows)))
        used.update(km)
        if len(rows)==(4 if w==6 else 16):last=tuple(sorted(rows))
    return tuple(stats),tuple(reasons),tuple(detail),last,max(used,default=0)

def tail40_roots():
    return (1,9699691,38798761,58198141,93933841,103633531,152131981)

def cosets40():
    mod=MOD40//30
    mult=[pow(p,12,mod) for p in (2,3,5)]
    Q=[1];seen={1}
    for x in Q:
        for g in mult:
            y=x*g%mod
            if y not in seen:seen.add(y);Q.append(y)
    labels=defaultdict(list)
    for root in tail40_roots():
        for y in Q:labels[(root+29)*y%mod].append(root)
    bucket=defaultdict(list)
    for a,b,c in product(range(1,13),repeat=3):
        r=2**a*3**b*5**c%mod
        for root in labels[r]:bucket[(a,b,c)].append(root)
    return len(Q),tuple((key,tuple(rr)) for key,rr in sorted(bucket.items()))

def samecolumn40(n):
    columns=[[] for j in range(40)]
    for p in S7_P:
        for j in range((-n)%p,40,p):
            rows=columns[j];rows.append(p)
            if len(rows)>=4:return j
            if len(rows)==3:
                v=n+j
                for t in rows:
                    while v%t==0:v//=t
                if v>1:return j
    return None

def mid40(cap,lo,forms):
    counts=Counter();maxj=0
    rootset=set(tail40_roots())
    def seq(p,v):
        step=p**12;u=p**v
        while u<=cap+29:yield u;u*=step
    for (i,j,l),roots in forms:
        cs=list(seq(5,l))
        cr=[z%MOD40 for z in cs]
        for pa in seq(2,i):
            for pb in seq(3,j):
                ab=pa*pb
                top=bisect_right(cs,(cap+29)//ab)
                if not top:break
                abr=ab%MOD40
                for t in range(top):
                    root=(abr*cr[t]-29)%MOD40
                    if root not in roots:continue
                    n=ab*cs[t]-29
                    if n<lo:continue
                    ix=samecolumn40(n)
                    if ix is None:raise ValueError(('40-finite',n))
                    counts[root]+=1;maxj=max(maxj,ix)
    return tuple(counts[r] for r in sorted(rootset)),maxj

# END COMPUTATIONAL CORE
S7_MUTATIONS=(
    ('p>3 and pow(2,S7_T,p)', 'p>23 and pow(2,S7_T,p)', 's7_fixed(660)'),
    ('while d%p==0:d//=p', 'if d%p==0:d//=p', 's7_sat(18,(2,3))'),
    ('if w>=3 or (w==2 and s7_sat(d,p))', 'if w>=4 or (w==2 and s7_sat(d,p))', 'len(s7_find_base(60,6)[0])'),
    ('while x%2==0:x//=2', 'while x%4==0:x//=2', 's7_val2(20)'),
    ('==p-1)\ndef s7_impossible', '==1)\ndef s7_impossible', 's7_ls(2,(5,7,13))'),
    ('v=s7_ls(p,qs)&mask', 'v=s7_ls(p+2,qs)&mask', 's7_impossible({5:2},(5,),[2])'),
    ('if any(len(z)>=3 for z in cols.values())', 'if any(len(z)>=4 for z in cols.values())', 's7_ordinary(1,361,5,7,7920)'),
    ('if len(z)!=2:continue', 'if len(z)!=3:continue', 's7_ordinary(1,2701,5,7,7920)'),
    ('4*d+1 > k for d in range', '4*d+1 > k+10000 for d in range', 's7_cyclo(1,1,5,7,7920)'),
    ('if (a-1)%6 or (b-1)%6', 'if (a-1)%18 or (b-1)%18', 's7_cyclo(13,577,5,7,7920)'),
    ('w*w-2*w+2,w*w+2*w+2', 'w*w-2*w+1,w*w+2*w+2', 's7_ff(2)'),
    ('gs=(pow(2,e,p),pow(3,e,p))', 'gs=(pow(2,e,p),1)', 'tuple(s7_poss(p,e) for p in (5,7,11,13,17,19,23,29,31) for e in (1,2,3,4,6,12))'),
    ('if good>=3:return "aur"', 'if good>=4:return "aur"', 's7_aur(1,361,5,7,7920)'),
    ('6-(w-1-x)<=5', '6-(w-1-x)<5', 's7_spec(7,1699,5,7,7920)'),
    ("if all(successes):return", "if sum(successes) >= 4:return", "s7_spec(9,645,5,7,7920)"),
)
EXTRA=(
    ('if d< -c:continue', 'if d<= -1:continue', 'analyse(16591,5,3,3,7920)'),
    ('votes+=len(known)', 'votes+=len(known)+1', 'analyse(4621,5,11,11,7920)'),
    ('if votes>=3:return d\n   candidates', 'if votes>=2:return d\n   candidates', 'analyse(7351,5,3251,5939,7920)'),
    ('max(S)<=23', 'max(S)<=1', 'analyse(16591,5,3,3,7920)'),
    ('or s7_impossible(vals,Q,S):votes+=1', 'or False:votes+=1', 'analyse(4621,5,128363,17147,475200)'),
    ('for a in reversed(f): y=(y*x+a)%p', 'for a in f: y=(y*x+a)%p', 'poly((1,2,4),7,13)'),
    ('if poly(f,i,p)==0', 'if poly(f,i,p)==1', 'roots((1,0,1),13)'),
    ('if not R:return frozenset()', 'if not R:return frozenset(range(p))', 'poss((1,0,1),3,660)'),
    ('return y\n@lru_cache(None)\ndef poss', 'return (y+1)%p\n@lru_cache(None)\ndef poss', 'poly((1,2,4),7,13)'),
    ('bisect_right(S7_P,k)', 'bisect_right(S7_P,k-1)', 'small((1,0,1),13,60)'),
    ('s7_sat(f[-1],S7_P[:9])', 's7_sat(f[-1],S7_P[:3])', 'smoothbin((1,0,7))'),
    ('len([v for v in f if v])==2', 'len([v for v in f if v])>=2', 'smoothbin((1,1,1))'),
    ('T*factor\n        reason', 'T\n        reason', 'one_level(((4621,5,128363,17147),),237600,2,False)'),
    ('if reason is None:rem.append', 'if reason is not None:rem.append', 'one_level(((4621,5,128363,17147),),237600,2,False)'),
    ('for i in range(factor):', 'for i in range(1,factor):', 'tuple(lifted(((1,5,1,1),),7920,2))'),
    ('b+T*j', 'b+T*i', 'tuple(lifted(((1,5,1,1),),7920,2))'),
    ('counts[reason]+=1', 'counts[reason]+=2', 'one_level(((4621,5,128363,17147),),237600,2,False)'),
    ('modes[max(0,d-(w-1-c))]+=1', 'modes[max(0,d-(w-1-c))+1]+=1', 'one_level(((4621,5,128363,17147),),237600,2,False)'),
    ('found[k]+=1', 'found[k]+=2', 'finite_patch(5,4373,20000,20000,55)'),
    ('n>unfiltered and n%30030', 'n>=unfiltered and n%30030', 'finite_patch(6,214,214,214,55)'),
    ('while a<=bound:', 'while a<bound:', 'tuple(powers40(5,125))'),
    ('if count>=r or', 'if count>=r-1 or', 'witness40(2*3*7,3,2)'),
    ('count+=int(p>k)', 'count+=int(p>=k)', 'witness40(2*3*7,3,2)'),
    ('for b in range(start,start+width):', 'for b in range(start,start+width-1):', 'exact_low(211,9,3)'),
    ('votes+=int(v>1 and v>k)', 'votes+=int(v>1 and v>k+500)', 'tuple(exact_low(n,1,3) for n in range(20,90))'),
    ('c=(-n)%6', 'c=(-n)%5', 'initial(5)'),
    ('votes==2 and s7_sat(j-c,ps)', 'votes==2 and s7_sat(j+c,ps)', 'initial(6)'),
    ('if gcd(v,1155)==1', 'if gcd(v,105)==1', 'lattice_bound(1910)'),
    ('3+quo*len(rem)', '4+quo*len(rem)', 'lattice_bound(341718740)'),
    ('t*L.bit_length()', 't*(L+8).bit_length()', 'lattice_bound(1910)'),
    ('E+(16*(E+8)).bit_length()', 'E+(8*(E+8)).bit_length()', 'lattice_bound(1910)'),
    ('rows=[x+1]', 'rows=[x-1]', 'rough_factors(30,3)'),
    ('rows.append(y*y-y+1)', 'rows.append(y*y+y+1)', 'rough_factors(30,3)'),
    ('y=y**3', 'y=y**2', 'rough_factors(30,3)'),
    ('comb(k,j)*f[k]', 'comb(k,j)*f[j]', 'shifted_coeff((1,-2,1),2)'),
    ('for j in range(len(f)))', 'for j in range(1,len(f)))', 'shifted_coeff((1,-2,1),2)'),
    ('s*prod(sum(v*x**j', 's*prod(sum(v*x**(j+1)', 'catalog_ok()'),
    ('C40*abs(f[0])', '(C40+7)*abs(f[0])', 'catalog_ok()'),

    ('for factor in factors:', 'for factor in factors[1:]:', 'cover(((4621,5,128363,17147),),237600,(4621,),(2,))'),
    ('stats.append(vector(rows))', 'stats.append(vector(rows+rows))','cover(((4621,5,128363,17147),),237600,(4621,),(1,))'),
    ('T*=factor','T+=factor','cover(((4621,5,128363,17147),),237600,(4621,),(2,))'),
    ('a[k*k%p]=0','a[k*k%p]=1','sqflags(13)'),
    ('v=v*q%p','v=1','circle(2,7)'),
    ('A[a%len(A)]*B[b%len(B)]','A[b%len(A)]*B[a%len(B)]','mres(1,2,7)'),
    ('for y in Q:labels[(root+29)*y%mod]', 'for y in Q:labels[(root+28)*y%mod]', 'cosets40()'),
    ('r=2**a*3**b*5**c%mod', 'r=2**a*3**b*5**(c+1)%mod', 'cosets40()'),
    ('if len(rows)>=4:return j', 'if len(rows)>=2:return j', 'tuple(samecolumn40(n) for n in range(200,230))'),
    ('if v>1:return j', 'if v>=1:return j', 'tuple(samecolumn40(n) for n in range(200,230))'),
    ('root=(abr*cr[t]-29)%MOD40', 'root=(abr*cr[t]-28)%MOD40', 'mid40(10**50,1052,cosets40()[1])'),
    ('counts[root]+=1;maxj=max(maxj,ix)', 'counts[root]+=2;maxj=max(maxj,ix)', 'mid40(10**50,1052,cosets40()[1])'),
)

def need(ok,tag):
    if not ok:raise ValueError(tag)

def mutations(src):
    hits=0
    for old,new,expr in S7_MUTATIONS+EXTRA:
        need(src.count(old) == 1,('anchor',old))
        ns={'__name__':'e889_56st_mutant'}
        exec(compile(src.replace(old,new,1),'e889_56st_mutant','exec'),ns)
        bef=eval(expr,globals());aft=eval(expr,ns)
        need(bef!=aft,('survived',old,expr))
        hits+=1
    return hits

def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    raw=Path(__file__).read_bytes()
    src=raw.decode('utf-8')
    need(not raw.startswith(b'\xef\xbb\xbf') and b'\r' not in raw and max(map(len,raw.splitlines()))<=240,'bytes')
    for node in ast.walk(ast.parse(src,feature_version=9)):
        need(not isinstance(node,ast.Assert) and type(node).__name__!='Match','syntax')
        need(not (isinstance(node,ast.Attribute) and node.attr=='bit_count'),'API')
        need(not (isinstance(node,ast.Constant) and isinstance(node.value,float)),'float')
        need(not (isinstance(node,ast.BinOp) and isinstance(node.op,ast.Pow) and isinstance(node.right,ast.UnaryOp)),'negative pow')
    print('mutations killed:',mutations(src.split('# END COMPUTATIONAL CORE',1)[0]),flush=True)
    need(catalog_ok()==(74,667306318405848342869481699226833440587137024),'identities/positivity/height')
    print('catalogue rows and S-unit bound:',catalog_ok())
    for w,low,rawcount,good in ((6,213,46,22),(5,4372,163,61)):
        rr,labels=initial(w)
        need((rr,len(labels))==(rawcount,good) and exact_low(low,w,3),'lower and base')
        if w==6:
            finite=finite_patch(6,214,52*C40,52*C40,55),finite_patch(6,52*C40+1,10**60,52*C40,55)
            need(finite==(((0,2490),(1,6),(2,2),(3,1)),((0,363),(1,1))),'six patch')
        else:
            finite=finite_patch(5,4373,10**60,52*C40,55)
            need(finite==((0,3367),(1,6),(2,2),(3,1)),'five patch')
        print('width',w,'initial',rr,labels,'checked finite',finite,flush=True)
        stats,reasons,periods,last,mx=replay_width(w)
        expect=(261360,453,1058,229,4,0) if w==6 else (881100,4077,9201,947,16,0)
        need(tuple(map(sum,stats))==expect and tuple(t for t,count in periods)==(7920,15840,47520,237600,475200),'partition')
        need(len(last)==expect[-2] and mx==(384 if w==6 else 385),'last/max')
        print('phases:',periods,'max k:',mx,'penultimate:',last)
        for v in stats: print('by root:',v)
        for k in reasons: print('proof tags:',k)
    keys=(1910,341718740,125971199990,42187499990)
    data=tuple(lattice_bound(k) for k in keys)
    need(data==((200,1856,1871),(35503249,355032636,355032669),(13087916883,143967085899,143967085941),(4383116883,48214285894,48214285934)),'40 bound')
    print('width40 (support,E,J):',data)
    size,forms=cosets40()
    need(size==660 and len(forms)==4,'40 phase completeness')
    finite40=mid40(10**1200,1052,forms)
    need(finite40==((5076,5066,5074,5061,5001,5000,5015),39),'40 intermediate bridge')
    print('width40 first interval through 10^1200:',finite40)
    for x in (6,30,210,2310):
        for t in range(1,5):
            ff=rough_factors(x,t)
            need(prod(ff)==x**(3**t)+1 and all(gcd(a,b)==1 for j,a in enumerate(ff) for b in ff[j+1:]),'rough family')
    print('no-collision factors: integer identity and pairwise gcd checks passed.')
    print('PASS e889_56st')

if __name__=='__main__':
    main()
