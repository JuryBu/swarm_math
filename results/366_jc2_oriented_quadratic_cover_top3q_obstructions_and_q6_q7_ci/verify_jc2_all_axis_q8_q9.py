"""Exact coefficient, sign and Macaulay certificates. See --help."""
import sys
sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
import argparse
import ast
import hashlib
import itertools
import math
import os
import subprocess
import tempfile
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path


def ck(b, label):
    if not b:
        raise ValueError(label)


# Bivariate Z[X,Y] in Kronecker exponent order (X uses radix 256).
def poly(a):
    return ((0, a),) if a else ()


def add(a, b, s=1):
    c = dict(a)
    for k, v in b:
        c[k] = c.get(k, 0) + s*v
    return tuple(sorted((k, v) for k, v in c.items() if v))


@lru_cache(8000)
def mul(a, b):
    c = {}
    for k, v in a:
        for l, w in b:
            ck(k % 256 + l % 256 < 256, 'Kronecker carry')
            c[k+l] = c.get(k+l, 0) + v*w
    return tuple(sorted((k,v) for k,v in c.items() if v))


def scale(p, s):
    return tuple((k,v*s) for k,v in p) if s else ()


class Q:
    # Integer polynomial numerator / factored polynomial denominator.
    def __init__(self, n, d=()):
        self.n = poly(n) if isinstance(n,int) else n
        self.d = tuple(d)

    def __add__(self, b):
        b = rat(b)
        n, m = self.n, b.n
        common = list(self.d)
        rest = list(self.d)
        for f in b.d:
            if f in rest:
                rest.remove(f)
            else:
                n = mul(n,f)
                common.append(f)
        for f in rest:
            m = mul(m,f)
        return Q(add(n,m), common)

    __radd__ = __add__

    def __neg__(self):
        return Q(scale(self.n,-1),self.d)

    def __sub__(self,b):
        return self + (-rat(b))

    def __rsub__(self,b):
        return rat(b) + (-self)

    def __mul__(self,b):
        b = rat(b)
        return Q(mul(self.n,b.n), self.d+b.d)

    __rmul__ = __mul__


def rat(x):
    return x if isinstance(x,Q) else Q(x)


def over(a,b):
    a,b = rat(a),rat(b)
    ck(b.n,'symbolic zero divisor')
    n = a.n
    for f in b.d:
        n = mul(n,f)
    return Q(n,a.d+(b.n,))


def sign_poly(p):
    if not p or p[0][0] != 0:
        return 0
    if all(v>0 for k,v in p):
        return 1
    if all(v<0 for k,v in p):
        return -1
    return 0


def pos(a, label):
    s = sign_poly(a.n)
    for h in a.d:
        s *= sign_poly(h)
    ck(s==1, 'sign '+label)


def sign_table(m,t,c,v,top):
    k = 2*m*(1+t)
    a0 = 2*m*(1-t*t)
    H,L = k-a0,2*m*(1+t)*(1+t)
    U = [Q(1)]
    for j in range(1, (3 if top==3 else 4)+1):
        n = (j-a0)*sum(U[i]*U[j-i] for i in range(1,j))
        n -= 2*H*sum(math.comb(2,i)*U[j-i] for i in range(1,min(j,2)+1))
        U.append(over(n+L*math.comb(4,j),2*(k-j)))
    pos(U[3],'e3')
    if top in (3,4):
        if top==4:
            pos(-U[4],'e4')
        return
    g = 1+over(3,2*k)
    pos(k-m,'pivot k')
    pos(a0-m,'pivot a')
    pos(k*(over(-U[4],U[3]*g)-1)+c,'ratio base')
    for j in (5,m):
        w=over(a0-j,k-j)
        L2=1+w*(U[2]-1)
        L1=2+w*(U[1]-2)
        pos(L2,'lower D')
        pos(g*g-L2,'upper D')
        pos(v-k*k*(1+over(L2,g*g)-over(L1,g)),'upper V')
    z=over(m-3,k)
    pos(1-c*z-over(v*z*z,2)-over(1,10),'barrier')


def signs():
    X,Y=Q(((256,1),)),Q(((1,1),))
    m=5+X
    for sig in (1,-1):
        t=over(sig*(Y-1),20*(Y+1))
        sign_table(m,t,over(7,10)+over(4,m),over(7,2)+over(2,m),5)
        for i in (3,4):
            sign_table(Q(i),t,0,0,i)
        z=20+X
        x=1+sig*z
        t=over(sig,z)
        N=over(3*z*z,2)
        K=3*x*(x-1)
        sign_table(N,t,over(7,10),over(7,2),5)
        pos(over(8,15)-over(N,K),'N/K')
        ba=over(3*x*x-2*x+1,(x-1)*(K-1)*(N-K))
        for s in (-1,1):
            pos(1+s*10*ba,'terminal tail')
    ck(1-F(7,10)*F(8,15)-F(7,4)*F(8,15)**2==F(29,225),'floor')
    print('signs: 22 moving, 6 base, 28 first-axis; barrier 29/225')


def primes(a):
    while True:
        if all(a%i for i in range(2,math.isqrt(a)+1)):
            yield a
        a += 2


def pivots(q,l):
    A,d=4*q+1,2*q+1
    return [2*(i-A)*l-6 for i in range(1,d)]+[A*l+3]


# Use convolution of the ACTUAL polynomial; off the first axis the active
# indices are multiples of r and the top b is zero. For speed, system (1)
# uses the symmetric half convolution below. No pivot at N is ever used.
def axis(q,r,l,p=None,cont=False):
    A,d,N=4*q+1,2*q+1,2*q+2
    b=0
    f=[l]
    for j in range(1,N//r+1):
        k=j*r
        mid=j//2
        cv = 2*sum(f[i]*f[j-i] for i in range(1,(j+1)//2))
        if j%2==0:
            cv += f[mid]*f[mid]
        z=(k-A)*cv-6*(2*f[j-1]+(f[j-2] if j>=2 else 0))
        z += 3*(math.comb(4,j) if j<=4 else 0)
        a=2*(k-A)*l-6
        if k==N and not cont:
            z += b*(f[1]-6) if r==1 else 0
            return z%p if p else z
        if k==d and not cont:
            a=A*l+3
        y = (-z*pow(a%p,-1,p))%p if p else F(-z,a)
        if k==d and not cont:
            b=y
            y=-b
        f.append(y)
    return f


@lru_cache(None)
def roots(q,p):
    A=4*q+1
    if not A%p:
        return ()
    rt=tuple(i for i in range(p) if ((A*i+6)*i-3)%p==0)
    return rt if len(rt)==2 and all(a%p for l in rt for a in pivots(q,l)) else ()


def finite():
    counts=[0,0]
    maxp=0
    stream=hashlib.sha256()
    for q in range(2,299):
        N=2*q+2
        for r in range(1,q):
            if N%r:
                continue
            for p in primes(1009):
                rt=roots(q,p)
                if rt:
                    vals=[axis(q,r,l,p) for l in rt]
                    if all(vals):
                        break
            maxp=max(maxp,p)
            counts[int(r!=1)]+=1
            stream.update(('%d %d %d %d %d %d %d\n'%(q,r,p,rt[0],vals[0],rt[1],vals[1])).encode())
    ck((counts,maxp)==([297,1833],1373),'finite census')
    print('degrees=2..298; axis cases=297+1833, two roots each; max p=1373')
    exp_dig = (
        'd7f963f26eb087a557c9e9a95fb304c4'
        '8b6b2cd1181db5420c8d5b63830d6f7c'
    )
    ck(stream.hexdigest() == exp_dig, 'finite witness stream')
    print('witness stream (q r p l0 R0 l1 R1):',stream.hexdigest())


def terminal():
    for l,res in [(F(-1),F(-1416,15625)),(F(1,3),F(-48281373,9655027600))]:
        ck(axis(2,1,l)==res,'resonance interval')
    # Check the two independent formal coordinates (C,Y), where C is
    # the raw row N with f_d=0,b=0 and Y is the free coefficient y_d.
    # The identities hold for the actual lower coefficients, without
    # expanding their potentially enormous exact numerators/denominators.
    for q,x in [(2,3),(11,5),(11,-3),(26,7),(26,-5),(299,21),(299,-19)]:
        l=F(1,x)
        A,d,N=4*q+1,2*q+1,2*q+2
        K=3*x*(x-1)
        a=lambda k: 2*(k-A)*l-6
        h=A*l+3
        y1=F(12*l-12,a(1))
        cross=2*(N-A)*y1-12
        B=F(2*(3*x*x-2*x+1),x*(x-1)*(K-1))
        ck(cross*(-F(a(d),h)-1)+F(a(d),h)*(y1-6)==B,'symbolic B')
        factor=F(2*(N-K),x*x)
        for C,Y in [(F(1),F(0)),(F(0),F(1))]:
            free=F(-C-cross*Y,a(N))
            b=F(a(d)*Y,h)
            direct=C-cross*b+b*(y1-6)
            eN,ed=-x*free,x*Y
            ck(direct==factor*(eN+F(B,a(N))*ed),'terminal normal form')
            if (q,x)==(299,21):
                ck(2*(N-K)*(eN+F(B,a(N))*ed)==441*direct,'441 factor')
        if q<=26:
            f=axis(q,1,l,cont=True)
            ck(axis(q,1,l)==-a(N)*f[N]+B*f[d],'direct exact recursion')
    ck(axis(299,1,336,1277)==950 and axis(299,1,973,1277)==1181,'q299 actual nonzero')
    print('terminal: q=2 residues -1416/15625 and -48281373/9655027600;')
    print('7 rational branch identities; q=299 x=21 erroneous scale=441')


# Monomial exponents use byte lanes (all weights tested are < 128).
# Weight is separate; numerical order within a fixed weight is an additive
# monomial order. The first (smallest code) nonzero term is the pivot.
@lru_cache(None)
def mons(W,D):
    if D<0:
        return ()
    if not W:
        return (0,) if D==0 else ()
    sh=8*(len(W)-1)
    return tuple((j<<sh)+e for j in range(D//W[-1]+1)
                 for e in mons(W[:-1],D-j*W[-1]))


def generators(q,p,l,W,section):
    A,d,N=4*q+1,2*q+1,2*q+2
    def u(i):
        if i==0:
            return {0:1}
        if i in W:
            return {1<<(8*W.index(i)):1}
        if section and i==2:
            return {2:1}
        return {}
    U=[u(i) for i in range(q)]
    f=[{0:l}]
    def conv(X,Y,k):
        t={}
        for i in range(max(0,k+1-len(Y)),min(k+1,len(X))):
            for a,x in X[i].items():
                for b,y in Y[k-i].items():
                    t[a+b]=t.get(a+b,0)+x*y
        return {i:v%p for i,v in t.items() if v%p}
    def lin(*terms):
        t={}
        for z,dic in terms:
            for i,v in dic.items():
                t[i]=t.get(i,0)+v*z
        return {i:v%p for i,v in t.items() if v%p}
    U2=[conv(U,U,k) for k in range(2*q-1)]
    U4=[conv(U2,U2,k) for k in range(3*q+1)]
    P=[z%p for z in pivots(q,l)]
    ck(not ((A*l+6)*l-3)%p and all(P),'good place')
    b={}
    def raw(k):
        z=lin((k-A,conv(f,f,k)),(-6,conv(U2,f,k)),(3,U4[k]))
        if k>=d and b:
            i=k-d
            delta=lin((1,f[i]),(-3,U2[i]))
            z=lin((1,z),(1,conv([b],[delta],0)))
        return z
    for k in range(1,d+1):
        v=lin((-pow(P[k-1],-1,p),raw(k)))
        if k==d:
            b=v
            v=lin((-1,v))
        f.append(v)
        ck(not raw(k),'solved row')
    return {k:raw(k) for k in range(N,3*q+1)},P


def dims(G,W,D):
    return sum(len(mons(W,D-k)) for k in G),len(mons(W,D))


def small_rank(G,W,D,p):
    ms=mons(W,D)
    ix={m:i for i,m in enumerate(ms)}
    piv={}
    for k,g in G.items():
        for mu in mons(W,D-k):
            d={ix[a+mu]:c for a,c in g.items()}
            while d:
                j=min(d)
                z=d[j]
                if j not in piv:
                    inv=pow(z,-1,p)
                    piv[j]={k:(c*inv)%p for k,c in d.items()}
                    break
                for u,c in piv[j].items():
                    a=(d.get(u,0)-z*c)%p
                    if a: d[u]=a
                    elif u in d: del d[u]
    return len(piv)


def divides(b,a,mask):
    return (((a|mask)-b)&mask)==mask


class Packed:
    # Fewer than 2^17 reduced products: a lane stays below 2^30
    # for p<=71. Exact floor division by p uses a 40-bit reciprocal.
    def __init__(self,n,p):
        self.p=p
        self.mask=sum((2**24-1)<<(72*i) for i in range(n))
        self.inv=-((-2**40)//p)
    def red(self,v):
        return v-((((v*self.inv)>>40)&self.mask)*self.p)


def staircase(G,W,Ds,p):
    """Prove full target ranks with actual homogeneous ideal elements.
    Each discovered pivot is a combination of monomial generator multiples.
    Product/chain pruning is optional: no conclusion ever uses an absent pivot.
    """
    guard=sum(128<<(8*i) for i in range(len(W)))
    @lru_cache(131072)
    def weight(u):
        return sum(w*((u>>(8*i))&255) for i,w in enumerate(W))
    def lcm(a,b):
        mask=((((a|guard)-b)&guard)>>7)*255
        return (a&mask)|(b&~mask)
    schedules={}
    rules=[]  # (leading monomial, positive tail representing replacement)
    def insert(deg,z,tail):
        rel=(z,tuple((a,(-c)%p) for a,c in tail if c%p))
        requests=[]
        for j,(b,_) in enumerate(rules):
            h=lcm(b,z)
            hd=weight(h)
            if hd>max(Ds): continue
            requests.append((hd,h,j,b))
        chosen=[]
        for hd,h,j,b in sorted(requests):
            if any(divides(k,h,guard) for k in chosen): continue
            chosen.append(h)
            if h!=b+z:
                schedules.setdefault(hd,[]).append((h,j,len(rules)))
        rules.append(rel)
    ranks={}
    known={}
    lanes=[(1<<(8*i),127<<(8*i)) for i in range(len(W))]
    for D in range(min(G),max(Ds)+1):
        todo=schedules.pop(D,[])
        M=mons(W,D)
        normal={}
        std=[]
        divisors={}
        for a in M:
            # A proper monomial divisor divides a codimension-one parent.
            best=len(rules)
            for unit,mask in lanes:
                if a&mask:
                    j=known.get(a-unit,best)
                    if j<best: best=j
            if best<len(rules):
                divisors[a]=best
                known[a]=best
            else: std.append(a)
        if not todo and D not in G and D not in Ds: continue
        if not std:
            if D in Ds: ranks[D]=len(M)
            continue
        pack=Packed(len(std),p)
        ck(p<=71,'packing prime')
        ck(len(std)<65536,'packing dimension')
        for i,a in enumerate(std):
            normal[a]=1<<(72*i)
        for a in reversed(M):
            if a not in divisors: continue
            b,tail=rules[divisors[a]]
            delta=a-b
            ck(len(tail)<65536,'packing length')
            normal[a]=pack.red(sum(c*normal[t+delta] for t,c in tail))
        prv={}
        def reduce_row(v):
            while v:
                i=((v & -v).bit_length()-1)//72
                c=(v>>(72*i))&255
                if i in prv:
                    v=pack.red(v+(p-c)*prv[i])
                else:
                    prv[i]=pack.red(v*pow(c,-1,p))
                    return
        if D in G:
            reduce_row(pack.red(sum(c*normal[a] for a,c in G[D].items())))
        for h,j,k in todo:
            if len(prv)==len(std): break
            a,tail=rules[j]
            b,other=rules[k]
            k1=h-a; k2=h-b
            v=sum(c*normal[t+k1] for t,c in tail)
            v+=sum((p-c)*normal[t+k2] for t,c in other)
            reduce_row(pack.red(v))
        # Echelon pivots are distinct. Each is an original row combination,
        # so their leading terms and all monomial multiples are certified.
        for i in sorted(prv):
            v=prv[i]>>(72*(i+1))
            tail=[]
            for a in std[i+1:]:
                if not v: break
                if v&255: tail.append((a,v&255))
                v >>=72
            known[std[i]]=len(rules)
            insert(D,std[i],tail)
        if D in Ds:
            ranks[D]=len(divisors)+len(prv)
    return ranks


W0=(1,3,4,5,6,7)
W1=(2,3,4,5,6,7)
W2=(3,4,5,6,7)
TABLE=[(W0,61,9429,7187),(W1,60,4494,3479),(W1,63,5942,4240),
       (W2,51,369,265),(W2,52,405,282),(W2,50,334,247),
       (W2,54,487,320),(W2,56,577,358)]


def eight(full):
    for W in (W0,W1,W2):
        G,P=generators(8,59,14,W,W==W0)
        ck(P==[42,11,39,8,36,5,33,2,30,58,27,55,24,52,21,49,52],'q8 pivots')
        Ds={d for w,d,s,t in TABLE if w==W}
        observed=staircase(G,W,Ds,59) if full and W!=W2 else {}
        for w,d,s,t in TABLE:
            if W!=w: continue
            ck(dims(G,W,d)==(s,t),'source/target orientation')
            if W==W2:
                observed[d]=small_rank(G,W,d,59)
            if d in observed:
                ck(observed[d]==t,'Macaulay target rank')
            print('q8 W=%s D=%d rows=%d cols=%d rank=%s'%(
                W,d,s,t,observed.get(d,'not run')))


def support():
    # For B={s,t}, congruent to c mod r, any off-axis monomial needs
    # r/gcd(r,c) occurrences from B. Compare with literal enumeration.
    for r in range(2,21):
        for m in range(3,12):
            N=m*r
            if N%2: continue
            q=N//2-1
            for s in range(r+1,q):
                step=r//math.gcd(r,s)
                b=(s*step>N)
                real=any((N-n*s)%r==0 for n in range(1,N//s+1))
                ck(b==(not real),'two-weight threshold')
                for t in range(s+r,q,r):
                    if b:
                        ck(not any((N-j*s-k*t)%r==0 for j in range(N//s+1)
                                   for k in range((N-j*s)//t+1) if j+k),
                           'three-weight stratum')
    print('gapped support: exact two-weight criterion, same-residue extension')


def nine_small():
    W=(3,4,5,6,7,8)
    Ds=(64,65,66,70,72)
    G,P=generators(9,71,17,W,False)
    ck(P==[48,11,45,8,42,5,39,2,36,70,33,67,30,64,27,61,24,58,64],'q9 pivots')
    for prime,root,value in [(71,17,69),(101,47,0)]:
        U,_=generators(9,prime,root,(8,),False)
        ck(all(not r for d,r in U.items() if d!=24) and
           U[24]==({3:value} if value else {}),'special-fiber axis')
    ranks=staircase(G,W,Ds,71)
    for d in Ds:
        s,t=dims(G,W,d)
        ck(ranks[d]==t,'q9 boundary slice')
        print('q9 v1=v2=0 D=%d rows=%d cols=%d rank=%d'%(d,s,t,ranks[d]))


Q9_HEAVY=[((1,3,4,5,6,7,8),True,(77,78,79),
           ((65357,46189),(71190,49250),(77448,52471))),
          ((2,3,4,5,6,7,8),False,(77,80,84),
           ((34082,23794),(43819,28857),(60289,36800)))]


def nine_heavy(emit=None):
    for W,sect,Ds,expected in Q9_HEAVY:
        if emit is not None and ((emit=='section')!=sect): continue
        G,P=generators(9,71,17,W,sect)
        ck(P==[48,11,45,8,42,5,39,2,36,70,33,67,30,64,27,61,24,58,64],
           'q9 large place')
        ck([dims(G,W,d) for d in Ds]==list(expected),'q9 large dimensions')
        if emit:
            print(len(W),*W,len(Ds),*Ds)
            for d,r in G.items():
                print(d,len(r))
                for a,v in r.items(): print(a,v)
            continue
        rr=staircase(G,W,Ds,71)
        for d,(s,t) in zip(Ds,expected):
            ck(rr[d]==t,'q9 large rank')
            print('q9 W=%s D=%d rows=%d cols=%d rank=%d'%(W,d,s,t,rr[d]))


def run_part(part):
    if part=='terminal': terminal()
    elif part=='signs': signs()
    elif part=='finite': finite()
    elif part=='eight': eight(False)
    elif part=='support': support()
    elif part=='packed':
        p=71
        pc=Packed(3,p)
        for a,b,c in [(0,71,142),(65535,500000,4800),(642252800,641000000,121)]:
            v=a+(b<<72)+(c<<144)
            ck(pc.red(v)==(a%p)+((b%p)<<72)+((c%p)<<144),'packed lanes')
        W=(3,4,5,6,7)
        G,_=generators(8,59,14,W,False)
        d=50
        ck(staircase(G,W,[d],59)[d]==247,'constructive rank')
    else: raise ValueError('unknown part')


def mutate(path):
    cases=[
        ('wrong positive scale','factor=F(2*(N-K),x*x)','factor=F(2*(N-K),1)','terminal','terminal normal form'),
        ('tail sign','direct=C-cross*b+b*(y1-6)','direct=C+cross*b+b*(y1-6)','terminal','terminal normal form'),
        ('drop explicit b','z += b*(f[1]-6) if','z += 0*b*(f[1]-6) if','terminal','resonance interval'),
        ('wrong b pivot','a=A*l+3\n        y','a=A*l+2\n        y','terminal','resonance interval'),
        (
            'wrong continued terminal',
            "B*f[d],'direct exact",
            "B*f[d-1],'direct exact",
            'terminal',
            'direct exact recursion',
        ),
        ('factor 440','==441*direct','==440*direct','terminal','441 factor'),
        ('base inequality','pos(U[3],\'e3\')','pos(-U[3],\'e3\')','signs','sign e3'),
        ('tail ratio','pos(1+s*10*ba','pos(-1+s*10*ba','signs','sign terminal tail'),
        ('barrier margin','-over(1,10),\'barrier','-over(9,10),\'barrier','signs','sign barrier'),
        ('finite cutoff','range(2,299):','range(2,298):','finite','finite census'),
        ('switch orientation','dims(G,W,d)==(s,t)','dims(G,W,d)==(t,s)','eight','source/target orientation'),
        ('lower pivot list','42,11,39,8,36','43,11,39,8,36','eight','q8 pivots'),
        ('kill generator','return {k:raw(k)','return {k:({} if k==18 else raw(k))','eight','Macaulay target rank'),
        ('closed band','b=(s*step>N)','b=(s*step>=N)','support','two-weight threshold'),
        ('bad packing modulus','return v-((((v*self.inv)>>40)&self.mask)*self.p)',
         'return v-((((v*self.inv)>>40)&self.mask)*(self.p-1))','packed','packed lanes'),
        ('drop S rows','for h,j,k in todo:','for h,j,k in []:', 'packed','constructive rank')]
    raw=path.read_bytes()
    body=raw[:raw.index(b'def mutate(path):')].decode('ascii')
    trailer=raw[len(body):].decode('ascii')
    with tempfile.TemporaryDirectory() as tmp:
        for i,(name,a,b,part,why) in enumerate(cases,1):
            ck(body.count(a)==1,'mutation anchor '+name)
            mut=Path(tmp,'mutant_%02d.py'%i)
            mut.write_bytes((body.replace(a,b)+trailer).encode('ascii'))
            outs=[]
            for opt in ([],['-O']):
                proc=subprocess.run([sys.executable,'-B','-S']+opt+[str(mut),'--part',part],
                                    capture_output=True,check=False)
                ck(proc.returncode==1 and proc.stderr==('FAIL: '+why+'\n').encode('ascii'),
                   'mutation escaped or wrong failure '+name+': '+repr(proc.stderr[-160:]))
                outs.append((proc.stdout,proc.stderr))
            ck(outs[0]==outs[1],'mutant mode mismatch')
            print('mutant %02d killed identically: %s'%(i,name))
    print('physical dual-mode mutation score: %d/%d'%(len(cases),len(cases)))


def main():
    ar=argparse.ArgumentParser(description=__doc__)
    ar.add_argument('--rank-all',action='store_true',help='all eight q=8 target ranks')
    ar.add_argument(
        '--q9-full', action='store_true',
        help='slow pure-integer replay of large degree-nine sections'
    )
    ar.add_argument(
        '--emit-q9', choices=['section', 'boundary'],
        help='emit generators for optional integer accelerator'
    )
    ar.add_argument('--q9-slice',action='store_true',help='six-variable q=9 boundary slice')
    ar.add_argument('--mutate',action='store_true',help='physical two-mode mutation suite')
    ar.add_argument('--exact-299',action='store_true',help='also expand both q=299 rational residuals (slow)')
    ar.add_argument(
        '--part',
        choices=('signs', 'terminal', 'finite', 'eight', 'support', 'packed'),
        help=argparse.SUPPRESS
    )
    args=ar.parse_args()
    if args.emit_q9:
        nine_heavy(args.emit_q9)
        return
    if args.part:
        run_part(args.part)
        return
    path=Path(__file__)
    raw=path.read_bytes()
    tree=ast.parse(raw.decode('ascii'))
    ck(b'\r' not in raw and not any(isinstance(n,(ast.Div,ast.Assert)) or
       (isinstance(n,ast.Constant) and isinstance(n.value,float)) for n in ast.walk(tree)),
       'source discipline')
    signs()
    terminal()
    finite()
    support()
    run_part('packed')
    eight(args.rank_all)
    if args.q9_slice or args.q9_full: nine_small()
    if args.q9_full: nine_heavy()
    if args.exact_299:
        for x in (21,-19):
            l=F(1,x); K=3*x*(x-1)
            f=axis(299,1,l,cont=True)
            r=axis(299,1,l)
            B=F(2*(3*x*x-2*x+1),x*(x-1)*(K-1))
            a=2*(600-1197)*l-6
            ck(r==F(2*(600-K),x*x)*(-x*f[600]+F(B,a)*x*f[599]) and r<0,
               'expanded 299 residual')
            if hasattr(sys,'set_int_max_str_digits'): sys.set_int_max_str_digits(0)
            digest=hashlib.sha256(('%d\n%d\n'%(r.numerator,r.denominator)).encode()).hexdigest()
            ck(digest=={21:'eb6c59477b1ff4dc84598694dc47288d04bf57a2fccb599f7f211aee0cc2ebef',
                -19:'1454fbd9bf27088fbd680580da18c457c03287c2032e8ef1185610725686d82b'}[x],
               'expanded exact digest')
            print('expanded q299 x=%d: numerator/denominator bits %d %d'%(
                x,r.numerator.bit_length(),r.denominator.bit_length()))
    if args.mutate: mutate(path)
    print('PASS')


if __name__=='__main__':
    try:
        main()
    except ValueError as err:
        print('FAIL:',err,file=sys.stderr)
        sys.exit(1)
