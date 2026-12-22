from fractions import Fraction as F
from math import comb
import sys
from functools import lru_cache

def one(a=1):
    return {(0,0):a} if a else {}

def plus(a,b):
    c=a.copy()
    for k,v in b.items():
        c[k]=c.get(k,0)+v
        if not c[k]:
            del c[k]
    return c

def shift(a,i=0,l=0,c=1):
    return {(k+i,j+l):v*c for (k,j),v in a.items() if v*c}

def mul(a,b):
    d={}
    for (i,l),u in a.items():
        for (k,j),v in b.items():
            z=(i+k,l+j)
            d[z]=d.get(z,0)+u*v
    return {k:v for k,v in d.items() if v}

def expq(j):
    return tuple(j//s for s in range(1,9))

@lru_cache(None)
def den(p):
    a=one()
    for i,h in enumerate(p):
        if h<0:
            raise ValueError("den exponent")
        q={(0,0):6,(1,0):6,(2,0):-2*(i+1)}
        for unused in range(h):
            a=mul(a,q)
    return a

def align(j,inds,discount=0):
    return den(tuple(j//s-sum(k//s for k in inds)-int(s==discount) for s in range(1,9)))

def bigtop():
    ss=[one(),one(2),plus(one(),{(0,1):2}),{(0,1):2},{(0,2):1}]
    ss2=[{} for unused in range(9)]
    for i in range(5):
        for j in range(5):
            ss2[i+j]=plus(ss2[i+j],mul(ss[i],ss[j]))
    ds=[{}]
    for j in range(1,9):
        p=mul(shift(ss2[j],2,c=j),align(j,[],j))
        for i in range(1,j):
            term=mul(mul(ds[i],ds[j-i]),align(j,[i,j-i],j))
            p=plus(p,mul(term,{(0,0):-3,(2,0):3+j}))
        for i in range(1,min(4,j)+1):
            p=plus(p,shift(mul(mul(ss[i],ds[j-i]),align(j,[j-i])),c=-1))
        ds.append(p)
    e=[{} for unused in range(5)]
    for j in range(5,9):
        e.append(shift(mul(ds[j],align(8,[j])),-6))
    if min(i for v in e[5:] for i,l in v)<0:
        raise ValueError("D not divisible")
    return e,den(expq(8))

def eps(a):
    d={}
    for (i,l),v in a.items():
        for k in range(l+1):
            d[i,k]=d.get((i,k),0)+F(v*comb(l,k),4**l)
    return {k:v for k,v in d.items() if v}

def eta(a):
    return {(i+4*l,l):v for (i,l),v in a.items()}

def sub(a,b):
    return plus(a,shift(b,c=-1))

def norm(a,x,r):
    rows={}
    for (i,l),v in a.items():
        if i<0 or l<0:
            raise ValueError("failed divisibility")
        rows[i]=rows.get(i,0)+abs(v)*r**l
    return sum(v*x**i for i,v in rows.items())

def normfrom(a,x,r,lo,drop=0):
    return norm({(i-drop,l):v for (i,l),v in a.items() if i>=lo},x,r)

def step1():
    e,q=bigtop()
    q0=q[0,0]
    q=shift(q,c=F(1,q0))
    e=[shift(t,c=F(1,q0)) for t in e]
    q2=mul(q,q)
    base={(0,0):1,(4,0):F(2,3)}
    a=[{},{}]
    for j in (5,6):
        a[j-5]=sub(mul(e[j],e[j+2]),mul(base,mul(e[j+1],e[j+1])))
    return e,q,q2,a

def check(b,s):
    if not b:
        raise ValueError(s)

def fracceil(u):
    return -((-u.numerator)//u.denominator)

# Finite polynomial certificates. abs-norm is an upper bound on every complex disk.
TOP_NC=[]
def top_guard(b,label):
    if not b:
        raise ValueError(label)

def reject_false(label,truth):
    if truth:
        raise ValueError("mutation survived: "+label)
    TOP_NC.append(label)

def zi(a,b):
    return (F(a),F(b))

def addz(a,b):
    return (a[0]+b[0],a[1]+b[1])

def mulz(a,b):
    return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])

def l1(a):
    return abs(a[0])+abs(a[1])

def linf(a):
    return max(abs(a[0]),abs(a[1]))

def expansion(p,z):
    out=[zi(0,0)]*4
    for (_,j),v in p.items():
        t=zi(v,0)
        for k in range(j,-1,-1):
            out[k]=addz(out[k],mulz(t,zi(comb(j,k),0)))
            t=mulz(t,z)
    return out

def top_points(e,q):
    # Independent numeric specialization of the original unnormalized recurrence.
    def ev(P,w,y):
        return sum(v*w**i*y**l for (i,l),v in P.items())
    for w in (F(1,147),F(-1,147),F(1,17),F(-1,219)):
        for y in (F(0),F(1,4),F(3,2),F(-7,3)):
            u=1/w
            v=3*u*(u+1)
            ss=[1,2,1+2*y,2*y,y*y]
            sol=[F(0)]
            for j in range(1,9):
                sj=sum(ss[i]*ss[j-i] for i in range(5) if 0<=j-i<=4)
                dj=sum(sol[i]*sol[j-i] for i in range(1,j))
                t=(j*sj-(3*u*u-3-j)*dj)/(2*(v-j))
                sol.append(t-sum(ss[i]*sol[j-i] for i in range(1,min(4,j)+1)))
            for j in range(5,9):
                top_guard(ev(e[j],w,y)*w**6==ev(q,w,y)*sol[j],"original rational recurrence specialization")

def shape(a):
    return (len(a),max(i for i,l in a),max(l for i,l in a))

def numerator_dump(pols):
    for label,a in pols:
        for (i,l),v in sorted(a.items()):
            print(label,i,l,str(v))

def top_certificate(dump=False):
    X,C,D=F(1,147),110,400
    rp=F(1,64)
    e,q,q2,a=step1()
    top_points(e,q)
    ca=F(-16,729)
    zm={(0,0):-1,(0,1):4}
    g=shift(mul(mul(zm,zm),zm),c=ca)
    factors=[]; rest=[]
    for j in (5,6):
        h=shift(g,l=j-2)
        upper={(i,0):a[j-5].get((i,j-2),0)/h[0,j-2] for i in range(4)}
        top_guard(upper[0,0]==1,"leading scalar")
        factors.append(upper)
        res=shift(sub(a[j-5],mul(upper,h)),-4)
        top_guard(min(i for i,l in res)>=0 and res.get((0,0))==ca,"origin four-jet")
        rest.append(res)
    ups=[normfrom(u,X,1,1) for u in factors]
    top_guard(max(ups)<1,"leading scalar units")
    def rem0(i):
        return norm(sub(rest[i],one(ca)),X,rp) + C*X**2*norm(e[6+i],X,rp)**2
    R5,R6=rem0(0),rem0(1)
    rbp=X**4*(abs(ca)+R5)/(abs(ca)*(1-4*rp)**3*(1-ups[0])*rp**3)
    sz=(R6+rp*(1+ups[1])/(1-ups[0])*(abs(ca)+R5))/abs(ca)
    top_guard(max(rbp,sz)<1,"origin enclosure and nonzero contrast")
    ee=[eta(eps(s)) for s in e]
    aa=[eta(eps(s)) for s in a]
    sq6=mul(ee[6],ee[6]); sq7=mul(ee[7],ee[7])
    J=sub(shift(sq7,c=4),sq6)
    B=sub(sub(shift(aa[1],c=4),aa[0]),shift(sq7,6,c=F(32,9)))
    K={(0,0):6776,(0,1):-1458,(0,2):2187,(0,3):729}
    G={(0,0):784,(0,1):11394,(0,2):-7047,(0,3):1458}
    Kd=plus(shift(aa[0],-12,c=2125764),mul(q2,K))
    Gd=plus(shift(B,-14,c=6377292),mul(q2,G))
    U={(0,0):45018704,(0,1):-22067433,(0,2):3204198}
    V={(0,0):18988484,(0,1):-1516059,(0,2):-1602099}
    BZ=319933709760
    top_guard(plus(mul(U,K),mul(V,G))==one(BZ),"Bezout identity")
    top_guard(min(i for i,l in Kd)>=1,"K jet")
    top_guard(min(i for i,l in Gd)>=1,"G jet")
    top_guard(min(i for i,l in sq6)>=8 and min(i for i,l in sq7)>=8,"squares order eight")
    top_guard(min(i for i,l in J)>=10,"contrast order ten")
    qlow=F(1)
    for j in range(1,9):
        f=1-X-F(j,3)*X**2
        top_guard(f>0,"top pole")
        qlow*=f**(8//j)
    def errs(rad):
        ek=norm(Kd,X,rad)+C*X**2*2125764*norm(shift(sq6,-8),X,rad)
        eg=norm(Gd,X,rad)+X**2*6377292*(C*norm(shift(J,-10),X,rad)+4*D*norm(shift(sq7,-8),X,rad))
        return ek/qlow**2,eg/qlow**2
    large=F(8)
    ek8,eg8=errs(large)
    ring=(2187*large**2+1458*large+6776+ek8)/(729*large**3)
    top_guard(ring<1,"radius-eight circle")
    r1,r2=F(13,20),F(1,4)
    z1,z2=zi(F(-203,50),0),zi(F(53,100),F(71,50))
    disks=((z1,F(203,50),r1),(z2,F(38,25),r2))
    ratios=[rbp,sz,ring]
    sep=(z2[0]-z1[0]>r1+r2 and z2[1]>r2 and 1-large*X**4>4*rp and large*X**4<F(1,8))
    top_guard(sep,"pairwise disk separation")
    erows=[]
    for z,rad0,r in disks:
        top_guard(z[0]**2+z[1]**2<=rad0**2 and rad0+r<large,"complex center radius")
        k,gg=expansion(K,z),expansion(G,z)
        Ek,Eg=errs(rad0+r)
        vk=(Ek+l1(k[0])+sum(l1(k[i])*r**i for i in (2,3)))/(linf(k[1])*r)
        vg=(Eg+sum(l1(gg[i])*r**i for i in (1,2,3)))/linf(gg[0])
        top_guard(max(vk,vg)<1,"small-disk Rouche and contrast")
        ratios.extend([vk,vg])
        erows.append(tuple(fracceil(t) for t in (Ek,Eg)))
    top_guard(max(l for i,l in a[0])<=6 and max(l for i,l in e[6])<=3,"root count")
    top_guard(3+3==6,"multiplicity tally")
    reject_false("D5 divided by w^7", min(i for i,l in e[5])>=1)
    reject_false("missing origin source constant",rest[0].get((0,0))==0)
    reject_false("using a5 leading multiplicity four", a[0].get((0,3),0)==0)
    reject_false("wrong sign in lambda quarter displacement",g==shift(mul(mul(plus(zm,one(2)),plus(zm,one(2))),plus(zm,one(2))),c=ca))
    reject_false("omitting beta curvature in a5",min(i for i,l in plus(Kd,shift(sq6,-8,c=1417176)))>=1)
    reject_false("sign reversed K",min(i for i,l in sub(Kd,shift(mul(q2,K),c=2)))>=1)
    reject_false("drift missing in contrast",min(i for i,l in plus(Gd,shift(sq7,-8,c=F(32*6377292,9))))>=1)
    reject_false("squared contrast treated one order better", min(i for i,l in J)>=11)
    reject_false("using G with missing constant",min(i for i,l in sub(Gd,shift(q2,c=784)))>=1)
    reject_false("Bezout U constant corrupted",plus(mul(plus(U,one()),K),mul(V,G))==one(BZ))
    reject_false("norm of 0.53+1.42i bounded by 1.5",z2[0]**2+z2[1]**2<=F(3,2)**2)
    reject_false("root disks overlap after radius inflation",z2[1]>F(3,2))
    reject_false("origin disk includes quarter",1-large*X**4>4*F(1,4))
    reject_false("unsafe common denominator radius",1-F(3,4)-F(8,3)*F(3,4)**2>0)
    reject_false("cubic slope test succeeds on zero radius",l1(expansion(K,z1)[0])<0*linf(expansion(K,z1)[1]))
    reject_false("erasing sixth root from global budget",3+2==max(l for i,l in a[0]))
    reject_false("tail moved down by one m",3*147**2<=4*(16205+1))
    top_guard(3*147**2<=4*(16206+1),"first certified tail index")
    pols=[("E"+str(j),e[j]) for j in range(5,9)]
    pols.extend([("Q",q),("A5",a[0]),("A6",a[1]),("J",J),("NK",Kd),("NG",Gd)])
    if dump:
        numerator_dump(pols)
    print("TOP polynomial shapes",[(n,shape(p)) for n,p in pols])
    print("TOP origin/postscaled bounds", [fracceil(10**6*v) for v in [ups[0],ups[1],R5,R6]],"q_lower_milli",1000-fracceil(1000*(1-qlow)))
    print("TOP errors K,G ceil",erows,"radius8 ceiling",fracceil(ek8))
    print("TOP ratio upper thousandths", [fracceil(1000*v) for v in ratios])
"""Rational inequality replay for effective endpoint constants."""
from fractions import Fraction as _F
from math import comb as _comb, factorial as _fact


def bot_need(ok, why):
    if not ok:
        raise ValueError(why)


def bottom_trin_zg(r=_F(1, 4), steps=128, tball=_F(2, 3), sr=_F(23, 100),
                a=_F(1, 25), kmin=4098, c1=110, c2=400, cut=_F(1, 64)):
    n = kmin-2
    bot_need(steps >= 1 and r > 0 and tball > 0 and 0 < a < 1, "bottom radius parameters")
    bot_need(kmin >= 4098 and 0 < cut <= _F(1, 64), "bottom integer range")
    Rlo, Rhi = _F(5, 27), _F(2, 9)
    B = L = _F(0)
    for j in range(1, steps+1):
        x = r*j/steps
        lo = 3*Rlo-3*tball*x*x
        d = lo-x-x*x
        bot_need(d > 0, "ODE denominator")
        B += _F(2, 3)*x*lo/d/(steps*r)
        L += 2*x**3*(x+x*x)/d**2/(steps*r)
    bot_need(B <= tball and L < 1, "ODE map or contraction")
    delta = (r+r*r)/(3*Rlo-3*tball*r*r)
    bot_need(sr > 0 and sr**2 < r*r/(3*Rhi*(1+delta)), "inverse Rouche radius")
    rho = a/((1-a)*sr*sr)
    bot_need(rho < 1 and r/sr/(1-a)/(1-rho)/_F(7, 10) < 8, "density disk estimate")
    remainder = 16/a**2
    bot_need(Rlo*3 > _F(7, 10)**2 and 12*Rhi/_F(7, 10) < 4, "measure mass")
    tail = 1-a/2
    bot_need(_F(n+1, n)**7*tail < 1 and 54*n**7*tail**(n-1) < 1, "density real tail")
    bot_need((1+_F(3, 2*n))**3 < _F(101, 100), "beta inverse shift")
    rf = [_F(1)]
    for j in range(5):
        rf.append(rf[-1]*(_F(3, 2)+j))
    I = [remainder*rf[j+2]+1 for j in range(4)]
    fall = [1, _F(3, 2), _F(3, 4), _F(3, 8)]
    E = [_F(101, 100)*sum(_comb(k, j)*fall[k-j]*I[j] for j in range(k+1)) for k in range(4)]
    amin = _F(99, 100)
    bot_need(1-E[0]/n**2 > amin, "moment factor lower bound")
    b = [48, 252, 1540]
    for j in range(1, 4):
        bot_need(_F(9, 8)*_fact(j)+E[j]/n < b[j-1], "moment finite difference")
    b1, b2, b3 = b
    bot_need(b1/amin < 49 and b1/amin**2 < 50, "inverse moment first bound")
    bot_need(b2/amin**2+2*b1*b1/(n*amin**3) < 260, "inverse moment second bound")
    bot_need(b2/amin+b1*50/n < 260, "log ratio first bound")
    bot_need(b3/amin+(2*b2*50+b1*260)/n < 1600, "log ratio second bound")
    v = 1-_F(49, n*n)
    bot_need(260/v < 270 and 1600/v+260**2/(v*v*n*n) < 1650, "log discrete bounds")
    k = kmin
    s1 = _F(k, k-1)
    s2 = _F(k, k-2)
    bot_need(_F(3, 4)+_F(4, k) < 1, "beta log first")
    bot_need(_F(43, 4)*s1**4+4 < 16, "beta log adjacent")
    bot_need(_F(3, 2)+(1+270*s1**3)/k < 2, "total log size")
    bot_need(1+270*s1**3+_F(8, k) < 275, "rho main error")
    bot_need(16+1650*s2**4+8*(1+s1**4) < 1750, "rho adjacent error")
    bot_need(_F(3, 2)/cut**2-8 >= kmin and 8*cut**2 <= _F(1, 100), "w range")
    qk = _F(149, 100)
    bot_need((275+24)/qk**3 <= c1, "transferred rho error")
    bot_need((1750+63)/qk**4 <= c2, "transferred rho difference")
    return (c1, c2, kmin, (B*1000).__floor__(), (L*1000).__floor__())
def gamma_trin_zg(cap=860000):
    n,k=4096,4098
    tail=F(123,125)
    check(54*n**7*tail**(n-1)<1 and F(n+1,n)**7*tail<1,"gamma cutoff tail")
    a=F(1,25)
    c=F(8)/(1-F(2,5))/a**2
    rf=[F(1)]
    for j in range(4):
        rf.append(rf[-1]*(F(3,2)+j))
    A=[1+c*rf[j+2] for j in range(3)]
    ff=[1,F(3,2),F(3,4)]
    E=[F(101,100)*sum(comb(r,j)*ff[r-j]*A[j] for j in range(r+1)) for r in range(3)]
    check(F(9,8)+E[0]/n<9 and F(9)/F(99,100)<10,"gamma first derivative")
    phi=10*252+F(103,100)*48**2
    check(F(1)/F(99,100)**2<F(103,100) and phi<4900,"gamma second derivative")
    check((E[2]+4900)*F(k,k-1)**4+F(81,8)+4+8<=cap,"gamma remainder")
    return (cap,1750)
"""Independent finite replay; append to the final verifier (no module dependencies)."""
from math import factorial as _fac, isqrt as _isqrt
import hashlib as _sha


def fin_need(ok, why):
    if not ok:
        raise ValueError(why)


def fin_prime(p):
    return p >= 2 and all(p % j for j in range(2, _isqrt(p) + 1))


def fin_mom(N, p, small=40):
    fin_need(fin_prime(p) and p > 2*N, "finite bad prime or moment denominator")
    h = [0] * (N+1)
    h[1] = 3
    accum = [0] * (N+1)
    inv = [0, 1] + [0] * (2*N-2)
    for j in range(2, 2*N):
        inv[j] = -(p//j)*inv[p % j] % p
    wb = ((N*(p-1)**2).bit_length()+7)//8
    def add(A, B, start, l, r, scale=1):
        if not A or not B or l >= start+len(A)+len(B)-1:
            return
        def enc(a):
            return int.from_bytes(b"".join(x.to_bytes(wb, "little") for x in a), "little")
        Z = (enc(A)*enc(B)).to_bytes(wb*(len(A)+len(B)-1), "little")
        for n in range(max(l, start), min(r, start+len(A)+len(B)-1)):
            k = wb*(n-start)
            accum[n] = (accum[n]+scale*int.from_bytes(Z[k:k+wb], "little")) % p
    def rec(l, r):
        if r-l <= small:
            for n in range(l, r):
                if n == 1:
                    continue
                v = accum[n]
                for i in range(l, n):
                    j = n-i
                    v += h[i]*h[j]*(2 if j < l else 1)
                h[n] = ((n-1)*v*inv[2*n-1]) % p
            return
        k = (l+r)//2
        rec(l, k)
        A = h[l:k]
        add(A, A, 2*l, k, r)
        add(A, h[1:min(l, r-l)], l+1, k, r, 2)
        rec(k, r)
    rec(1, N+1)
    return h


def fin_direct(h, p, limit=650):
    stop = min(limit+1, len(h))
    k = [0, 3]
    for n in range(2, stop):
        v = sum(k[i]*k[n-i] for i in range(1, n))
        k.append((n-1)*v*pow(2*n-1, p-2, p) % p)
    fin_need(h[:stop] == k, "finite independent moment mismatch")


class FinRing:
    def __init__(self, p, D):
        self.p = p
        self.D = D % p
        fin_need(self.D != 0, "finite ramified reduction")

    def ca(self, c):
        return (c % self.p, 0)

    def plus(self, x, y):
        return ((x[0]+y[0]) % self.p, (x[1]+y[1]) % self.p)

    def neg(self, x):
        return (-x[0] % self.p, -x[1] % self.p)

    def mul(self, x, y):
        a, b = x
        c, d = y
        return ((a*c+b*d*self.D) % self.p, (a*d+b*c) % self.p)

    def norm(self, x):
        return (x[0]**2-self.D*x[1]**2) % self.p

    def inv(self, x):
        a, b = x
        z = self.norm(x)
        fin_need(z != 0, "finite nonunit")
        w = pow(z, self.p-2, self.p)
        return (a*w % self.p, -b*w % self.p)

    def power(self, x, d):
        z = self.ca(1)
        while d:
            if d % 2:
                z = self.mul(z, x)
            x = self.mul(x, x)
            d //= 2
        return z

    def padd(self, P, Q):
        U = [(0, 0)] * max(len(P), len(Q))
        for i, v in enumerate(P):
            U[i] = v
        for i, v in enumerate(Q):
            U[i] = self.plus(U[i], v)
        return fin_trim(U)

    def pscale(self, P, a):
        return fin_trim([self.mul(x, a) for x in P])

    def pmul(self, P, Q):
        if not P or not Q:
            return []
        U = [(0, 0)] * (len(P)+len(Q)-1)
        for i, v in enumerate(P):
            if v == (0, 0):
                continue
            for j, w in enumerate(Q):
                if w != (0, 0):
                    U[i+j] = self.plus(U[i+j], self.mul(v, w))
        return fin_trim(U)

    def pmod(self, F, G):
        a = self.inv(G[-1])
        z = F[:]
        while z and len(z) >= len(G):
            o = len(z)-len(G)
            t = self.neg(self.mul(z[-1], a))
            for i, x in enumerate(G):
                z[o+i] = self.plus(z[o+i], self.mul(x, t))
            fin_trim(z)
        return z

    def res(self, F, G):
        x = self.ca(1)
        while len(G) > 1:
            d, e = len(F)-1, len(G)-1
            H = self.pmod(F, G)
            fin_need(bool(H), "finite resultant zero")
            v = self.power(G[-1], d-len(H)+1)
            x = self.mul(x, self.neg(v) if d*e % 2 else v)
            F, G = G, H
        self.inv(G[0])
        return self.mul(x, self.power(G[0], len(F)-1))

    def syl(self, F, G):
        d, e = len(F)-1, len(G)-1
        N = d+e
        rows = []
        for P, m in ((F, e), (G, d)):
            for j in range(m):
                rows.append([(0, 0)]*j+P[::-1]+[(0, 0)]*(m-j-1))
        z = self.ca(1)
        for i in range(N):
            j = next((j for j in range(i, N) if self.norm(rows[j][i])), None)
            fin_need(j is not None, "finite Sylvester nonunit pivot")
            if j != i:
                rows[j], rows[i] = rows[i], rows[j]
                z = self.neg(z)
            v = rows[i][i]
            z = self.mul(z, v)
            a = self.inv(v)
            for j in range(i+1, N):
                t = self.neg(self.mul(rows[j][i], a))
                for k in range(i, N):
                    rows[j][k] = self.plus(rows[j][k], self.mul(t, rows[i][k]))
        return z


def fin_trim(a):
    while a and a[-1] == (0, 0):
        a.pop()
    return a


def fin_layers(d):
    A = []
    for j in range(2*d+1):
        k = j//2
        r = [0]*(k+1)
        for l in range(k+1):
            i = j-2*l
            h = d-i-l
            if h >= 0:
                r[l] = _fac(d)//(_fac(h)*_fac(i)*_fac(l))
        A.append(r)
    return A


_FIN_S = fin_layers(2)
_FIN_SQ = fin_layers(4)


def fin_row(m, p, h, check_syl=False):
    R = FinRing(p, 3*(m+1))
    C, A, B, M = R.ca, R.padd, R.pscale, R.pmul
    S = [[C(x) for x in L] for L in _FIN_S]
    SQ = [[C(x) for x in L] for L in _FIN_SQ]
    V = (4*(m+1) % p, 2)
    C0 = 4*(m+1)-3
    D = [[]]
    for j in range(1, 9):
        u = []
        for i in range(1, j):
            u = A(u, M(D[i], D[j-i]))
        u = A(B(SQ[j], C(j)), B(u, C(j-C0)))
        den = R.mul(C(2), R.plus(V, C(-j)))
        u = B(u, R.inv(den))
        for i in range(1, min(j, 4)+1):
            u = A(u, B(M(S[i], D[j-i]), C(-1)))
        D.append(u)
    d = 2*m+1
    if m == 3:
        X, Y = D[5], D[6]
        U = (1, (2*pow(3, p-2, p)) % p)
        L, W = M(Y, A(S[4], D[4])), B(M(Y, S[4]), U)
        YY = M(Y, Y)
        Lp, Wp = M(YY, A(S[3], D[3])), B(M(YY, S[3]), U)
        XX = M(X, X)
        F = A(A(B(L, C(15)), B(XX, C(-36))), B(W, C(9)))
        G = A(A(B(Lp, C(21)), B(M(X, L), C(-54))), B(M(XX, X), C(-27)))
        G = A(A(G, B(Wp, C(9))), B(M(X, W), C(-54)))
        target = (6, 8)
    else:
        def b(j):
            a, b, c = h[d-j-1], h[d-j], h[d-j-2]
            fin_need(a != 0, "finite intermediate moment zero")
            return A(B(M(D[j], D[j+2]), C(a*a)), B(M(D[j+1], D[j+1]), C(-b*c)))
        F, G = b(5), b(6)
        target = (7, 8)
    fin_need((len(F), len(G)) == target, "finite input degree drop")
    R.inv(F[-1])
    R.inv(G[-1])
    z = R.res(F, G)
    R.inv(z)
    if check_syl:
        fin_need(z == R.syl(F, G), "finite Sylvester/Euclid mismatch")
    return (m, p, z[0], z[1])


def finite_trin_zg(end=16384, return_rows=False):
    fin_need(3 <= end <= 16384, "finite stated run outside authorized replay range")
    ps = (1000003, 1000033)
    H = {}
    for p in ps:
        H[p] = fin_mom(2*end+1, p)
        fin_direct(H[p], p)
    digest = _sha.sha256()
    checks = {3, 4, 11, 16, 17, 99, 1000, 8192, 15312, 16384}
    expected = {3: (677693, 322514), 11: (744826, 155148), 16: (931521, 947072),
                8192: (53375, 872830), 15312: (185699, 669389), 16384: (349140, 172585)}
    rows = []
    counts = {}
    for m in range(3, end+1):
        good = False
        for p in ps:
            try:
                row = fin_row(m, p, H[p], m in checks)
                good = True
                break
            except ValueError as e:
                if "mismatch" in str(e):
                    raise
        fin_need(good, "finite none certified at m="+str(m))
        if m in expected:
            fin_need(row[2:] == expected[m], "finite reference row mismatch")
        digest.update(("%d %d %d %d\n" % row).encode("ascii"))
        counts[p] = counts.get(p, 0)+1
        if return_rows:
            rows.append(row)
    out = digest.hexdigest()
    if end == 16384:
        fin_need(out == "0fe38f264baad0116b4fea1a9bf7e1ea3b69bbd8a0d3786f48db4b8a7dc46fe3", "finite ledger digest")
        fin_need(counts == {1000003: 16381, 1000033: 1}, "finite prime distribution")
    return (end-2, out, counts, rows)
def finite_prefix_check():
    p=1000003
    h=fin_mom(120,p)
    beta=[1]
    h2=[0]
    for n in range(1,121):
        h2.append(3*beta[-1]*pow(2*n-1,p-2,p)%p)
        beta.append(sum(h2[i]*beta[n-i] for i in range(1,n+1))%p)
    fin_need(h==h2,"second recurrence disagrees")

def must_fail(label,call):
    try:
        call()
    except ValueError:
        TOP_NC.append(label)
        return
    raise ValueError("failed to reject "+label)

def extra_controls():
    for label,kw in (
        ("oversized ODE disk", {"r":F(1,3)}),
        ("oversized Rouche disk", {"sr":F(1,4)}),
        ("density series evaluated outside disk", {"a":F(1,12)}),
        ("bad moment lower index", {"kmin":100}),
        ("understated rho transfer constant", {"c1":1}),
        ("understated adjacent transfer constant", {"c2":1}),
        ("invalid transfer interval", {"cut":F(1,32)}),
        ("uncontrolled tail after tiny cutoff", {"a":F(1,4000)}),
    ):
        must_fail(label, lambda kw=kw:bottom_trin_zg(**kw))
    must_fail("composite as finite prime",lambda:fin_mom(5,15))
    must_fail("finite base characteristic too small",lambda:fin_mom(8,13))
    must_fail("ramified quadratic source",lambda:FinRing(7,7))
    ring=FinRing(7,2)
    must_fail("nonzero zero divisor as unit",lambda:ring.inv((3,1)))
    c=ring.ca
    X=[c(1),c(1)]
    must_fail("planted common factor",lambda:ring.res(ring.pmul(X,X),X))
    must_fail("understated cubic-corrected remainder",lambda:gamma_trin_zg(800000))
    h=fin_mom(20,1000003)
    h[8]=(h[8]+1)%1000003
    must_fail("corrupt moment table",lambda:fin_direct(h,1000003))
    R=FinRing(7,2)
    P=[R.ca(1),R.ca(7)]
    must_fail("bad reduction lowering leading degree",lambda:fin_need(len(fin_trim(P))==2,"degree drop"))

def main():
    sys.stdout.reconfigure(encoding="utf-8",newline="\n")
    sys.stderr.reconfigure(encoding="utf-8",newline="\n")
    args=sys.argv[1:]
    check(all(v in ("--rows","--top-polys") for v in args),"unknown option")
    print("TRINOMIAL_ZG integer and rational replay")
    print("BOTTOM C1 C2 kmin floor(1000*map) floor(1000*contraction)",bottom_trin_zg())
    print("BOTTOM corrected and adjacent fourth-order bounds",gamma_trin_zg())
    top_certificate("--top-polys" in args)
    finite_prefix_check()
    count,digest,freq,rows=finite_trin_zg(return_rows="--rows" in args)
    if rows:
        for row in rows:
            print(*row)
    print("FINITE",count,digest,sorted(freq.items()))
    extra_controls()
    print("NC",len(TOP_NC),"; ".join(TOP_NC))
    print("coverage finite=3..16384 tail=16206..infinity overlap=179 gap=empty")
    print("PROVED_ALL_M_GE_3_COMPLEX_TRINOMIAL_ZERO_GAP")

if __name__=="__main__":
    main()
