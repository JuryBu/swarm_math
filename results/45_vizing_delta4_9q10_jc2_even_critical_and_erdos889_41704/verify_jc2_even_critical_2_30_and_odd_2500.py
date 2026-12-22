import ast
import json
from math import isqrt
import sys
from fractions import Fraction
from pathlib import Path


class CheckError(RuntimeError):
    pass


def need(ok):
    if not ok:
        raise CheckError("verification failure")


# BEGIN CORE
def val(x):
    return (x & -x).bit_length()-1 if x else 100000


def inverse(a,b):
    need(a%2==1)
    x = 1
    k = 1
    while k<b:
        k = min(2*k,b)
        x = (x*(2-a*x))% (1<<k)
    return x

class Response:
    def __init__(self,q,H,bits):
        self.q,self.H,self.M = q,H,1<<bits
        nmax = 2*q+H
        self.I = [inverse(2*n-1,bits) for n in range(nmax+1)]
        C = [self.M-1]
        for n in range(1,nmax+1):
            w = sum(C[j]*C[n-j] for j in range(1,n))
            C.append(((n-1)*w+3*int(n==1))*self.I[n]%self.M)
        self.C,self.A,self.T = C,{},{}
    def linear(self,i):
        if i not in self.A:
            a = [-3*self.I[i]%self.M]
            for s in range(1,2*self.q+self.H-i+1):
                t = sum(self.C[s-j]*a[j] for j in range(s))
                a.append((6*self.C[s]+2*(i+s-1)*t)*self.I[i+s]%self.M)
            self.A[i] = a
        return self.A[i]
    def quad(self,i,j):
        key = (min(i,j),max(i,j))
        if key not in self.T:
            a,b = self.linear(i),self.linear(j)
            z = []
            mult = 1+int(i!=j)
            for s in range(2*self.q+self.H-i-j+1):
                n = i+j+s
                v = 2*sum(self.C[s-u]*z[u] for u in range(s))
                v += mult*sum(a[u]*b[s-u] for u in range(s+1))
                t = 6*(a[s]+(b[s] if i!=j else 0))
                z.append(((n-1)*v+t-3*mult*int(s==0))*self.I[n]%self.M)
            self.T[key] = z
        return self.T[key]


def kmul(x,y,T,M):
    return ((x[0]*y[0]+T*x[1]*y[1])&M,(x[0]*y[1]+x[1]*y[0])&M)


def kv(x):
    return min(2*val(x[0]),1+2*val(x[1]))


def trim_pi(x,c,T,bits):
    M = (1<<bits)-1
    if c%2:
        need(x[0]%2==0)
        x = (x[1],((x[0]>>1)*inverse(T//2,bits))&M)
    j = c//2
    need(all(y%(1<<j)==0 for y in x))
    f = inverse((T//2)**j,bits)
    return ((x[0]>>j)*f&M,(x[1]>>j)*f&M)


def critrows(K,bits):
    q,d = K.q,2*K.q
    T = 6*(d+1)
    M = (1<<bits)-1
    B = (K.quad(q,q)[0]//2)*(2*d-1)*inverse(T//2,bits)&M
    mat,fixed = [],[]
    for h in range(1,K.H+1):
        ad = K.linear(d)[h]
        row = []
        for i in list(range(q,d))+[0]:
            if i:
                ah,a0 = K.linear(i)[d+h-i],K.linear(i)[d-i]
            else:
                ah,a0 = K.C[d+h],K.C[d]
            row.append((B*(2*d-1)*ad*a0&M,B*ah&M))
        mat.append(row)
        fixed.append((0,B*ad&M))
    return fixed,mat


def project(mat,T,count,bits):
    gains = [[] for _ in mat]
    pivots = []
    for h in range(count):
        M = (1<<bits)-1
        row = mat[h]
        c = min(map(kv,row))
        need(c<=300)
        piv = next(i for i,x in enumerate(row) if kv(x)==c)
        u = [trim_pi(x,c,T,bits) for x in row]
        a,b = u[piv]
        v = inverse(a*a-T*b*b,bits)
        t = (a*v&M,-b*v&M)
        for j in range(h,len(mat)):
            f = kmul(mat[j][piv],t,T,M)
            gains[j].append(f)
            new = []
            for x,y in zip(mat[j],u):
                a,b = kmul(f,y,T,M)
                new.append(((x[0]-a)&M,(x[1]-b)&M))
            mat[j] = new
        pivots.append((c,piv))
        bits -= (c+1)//2+2
    return gains,pivots


def refine(q,H,wt,phase,bits=600,step=9):
    T = 6*(2*q+1)
    K = Response(q,H,bits+160)
    fixed,mat = critrows(K,bits+128)
    d=2*q
    if d==28:
        # lambda=3(g-1)/((2-2d)g-3), g=(pi-3)/(2d-1)
        mask=(1<<(bits+128))-1
        A=K.linear(d-1)[0]
        en=((-3*(2-2*d)-3*(2*d-1))&mask,(2-2*d)&mask)
        num=((3*(-3-(2*d-1)))&mask,3)
        topcoef=((A*en[0]-num[0])&mask,(A*en[1]-num[1])&mask)
        cut=kv(topcoef)
        topcoef=trim_pi(topcoef,cut,T,bits+128)
        en=trim_pi(en,cut,T,bits+128)
        u,v=topcoef
        den=inverse(u*u-T*v*v,bits+128)
        mult=kmul(en,(-u*den&mask,v*den&mask),T,mask)
        for row in mat:
            f=kmul(row[q-1],mult,T,mask)
            for j in list(range(q-1))+[q]:
                aj=K.C[d-1] if j==q else K.linear(q+j)[q-1-j]
                x,y=row[j]
                row[j]=((x+aj*f[0])&mask,(y+aj*f[1])&mask)
            row[q-1]=(0,0)
    for row in mat:
        for i,(u,v) in enumerate(row):
            k = wt[i]
            if k%2:
                u,v = T*v,u
            row[i] = (u*(T**(k//2)),v*(T**(k//2)))
    gains,piv = project(mat,T,2,bits+96)
    need(H<32 and len(wt)==q+1 and q==14 and H==13 and sum((c+1)//2+2 for c,i in piv)<96)
    transform=[None,((0,1),(0,1)),((T,1),(T,0))][phase]
    if transform is not None:
        for h,cols in enumerate(gains):
            if len(cols)<2: continue
            M=(1<<(bits+40))-1
            old=cols[1]
            dx=kmul(old,transform[0],T,M)
            fixed[h]=tuple((a+b)&M for a,b in zip(fixed[h],dx))
            cols[1]=kmul(old,transform[1],T,M)
    Z,E,G = [{0:(1,0)}],[2*bits],[0]
    logs = []
    for h in range(1,H+1):
        ob = bits-16*h
        need(ob>step*h+8)
        M = (1<<(ob+16))-1
        n = step*h
        z = {0:tuple(x<<n for x in fixed[h-1])}
        for j,coeff in enumerate(gains[h-1]):
            z[1<<(5*j)] = tuple(x<<n for x in coeff)
        err = 2*n+min([kv(x) for x in mat[h-1]]+[2*ob])
        for i in range(h+1):
            for j in range(i,h-i+1):
                if i==0 and j==h:
                    continue
                c = K.quad(q+i,q+j)[h-i-j]<<(step*(h-i-j))
                err = min(err,2*val(c)+min(G[i]+E[j],G[j]+E[i],E[i]+E[j]))
                for a,x in Z[i].items():
                    for b,y in Z[j].items():
                        u,v = kmul(x,y,T,M)
                        k = a+b
                        s,t = z.get(k,(0,0))
                        z[k] = ((s+c*u)&M,(t+c*v)&M)
        c = K.quad(q,q+h)[0]
        div = val(c)
        need(div<=16 and err>=2*div and all(t%(1<<div)==0 for v in z.values() for t in v))
        iv = -inverse(c>>div,ob)
        m = (1<<ob)-1
        z = {k:((x>>div)*iv&m,(y>>div)*iv&m) for k,(x,y) in z.items()}
        lo = min([kv(x) for x in z.values()]+[2*ob])
        e = min(err-2*div,2*ob-1)
        face = sorted(k for k,x in z.items() if kv(x)==lo)
        logs.append((lo-2*n,e-2*n,face))
        E.append(e)
        G.append(lo)
        Z.append(z)
    return logs,piv,Z,E,G


def weights(logs,wt,q):
    low=[0]+[min(b,e) for b,e,f in logs]
    forced=[(max(0,-b),j) for j,(b,e,f) in enumerate(logs,1) if 0 in f and b<=e]
    a=max([0]+[v for v,j in forced])
    w=[max([old,a+v]+[(q-i)*x//j for x,j in forced]) for i,(old,v) in enumerate(zip(wt,low))]
    return w+[max(wt[-1],2*a+1)]


def top_form(Z,E,h,K,bits):
    q=14
    d=2*q
    T=6*(d+1)
    m=(1<<bits)-1
    ig=inverse(2*d-1,bits)
    # k=2*((1-2d+h)g-3), l=6*(1-g); use l/k
    k=((2*(1-2*d+h)*(-3)*ig-6)&m,(2*(1-2*d+h)*ig)&m)
    l=((6+18*ig)&m,-6*ig&m)
    j=kv(k)
    a,b=trim_pi(k,j,T,bits)
    c,e=trim_pi(l,j,T,bits)
    v=inverse(a*a-T*b*b,bits)
    ratio=kmul((c,e),(a*v,-b*v),T,m)
    idx=q-h
    out={}
    err=100000
    for i in range(idx+1):
        A=K.linear(q+i)[idx-i]
        B=(A,0) if i<idx else ((A+ratio[0])&m,ratio[1])
        err=min(err,kv(B)+E[i]-18*i)
        for u,z in Z[i].items():
            xx,yy=kmul(B,z,T,m)
            old=out.get(u,(0,0))
            lift=9*(idx-i)
            out[u]=((old[0]+(xx<<lift))&m,(old[1]+(yy<<lift))&m)
    return {u:kv(z)-18*idx for u,z in out.items()},err,j


def stage():
    q=14
    w=[0]*15
    for iteration in range(2):
        logs,p,_,_,_=refine(q,13,w,0)
        w=weights(logs,w,q)
    need(w==[17,16,15,13,12,11,10,8,7,6,5,3,2,1,21])
    K=Response(14,13,800)
    table=[]
    for phase in range(3):
        logs,p,Z,E,G=refine(q,13,w,phase)
        need(p==[(6,11),(7,12)])
        aa,e,k=top_form(Z,E,1,K,420)
        table.append([aa[64],aa[0],min(v for u,v in aa.items() if u not in (0,64)),e])
        b8,e8,f8=logs[7]
        need(b8==-10 and e8>=b8 and 0 in f8)
        if phase==2:
            f,e3,k3=top_form(Z,E,3,K,420)
            need(f[0]==-10 and min(f.values())==-10 and e3>=-10 and k3==2)
            v12={u:kv(c)-18*12 for u,c in Z[12].items()}
            need(v12[64]==-16 and min(v for u,v in v12.items() if u!=64)>=-14 and E[12]-18*12>=-15)
            need(min(min(b,e) for b,e,fg in logs[:11])>=-11)
    need(table==[[-19,-17,-16,-16],[-17,-15,-14,-15],[-15,-13,-13,-14]])
    return w,table

def mixed(q,b,g,s,p):
    c = 3*(1-b)
    A = -3*pow(2*q-1,p-2,p) % p
    x,y = [A,s],[1,((2*q*c+6*b)*A+6*(c-b)-(2*q+1)*s)*pow(3,p-2,p)%p]
    for h in range(2,q+1):
        D = (2*(q+h-1)*c+6*b)*x[-1]+6*(c-b)*y[-1]
        raw = sum((1-2*q-h)*x[i]*x[h-i]-6*x[i]*y[h-i]+3*y[i]*y[h-i] for i in range(1,h))
        W = -(2*q-1)*pow(6,p-2,p)*raw
        a,j = 2*q+2*h-1,2*q+2
        den = (q*g+j) if h==q else (a*j-3*h)
        if den%p==0:
            return None
        if h==q:
            yy = W*pow(den,p-2,p)%p
            xx = g*yy%p
        else:
            xx = (j*D-3*W)*pow(den,p-2,p)%p
            yy = (a*W-h*D)*pow(den,p-2,p)%p
        x.append(xx)
        y.append(yy)
    q0 = 6*(q+1)*pow(2*q-1,p-2,p)%p
    z = (D-(4*q-1)*xx-3*yy)*pow(q0,p-2,p)%p
    q1 = (2*(0-2*q)*A*s-6*(s+A*y[1])+6*y[1])%p
    f = (-(4*q*c+6*b)*xx+6*(b-c)*yy+z*q1)%p
    h = (2*((2-4*q)*g-3)*x[-2]+6*(1-g)*y[-2])%p
    return f,h,x,y,z


def trim(a):
    while a and not a[-1]:
        a.pop()
    return a


def interpolate(ys,p):
    work = ys[:]
    poly,basis = [0]*len(ys),[1]
    for k in range(len(ys)):
        coef = work[0]
        for i,v in enumerate(basis):
            poly[i] = (poly[i]+coef*v)%p
        work = [(v-u)%p for u,v in zip(work,work[1:])]
        den = pow(k+1,p-2,p)
        basis = [((a-k*b)*den)%p for a,b in zip([0]+basis,basis+[0])]
    return trim(poly)


def gcdpoly(a,b,p):
    a,b = a[:],b[:]
    while b:
        j = pow(b[-1],p-2,p)
        while len(a)>=len(b):
            c = a[-1]*j%p
            off = len(a)-len(b)
            for i,v in enumerate(b):
                a[off+i] = (a[off+i]-c*v)%p
            trim(a)
        a,b = b,a
    return [(v*pow(a[-1],p-2,p))%p for v in a]


def good(q,b,g,p):
    if (6*(q+1)*(2*q-1)*(4*q-1))%p==0:
        return False
    rows = [mixed(q,b,g,s,p) for s in range(q+2)]
    if None in rows:
        return False
    f = interpolate([z[0] for z in rows],p)
    h = interpolate([z[1] for z in rows],p)
    return (len(f)==q+2 or len(h)==q) and gcdpoly(f,h,p)==[1]


def odd(q,b,p):
    c=3*(1-b)%p
    if (6*(2*q-1))%p==0:return None
    i6=pow(6,p-2,p)
    x=[-3*pow(2*q-1,p-2,p)%p];y=[1]
    for h in range(1,q):
        a,j=2*q+2*h-1,2*q+2
        den=(a*j-3*h)%p
        if den==0:return None
        D=(2*(q+h-1)*c+6*b)*x[-1]+6*(c-b)*y[-1]
        W=-(2*q-1)*i6*sum((1-2*q-h)*x[i]*x[h-i]-6*x[i]*y[h-i]+3*y[i]*y[h-i] for i in range(1,h))
        di=pow(den,p-2,p)
        x.append((j*D-3*W)*di%p)
        y.append((a*W-h*D)*di%p)
    for h in range(2*q-2,q-1,-1):
        R=sum((1-2*q-h)*x[i]*x[h-i]-6*x[i]*y[h-i]+3*y[i]*y[h-i] for i in range(h-q+1,q))%p
        if R:return h,R
    return None


def audit_range(odd_data,split_data):
    for q,p,b,h,res in odd_data:
        need(p>3 and all(p%d for d in range(2,isqrt(p)+1)))
        need((4*b*b-3)%p==0 and odd(q,b,p)==(h,res) and res%p!=0)

    for q,p in split_data:
        need(p>2*q+3 and all(p%d for d in range(2,isqrt(p)+1)))
        bs=[b for b in range(p) if (4*b*b-3)%p==0]
        gs=[g for g in range(p) if ((1-4*q)*g*g-6*g+3)%p==0]
        need(len(bs)==len(gs)==2 and all(good(q,b,g,p) for b in bs for g in gs))
    return len(odd_data),len(split_data)


def small(b,g,p):
    L,J=2*g+12,5*g+3
    need(L%p and J%p)
    U=(24*g+18-(32*g+24)*b*b)*pow(L,p-2,p)%p
    N=24*b**3-48*b*b-18*b+36
    V=(N-(18*b-6)*U)*pow(J,p-2,p)%p
    C=-48*b**4+72*b*b-27
    F=(C+6*U*U+((12*g+24)*b-18*g-18)*V)%p
    return U,V,F


def parity(q):
    delta=Fraction(2*(q+1),2*q-1)
    coeff=2*val(delta.numerator)-2*val(delta.denominator)
    return (q-1)%2,coeff//2


def shortrows(q):
    K=Response(q,2,40)
    rows=K.linear(2*q)[1:3]+K.quad(q,q)[1:3]+[K.quad(q,q+1)[1],K.quad(q+1,q+1)[0],K.quad(q,q+1)[0]]
    return [r%8 for r in rows],val(K.quad(q,q+2)[0])


def four(g,p):
    b=(4*g+3)*pow((3*g+4)%p,p-2,p)%p
    u=(10*g+6)*(3-4*b*b)*pow((4*g+12)%p,p-2,p)%p
    E=(18*b-6)*u-(24*b**3-48*b*b-18*b+36)
    return b,u,E%p


def critical_gap(q,b,p):
    c=3*(1-b)
    N=3*(b-c)
    D=2*q*c+3*b
    return ((1-4*q)*N*N-6*N*D+3*D*D)%p


# END CORE

ODD=[
    (432, 13, 2, 861, 5),
    (441, 613, 147, 880, 461),
    (484, 13, 2, 966, 5),
    (507, 563, 342, 1012, 16),
    (529, 73, 47, 1055, 60),
    (576, 577, 69, 1150, 455),
    (588, 13, 2, 1174, 7),
    (625, 61, 4, 1248, 53),
    (675, 37, 11, 1348, 18),
    (676, 541, 242, 1350, 306),
    (729, 947, 184, 1456, 846),
    (768, 769, 50, 1534, 416),
    (784, 877, 123, 1566, 863),
    (841, 673, 13, 1680, 90),
    (867, 971, 27, 1732, 787),
    (900, 13, 2, 1798, 3),
    (961, 769, 50, 1920, 399),
    (972, 1019, 322, 1942, 151),
    (1024, 241, 28, 2046, 145),
    (1083, 1283, 496, 2164, 273),
    (1089, 1549, 540, 2176, 1053),
    (1156, 37, 11, 2310, 24),
    (1200, 1201, 269, 2398, 594),
    (1225, 13, 2, 2448, 2),
    (1296, 61, 4, 2590, 51),
    (1323, 1381, 67, 2644, 397),
    (1369, 1451, 33, 2736, 1175),
    (1444, 109, 30, 2886, 40),
    (1452, 37, 11, 2901, 4),
    (1521, 1669, 407, 3040, 1195),
    (1587, 1847, 318, 3172, 1617),
    (1600, 37, 11, 3198, 36),
    (1681, 2017, 129, 3360, 221),
    (1728, 2087, 309, 3454, 1606),
    (1764, 2221, 712, 3526, 1004),
    (1849, 13, 2, 3696, 2),
    (1875, 13, 2, 3748, 6),
    (1936, 1549, 540, 3870, 694),
    (2025, 2437, 89, 4048, 247),
    (2028, 61, 4, 4054, 15),
    (2116, 1693, 750, 4230, 219),
    (2187, 13, 2, 4372, 10),
    (2209, 2389, 585, 4416, 2361),
    (2304, 13, 2, 4606, 4),
    (2352, 97, 5, 4702, 42),
    (2401, 2711, 1144, 4800, 269),
    (2500, 73, 47, 4998, 28),
]
SPLIT=[
    (51, 157),
    (52, 181),
    (53, 167),
    (54, 191),
    (55, 179),
    (56, 181),
    (57, 179),
    (58, 191),
    (59, 131),
    (60, 191),
    (61, 157),
    (62, 157),
    (63, 167),
    (64, 191),
    (65, 157),
    (66, 191),
    (67, 157),
    (68, 179),
    (69, 157),
    (70, 167),
    (71, 193),
    (72, 229),
    (73, 239),
    (74, 157),
    (75, 157),
    (76, 181),
    (77, 181),
    (78, 227),
    (79, 179),
    (80, 239),
    (81, 191),
    (82, 179),
    (83, 179),
    (84, 191),
    (85, 347),
    (86, 263),
    (87, 229),
    (88, 191),
    (89, 193),
    (90, 193),
    (91, 227),
    (92, 193),
    (93, 193),
    (94, 229),
    (95, 229),
    (96, 227),
    (97, 277),
    (98, 227),
    (99, 251),
    (100, 229),
]

def test_k(ns):
    q,H,b = 6,5,25
    K = ns["Response"](q,H,b)
    mask = (1<<b)-1
    for seed in (1,2):
        y = [0]*q+[(-1)**i*(seed+i) for i in range(q)]+[0]*(H+1)
        P = [-1]
        for n in range(1,2*q+H+1):
            L = sum((1-n)*P[j]*P[n-j]-6*y[j]*P[n-j]+3*y[j]*y[n-j] for j in range(1,n))
            r = ((3*int(n==1)-L-3*y[n])*ns["inverse"](2*n-1,b))&mask
            need(((2*n-1)*r+L+3*y[n]-3*int(n==1))&mask==0)
            P.append(r)
            actual = K.C[n]
            for i in range(q,min(2*q,n+1)):
                actual += y[i]*K.linear(i)[n-i]
                for j in range(i,min(2*q,n-i+1)):
                    actual += y[i]*y[j]*K.quad(i,j)[n-i-j]
            need(actual&mask==r)
    need([ns["val"](x) for x in (0,1,12,32)]==[100000,0,2,5])



def test_d(ns):
    need(ns["trim"]([6,0,3,0])==[6,0,3] and ns["trim"]([0,0])==[])
    need(ns["gcdpoly"]([0,0,2],[0,4],157)==[0,1] and ns["gcdpoly"]([3],[4],157)==[1])
    need(ns["interpolate"]([7,9,17,31,51],157)==[7,156,3])
    for q,p in ((3,157),(4,167),(10,157)):
        for b in range(p):
            if (4*b*b-3)%p:
                continue
            for g in range(p):
                if ((1-4*q)*g*g-6*g+3)%p:
                    continue
                for s in [0,1,3,7]:
                    f,h,x,y,z = ns["mixed"](q,b,g,s,p)
                    need(x[1]==s and y[0]==1 and x[-1]==g*y[-1]%p)
                    P = [-1,3*(1-b)]+[0]*(q-2)+[z*i for i in x]
                    T = [0,b]+[0]*(q-2)+[z*i for i in y]
                    for n in range(4*q+1):
                        D = sum((1-n)*P[i]*P[n-i]-6*P[i]*T[n-i]+3*T[i]*T[n-i] for i in range(max(0,n-2*q),min(n,2*q)+1))
                        D += (P[n]-3*T[n]) if n<=2*q else 0
                        D -= 3*int(n==1)
                        if n<=3*q and n!=2*q+1 or n==4*q:
                            need(not D%p)
                        if n==2*q+1:
                            need(not (D-z*f)%p)
                        if n==4*q-1:
                            need(not (D-z*z*y[-1]*h)%p)
                need(ns["good"](q,b,g,p))

def test_14(ns):
    K=ns['Response'](14,13,800)
    need(ns['kmul']((5,7),(9,2),270,65535)==(3825,73))
    need(ns['kv']((0,4))==5 and ns['kv']((12,2))==3)
    for c in range(1,9):
        x=(3,9)
        for j in range(c):
            x=ns['kmul'](x,(0,1),174,(1<<90)-1)
        z=ns['trim_pi'](x,c,174,85)
        need(tuple(t%65536 for t in z)==(3,9))
    fixed,mat=ns['critrows'](K,710)
    need([(a%512,b%512) for a,b in fixed[:2]]==[(0,358),(0,280)])
    need([(a%512,b%512) for a,b in mat[1][:5]]==[(0,404),(448,400),(384,432),(192,120),(256,264)])
    logs,p,Z,E,G=ns['refine'](14,13,[0]*15,0)
    need(tuple(t%(1<<54) for t in Z[3][1])==(7155002527186944,12452085819768832))
    w,t=ns['stage']()
    need(len(w)==15 and w[3]==13 and len(t)==3 and t[-1][-1]==-14)

def test_odd(ns):
    for q,p,b in [(3,13,2),(9,109,83),(12,13,2),(16,61,4),(20,37,11)]:
        if (4*b*b-3)%p:
            continue
        h=ns['odd'](q,b,p)
        c=3*(1-b)
        x=[-3*pow(2*q-1,p-2,p)%p]
        y=[1]
        for j in range(1,q):
            xy=[]
            for u in range(p):
                v=((2*(q+j-1)*c+6*b)*x[-1]+6*(c-b)*y[-1]-(2*(q+j)-1)*u)*pow(3,p-2,p)%p
                xx=x+[u]
                yy=y+[v]
                R=sum((1-2*q-j)*xx[i]*xx[j-i]-6*xx[i]*yy[j-i]+3*yy[i]*yy[j-i] for i in range(j+1))
                if not R%p:
                    xy.append((u,v))
            if len(xy)!=1:
                break
            u,v=xy[0]
            x.append(u)
            y.append(v)
        if len(x)==q:
            want=None
            for j in range(2*q-2,q-1,-1):
                res=sum((1-2*q-j)*x[i]*x[j-i]-6*x[i]*y[j-i]+3*y[i]*y[j-i] for i in range(j-q+1,q))%p
                if res:
                    want=j,res
                    break
            need(h==want)
    for q in range(3,89):
        a=Fraction(2*(q+1),2*q-1)
        e=(a.numerator&-a.numerator).bit_length()-(a.denominator&-a.denominator).bit_length()
        need(ns['parity'](q)==((q+1)%2,e))
    for q in (2,4,6,8,10,12,14,18,24,26,30,48):
        row,div=ns['shortrows'](q)
        need(row==[2,0,4,0,4,4 if q%4==0 else 0,2] and div==2+ns['val'](q))
    for g,bb,uu,ee in ((8,14,12,15),(13,8,0,4)):
        b,u,e=ns['four'](g,17)
        need((b,u,e)==(bb,uu,ee))
        PP=[-1,3*(1-b),3-4*b*b-u,0,g]
        TT=[0,b,u,0,1]
        for n in (3,5,6,7,8):
            rr=sum((1-n)*PP[i]*PP[n-i]-6*PP[i]*TT[n-i]+3*TT[i]*TT[n-i] for i in range(max(0,n-4),min(n,4)+1))
            rr+=PP[n]-3*TT[n] if n<=4 else 0
            need(not (rr-(e if n==3 else 0))%17)
    for q in (3,4,5,13,37):
        for b in (2,11):
            need((4*ns['critical_gap'](q,b,13)-27*(7-8*b)*(2*q-1)**2)%13==0)
    for b in range(-4,5):
        N=24*b**3-48*b*b-18*b+36
        D=18*b-6
        C=-48*b**4+72*b*b-27
        need(C*D*D+6*N*N==-108*(4*b*b-3)**2*(7*b*b+2*b-7))
    for g in (5,9):
        vtab=[]
        ftab=[]
        for b in range(19):
            u,v,f=ns['small'](b,g,19)
            N=24*b**3-48*b*b-18*b+36
            need(not ((18*b-6)*u+(5*g+3)*v-N)%19)
            P=[-1,3*(1-b),3-4*b*b-u,g*v]
            T=[0,b,u,v]
            for n in range(7):
                R=sum((1-n)*P[i]*P[n-i]-6*P[i]*T[n-i]+3*T[i]*T[n-i] for i in range(max(0,n-3),min(n,3)+1))
                R+=(P[n]-3*T[n]) if n<4 else 0
                R-=3*int(n==1)
                need(not (R-(f if n==4 else 0))%19)
            if b<5:
                vtab.append(v)
                ftab.append(f)
        V=ns['interpolate'](vtab,19)
        F=ns['interpolate'](ftab,19)
        dF=[i*c%19 for i,c in enumerate(F) if i]
        need((len(F),len(V))==(5,4) and ns['gcdpoly'](F,V,19)==[4,0,1] and ns['gcdpoly'](F,dF,19)==[1])


def test_range(ns):
    need(ns['audit_range'](ODD[:1],[(3,157)])==(1,1))

MUT=[
    (1, '1-)(htgnel_tib.)x- & x(', ')(htgnel_tib.)x- & x('),
    (1, '000001 esle x fi', '0 esle x fi'),
    (1, ')x*a-2(*x', ')x*a-3(*x'),
    (1, ')b,k*2(nim = k', ')b,k*4(nim = k'),
    (1, ')1==n(tni*3+w*)1-n(', ')1==n(tni*2+w*)1-n('),
    (1, ')stib,1-n*2(esrevni[ = I.fles', ')stib,1+n*2(esrevni[ = I.fles'),
    (1, ']M.fles%]i[I.fles*3-[ = a', ']M.fles%]i[I.fles*5-[ = a'),
    (1, 't*)1-s+i(*2+]s[C.fles*6', 't*)1-s+i(*2+]s[C.fles*4'),
    (1, ')j=!i(tni+1 = tlum', '1 = tlum'),
    (1, '))0 esle j=!i fi ]s[b(+]s[a(*6 = t', '))0 esle j=!i fi ]s[b(+]s[a(*3 = t'),
    (3, ']1[y*]1[x*T+]0[y*]0[x', ']1[y*]1[x*T-]0[y*]0[x'),
    (3, ']0[y*]1[x+]1[y*]0[x', ']0[y*]1[x-]1[y*]0[x'),
    (3, '))]1[x(lav*2+1,)]0[x(lav*2(nim', '))]1[x(lav*2,)]0[x(lav*2(nim'),
    (3, ')]1[x(lav*2+1,)]0[x(lav*2', ')]1[x(lav*2+1,)]0[x(lav*3'),
    (3, ')1>>]0[x((,]1[x( = x', ')2>>]0[x((,]1[x( = x'),
    (3, ')stib,j**)2//T((esrevni = f', ')stib,)1+j(**)2//T((esrevni = f'),
    (3, 'M&0a*da*)1-d*2(*B', 'M&0a*da*)1+d*2(*B'),
    (3, '))M&da*B,0((dneppa.dexif', '))M&da*B-,0((dneppa.dexif'),
    (3, ')M&v*b-,M&v*a( = t', ')M&v*b-,M&v*a-( = t'),
    (3, ')M&)b-]1[x(,M&)a-]0[x((', ')M&)b-]1[x(,M&)a+]0[x(('),
    (3, 'elput = ])j*5(<<1[z', 'elput = ])j*4(<<1[z'),
    (3, 'nim+)c(lav*2,rre(nim = rre', 'nim+)c(lav*2+2,rre(nim = rre'),
    (3, 'M&)v*c+t(,M&)u*c+s(', 'M&)v*c-t(,M&)u*c-s('),
    (4, ')p,2-p,3(wop*)s*)1+q*2(', ')p,2-p,3(wop*)s*)1-q*2('),
    (4, 'xx*)b*6+c*q*4(', 'xx*)b*6+c*q*3('),
    (4, ':]1-[a ton dna a elihw', ':]1-[a ton dna 1>)a(nel elihw'),
    (4, 'a nruter    \n)(pop.a', ']1-:[a nruter    \n)(pop.a'),
    (4, 'ned*)b*k-a(', 'ned*)b*k+a('),
    (4, 'v,u rof p%)u-v(', 'v,u rof p%)u+v('),
    (4, ']a ni v rof p%))p,2-p,]1-[a(wop*v([ nruter', ']a ni v rof p%v[ nruter'),
    (4, 'p%))p,2-p,]1-[a(wop*v(', 'p%))p,2-p,]1-[a(wop*v-('),
    (4, ']1[==)p,h,f(ylopdcg', ']1[=!)p,h,f(ylopdcg'),
    (4, 'q==)h(nel ro 2+q==)f(nel', 'q>)h(nel ro 2+q>)f(nel'),
    (3, ']0[f*ja+x', ']0[f*ja-x'),
    (3, ')0,T(,)1,T(', ')0,T(,)0,T('),
    (3, ']v+a,dlo[(xam', ']v-a,dlo[(xam'),
    (3, 'j//x*)i-q(', 'j//x*)i+q('),
    (3, 'gi*81+6', 'gi*81+5'),
    (3, 'm&)]0[oitar', 'm&)]1[oitar'),
    (3, ')q,w,sgol(sthgiew=w', '51*]0[=w'),
    (3, ']0[aa,]46[aa', ']46[aa,]0[aa'),
    (5, 'p%)h*3-j*a', 'p%)h*3+j*a'),
    (5, '=W        \n]1-[y*)b-c(*6+', '=W        \n]1-[y*)b-c(*4+'),
    (6, ')ser,h(==)p,b,q(ddo', ')h,ser(==)p,b,q(ddo'),
    (6, 'b rof )p,g,b,q(doog(lla', 'b rof )p,g,b,q(doog(lla ton'),
    (5, ')42+g*23(-81+g*42', ')22+g*23(-81+g*42'),
    (5, 'U*)6-b*81(-N', 'U*)6-b*81(+N'),
    (5, ')1+q(*2(noitcarF=atled', ')1-q(*2(noitcarF=atled'),
    (5, '2%)1-q( nruter', '2%q nruter'),
    (5, ')4+g*3((wop*)3+g*4(', ')4+g*3((wop*)3-g*4('),
    (5, ')b*b*4-3(*)6+g*01(', ')b*b*4-3(*)5+g*01('),
    (5, ']3:1[)q*2(raenil.K', ']2:0[)q*2(raenil.K'),
    (5, ')]0[)2+q,q(dauq.K(lav', ')]0[)1+q,q(dauq.K(lav'),
    (5, 'b*3+c*q*2=D', 'b*3-c*q*2=D'),
    (5, ')c-b(*3=N', ')c+b(*3=N'),
]

def mutations(src):
    data=src.encode("utf-8")
    need(b"\r" not in data and not data.startswith(b"\xef\xbb\xbf") and data.endswith(b"\n") and max(map(len,data.splitlines()))<=240)
    tree=ast.parse(src)
    for x in ast.walk(tree):
        need(not isinstance(x,(ast.Assert,ast.Div)) and type(x).__name__!="Match")
        need(not isinstance(x,ast.Constant) or not isinstance(x.value,float))
        need(not isinstance(x,ast.Attribute) or x.attr!="bit_count")
        need(not isinstance(x,ast.BinOp) or not isinstance(x.op,ast.Pow) or not isinstance(x.right,ast.UnaryOp))
    core=src.split("# BEGIN "+"CORE\n")[1].split("# END "+"CORE\n")[0]
    funcs=[(n.lineno,n.end_lineno) for n in ast.walk(ast.parse(core)) if isinstance(n,ast.FunctionDef)]
    extra={n.name for n in ast.walk(tree) if isinstance(n,ast.FunctionDef)}-{n.name for n in ast.walk(ast.parse(core)) if isinstance(n,ast.FunctionDef)}
    need(extra=={"need","mutations","main","test_k","test_14","test_d","test_odd","test_range"})
    groups={1:test_k,3:test_14,4:test_d,5:test_odd,6:test_range}
    for fn in groups.values():
        fn(globals())
    hits=dict.fromkeys(funcs,0)
    for g,rev,repl in MUT:
        old,new=rev[::-1],repl[::-1]
        need(core.count(old)==1 and src.count(old)==1 and old!=new)
        n=core[:core.index(old)].count("\n")+1
        key=min((r-l,l,r) for l,r in funcs if l<=n<=r)[1:]
        hits[key]+=1
        env=globals().copy()
        env["CheckError"]=CheckError
        exec(compile(core.replace(old,new),"<mutant>","exec"),env)
        try:
            groups[g](env)
        except CheckError:
            continue
        raise CheckError("survived: "+old)
    need(min(hits.values())>=2)
    return len(hits),len(MUT)


def main():
    sys.stdout.reconfigure(encoding="utf-8",newline="\n")
    sys.stderr.reconfigure(encoding="utf-8",newline="\n")
    cnt=mutations(Path(__file__).read_bytes().decode("utf-8"))
    need([q for q,p in SPLIT]==list(range(51,101)))
    need([q for q,p,b,h,res in ODD]==sorted({m*s*s for m in (1,3) for s in range(1,51) if 400<m*s*s<=2500}))

    w,stages=stage()
    print(json.dumps({"q14_weight":w,"q14_face":stages,"odd_and_even_certificates":audit_range(ODD,SPLIT),"q3_pairs":[4,4],
                      "even_q_odd_endpoint":"norm_parity","production_mutations":cnt,"status":"verified"},sort_keys=True,separators=(",",":")))


if __name__=="__main__":
    main()
