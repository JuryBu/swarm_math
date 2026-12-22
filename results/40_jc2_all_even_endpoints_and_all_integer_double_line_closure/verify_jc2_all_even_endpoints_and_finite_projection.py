import ast
import json
import sys
from fractions import Fraction
from pathlib import Path


class CheckError(Exception):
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
        need(c<=80)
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


def refine(q,H,wt,bits=900,step=7):
    T = 6*(2*q+1)
    K = Response(q,H,bits+64)
    fixed,mat = critrows(K,bits+40)
    for row in mat:
        for i,(u,v) in enumerate(row):
            k = wt[i]
            if k%2:
                u,v = T*v,u
            row[i] = (u*(T**(k//2)),v*(T**(k//2)))
    gains,piv = project(mat,T,2,bits+32)
    need(H<32 and len(wt)==q+1 and sum((c+1)//2+2 for c,i in piv)<32)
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
    return logs,piv

def batch(q):
    H = q-1
    wt = [0]*(q+1)
    for lap in range(3):
        z,p = refine(q,H,wt,26*q+220,9)
        lo = [0]+[min(b,e) for b,e,f in z]
        cert = [(max(0,-b),k+1) for k,(b,e,f) in enumerate(z) if 0 in f and b<=e]
        a = max([0]+[b for b,k in cert])
        prior = min(lo[:-1])
        b,e,f = z[-1]
        if 0 in f and b<=e and b<min(2+prior,a+1):
            return [q,lap,a,prior,b,e]
        nw = [max([w,a+v]+[(q-i)*n//k for n,k in cert]) for i,(v,w) in enumerate(zip(lo,wt))]
        nw.append(max(wt[-1],2*a+1))
        if nw==wt:
            break
        wt=nw
    return []

def pole(q):
    d = 2*q-1
    e = val(q)
    line = [Fraction(-3,2*d-1)]
    for s in (1,2):
        cc = [0,3,3]
        num = 6*cc[s]+2*(d+s-1)*sum(cc[s-j]*line[j] for j in range(s))
        line.append(Fraction(num,2*(d+s)-1))
    h1 = Fraction(-6*(4*q*(q+1)+2*q-1),(2*q-1)*(2*q+1)*(4*q+1))
    h2 = Fraction(-6*(4*q*(q+2)+2*q),(2*q-1)*(2*q+3)*(4*q+3))
    return [val(a.numerator)-val(a.denominator) for a in line[1:]+[h1,h2]],e


def edge(R,d):
    high = 1<<d
    H = (R^high)<<2
    rem = sum(1<<(2*i) for i in range(H.bit_length()) if H&(1<<i))
    while rem.bit_length()>=R.bit_length():
        rem ^= R<<(rem.bit_length()-R.bit_length())
    return H,rem


def infinity(q):
    g = Fraction(-2*(q+1),q)
    return (1-4*q)*g*g-6*g+3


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


def findprime(q,primes):
    for p in primes:
        if p<=2*q+3:
            continue
        bs = [i for i in range(1,p) if (4*i*i-3)%p==0]
        gs = [i for i in range(1,p) if ((1-4*q)*i*i-6*i+3)%p==0]
        if len(bs)!=2 or len(gs)!=2:
            continue
        if all(good(q,b,g,p) for b in bs for g in gs):
            return p
    return 0
# END CORE

C_FIX = [86, 56, 16, 112, 48, 72]
C_ROWS = [[(0, 0),
  (16, 24),
  (0, 0),
  (16, 12),
  (0, 16),
  (24, 28),
  (16, 16),
  (0, 10),
  (0, 0),
  (16, 8),
  (0, 0),
  (16, 4),
  (0, 16),
  (24, 12),
  (16, 16),
  (16, 10),
  (0, 16),
  (24, 4),
  (16, 0),
  (8, 26),
  (8, 24),
  (24, 6),
  (24, 0)],
 [(0, 8),
  (0, 16),
  (0, 16),
  (0, 8),
  (0, 24),
  (0, 24),
  (0, 8),
  (0, 28),
  (0, 20),
  (0, 16),
  (0, 16),
  (0, 24),
  (0, 8),
  (0, 24),
  (0, 8),
  (0, 28),
  (0, 20),
  (0, 8),
  (0, 24),
  (0, 12),
  (0, 4),
  (0, 4),
  (0, 8)]]
C_G = [[(0, 14)], [(64, 84), (0, 196)], [(64, 12), (0, 104)], [(128, 216), (0, 48)], [(192, 148), (0, 48)], [(0, 216), (0, 200)]]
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


def test_c(ns):
    M = (1<<48)-1
    mm,vv,tp = ns["kmul"],ns["kv"],ns["trim_pi"]
    need(mm((5,7),(9,2),270,M)==(3825,73))
    need(vv((0,4))==5 and vv((12,2))==3)
    for c in range(1,9):
        x = (3,9)
        for k in range(c):
            x = mm(x,(0,1),270,M)
        z = tp(x,c,270,48)
        need(((z[0]-3)&65535,(z[1]-9)&65535)==(0,0))
    K = ns["Response"](22,6,126)
    fixed,mat = ns["critrows"](K,110)
    need([x[1]%128 for x in fixed]==C_FIX)
    need([[(x%32,y%32) for x,y in a] for a in mat][:2]==C_ROWS)
    need([22+i for i,x in enumerate(mat[0]) if ns["kv"](x)==3]==[29,37,41,43])
    temp = [row[:] for row in mat]
    ns["project"](temp,270,1,100)
    need([22+i for i,x in enumerate(temp[1]) if ns["kv"](x)==5]==[30,38,42])
    g,p = ns["project"](mat,270,2,100)
    need(p==[(3,7),(5,8)] and all(mm(x,(1,0),270,1023)==(0,0) for a in mat[:2] for x in a))
    need([[(x%256,y%256) for x,y in a] for a in g]==C_G)
    logs,p = ns["refine"](22,8,[0]*23,340,6)
    need(p==[(3,7),(5,8)] and logs[3]==(-4,-1,[0,64]) and logs[5]==(-5,-6,[0,32,64,96]))
    need(logs[-1]==(-10,-7,[0,128]))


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
    need(ns["findprime"](3,[5,17,157,167])==157 and ns["findprime"](4,[5])==0)


def test_layer(ns):
    for q in range(4,193,4):
        cells,e = ns["pole"](q)
        need(cells==[2,1,1,e+2] and e==len(bin(q))-len(bin(q).rstrip("0")))
        root=Fraction(-2*q-2,q)
        need(ns["infinity"](q)==(1-4*q)*root*root-6*root+3<0)
    for d in [11,15,19,23]:
        for mask in range(1,1<<(d//4)):
            R0 = sum(1<<(4*k+3) for k in range(d//4) if mask&(1<<k))
            R = R0|(1<<d)
            H,rem = ns["edge"](R,d)
            z=0
            for i in range(d+1):
                if (R0<<2)&(1<<i):
                    z ^= 1<<(2*i)
            for j in range(2*d,d-1,-1):
                if z&(1<<j):
                    z ^= R<<(j-d)
            need(H==4*R0 and rem==z and 0<z<(1<<d))
    need(ns["batch"](6)==[6,0,4,-4,-3,-2])

MUT = [
    [1,"1-)(htgnel_tib.)x- & x(",")(htgnel_tib.)x- & x("],
    [1,"000001 esle x fi","0 esle x fi"],
    [1,")x*a-2(*x",")x*a-3(*x"],
    [1,")b,k*2(nim = k",")b,k*3(nim = k"],
    [1,")1==n(tni*3+w*)1-n(",")1==n(tni*2+w*)1-n("],
    [1,")stib,1-n*2(esrevni[ = I.fles",")stib,1+n*2(esrevni[ = I.fles"],
    [1,"]M.fles%]i[I.fles*3-[ = a","]M.fles%]i[I.fles*5-[ = a"],
    [1,"t*)1-s+i(*2+]s[C.fles*6","t*)1-s+i(*2+]s[C.fles*4"],
    [1,")j=!i(tni+1 = tlum","1 = tlum"],
    [1,"))0 esle j=!i fi ]s[b(+]s[a(*6 = t","))0 esle j=!i fi ]s[b(+]s[a(*3 = t"],
    [3,"]1[y*]1[x*T+]0[y*]0[x","]1[y*]1[x*T-]0[y*]0[x"],
    [3,"]0[y*]1[x+]1[y*]0[x","]0[y*]1[x-]1[y*]0[x"],
    [3,"))]1[x(lav*2+1,)]0[x(lav*2(nim","))]1[x(lav*2,)]0[x(lav*2(nim"],
    [3,")]1[x(lav*2+1,)]0[x(lav*2",")]1[x(lav*2+1,)]0[x(lav*3"],
    [3,")1>>]0[x((,]1[x( = x",")2>>]0[x((,]1[x( = x"],
    [3,")stib,j**)2//T((esrevni = f",")stib,)1+j(**)2//T((esrevni = f"],
    [3,"M&0a*da*)1-d*2(*B","M&0a*da*)1+d*2(*B"],
    [3,"))M&da*B,0((dneppa.dexif","))M&da*B-,0((dneppa.dexif"],
    [3,")M&v*b-,M&v*a( = t",")M&v*b-,M&v*a-( = t"],
    [3,")M&)b-]1[x(,M&)a-]0[x((",")M&)b-]1[x(,M&)a+]0[x(("],
    [3,"elput = ])j*5(<<1[z","elput = ])j*4(<<1[z"],
    [3,"nim+)c(lav*2,rre(nim = rre","nim+)c(lav*2+2,rre(nim = rre"],
    [3,"M&)v*c+t(,M&)u*c+s(","M&)v*c-t(,M&)u*c-s("],
    [0,")3+q*4(*)3+q*2(*)1-q*2(","2*)3+q*4(*)3+q*2(*)1-q*2("],
    [0,")1-s+d(*2+]s[cc*6",")1-s+d(*2+]s[cc*3"],
    [0,"2<<)hgih^R( = H","2<<)hgih|R( = H"],
    [0,")i<<1(&H fi",")i<<2(&H fi"],
    [0,")q,)1+q(*2-(noitcarF = g",")q,q*2-(noitcarF = g"],
    [0,"3+g*6-g*g*)q*4-1( nruter","3+g*6-g*g*)q*4+1( nruter"],
    [0,"nim<b dna e=<b dna f ni 0 fi","nim<2+b dna e=<b dna f ni 0 fi"],
    [0,"e=<b dna f ni 0 fi )z(etaremune","e=<b dna f ni ton 0 fi )z(etaremune"],
    [4,")p,2-p,3(wop*)s*)1+q*2(",")p,2-p,3(wop*)s*)1-q*2("],
    [4,"xx*)b*6+c*q*4(","xx*)b*6+c*q*3("],
    [4,":]1-[a ton dna a elihw",":]1-[a ton dna 1>)a(nel elihw"],
    [4,"a nruter    \n)(pop.a","]1-:[a nruter    \n)(pop.a"],
    [4,"ned*)b*k-a(","ned*)b*k+a("],
    [4,"v,u rof p%)u-v(","v,u rof p%)u+v("],
    [4,"]a ni v rof p%))p,2-p,]1-[a(wop*v([ nruter","]a ni v rof p%v[ nruter"],
    [4,"p%))p,2-p,]1-[a(wop*v(","p%))p,2-p,]1-[a(wop*v-("],
    [4,"]1[==)p,h,f(ylopdcg","]1[=!)p,h,f(ylopdcg"],
    [4,"q==)h(nel ro 2+q==)f(nel","q>)h(nel ro 2+q>)f(nel"],
    [4,"2=!)sg(nel ro 2=!)sb(nel","2=!)sg(nel ro 2==)sb(nel"],
    [4,")p,g,b,q(doog(lla fi",")p,g,b,q(doog(lla ton fi"],
]
def mutations(src):
    data=src.encode("utf-8")
    need(b"\r" not in data and not data.startswith(b"\xef\xbb\xbf") and data.endswith(b"\n"))
    need(max(map(len,data.splitlines()))<=240)
    tree=ast.parse(src)
    for x in ast.walk(tree):
        need(not isinstance(x,(ast.Assert,ast.Div)))
        need(not isinstance(x,ast.Constant) or not isinstance(x.value,float))
        need(not isinstance(x,ast.Attribute) or x.attr!="bit_count")
        need(not isinstance(x,ast.BinOp) or not isinstance(x.op,ast.Pow) or not isinstance(x.right,ast.UnaryOp))
    core=src.split("# BEGIN "+"CORE\n")[1].split("# END "+"CORE\n")[0]
    funcs=[(n.lineno,n.end_lineno) for n in ast.walk(ast.parse(core)) if isinstance(n,ast.FunctionDef)]
    extra={x.name for x in ast.walk(tree) if isinstance(x,ast.FunctionDef)}-{x.name for x in ast.walk(ast.parse(core)) if isinstance(x,ast.FunctionDef)}
    need(extra=={"need","mutations","main","test_k","test_c","test_d","test_layer"})
    groups={0:test_layer,1:test_k,3:test_c,4:test_d}
    for fn in groups.values():
        fn(globals())
    hits=dict.fromkeys(funcs,0)
    for g,a,b in MUT:
        old,new=a[::-1],b[::-1]
        need(src.count(old)==1 and core.count(old)==1)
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
    return len(funcs),len(MUT)


def main():
    sys.stdout.reconfigure(encoding="utf-8",newline="\n")
    sys.stderr.reconfigure(encoding="utf-8",newline="\n")
    counts=mutations(Path(__file__).read_bytes().decode("utf-8"))
    qs=[6,10,12,18,20,24,26,28,30]
    batch_rows=[batch(q) for q in qs]
    need(all(row and row[0]==q for row,q in zip(batch_rows,qs)))
    primes=[p for p in range(137,601) if all(p%z for z in range(2,p) if z*z<=p)]
    dense_rows=[findprime(q,primes) for q in range(3,51)]
    need(all(dense_rows))
    print(json.dumps({"critical":batch_rows,"mixed_primes_from_3":dense_rows,"production_and_mutants":counts,"status":"verified"},sort_keys=True,separators=(",",":")))


if __name__=="__main__":
    main()
