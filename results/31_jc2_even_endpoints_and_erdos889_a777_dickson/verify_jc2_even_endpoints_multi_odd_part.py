# -*- coding: utf-8 -*-
"""stage. Deterministic certificates over two residue fields; see the finite-module lift in the report."""
import ast
import hashlib
import itertools
import math
import sys
from fractions import Fraction
from pathlib import Path


class CheckError(Exception):
    pass


def need(ok, message):
    if not ok:
        raise CheckError(message)


# BEGIN CORE
def ord2(n):
    return (n & -n).bit_length()-1


def layers(m,e):
    return [ord2(5*m+s+2*m*(m+2*s)*(1<<e)) for s in range(1,(m+1)//2)]


def budget(cs,bits):
    for c in cs:
        bits-=max(0,c-3)
    return bits


def families(e):
    return [m for m in range(3,129,2) if budget(layers(m,e),3)>=1]


def alpha(k):
    return math.prod(1-2*j for j in range(k))


def ratio(q,k,u):
    v=k-u
    D=q+k-1+2*q*(q+2*k)
    T=(2*q-1)*(2*q+4*k-1)
    return Fraction(T*(D+8*u*v),D*(T+16*u*v))


def convolution(L,kernel,A,B,half):
    if half:
        return sum(math.comb(L,u)*kernel(u,L-u)*A[u]*B[L-u] for u in range(L+1))//2
    return sum(math.comb(L,u)*kernel(u,L-u)*A[u]*B[L-u] for u in range(L+1))


def group_bound(e,w,h,b,critical):
    if critical:
        return 2*(e-w+h)-1+b
    return 2*(e+2-w+h-b)


def row_prices(e,w,k,j,b,nu,critical):
    f=sum(ord2(z) for z in range(k-j+1,k+1))
    return 2*(nu-2-w+f)+(j*(2*e-1)+b if critical else 2*(j*(e+2)-b))


def bottom(k, mod):
    c = [-1]
    for n in range(1, k+1):
        w = sum(c[i]*c[n-i] for i in range(1, n))
        c.append((3*(n == 1)+(n-1)*w)*pow(2*n-1, -1, mod) % mod)
    return c


def linear(i, l, c, mod):
    a = []
    for u in range(l+1):
        n = i+u
        z = sum(c[u-s]*a[s] for s in range(u))
        a.append((6*c[u]+3*(u == 0)+2*(n-1)*z)*pow(2*n-1, -1, mod) % mod)
    return a


def quad(i, j, l, mod):
    c = bottom(l, mod)
    a, b = linear(i, l, c, mod), linear(j, l, c, mod)
    mult = 1+int(i != j)
    h = []
    for u in range(l+1):
        n = i+j+u
        z = sum(c[u-s]*h[s] for s in range(u))
        y = sum(a[s]*b[u-s] for s in range(u+1))
        top = (n-1)*y+3*(a[u]+b[u])-3*(u == 0)
        h.append((2*(n-1)*z+mult*top)*pow(2*n-1, -1, mod) % mod)
    return h


def direct(i, j, mod):
    if i == j:
        num = -6*(i+1)
        den = (2*i-1)*(4*i-1)
    else:
        num = -6*(4*i*j+i+j-2)
        den = (2*i-1)*(2*j-1)*(2*i+2*j-1)
    return num*pow(den, -1, mod) % mod


def fprod(A, B):
    out = set()
    for i, j in A:
        for k, l in B:
            out ^= {(i+k, j+l)}
    return out


def partial(A, axis):
    if axis == 0:
        return {(i-1, j) for i, j in A if i % 2}
    return {(i, j-1) for i, j in A if j % 2}


def cart(A, axis):
    return {(i//2, j//2) for i, j in A if (i % 2, j % 2) == ((1, 0) if axis == 0 else (0, 1))}


def geometry(f, g):
    fx, fy, gx, gy = partial(f, 0), partial(f, 1), partial(g, 0), partial(g, 1)
    jac = fprod(fx, gy) ^ fprod(fy, gx)
    px, py = fprod(f, gx), fprod(f, gy) ^ {(1, 0)}
    dc = partial(cart(px, 0), 1) ^ partial(cart(py, 1), 0)
    return jac, dc


def roots(q, p):
    d = 2*q-1
    return [v for v in range(p) if ((1-2*d)*v*v-6*v+3) % p == 0]


def evaluate(q, p, g, z):
    d = 2*q-1
    g1 = 3*(g-1)*pow((2-2*d)*g-3, -1, p) % p
    P, Y = [-1], [0]
    for i in range(1, d+1):
        v = (1-i)*sum(P[j]*P[i-j] for j in range(1, i))-3*(i == 1)
        v -= 6*sum(Y[j]*P[i-j] for j in range(1, i))
        if i < q:
            a, b = -v*pow(2*i-1, -1, p) % p, 0
        elif i < d-1:
            a = z[i-q]
            b = (-v-(2*i-1)*a)*pow(3, -1, p) % p
        else:
            h = g1 if i == d-1 else g
            b = -v*pow((2*i-1)*h+3, -1, p) % p
            a = h*b % p
        P.append(a)
        Y.append(b)
    return P, Y


def global_rows(P, Y, prime):
    d = len(P)-1
    rr = []
    for n in range(d+1, 2*d+1):
        t = range(n-d, d+1)
        rr.append(sum((1-n)*P[i]*P[n-i]-6*Y[i]*P[n-i]+3*Y[i]*Y[n-i] for i in t) % prime)
    return rr


def affine_cols(q, p, g):
    def ev(x):
        P, Y = evaluate(q, p, g, x)
        return global_rows(P, Y, p)
    n = q-2
    x = [0]*n
    zero = ev(x)
    cols = {(): zero}
    half = pow(2, -1, p)
    for i in range(n):
        x[i] = 1
        a = ev(x)
        x[i] = -1
        b = ev(x)
        x[i] = 0
        cols[(q+i,)] = [(u-v)*half % p for u, v in zip(a, b)]
        cols[(q+i, q+i)] = [((u+v)*half-w) % p for u, v, w in zip(a, b, zero)]
    for i, j in itertools.combinations(range(n), 2):
        x[i] = x[j] = 1
        a = ev(x)
        x[i] = x[j] = 0
        arr = (a, zero, cols[(q+i,)], cols[(q+j,)], cols[(q+i, q+i)], cols[(q+j, q+j)])
        cols[(q+i, q+j)] = [(u-v-l-h-f-s) % p for u, v, l, h, f, s in zip(*arr)]
    return cols


class Pack:
    def __init__(self,p,n):
        need(0<p<128 and sum((1,256%p,65536%p,16777216%p))*255<65536,'lane domain')
        self.p=p
        self.u=((1<<(32*n))-1)//((1<<32)-1)
        self.mask=255*self.u
        self.qmask=65535*self.u
        self.bias=(256-p)*self.u
    def red(self,z):
        p=self.p
        a=z-p*((z*((1<<16)//p)>>16)&self.qmask)
        return a-p*(((a+self.bias)>>8)&self.u)
    def wide(self,z):
        m=self.mask;p=self.p
        return self.red((z&m)+((z>>8)&m)*(256%p)+((z>>16)&m)*(65536%p)+((z>>24)&m)*(16777216%p))
    def ins(self,G,w):
        p=self.p
        while w:
            j=(w.bit_length()-1)//32
            h=w>>(32*j)
            if j not in G:
                G[j]=self.red(w*pow(h,-1,p))
                return j
            w=self.red(w+(p-h)*G[j])
            need(w.bit_length()<=32*j,"nondecreasing elimination")
        return -1

def termlist(n,d):
    return sorted((t for k in range(d+1) for t in itertools.combinations_with_replacement(range(n),k)),key=lambda t:(len(t),sum(t),-sum(x*x for x in t),t))

def plus(t,z):
    return tuple(sorted(t+z))

def degree3(terms,given,p):
    idx={t:j for j,t in enumerate(terms)}
    F=Pack(p,len(idx));G={};todo=[]
    for v in given:
        j=F.ins(G,sum(c<<(32*idx[z]) for z,c in v.items()))
        if j>=0 and len(terms[j])<3:todo.append(j)
    n=sum(len(t)==1 for t in terms)
    for j in todo:
        w=G[j];vv=[(t,(w>>(32*i))&255) for i,t in enumerate(terms[:j+1]) if (w>>(32*i))&255]
        for k in range(n):
            h=F.ins(G,sum(c<<(32*idx[plus(t,(k,))]) for t,c in vv))
            if h>=0 and len(terms[h])<3:todo.append(h)
        if 0 in G:break
    return G

def closure4(q,p,g,cap=10):
    n=q-2;d=2*q-1;cols=affine_cols(q,p,g)
    given=[{tuple(i-q for i in t):a[r] for t,a in cols.items() if a[r]} for r in range(d-2)]
    terms=termlist(n,3);all4=termlist(n,4);ix={t:i for i,t in enumerate(all4)}
    hist=[]
    for step in range(cap):
        G=degree3(terms,given,p)
        if 0 in G:
            need(G[0]==1,'normalized constant')
            return hist+[('UNIT',len(G))],0
        minimal={}
        for j,w in sorted(G.items()):
            t=terms[j]
            if not any(s in minimal for k in range(len(t)) for s in itertools.combinations(t,k)):
                minimal[t]=[(z,(-((w>>(32*i))&255))%p) for i,z in enumerate(terms[:j]) if (w>>(32*i))&255]
        plans=[];std=[]
        for t in all4:
            routes={}
            for k in range(1,min(3,len(t))+1):
                for s in itertools.combinations(t,k):
                    if s in minimal and s not in routes:
                        x=list(t)
                        for a in s:x.remove(a)
                        routes[s]=tuple(x)
            plans.append(sorted(routes.items(),key=lambda x:len(minimal[x[0]])))
            if not routes:std.append(t)
        ixstd={t:j for j,t in enumerate(std)};F=Pack(p,len(std));NF=[];G4={};delta=[]
        for i,t in enumerate(all4):
            routes=plans[i]
            if not routes:
                NF.append(1<<(32*ixstd[t]));continue
            v=None
            for h,(s,extra) in enumerate(routes):
                if h and len(t)<4:break
                if h and plus(s,routes[0][0])==t:continue
                w=F.wide(sum(c*NF[ix[plus(z,extra)]] for z,c in minimal[s]))
                if h==0:
                    NF.append(w);v=w
                else:
                    j=F.ins(G4,F.red(w+(p-1)*v))
                    if j>=0 and len(std[j])<=3:
                        b=G4[j]
                        delta.append({z:(b>>(32*a))&255 for a,z in enumerate(std[:j+1]) if (b>>(32*a))&255})
            if len(delta)>=160:break
        low=[sum(len(terms[j])==k for j in G) for k in range(4)]
        hist.append((low,len(std),len(G4),len(delta)))
        if not delta:return hist,-1
        given.extend(delta)
    return hist,-2
def local_data(q,p,g):
    d=2*q-1
    slope=3*(g-1)*pow((2-2*d)*g-3,-1,p)%p
    den=[3,1-2*d,(2-2*d)*g-3,(2*d-3)*slope+3,(2*d-1)*g+3]
    den.extend(2*i-1 for i in range(1,q))
    sq=[(4*i*i+2*i-2)*pow(3,-1,p)%p for i in range(q,d-1)]
    return [v%p for v in den],sq


def bottom_control():
    # Coefficient polynomials in b over Q, before imposing 4*b*b-3=0.
    P=((-1,), (3,-3));Y=((0,), (0,1));rows=[]
    for n in range(3):
        v=[0,0,0]
        if n<2:
            for j,c in enumerate(P[n]):v[j]+=c
            for j,c in enumerate(Y[n]):v[j]-=3*c
        v[0]-=3*(n==1)
        for i in range(max(0,n-1),min(1,n)+1):
            for a,b,w in ((P[i],P[n-i],1-n),(Y[i],P[n-i],-6),(Y[i],Y[n-i],3)):
                for u,c in enumerate(a):
                    for z,h in enumerate(b):v[u+z]+=c*h*w
        rows.append(v)
    return rows


# END CORE
def verify_response():
    # Independent direct solution over Z/M[e,f]/(e^2,f^2), using the original E.
    mod = 256
    def prod(v, w):
        return [v[0]*w[0], v[0]*w[1]+v[1]*w[0], v[0]*w[2]+v[2]*w[0], sum(v[j]*w[3-j] for j in range(4))]
    for i, j in ((4, 4), (6, 8), (3, 5), (4, 5), (12, 12), (9, 9), (8, 16)):
        low, add = [[-1, 0, 0, 0]], [[0, 0, 0, 0]]
        for n in range(1, i+j+3):
            y = [0, int(n == i), int(n == j), 0]
            add.append(y)
            z = [3*int(n == 1), -3*y[1], -3*y[2], 0]
            for k in range(1, n):
                aa, ab, bb = prod(low[k], low[n-k]), prod(add[k], low[n-k]), prod(add[k], add[n-k])
                for h in range(4):
                    z[h] += (n-1)*aa[h]+6*ab[h]-3*bb[h]
            low.append([v*pow(2*n-1, -1, mod) % mod for v in z])
        need([w[0] % mod for w in low] == [x % mod for x in bottom(i+j+2, mod)], 'bottom')
        need([w[1] for w in low[i:i+4]] == linear(i, 3, bottom(3, mod), mod), 'linear')
        t = 2 if i == j else 1
        need([w[3] for w in low[i+j:]] == [x*t % mod for x in quad(i, j, 2, mod)], 'quadratic')
        need(quad(i, j, 0, mod)[0] == direct(i, j, mod), 'direct')

def check_clocks():
    good=[3,5,7,9,11,13,15,17,19,21,23,27,29,31,33,39,43,45,55]
    for m in range(3,131,2):
        for e in (2,3,6,7,9):
            N=2**e;q=m*N;vv=[]
            for s in range(1,(m+1)//2):
                k=s*N+1
                D=q+k-1+2*q*(q+2*k)
                vv.append(len(bin(D))-len(bin(D).rstrip("0"))-e)
            need(vv==layers(m,e),'resonance levels')
            need(budget(vv,5)==5-sum(c-3 for c in vv if c>3),'budget')
    need(families(7)==families(12)==good,'stable families')
    for k in range(2,44):
        a=[alpha(j) for j in range(k+1)]
        need(sum(math.comb(k,u)*a[u]*a[k-u] for u in range(k+1))==0,'square of series')
        b=sum(math.comb(k-2,u-1)*a[u]*a[k-u] for u in range(1,k))
        need(b==(-2)**(k-2)*math.factorial(k-2),'differentiated series')
    for q in (8,48,128):
        for k in range(2,19):
            for u in range(k+1):
                i,j=q+2*u,q+2*(k-u)
                den=(2*i-1)*(2*j-1)*(2*i+2*j-1)
                h=Fraction(-6*(4*i*j+i+j-2),den)
                b=Fraction(-6*(4*q*(q+2*k)+2*q+2*k-2),(2*q-1)*(2*q+4*k-1)*(4*q+4*k-1))
                need(ratio(q,k,u)==h/b,'flat coefficient ratio')
    for L in (4,8,16,32,48,64,96,128):
        t=ord2(L);M=1<<t
        A=[1]+[1+(1<<max(1,ord2(i)))*(i%5-2) for i in range(1,L+1)]
        B=[1]+[1+(1<<max(1,ord2(i)))*(i%7-3) for i in range(1,L+1)]
        for half in (False,True):
            fn=lambda u,v: 3+2*(u+v)+4*u*v
            D=A if half else B
            ans=convolution(L,fn,A,D,half)
            z=sum(math.comb(L,u)*fn(u,L-u)*A[u]*D[L-u] for u in range(L+1))
            need(ans*(1+int(half))==z and ans%M==0,'sparse lifting')
    for crit in (0,1):
        for e in (3,7,9):
            q=5<<e
            for k in (2,3,9,(1<<e)+1):
                w=ord2(q+k-1+2*q*(q+2*k));h=ord2(k-1)
                for b in (0,1,2):
                    for j in range(1, min(k,5)+1):
                        nu=2;fac=ord2(math.factorial(k)//math.factorial(k-j))
                        X2=1-2*e if crit else -2*e-4
                        Z2=1 if crit else -2
                        val=2*(nu-2-w+fac)-j*X2+b*Z2
                        need(row_prices(e,w,k,j,b,nu,crit)==val,'actual valuation')
                        if j==1:
                            need(group_bound(e,w,h,b,crit)==val+2*h-2*ord2(k),'group loss')


def check_walls():
    need(fprod({(0,0),(1,0)},{(0,0),(1,0)})=={(0,0),(2,0)},'square in F2')
    f={(1,0),(2,1),(4,0),(6,2)};g={(0,1),(5,0),(6,1),(7,2),(8,3)}
    need(geometry(f,g)==({(0,0)},{(0,0),(3,0),(4,1)}),'Cartier')
    need(geometry({(1,0),(0,2)},{(0,1)})==({(0,0)},set()),'shear')
    for x,y in ((0,1),(1,0),(1,1)):
        need([sum(x**i*y**j for i,j in h)%2 for h in (f,g)]==[0,1],'collision')
    need(bottom_control()==[[0,0,0],[0,0,0],[-9,0,12]],'exact annihilator')


def check_affine():
    q=7;p=97
    for pp in (97,103,109,127):
        if len(roots(q,pp))==2:
            p=pp;break
    need(roots(22,97)==[18,31] and roots(22,103)==[76,96],'split')
    for pp in (97,103):
        for g in roots(22,pp):
            dd,ss=local_data(22,pp,g)
            need(all(dd) and all(ss) and len(dd)==26 and len(ss)==20,'integral model')
            need(ss==[2*(2*j-1)*(j+1)*pow(3,-1,pp)%pp for j in range(22,42)],'square identity')
    d=2*q-1
    for g in roots(q,p):
        z=[(j*7+5)%p for j in range(q-2)];P,Y=evaluate(q,p,g,z);cols=affine_cols(q,p,g)
        for n in range(1,2*d+1):
            v=(P[n]-3*Y[n] if n<=d else 0)-3*(n==1)
            for i in range(max(0,n-d),min(d,n)+1):
                j=n-i
                v+=(1-n)*P[i]*P[j]+3*Y[i]*(Y[j]-2*P[j])
            if n<=d or n>=2*d-1: need(v%p==0,'original low/top')
            else:
                zz=sum(math.prod(z[i-q] for i in t)*a[n-d-1] for t,a in cols.items())
                need(v%p==zz%p,'real affine rows')
        dd,ss=local_data(q,p,g)
        need(all(dd) and ss==[cols[(i,i)][2*i-d-1] for i in range(q,d-1)],'square pivots from E')


def check_packing():
    for p in (97,103,127):
        F=Pack(p,6);need(F.u==sum(1<<(32*i) for i in range(6)),'lane scaffold')
        for a in range(p*p+1):need(F.red(a)==a%p,'integer bulk residual')
        for l in range(1,12):
            for high in (False,True):
                a=[((13+l*i+5*i*i)*(7734751 if high else 113))%(30000000 if high else p*p) for i in range(6)]
                z=sum(v<<(32*i) for i,v in enumerate(a))
                need((F.wide(z) if high else F.red(z))==sum((v%p)<<(32*i) for i,v in enumerate(a)),'lane arithmetic')
        G={};a=(7<<32)+11;b=(13<<32)+2
        need(F.ins(G,a)==1 and F.ins(G,b)==0 and G[0]==1 and F.ins(G,b)==-1,'row reduction')
    need(termlist(3,2)==[(),(0,),(1,),(2,),(0,0),(0,1),(0,2),(1,1),(1,2),(2,2)],'monomial order')
    need(plus((1,3),(0,2))==(0,1,2,3),'multiplication')
    t=termlist(2,3);D=degree3(t,[{(0,):1,():2},{(1,):1,():5}],97)
    need(len(D)==9 and 0 not in D,'linear quotient')


def check_solver():
    h,v=closure4(14,127,22)
    need(v==0 and h[-1]==('UNIT',116),'small unit')
    need(h[0][0]==[0,0,30,346] and h[0][1:]==(79,79,79),'fourth degree route')


MUT = {
    'clocks': [
        ('286e2026202d6e292e6269745f6c656e67746828292d31',
         '286e2026202d6e292e6269745f6c656e6774682829'),
        ('352a6d2b732b322a6d2a286d2b322a7329',
         '352a6d2b732b322a6d2a286d2b7329'),
        ('72616e676528312c286d2b31292f2f3229',
         '72616e676528312c286d2d31292f2f3229'),
        ('626974732d3d6d617828302c632d3329',
         '626974732d3d6d617828302c632d3429'),
        ('72616e676528332c3132392c3229',
         '72616e676528352c3132392c3229'),
        ('627564676574286c6179657273286d2c65292c33293e3d31',
         '627564676574286c6179657273286d2c65292c33293e3d32'),
        ('312d322a6a20666f72206a20696e2072616e6765286b29',
         '312b322a6a20666f72206a20696e2072616e6765286b29'),
        ('542a28442b382a752a7629',
         '542a28442b342a752a7629'),
        ('442a28542b31362a752a7629',
         '442a28542b382a752a7629'),
        ('666f72207520696e2072616e6765284c2b3129292f2f32',
         '666f72207520696e2072616e6765284c29292f2f32'),
        ('2020202072657475726e2073756d286d6174682e636f6d62284c2c75292a6b65726e656c28752c4c2d75292a415b755d2a425b4c2d755d20666f72207520696e2072616e6765284c2b3129290a',
         '2020202072657475726e2073756d286d6174682e636f6d62284c2c75292a6b65726e656c28752c4c2d75292a415b755d2a425b4c2d755d20666f72207520696e2072616e676528312c4c2b3129290a'),
        ('322a28652d772b68292d312b62',
         '322a28652d772b68292b312b62'),
        ('322a28652b322d772b682d6229',
         '322a28652b322d772b682b6229'),
        ('666f72207a20696e2072616e6765286b2d6a2b312c6b2b3129',
         '666f72207a20696e2072616e6765286b2d6a2b322c6b2b3129'),
        ('6a2a28322a652d31292b62',
         '6a2a28322a652b31292b62'),
    ],
    'response': [
        ('332a286e203d3d2031292b286e2d31292a77',
         '332a286e203d3d2031292b6e2a77'),
        ('666f72206920696e2072616e676528312c206e29290a2020202020202020632e617070656e64',
         '666f72206920696e2072616e676528312c206e2d3129290a2020202020202020632e617070656e64'),
        ('362a635b755d2b332a2875203d3d203029',
         '362a635b755d2b332a2875203d3d203129'),
        ('635b752d735d2a615b735d',
         '635b752d735d2a615b735d2a32'),
        ('6d756c74203d20312b696e74286920213d206a29',
         '6d756c74203d20312b696e742869203d3d206a29'),
        ('615b735d2a625b752d735d',
         '322a615b735d2a625b752d735d'),
        ('6e756d203d202d362a28692b3129',
         '6e756d203d202d362a28692d3129'),
        ('342a692a6a2b692b6a2d32',
         '342a692a6a2b692b6a2b32'),
    ],
    'walls': [
        ('6f7574205e3d207b28692b6b2c206a2b6c297d',
         '6f7574207c3d207b28692b6b2c206a2b6c297d'),
        ('69662069202520327d',
         '6966206e6f742069202520327d'),
        ('6966206a202520327d',
         '6966206e6f74206a202520327d'),
        ('2828312c2030292069662061786973203d3d203020656c73652028302c20312929',
         '2828302c2030292069662061786973203d3d203020656c73652028302c20312929'),
        ('6670726f642866782c20677929205e206670726f642866792c20677829',
         '6670726f642866782c20677829205e206670726f642866792c20677929'),
        ('7061727469616c28636172742870792c2031292c203029',
         '7061727469616c28636172742870792c2031292c203129'),
        ('503d28282d312c292c2028332c2d332929',
         '503d28282d312c292c2028322c2d332929'),
        ('28595b695d2c505b6e2d695d2c2d3629',
         '28595b695d2c505b6e2d695d2c2d3529'),
    ],
    'affine': [
        ('28312d322a64292a762a762d362a762b33',
         '28312d322a64292a762a762d352a762b33'),
        ('6731203d20332a28672d3129',
         '6731203d20332a28672b3129'),
        ('28312d69292a73756d28505b6a5d2a505b692d6a5d',
         '28322d69292a73756d28505b6a5d2a505b692d6a5d'),
        ('76202d3d20362a73756d28595b6a5d2a505b692d6a5d',
         '76202d3d20352a73756d28595b6a5d2a505b692d6a5d'),
        ('28312d6e292a505b695d2a505b6e2d695d2d362a595b695d2a505b6e2d695d',
         '28312d6e292a505b695d2a505b6e2d695d2d352a595b695d2a505b6e2d695d'),
        ('28752d76292a68616c6620252070',
         '28752b76292a68616c6620252070'),
        ('2828752b76292a68616c662d772920252070',
         '2828752b76292a68616c662b772920252070'),
        ('28752d762d6c2d682d662d732920252070',
         '28752d762b6c2d682d662d732920252070'),
        ('502c2059203d206576616c7561746528712c20702c20672c207829',
         '502c2059203d206576616c7561746528712c20702c20672c20785b3a3a2d315d29'),
        ('28342a692a692b322a692d32292a706f7728332c2d312c7029',
         '28342a692a692b322a692b32292a706f7728332c2d312c7029'),
        ('72616e676528312c7129290a2020202073713d',
         '72616e676528322c7129290a2020202073713d'),
    ],
    'packing': [
        ('73656c662e716d61736b3d36353533352a73656c662e75',
         '73656c662e716d61736b3d3235352a73656c662e75'),
        ('73656c662e6d61736b3d3235352a73656c662e75',
         '73656c662e6d61736b3d3132372a73656c662e75'),
        ('73656c662e626961733d283235362d70292a73656c662e75',
         '73656c662e626961733d283235352d70292a73656c662e75'),
        ('28287a3e3e313629266d292a283635353336257029',
         '28287a3e3e313629266d292a283635353335257029'),
        ('28287a3e3e323429266d292a283136373737323136257029',
         '28287a3e3e323429266d292a283136373737323135257029'),
        ('72657475726e20612d702a282828612b73656c662e62696173293e3e38292673656c662e7529',
         '72657475726e2061'),
        ('475b6a5d3d73656c662e72656428772a706f7728682c2d312c702929',
         '475b6a5d3d73656c662e726564287729'),
        ('72657475726e207475706c6528736f7274656428742b7a2929',
         '72657475726e207475706c6528742b7a29'),
        ('2d73756d28782a7820666f72207820696e2074292c74',
         '73756d28782a7820666f72207820696e2074292c74'),
        ('666f72206b20696e2072616e6765286e293a0a202020202020202020202020683d462e696e73',
         '666f72206b20696e2072616e6765286e2d31293a0a202020202020202020202020683d462e696e73'),
    ],
    'solver': [
        ('666f72207220696e2072616e676528642d32295d',
         '666f72207220696e2072616e676528642d33295d'),
        ('6966206c656e2864656c7461293e3d3136303a627265616b',
         '6966206c656e2864656c7461293e3d32303a627265616b'),
        ('6966206a3e3d3020616e64206c656e287374645b6a5d293c3d333a',
         '6966206a3e3d3020616e64206c656e287374645b6a5d293c3d323a'),
        ('676976656e2e657874656e642864656c746129',
         '676976656e2e657874656e642864656c74615b3a315d29'),
        ('6966206820616e64206c656e2874293c343a627265616b',
         '6966206820616e64206c656e2874293c3d343a627265616b'),
        ('6966207320696e206d696e696d616c20616e642073206e6f7420696e20726f757465733a',
         '6966207320696e206d696e696d616c20616e642073206e6f7420696e20726f7574657320616e64206c656e28726f75746573293c313a'),
        ('666f72206a20696e20746f646f3a',
         '666f72206a20696e20746f646f5b3a315d3a'),
    ],
}


def check_mutations(src):
    start=src.index('# BEGIN CORE\n')+len('# BEGIN CORE\n')
    end=src.index('# END CORE\n')
    core=src[start:end]
    tests=src[end:src.index('\nMUT = ')]
    seen=set()
    scopes=set()
    for grp,pairs in MUT.items():
        for before,after in pairs:
            a,b=bytes.fromhex(before).decode('utf-8'),bytes.fromhex(after).decode('utf-8')
            need(core.count(a)==1 and a!=b,'nonunique anchor '+a)
            pos=core.index(a)
            line=core[:pos].count('\n')+1
            names=[(n.end_lineno-n.lineno,n.name) for n in ast.walk(ast.parse(core)) if isinstance(n,ast.FunctionDef) and n.lineno<=line<=n.end_lineno]
            name=min(names)[1] if names else None
            need(name is not None,'outside a production function')
            scopes.add(name)
            if (a,b) in seen:raise CheckError('duplicate mutant')
            seen.add((a,b))
            space=dict(globals())
            exec(compile(core.replace(a,b)+tests,'<source-mutation>','exec'),space)
            try:
                space['verify_response' if grp=='response' else 'check_'+grp]()
            except CheckError:
                continue
            raise CheckError('surviving source mutation '+a)
    owners={n.name for n in ast.walk(ast.parse(core)) if isinstance(n,ast.FunctionDef)}
    need(owners==scopes,'uncovered production function '+repr(owners-scopes))
    return len(seen),len(scopes)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    raw=Path(__file__).read_bytes();src=raw.decode('utf-8')
    need(not raw.startswith(b'\xef\xbb\xbf') and b'\r' not in raw and max(map(len,raw.splitlines()))<=240,'hygiene')
    for node in ast.walk(ast.parse(src,feature_version=9)):
        need(type(node).__name__ not in ('Match','Assert'),'forbidden AST')
        need(not isinstance(node,ast.Attribute) or node.attr!='bit_count','version')
        need(not isinstance(node,ast.Constant) or not isinstance(node.value,float),'float literal')
        need(not (isinstance(node,ast.BinOp) and isinstance(node.op,ast.Pow) and isinstance(node.right,ast.UnaryOp)),'negative power')
    check_clocks();verify_response();check_walls();check_affine();check_packing();check_solver()
    k,z=check_mutations(src)
    print('Clock: sparse precision of arbitrary order; dense 3-bit budget; 19 odd parts for e>=7')
    for p,g in ((97,18),(103,76)):
        hist,code=closure4(22,p,g)
        need(code==0,'no affine unit')
        print('q=22 d=43 p=%d g=%d normalized constant=1; path=%s'%(p,g,hist))
    print('Characteristic-zero lift: integral square pivots and Nakayama; negative controls pass.')
    print('Source mutations rejected: %d/%d; production functions covered: %d/%d.'%(k,k,z,z))


if __name__=='__main__':
    main()
