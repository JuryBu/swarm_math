import ast
import json
import math
import sys
from pathlib import Path


class VerificationFailure(Exception):
    pass


def need(ok):
    if not ok:
        raise VerificationFailure("semantic verification failed")


# BEGIN CORE
def val(x):
    return (x & -x).bit_length()-1 if x else 100000


def gate(m,e,critical):
    cs = [val(5*m+s+2*m*(m+2*s)*(1<<e)) for s in range(1,(m+1)//2)]
    c = max(cs,default=0)
    p = max(1,c-2)
    return e>=max(4,p+c+int(critical))


def ceiling(m):
    c = max((val(5*m+s) for s in range(1,(m+1)//2)),default=0)
    return max(4,c+1+max(1,c-2))


def gain(k,j,D):
    a = math.prod(range(k-j+1,k+1))
    one = 2+j+val(a)+val(k-j)-val(D)
    two = 1+j+val(a)-val(D) if j>=2 else 100000
    return min(one,two)


def low_pair(q):
    # Entries are coefficients of 1 and b before multiplying common nonzero scalars.
    x1 = (3*(q-1),1-5*q)
    nextrow = (-6*q*q+9*q+21,10*q*q+q-3)
    return x1,nextrow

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


def oddrow(K,h,bits):
    q,d = K.q,2*K.q-1
    sh = 2-h%2
    ad = K.linear(d)
    unit = ad[1]>>2
    need(ad[1]%8==4 and ad[h+1]%(1<<sh)==0)
    k = (ad[h+1]>>sh)*inverse(unit,bits)
    mask = (1<<bits)-1
    row = []
    for i in range(q,d):
        a = K.linear(i)
        u,v = a[2*q+h-i],a[2*q-i]
        need(u%(1<<sh)==0 and v%4==0)
        row.append(((u>>sh)-k*(v>>2))*(4 if i%2==0 else 1)&mask)
    row.append(((32*K.C[2*q+h]>>sh)-k*(8*K.C[2*q]))&mask)
    diag = K.quad(q,q)[0]
    need(diag%4==2)
    fix = (-(diag>>1)*k<<(sh-1))&mask
    return fix,row


def product(a,b,mask):
    z = [0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            z[i+j] += x*y
    return [v&mask for v in z]


def odd(q,H,bits=820,step=4,gap=0):
    K = Response(q,H,bits+12)
    A = oddrow(K,1,bits)[1]
    piv = next((i for i,x in enumerate(A) if x%2),None)
    need(piv is not None)
    ip = inverse(A[piv],bits)
    Z,E,G = [[1]],[bits],[0]
    logs,cache = [],{}
    for h in range(1,H+1):
        outbits = bits-13*h
        need(outbits>step*h+8)
        top = (1<<(outbits+13))-1
        mask = (1<<outbits)-1
        fix,row = oddrow(K,h,bits)
        f = row[piv]*ip&top
        bound = min([val((x-f*y)&top) for x,y in zip(row,A)]+[outbits+13])
        n = step*h
        z = [0]*(h+1)
        z[0],z[1] = fix<<n,f<<(n+1-h%2+gap)
        err = bound+n+1-h%2+gap
        for i in range(h+1):
            for j in range(i,h-i+1):
                if i==0 and j==h:
                    continue
                key = i,j
                if key not in cache:
                    cache[key] = product(Z[i],Z[j],top)
                c = (K.quad(q+i,q+j)[h-i-j]<<(step*(h-i-j)))&top
                for b,y in enumerate(cache[key]):
                    z[b] += c*y
                err = min(err,val(c)+min(G[i]+E[j],G[j]+E[i],E[i]+E[j]))
        c = K.quad(q,q+h)[0]
        div = val(c)
        need(div<=13 and err>=div and all(x%(1<<div)==0 for x in z))
        iv = -inverse(c>>div,outbits)
        z = [((x>>div)*iv)&mask for x in z]
        e = min(err-div,outbits-1)
        v = min([val(a) for a in z]+[outbits])
        need(z[0]!=0)
        logs.append((val(z[0])-n,v-n,e-n))
        Z.append(z)
        E.append(e)
        G.append(v)
    return logs


def decision(q,logs):
    b,small,tail = logs[-1]
    if b!=small or b>tail:
        return "open"
    J = (2*q).bit_length()-1
    upper4 = (2*q-1)*max(0,J-1,2*(J-3))+2*(val(q)+2)
    if 4*(-2*b-1)>=upper4:
        return "pole"
    if len(logs)==q-2 and min(min(x) for x in logs[:-1])+2>b:
        return "diagonal"
    return "open"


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
        need(c<=12)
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
        bits -= 10
    return gains,pivots


def critical(q,H,bits=476,step=4):
    T = 6*(2*q+1)
    K = Response(q,H,bits+64)
    fixed,mat = critrows(K,bits+40)
    gains,piv = project(mat,T,2,bits+32)
    need(H<32)
    Z,E,G = [{0:(1,0)}],[2*bits],[0]
    logs = []
    for h in range(1,H+1):
        ob = bits-10*h
        need(ob>step*h+8)
        M = (1<<(ob+10))-1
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
        need(div<=10 and err>=2*div and all(t%(1<<div)==0 for v in z.values() for t in v))
        iv = -inverse(c>>div,ob)
        m = (1<<ob)-1
        z = {k:((x>>div)*iv&m,(y>>div)*iv&m) for k,(x,y) in z.items()}
        lo = min([kv(x) for x in z.values()]+[2*ob])
        e = min(err-2*div,2*ob)
        face = sorted(k for k,x in z.items() if kv(x)==lo)
        logs.append((lo-2*n,e-2*n,face))
        E.append(e)
        G.append(lo)
        Z.append(z)
    return logs,piv

def carry_gate(m,e,critical):
    cs = [val(5*m+j+2*m*(m+2*j)*(1<<e)) for j in range(1,(m+1)//2)]
    height = max(cs,default=0)
    floor = max(1,height-3)
    return e>=max(4,floor+height+int(critical))


def uniform_gate(m):
    peak = max((val(5*m+j) for j in range(1,(m+1)//2)),default=0)
    return max(4,peak+1+max(1,peak-3))


def radix_square(R):
    acc = 0
    for i in range(R.bit_length()):
        if (R>>i)&1:
            acc |= 1<<(2*i)
    return acc


def layer_shift(R,d):
    # Odd-degree response of V=(P-C-Y)/2 to odd R below the top.
    s = 2
    z = 0
    while s<d:
        z ^= R<<s
        s *= 2
    return z&((1<<d)-1)


def prime_patch(q):
    a,b = math.isqrt(q),math.isqrt(q//3)
    if a*a!=q and 3*b*b!=q:
        return [0,0]
    for prime,bottom in ((1009,430),(2017,129),(10007,4265)):
        f = dense(q,bottom,prime)
        if f is not None:
            X,Y = f[0][-1],f[1][-1]
            obstruction = ((3-4*q)*X*X-6*X*Y+3*Y*Y)%prime
            if obstruction:
                return [prime,obstruction]
    return [-1,0]

def strata(q):
    d = 2*q-1
    base = [i for i in range(q,d) if (i+1)%4==0]
    cut = [(i,i+2,2*(i+2)-d) for i in base]
    return cut

def overlap(q):
    d = 2*q
    j = 1<<(d.bit_length()-1)
    k = 2*j+2
    unit = [1<<i for i in range(j.bit_length())]
    supp = sorted(set([0,d]+unit))
    pairs = [(a,b) for a in supp for b in supp if a<b and a+b==k]
    return [j,k,pairs]


def dense(q, b, prime):
    # Formal slices at B=b*t, 4*b*b=3.
    need((4*b*b-3)%prime==0 and q>=3)
    c = 3*(1-b)
    if (6*(2*q-1))%prime==0:
        return None
    x = [(-3*pow(2*q-1,prime-2,prime))%prime]
    y = [1]
    for h in range(1,q):
        a = 2*q+2*h-1
        j = 2*q+2
        det = a*j-3*h
        if det%prime==0:
            return None
        D = (2*(q+h-1)*c+6*b)*x[-1]+6*(c-b)*y[-1]
        cross = sum((1-2*q-h)*x[k]*x[h-k]-6*x[k]*y[h-k]+3*y[k]*y[h-k] for k in range(1,h))
        B = (1-2*q)*pow(6,prime-2,prime)*cross
        inv = pow(det,prime-2,prime)
        x.append((j*D-3*B)*inv%prime)
        y.append((a*B-h*D)*inv%prime)
    return x,y

def endpoint_bound(q,row):
    h,a,g,e = row
    J = (2*q).bit_length()-1
    upper = (2*q-1)*max(0,J-1,2*(J-3))+2*(1+J)
    return 0<h<q-1 and a==g and a<=e and -8*a-4>=upper

def char_two_mul(x,y):
    ans = 0
    while y:
        if y%2:
            ans ^= x
        y >>= 1
        x <<= 1
    return ans


def crit_clock(d,odd_part):
    one = sum(odd_part&(1<<i) for i in range(1,d,4))
    tail = layer_shift(odd_part,d)
    return radix_square(tail)^char_two_mul(odd_part,one)


def replay_poles(jobs):
    data = []
    for q,h in jobs:
        L = odd(q,h,20*h+128,6)
        row = (h,)+L[-1]
        data.append((q,row,endpoint_bound(q,row)))
    return data


def dense_grid(high):
    table = []
    for q in range(3,high+1):
        pair = prime_patch(q)
        if pair[0]:
            table.append([q]+pair)
    return table

# END CORE

CEILS = [7, 4, 4, 7, 5, 4, 5, 9, 5, 11, 11, 13, 15, 17, 19]
GATE_COUNT = 184
ODD_FIX = {34: [91, 66, 11], 36: [79, 90, 79], 38: [51, 18, 3]}
ODD_ROWS = {34: [[0, 5, 8, 3, 0, 4, 0, 8, 0, 2, 0, 10, 0, 6, 0, 0, 0, 5, 8, 15, 0, 2, 0, 12, 0, 5, 8, 13, 0, 5, 8, 4, 4, 0],
      [8, 3, 0, 9, 12, 12, 0, 8, 0, 14, 0, 14, 8, 10, 0, 8, 8, 3, 0, 13, 12, 14, 0, 12, 8, 3, 0, 15, 12, 3, 0, 8, 8, 0],
      [0, 1, 8, 6, 0, 1, 0, 4, 0, 2, 0, 8, 0, 4, 0, 2, 0, 9, 8, 2, 0, 11, 0, 2, 0, 13, 8, 8, 0, 12, 8, 3, 4, 0]],
 36: [[0, 12, 0, 3, 0, 7, 0, 12, 0, 0, 0, 14, 0, 10, 0, 10, 0, 4, 0, 3, 0, 11, 0, 14, 0, 0, 0, 3, 0, 5, 0, 11, 0, 2, 4, 0],
      [0, 12, 8, 13, 8, 5, 4, 4, 0, 0, 0, 2, 0, 14, 8, 6, 0, 4, 8, 13, 8, 1, 4, 2, 0, 8, 8, 13, 8, 7, 4, 5, 8, 2, 0, 0],
      [0, 14, 0, 15, 0, 14, 0, 13, 0, 12, 0, 14, 0, 0, 0, 0, 0, 14, 0, 7, 0, 2, 0, 11, 0, 14, 0, 11, 0, 4, 0, 14, 0, 5, 4, 0]],
 38: [[0, 6, 0, 0, 0, 9, 8, 11, 0, 4, 0, 8, 0, 10, 0, 10, 0, 14, 0, 8, 0, 9, 8, 7, 0, 10, 0, 4, 0, 9, 8, 13, 0, 9, 8, 8, 4, 0],
      [8, 10, 0, 8, 8, 15, 0, 1, 12, 12, 0, 8, 0, 6, 0, 14, 8, 2, 0, 0, 8, 15, 0, 5, 12, 6, 0, 4, 8, 15, 0, 15, 12, 15, 0, 4, 8, 0],
      [0, 8, 0, 10, 0, 5, 8, 6, 0, 9, 0, 4, 0, 10, 0, 8, 0, 12, 0, 10, 0, 13, 8, 2, 0, 11, 0, 10, 0, 1, 8, 0, 0, 8, 8, 15, 4, 0]]}
ODD_PRE = {34: (-6, -6, -7), 36: (-14, -14, -11), 38: (-7, -8, -7)}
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
MUT = [(2, ':liat>b ro llams=!b fi', ':liat>b ro llams==b fi'),
 (2, '4reppu=>)1-b*2-(*4', '4reppu*3>)1-b*2-(*4'),
 (2, 'b>2+)]1-:[sgol ni x rof )x(nim(nim', 'b>2-)]1-:[sgol ni x rof )x(nim(nim'),
 (2, 'pag+2%h-1+n+dnuob = rre', 'pag-2%h-1+n+dnuob = rre'),
 (1, '1-)(htgnel_tib.)x- & x(', ')(htgnel_tib.)x- & x('),
 (1, '000001 esle x fi', '0 esle x fi'),
 (0, '))lacitirc(tni+c+p,4(xam=>e', '))lacitirc(tni+c+p,4(xam>e'),
 (0, ')e<<1(*)s*2+m(*m*2+s+m*5', ')e<<1(*)s*2+m(*m*2+s+m*3'),
 (0, 's rof )s+m*5(lav((xam = c', 's rof )s+m*3(lav((xam = c'),
 (0, '))2-c,1(xam+1+c,4(xam', '))2-c,1(xam+c,4(xam'),
 (0, ')j-k(lav+)a(lav+j+2', ')j-k(lav+)a(lav+j+3'),
 (0, ')D(lav-)a(lav+j+1', ')D(lav-)a(lav+j+2'),
 (0, ')q*5-1,)1-q(*3(', ')q*5-1,)1+q(*3('),
 (0, '3-q+q*q*01', '3-q-q*q*01'),
 (1, ')x*a-2(*x', ')x*a-3(*x'),
 (1, ')b,k*2(nim = k', ')b,k*3(nim = k'),
 (1, ')1==n(tni*3+w*)1-n(', ')1==n(tni*2+w*)1-n('),
 (1, ')stib,1-n*2(esrevni[ = I.fles', ')stib,1+n*2(esrevni[ = I.fles'),
 (1, ']M.fles%]i[I.fles*3-[ = a', ']M.fles%]i[I.fles*5-[ = a'),
 (1, 't*)1-s+i(*2+]s[C.fles*6', 't*)1-s+i(*2+]s[C.fles*4'),
 (1, ')j=!i(tni+1 = tlum', '1 = tlum'),
 (1, '))0 esle j=!i fi ]s[b(+]s[a(*6 = t', '))0 esle j=!i fi ]s[b(+]s[a(*3 = t'),
 (2, 'ksam&)1 esle 0==2%i fi 4(*', 'ksam&)1 esle 0==2%i fi 2(*'),
 (2, '))1-hs(<<k*)1>>gaid(-(', ')hs<<k*)1>>gaid(-('),
 (2, 'y*x =+ ]j+i[z', 'y*x =- ]j+i[z'),
 (2, ']z ni v rof ksam&v[', ']z ni v rof )2+ksam(%v['),
 (2, ')pot&)y*f-x((lav', ')pot&)y*f+x((lav'),
 (2, ')pag+2%h-1+n(<<f,n<<xif = ]1[z,]0[z', ')pag+2%h-2+n(<<f,n<<xif = ]1[z,]0[z'),
 (2, ')stibtuo,vid>>c(esrevni- = vi', ')stibtuo,vid>>c(esrevni = vi'),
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
 (3, 'M&)v*c+t(,M&)u*c+s(', 'M&)v*c-t(,M&)u*c-s(')]

# Independent coefficient fixture: solve E coefficient by coefficient, including Y^2.
MUT += [(4,")lacitirc(tni+thgieh+roolf",")lacitirc(tni-thgieh+roolf"),
(4,")3-thgieh,1(xam = roolf",")2-thgieh,1(xam = roolf"),
(4,"j rof )j+m*5(lav","j rof )j+m*3(lav"),
(4,")3-kaep,1(xam+1+kaep",")3-kaep,1(xam+kaep"),
(4,")i*2(<<1 =| cca",")1+i*2(<<1 =| cca"),
(4,":1&)i>>R( fi",":1&))1+i(>>R( fi"),
(4,"s<<R =^ z","s<<R =| z"),
(4,"2 =* s","2 =+ s"),
(4,":q=!b*b*3 dna q=!a*a fi",":q=!b*b*3 ro q=!a*a fi"),
(4,"Y*X*6-X*X*)q*4-3(","Y*X*6+X*X*)q*4-3("),
(4,"]0==4%)1+i( fi","]0==4%)1-i( fi"),
(4,"d-)2+i(*2,2+i","d-)1+i(*2,2+i"),
(4,"2+j*2 = k","j*2 = k"),
(4,")1-)(htgnel_tib.d(<<1",")2-)(htgnel_tib.d(<<1"),
(4,"h*3-j*a","h*3+j*a"),
(4,"B*3-D*j","B*3+D*j"),
(4,"]k-h[y*]k[y*3","]k-h[y*]k[y*4")]


MUT += [(4,"reppu=>4-a*8-","reppu=>4-a*7-"),
(4,"g==a dna 1-q<h<0","g==a dna 1-q=<h<0")]


MUT += [(4,":2%y fi",":0==2%y fi"),
(4,"x =^ sna","x =| sna"),
(4,")4,d,1(egnar",")4,d,3(egnar"),
(4,"lum_owt_rahc^)liat(erauqs_xidar","lum_owt_rahc|)liat(erauqs_xidar"),
(4,"]1-[L+),h( = wor","]0[L+),h( = wor"),
(4,")))wor,q(dnuob_tniopdne,wor,q((dneppa.atad",")))wor,q(dnuob_tniopdne,wor,h((dneppa.atad"),
(4,")1+hgih,3(egnar",")1+hgih,4(egnar"),
(4,")riap+]q[(dneppa.elbat",")]q[+riap(dneppa.elbat")]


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


def test_a(ns):
    old = [3,5,7,9,11,13,17,19,23,61,129,257,513,1025,2049]
    need([ns["ceiling"](m) for m in old]==CEILS)
    grid = [int(ns["gate"](m,e,c)) for m in range(3,128,2) for e in range(3,10) for c in (False,True)]
    need(sum(grid)==GATE_COUNT)
    for m in old:
        c = max(val(5*m+s) for s in range(1,(m+1)//2))
        e = ns["ceiling"](m)
        need(ns["gate"](m,e,True) and ns["gate"](m,e+1,False))
        need(e<=2*(11*m//2).bit_length()+3 and e>=c)
    for q,k in ((24,9),(176,17),(320,65),(44,6),(24,7),(156,14)):
        D = (1+4*q)*k+q+2*q*q-1
        for j in range(1,k):
            fact = math.factorial(k)
            a = fact//math.factorial(k-j)
            both = [4*(1<<j)*a*(k-j)]
            if j>=2:
                both.append(2*(1<<j)*a)
            need(ns["gain"](k,j,D)==min(val(x) for x in both)-val(D))
    for q in (3,5,22,101):
        (a,b),(c,d) = ns["low_pair"](q)
        for p,B in ((13,2),(37,11),(61,4)):
            # No use of root existence for this formal, linear polynomial coefficient check.
            u = (3*(q-1)*(1-B)-2*(q+1)*B)%p
            v = (12*(q+1-q*B)+(2*q+3)*(-u))%p
            need((a+b*B)%p==u and (c+d*B)%p==v)

    # Recover the lower coefficients directly from E for exact bottom branches.
    p = 1009
    for b in (t for t in range(p) if (4*t*t-3)%p==0):
        for q in (3,4,6,22):
            nmax = 2*q+2
            Y,P = [0]*(nmax+1),[p-1]
            Y[1],Y[q] = b,1
            for n in range(1,nmax+1):
                u = sum((1-n)*P[i]*P[n-i]-6*Y[i]*P[n-i]+3*Y[i]*Y[n-i] for i in range(1,n))
                P.append(((3*int(n==1)-3*Y[n]-u)*pow(2*n-1,p-2,p))%p)
            need(P[1]%p==3*(1-b)%p and all(not x for x in P[2:q]))
            xx,yy,zz = P[q:q+3]
            pair1,pair2 = ns["low_pair"](q)
            m,n = pair1
            need((yy*(2*q-1)*(2*q+1)-6*(m+n*b))%p==0)
            Q0 = ((1-2*q)*xx*xx-6*xx+3)%p
            Q1 = (-4*q*xx*yy-6*yy)%p
            Q2 = (-(2*q+1)*(yy*yy+2*xx*zz)-6*zz)%p
            need((Q0*(2*q-1)-6*(q+1))%p==0 and (Q1*(2*q-1)-6*yy)%p==0)
            m,n = pair2
            need((Q2*(2*q-1)*(2*q+3)-6*yy*(m+n*b))%p==0)


def test_o(ns):
    dec = ns["decision"]
    need(dec(34,[(0,0,0)]*30+[(-43,-43,-48),(-47,-47,-45)])=="diagonal")
    need(dec(36,[(0,0,0)]*23+[(-58,-58,-55)])=="pole")
    need(dec(38,[(0,0,0)]*35+[(-43,-46,-51)])=="open")
    need(ns["odd"](38,8,180,4,4)[-1]==(-8,-8,-4))
    need(ns["product"]([3,7],[2,5,9],31)==[6,29,30,31])
    for q,h,want in ((34,8,(-11,-11,-9)),(36,8,(-19,-19,-16)),(38,8,(-8,-9,-8))):
        K = ns["Response"](q,8,76)
        row = [ns["oddrow"](K,k,64) for k in (1,2,3)]
        need([f%128 for f,r in row]==ODD_FIX[q])
        need([[t%16 for t in r] for f,r in row]==ODD_ROWS[q])
        got = ns["odd"](q,h,180,4)
        need(got[-1]==want and got[-2]==ODD_PRE[q])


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
    logs,p = ns["critical"](22,8,195,4)
    need(p==[(3,7),(5,8)] and logs[3]==(-4,-1,[0,64]) and logs[5]==(-5,-6,[0,32,64,96]))
    need(logs[-1]==(-10,-7,[0,128]))


def test_new(ns):
    need(ns["char_two_mul"](7,7)==21 and ns["char_two_mul"](11,13)==127)
    need(ns["crit_clock"](44,41943040)==5138013420536338386518016)
    for m in range(1,1<<11):
        R = sum((1<<(23+2*j)) for j in range(11) if m&(1<<j))
        res = ns["crit_clock"](44,R)
        need((res==0)==(m==1024) and res!=(1<<64))
    need(ns["replay_poles"]([(38,8)])==[(38,(8,-8,-9,-8),False)])
    need(ns["dense_grid"](5)==[[3,1009,136],[4,1009,59]])
    dd = ns["endpoint_bound"]
    need(dd(60,(38,-92,-92,-89)) and not dd(60,(38,-91,-91,-89)))
    need(not dd(60,(59,-92,-92,-89)) and not dd(60,(38,-92,-93,-89)) and not dd(60,(38,-92,-92,-94)))
    gg,ww = ns["carry_gate"],ns["uniform_gate"]
    for m in (3,5,9,17,25,33,57,129,257,513,1025):
        peak = max(((5*m+i)&-(5*m+i)).bit_length()-1 for i in range(1,(m+1)//2))
        need(ww(m)==max(4,1+peak+max(peak-3,1)))
        for e in range(3,12):
            for d in (0,1):
                z = [5*m+i+2*m*(m+2*i)*2**e for i in range(1,(m+1)//2)]
                k = max(len(bin(x))-len(bin(x).rstrip("0")) for x in z)
                need(gg(m,e,d)==(e>=max(4,k+d+max(1,k-3))))
    for n in (3,7,13,20):
        for R in (1,5,12,35,273):
            sq = 0
            for i in range(R.bit_length()):
                for j in range(R.bit_length()):
                    if R&(1<<i) and R&(1<<j):
                        sq ^= 1<<(i+j)
            need(ns["radix_square"](R)==sq)
            exp = sum(((R>>j)&1)*math.comb(n,j)*((R>>(n-j))&1) for j in range(n+1))
            need(exp%2==0)
    need(ns["layer_shift"](5,10)==(4^16^16^64^256))
    for q in (6,10,14,22,38):
        d = 2*q-1
        K = ns["Response"](q,1,15)
        for i,j,b in ns["strata"](q):
            need(i%4==3 and j<d and j==i+2 and b==2*j-d and b%4==3)
        need([a for a,b,c in ns["strata"](q)]==list(range(q+1,d,4)))
        for i in range(q+1,d,2):
            xa = K.linear(i)
            for R in (1<<i, (1<<i)^(1<<(d-2))):
                bits = ns["layer_shift"](R,d)
                for h in range(q,d):
                    c = sum((K.linear(n)[h-n]-int(n==h)) for n in range(q,h+1) if R&(1<<n))
                    need(c%2==0 and ((c//2)&1)==((bits>>h)&1))
            need(xa[0]%2==1)
    for q in (6,10,12,14,18,22,24,26,28,30,34,36,38):
        j,k,pair = ns["overlap"](q)
        need(j<=2*q<2*j and j>q and k==2*j+2 and k>2*q and not pair)
    for q in (4,8,16,32):
        j,k,pair = ns["overlap"](q)
        need(j==2*q and k==4*q+2)
    for q in (3,4,9,12,16,25):
        m = 1009
        X,Y = ns["dense"](q,430,m)
        c = 3*(1-430)
        for h in range(q):
            n = q+h
            low = (2*n-1)*X[h]+3*Y[h]
            if h:
                low += (-2*(n-1)*c-6*430)*X[h-1]+6*(430-c)*Y[h-1]
            need(low%m==0)
            quad = sum((1-2*q-h)*X[i]*X[h-i]-6*X[i]*Y[h-i]+3*Y[i]*Y[h-i] for i in range(h+1))
            need((quad*(2*q-1)-6*(q+1)*int(h==0))%m==0)
    need(ns["prime_patch"](5)==[0,0] and ns["prime_patch"](9)==[1009,364])
    need(ns["prime_patch"](12)==[1009,474] and ns["prime_patch"](81)==[2017,1901])


def mutations(src):
    data = src.encode("utf-8")
    need(b"\r" not in data and not data.startswith(b"\xef\xbb\xbf") and data.endswith(b"\n"))
    need(max(map(len,data.splitlines()))<=240)
    tree = ast.parse(src)
    for x in ast.walk(tree):
        need(not isinstance(x,(ast.Assert,ast.Div)))
        need(not isinstance(x,ast.Constant) or not isinstance(x.value,float))
        need(not isinstance(x,ast.Attribute) or x.attr!="bit_count")
        need(not isinstance(x,ast.BinOp) or not isinstance(x.op,ast.Pow) or not isinstance(x.right,ast.UnaryOp))
    core = src.split("# BEGIN "+"CORE\n")[1].split("# END "+"CORE\n")[0]
    funcs = [(n.lineno,n.end_lineno) for n in ast.walk(ast.parse(core)) if isinstance(n,ast.FunctionDef)]
    outside = {x.name for x in ast.walk(tree) if isinstance(x,ast.FunctionDef)}
    inside = {x.name for x in ast.walk(ast.parse(core)) if isinstance(x,ast.FunctionDef)}
    need(outside-inside=={"need","mutations","main","test_k","test_a","test_o","test_c","test_new"})
    hits = dict.fromkeys(funcs,0)
    groups = [test_a,test_k,test_o,test_c,test_new]
    for f in groups:
        f(globals())
    for group,a,b in MUT:
        old,new = a[::-1],b[::-1]
        need(src.count(old)==1 and core.count(old)==1)
        line = core[:core.index(old)].count("\n")+1
        key = min((r-l,l,r) for l,r in funcs if l<=line<=r)[1:]
        hits[key] += 1
        env = globals().copy()
        env["VerificationFailure"] = VerificationFailure
        ns = env
        exec(compile(core.replace(old,new),"<semantic mutant>","exec"),ns)
        try:
            groups[group](ns)
        except VerificationFailure:
            continue
        raise VerificationFailure("surviving mutant: "+old)
    need(min(hits.values())>=2)
    return len(funcs),len(MUT)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    fn,mu = mutations(Path(__file__).read_bytes().decode("utf-8"))
    wanted = {34:(32,-47,-47,-45),36:(24,-58,-58,-55),38:(36,-43,-46,-51),40:(22,-63,-63,-60),
              42:(40,-58,-58,-56),44:(42,-102,-102,-102),48:(30,-101,-101,-98),50:(48,-70,-70,-70),52:(34,-83,-83,-80),56:(30,-86,-86,-84)}
    rows = []
    for q,(h,a,b,e) in sorted(wanted.items()):
        l = odd(q,h,1000,4)
        need(l[-1]==(a,b,e))
        method = decision(q,l)
        need((method=="open")==(q==38))
        rows.append([q,h,a,b,e])
    need(min(min(a) for a in odd(38,36,1000,4))==-51)
    close = odd(38,36,1000,4,4)
    mid = odd(38,36,1000,4,1)
    need(close[-1]==(-43,-43,-43) and decision(38,close)=="diagonal")
    need(min(min(a) for a in mid)==-46)
    z,p = critical(22,21)
    z2,_ = critical(22,21,548,5)
    need([tuple(t[:2]) for t in z[2:]]==[tuple(t[:2]) for t in z2[2:]] and [a[2] for a in z]==[a[2] for a in z2])
    need(z[0][0]==1 and z[0][2]==[0,1] and z[1][0]==-1 and z[1][2]==[0,32])
    need(z[-2:]==[(-26,-24,[0,64,256,320]),(-25,-23,[0,1,64,65,256,257,320,321])])
    need(min(min(a,b) for a,b,f in z[:-2])==-23)
    out = {"critical22_faces":z[-2:],"critical22_pivots":p,"gate_examples":CEILS,"odd_rows":rows,
           "production_functions":fn,"rejected_mutations":mu,"status":"verified","windows_native_run":False}
    patches = {60:(38,-92,-89),64:(30,-131,-128),68:(57,-138,-135),72:(52,-153,-153),76:(64,-159,-156),80:(48,-166,-163),84:(70,-172,-169),88:(62,-181,-180)}
    closed = []
    for q,row,flag in replay_poles([(q,r[0]) for q,r in sorted(patches.items())]):
        h,a,e = patches[q]
        need(row==(h,a,a,e) and flag)
        closed.append([q]+list(row))
    out["pole_patches"] = closed
    out["dense_patches"] = dense_grid(400)
    need(len(out["dense_patches"])==30 and all(row[1]>0 and row[2]>0 for row in out["dense_patches"]))
    out["new_thresholds"] = [uniform_gate(m) for m in (25,57,129,257,513,1025)]
    out["critical_half_control"] = overlap(22)
    out["odd_first_ray"] = strata(38)
    print(json.dumps(out,sort_keys=True,separators=(",",":")))


if __name__=="__main__":
    main()
