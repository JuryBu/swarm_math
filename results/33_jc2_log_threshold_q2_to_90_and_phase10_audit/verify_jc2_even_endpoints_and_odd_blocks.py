import sys
import math
import ast
import hashlib
import itertools
import base64
import json
from pathlib import Path

class CheckError(RuntimeError):
    pass

def need(ok):
    if not ok:
        raise CheckError("semantic check")

# CORE
def evalrows(q, p, g, v):
    d = 2*q-1
    g1 = 3*(g-1)*pow(((2-2*d)*g-3) % p,p-2,p) % p
    P, Y = [p-1]+[0]*d, [0]*(d+1)
    for n in range(1,d+1):
        u = sum(P[j]*P[n-j] for j in range(1,n))
        h = sum(Y[j]*P[n-j] for j in range(q,n))
        t = ((1-n)*u-6*h-3*(n==1)) % p
        k = 2*n-1
        if n<q:
            P[n] = -t*pow(k,p-2,p) % p
        elif n<d-1:
            P[n] = v[n-q]
            Y[n] = -(t+k*P[n])*pow(3,p-2,p) % p
        else:
            a = g if n==d else g1
            Y[n] = -t*pow((k*a+3)%p,p-2,p) % p
            P[n] = a*Y[n] % p
    return tuple(sum((1-n)*P[j]*P[n-j]-6*Y[j]*P[n-j]+3*Y[j]*Y[n-j] for j in range(n-d,d+1))%p for n in range(d+1,2*d-1))

def mons(v,k):
    a = [()]
    for j in range(1,k+1):
        b = list(itertools.combinations_with_replacement(range(v),j))
        b.sort(key=lambda m:(sum(m),-sum(x*x for x in m),m))
        a.extend(b)
    return a

def interpolate(q,p,g,ms):
    v = q-2
    zero = [0]*v
    z = evalrows(q,p,g,zero)
    cols = {():z}
    ez = []
    for i in range(v):
        a = zero[:]
        a[i] = 1
        plus = evalrows(q,p,g,a)
        a[i] = -1
        minus = evalrows(q,p,g,a)
        ez.append(plus)
        cols[i,] = tuple((x-y)*((p+1)//2)%p for x,y in zip(plus,minus))
        cols[i,i] = tuple(((x+y)*((p+1)//2)-w)%p for x,y,w in zip(plus,minus,z))
    for i,j in itertools.combinations(range(v),2):
        a = zero[:]
        a[i] = a[j] = 1
        cols[i,j] = tuple((s-x-y+w)%p for s,x,y,w in zip(evalrows(q,p,g,a),ez[i],ez[j],z))
    return list(zip(*(cols[m] for m in ms)))

class Lanes:
    def __init__(self,length,p):
        self.p = p
        self.one = ((1<<(32*length))-1)//((1<<32)-1)
        self.lo = self.one*65535
        self.pad = self.one*(256-p)
        self.mu = 65536//p
    def red(self,x):
        q = ((x*self.mu)>>16)&self.lo
        t = x-q*self.p
        return t-(((t+self.pad)>>8)&self.one)*self.p

def pack(row):
    return int.from_bytes(b"".join(int(c).to_bytes(4,"little") for c in row),"little")

def unpack(x,n):
    b = x.to_bytes(4*n,"little")
    return b[::4]

def insert(x, base, ar):
    while x:
        j = (x.bit_length()-1)//32
        c = x >> (32*j)
        y = base.get(j)
        if y is None:
            base[j] = ar.red(pow(c,ar.p-2,ar.p)*x)
            return j
        x = ar.red(x+(ar.p-c)*y)
    return -1

def multmap(ms,ind,v):
    return [[ind[tuple(sorted(m+(j,)))] for j in range(v)] for m in ms]

def mapped(cs,idx,n):
    raw = bytearray(n*4)
    for a,b in zip(cs,idx):
        raw[b*4] = a
    return int.from_bytes(raw,"little")

def extend(base,start,ms,ind,v,p):
    ar = Lanes(len(ms),p)
    mm = multmap(ms[:start],ind,v)
    maps = list(zip(*mm))
    seen = set()
    while True:
        low = sorted(j for j in base if j<start and j not in seen)
        if not low:
            break
        for j in low:
            seen.add(j)
            cs = unpack(base[j],j+1)
            for jmap in maps:
                insert(mapped(cs,jmap,len(ms)),base,ar)
            if 0 in base:
                return

def level3(q,p,g):
    v = q-2
    ms = mons(v,3)
    n = math.comb(v+2,2)
    ind = {m:i for i,m in enumerate(ms)}
    rows = interpolate(q,p,g,ms[:n])
    base = {}
    ar = Lanes(len(ms),p)
    for row in rows:
        insert(pack(row),base,ar)
    init = tuple(sorted(base))
    extend(base,n,ms,ind,v,p)
    return ms,base,init,rows
def order2(x):
    need(x>0)
    return (x&-x).bit_length()-1

def charges(m,e):
    n = 1<<e
    return tuple(order2(5*m+s+2*m*(m+2*s)*n) for s in range(1,(m+1)//2))

def gate(m,e,critical):
    p = 1
    for c in reversed(charges(m,e)):
        if e-int(critical)-c < p:
            return False
        p += max(0,c-3)
    return e>=4 and p<=e-1

def ceiling(m):
    cs = [order2(5*m+s) for s in range(1,(m+1)//2)]
    high = max(cs,default=0)
    total = sum(max(0,c-3) for c in cs)
    return max(6,high+2+total)

def reference(n):
    s = [0]*(n+1)
    ss = [0]*(n+1)
    V = [1]+[0]*n
    U = [1]+[0]*n
    for j in range(1,n+1):
        ss[j] = sum(s[i]*s[j-i] for i in range(1,j))
        s[j] = int(j==1)-4*s[j-1]+4*ss[j-1]-ss[j]
        V[j] = sum((s[i]+2*ss[i])*V[j-i] for i in range(1,j+1))
        a = math.factorial(j)*(1<<j)*V[j]
        a -= sum(math.comb(j,i)*U[i]*U[j-i] for i in range(1,j))
        need(a%2==0)
        U[j] = a//2
    return s,V,U

def straight(q,k,U):
    D = (1+4*q)*k+q+2*q*q-1
    return sum(math.comb(k,j)*(D+8*j*(k-j))*U[j]*U[k-j] for j in range(k+1))

def cartier(F,G):
    def der(A,h):
        return {(i-int(h==0),j-int(h==1)) for i,j in A if (i,j)[h]%2}
    def times(A,B):
        c = set()
        for i,j in A:
            for u,v in B:
                c ^= {(i+u,j+v)}
        return c
    jac = times(der(F,0),der(G,1)) ^ times(der(F,1),der(G,0))
    dx,dy = times(F,der(G,0)),times(F,der(G,1))^{(1,0)}
    cx = {(i//2,j//2) for i,j in dx if i%2 and j%2==0}
    cy = {(i//2,j//2) for i,j in dy if i%2==0 and j%2}
    return jac,der(cx,1)^der(cy,0)

def polyE(P,Y):
    nmax = 2*max(len(P),len(Y))-2
    out = [0]*(nmax+1)
    out[1] = -3
    for i,a in enumerate(P):
        out[i] += a
        for j,b in enumerate(P):
            out[i+j] += (1-i-j)*a*b
    for i,a in enumerate(Y):
        out[i] -= 3*a
        for j,b in enumerate(P):
            out[i+j] -= 6*a*b
        for j,b in enumerate(Y):
            out[i+j] += 3*a*b
    return out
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

def force(K,h):
    q,d = K.q,2*K.q-1
    delta = 1-h%2
    a = K.linear(d)
    need(a[1]%8==4 and K.quad(q,q)[0]%4==2)
    w = K.M.bit_length()-4
    mod = 1<<w
    f = -(K.quad(q,q)[0]>>1)*inverse(a[1]>>2,w)%mod
    u = a[h+1]
    need(u%(2<<delta)==0)
    return (f*(u>>(1+delta))%mod)<<delta

def parity(K,h):
    q,d = K.q,2*K.q-1
    shift = 2-h%2
    a = K.linear(d)[h+1]>>shift
    z = []
    for i in range(q,d):
        w = K.linear(i)
        u,v = w[2*q+h-i],w[2*q-i]
        need(u%(1<<shift)==0 and v%4==0)
        if ((u>>shift)-a*(v>>2))%2:
            z.append(i)
    return set(z)

def addproduct(out,a,b,f,mask):
    for u,x in a.items():
        for v,y in b.items():
            k = u+v
            out[k] = (out.get(k,0)+f*x*y)&mask

def overflow(q,H,correlated,bits,step):
    K = Response(q,H,bits+8)
    need(q%2==0 and 0<H<q and H<32)
    if correlated:
        need((parity(K,1)^parity(K,2))=={30,46,54,58})
    Z = [{0:1}]
    logs = []
    for h in range(1,H+1):
        prec = bits-10*(h-1)
        outbits = prec-10
        need(outbits>step*h+2)
        mod = 1<<prec
        f = {}
        for i in range(h+1):
            for j in range(i,h-i+1):
                if i==0 and j==h:
                    continue
                j0 = h-i-j
                c = K.quad(q+i,q+j)[j0]<<(step*j0)
                addproduct(f,Z[i],Z[j],c%mod,mod-1)
        f[0] = (f.get(0,0)+(force(K,h)<<(step*h)))%mod
        w = 1<<(step*h+1-h%2)
        code = 1<<(5*(h-1))
        if h==2 and correlated:
            f[1] = (f.get(1,0)+w)%mod
            w *= 2
        f[code] = (f.get(code,0)+w)%mod
        c = K.quad(q,q+h)[0]
        div = order2(c)
        need(div<=10 and all(x%(1<<div)==0 for x in f.values()))
        iv = -inverse(c>>div,outbits)
        mask = (1<<outbits)-1
        z = {k:((x>>div)*iv)&mask for k,x in f.items()}
        z = {k:x for k,x in z.items() if x}
        need(0 in z)
        z0 = order2(z[0])-step*h
        lo = min(order2(x) for x in z.values())-step*h
        logs.append((z0,lo,len(z),div))
        Z.append(z)
    return logs

def raw(q,H,b,Y):
    mod = 1<<b
    P = [mod-1]
    for n in range(1,2*q+H+1):
        st = sum(P[i]*P[n-i] for i in range(1,n))
        yp = sum(Y[i]*P[n-i] for i in range(1,n))
        yy = sum(Y[i]*Y[n-i] for i in range(1,n))
        c = (n-1)*st+6*yp-3*yy-3*Y[n]+3*int(n==1)
        P.append(c*inverse(2*n-1,b)%mod)
    return P
def boundary(p,g,x):
    q,d = 22,44
    P,Y = [p-1]+[0]*d,[0]*(d+1)
    g1 = 3*(g-1)*pow(((2-2*d)*g-3)%p,p-2,p)%p
    for n in range(1,d+1):
        t = polyE(P,Y)[n]%p
        if n<q:
            P[n] = -t*pow(2*n-1,p-2,p)%p
        elif n<d-1:
            P[n] = x if n==q else 0
            Y[n] = -(t+(2*n-1)*P[n])*pow(3,p-2,p)%p
        else:
            a = g if n==d else g1
            Y[n] = -t*pow(((2*n-1)*a+3)%p,p-2,p)%p
            P[n] = a*Y[n]%p
    return Y[d],P[d]

# END CORE
def testnum(ns):
    v,c,g,e = [ns[s] for s in ("order2","charges","gate","ceiling")]
    need(tuple(v(x) for x in (1,2,12,80,256))==(0,1,2,4,8))
    need(c(3,3)==(8,) and c(19,6)==(5,0,1,0,2,0,1,0,3))
    need([e(m) for m in (19,25,57,129,257,513,1025)]==[9,13,10,15,24,41,74])
    for m in range(3,304,2):
        E = e(m)
        need(g(m,E,True) and g(m,E+1,False))
    old = (3,5,7,9,11,13,15,17,19,21,23,27,29,31,33,39,43,45,55)
    need([m for m in old if g(m,5,True)]==[5,7,11,13,17,23,29])
    need([m for m in old if g(m,6,True)]==[3,5,7,9,11,13,15,17,21,23,27,29,33,39,45])
    need(not g(1,3,False) and g(3,5,False) and not g(3,5,True))
    s,V,U = ns["reference"](35)
    need(s[:6]==[0,1,-5,34,-269,2326] and V[:6]==[1,1,-2,9,-54,378])
    need(U[:5]==[1,1,-9,243,-11583] and all(z%2 for z in U))
    for k in range(2,36):
        for q in (0,12,128):
            target = q*(1+2*q+4*k)*math.factorial(k)*(1<<k)*V[k]
            need(ns["straight"](q,k,U)==target)

def testguard(ns):
    f = {(1,0),(2,1),(4,0),(6,2)}
    g = {(0,1),(5,0),(6,1),(7,2),(8,3)}
    jac,d = ns["cartier"](f,g)
    need(jac=={(0,0)} and d=={(0,0),(3,0),(4,1)})
    need(ns["cartier"]({(1,0),(0,2)},{(0,1)})==({(0,0)},set()))
    need(ns["cartier"]({(1,1),(1,2),(2,0)},{(1,0),(1,1),(0,2)})==({(1,0),(1,2)},{(0,0)}))
    for v in (-2,-1,0,1,3):
        need(ns["polyE"]([-1,3*(1-v)],[0,v])==[0,0,3*(4*v*v-3)])
    for g,ob in ((73,(68,11)),(124,(59,77))):
        a,b,c = [ns["boundary"](127,g,x) for x in (0,1,-1)]
        need(tuple((r+s-2*t)*64%127 for t,r,s in zip(a,b,c))==ob)

def testkernel(ns):
    b = 23
    q,H = 8,6
    K = ns["Response"](q,H,b)
    nmax = 2*q+H
    for i in (3,7,33,81,97):
        need((ns["inverse"](i,b)*i)%(1<<b)==1)
    for flag in (1,2,5):
        Y = [0]*q+[(i*i*flag+7*i-3*flag)%11-5 for i in range(q,2*q)]+[0]*(H+1)
        pp = ns["raw"](q,H,b,Y)
        need(all(v%(1<<b)==0 for v in ns["polyE"](pp,Y)[:nmax+1]))
        for n in range(nmax+1):
            z = K.C[n]
            for i in range(q,min(n+1,2*q)):
                z += Y[i]*K.linear(i)[n-i]
                for j in range(i,min(n-i+1,2*q)):
                    z += Y[i]*Y[j]*K.quad(i,j)[n-i-j]
                    need(K.quad(i,j)==K.quad(j,i))
            need(z%(1<<b)==pp[n])
    K = ns["Response"](12,10,48)
    for k in range(1,6):
        D = 12+k-1+24*(12+2*k)
        T = 23*(23+4*k)
        base = K.quad(12,12+2*k)[0]
        for u in range(k//2+1):
            v = k-u
            h = (1+int(u==v))*K.quad(12+2*u,12+2*v)[0]
            need((h*(T+16*u*v)*D-base*T*(D+8*u*v))%K.M==0)
    K = ns["Response"](30,4,52)
    need(ns["parity"](K,1)=={43,45,51,53,55,58})
    need(ns["parity"](K,2)=={30,43,45,46,51,53,54,55})
    need([ns["force"](K,h)%256 for h in range(1,5)]==FORCETEST)
    z = {}
    ns["addproduct"](z,{0:3,1:4},{0:7,1:2},5,255)
    need(z=={0:105,1:170,2:40})
    for correlated,lo in ((True,-8),(False,-9)):
        a = ns["overflow"](30,6,correlated,130,4)
        need(a[5]==(-8,lo,30,6) and a[1][1]==(-1 if correlated else -2))
    z = ns["overflow"](26,8,False,150,4)
    need(z[5]==(-6,-7,30,4) and z[-1]==(-11,-11,67,2))

def testfield(ns):
    p,q,g = 97,6,79
    d = 2*q-1
    v = q-2
    ms = ns["mons"](v,2)
    need(ms.index((0,2))<ms.index((1,1)))
    rows = ns["interpolate"](q,p,g,ms)
    for v0 in ([2,1,7,4],[0,3,0,-2]):
        P,Y = [p-1]+[0]*d,[0]*(d+1)
        g1 = 3*(g-1)*pow(((2-2*d)*g-3)%p,p-2,p)%p
        for n in range(1,d+1):
            t = ns["polyE"](P,Y)[n]%p
            if n<q:
                P[n] = -t*pow(2*n-1,p-2,p)%p
            elif n<d-1:
                P[n] = v0[n-q]
                Y[n] = -(t+(2*n-1)*P[n])*pow(3,p-2,p)%p
            else:
                a = g if n==d else g1
                Y[n] = -t*pow(((2*n-1)*a+3)%p,p-2,p)%p
                P[n] = a*Y[n]%p
        rr = ns["polyE"](P,Y)
        need(not any(x%p for x in rr[:d+1]+rr[-2:]))
        wanted = tuple(x%p for x in rr[d+1:-2])
        need(ns["evalrows"](q,p,g,v0)==wanted)
        vv = [math.prod(v0[j] for j in m) for m in ms]
        need(tuple(sum(x*y for x,y in zip(row,vv))%p for row in rows)==wanted)
    n = 83
    ar = ns["Lanes"](n,p)
    row = [(j*j*617+61*j+33)%12000 for j in range(n)]
    X = ns["pack"](row)
    need(ns["unpack"](ar.red(X),n)==bytes(c%p for c in row))
    need(ns["unpack"](ns["pack"]([0,255,137]),3)==bytes((0,255,137)))
    m = ns["mapped"]([3,7,9],[3,0,4],6)
    need(ns["unpack"](m,6)==bytes((7,0,0,3,9,0)))
    ms,b,ix,rows = ns["level3"](14,127,22)
    need(len(ms)==455 and len(b)==376 and len(ix)==25 and 0 not in b)
    need(sum(i<91 for i in b)==30)

FORCETEST = [67,242,211,90]
CASES = (
    'W1sibnVtIiwiKHgmLXgpLmJpdF9sZW5ndGgoKS0xIiwiKHgmLXgpLmJpdF9sZW5ndGgoKSJdLFsibnVtIiwiNSptK3MrMiptKihtKzIqcykqbiIs'
    'IjMqbStzKzIqbSoobSsyKnMpKm4iXSxbIm51bSIsInJhbmdlKDEsKG0rMSkvLzIpKSIsInJhbmdlKDEsKG0rMSkvLzItMSkpIl0sWyJudW0iLCJl'
    'LWludChjcml0aWNhbCktYyA8IHAiLCJlLWludChjcml0aWNhbCktYyA8PSBwIl0sWyJudW0iLCJwICs9IG1heCgwLGMtMykiLCJwICs9IG1heCgw'
    'LGMtMikiXSxbIm51bSIsImU+PTQgYW5kIHA8PWUtMSIsImU+PTMgYW5kIHA8PWUtMSJdLFsibnVtIiwiaGlnaCsyK3RvdGFsIiwiaGlnaCsxK3Rv'
    'dGFsIl0sWyJudW0iLCJvcmRlcjIoNSptK3MpIiwib3JkZXIyKDMqbStzKSJdLFsibnVtIiwiaW50KGo9PTEpLTQqc1tqLTFdIiwiaW50KGo9PTEp'
    'LTIqc1tqLTFdIl0sWyJudW0iLCIoc1tpXSsyKnNzW2ldKSpWW2otaV0iLCIoc1tpXStzc1tpXSkqVltqLWldIl0sWyJudW0iLCJVW2pdID0gYS8v'
    'MiIsIlVbal0gPSBhIl0sWyJudW0iLCIoMSs0KnEpKmsrcSsyKnEqcS0xIiwiKDErNCpxKSprK3ErcSpxLTEiXSxbIm51bSIsIkQrOCpqKihrLWop'
    'IiwiRCs0KmoqKGstaikiXSxbImd1YXJkIiwiaWYgKGksailbaF0lMiIsImlmIChpLGopWzEtaF0lMiJdLFsiZ3VhcmQiLCJjIF49IHsoaSt1LGor'
    'dil9IiwiYyB8PSB7KGkrdSxqK3YpfSJdLFsiZ3VhcmQiLCJpJTIgYW5kIGolMj09MCIsImklMiBhbmQgaiUyIl0sWyJndWFyZCIsImklMj09MCBh'
    'bmQgaiUyIiwiaSUyIGFuZCBqJTIiXSxbImd1YXJkIiwicmV0dXJuIGphYyxkZXIoY3gsMSleZGVyKGN5LDApIiwicmV0dXJuIGphYyxkZXIoY3gs'
    'MCleZGVyKGN5LDEpIl0sWyJndWFyZCIsIm91dFsxXSA9IC0zIiwib3V0WzFdID0gLTIiXSxbImd1YXJkIiwib3V0W2kral0gKz0gKDEtaS1qKSph'
    'KmIiLCJvdXRbaStqXSArPSAoMi1pLWopKmEqYiJdLFsiZ3VhcmQiLCJQW25dID0geCBpZiBuPT1xIGVsc2UgMCIsIlBbbl0gPSB4IGlmIG49PXEt'
    'MSBlbHNlIDAiXSxbImd1YXJkIiwicmV0dXJuIFlbZF0sUFtkXSIsInJldHVybiBQW2RdLFlbZF0iXSxbImZpZWxkIiwiKDEtbikqdS02KmgtMyoo'
    'bj09MSkiLCIoMS1uKSp1LTMqaC0zKihuPT0xKSJdLFsiZmllbGQiLCJ2W24tcV0iLCJ2W3Etbl0iXSxbImZpZWxkIiwiLTYqWVtqXSpQW24tal0r'
    'MypZW2pdKllbbi1qXSIsIi0zKllbal0qUFtuLWpdKzMqWVtqXSpZW24tal0iXSxbImZpZWxkIiwic3VtKG0pLC1zdW0oeCp4IGZvciB4IGluIG0p'
    'LG0iLCJzdW0obSksc3VtKHgqeCBmb3IgeCBpbiBtKSxtIl0sWyJmaWVsZCIsIih4LXkpKigocCsxKS8vMikiLCIoeCt5KSooKHArMSkvLzIpIl0s'
    'WyJmaWVsZCIsInMteC15K3ciLCJzLXgteS13Il0sWyJmaWVsZCIsInNlbGYubXUgPSA2NTUzNi8vcCIsInNlbGYubXUgPSA2NTUzNi8vcC03Il0s'
    'WyJmaWVsZCIsInNlbGYucGFkID0gc2VsZi5vbmUqKDI1Ni1wKSIsInNlbGYucGFkID0gc2VsZi5vbmUqKDI1NS1wKSJdLFsiZmllbGQiLCJ0LSgo'
    'KHQrc2VsZi5wYWQpPj44KSZzZWxmLm9uZSkqc2VsZi5wIiwidC0oKCh0K3NlbGYucGFkKT4+OCkmc2VsZi5vbmUpIl0sWyJmaWVsZCIsImludChj'
    'KS50b19ieXRlcyg0LFwibGl0dGxlXCIpIiwiaW50KGMpLnRvX2J5dGVzKDQsXCJiaWdcIikiXSxbImZpZWxkIiwicmV0dXJuIGJbOjo0XSIsInJl'
    'dHVybiBiWzE6OjRdIl0sWyJmaWVsZCIsInJhbmdlKHYpXSBmb3IgbSBpbiBtc10iLCJyYW5nZSh2LTEpXSBmb3IgbSBpbiBtc10iXSxbImZpZWxk'
    'IiwibSsoaiwpIiwibSsoMCwpIl0sWyJmaWVsZCIsInJhd1tiKjRdID0gYSIsInJhd1tiKjRdID0gYSUzIl0sWyJmaWVsZCIsImNzID0gdW5wYWNr'
    'KGJhc2Vbal0saisxKSIsImNzID0gdW5wYWNrKGJhc2Vbal0saisxKVs6LTFdIl0sWyJmaWVsZCIsImlmIDAgaW4gYmFzZToiLCJpZiAwIG5vdCBp'
    'biBiYXNlOiJdLFsiZmllbGQiLCJmb3Igcm93IGluIHJvd3M6IiwiZm9yIHJvdyBpbiByb3dzWzotMV06Il0sWyJrZXJuZWwiLCJ4KigyLWEqeCki'
    'LCJ4KigzLWEqeCkiXSxbImtlcm5lbCIsImsgPSBtaW4oMiprLGIpIiwiayA9IG1pbigzKmssYikiXSxbImtlcm5lbCIsIigobi0xKSp3KzMqaW50'
    'KG49PTEpKSIsIigobi0xKSp3KzIqaW50KG49PTEpKSJdLFsia2VybmVsIiwiWy0zKnNlbGYuSVtpXSVzZWxmLk1dIiwiWy01KnNlbGYuSVtpXSVz'
    'ZWxmLk1dIl0sWyJrZXJuZWwiLCI2KnNlbGYuQ1tzXSsyKihpK3MtMSkqdCIsIjQqc2VsZi5DW3NdKzIqKGkrcy0xKSp0Il0sWyJrZXJuZWwiLCJt'
    'dWx0ID0gMStpbnQoaSE9aikiLCJtdWx0ID0gMSJdLFsia2VybmVsIiwidCA9IDYqKGFbc10rKGJbc10gaWYgaSE9aiBlbHNlIDApKSIsInQgPSA2'
    'KmFbc10iXSxbImtlcm5lbCIsIi0zKm11bHQqaW50KHM9PTApIiwiLW11bHQqaW50KHM9PTApIl0sWyJrZXJuZWwiLCJ1ID0gYVtoKzFdIiwidSA9'
    'IGFbaF0iXSxbImtlcm5lbCIsIihmKih1Pj4oMStkZWx0YSkpJW1vZCk8PGRlbHRhIiwiKGYqKHU+PigxK2RlbHRhKSklbW9kKTw8KGRlbHRhKzEp'
    'Il0sWyJrZXJuZWwiLCIodT4+c2hpZnQpLWEqKHY+PjIpIiwiKHU+PnNoaWZ0KSthKih2Pj4xKSJdLFsia2VybmVsIiwic2hpZnQgPSAyLWglMiIs'
    'InNoaWZ0ID0gMStoJTIiXSxbImtlcm5lbCIsIm91dC5nZXQoaywwKStmKngqeSIsIm91dC5nZXQoaywwKSt4KnkiXSxbImtlcm5lbCIsImsgPSB1'
    'K3YiLCJrID0gbWF4KHUsdikiXSxbImtlcm5lbCIsImlmIGg9PTIgYW5kIGNvcnJlbGF0ZWQ6IiwiaWYgaD09MiBhbmQgbm90IGNvcnJlbGF0ZWQ6'
    'Il0sWyJrZXJuZWwiLCJmWzFdID0gKGYuZ2V0KDEsMCkrdyklbW9kIiwiZlsxXSA9IChmLmdldCgxLDApKzIqdyklbW9kIl0sWyJrZXJuZWwiLCJp'
    'diA9IC1pbnZlcnNlKGM+PmRpdixvdXRiaXRzKSIsIml2ID0gaW52ZXJzZShjPj5kaXYsb3V0Yml0cykiXSxbImtlcm5lbCIsIm1pbihvcmRlcjIo'
    'eCkgZm9yIHggaW4gei52YWx1ZXMoKSkiLCJtYXgob3JkZXIyKHgpIGZvciB4IGluIHoudmFsdWVzKCkpIl0sWyJrZXJuZWwiLCIobi0xKSpzdCs2'
    'KnlwLTMqeXktMypZW25dIiwiKG4tMSkqc3QrNCp5cC0zKnl5LTMqWVtuXSJdLFsia2VybmVsIiwic3QgPSBzdW0oUFtpXSpQW24taV0gZm9yIGkg'
    'aW4gcmFuZ2UoMSxuKSkiLCJzdCA9IHN1bShQW2ldKlBbbi1pXSBmb3IgaSBpbiByYW5nZSgxLG4tMSkpIl0sWyJmaWVsZCIsInggPSBhci5yZWQo'
    'eCsoYXIucC1jKSp5KSIsInggPSAwIl1d'
)

def audit(data):
    need(not data.startswith(b"\xef\xbb\xbf") and b"\r" not in data and data.endswith(b"\n"))
    need(max(map(len,data.splitlines()))<=240)
    src = data.decode("utf-8")
    tree = ast.parse(src,feature_version=(3,9))
    need(not any(isinstance(n,(ast.Assert,ast.Div)) for n in ast.walk(tree)))
    need(not any(isinstance(n,ast.Constant) and isinstance(n.value,float) for n in ast.walk(tree)))
    need(not any(isinstance(n,ast.Attribute) and n.attr=="bit_count" for n in ast.walk(tree)))
    need(not any(isinstance(n,ast.BinOp) and isinstance(n.op,ast.Pow) and isinstance(n.right,ast.UnaryOp) for n in ast.walk(tree)))
    begin = "# "+"CORE\n"
    end = "# END "+"CORE\n"
    core = src.split(begin)[1].split(end)[0]
    funcs = [(n.lineno,n.end_lineno) for n in ast.walk(ast.parse(core)) if isinstance(n,ast.FunctionDef)]
    hits = set()
    groups = {"num":testnum,"guard":testguard,"kernel":testkernel,"field":testfield}
    for part in groups.values():
        part(globals())
    cs = json.loads(base64.b64decode(CASES).decode("utf-8"))
    for group,old,new in cs:
        need(src.count(old)==1 and core.count(old)==1 and old!=new)
        line = 1+core[:core.index(old)].count("\n")
        own = min((r-l,l,r) for l,r in funcs if l<=line<=r)
        hits.add(own[1:])
        ns = globals().copy()
        exec(compile(core.replace(old,new),"<changed kernel>","exec"),ns)
        try:
            groups[group](ns)
        except CheckError:
            continue
        raise CheckError("surviving mutation: "+old)
    need(len(hits)==len(funcs))
    return len(cs),len(funcs)

def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    a,b = audit(Path(__file__).read_bytes())
    print("exact q=0 reference: direct kernel, 35 orders; stable ceiling checked on 151 odd parts")
    for q,h,c,end in ((26,20,False,(-28,-28,2714,2)),(30,24,True,(-35,-35,7338,2)),(30,24,False,(-35,-39,7338,2))):
        z = overflow(q,h,c,400,5)
        need(z[-1]==end)
        if c or q==26:
            need(overflow(q,h,c,447,6)==z)
        print("q=%d h=%d correlated=%d constant=%d minimum=%d count=%d"%(q,h,c,*end[:3]))
    for q,p,g,n,s in ((26,109,34,1360,55),(26,109,103,1360,55),(26,137,36,1336,54),(30,151,91,1784,62),(30,151,149,1784,62)):
        d = 2*q-1
        need(all(p%i for i in range(2,math.isqrt(p)+1)))
        need(((1-2*d)*g*g-6*g+3)%p==0 and ((2-2*d)*g-3)%p!=0)
        gg = 3*(g-1)*pow(((2-2*d)*g-3)%p,p-2,p)%p
        need(((2*d-3)*gg+3)%p!=0 and ((2*d-1)*g+3)%p!=0)
        need(all((2*i-1)*(i+1)%p!=0 for i in range(q,d-1)))
        ms,B,j,rows = level3(q,p,g)
        need(len(B)==n and sum(k<math.comb(q,2) for k in B)==s and 0 not in B)
        print("finite fibre q=%d p=%d g=%d degree<=3 pivots=%d quadratic-or-lower=%d unit=absent"%(q,p,g,n,s))
    print("critical 22/44 nonaffine: mod 127 quadratic coefficients (Y,P)=(68,11),(59,77)")
    print("Cartier derivative nonzero; exact bottom family; unique semantic mutants %d; production functions %d/%d"%(a,b,b))

if __name__=="__main__":
    main()
