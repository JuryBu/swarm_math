"""Independent exact audit for the two Sun sums. Python 3.9+ standard library."""
import ast
import hashlib
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from math import comb, factorial, gcd, isqrt
from pathlib import Path

def check(ok, name):
    if not ok:
        raise ValueError(name)

def quo(a, b):
    return divmod(a, b)[0]

def exact(a, b):
    q, r = divmod(a, b)
    check(r == 0, "nonexact quotient")
    return q

def rat(a, b):
    return Q(a) * Q(b)**(-1)

def mul(a, b, n):
    # Balanced Kronecker substitution; integer coefficients can have either sign.
    a, b = a[:n], b[:n]
    if not a or not b:
        return []
    last = min(n, len(a)+len(b)-1)
    if not any(a) or not any(b):
        return [0]*last
    if len(a)*len(b) < 9000:
        c = [0]*last
        for i, v in enumerate(a):
            if v:
                for j in range(min(last-i, len(b))):
                    c[i+j] += v*b[j]
        return c
    bits = (2*max(map(abs,a))*max(map(abs,b))*min(len(a),len(b))+2).bit_length()
    nb = quo(bits+7,8)
    base = 1 << (8*nb)
    def pack(x):
        carry = 0
        w = bytearray()
        for v in x:
            carry, digit = divmod(v+carry,base)
            w.extend(digit.to_bytes(nb,"little"))
        return int.from_bytes(w,"little") + (carry << (8*nb*len(x)))
    v = (pack(a)*pack(b)) % (1 << (8*nb*last))
    w = v.to_bytes(nb*last,"little")
    carry, c = 0, []
    for i in range(last):
        d = int.from_bytes(w[i*nb:(i+1)*nb],"little") + carry
        carry = int(2*d >= base)
        c.append(d-carry*base)
    return c

def eta(n):
    ds = [1,2,3,5,6,10,15,30]
    es = [-1,-1,1,1,1,1,-1,-1]
    sig = [0]*(n+1)
    for k in range(1,n+1):
        for j in range(k,n+1,k):
            sig[j] += k
    logder = [0]*(n+1)
    for d,e in zip(ds,es):
        for j in range(d,n+1,d):
            logder[j] -= e*d*sig[quo(j,d)]
    f, fi = [1], [1]
    for i in range(1,n+1):
        f.append(exact(sum(logder[j]*f[i-j] for j in range(1,i+1)),i))
        fi.append(exact(-sum(logder[j]*fi[i-j] for j in range(1,i+1)),i))
    # Coefficients of q*R, ascending.
    t = f[:]
    t[1] += 2
    for i in range(2,n+1):
        t[i] += fi[i-2]
    return t

def poly(a,b):
    return mul(a,b,len(a)+len(b)-1)

def add(a,b):
    return [(a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0)
            for i in range(max(len(a),len(b)))]

def reconstruct(t,p):
    # First product over the p translated roots only. For k<p the
    # elementary trace has no pole; the final k=p has at most a simple pole.
    m, cap = p+1, 2*p+5
    powr = [1]
    traces = [None]
    for k in range(1,p+1):
        powr = mul(powr,t,(cap+2)*p+p+1)
        traces.append({i:p*powr[p*i+k] for i in range(-1,cap+1) if p*i+k>=0})
    elt = [{0:1}]
    for k in range(1,p+1):
        e = {}
        for n in range(-1,cap-k+1):
            tot = -sum(uv*traces[j].get(n-h,0) for j in range(1,k+1)
                       for h,uv in elt[k-j].items())
            e[n] = exact(tot,k)
        elt.append(e)
    coeff = {}
    rpower = [[1]]
    for j in range(1,m+1):
        rpower.append(mul(rpower[-1],t,m+1))
    for k in range(m+1):
        # coefficient of Y**(m-k), as a Laurent polynomial through q**0.
        c = {}
        for h in range(-m,1):
            c[h] = elt[k].get(h,0) if k<=p else 0
            if k:
                c[h] -= sum(elt[k-1].get(h-p*(j-1),0)*t[j] for j in range(3))
        for i in range(m,-1,-1):
            v = c[-i]
            coeff[i,m-k] = v
            for j in range(i+1):
                c[-i+j] -= v*rpower[i][j]
    check(all(coeff[i,j]==coeff[j,i] for i,j in coeff),"symmetric")
    return coeff

def modular_check(t,p,C):
    m = p+1
    bound = 16*m*m
    n = bound+2+m*m
    u = t[:n]
    v = [0]*n
    for i in range(0,n,p):
        v[i] = t[quo(i,p)]
    # q**(m*(1+p)) times Phi evaluated by polynomials of q*R(q).
    pu = [[1]]
    for i in range(m):
        pu.append(mul(pu[-1],u,n))
    rows = []
    for j in range(m+1):
        s = [0]*n
        for i in range(m+1):
            a = C[i,j]
            if a:
                shift = m-i
                for k in range(min(len(pu[i]),n-shift)):
                    s[k+shift] += a*pu[i][k]
        rows.append(s)
    s = rows[-1]
    for j in range(m-1,-1,-1):
        s = mul(s,v,n)
        shift = p*(m-j)
        for k in range(n-shift):
            s[k+shift] += rows[j][k]
    check(not any(s),"beyond valence")
    return bound+1

def diagtest(C,p,r):
    factors7 = [[0,1],[0,1],[-24,1],[-6,1],[-4,1],[-4,1],[2,1],[2,1],
                [6,1],[-4,-4,1],[4,28,-10,1]]
    factors11 = [[0,1],[0,1],[-48,1],[-8,1],[-8,1],[-6,1],[-6,1],[6,1],[6,1],
                 [12,1],[18,-8,1],[18,-8,1],[12,4,1],[4,8,-6,1],[32,60,4,1]]
    d = [0]*(2*p+3)
    for (i,j),a in C.items():
        d[i+j] += a
    while not d[-1]:
        d.pop()
    out = [d[-1]]
    for f in (factors7 if p==7 else factors11):
        out = poly(out,f)
    check(out==d,"complete diagonal product")
    def jet(i,j):
        return sum(a*comb(k,i)*comb(l,j)*r**(k+l-i-j)*factorial(i)*factorial(j)
                   for (k,l),a in C.items() if k>=i and l>=j)
    fy = jet(0,1)
    check(fy != 0 and jet(1,0)==fy and jet(0,0)==0,"simple diagonal")
    return fy,rat(2*jet(1,1)-jet(2,0)-jet(0,2),fy)

# The small rational-function field below is independent of the Fourier arithmetic.
def trim(p):
    p = list(p)
    while p and not p[-1]:
        p.pop()
    return p

def pmul(a,b):
    c = [0]*(len(a)+len(b)-1)
    for i,t in enumerate(a):
        for j,u in enumerate(b):
            c[i+j] += t*u
    return trim(c)

def psum(a,b):
    return trim(add(a,b))

def pdiv(a,b):
    a = trim(a)
    out = [0]*max(0,len(a)-len(b)+1)
    while a and len(a)>=len(b):
        k = len(a)-len(b)
        v = rat(a[-1],b[-1])
        out[k] = v
        for j,c in enumerate(b):
            a[k+j] -= v*c
        a = trim(a)
    return trim(out),a

class RF:
    def __init__(self,a=0,b=1):
        if isinstance(a,RF):
            self.a,self.b = a.a,a.b
            return
        a = trim(a if isinstance(a,list) else [a])
        b = trim(b if isinstance(b,list) else [b])
        check(bool(b),"zero polynomial denominator")
        if not a:
            self.a,self.b = [],[1]
            return
        x,y = a,b
        while y:
            x,y = y,pdiv(x,y)[1]
        aa,bb = pdiv(a,x)[0],pdiv(b,x)[0]
        def norm(v):
            return [rat(i,bb[-1]) for i in v]
        self.a,self.b = norm(aa),norm(bb)
    def __bool__(self):
        return bool(self.a)
    def __add__(self,y):
        y = RF(y)
        return RF(psum(pmul(self.a,y.b),pmul(self.b,y.a)),pmul(self.b,y.b))
    __radd__ = __add__
    def __neg__(self):
        return RF([-v for v in self.a],self.b)
    def __sub__(self,y):
        return self+(-RF(y))
    def __rsub__(self,y):
        return RF(y)+(-self)
    def __mul__(self,y):
        y = RF(y)
        return RF(pmul(self.a,y.a),pmul(self.b,y.b))
    __rmul__ = __mul__
    def inv(self):
        return RF(self.b,self.a)
    def __pow__(self,i):
        if i==0:
            return RF(1)
        if i<0:
            return self.inv()**(-i)
        return self*(self**(i-1))
    def L(self):
        da,db = ([i*t for i,t in enumerate(p)] for p in (self.a,self.b))
        return RF(psum(pmul(da,self.b),[-v for v in pmul(self.a,db)]),pmul(self.b,self.b))

def differential():
    z = RF([0,1])
    u = 4*z*(1-3*z)*(1-4*z).inv()
    v = 4*z**4*(1-4*z).inv()
    mons = [(0,0),(1,0),(0,1),(1,1),(2,0),(0,2),(3,0),(2,1),(1,2),(0,3)]
    P = [(0,0,1,{(2,0):2,(1,1):2}),
         (1,0,-1,{(2,0):2,(0,2):6,(1,1):8,(1,0):3,(0,1):5,(0,0):1})]
    H = [(2,0,1,{(0,2):2,(1,1):2,(0,1):1}),(1,0,2,{(0,2):2,(1,1):-1}),
         (0,1,-12,{(2,0):1,(1,1):3,(1,0):1})]
    rows = []
    for terms in [P,H]:
        for op in (0,1,2):
            row = [RF() for i in range(10)]
            for i,j,s,cs in terms:
                lead = s*u**i*v**j
                for (k,h),c in cs.items():
                    if op:
                        row[mons.index((k+(op==1),h+(op==2)))]+=c*lead
                        row[mons.index((k,h))]+=c*(i if op==1 else j)*lead
                    else:
                        row[mons.index((k,h))]+=c*lead
            rows.append(row)
    for i in range(6):
        h = next(j for j in range(i,6) if rows[j][4+i])
        rows[i],rows[h] = rows[h],rows[i]
        w = rows[i][4+i].inv()
        rows[i] = [w*e for e in rows[i]]
        for j in range(6):
            if j!=i and rows[j][4+i]:
                t = rows[j][4+i]
                rows[j] = [a-t*b for a,b in zip(rows[j],rows[i])]
    red = [[RF(int(i==j)) for j in range(4)] for i in range(4)]
    red.extend([[-e for e in row[:4]] for row in rows])
    a,b = u.L()*u.inv(),v.L()*v.inv()
    M = []
    for k,h in mons[:4]:
        M.append([a*c+b*d for c,d in zip(red[mons.index((k+1,h))],red[mons.index((k,h+1))])])
    def advance(e):
        return [e[j].L()+sum(e[i]*M[i][j] for i in range(4)) for j in range(4)]
    F = (M[1][3]+M[2][3])*(a*M[1][3]+b*M[2][3]).inv()
    e = [RF(),1-F*a,1-F*b,RF()]
    n = advance(e)
    lam = (b*n[1]-a*n[2])*(b*e[1]-a*e[2]).inv()
    J = (n[1]-lam*e[1])*a.inv()
    den = 5*(18*z*z-8*z+1)
    check(not (F*den-2*(z+1)*(3*z-1)*(4*z-1)),"F derivation")
    check(not (J*den-6*z*(z-1)*(4*z-1)),"J derivation")
    e[0] = -J
    check(not any(x-lam*y for x,y in zip(advance(e),e)),"first-order collapse")
    check(not (lam*(4*z-1)*(18*z*z-8*z+1)+2*z*(18*z*z-10*z+1)),"lambda")
    deriv = [red[0]]
    for k in range(3):
        deriv.append(advance(deriv[-1]))
    w2 = (1+z)*(1-3*z)*(1-8*z)
    p = w2.L()*(2*w2).inv()
    c1 = -(deriv[3][1]+3*p*deriv[2][1])*deriv[1][1].inv()
    B = (c1-p.L()-2*p*p)*Q(1,4)
    check(not (B*(z+1)*(3*z-1)*(4*z-1)**2*(8*z-1)
        -z*(192*z**4-39*z**3-30*z**2+10*z-1)),"accessory")
    check(not any(deriv[3][i]+3*p*deriv[2][i]+c1*deriv[1][i]+
            (2*B.L()+4*p*B)*deriv[0][i] for i in range(4)),"symmetric square")
    # Bridge to the numerator of the inverse Schwarzian in the reciprocal variable.
    Hs = (1-8*z)*(1-4*z)*(1-3*z)*(1+z)
    Ns = sum(c*z**i for i,c in enumerate([1,-22,225,-1292,4436,-8304,5124,2016,6912]))
    check(not (4*B*Hs**2 - Ns + Hs**2*(1-2*p.L()-p*p)),"Schwarz bridge")

def schwarz(t):
    n = 181
    u = t[:n]
    def times(a,b):
        return mul(a,b,n)
    def hom(co):
        acc = [co[-1]]
        for j in range(len(co)-2,-1,-1):
            acc = times(acc,u)
            acc[len(co)-1-j] += co[j]
        return acc
    H = hom([0,-96,-28,53,-14,1])
    N = hom([6912,2016,5124,-8304,4436,-1292,225,-22,1])
    D = [[v*(i-1)**k for i,v in enumerate(u)] for k in (1,2,3)]
    bracket = [2*x-3*y for x,y in zip(times(D[0],D[2]),times(D[1],D[1]))]
    square = times(D[0],D[0])
    lhs = times(times(H,H),bracket)
    rhs = times(N,times(square,square))
    check(all(x+y==0 for x,y in zip(lhs,rhs)),"Schwarzian")
    ds = (1,2,3,5,6,10,15,30)
    es = (-1,-1,1,1,1,1,-1,-1)
    o = [sum(Q(30*gcd(c,d)**2*e,24*c*d) for d,e in zip(ds,es)) for c in ds]
    check(o==list(es),"cusp orders")

def series_weight():
    n = 44
    g, h = [0]*n, [0]*n
    for k in range(n):
        for l in range(k+1):
            j = k-l
            low = k+3*l
            if low>=n:
                break
            A = comb(2*k,k)*exact(factorial(j+3*l),factorial(j)*factorial(l)**3)
            for i in range(min(j,n-1-low)+1):
                b = A*comb(j,i)*(-3)**i
                for t in range(n-low-i):
                    v = b*(comb(k+t-1,t)*4**t if k else int(t==0))
                    g[low+i+t] += v
                    h[low+i+t] += k*v
    J = [0,6,-30,24]
    F = [2,-12,10,24]
    den = [5,-40,90]
    Lg = [i*x for i,x in enumerate(g)]
    lhs = mul(den,h,n)
    rhs = add(mul(J,g,n),mul(F,Lg,n))
    check(lhs==rhs,"weight series")

def arithmetic():
    neg_curve = (-12,-2160,27648)
    pos_curve = (24,12096,276480)
    for r,x,d in [neg_curve,pos_curve]:
        check(r*r*(r-3)==x and r**3*(r-4)==d,"curve")
    for x,a,b in [(-2160,[1,1728],[1,4725,5832000]),
                  (12096,[1,-13824],[1,-22491,128024064])]:
        check(poly(a,b)==[1,-3*x-27,3*x*x,-x**3],"critical cubic")
    for p,r,alp,bet,c,y2,Y2 in [(7,24,804,49,120,Q(7,30),Q(367,2800)),
                                (11,-12,1290,289,96,Q(11,60),Q(-171,880))]:
        z = Q(1,r)
        den = 5*(18*z*z-8*z+1)
        J = rat(6*z*(z-1)*(4*z-1),den)
        F = rat(2*(z+1)*(3*z-1)*(4*z-1),den)
        w2 = (1+z)*(1-3*z)*(1-8*z)
        logw = z*sum(rat(i,1+i*z) for i in [1,-3,-8])*Q(1,2)
        K = 1-logw-Q(r,2)*Y2
        check(alp*J+bet+alp*F*K==0,"period coefficient")
        check((alp*F)**2==15*c*c*4*y2*w2 and alp*F>0,"radical")
    W = (15,7,30,15)
    a,b,c,d = W
    check((a,b*11-6*a,c,d*11-6*c)==(15,-13,30,-15),"CM matrix")
    for d in (1,2,3,5,6,10,15,30):
        g = gcd(d,15)
        A,B,C,D = g, exact(7*d,g),exact(2*g,d),exact(15,g)
        # The bottom left entry is 30*g divided by 15*d.
        check(A*D-B*C==1,"eta matrix")
    a = Q(2,25)
    ds = (1,2,3,5,6,10,15,30)
    check(sum(d*rat(a**d,(1-a**d)**3) for d in ds)<Q(1,5),"log derivative bound")
    check(sum(rat(a**d,(1-a**d)**2) for d in ds)<Q(1,8),"product bound")
    for y2,l,h,lo,hi in [(Q(7,30),3,Q(31,10),16,24),
                        (Q(11,60),Q(8,3),Q(27,10),Q(25,2),15)]:
        check(l*l < 4*Q(31415,10000)**2*y2 < 4*Q(31416,10000)**2*y2 < h*h,
              "exponential argument")
        def expbox(v):
            v = Q(v)
            s = sum(rat(v**k,factorial(k)) for k in range(17))
            return s,s+rat(v**17,factorial(17))*rat(1,1-rat(v,18))
        check(lo<expbox(l)[0] and expbox(h)[1]<hi,"nome bracket")

def arctan(k):
    terms = 88
    a = sum(Q((-1)**j,(2*j+1)*k**(2*j+1)) for j in range(terms))
    b = a+Q((-1)**terms,(2*terms+1)*k**(2*terms+1))
    return min(a,b), max(a,b)

def partial(x,m,a,b,n):
    s = 0
    for k in range(n):
        f = sum(comb(k,j)*comb(k+2*j,2*j)*comb(2*j,j)*x**(k-j) for j in range(k+1))
        s = m*s + (a*k+b)*comb(2*k,k)*f
    return Q(s,m**(n-1))

def numbers():
    l5,h5 = arctan(5)
    l2,h2 = arctan(239)
    pl,ph = 16*l5-4*h2,16*h5-4*l2
    check(Q(31415,10000)<pl<ph<Q(31416,10000),"Machin")
    scale = 10**110
    v = isqrt(15*scale**2)
    for x,m,a,b,c,n,lo,hi,exp in [(-2160,27648,1290,289,96,80,4370,4371,38),
                                   (12096,276480,804,49,120,80,-1734,-1733,57),
                                   (-2160,27648,1290,289,96,140,-1,1,59),
                                   (12096,276480,804,49,120,140,-1,1,90)]:
        s = partial(x,m,a,b,n)
        ll = s-rat(c*(v+1),scale*pl)
        hh = s-rat(c*v,scale*ph)
        check(lo<ll*10**exp<hh*10**exp<hi,"finite error enclosure")

def modgroup(report=False):
    t = eta(2460)
    info = []
    for p,r,y in [(7,24,Q(367,2800)),(11,-12,Q(-171,880))]:
        C = reconstruct(t,p)
        fy,second = diagtest(C,p,r)
        check(second==y,"implicit curvature")
        checked = modular_check(t,p,C)
        info.append((p,fy,str(second),checked))
        if report:
            print("mod",p,"coeffs",sorted((i,j,v) for (i,j),v in C.items() if i<=j and v))
    return info

def dg():
    t = eta(400)
    for p,r,y in [(7,24,Q(367,2800)),(11,-12,Q(-171,880))]:
        check(diagtest(reconstruct(t,p),p,r)[1]==y,"curvature")

def sz():
    schwarz(eta(205))

def mutations():
    cases = [
        ("curve-minus","ari","neg_curve = (","-12,-2160,27648)","neg_curve = (-12,-2161,27648)","curve"),
        ("curve-plus","ari","pos_curve = (","24,12096,276480)","pos_curve = (24,12096,276481)","curve"),
        ("cubic-minus","ari","[1,4725",",5832000]","[1,4724,5832000]","critical cubic"),
        ("cubic-plus","ari","[1,-22491",",128024064]","[1,-22492,128024064]","critical cubic"),
        ("cm-shift","ari","W = (15",",7,30,15)","W = (15,8,30,15)","CM matrix"),
        ("wlift","ari","exact(7*","d,g),exact(2*g,d)","exact(8*d,g),exact(2*g,d)","nonexact quotient|eta matrix"),
        ("radical","ari","24,804,49",",120,Q(7,30)","24,804,49,121,Q(7,30)","radical"),
        ("cancel","ari","-12,1290,289",",96,Q(11,60)","-12,1290,288,96,Q(11,60)","period coefficient"),
        ("logbound","ari","a = Q(2,","25)","a = Q(4,25)","log derivative bound|product bound"),
        ("positive-nome","ari","31,10),","16,24)","31,10),17,21)","nome bracket"),
        ("negative-nome","ari","27,10),Q(","25,2),15)","27,10),Q(25,2),14)","nome bracket"),
        ("weight-j","wt","J = [0,","6,-30,24]","J = [0,6,-31,24]","weight series"),
        ("weight-f","wt","F = [2,","-12,10,24]","F = [2,-12,11,24]","weight series"),
        ("weight-den","wt","den = [5,","-40,90]","den = [5,-40,91]","weight series"),
        ("schwarz-n","sz","N = hom([6912,","2016,5124","N = hom([6913,2016,5124","Schwarzian"),
        ("schwarz-h","sz","H = hom([0,-96,","-28,53","H = hom([0,-96,-27,53","Schwarzian"),
        ("cusp-sign","sz","es = (-1,-1,","1,1,1,1,-1,-1)","es = (-1,-1,-1,1,1,1,-1,-1)","cusp orders"),
        ("diag-7","dg","[0,1],[-24,","1],[-6,1]","[0,1],[-25,1],[-6,1]","complete diagonal product"),
        ("diag-11","dg","[0,1],[-48,","1],[-8,1]","[0,1],[-47,1],[-8,1]","complete diagonal product"),
        ("eta-e","sz","t[1] +","= 2","t[1] += 3","Schwarzian"),
        ("precision-minus","num","80,4370,","4371,38)","80,4370,4371,39)","finite error enclosure"),
        ("precision-plus","num","80,-1734,","-1733,57)","80,-1734,-1733,56)","finite error enclosure"),
        ("size","num","96,80,4370",",4371,38)","96,81,4370,4371,38)","finite error enclosure"),
        ("schwarz-rhs","sz","lhs = times(times(H,","H),bracket)","lhs = times(times(H,N),bracket)","Schwarzian"),
    ]
    source = Path(__file__).read_bytes()
    opt = ["-O"] if sys.flags.optimize else []
    with tempfile.TemporaryDirectory(prefix="sun23-mut-",dir=Path(__file__).parent) as d:
        path = Path(d).joinpath("changed.py")
        for tag,mode,left,right,repl,err in cases:
            target = (left+right).encode("ascii")
            # Full replacements are stored as alternative text; no target in this table.
            check(source.count(target)==1,"anchor "+tag)
            path.write_bytes(source.replace(target,repl.encode("ascii")))
            proc = subprocess.run([sys.executable,"-B","-S"]+opt+[str(path),"probe",mode],
                                  capture_output=True)
            check(proc.returncode!=0 and any(("ValueError: "+v).encode() in proc.stderr
                  for v in err.split("|")),"unrejected or wrong reason "+tag)
    return len(cases)

def main():
    modes = {"ari":arithmetic,"wt":series_weight,"sz":sz,"dg":dg,"num":numbers}
    if len(sys.argv)>1 and sys.argv[1]=="probe":
        modes[sys.argv[2]]()
        return
    source = Path(__file__).read_bytes()
    check(source.isascii() and bytes([47]) not in source,"ASCII source")
    tree = ast.parse(source)
    check(not any(isinstance(v,(ast.Assert,ast.Div,ast.FloorDiv)) or
              isinstance(v,ast.Constant) and type(v.value).__name__=="float"
              for v in ast.walk(tree)),"syntax policy")
    for fn in modes.values():
        fn()
    differential()
    info = modgroup("--coeffs" in sys.argv)
    cnt = mutations()
    print("SUN_2023_55_56_PROVED: exact modular certificates verified; 80-term error (5.5) in (4.370, 4.371)*10^-35.")
    print("Differential elimination, 44 weight coefficients, 181 Schwarzian coefficients: OK")
    for p,d,y,n in info:
        print("Phi",p,"dY",d,"curvature",y,"checked through q^"+str(n))
    print("140-term rigorous Machin enclosures: |(5.5) err| < 10^-59, |(5.6) err| < 10^-90.")
    print("Physical split-anchor mutations rejected for intended reason:",cnt)

if __name__ == "__main__":
    main()
