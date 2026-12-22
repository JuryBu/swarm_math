#!/usr/bin/env python3
"""Finite witnesses, exact rational certificates and destructive controls; not a proof assistant."""
import ast
import hashlib
import inspect
import itertools as it
import math
import sys
from fractions import Fraction as F
from pathlib import Path

class Failure(Exception):
    pass

def eq(a, b, label):
    if a != b:
        raise Failure(label + ": " + str(a)[:150] + " versus " + str(b)[:150])

class P(dict):
    """Sparse F5[x,y,z]. The same three slots may instead name formal chart coordinates."""
    def __add__(self, other):
        d = P(self)
        for e,c in lift(other).items():
            v = (d.get(e,0)+c)%5
            if v:
                d[e] = v
            else:
                d.pop(e,None)
        return d
    __radd__ = __add__
    def __neg__(self):
        return P((e,5-c) for e,c in self.items())
    def __sub__(self, other):
        return self+(-lift(other))
    def __rsub__(self, other):
        return lift(other)+(-self)
    def __mul__(self, other):
        d = {}
        for (i,j,k),c in self.items():
            for (a,b,h),v in lift(other).items():
                e = i+a,j+b,k+h
                d[e] = (d.get(e,0)+c*v)%5
        return P((e,c) for e,c in d.items() if c)
    __rmul__ = __mul__
    def __pow__(self,n):
        if n<0:
            raise ValueError("negative exponent")
        if not n:
            return lift(1)
        if n==1:
            return self
        if n%5==0:
            return P((tuple(5*i for i in e),v) for e,v in (self**(n//5)).items())
        a = self**(n//2)
        return a*a*(self if n%2 else 1)

def lift(p):
    if isinstance(p,P):
        return p
    return P({(0,0,0):p%5}) if p%5 else P()

def mon(i,j,k,c=1):
    return P({(i,j,k):c%5}) if c%5 else P()

x,y,z = mon(1,0,0),mon(0,1,0),mon(0,0,1)

def der(p,i):
    d = P()
    for e,c in p.items():
        if e[i]%5:
            t = list(e)
            t[i] -= 1
            d[tuple(t)] = c*e[i]%5
    return d

def sub(p,a,b,c):
    return sum((v*a**i*b**j*c**k for (i,j,k),v in p.items()),P())

def deg(p):
    return max((sum(e) for e in p),default=-1000000)

def top(p,key=sum):
    h = max(map(key,p))
    return P((e,c) for e,c in p.items() if key(e)==h)

def minor(a,b,i,j):
    return der(a,i)*der(b,j)-der(a,j)*der(b,i)

def D(a,b):
    return max(deg(minor(a,b,i,j))+2 for i,j in ((0,1),(0,2),(1,2)))

def jac(a,b,c):
    return sum((der(a,i)*minor(b,c,(i+1)%3,(i+2)%3) for i in range(3)),P())

def chart(p,c):
    n = max(2*i+3*j for i,j,k in p)
    q = sum((v*x**(n-2*i-3*j)*(c+y)**(i+j) for (i,j,k),v in p.items()),P())
    return n,q

def trace(p,q):
    out = P()
    for e,c in p.items():
        if all(i%q==q-1 for i in e):
            out[tuple(i//q for i in e)] = c
    return out

def boundary(Q,m,q):
    n,r = divmod(q-1,m)
    return trace(x**(q-1)*y**r*Q**n*z**(q-1),q)

def inner(a,b):
    return sum(x*y for x,y in zip(a,b))

def solve(mat,rhs):
    n = len(rhs)
    a = [[F(q) for q in row]+[F(v)] for row,v in zip(mat,rhs)]
    for j in range(n):
        k = next((i for i in range(j,n) if a[i][j]),None)
        if k is None:
            return None
        a[j],a[k] = a[k],a[j]
        a[j] = [v/a[j][j] for v in a[j]]
        for i in range(n):
            if i!=j:
                a[i] = [s-a[i][j]*v for s,v in zip(a[i],a[j])]
    return [a[j][-1] for j in range(n)]

def separate(rows):
    # Enumerate affinely independent faces, looking for a closest-point supporting normal.
    d = len(rows[0])
    for r in range(1,min(d,len(rows))+1):
        for face in it.combinations(rows,r):
            b = face[0]
            vs = [tuple(i-j for i,j in zip(a,b)) for a in face[1:]]
            c = solve([[inner(u,v) for v in vs] for u in vs],[-inner(b,v) for v in vs])
            if c is None or min([1-sum(c)]+c)<0:
                continue
            n = [b[i]+sum((v[i]*t for v,t in zip(vs,c)),F(0)) for i in range(d)]
            norm = inner(n,n)
            if norm>0 and all(inner(n,a)>=norm for a in rows):
                den = math.prod(v.denominator for v in n)
                return tuple(int(den*v) for v in n)
    return None

def zetas(a,b,c):
    return a*b-a-b-c,a*b-F(5,4)*(a+b)-c/5

def grid():
    tags = {"i":set(),"ii":set()}
    n = 0
    for s in range(3,60,2):
        for a in range(2,100):
            for b in range(1,100):
                if math.gcd(a,b)!=1:
                    continue
                for direction,t in (("i",2*b),("ii",s*b)):
                    if not ((s-2)*a<t<s*a) or (direction=="i" and b<2):
                        continue
                    n += 1
                    if (a,b)==(2,1):
                        eq(direction,"ii","square branch")
                        continue
                    if a%5==0:
                        c = F(a+b) if direction=="i" else F(2*a,s)
                        if min(zetas(a,b,c))<0:
                            tags[direction].add((s,a,b))
                    else:
                        eq(5*((4*a-9)*t+(3*s-10)*a)>4*a*s,True,"5*N1")
                        if direction=="i" and (a-2)*b<a:
                            eq((s,a,b),(3,3,2),"remaining i")
                        if direction=="ii":
                            eq((a-2)*t+(s-2)*a>2*a,True,"N0")
    eq(tags,{"i":{(3,5,3)},"ii":{(3,5,2)}},"residuals")
    return n

def rep(d,h,u):
    out = []
    for digs in it.product(*(range(v) for v in h)):
        r = u-inner(d[1:],digs)
        if r%d[0]==0:
            out.append((r//d[0],)+digs)
    eq(len(out),1,"unique digit expansion")
    return out[0]

def det(a):
    if not a:
        return 1
    return sum((1 if j%2==0 else -1)*e*det([r[:j]+r[j+1:] for r in a[1:]]) for j,e in enumerate(a[0]) if e)

def signed_cols(rows):
    return [((-1)**j)*det([r[:j]+r[j+1:] for r in rows]) for j in range(len(rows)+1)]

def relations(ds):
    h,rows = [],[]
    for i in range(1,len(ds)):
        a = math.gcd(*ds[:i])//math.gcd(*ds[:i+1])
        digs = rep(ds[:i],h,a*ds[i])
        eq(min(digs)>=0,True,"polynomial carry")
        rows.append([-x for x in digs]+[a]+[0]*(len(ds)-i-1))
        h.append(a)
    return h,rows

def keys(f,g,steps):
    polys = [f,g]
    h = []
    for step in range(steps):
        d = list(map(deg,polys))
        a = math.gcd(*d[:-1])//math.gcd(*d)
        digs = rep(d[:-1],h,a*d[-1])
        v = lift(1)
        for p,i in zip(polys,digs):
            v = v*p**i
        lhs = polys[-1]**a
        l,r = top(lhs),top(v)
        if l.keys()!=r.keys() or len(l)!=1:
            raise Failure("not a dependent monomial")
        e = next(iter(l))
        coeff = l[e]*pow(r[e],3,5)%5
        nxt = lhs-coeff*v
        eq(deg(nxt)<a*d[-1],True,"leading cancellation")
        h.append(a)
        polys.append(nxt)
    return h,polys

def eqn(p):
    a = x**5+y
    b = x**3+z
    c = y+z**7
    return jac(c-sub(p,a,b,z),a,c),sub(der(p,1),a,b,z)*jac(a,b,c)

def lex(e):
    i,j,k = e
    return i+j+k,i,j

def nag(a,b,c):
    t = a*c+b*b
    return a-2*t*b-t*t*c,b+t*c,c

def gamma(u,v,g3,h):
    return D(u,h),D(u,g3),D(u,v)

def psexample():
    q2 = z**5+x*z**2+y
    q1 = z**21+4*z**7*q2+(z**3+2*x)
    u,v = z**35+q1,z**14+q2
    theta = x**2-y**5-2*y**4-y**3
    h = z+sub(theta,u,v,z)
    return u,v,h,theta

def scalar_bound(n,m,delta,d):
    return (n-5*m)*delta+m*d

def checkA():
    eq(minor(x+y,x+y,0,1),P(),"alternating minor")
    for p in (x**3+y**5+x*y+x*y**2, x**2+y**5+3*x*y**3+y,2*x*y**2):
        l,r = eqn(p)
        eq(bool(r),True,"nonvacuous determinant")
        eq(l,r,"Jacobian chain identity")
    for b,low,c in ((3,8,8),(2,4,F(11,3))):
        weights = [5*i+b*(j-1) for i in range(b) for j in range(1,5) if 5*i+b*j<5*b]
        eq(len(weights),len(set(weights)),"surviving derivative weights")
        eq(all(v>=low for v in weights if v>4*b-5),True,"integral jump")
        eq(low>=c,True,"critical endpoint")

def checkChart():
    cusp = y*y-x**3
    for p,n,m in ((cusp,6,1),(cusp**5+x**14,30,5),(x*cusp**2+y,14,2),(x*y,5,0)):
        N,Q = chart(p,1)
        eq(N,n,"virtual degree")
        j0 = min(j for i,j,k in Q if not i)
        eq(j0,m,"boundary contact")
        for s,u in ((2,1),(4,3),(3,0)):
            t = 1+u
            f,g = t*pow(s,2,5)%5,t*s%5
            eq(sub(Q,lift(s),lift(u),z),lift(pow(s,n,5))*sub(p,lift(f),lift(g),z),"torus chart value")
        if m:
            for q in ((5,25) if m<5 else (25,125)):
                # Keep one higher-S term for modest powers, use restriction for the large case.
                QQ = P((e,c) for e,c in Q.items() if q<125 or not e[0])
                b = boundary(QQ,m,q)
                eq(b.get((0,0,0),0),pow(Q[(0,m,0)],(q-1)//m,5),"trace boundary unit")
    # Nontrivial cusp parameter: c=3, lambda=2, 1-lambda*c=0.
    n,Q = chart(y*y-2*x**3,3)
    eq(Q,-2*y*(3+y)**2,"nontrivial chart parameter")
    eq(boundary(chart(cusp,1)[1],1,5),1+y,"whole chart output")
    f,g = x*x+y,x**3+z
    jj = minor(f,g,0,1)
    numerator = f**31*g**3*(f**3-g**2)**4*z**4*jj
    eq(trace(numerator,5),g*f**6*jj,"same trace in source; cleared by g^35")
    eq(trace(mon(24,49,74,3)+mon(24,48,74),25),mon(0,1,2,3),"iterated trace")
    eq(trace(trace(numerator,5),5),trace(numerator,25),"iterated source contraction")
    eq(5*(deg(trace(numerator,5))+3)<=deg(numerator)+3,True,"graded trace")
    eq(scalar_bound(6,1,1,D(f,g)),deg(g*g-f**3),"strong bound equality")
    eq(scalar_bound(11,1,1,D(f,g)),deg(f*g*(g*g-f**3)),"residual virtual weight")

def checkCone():
    rows = [(1,-31,2),(0,1,-103),(0,0,1),(2,-12,-400)]
    for arr in (rows,[(b,c,a) for a,b,c in rows]):
        n = separate(arr)
        eq(n is not None,True,"separator exists")
        eq(all(inner(n,v)>0 for v in arr),True,"strict separation")
    eq(separate([(1,1),(-2,-2)]),None,"zero in hull")

def checkLattice():
    cases = [[50,75,145,719],[50,75,145,720,715,700,677]]
    for d,hs in zip(cases,([2,5,5],[2,5,1,1,1,5])):
        h,L = relations(d)
        eq(h,hs,"wild indices")
        for i in range(1,len(d)):
            rows = [r[:i+1] for r in L[:i]]
            u = signed_cols(rows)
            eq(u,[v//math.gcd(*d[:i+1]) for v in d[:i+1]],"primitive minors")
            seen = set()
            for digs in it.product(*(range(v) for v in h[:i])):
                e = inner(d[1:i+1],digs)%d[0]
                eq(e not in seen,True,"distinct residue")
                seen.add(e)
            eq(len(seen)*math.gcd(*d[:i+1]),d[0],"exhaust residues")
        eq([j for j,v in enumerate(signed_cols(L)) if v%5],[len(d)-1],"only last column")
    eq(rep([10,15,24],[2,5],101),(-1,1,4),"conductor boundary")

def checkKeys():
    f = x**50+y
    for g,hs,ds in ((x**75+x**70+x**69+z,[2,5,5],[50,75,145,719,3594]),):
        h,p = keys(f,g,len(hs))
        eq(h,hs,"real wild chain")
        eq(list(map(deg,p)),ds,"real wild degrees")
    h,monster = keys(x**50+x*x+y,x**75+x**70+z,6)
    eq(h,[2,5,1,1,1,5],"real six-layer chain")
    eq(list(map(deg,monster)),[50,75,145,720,715,700,677,3380],"monster degrees")
    eq(top(monster[-1]),x**3375*y**5+x**3380,"terminal independent despite integral degree")
    for v in (1,2,4):
        f,g = x**(10*v)+y,x**(15*v)+x**(9*v)+z
        u = g*g-f**3
        V = u**5-2*f**12
        eq(top(u),2*x**(24*v),"first key")
        eq(top(V),mon(110*v,1,0,-24),"wild coefficient")
        eq(deg(V),4*deg(u)+5*v+D(f,g),"wild equality")
        eq(-24%5,1,"residue")
    f,g = x*x+y,x**3+z
    u = g*g-f**3
    eq(deg(u),deg(f*g),"commensurable last key")
    eq(top(u+f*g),2*x**4*y+x**5,"independent final initial")

def checkTerminal():
    a,b,c = nag(x,y,z)
    tops = [top(p,lex) for p in (a,b,c)]
    eq(tops,[4*x**2*z**3,x*z*z,z],"Nagata initials")
    t = a*c+b*b
    eq((a+2*t*b-t*t*c,b-t*c,c),(x,y,z),"inverse shear")
    E = [(2,3),(1,2),(0,1)]
    for a,b,c in it.permutations(E):
        eq(a in [(i*b[0]+j*c[0],i*b[1]+j*c[1]) for i in range(5) for j in range(5)],False,"semigroup")
        for u in (a,c,tuple(2*i for i in c)):
            eq(u[0]*b[1]!=u[1]*b[0],True,"SU3")
    u,v,h,theta = psexample()
    eq((deg(u),deg(v),deg(h)),(35,14,34),"ps sample")
    eq(jac(u,v,z),lift(2),"ps coordinates")
    a,b,d = gamma(u,v,z,h)
    py = sub(der(theta,1),u,v,z)
    px = sub(der(theta,0),u,v,z)
    eq(deg(px),35,"simple outer root")
    eq(a,deg(py)+d,"strict cofactor domination")
    eq(a>21 and b<a,True,"ps bound")
    eq(a,D(u-h,h), "gamma2 unchanged by shear")

def graph(rows,coeff,base):
    # Evaluate analytic jets and Jacobian of the graph constraints independently.
    n = len(rows)
    val = list(base)
    jets = [(1,0),(0,1)]
    B = []
    for i,(row,c) in enumerate(zip(rows,coeff),1):
        a = row[i]
        ex = [-v for v in row[:i]]
        def prod(digs):
            return math.prod(pow(t,b,5) for t,b in zip(val,digs))
        grad = []
        for j,b in enumerate(ex):
            grads = [t-int(l==j) for l,t in enumerate(ex)]
            grad.append(-c*b*prod(grads) if b else 0)
        grad.append(a*pow(val[i],a-1,5))
        jets.append(tuple(sum(t*w[k] for t,w in zip(grad,jets))%5 for k in (0,1)))
        val.append((pow(val[i],a,5)-c*prod(ex))%5)
        B.append(grad+([-1]+[0]*(n-i-1) if i<n else []))
    minors = signed_cols(B)
    A,C = jets[-1]
    for j,(p,q) in enumerate(jets[:-1]):
        eq(minors[j]%5,(C*p-A*q)%5,"graph bracket sign")

def checkGraph():
    d = [50,75,145,720,715,700,677]
    for i in range(2,len(d)+1):
        h,L = relations(d[:i])
        for base in it.product(range(5),repeat=2):
            graph(L,[1,2,4,2,1,3][:i-1],base)

def cusp_order(p):
    N = max(2*i+3*j for i,j,k in p)
    p = P((e,v) for e,v in p.items() if 2*e[0]+3*e[1]==N)
    m = 0
    while p:
        a = P(p)
        q = P()
        while a:
            i,j,k = max(a,key=lambda e:(e[1],e[0]))
            if j<2:
                break
            t = mon(i,j-2,0,a[(i,j,k)])
            q = q+t
            a = a-t*(y*y-x**3)
        if a:
            return m
        m += 1
        p = q
    raise Failure("zero polynomial in valuation")

def checkNormal():
    C = y*y-x**3
    B = C**5-2*x**12
    for s in (1,2,5,10,15,25):
        p = x*x*y*B**(s//5)*C**(s%5)+1
        eq(cusp_order(p),s,"exact virtual multiplicity")
        n,Q = chart(p,1)
        eq(min(j for i,j,k in Q if i==0),s,"chart agrees with monic division")
    # The extremal normal-form digit term keeps its free X,Y factors in the strong bound.
    f,g = x*x+y,x**3+z
    actual = g*g-f**3
    for a,b,m in it.product(range(4),range(2),range(1,7)):
        p = x**a*y**b*C**m + 1
        n = 2*a+3*b+6*m
        eq(cusp_order(p),m,"normal digit contact")
        eq(deg(f**a*g**b*actual**m+1),scalar_bound(n,m,1,D(f,g)),"free digits give strong bound")
    # Same virtual level; division of its lowest C-power leaves one nonzero cusp monomial.
    eq(cusp_order(x**3*C**4+C**5+1),4,"mixed top layer")

def checkGrid():
    eq(zetas(7,3,F(10)),(F(1),F(13,2)),"rectangle corner")
    eq(grid(),14385,"all directed coprime candidates")

# Each variant changes a working function and has to reach a failed mathematical equality.
# Syntax errors, division by zero, missing files and other crashes are not accepted as kills.
variants = [
    (jac,"der(a,i)*minor","-der(a,i)*minor",checkTerminal),
    (minor,"-der(a,j)*der(b,i)","+der(a,j)*der(b,i)",checkA),
    (der,"c*e[i]%5","c%5",checkA),
    (eqn,"c-sub(p,a,b,z)","c+sub(p,a,b,z)",checkA),
    (eqn,"der(p,1)","der(p,0)",checkA),
    (chart,"(i+j)","(i+2*j)",checkChart),
    (chart,"(c+y)","(c-y)",checkChart),
    (chart,"n-2*i-3*j","n-2*i-2*j",checkChart),
    (trace,"i%q==q-1","i%q==0",checkChart),
    (trace,"tuple(i//q for i in e)","tuple((i+1)//q for i in e)",checkChart),
    (boundary,"y**r","y**0",checkChart),
    (boundary,"Q**n","Q**(n+1)",checkChart),
    (boundary,"z**(q-1)","z**q",checkChart),
    (boundary,"divmod(q-1,m)","divmod(q,m)",checkChart),
    (separate,"norm>0","norm>=0",checkCone),
    (separate,"inner(n,a)>=norm","inner(n,a)<=norm",checkCone),
    (rep,"(r//d[0],)","(abs(r//d[0]),)",checkLattice),
    (signed_cols,"((-1)**j)","1",checkLattice),
    (signed_cols,"r[:j]+r[j+1:]","r[1:]",checkLattice),
    (relations,"[-x for x in digs]","[x for x in digs]",checkLattice),
    (keys,"lhs-coeff*v","lhs+coeff*v",checkKeys),
    (keys,"3,5)%5","2,5)%5",checkKeys),
    (D,"+2 for","+1 for",checkKeys),
    (lex,"i+j+k,i,j","i+j+k,j,i",checkTerminal),
    (nag,"b+t*c","b-t*c",checkTerminal),
    (gamma,"D(u,h),D(u,g3)","D(u,g3),D(u,h)",checkTerminal),
    (gamma,"D(u,v)","D(u,v)+1",checkTerminal),
    (psexample,"-2*y**4-y**3","-2*y**4+y**3",checkTerminal),
    (scalar_bound,"n-5*m","n-4*m",checkChart),
    (graph,"([-1]+","([1]+",checkGraph),
    (graph,"(C*p-A*q)","(A*q-C*p)",checkGraph),
    (cusp_order,"2*e[0]+3*e[1]==N","2*e[0]+3*e[1]<=N",checkNormal),
    (grid,"range(3,60,2)","range(3,58,2)",checkGrid),
    (zetas,"-c/5","+c/5",checkGrid),
]

def poison():
    env = globals()
    for fn,old,new,oracle in variants:
        src = inspect.getsource(fn)
        eq(src.count(old),1,"unique mutation site "+fn.__name__)
        ns = {}
        exec(compile(src.replace(old,new),"<algebra-mutant>","exec"),env,ns)
        env[fn.__name__] = ns[fn.__name__]
        try:
            oracle()
        except Failure:
            pass
        else:
            raise Failure("surviving mutant "+fn.__name__+" "+old)
        finally:
            env[fn.__name__] = fn

def hygiene():
    src = Path(__file__).read_bytes()
    eq(b"\r" in src or src.startswith(b"\xef\xbb\xbf"),False,"LF no BOM")
    eq(max(map(len,src.splitlines()))<=240,True,"line width")
    tree = ast.parse(src.decode(),feature_version=(3,9))
    for v in ast.walk(tree):
        eq(v.__class__.__name__ in ("Assert","Match"),False,"control syntax")
        eq(isinstance(v,ast.Constant) and type(v.value).__name__=="float",False,"floating literal")
        eq(isinstance(v,ast.Attribute) and v.attr=="bit_count",False,"3.10 method")
        if isinstance(v,ast.BinOp) and isinstance(v.op,ast.Pow):
            eq(isinstance(v.right,ast.UnaryOp) and isinstance(v.right.op,ast.USub),False,"negative exponent")
    eq(all(k in inspect.getsource(main).splitlines()[1+i] for i,k in enumerate(("stdout.reconfigure","stderr.reconfigure"))),True,"streams")

def primary(path):
    data = Path(path).read_bytes()
    eq((len(data),hashlib.sha256(data).hexdigest()),(197249,"0b2d5e0682d6c9b80d9648d79c9aeaa1e72e32be0e2fcdcfeadcafb6ce08e8b6"),"exact source")
    lines = data.decode("utf-8").splitlines()
    eq(len(lines),7571,"TeX line count")
    for i in (7146,7165,7173,7189,7223):
        eq(r"\mathcal{D}(f_1,f_3)" in lines[i-1],True,"source (before correction)")
    eq("(e)" in lines[7231] and "(f)" in lines[7226],True,"cross-branch reference")
    eq(r"\not\approx f_i$" in lines[7239] and r"\not\approx f_i^{\w }" in lines[4263],True,"initial on right")

def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    hygiene()
    for f in (checkA,checkGrid,checkChart,checkCone,checkLattice,checkGraph,checkNormal,checkKeys,checkTerminal):
        f()
    poison()
    if len(sys.argv)>1:
        primary(sys.argv[1])
        print("TeX: 7571 lines; version fingerprint and seven correction anchors match")
    print("A: Jacobian and 14385 directed candidates, odd s=3..59, coprime a,b<=99")
    print("B/I: chart, two-coordinate trace, q=5,25,125, rational separation")
    print("B/II: actual index chains 2,5,5 and 2,5,1,1,1,5; minors, graph, carries, terminal initial")
    print("Nagata: inverse, six orders; ps: actual weighted differential comparison")
    print("PASS: %d/%d destructive source variants rejected by mathematical oracles" % (len(variants),len(variants)))

if __name__=="__main__":
    main()
