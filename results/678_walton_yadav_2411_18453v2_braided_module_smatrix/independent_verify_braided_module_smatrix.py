"""Independent finite models for the framed copairing. Reader: run also with --mutate."""
import ast
from fractions import Fraction as Q
from functools import lru_cache
from itertools import permutations, product
from pathlib import Path
import sys

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")


class Bad(Exception):
    pass


def ck(ok, tag):
    if not ok:
        raise Bad(tag)


def field(poly):
    """Q[z]/(monic Phi); inverse by rational linear equations, not complex approximations."""
    d = len(poly)

    @lru_cache(None)
    def times(a, b):
        c = [0] * (2 * d - 1)
        for i, u in enumerate(a):
            for j, v in enumerate(b):
                if u and v:
                    c[i + j] += u * v
        for k in range(len(c) - 1, d - 1, -1):
            for i, p in enumerate(poly):
                c[k-d+i] -= p * c[k]
        return tuple(c[:d])

    @lru_cache(None)
    def invert(v):
        cols = [times(v, tuple(int(i == j) for i in range(d))) for j in range(d)]
        a = [list(row) + [int(i == 0)] for i, row in enumerate(zip(*cols))]
        for i in range(d):
            j = next(j for j in range(i, d) if a[j][i])
            a[i], a[j] = a[j], a[i]
            a[i] = [Q(x, a[i][i]) for x in a[i]]
            for j in range(d):
                if i != j:
                    a[j] = [u - a[j][i]*v0 for u, v0 in zip(a[j], a[i])]
        return tuple(row[-1] for row in a)

    class E:
        __slots__ = ("v",)

        def __init__(self, x=0):
            self.v = x.v if isinstance(x, E) else (x if isinstance(x, tuple) else (x,) + (0,)*(d-1))

        def __add__(self, b):
            return E(tuple(x+y for x, y in zip(self.v, E(b).v)))

        __radd__ = __add__

        def __neg__(self):
            return E(tuple(-x for x in self.v))

        def __sub__(self, b):
            return self + (-E(b))

        def __rsub__(self, b):
            return E(b) + (-self)

        def __mul__(self, b):
            return E(times(self.v, E(b).v))

        __rmul__ = __mul__

        def __pow__(self, n):
            if n < 0:
                return E(invert(self.v)) ** (-n)
            if n == 0:
                return E(1)
            x = self ** (n // 2)
            return x*x*self if n % 2 else x*x

        def __eq__(self, b):
            return self.v == E(b).v

        def __bool__(self):
            return any(self.v)

    return E, E((0, 1) + (0,)*(d-2))


def red(a, n):
    a = [list(row) for row in a]
    p = []
    for j in range(n):
        i = len(p)
        k = next((k for k in range(i, len(a)) if a[k][j]), None)
        if k is None:
            continue
        a[i], a[k] = a[k], a[i]
        v = a[i][j] ** -1 if not isinstance(a[i][j], int) else Q(1, a[i][j])
        a[i] = [x*v for x in a[i]]
        for k in range(len(a)):
            if i != k:
                a[k] = [x-a[k][j]*y for x, y in zip(a[k], a[i])]
        p.append(j)
    return a, p


def null(a, n):
    r, p = red(a, n)
    vs = []
    for j in range(n):
        if j not in p:
            v = [int(i == j) for i in range(n)]
            for i, k in enumerate(p):
                v[k] = -r[i][j]  # M01
            vs.append(v)
    return vs


def dot(u, v):
    return sum((x*y for x, y in zip(u, v)), 0)


def model(name, full, omega, dual, center, want):
    m, n = len(full), len(dual)
    ck(all(row[0] == 1 for row in full), "unit column")
    ck(all(omega[a][i] == full[a][dual[i]] for a in range(m) for i in range(n)), "dual coordinates")
    ck(all(dual[dual[i]] == i for i in range(n)), "duality")
    k = null(omega, n)
    rank = n-len(k)
    ck(rank == want and all(dot(row, v) == 0 for v in k for row in omega), "kernel")
    ck(len(red(k, n)[1]) == len(k), "kernel independent")
    tr = [[row[i] for i in center] for row in full]
    ck(len(red(tr, len(center))[1]) == 1 and all(v == tr[0] for v in tr), "framed transparent")
    non = [i for i in range(n) if i not in center]
    dif = [[r[i]-full[0][i] for i in non] for r in full[1:]]  # M02
    ck(1+len(red(dif, len(non))[1]) == rank, "difference rank")
    coords = []
    for j in center[1:]:
        w = [int(i == j) for i in range(n)]
        w[0] = -full[0][j]  # M03
        coords.append(w)
    for z in null(dif, len(non)):
        w = [0]*n
        for i, v in zip(non, z):
            w[i] = v
        w[0] = -sum(full[0][i]*w[i] for i in non)
        coords.append(w)
    reordered = [[w[i] for i in dual] for w in coords]
    ck(all(dot(v, row) == 0 for v in reordered for row in omega), "lifted kernel")
    ck(len(red(reordered, n)[1]) == n-rank, "kernel spans")
    # Dual of the claimed cokernel: transpose of row differences sends annihilator to left kernel.
    dtrans = [[r[j] for r in dif] for j in range(len(non))]
    l = [[-sum(v)] + v for v in null(dtrans, m-1)]  # M04
    ck(len(red(l, m)[1]) == m-rank and all(dot(col, v) == 0 for col in zip(*omega) for v in l), "cokernel")
    ck((m == rank == n) == (len(center) == 1), "weak criterion")
    ck((len(center) == m == 1) == (n == 1), "fixed criterion")
    return "%s %dx%d r%d ker%d coker%d T%d L1" % (name, m, n, rank, n-rank, m-rank, len(center))


def pointed(n, typ, hstep, ch, want):
    # hstep is index [P:H]; quotient addition is modulo hstep.
    E, z = field({1: (1, 0), 2: (1, 0), 3: (1, 1), 4: (1, 0)}[n])
    root = z if n in (3, 4) else E(-1) if n == 2 else E(1)
    def c(i, j):
        if typ == "semion":
            return z ** (i*j)  # M05
        return root ** (i*j) if typ != "symmetric" else E(1)
    def assoc(i, j, k):
        return E(-1 if typ == "semion" and i*j*k else 1)
    P = range(n)
    b = lambda i, j: c(i, j)*c(j, i)
    t = [i for i in P if all(b(i,j) == 1 for j in P)]
    for a,b0,c0,d in product(P,repeat=4):
        w = assoc
        ck(w(b0,c0,d)*w(a,(b0+c0)%n,d)*w(a,b0,c0) == w((a+b0)%n,c0,d)*w(a,b0,(c0+d)%n), "pentagon")
    for i,j,k in product(P,repeat=3):
        ck(assoc(j,k,i)*c(i,(j+k)%n)*assoc(i,j,k) == c(i,k)*assoc(j,i,k)*c(i,j), "hexagon one")
        ck(c((i+j)%n,k)*assoc(i,k,j) == assoc(k,i,j)*c(i,k)*c(j,k)*assoc(i,j,k), "hexagon two")
    ck(all(i in t for i in range(0,n,hstep)), "subgroup radical")
    e = lambda i,a: root**(ch*i)*b(i,a)
    for i,j,a in product(P,P,range(hstep)):
        ck(e((i+j)%n,a) == e(i,a)*e(j,a), "module tensor axiom")
        ck(e(i,(j+a)%hstep) == b(i,j)*e(i,a), "module translation")
    full = [[root**(ch*i)*c(i,a)*c(a,i) for i in P] for a in range(hstep)]
    # Outer line i, inner line -i. On a pointed summand all cup and cap scalars cancel.
    d = [(-i)%n for i in P]  # M06
    om = [[e((-x)%n,a) for x in P] for a in range(hstep)]
    return model("%s-C%d-Q%d"%(typ,n,hstep), full, om, d, t, want)


def fusion(kind):
    fib = kind == "Fibonacci"
    E,z = field((1,1,1,1) if fib else (1,0,0,0,0,0,0,0))
    labels = range(2 if fib else 3)
    top = labels[-1]
    dim = [E(1), 1+z+z**4] if fib else [E(1), E(1), z**2+z**14]
    t = dim[top]**-1
    theta = [E(1),z**2] if fib else [E(1),E(-1),z]
    def fus(a,b):
        if a == 0 or b == 0:
            return [a+b]
        if a == b == top:
            return [0,1]  # M07
        return [0 if a == b else top]
    def r(a,b,p):
        if a == 0 or b == 0:
            return E(1)
        if fib:
            return z**3 if p == 0 else -z**4  # M08
        if a == b == top:
            return z**15 if p == 0 else z**3  # M09
        return E(-1) if a == b else -(z**4)  # M10
    def f(a,b,c,d,i,j):
        if a == b == c == d == top:
            if fib:
                return [[t,E(1)],[t,-t]][i][j]  # M11
            return t * (-1 if i == j == 1 else 1)  # M12
        return E(-1 if not fib and (a,b,c,d) in [(1,2,1,2),(2,1,2,1)] else 1)
    def root(x):
        return x[2] if isinstance(x,tuple) else x
    def local(tree, act):
        A,B,d = tree
        if act == "b":
            return [((B,A,d),r(root(A),root(B),d))]
        if act == "r":
            U,V,i = A
            W = B
        else:
            V,W,i = B
            U = A
        a,b,c = map(root,(U,V,W))
        if act == "r":
            return [((U,(V,W,j),d),f(a,b,c,d,i,j)) for j in fus(b,c) if d in fus(a,j)]
        return [(((U,V,j),W,d),f(a,b,c,d,i,j)) for j in fus(a,b) if d in fus(j,c)]
    def move(tree, path, act):
        if not path:
            return local(tree, act)
        i = int(path[0])
        out = []
        for sub, wt in move(tree[i],path[1:],act):
            v = list(tree)
            v[i] = sub
            out.append((tuple(v),wt))
        return out
    def walk(tree, steps):
        s = {tree:E(1)}
        for step in steps.split():
            v = {}
            for tree,coef in s.items():
                for p,w in move(tree,step[:-1],step[-1]):
                    v[p] = v.get(p,0)+coef*w
            s = {p:w for p,w in v.items() if w}
        return s
    for a,b,c in product(labels,repeat=3):
        for i in fus(a,b):
            for j in fus(i,c):
                v = ((a,b,i),c,j)
                ck(walk(v,"r l") == {v:E(1)}, "F inverse")
                ck(walk(v,"b") == walk(v,"r 1b l 0b r"), "braid right")
                for d in labels:
                    for k in fus(j,d):
                        w = (v,d,k)
                        ck(walk(w,"r r") == walk(w,"0r r 1r"), "fusion pentagon")
        for i in fus(b,c):
            for j in fus(a,i):
                v = (a,(b,c,i),j)
                ck(walk(v,"b") == walk(v,"l 0b r 1b l"), "braid left")
    full, om = [], []
    for a in labels:
        row, o = [], []
        for x in labels:
            channels = fus(x,a)
            bal = [theta[p]*(theta[a]*theta[x])**-1 for p in channels]  # M13
            ck(all(r(a,x,p)*r(x,a,p) == b for p,b in zip(channels,bal)), "balancing")
            row.append(sum(dim[p]*b for p,b in zip(channels,bal))*(dim[a]*dim[x])**-1)  # M14
            # Select the unit channel of (x x*) in total a; recouple, braid inner pair twice, recouple back.
            initial = ((x,x,0),a,a)
            o.append(walk(initial,"r 1b 1b l").get(initial,E(0)))  # M15
        full.append(row)
        om.append(o)
    center = [x for x in labels if all(r(a,x,p)*r(x,a,p)==1 for a in labels for p in fus(a,x))]
    un = [[w*dim[a]*dim[x] for x,w in enumerate(row)] for a,row in enumerate(full)]
    if fib:
        ck(un == [[1,dim[1]],[dim[1],-1]],"Fibonacci unnormalized")
        ck(un[0][0]*un[1][1]-un[1][0]*un[0][1] == -2-dim[1],"Fibonacci determinant")
    else:
        ck([[dot(row,col) for col in zip(*un)] for row in un] ==
           [[4*int(i==j) for j in labels] for i in labels],"Ising square")
    return model(kind,full,om,list(labels),center,len(labels))

def symgroup():
    G = list(permutations(range(3)))
    one = G[0]
    def mul(g,h):
        return tuple(g[h[i]] for i in range(3))
    def inv(g):
        return tuple(g.index(i) for i in range(3))
    def conj(g,h):
        return mul(mul(g,h),inv(g))
    E,z = field((1,1))
    def sign(g):
        return (-1)**sum(g[i] > g[j] for i in range(3) for j in range(i+1,3))
    def standard(g,i,j):
        return int(g[j] == i)-int(g[2] == i)  # M16
    def rep(g,k):
        if k == 2:
            return [[E(standard(g,i,j)) for j in range(2)] for i in range(2)]
        return [[E(sign(g) if k else 1)]]
    def diagtr(a):
        return sum(row[i] for i,row in enumerate(a))
    signs = {g:sign(g) for g in G}
    for g,h in product(G, repeat=2):
        for k in range(3):
            ag,ah,agh = rep(g,k),rep(h,k),rep(mul(g,h),k)
            ck([[dot(u,v) for v in zip(*ah)] for u in ag] == agh,"representation")
    trans = next(g for g in G if signs[g]<0)
    rot = next(g for g in G if g!=one and signs[g]>0)
    def fiber(g):
        return [diagtr(rep(g,k))*Q(1,len(rep(g,k))) for k in range(3)]  # M17
    # Compare the cup pairing on a dual vector space against independent permutation characters.
    def char(g,k):
        if k == 2:
            return sum(i == g[i] for i in range(3))-1
        return signs[g] if k == 1 else 1
    dimr = [1,1,2]
    globalg = [fiber(g) for g in [one,trans,rot]]
    ck(globalg[0] == [1,1,1] and globalg[1] == [1,-1,0] and globalg[2] == [1,1,Q(-1,2)],"framed S3")
    ck(len(red(globalg,3)[1]) == 3, "component table")
    res = []
    for tag,g in [("id",one),("trans",trans),("rot",rot)]:
        om = [[diagtr(rep(inv(g),i))*Q(1,dimr[i]) for i in range(3)]]
        fu = [[E(Q(char(g,i),dimr[i])) for i in range(3)]]
        res.append(model("RepS3-fiber-"+tag,fu,om,list(range(3)),list(range(3)),1))
    fu = [[E(1) for a in dimr] for b in dimr]
    om = [[sum(Q(1,di) for k in range(di)) for di in dimr] for da in dimr]
    res.append(model("RepS3-regular",fu,om,list(range(3)),list(range(3)),1))

    # A D(G)-simple is a G-equivariant bundle on a conjugacy class: induce a centralizer representation.
    # Matrices use the image of basis vector j in column j.
    def induce(g,k):
        cl = sorted({conj(h,g) for h in G})
        tr = {u:next(h for h in G if conj(h,g)==u) for u in cl}
        d = 2 if g==one and k==2 else 1
        bas = list(product(cl,range(d)))
        grade = [u for u,i in bas]
        act = {}
        for h in G:
            a = [[E(0) for j in bas] for i in bas]
            for j,(u,b) in enumerate(bas):
                v = conj(h,u)
                s = mul(mul(inv(tr[v]),h),tr[u])  # M18
                ck(conj(s,g)==g,"centralizer transport")
                if g==one:
                    sub = rep(s,k)
                elif g==trans:
                    sub = [[E((-1)**(k*int(s!=one)))]]
                else:
                    exponent = [one,rot,mul(rot,rot)].index(s)
                    sub = [[z ** (k*exponent)]]  # M19
                for a0 in range(d):
                    a[bas.index((v,a0))][j] = sub[a0][b]
            act[h] = a
        for x,y in product(G,repeat=2):
            ck([[dot(u,v) for v in zip(*act[y])] for u in act[x]] == act[mul(x,y)],"induction")
        return grade,act
    mods = [induce(g,k) for g,sz in [(one,3),(trans,2),(rot,3)] for k in range(sz)]
    ck(sum(len(g)**2 for g,m in mods)==36,"double dimension")
    def dualize(M):
        gg,act = M
        return [inv(g) for g in gg],{h:list(zip(*act[inv(h)])) for h in G}
    def gtrace(M,g,h):
        gg,act = M
        return sum(act[h][i][i] for i,u in enumerate(gg) if u==g)
    def fingerprint(M):
        return [gtrace(M,g,h) for g in G for h in G if mul(g,h)==mul(h,g)]
    fps = [fingerprint(M) for M in mods]
    ck(all(fps.count(p) == 1 for p in fps),"distinct induced simples")
    dual = [fps.index(fingerprint(dualize(M))) for M in mods]
    def hopf(X,A):
        u = sum(gtrace(X,g,h)*gtrace(A,h,g) for g in G for h in G if mul(g,h)==mul(h,g))
        return u*Q(1,len(X[0])*len(A[0]))  # M20
    def monod(X,A):
        gx,mx = X
        ga,ma = A
        plain = True
        out = [[E(0) for j in ga] for i in ga]
        for i,g in enumerate(gx):
            for j,h in enumerate(ga):
                for ii in range(len(gx)):
                    for jj in range(len(ga)):
                        coef = mx[conj(g,h)][ii][i]*ma[g][jj][j]  # M21
                        plain = plain and (coef==int(ii==i and jj==j))
                        if ii==i:
                            out[jj][j] += coef*Q(1,len(gx))  # M22
        val = out[0][0]
        ck(all(t==val*int(i==j) for i,row in enumerate(out) for j,t in enumerate(row)),"Schur partial")
        return val,plain
    ans = [[monod(dualize(X),A) for X in mods] for A in mods]
    fu = [[hopf(X,A) for X in mods] for A in mods]
    om = [[v for v,b in row] for row in ans]
    tset = [dual[i] for i in range(8) if all(row[i][1] for row in ans)]
    res.append(model("D(S3)",fu,om,dual,tset,8))
    return res


def points():
    # Obstruct a one-object pointed module before treating a fiber functor as a braided module.
    # For C3 the monoidal fiber functor exists. For the semion even its associator obstructs it.
    for cfg in [(3,"strict",1,0,1),(2,"semion",1,0,1)]:
        try:
            pointed(*cfg)
        except Bad as exc:
            ck(str(exc)=="subgroup radical","wrong fiber obstruction")
        else:
            raise Bad("modular pointed fiber")
    return [pointed(*cfg) for cfg in [(1,"symmetric",1,0,1),(2,"semion",2,0,2),
                                      (2,"strict-sVec",2,0,1),(2,"strict-sVec",1,1,1),
                                      (3,"strict",3,1,3),(4,"strict",2,1,2),(4,"strict",4,0,2)]]


def suite():
    return points()+symgroup()+[fusion("Ising-TY"),fusion("Fibonacci")]


def mutate(src):
    # Each actual source line encodes model data or arithmetic, never a success counter.
    recipes = [
        (1,"-r[i][j]","r[i][j]","points"),
        (2,"r[i]-full[0][i]","r[i]+full[0][i]","points"),
        (3,"-full[0][j]","full[0][j]","points"),
        (4,"-sum(v)","sum(v)","points"),
        (5,"i*j","2*i*j","points"),
        (6,"(-i)%n","i%n","points"),
        (7,"[0,1]","[1]","fusion"),
        (8,"z**3","z**2","fib"),
        (9,"z**15","z**14","fusion"),
        (10,"-(z**4)","z**2","fusion"),
        (11,"[t,-t]","[-t,-t]","fib"),
        (12,"else 1","else -1","fusion"),
        (13,"theta[x]","theta[x]**2","fusion"),
        (14,"dim[a]*dim[x]","dim[x]","fusion"),
        (15,"r 1b 1b l","r 1b l","fusion"),
        (16,"-int(g[2] == i)","+int(g[2] == i)","symgroup"),
        (17,"Q(1,len(rep(g,k)))","Q(1,1)","symgroup"),
        (18,"inv(tr[v])","inv(tr[u])","symgroup"),
        (19,"k*exponent","0*exponent","symgroup"),
        (20,"len(X[0])*len(A[0])","len(X[0])","symgroup"),
        (21,"ma[g][jj][j]","ma[one][jj][j]","symgroup"),
        (22,"Q(1,len(gx))","Q(1,1)","symgroup"),
    ]
    for i,old,new,test in recipes:
        lines = src.splitlines()
        idx, = [j for j,l in enumerate(lines) if l.endswith("# M%02d"%i)]
        ck(lines[idx].count(old)==1,"invalid mutation recipe %d"%i)
        lines[idx] = lines[idx].replace(old,new)
        ns = {"__name__":"alternative"}
        exec(compile("\n".join(lines),"<one-line alternative>","exec"),ns)
        try:
            if test in ("fusion","fib"):
                ns["fusion"]("Ising-TY" if test=="fusion" else "Fibonacci")
            else:
                ns[test]()
        except ns["Bad"] as err:
            print("M%02d detected: %s"%(i,err))
        else:
            raise Bad("undetected M%02d"%i)
    print("all %d independent mathematical source mutations rejected"%len(recipes))


def main():
    raw = Path(__file__).read_bytes()
    src = raw.decode("ascii")
    ck(b"\r" not in raw and raw.endswith(b"\n") and max(map(len,src.splitlines()))<=115,"encoding/width")
    tree = ast.parse(src)
    ck(not any(isinstance(o,(ast.Assert,ast.Div)) for o in ast.walk(tree)),"check grammar")
    ck(not any(isinstance(o,ast.Constant) and type(o.value).__name__=="float" for o in ast.walk(tree)),"exact")
    for row in suite():
        print(row)
    ck(sys.argv[1:] in ([],["--mutate"]),"usage")
    # Intentionally run the same adversarial suite under both invocations; no lighter default path.
    mutate(src)


if __name__ == "__main__":
    main()
