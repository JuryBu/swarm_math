import itertools
import sys
from collections import Counter, deque
from functools import lru_cache

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def need(ok, msg):
    if not ok:
        raise ValueError(msg)


class Field:
    def __init__(self, q):
        mods = {4: (2, [1, 1]), 8: (2, [1, 1, 0]), 9: (3, [1, 0]),
                16: (2, [1, 1, 0, 0]), 25: (5, [2, 0]), 27: (3, [1, 2, 0]),
                49: (7, [1, 0]), 81: (3, [2, 1, 0, 0]), 121: (11, [1, 0]), 125: (5, [1, 1, 0]),
                169: (13, [2, 0]), 243: (3, [1, 2, 0, 0, 0]), 289: (17, [3, 0]),
                343: (7, [2, 0, 0]), 361: (19, [1, 0])}
        p, mod = mods.get(q, (q, [0]))
        self.p, self.q = p, q
        f = len(mod)
        self.f = f
        def digits(a):
            return [(a // (p ** i)) % p for i in range(f)]
        def val(a):
            return sum((v % p) * p ** i for i, v in enumerate(a))
        def mult(a, b):
            d = [0] * (2 * f - 1)
            for i, x in enumerate(a):
                for j, y in enumerate(b):
                    d[i + j] += x * y
            for k in range(2 * f - 2, f - 1, -1):
                for j, x in enumerate(mod):
                    d[k - f + j] -= d[k] * x
            return val(d[:f])
        ds = list(map(digits, range(q)))
        if f == 1:
            self.add = [[(a + b) % p for b in range(q)] for a in range(q)]
            self.mul = [[(a * b) % p for b in range(q)] for a in range(q)]
        else:
            self.add = [[val([i + j for i, j in zip(a, b)]) for b in ds] for a in ds]
            self.mul = [[mult(a, b) for b in ds] for a in ds]
        self.neg = [r.index(0) for r in self.add]
        self.inv = [0] + [r.index(1) for r in self.mul[1:]]
        self.sq = {self.mul[x][x] for x in range(1, q)}


class Group:
    def __init__(self, q):
        self.F = f = Field(q)
        self.one = (1, 0, 0, 1)
        self.v = [(a, b, c, d) for k in range(4)
                  for h in itertools.product(range(q), repeat=3-k)
                  for a, b, c, d in [(0,) * k + (1,) + h]
                  if self.det((a, b, c, d))]
        self.els = {a for a in self.v if self.det(a) in f.sq}
        self.iv = [a for a in self.v if a in self.els and a != self.one and self.trace(a) == 0]
        need(len(self.els) * (2 if q % 2 else 1) == q * (q*q - 1), "group size")

    def det(self, x):
        a, b, c, d = x
        f = self.F
        return f.add[f.mul[a][d]][f.neg[f.mul[b][c]]]

    def trace(self, x):
        return self.F.add[x[0]][x[3]]

    def norm(self, v):
        f = self.F
        t = f.inv[next(x for x in v if x)]
        return tuple(f.mul[t][x] for x in v)

    def prod(self, a, b):
        return self.norm(self.raw(a, b))

    def raw(self, a, b):
        f = self.F
        m, s = f.mul, f.add
        x, y, z, w = a
        e, h, i, j = b
        return (s[m[x][e]][m[y][i]], s[m[x][h]][m[y][j]],
                s[m[z][e]][m[w][i]], s[m[z][h]][m[w][j]])

    def inverse(self, a):
        x, y, z, w = a
        n = self.F.neg
        return self.norm((w, n[y], n[z], x))

    def gen(self, gs):
        seen = {self.one}
        todo = [self.one]
        while todo:
            x = todo.pop()
            for g in gs:
                y = self.prod(x, g)
                if y not in seen:
                    seen.add(y)
                    todo.append(y)
        return seen

    @lru_cache(maxsize=32000)
    def side(self, a, b):
        k = self.prod(a, b)
        w = self.one
        rs = []
        while True:
            rs.append(w)
            w = self.prod(w, k)
            if w == self.one:
                break
        S = {self.prod(w, a) for w in rs}
        n = len(rs)
        if n % 2 == 0:
            S.add(rs[n // 2])
        return n, frozenset(S)

    def data(self, t):
        A, B, C = t
        sides = [self.side(A, B), self.side(B, C), self.side(C, A)]
        sets = [s for n, s in sides]
        obstruct = any(self.prod(x, y) in sets[2] for x in sets[0] for y in sets[1] if x != y)
        return tuple(n for n, s in sides), not obstruct

    def noncol(self, t):
        f = self.F
        a, b, c = [(x[0], x[1], x[2]) for x in t]
        def term(i, j, k):
            return f.mul[a[i]][f.mul[b[j]][c[k]]]
        u = f.add[term(0, 1, 2)][f.add[term(1, 2, 0)][term(2, 0, 1)]]
        v = f.add[term(2, 1, 0)][f.add[term(0, 2, 1)][term(1, 0, 2)]]
        return u != v

def fp(f, a):
    x = 1
    for i in range(f.p):
        x = f.mul[x][a]
    return x


def lift(g, t):
    f = g.F
    i = next(x for x in range(1, f.q) if f.mul[x][x] == f.inv[g.det(t)])
    return tuple(f.mul[i][z] for z in t)


def signed(g, T):
    f = g.F
    a,b,c = (g.trace(g.raw(T[i], T[(i+1) % 3])) for i in range(3))
    r = []
    for k in range(f.f):
        r.extend([(a,b,c),(f.neg[a],f.neg[b],c),(a,f.neg[b],f.neg[c]),(f.neg[a],b,f.neg[c])])
        a,b,c = fp(f,a),fp(f,b),fp(f,c)
    return min(r)


def symmetry(g,t):
    T=tuple(lift(g,a) for a in t)
    sig=signed(g,T)
    return sum(signed(g,P) == sig for P in itertools.permutations(T))

def fieldorbit(f, a):
    seq = {a}
    b = fp(f, a)
    while b != a:
        seq.add(b)
        b = fp(f, b)
    return seq


def signs(f, x, y, z):
    a, m, neg = f.add, f.mul, f.neg
    two = a[1][1]
    four = a[two][two]
    g = a[four][neg[a[a[m[x][x]][m[y][y]]][a[m[z][z]][m[m[x][y]][z]]]]]
    factors = [a[a[x][neg[y]]][neg[a[z][two]]], a[a[x][neg[y]]][a[z][two]],
               a[a[x][y]][a[neg[z]][two]], a[a[x][y]][a[z][neg[two]]]]
    disc = m[m[factors[0]][factors[1]]][m[factors[2]][factors[3]]]
    minor = [a[m[x][y]][m[two][z]], a[m[y][z]][m[two][x]], a[m[z][x]][m[two][y]]]
    return g, disc, minor


def admissible(f, x, y, z):
    a, m, neg = f.add, f.mul, f.neg
    two = a[1][1]
    three = a[two][1]
    bad = {0, two, neg[two]}
    if any(v in bad for v in (x, y, z)):
        return False
    X, Y, Z = (fieldorbit(f, m[v][v]) for v in (x,y,z))
    if len(X) != f.f or X & Y or X & Z or Y & Z:
        return False
    w = m[x][x]
    if w in (0, 1, two) or a[m[w][w]][a[neg[m[three][w]]][1]] == 0:
        return False
    g, disc, minor = signs(f, x, y, z)
    return g in f.sq and disc != 0 and disc not in f.sq and 0 not in minor


def finite(q):
    f = Field(q)
    two = f.add[1][1]
    for x in range(1,q):
        w = f.mul[x][x]
        if len(fieldorbit(f,w)) != f.f or x in (two, f.neg[two]):
            continue
        if w in (1,two) or f.add[f.mul[w][w]][f.add[f.neg[f.mul[f.add[two][1]][w]]][1]] == 0:
            continue
        for y in range(1,q):
            if f.mul[y][y] in fieldorbit(f,w) or y in (two, f.neg[two]):
                continue
            for z in range(1,q):
                if admissible(f,x,y,z):
                    return x,y,z
    return None


def qs():
    return [q for q in range(3,400,2) if all(q % d for d in range(2,q)) or
            q in (9,25,27,49,81,121,125,169,243,289,343,361)]

def full_checker(g):
    q = g.F.q
    # Dickson's list, including PGL over a proper subfield.
    d = 2 if q % 2 else 1
    bound = max(60, q * (q-1) // d, 2 * (q+1) // d)
    for t in range(2,q):
        if t*t <= q:
            bound = max(bound,t*(t*t-1))
    size = len(g.els)
    @lru_cache(maxsize=360000)
    def step(x,a):
        return g.prod(x,a)
    def test(T):
        seen = {g.one}
        todo = [g.one]
        while todo:
            x = todo.pop()
            for a in T:
                y = step(x,a)
                if y not in seen:
                    seen.add(y)
                    if len(seen) > bound:
                        return True
                    todo.append(y)
        return len(seen) == size
    return test


def census(q):
    g = Group(q)
    E = g.iv
    f = g.F
    A = E[0]
    ident = {a:i for i,a in enumerate(E)}
    # Enumerate semilinear centralizer of a base involution.
    F = [tuple(range(len(E)))]
    step = [ident[g.norm(tuple(fp(f,z) for z in a))] for a in E]
    for k in range(1,f.f):
        F.append(tuple(step[j] for j in F[-1]))
    C = []
    pairs = {}
    for h in g.v:
        inv = g.inverse(h)
        a = g.prod(g.prod(h,A),inv)
        pairs.setdefault(ident[a],inv)
        for fr in F:
            if g.prod(g.prod(h,E[fr[0]]),inv) == A:
                C.append(tuple(ident[g.prod(g.prod(h,E[fr[i]]),inv)] for i in range(len(E))))
    need(len(pairs) == len(E), "base involution orbit")
    need(len(C)*len(E) == len(g.v)*f.f, "centralizer order")

    def rep(t):
        i,j,k = t
        h = pairs[i]
        inv = g.inverse(h)
        j,k = (ident[g.prod(g.prod(h,E[z]),inv)] for z in (j,k))
        return min((c[j],c[k]) for c in C)

    full = full_checker(g)
    @lru_cache(maxsize=32000)
    def literal(a,b):
        return {x for x in g.gen((a,b)) if x != g.one and g.prod(x,x) == g.one}
    orth = {}
    if q % 2:
        for e in E:
            orth[e] = {h for h in E if g.trace(g.raw(e,h)) == 0}
    def second(t):
        a,b,c = t
        L,M,N = literal(a,b),literal(b,c),literal(c,a)
        if q % 2:
            return not any(orth[x] & orth[y] & N for x in L for y in orth[x] & M)
        return not any(g.prod(y,x) in N for y in M for x in L)

    # Count ordered P-Gamma-L orbits, unordered full-good orbits by type stabilizer size.
    all_orb = triangle_orb = full_orb = good_full_orb = good_weight = total = 0
    hist = Counter()
    js = set(range(1,len(E)))
    while js:
        j = min(js)
        jorb = {h[j] for h in C}
        js -= jorb
        D = [h for h in C if h[j] == j]
        ks = set(range(1,len(E))) - {j}
        while ks:
            k = min(ks)
            orb = {h[k] for h in D}
            ks -= orb
            weight = len(E)*len(jorb)*len(orb)
            total += weight
            all_orb += 1
            t = (A,E[j],E[k])
            if q % 2 and not g.noncol(t):
                continue
            triangle_orb += 1
            if not full(t):
                continue
            full_orb += 1
            ps,good = g.data(t)
            need(good == second(t), "independent side closure")
            if not good:
                continue
            good_full_orb += 1
            good_weight += weight
            perms = [rep(P) for P in itertools.permutations((0,j,k))]
            if (j,k) == min(perms):
                n = perms.count((j,k))
                if q % 2:
                    need(symmetry(g,t) == n, "signed trace and independent action")
                hist[n] += 1
    need(total == len(E)*(len(E)-1)*(len(E)-2), "all ordered triples")
    need(sum((6 // n)*v for n,v in hist.items()) == good_full_orb, "unordered orbit equation")
    return (all_orb,triangle_orb,full_orb,good_full_orb,good_weight,tuple(sorted(hist.items())))


def build(f, x, y, z):
    a, m, n = f.add, f.mul, f.neg
    two = a[1][1]
    four = a[two][two]
    den = a[four][n[m[x][x]]]
    g,d,minor = signs(f,x,y,z)
    v = next(i for i,row in enumerate(m) if row[i] == g)
    def div(t):
        return m[t][f.inv[den]]
    u = div(n[a[m[two][z]][m[x][y]]])
    v0 = div(n[a[m[x][z]][m[two][y]]])
    w = div(m[two][v])
    U = next((i,j,a[j][x],n[i]) for i in range(f.q) for j in range(f.q)
             if a[m[i][i]][m[j][a[j][x]]] == n[1])
    V = (0,1,n[1],0)
    h = m[x][f.inv[two]]
    K = (a[n[U[1]]][n[h]],U[0],n[U[3]],a[U[2]][n[h]])
    W = tuple(a[a[m[u][i]][m[v0][j]]][m[w][l]] for i,j,l in zip(U,V,K))
    return U,V,W

SMALL = {
    5: ((1,0,0,4),(1,0,1,4),(1,1,3,4)),
    7: ((1,1,2,6),(1,1,4,6),(1,2,6,6)),
    9: ((1,0,0,2),(1,0,1,2),(1,3,5,2)),
    11: ((1,1,1,10),(1,1,5,10),(1,3,3,10)),
}
EVEN = ((1,0,1,1),(1,1,0,1),(1,1,2,1))
EXPECTED = {
    3: (1, 1, 0, 0, 0, ()),
    4: (24, 24, 19, 6, 720, ((2, 2),)),
    5: (24, 20, 19, 6, 720, ((2, 2),)),
    7: (28, 24, 7, 7, 2352, ((2, 2), (6, 1))),
    8: (167, 167, 142, 68, 102816, ((1, 7), (2, 8), (6, 2))),
    9: (73, 63, 27, 27, 38880, ((1, 2), (2, 5))),
    11: (131, 115, 70, 54, 71280, ((1, 4), (2, 10))),
    13: (350, 314, 307, 212, 463008, ((1, 24), (2, 22), (6, 2))),
    16: (1059, 1059, 939, 558, 9106560, ((1, 75), (2, 36))),
    17: (747, 683, 660, 501, 2452896, ((1, 60), (2, 46), (6, 3))),
    19: (757, 693, 642, 507, 3467880, ((1, 61), (2, 45), (6, 6))),
    23: (1376, 1276, 1247, 985, 11961840, ((1, 123), (2, 80), (6, 7))),
    25: (1182, 1102, 1000, 866, 27019200, ((1, 110), (2, 68), (6, 2))),
}


def witness(q):
    g = Group(q)
    if q in SMALL:
        T = SMALL[q]
    elif q % 2:
        T = tuple(map(g.norm,build(g.F,*finite(q))))
    else:
        T = EVEN
    need(all(a in g.iv for a in T), "not a projective special involution")
    need(len(g.gen(T)) == len(g.els), "closure not full")
    if q % 2:
        need(g.noncol(T), "collinear")
        need(symmetry(g,T) == (2 if q in (5,7) else 1), "symmetry certificate")
    ps,ok = g.data(T)
    need(ok, "Klein transversal present")
    for i in range(3):
        a,b=T[i],T[(i+1)%3]
        n,H=g.side(a,b)
        D=g.gen((a,b))
        need(len(D)==2*n and H=={e for e in D if e!=g.one and g.prod(e,e)==g.one}, "side closure")
    return T,ps


def numeric(f, ts):
    g = object.__new__(Group)
    g.F = f
    T = build(f,*ts)
    need(all(g.det(a) == 1 and not g.trace(a) for a in T), "lift check")
    need(tuple(g.trace(g.raw(T[i],T[(i+1)%3])) for i in range(3)) == ts, "trace check")


def quick():
    for p in (5,7,11):
        f = Field(p)
        for x,y,z in itertools.product(range(p),repeat=3):
            # Multiplying J M^t with M = [[x,z],[-2,y]], in independent integer arithmetic.
            def comp(a,b):
                e,h,i,j=a
                k,l,m,n=b
                return ((e*k+h*m)%p,(e*l+h*n)%p,(i*k+j*m)%p,(i*l+j*n)%p)
            def step(t,u,v):
                return ((-v)%p,(-u)%p,t%p,(-2)%p)
            e,h,i,j=comp(step(z,x,y),comp(step(y,z,x),step(x,y,z)))
            det=e*j-h*i
            v,disc,M = signs(f,x,y,z)
            need(v == (4-x*x-y*y-z*z-x*y*z)%p, "Gram determinant")
            need((4*disc-(e+j)**2+4*det)%p==0, "fixed-point discriminant")
            need((M[0]*M[1]*M[2]-det)%p==0, "mixed determinants")
    for q,ts in ((13,(5,1,6)),(17,(3,1,12)),(25,(6,1,7))):
        f=Field(q)
        need(admissible(f,*ts), "positive trace seed")
        numeric(f,ts)
    for q in (4,5,7,9,11):
        witness(q)
    need(census(5)==EXPECTED[5], "small census")


def mainrun():
    quick()
    count=0
    for q in qs():
        ts = finite(q)
        if q in (3,5,7,9,11):
            need(ts is None, "unexpected small sieve value")
            continue
        need(ts is not None, "uncovered order")
        f=Field(q)
        numeric(f,ts)
        print("sieve",q,*ts)
        count+=1
    print("finite_sieve_count",count)
    for q,ans in EXPECTED.items():
        result = census(q)
        need(result==ans, "orbit census")
        print("census",q,*result)
        if q>3:
            t,ps=witness(q)
            print("witness",q,t,ps)

MUTATIONS = [
    ("return u != v",
     "return u == v"),
    ("if n % 2 == 0:",
     "if n % 2 == 1:"),
    ("S.add(rs[n // 2])",
     "S.add(rs[0])"),
    ("return tuple(n for n, s in sides), not obstruct",
     "return tuple(n for n, s in sides), obstruct"),
    ("return self.F.add[x[0]][x[3]]",
     "return self.F.add[x[0]][x[1]]"),
    ("return f.add[f.mul[a][d]][f.neg[f.mul[b][c]]]",
     "return f.add[f.mul[a][d]][f.mul[b][c]]"),
    ("return self.norm((w, n[y], n[z], x))",
     "return self.norm((x, n[y], n[z], w))"),
    ("for j, y in enumerate(b):",
     "for j, y in enumerate(reversed(b)):"),
    ("d[k - f + j] -= d[k] * x",
     "d[k - f + j] += d[k] * x"),
    ("return min(r)",
     "return max(r[:1])"),
    ("g = a[four][neg[a[a[m[x][x]][m[y][y]]][a[m[z][z]][m[m[x][y]][z]]]]]",
     "g = a[four][a[a[m[x][x]][m[y][y]]][a[m[z][z]][m[m[x][y]][z]]]]"),
    ("disc = m[m[factors[0]][factors[1]]][m[factors[2]][factors[3]]]",
     "disc = m[m[factors[0]][factors[0]]][m[factors[2]][factors[3]]]"),
    ("minor = [a[m[x][y]][m[two][z]], a[m[y][z]][m[two][x]], a[m[z][x]][m[two][y]]]",
     "minor = [a[m[x][y]][m[two][x]], a[m[y][z]][m[two][x]], a[m[z][x]][m[two][y]]]"),
    ("u = div(n[a[m[two][z]][m[x][y]]])",
     "u = div(a[m[two][z]][m[x][y]])"),
    ("v0 = div(n[a[m[x][z]][m[two][y]]])",
     "v0 = div(n[a[m[y][z]][m[two][y]]])"),
    ("w = div(m[two][v])",
     "w = div(v)"),
    ("den = a[four][n[m[x][x]]]",
     "den = a[four][m[x][x]]"),
    ("h = m[x][f.inv[two]]",
     "h = m[x][two]"),
    ("K = (a[n[U[1]]][n[h]],U[0],n[U[3]],a[U[2]][n[h]])",
     "K = (a[n[U[1]]][h],U[0],n[U[3]],a[U[2]][n[h]])"),
    ("if a[m[i][i]][m[j][a[j][x]]] == n[1])",
     "if a[m[i][i]][m[j][a[j][x]]] == 1)"),
    ("return g in f.sq and disc != 0 and disc not in f.sq and 0 not in minor",
     "return g not in f.sq and disc != 0 and disc not in f.sq and 0 not in minor"),
    ("return tuple(f.mul[t][x] for x in v)",
     "return tuple(f.mul[t][x] for x in reversed(v))"),
    ("return self.norm(self.raw(a, b))",
     "return self.norm(self.raw(a, a))"),
]

def mutate():
    import os
    import subprocess
    import tempfile
    with open(__file__,"rb") as stream:
        src=stream.read().decode("ascii")
    top,mid,end=src.partition("MUTATIONS = [")
    need(mid != "", "mutation split")
    with tempfile.TemporaryDirectory() as folder:
        for i,(lhs,rhs) in enumerate(MUTATIONS,1):
            need(top.count(lhs)==1 and lhs!=rhs, "target not unique")
            path=os.path.join(folder,"variant_%02d.py"%i)
            data=(top.replace(lhs,rhs,1)+mid+end).encode("ascii")
            with open(path,"wb") as stream:
                stream.write(data)
            with open(path,"rb") as stream:
                need(stream.read()==data,"replacement not physically present")
            opts=["-B","-S"]+(["-O"] if not __debug__ else [])
            r=subprocess.run([sys.executable]+opts+[path,"--quick"],capture_output=True,timeout=15)
            need(r.returncode!=0 and b"SyntaxError" not in r.stderr,"mutant survived or syntax failure %d"%i)
            print("rejected",i)
    print("physical_mutants",len(MUTATIONS))


if __name__ == "__main__":
    if sys.argv[1:] == ["--mutate"]:
        mutate()
    elif sys.argv[1:] == ["--quick"]:
        quick()
    else:
        need(not sys.argv[1:],"unexpected arguments")
        mainrun()
