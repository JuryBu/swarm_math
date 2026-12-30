import ast
import collections
import itertools as it
import math
import pathlib
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def ck(ok, why):
    if not ok:
        raise ValueError("math: " + why)


def gram(x, y, z):
    return 4 - x*x - y*y - z*z - x*y*z


def mtr(x, y, z):
    return (x*y + 2*z, y*z + 2*x, z*x + 2*y)


def discr(x, y, z):
    return (x-y-z-2)*(x-y+z+2)*(x+y-z+2)*(x+y+z-2)


def transfer(x, y, z):
    return (-z, -y, x, -2)


def prod(t, u):
    a, b, c, d = t
    e, f, g, h = u
    return (a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h)


def det(t):
    a, b, c, d = t
    return a*d-b*c


def tri(t):
    a, b, c, d, e, f, g, h, i = t
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)


def rootlist(x, y):
    return (x-y-2, -x+y-2, x+y+2, 2-x-y)


def values(x, y):
    return (-(x-2)*(x-y)*(y+2), (x+2)*(x-y)*(y-2),
            -(x+2)*(x+y)*(y+2), (x-2)*(x+y)*(y-2))


def polytest():
    # Each tested equality has degree <= 6 in each indeterminate, over Z.
    for x, y, z in it.product(range(-3, 4), repeat=3):
        g = gram(x, y, z)
        m = mtr(x, y, z)
        t = transfer(x, y, z)
        v, w = x+1, z-2
        h, j = t[0]*v + t[1]*w, t[2]*v + t[3]*w
        ck((x*v-2*w)*h+(z*v+y*w)*j == 0, "transfer mixed pairing")
        s = prod(transfer(z, x, y), prod(transfer(y, z, x), t))
        ck(tri((-2, x, z, x, -2, y, z, y, -2)) == -2*g, "Gram determinant")
        ck(s[0]+s[3] == -2*g, "cycle trace")
        ck(det(s) == math.prod(m), "cycle determinant")
        ck((s[0]+s[3])**2-4*det(s) == 4*discr(x, y, z), "cycle discriminant")
        ck((x*y-(-2)*z, y*z-(-2)*x, x*z-(-2)*y) == m, "inverse cofactors")
        rr = rootlist(x, y)
        ck(math.prod(z-r for r in rr) == discr(x, y, z), "quartic roots")
        ck(tuple(gram(x, y, r) for r in rr) == values(x, y), "coprime evaluations")
        ck((x*y)**2 + 4*gram(x, y, 0) == (x*x-4)*(y*y-4), "quadratic discriminant")


def digits(x, p, n):
    return tuple((x//p**i) % p for i in range(n))


def enc(ds, p):
    return sum(v*p**i for i, v in enumerate(ds))


def irreducible(p, low):
    for d in range(1, len(low)//2 + 1):
        for n in range(p**d):
            divisor = digits(n, p, d) + (1,)
            rem = list(low) + [1]
            for j in reversed(range(d, len(rem))):
                c = rem[j]
                for i, b in enumerate(divisor):
                    rem[j-d+i] = (rem[j-d+i] - c*b) % p
            if not any(rem[:d]):
                return False
    return True


class Field:
    def __init__(self, p, low):
        self.p, self.f, self.q = p, len(low), p**len(low)
        q, f = self.q, self.f
        ck(irreducible(p, low), "irreducible modulus")
        if f == 1:
            self.a = [[(x+y) % p for y in range(p)] for x in range(p)]
            self.m = [[(x*y) % p for y in range(p)] for x in range(p)]
        else:
            ds = [digits(n, p, f) for n in range(q)]
            self.a = [[enc([(i+j) % p for i, j in zip(x, y)], p) for y in ds] for x in ds]
            def times(x, y):
                c = [0]*(2*f-1)
                for i, u in enumerate(x):
                    for j, v in enumerate(y):
                        c[i+j] += u*v
                for h in reversed(range(f, len(c))):
                    for i, b in enumerate(low):
                        c[h-f+i] -= c[h]*b
                return enc([v % p for v in c[:f]], p)
            self.m = [[times(x, y) for y in ds] for x in ds]
        self.n = [r.index(0) for r in self.a]
        self.inv = [0] + [r.index(1) for r in self.m[1:]]
        self.sq = {self.m[i][i]:i for i in range(q)}
        ck(len(self.sq) == (q+1)//2, "square classes")

    def plus(self, *args):
        x = 0
        for y in args:
            x = self.a[x][y]
        return x

    def times(self, *args):
        x = 1
        for y in args:
            x = self.m[x][y]
        return x

    def power(self, x, n):
        r = 1
        while n:
            if n % 2:
                r = self.m[r][x]
            x = self.m[x][x]
            n //= 2
        return r

    def orbit(self, x):
        out = set()
        while x not in out:
            out.add(x)
            x = self.power(x, self.p)
        return out

    def mm(self, s, t):
        a, b, c, d = s
        e, f, g, h = t
        m, u = self.m, self.a
        return (u[m[a][e]][m[b][g]], u[m[a][f]][m[b][h]],
                u[m[c][e]][m[d][g]], u[m[c][f]][m[d][h]])

    def dt(self, s):
        a, b, c, d = s
        return self.a[self.m[a][d]][self.n[self.m[b][c]]]

    def tr(self, s):
        return self.a[s[0]][s[3]]

    def scale(self, s, c):
        return tuple(self.m[c][i] for i in s)

    def norm(self, s):
        return self.scale(s, self.inv[next(x for x in s if x)])

    def pm(self, s, t):
        return self.norm(self.mm(s, t))

    def linear(self, cs, mats):
        return tuple(self.plus(*(self.m[c][s[i]] for c, s in zip(cs, mats))) for i in range(4))


ONE = (1, 0, 0, 1)
PZ = {
    4: (19,23,37,43,61,67,71,89,109,137,167,181,257,277,281,307,311,331,353,397),
    5: (31,41,53,107,127,193,229,233,251,271,373),
    7: (47,149,157,197,199,239,263,313,347,359,367),
    8: (79,97,163,179,293,317,337,349,383),
    9: (113,139,191,223,227,283,389),
    10: (29,83,173), 11: (211,379), 12: (17,101,151), 13: (59,131,241,269), 14: (73,), 18: (103,)
}
EXT = {
    25: ((2,0),(6,1,7)), 27: ((1,2,0),(3,9,10)), 49: ((1,0),(8,1,3)),
    81: ((2,1,0,0),(3,4,19)), 121: ((1,0),(12,1,11)), 125: ((1,1,0),(5,1,6)),
    169: ((2,0),(14,1,3)), 243: ((1,2,0,0,0),(3,4,15)), 289: ((3,0),(18,1,10)),
    343: ((2,0,0),(7,1,4)), 361: ((1,0),(20,1,8))
}


def sample(F, xyz):
    x, y, z = xyz
    p, q, n = F.p, F.q, F.n
    add, mul = F.plus, F.times
    two, four = 2, 4 % p
    X, Y, Z = (mul(i, i) for i in xyz)
    g = add(four, n[X], n[Y], n[Z], n[mul(x, y, z)])
    d1 = add(x, n[y], n[z], n[two])
    d2 = add(x, n[y], z, two)
    d3 = add(x, y, n[z], two)
    d4 = add(x, y, z, n[two])
    D = mul(d1, d2, d3, d4)
    minors = [add(mul(u, v), mul(two, w)) for u, v, w in ((x,y,z),(y,z,x),(z,x,y))]
    ck(all(i not in (0, two, n[two]) for i in xyz) and all(minors), "edge exclusions")
    ck(g in F.sq and g and D not in F.sq, "square obstruction")
    ck(F.power(g, (q-1)//2) == 1 and F.power(D, (q-1)//2) == n[1], "Euler characters")
    obs = [F.orbit(i) for i in (X, Y, Z)]
    ck(len(obs[0]) == F.f and X not in (0, 1, 2), "full field trace")
    ck(add(mul(X, X), n[mul(3 % p, X)], 1) != 0, "exceptional order five")
    ck(all(not u & v for u, v in it.combinations(obs, 2)), "disjoint signed edge orbits")
    # Solve the affine conic independently by selecting each b, then testing for a square.
    a, b = next((F.sq[t], b) for b in range(q) for t in [add(n[1], n[mul(b, add(b, x))])] if t in F.sq)
    A = (a, b, add(b, x), n[a])
    B = (0, 1, n[1], 0)
    K = F.linear((1, n[mul(x, F.inv[two])]), (F.mm(A, B), ONE))
    xy, zx = mul(x, y), mul(z, x)
    h = F.inv[add(four, n[X])]
    ca = n[add(mul(two, z), xy)]
    cb = n[add(zx, mul(two, y))]
    cc = mul(two, F.sq[g])
    C = F.scale(F.linear((ca, cb, cc), (A, B, K)), h)
    ck(all(F.tr(t) == 0 and F.dt(t) == 1 for t in (A, B, C)), "determinant-one lifts")
    ck(tuple(F.tr(F.mm(i, j)) for i, j in [(A,B),(B,C),(C,A)]) == xyz, "realized Gram edges")
    ck(F.tr(F.mm(K, A)) == F.tr(F.mm(K, B)) == 0, "polar vector")
    ck(F.tr(F.mm(K, K)) == mul(add(X, n[four]), F.inv[two]), "polar norm")
    return (A, B, C)


def size(q):
    return q*(q*q-1)//2


def close(F, gens):
    seen = {ONE}
    todo = [ONE]
    for t in todo:
        for g in gens:
            u = F.pm(t, g)
            if u not in seen:
                seen.add(u)
                todo.append(u)
    return seen


def ppr(n):
    return n > 1 and all(n % i for i in range(2, math.isqrt(n)+1))


def certificates():
    targets = {}
    for p in range(3, 400, 2):
        if ppr(p):
            q = p
            while q < 400:
                if q >= 13:
                    targets[q] = p
                q *= p
    zs = {p:z for z, ps in PZ.items() for p in ps}
    ck(len(zs) == sum(map(len, PZ.values())) == 72, "prime list multiplicities")
    ck(set(zs) | {13} | set(EXT) == set(targets) and len(targets) == 84, "field coverage")
    for q, p in sorted(targets.items()):
        if q in EXT:
            mod, xyz = EXT[q]
        else:
            mod = (0,)
            xyz = (5, 1, 6) if q == 13 else (3, 1, zs[q])
        F = Field(p, mod)
        ck(F.q == q, "field degree")
        mats = sample(F, xyz)
        if q in (13, 25, 27, 49):
            count = len(close(F, mats))
            ck(count == size(q), "sample generated subgroup")
            print("BFS", q, count)
        if p == 3:
            print("char3", q, "x^2", F.m[xyz[0]][xyz[0]], "orbit", sorted(F.orbit(F.m[xyz[0]][xyz[0]])))
    print("certificates 73 primes + 11 extensions = 84")


WIT = {
    5: (((1,0,0,4),(1,0,1,4),(1,1,3,4)), (5,3,3), 2),
    7: (((1,1,2,6),(1,1,4,6),(1,2,6,6)), (3,4,3), 2),
    9: (((1,0,0,2),(1,0,1,2),(1,3,5,2)), (3,4,5), 1),
    11: (((1,1,1,10),(1,1,5,10),(1,3,3,10)), (5,6,3), 1)
}


def inverse(F, t):
    a, b, c, d = t
    return (d, F.n[b], F.n[c], a)


def side(F, u, v):
    G = close(F, (u, v))
    H = frozenset(g for g in G if F.tr(g) == 0)
    r = F.pm(u, v)
    o, w = 1, r
    while w != ONE:
        w = F.pm(w, r)
        o += 1
    ck(len(G) == 2*o and len(H) == o+int(o % 2 == 0), "dihedral size")
    # Recompute by the signed recurrence on determinant-one lifts, not by BFS.
    U, V = (F.scale(i, F.inv[F.sq[F.dt(i)]]) for i in (u, v))
    UV = F.mm(U, V)
    t = F.tr(UV)
    z, a = 0, 1
    side2 = set()
    for j in range(o):
        side2.add(F.norm(F.linear((a, z), (U, V))))
        z, a = a, F.plus(F.m[t][a], F.n[z])
    ck(z == 0, "projective rotation recurrence")
    if o % 2 == 0:
        pole = F.linear((1, F.n[1]), (UV, F.mm(V, U)))
        ck(F.tr(F.mm(pole, U)) == F.tr(F.mm(pole, V)) == 0, "central pole")
        ck(F.m[t][t] != 4 % F.p, "nondegenerate even plane")
        side2.add(F.norm(pole))
    ck(side2 == H, "all side elements")
    return H, o


def gram_sym(F, mats):
    lifts = [F.scale(t, F.inv[F.sq[F.dt(t)]]) for t in mats]
    gram0 = [[F.tr(F.mm(u, v)) for v in lifts] for u in lifts]
    pairs = [(0,1), (1,2), (2,0)]
    found = set()
    for perm in it.permutations(range(3)):
        target = [gram0[perm[i]][perm[j]] for i, j in pairs]
        for power in range(F.f):
            old = [F.power(gram0[i][j], F.p**power) for i, j in pairs]
            for signs in it.product((1,F.n[1]), repeat=3):
                if all(F.times(v, signs[i], signs[j]) == w for (i,j), v, w in zip(pairs, old, target)):
                    found.add(perm)
    return found


def small(q):
    F = Field(3, (1,0)) if q == 9 else Field(q, (0,))
    # Enumerate normalized PGL directly, row-major pivot one.
    alld = [((0,)*i + (1,) + t) for i in range(4) for t in it.product(range(q), repeat=3-i)]
    P = [t for t in alld if F.dt(t)]
    L = [t for t in P if F.dt(t) in F.sq]
    I = sorted(t for t in L if not F.tr(t))
    ck(len(L) == size(q) and len(P) == 2*size(q), "group enumeration")
    ids = {t:i for i, t in enumerate(I)}
    actions = []
    for g in P:
        gi = inverse(F, g)
        row = [F.norm(F.mm(F.mm(g, X), gi)) for X in I]
        for _ in range(F.f):
            actions.append(tuple(ids[t] for t in row))
            row = [tuple(F.power(a, F.p) for a in t) for t in row]
    ck(len(set(actions)) == len(actions) or q == 3, "faithful semilinear action")
    allpairs = list(it.combinations(range(len(I)), 2))
    sides, orders = {}, {}
    for i, j in allpairs:
        ss, n = side(F, I[i], I[j])
        sides[i, j] = {ids[X] for X in ss}
        orders[i, j] = n
    ij = {(i,j):ids.get(F.pm(s,t), -1) for i,s in enumerate(I) for j,t in enumerate(I)}
    marked = {}
    fixed, quot, full, ordered = [collections.Counter() for _ in range(4)]
    anchor = ids[WIT[q][0][0]] if q in WIT else 0
    for triple in it.combinations(range(len(I)), 3):
        if triple not in marked:
            i, j, k = triple
            A, B, C = (I[h] for h in triple)
            coords = [t[:3] for t in (A,B,C)]
            depdet = F.plus(*(F.m[F.n[1] if inv else 1][F.times(*(coords[t][perm[t]] for t in range(3)))]
                              for perm in it.permutations(range(3))
                              for inv in [sum(u > v for u,v in it.combinations(perm, 2)) % 2]))
            U, V, W = (sides[key] for key in ((i,j), (j,k), (i,k)))
            bad = any(ij[u,v] in W for u in U for v in V)
            if q == 3:
                ck(depdet and bad and len(close(F, (A,B,C))) == 4, "A4 Klein obstruction")
            accepts = bool(depdet and not bad and len(close(F, (A,B,C))) == size(q))
            orbit, stab = set(), set()
            for action in actions:
                image = tuple(action[h] for h in triple)
                target = tuple(sorted(image))
                orbit.add(target)
                if target == triple:
                    stab.add(image)
            if depdet and q > 3:
                signed = gram_sym(F, (A,B,C))
                ck({tuple(triple[j] for j in e) for e in signed} == stab, "signed Gram vs conjugation")
            val = len(stab) if accepts else 0
            for target in orbit:
                marked[target] = val
            if val:
                quot[val] += 1
        val = marked[triple]
        if val:
            full[val] += 1
            if anchor in triple:
                fixed[val] += 1
    # Explicitly traverse all ordered triples, not just multiply counts by six.
    tot = 0
    for tt in it.permutations(range(len(I)), 3):
        tot += 1
        v = marked[tuple(sorted(tt))]
        if v:
            ordered[v] += 1
    ck(tot == 6*len(marked) == 6*math.comb(len(I),3), "triple coverage")
    ck(all(ordered[h] == 6*c for h,c in full.items()), "order multiplicity")
    if q in WIT:
        mats, os, val = WIT[q]
        i, j, k = (ids[t] for t in mats)
        cs = ((i,j), (j,k), (k,i))
        ck(tuple(orders[tuple(sorted(t))] for t in cs) == os, "small witness edge orders")
        ck(marked[tuple(sorted((i,j,k)))] == val, "small witness stabilizer")
    if q in (5,7):
        ck(fixed == ({2:24} if q == 5 else {2:48,6:8}), "anchored histogram")
        ck(quot == ({2:2} if q == 5 else {2:2,6:1}), "quotient histogram")
    if q == 3:
        ck(not full and len(I) == 3, "no triangle at three")
    print("q", q, "|I|", len(I), "all", len(marked), tot, "fixed/unordered/ordered/quotient",
          *(dict(sorted(v.items())) for v in (fixed, full, ordered, quot)))


def preprint_control():
    # Outside-PSL control for the preprint, not the submitted theorem.
    F = Field(5,(0,))
    u, v, w = (0,1,3,0), (1,1,2,4), (1,2,1,4)
    ck(all(F.dt(t) == 2 and not F.tr(t) for t in (u,v,w)), "outside determinant class")
    ck(tri(u[:3]+v[:3]+w[:3]) % 5 == 4, "outside triangle")
    t = F.pm(u,v)
    ck(t == F.pm(v,u) and t != ONE and F.pm(t,t) == ONE, "outside Klein product")
    ck(t in close(F,(u,v)) and F.norm(u) in close(F,(u,w)) and F.norm(v) in close(F,(v,w)),
       "outside transversal")
    print("preprint-only outside-PSL counterexample verified at five")


def character_controls():
    # Ground-field cross-tests with squarefree and even-degree edge cases in small characteristic.
    for p, low in [(3,(1,0)), (5,(2,0)), (13,(0,))]:
        F = Field(p, low)
        chi = lambda t: 0 if not t else (1 if t in F.sq else -1)
        M, A, N = F.times, F.plus, F.n
        count = 0
        for x, y in it.permutations(range(F.q), 2):
            if x == N[y] or any(t in (2, N[2]) for t in (x,y)):
                continue
            C = A(4 % p, N[M(x,x)], N[M(y,y)])
            h = [A(C, N[M(x,y,z)], N[M(z,z)]) for z in range(F.q)]
            d = [M(A(x,N[y],N[z],N[2]), A(x,N[y],z,2), A(x,y,N[z],2), A(x,y,z,N[2]))
                 for z in range(F.q)]
            ck(d.count(0) == 4 and not any(a == b == 0 for a,b in zip(h,d)), "four disjoint roots")
            ck(sum(map(chi,h)) == -chi(N[1]), "quadratic character exact sign")
            ck(sum(map(chi,d))**2 <= 9*F.q, "quartic square-root bound")
            ck(sum(chi(M(a,b)) for a,b in zip(h,d))**2 <= 25*F.q, "sextic square-root bound")
            count += 1
        ck(count > 0, "nonempty character probes")


def bounds():
    # dyadic-free integer induction: when f>=6, 9*f^2 <= 3^f by 3*f^2 >= (f+1)^2.
    ck(3**6 >= 9*6**2 and 3*6**2 > 7**2, "field degree induction")
    # For f <= 5, 3*f <= 15 < 20. For t >=20 use t^2 - 40*t/3 - 49.
    ck(3*20**2-40*20-147 == 253 and 6*20 > 40, "positive lower bound")
    ck(729-1-8*27-48-16*6 == 368, "729 strict margin")
    for p in (3,5,7,11,13):
        for f in range(1,65):
            q = p**f
            c = 2*sum(p**i for i in range(1,f//2+1))
            ck(c*c <= 9*q, "proper subfield bound")
            if q >= 400:
                ck(9*f*f <= q and (q-49-16*f)**2 > 64*q and q-49-16*f > 0, "integer sieve margin")
    print("bounds base numerator 253/12; q=729 margin 92")


def selftest():
    polytest()
    F = Field(13, (0,))
    sample(F, (5,1,6))
    ck(not irreducible(3, (2,0)) and irreducible(3, (1,0)), "reducible polynomial control")
    E = Field(3, (1,0))
    ck(E.m[3][3] == 2 and E.a[3][3] == 6, "extension arithmetic control")
    ck(E.orbit(3) == {3,6} and E.power(3,4) == 1, "Frobenius control")
    ck(E.dt((1,3,3,1)) == 2 and size(9) == 360, "matrix order control")
    bounds()


# A source-line fragment is changed exactly once, outside this data table.
MUT = (
    ("4 - x*x - y*y - z*z - x*y*z", "4 - x*x - y*y - z*z + x*y*z"),
    ("x*y + 2*z, y*z + 2*x", "x*y - 2*z, y*z + 2*x"),
    ("y*z + 2*x, z*x + 2*y", "y*z - 2*x, z*x + 2*y"),
    ("z*x + 2*y)", "z*x - 2*y)"),
    ("(x-y-z-2)*(x-y+z+2)", "(x-y-z+2)*(x-y+z+2)"),
    ("(x+y-z+2)*(x+y+z-2)", "(x+y-z-2)*(x+y+z-2)"),
    ("(-z, -y, x, -2)", "(z, -y, x, -2)"),
    ("a*e+b*g, a*f+b*h", "a*e-b*g, a*f+b*h"),
    ("c*e+d*g, c*f+d*h", "c*e+d*g, c*f-d*h"),
    ("a*d-b*c", "a*d+b*c"),
    ("a*(e*i-f*h)-b*(d*i-f*g)", "a*(e*i-f*h)+b*(d*i-f*g)"),
    ("x-y-2, -x+y-2", "x-y+2, -x+y-2"),
    ("(x+2)*(x-y)*(y-2),", "(x-2)*(x-y)*(y-2),"),
    ("-(x+2)*(x+y)*(y+2)", "-(x+2)*(x-y)*(y+2)"),
    ("add(four, n[X], n[Y], n[Z]", "add(four, X, n[Y], n[Z]"),
    ("d1 = add(x, n[y], n[z], n[two])", "d1 = add(x, n[y], z, n[two])"),
    ("A = (a, b, add(b, x), n[a])", "A = (a, b, add(b, n[x]), n[a])"),
    ("B = (0, 1, n[1], 0)", "B = (0, 1, 1, 0)"),
    ("K = F.linear((1, n[mul(x, F.inv[two])])", "K = F.linear((1, mul(x, F.inv[two]))"),
    ("ca = n[add(mul(two, z), xy)]", "ca = n[add(mul(two, z), n[xy])]"),
    ("cb = n[add(zx, mul(two, y))]", "cb = n[add(zx, y)]"),
    ("cc = mul(two, F.sq[g])", "cc = F.sq[g]"),
    ("q*(q*q-1)//2", "q*(q*q+1)//2"),
    ("return self.a[s[0]][s[3]]", "return self.a[s[0]][self.n[s[3]]]"),
    ("729-1-8*27-48-16*6", "729-1-8*27-48-15*6"),
)


def physical():
    path = pathlib.Path(__file__)
    raw = path.read_bytes()
    raw.decode("ascii")
    ck(b"\r" not in raw and max(map(len, raw.splitlines())) <= 115, "file format")
    tree = ast.parse(raw)
    ck(not any(type(v).__name__ in ("Div", "Assert") for v in ast.walk(tree)), "syntax restrictions")
    code, sep, tail = raw.decode().partition("\nMUT = (")
    flags = ["-B", "-S"] + ["-O"]*sys.flags.optimize
    with tempfile.TemporaryDirectory(prefix="polar_certificate_") as temp:
        for k, (old, new) in enumerate(MUT, start=1):
            ck(code.count(old) == 1 and "\n" not in old+new, "unique line edit")
            trg = pathlib.Path(temp).joinpath("fault_%02d.py" % k)
            trg.write_bytes((code.replace(old, new)+sep+tail).encode("ascii"))
            r = subprocess.run([sys.executable, *flags, str(trg), "--child", str(sys.flags.optimize)],
                               capture_output=True, check=False)
            ck(r.returncode == 7 and r.stdout.startswith(b"REJECT math: ") and not r.stderr, "mutant %d" % k)
            print("mutant", k, r.stdout.decode().strip())
    print("physical kills", len(MUT))


def main():
    if sys.argv[1:2] == ["--child"]:
        if not (sys.flags.dont_write_bytecode and sys.flags.no_site and sys.flags.optimize == int(sys.argv[2])):
            sys.exit(8)
        try:
            selftest()
        except ValueError as err:
            print("REJECT", err)
            sys.exit(7)
        sys.exit(9)
    if sys.argv[1:] == ["--mutate"]:
        physical()
    else:
        ck(not sys.argv[1:], "options")
        selftest()
        preprint_control()
        character_controls()
        certificates()
        for q in (3,5,7,9,11):
            small(q)
    print("PASS")


if __name__ == "__main__":
    main()
