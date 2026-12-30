"""Exact standard-library reproduction for graph nuclei. All input graphs are generated here."""
import itertools as it
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from fractions import Fraction as F

sys.stdout.reconfigure(encoding="ascii", errors="strict", newline="\n")
sys.stderr.reconfigure(encoding="ascii", errors="strict", newline="\n")


class Failure(Exception):
    pass


def check(ok, why):
    if not ok:
        raise Failure(why)


def wt(x):
    return bin(x).count("1")


def make(v, pred):
    return [tuple(j for j, y in enumerate(v) if i != j and pred(x, y)) for i, x in enumerate(v)]


def distances(g, x):
    d = [-1] * len(g)
    d[x] = 0
    q = [x]
    for h in q:
        for k in g[h]:
            if d[k] < 0:
                d[k] = d[h] + 1
                q.append(k)
    check(min(d) == 0, "connectivity")
    return d


def scheme(g):
    n = len(g)
    ds = [distances(g, x) for x in range(n)]
    diam = max(ds[0])
    arr = {}
    for x, row in enumerate(ds):
        for y, ell in enumerate(row):
            check(x not in g[x] and row[y] == ds[y][x], "simple symmetric distance")
            counts = tuple(sum(row[z] == ell + j for z in g[y]) for j in (-1, 0, 1))
            check(counts == arr.setdefault(ell, counts), "intersection array")
    check(len(arr) == diam + 1, "diameter")
    return ds, [arr[l] for l in range(diam + 1)]


def spectra(arr, sizes, n, eig):
    u, m = [], []
    for t in eig:
        a = [F(1)]
        for l, (c, h, b) in enumerate(arr):
            r = (t - h) * a[l] - (c * a[l-1] if l else 0)
            if b:
                a.append(rat(r, b))
            else:
                check(r == 0, "eigenvalue recurrence")
        u.append(a)
        mm = rat(n, sum(k * v * v for k, v in zip(sizes, a)))
        if isinstance(mm, Root):
            check(mm.b == 0, "rational rank")
            mm = mm.a
        check(mm.denominator == 1, "multiplicity")
        m.append(int(mm))
    check(len(set(eig)) == len(arr) and sum(m) == n and m[0] == 1, "complete spectrum")
    return u, m


def krein(sizes, n, u, m):
    d = len(u)
    out = {}
    for i, j, h in it.product(range(d), repeat=3):
        s = sum(k * a * b * c for k, a, b, c in zip(sizes, u[i], u[j], u[h]))
        q = rat(m[i] * m[j] * s, n)
        check(q >= 0, "Schur positivity")
        out[i, j, h] = q
    return out


def q_order(ten, perm):
    for i, j, h in it.product(range(len(perm)), repeat=3):
        q = ten[perm[i], perm[j], perm[h]]
        t = max(i, j, h) * 2 - i - j - h
        if (t > 0 and q != 0) or (t == 0 and q == 0):
            return False
    return True


def primitive(row):
    g = math.gcd(*row)
    return [v // g for v in row] if g > 1 else row


def integers(row):
    f = [F(v) for v in row]
    den = math.lcm(*(x.denominator for x in f))
    return primitive([int(x * den) for x in f])


def kernel(a, cols):
    rr = [primitive(list(v)) for v in a]
    piv = []
    for j in range(cols):
        k = len(piv)
        idx = next((h for h in range(k, len(rr)) if rr[h][j]), None)
        if idx is None:
            continue
        rr[k], rr[idx] = rr[idx], rr[k]
        for h in range(k + 1, len(rr)):
            s, t = rr[h][j], rr[k][j]
            if s:
                z = math.gcd(s, t)
                rr[h] = primitive([t // z * b - s // z * c for b, c in zip(rr[h], rr[k])])
        piv.append(j)
    basis = []
    for free in sorted(set(range(cols)) - set(piv)):
        v = [0] * cols
        v[free] = 1
        for h in reversed(range(len(piv))):
            j = piv[h]
            v[j] = F(-sum(e * f for e, f in zip(rr[h][j+1:], v[j+1:])), rr[h][j])
        basis.append(integers(v))
    return basis


def nucleus(ds, u, m, x):
    n = len(ds)
    d = len(m) - 1
    basis, split = [], []
    for i in range(d + 1):
        ball = [j for j, l in enumerate(ds[x]) if l <= i]
        if i == d:
            bb = [[1] * n]
        else:
            coeff = number_rows([sum(m[t] * u[t][l] for t in range(d-i+1, d+1)) for l in range(d+1)])
            mat = [[coeff[ds[y][z]] for z in ball] for y in ball]
            bb = ns(mat, len(ball))
            for v in bb:
                check(all(sum(coeff[ds[y][z]] * s for z, s in zip(ball, v)) == 0 for y in range(n)),
                      "full spectral residual")
        split.append(len(bb))
        for v in bb:
            extend = [0] * n
            for j, s in zip(ball, v):
                extend[j] = s
            basis.append(extend)
    rows = list(zip(*basis))
    check(not ns(rows, len(basis)), "independent split slices")
    check(all(any(row) for row in rows), "constant vector coverage")
    blocks = [len(set(rows[y] for y in range(n) if ds[x][y] == i)) for i in range(d+1)]
    check(sum(blocks) == len(set(rows)), "shell refinement")
    return tuple(split), tuple(blocks)


def compare(label, g, eig, x=0, known=None, orders=False):
    ds, arr = scheme(g)
    sizes = [ds[0].count(l) for l in range(len(arr))]
    vals = [eig] if not orders else [(eig[0],) + pp for pp in it.permutations(eig[1:])]
    results = []
    raw, mm = spectra(arr, sizes, len(g), eig)
    ten = krein(sizes, len(g), raw, mm)
    for seq in vals:
        ix = [eig.index(v) for v in seq]
        if not q_order(ten, ix):
            continue
        u, m = [raw[j] for j in ix], [mm[j] for j in ix]
        split, blocks = nucleus(ds, u, m, x)
        result = (sum(split), sum(blocks))
        if known is not None:
            check(result == known, "reference dimension/classes")
        results.append((seq, split, blocks))
        print(label, "x", x, "eig", seq, "dim", result[0], "rows", result[1], "slices", split, "shells", blocks)
    if not orders:
        check(len(results) == 1, "required Q-order")
    if not results:
        print(label, "no Q-order among all", len(vals), "orders")
    return results


def cube(n, kind):
    cap = (1 << n) - 1
    if kind == "half":
        v = [x for x in range(1 << n) if not wt(x) % 2]
        g = make(v, lambda x, y: wt(x ^ y) == 2)
        eig = tuple(((n - 2*j)**2 - n) // 2 for j in range(n//2 + 1))
    elif kind == "fold":
        v = list(range(1 << (n-1)))
        g = make(v, lambda x, y: min(wt(x ^ y), wt(cap ^ x ^ y)) == 1)
        eig = tuple(n - 4*j for j in range(n//2 + 1))
    else:
        v = list(range(1 << n))
        g = make(v, lambda x, y: wt(x ^ y) == 1)
        eig = tuple(n - 2*j for j in range(n+1))
    return g, eig


def kg(n, flip=False):
    v = [frozenset(p) for p in it.combinations(range(n), 2)]
    return make(v, lambda a, b: bool(a & b) == flip)


def switched():
    v = list(it.combinations(range(8), 2))
    def pair(a, b):
        aa, bb = a[0]//2 == a[1]//2, b[0]//2 == b[1]//2
        return bool(set(a) & set(b)) ^ aa ^ bb
    return make(v, pair)


def twisted():
    sub = {frozenset([0])}
    for dim in range(1, 4):
        sub = {s | frozenset(v ^ a for a in s) for s in sub for v in range(1, 32) if v not in s}
        if dim == 1:
            small = sorted((s for s in sub if max(s) < 16), key=max)
    large = sorted((s for s in sub if max(s) >= 16), key=lambda s: sorted(s))
    def adj(a, b):
        if len(a) == len(b):
            return len(a & b) * 2 == len(a)
        return a <= b or b <= a
    return make(small + large, adj)


def flags():
    return [a for a, b in (("-B", sys.dont_write_bytecode), ("-S", sys.flags.no_site)) if b] + (
        ["-" + "O"*sys.flags.optimize] if sys.flags.optimize else [])


def core():
    compare("Half4", *cube(4, "half"), known=(6, 8))
    compare("Fold6", *cube(6, "fold"), known=(14, 23))
    compare("Cube3", *cube(3, "full"), known=(8, 8))
    compare("Petersen", kg(5), (3, 1, -2), known=(3, 3))
    compare("Kneser7", kg(7), (10, 1, -4), known=(8, 12))


class Root:
    """An element a+b*sqrt(d); d is a positive nonsquare."""
    def __init__(self, a, b, d):
        self.a, self.b, self.d = F(a), F(b), d

    def cast(self, v):
        if isinstance(v, Root):
            check(self.d == v.d, "common field")
            return v
        return Root(v, 0, self.d)

    def __add__(self, v):
        v = self.cast(v)
        return Root(self.a + v.a, self.b + v.b, self.d)

    __radd__ = __add__

    def __neg__(self):
        return Root(-self.a, -self.b, self.d)

    def __sub__(self, v):
        return self + (-self.cast(v))

    def __rsub__(self, v):
        return (-self) + v

    def __mul__(self, v):
        v = self.cast(v)
        return Root(self.a*v.a + self.d*self.b*v.b, self.a*v.b + self.b*v.a, self.d)

    __rmul__ = __mul__

    def inv(self):
        den = self.a*self.a - self.d*self.b*self.b
        return Root(F(self.a, den), F(-self.b, den), self.d)

    def __eq__(self, v):
        v = self.cast(v)
        return self.a == v.a and self.b == v.b

    def __hash__(self):
        return hash(self.a) if not self.b else hash((self.a, self.b, self.d))

    def __bool__(self):
        return bool(self.a or self.b)

    def __ge__(self, v):
        s = self - v
        if s.a >= 0 and s.b >= 0:
            return True
        if s.a <= 0 and s.b <= 0:
            return False
        return (s.a*s.a > s.d*s.b*s.b) == (s.a > 0)

    def __repr__(self):
        return "%s%+dR%d" % (self.a, self.b, self.d) if self.b.denominator == 1 else str((self.a,self.b,self.d))


def rat(v, w):
    if isinstance(w, Root):
        return v * w.inv()
    if isinstance(v, Root):
        return v * F(1, w)
    return F(v, w)


def field_kernel(mat, cols):
    rr, pp = [list(r) for r in mat], []
    for j in range(cols):
        k = len(pp)
        idx = next((i for i in range(k, len(rr)) if rr[i][j]), None)
        if idx is None:
            continue
        rr[k], rr[idx] = rr[idx], rr[k]
        row = [rat(v, rr[k][j]) for v in rr[k]]
        rr[k] = row
        for h in range(len(rr)):
            if h != k and rr[h][j]:
                rr[h] = [a - rr[h][j] * b for a, b in zip(rr[h], row)]
        pp.append(j)
    out = []
    for j in sorted(set(range(cols)) - set(pp)):
        v = [0]*cols
        v[j] = 1
        for k, h in enumerate(pp):
            v[h] = -rr[k][j]
        out.append(v)
    return out


def ns(a, n):
    return field_kernel(a, n) if any(isinstance(v, Root) for r in a for v in r) else kernel(a, n)


def number_rows(v):
    return v if any(isinstance(x, Root) for x in v) else integers(v)


def conf(p, ext=False, peis=False):
    q = p*p if ext else p
    nr = next(i for i in range(2, p) if pow(i, (p-1)//2, p) != 1)
    def mul(a, b):
        a1, a0 = divmod(a, p)
        b1, b0 = divmod(b, p)
        return (a0*b0 + nr*a1*b1) % p + p*((a0*b1+a1*b0) % p)
    for g in range(2, q):
        vals = [1]
        while len(vals) < q:
            t = mul(vals[-1], g)
            if t == 1:
                break
            vals.append(t)
        if len(vals) == q-1:
            break
    check(len(vals) == q-1 and len(set(vals)) == q-1, "primitive field generator")
    conn = {a for k, a in enumerate(vals) if (k % 4 in (0, 1) if peis else not k % 2)}
    def pair(x, y):
        return (x % p - y % p) % p + p*((x//p - y//p) % p) in conn
    z = p if ext else Root(0, 1, p)
    return make(list(range(q)), pair), ((q-1)//2, rat(z-1, 2), rat(-z-1, 2))


def hamming(q, t):
    return make(list(it.product(range(q), repeat=t)), lambda a, b: sum(x != y for x, y in zip(a, b)) == 1)


def witt():
    gen = sum(1 << k for k in [11, 9, 7, 6, 5, 1, 0])
    words = [0]
    for j in range(12):
        words += [w ^ (gen << j) for w in words]
    blocks = []
    for w in words:
        w |= (wt(w) % 2) << 23
        if wt(w) == 8 and (w & 3) == 3:
            blocks.append(w >> 2)
    check(len(blocks) == 77, "Witt hexads")
    vertices = [0] + [1 << k for k in range(22)] + sorted(blocks)
    def edge(a, b):
        if not a or not b:
            return wt(a | b) == 1
        if wt(a) != wt(b):
            return bool(a & b)
        return wt(a) == 6 and not (a & b)
    hs = make(vertices, edge)
    gw = make([b for b in blocks if not b % 2], lambda a, b: not a & b)
    return hs, gw, make(blocks, lambda a, b: not a & b)


def schlafli():
    v = [(k, i) for k in (0, 1) for i in range(6)] + [(2, x) for x in it.combinations(range(6), 2)]
    def skew(a, b):
        i, x = a
        j, y = b
        if i > j:
            return skew(b, a)
        if j < 2:
            return i == j or x == y
        if i < 2:
            return x not in y
        return bool(set(x) & set(y))
    return make(v, skew)


def sylvester():
    v = list(it.product(range(2), range(5), range(5)))
    def adj(a, b):
        t, i, j = a
        s, k, l = b
        if t > s:
            return adj(b, a)
        if t == s:
            return i == k and (j-l) % 5 in (1+t, 4-t)
        return (j+i*k-l) % 5 == 0
    u = [x for x in v if x not in v[:2] and not any(adj(x, h) for h in v[:2])]
    return make(u, adj)


def dodeca():
    def adj(a, b):
        if a//10 != b//10:
            return a % 10 == b % 10
        step = 1 + a//10
        return (a-b) % 10 in (step, 10-step)
    return make(list(range(20)), adj)


def wells():
    g = dodeca()
    ds = [distances(g, x) for x in range(20)]
    c = [s for s in it.combinations(range(20), 4) if all(ds[a][b] == 3 for a, b in it.combinations(s, 2))]
    c = list(map(set, c))
    meet = make(c, lambda a, b: bool(a & b))
    color = [k % 2 for k in distances(meet, 0)]
    h = [set(v) for v in g] + [set() for _ in range(12)]
    for k, subset in enumerate(c):
        for x in subset | {30+color[k]}:
            h[x].add(20+k)
            h[20+k].add(x)
    return [tuple(sorted(s)) for s in h]


def coxeter():
    edges = [(i,(i+1)%24) for i in range(24)]
    edges.extend([(0,24),(2,25),(6,27),(7,24),(8,25),(10,26),(14,27),(15,25),(16,26),(18,24),(22,27),(23,26)])
    edges.extend([(5,11),(9,20),(12,1),(13,19),(17,4),(3,21)])
    e = set(tuple(sorted(pair)) for pair in edges)
    return make(list(range(28)), lambda x, y: tuple(sorted((x, y))) in e)


def sparse6(s):
    n = ord(s[1])-63
    k = (n-1).bit_length()
    bits = "".join(format(ord(c)-63, "06b") for c in s[2:])
    e = set()
    v = 0
    for j in range(0, len(bits)-k, k+1):
        b = int(bits[j])
        x = int(bits[j+1:j+k+1], 2)
        v += b
        if x >= n or v >= n:
            break
        if x > v:
            v = x
        else:
            e.add((x, v))
    return make(list(range(n)), lambda a, b: tuple(sorted((a,b))) in e)


def cycles(n):
    d = n//2
    for s in range(1,d+1):
        if math.gcd(s, n) != 1:
            continue
        lev = [set([j*s % n,-j*s % n]) for j in range(d+1)]
        for i, j, h in it.product(range(d+1), repeat=3):
            sums = [sum((a+b) % n == c for a in lev[i] for b in lev[j]) for c in lev[h]]
            check(len(set(sums)) == 1, "cyclotomic orbit")
            t = 2*max(i,j,h)-i-j-h
            check((t <= 0 or not sums[0]) and (t != 0 or sums[0]), "odd cycle Krein")
        for i in range(1, d):
            outside = [y for y in range(n) if min(y, n-y) > i]
            residues = [(s*y) % n for y in outside]
            check(len(set(residues)) == len(outside) == 2*(d-i), "Vandermonde distinct nodes")
        print("Cycle", n, "frequency", s, "dim=rows", d+1)


def full():
    for n, tag in [(6, "half"), (8, "half"), (8, "fold")]:
        compare(tag + str(n), *cube(n, tag))
    for n in [6, 8, 9]:
        compare("KG"+str(n), kg(n), ((n-2)*(n-3)//2, 1, 3-n), orders=True)
    for x in [0, 1]:
        compare("Chang", switched(), (12, 4, -2), x, orders=True)
    for x in [0, 15]:
        compare("TwGrass", twisted(), (42, 11, -3), x, orders=True)
    compare("T5", kg(5, True), (6, 1, -2), orders=True)
    compare("Clebsch", *cube(5, "fold"), orders=True)
    v = list(it.product(range(4), repeat=2))
    st = {(1,0),(3,0),(0,1),(0,3),(1,1),(3,3)}
    sh = make(v, lambda a,b: ((a[0]-b[0]) % 4, (a[1]-b[1]) % 4) in st)
    compare("Shrikhande", sh, (6, 2, -2), orders=True)
    doob = make(list(it.product(range(16),range(4))), lambda a,b: (
                (a[0] == b[0] and a[1] != b[1]) or (a[1] == b[1] and b[0] in sh[a[0]])))
    compare("Doob(1,1)", doob, (9,5,1,-3), orders=True)
    compare("Schlafli", schlafli(), (16,4,-2), orders=True)
    hs, gw, w22 = witt()
    compare("HS", hs, (22,2,-8), orders=True)
    compare("Gewirtz", gw, (10,2,-4), orders=True)
    compare("M22", w22, (16,2,-6), orders=True)
    for q in (5, 9, 13, 17, 25, 29):
        p = math.isqrt(q)
        compare("Paley"+str(q), *conf(p if p*p == q else q, p*p == q), orders=True)
    compare("Peisert49", *conf(7, True, True), orders=True)
    compare("Latin5", make(list(it.product(range(5), repeat=2)), lambda a,b: (
            a[0] == b[0] or a[1] == b[1] or sum(a) % 5 == sum(b) % 5)), (12,2,-3), orders=True)
    cycles(7)
    cycles(9)
    compare("crown6", make(list(it.product(range(2),range(6))), lambda a,b: a[0] != b[0] and a[1] != b[1]),
            (5,1,-1,-5), orders=True)

    masks = (8190, 516221, 33030267, 3728263, 13315207)
    masks += (22369543, 27695623, 29665049, 23284393, 10424777)
    masks += (11827377, 7001425, 18460257, 20157594, 11373866)
    masks += (21788874, 25850674, 7678802, 13813474, 13752860)
    masks += (7222828, 26373452, 18778548, 19744468, 14791140)

    pa = make(list(range(25)), lambda i,j: masks[i] & (1 << j))
    for x in range(25):
        compare("Paulus25.01", pa, (12, 2, -3), x, orders=True)
    r = Root(0, 1, 5)
    compare("Dodecahedron", dodeca(), (3, r, 1, 0, -2, -r), orders=True)
    compare("Wells", wells(), (5, r, 1, -r, -3), orders=True)
    z = Root(-1, 1, 2)
    compare("Coxeter", coxeter(), (3, 2, z, -1, -2-z), orders=True)
    compare("Sylvester", sylvester(), (5, 2, -1, -3), orders=True)
    sg = ":W__@`AaBbC_CDbDcE`F_AG_@DEH_IgHIJbFGIKaFHILeFGHMdFKN_EKOPaCNPQ`HOQRcGLRS`BKMSTdJKLPTU"
    r = Root(0, 1, 7)
    compare("Klein7", sparse6(sg), (7, r, -1, -r), orders=True)
    compare("CP3", make(list(range(6)), lambda x,y: x//2 != y//2), (4,0,-2), known=(5,6))
    compare("H33", hamming(3,3), (6,3,0,-3), known=(8,8))
    for d in (2,3,4):
        v = [sum(1 << i for i in h) for h in it.combinations(range(2*d), d)]
        g = make(v, lambda x,y: wt(x ^ y) == 2)
        eig = tuple((d-j)**2-j for j in range(d+1))
        compare("balanced-J"+str(d), g, eig)
    subs = {frozenset((0,))}
    for step in range(2):
        subs = {s | frozenset(t ^ a for a in s) for s in subs for t in range(1,16) if t not in s}
    v = sorted(subs,key=lambda s: sorted(s))
    g = make(v, lambda a,b: len(a & b) == 2)
    compare("balanced-Grassmann-q2-D2", g, (18,3,-3))
    x = v[0]
    line = frozenset((0,min(x-{0})))
    t = min(set(range(16))-x)
    h = x | frozenset(t ^ y for y in x)
    c1 = {i for i,s in enumerate(v) if line <= s}
    c2 = {i for i,s in enumerate(v) if s <= h}
    check(len(c1) == len(c2) == 7 and len(c1 & c2) == 3, "balanced flag")
    ds, arr = scheme(g)
    u, m = spectra(arr, [ds[0].count(j) for j in range(3)], len(g), (18,3,-3))
    ed = u[-1]
    for c in (c1,c2):
        check(all(sum(ed[ds[y][z]] for z in c) == 0 for y in range(len(g))), "clique spectral cutoff")
    ss = (c1 & c2)-{0}
    a = sum(ed[ds[y][z]] for y in ss for z in ss)
    b = sum(ed[ds[0][z]] for z in ss)
    check(a-b*b == F(14,9), "flag Gram minor")
    print("balanced flag", sorted(ss), "scaled Gram determinant", a-b*b)
    more_witt()


def more_witt():
    gen = sum(1 << k for k in [11,9,7,6,5,1,0])
    words = [0]
    for j in range(12):
        words += [v ^ (gen << j) for v in words]
    seven = [w for w in words if wt(w) == 7]
    eight = [w for w in words if wt(w) == 8]
    check((len(seven),len(eight)) == (253,506), "Golay weights")
    compare("M23-rank3", make(seven, lambda a,b: wt(a & b) == 1), (112,2,-26), orders=True)
    compare("truncated-Witt", make(eight, lambda a,b: not a & b), (15,4,-3,-8), orders=True)
    # The perfect Golay coset graph is determined here by its Cayley syndrome generators.
    def rem(v):
        while v.bit_length() >= 12:
            v ^= gen << (v.bit_length()-12)
        return v
    single = [rem(1 << j) for j in range(23)]
    d = [-1]*2048
    d[0] = 0
    q = [0]
    for h in q:
        for s in single:
            if d[h ^ s] < 0:
                d[h ^ s] = d[h]+1
                q.append(h ^ s)
    check(len(q) == len(d), "coset connectivity")
    arr = []
    for i in range(4):
        count = {tuple(sum(d[h ^ s] == i+j for s in single) for j in (-1,0,1)) for h in q if d[h] == i}
        check(len(count) == 1, "translation invariant coset")
        arr.append(count.pop())
    sizes = [d.count(i) for i in range(4)]
    raw, m = spectra(arr,sizes,len(d),(23,7,-1,-9))
    ten = krein(sizes,len(d),raw,m)
    orders = [p for p in it.permutations(range(4)) if p[0] == 0 and q_order(ten,p)]
    check(not orders, "perfect Golay coset graph gate")
    print("Golay23-cosets", sizes, "no Q-order among all 6 orders")


MUT = [
    ("d[x] = 0", "d[x] = 1"),
    ("d[k] = d[h] + 1", "d[k] = d[h] + 2"),
    ("a = [F(1)]", "a = [F(2)]"),
    ("(t - h) * a[l]", "(t + h) * a[l]"),
    ("c * a[l-1] if l", "-c * a[l-1] if l"),
    ("a.append(rat(r, b))", "a.append(rat(r, b+1))"),
    ("mm = rat(n, sum", "mm = rat(n+1, sum"),
    ("k * v * v for", "k * v * v + 1 for"),
    ("m.append(int(mm))", "m.append(int(mm)+1)"),
    ("out[i, j, h] = q", "out[i, j, h] = q+1"),
    ("q = ten[perm[i], perm[j], perm[h]]", "q = ten[perm[0], perm[j], perm[h]]"),
    ("max(i, j, h) * 2", "max(i, j, h) * 3"),
    ("for j in range(cols):", "for j in range(1, cols):"),
    ("t // z * b - s // z * c", "t // z * b + s // z * c"),
    ("F(-sum(e * f", "F(sum(e * f"),
    ("if l <= i]", "if l < i]"),
    ("bb = [[1] * n]", "bb = [[0] * n]"),
    ("range(d-i+1, d+1)", "range(d-i, d+1)"),
    ("coeff[ds[y][z]] for z in ball", "coeff[ds[x][z]] for z in ball"),
    ("split.append(len(bb))", "split.append(max(0, len(bb)-1))"),
    ("if not wt(x) % 2]", "if not wt(x) % 3]"),
    ("wt(x ^ y) == 2)", "wt(x ^ y) == 1)"),
    ("(n - 2*j)**2", "(n - j)**2"),
    ("min(wt(x ^ y), wt(cap ^ x ^ y))", "max(wt(x ^ y), wt(cap ^ x ^ y))"),
    ("n - 4*j for j", "n - 2*j for j"),
    ("bool(a & b) == flip", "bool(a & b) != flip"),
]


def mutations():
    data = Path(__file__).read_bytes()
    s = data.decode("ascii")
    a, b = s.split("\nMUT = ", 1)
    tags = []
    with tempfile.TemporaryDirectory(prefix="nucleus-mut-") as td:
        for ix, (old, new) in enumerate(MUT):
            lines = a.splitlines(keepends=True)
            candidates = [k for k, val in enumerate(lines) if old in val]
            check(candidates, "mutation source %d" % ix)
            j = candidates[0]
            lines[j] = lines[j].replace(old, new, 1)
            edited = "".join(lines) + "\nMUT = " + b
            check(sum(l != r for l,r in zip(s.splitlines(), edited.splitlines())) == 1, "one physical line")
            compile(edited, "physical", "exec")
            path = Path(td, "mut_%02d.py" % ix)
            path.write_bytes(edited.encode("ascii"))
            cmd = [sys.executable] + flags() + [str(path), "--child", ",".join(flags())]
            proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=40)
            good = proc.returncode == 7 and proc.stdout.startswith(b"KILLED:") and not proc.stderr
            check(good, "physical mutation %s [%s, %r, %r]" % (old, proc.returncode, proc.stdout[-80:],
                                                                proc.stderr[-100:]))
            tags.append(proc.stdout.decode("ascii").strip())
    for ix, tag in enumerate(tags, 1):
        print("M%02d" % ix, tag)
    print("physical_kills", len(tags), "of", len(MUT))


def main():
    args = sys.argv[1:]
    if args[:1] == ["--child"]:
        check(args[1] == ",".join(flags()), "native flags")
        from contextlib import redirect_stdout
        from io import StringIO
        with redirect_stdout(StringIO()):
            try:
                core()
            except Failure as exc:
                failure = str(exc)
            else:
                failure = ""
        if failure:
            print("KILLED:" + failure)
            return 7
    elif args == ["--mutate"]:
        mutations()
    elif not args:
        core()
        full()
    else:
        raise Failure("unknown arguments")
    return 0


if __name__ == "__main__":
    sys.exit(main())
