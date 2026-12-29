"""Exact small-field audit; no network or external packages. Default: all examples. Option: --mutate."""
import collections
import functools
import itertools
import math
import os
import subprocess
import sys
import tempfile

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")


def check(ok, tag):
    if not ok:
        raise ValueError("AUDIT: " + tag)


class Field:
    def __init__(self, p, ext=False):
        self.p = p
        self.b = p * p if ext else p
        self.a, self.m = [], []
        for x in range(self.b):
            ar, mr = [], []
            for y in range(self.b):
                u, v = x % p, x // p
                z, t = y % p, y // p
                ar.append((u + z) % p + p * ((v + t) % p))
                # Extension: i*i = i+1 at 2, -1 at 3.
                c = 1 if p == 2 else -1
                k = 1 if p == 2 else 0
                mr.append((u*z + c*v*t) % p + p*((u*t + v*z + k*v*t) % p))
            self.a.append(ar)
            self.m.append(mr)
        self.neg = [r.index(0) for r in self.a]
        self.iv = [0] + [r.index(1) for r in self.m[1:]]

    def pw(self, x, n):
        r = 1
        while n:
            if n % 2:
                r = self.m[r][x]
            x = self.m[x][x]
            n //= 2
        return r

    def sm(self, seq):
        r = 0
        for x in seq:
            r = self.a[r][x]
        return r

    def dot(self, s, t):
        return self.sm(self.m[x][y] for x, y in zip(s, t))

    def normalized(self, u):
        c = self.iv[next(x for x in u if x)]
        return tuple(self.m[c][x] for x in u)


def unit(n, i):
    return tuple(int(j == i) for j in range(n))


def frames(f, n, norm, pair):
    basis = [unit(n, i) for i in range(n)]
    universe = list(itertools.product(range(f.b), repeat=n))
    cand = [[u for u in universe if any(u) and norm(u) == norm(x)] for x in basis]
    gram = [[pair(x, y) for y in basis] for x in basis]
    # Every complete frame is independent: it has the prescribed nonsingular matrix of pairings.
    @functools.lru_cache(None)
    def pairing(x, y):
        return pair(x, y)

    def walk(cols):
        j = len(cols)
        if j == n:
            yield tuple(cols)
            return
        for v in cand[j]:
            if all(pairing(u, v) == gram[i][j] for i, u in enumerate(cols)):
                yield from walk(cols + (v,))
    return list(walk(())), universe


def perm_sign(p):
    return sum(x > y for i, x in enumerate(p) for y in p[i+1:]) % 2


def determinant(f, cols):
    r = 0
    for perm in itertools.permutations(range(len(cols))):
        t = f.neg[1] if perm_sign(perm) else 1
        for j, i in enumerate(perm):
            t = f.m[t][cols[j][i]]
        r = f.a[r][t]
    return r


def mm(f, u, v):
    rows = tuple(zip(*u))
    return tuple(tuple(f.dot(row, c) for row in rows) for c in v)


def derived(f, group):
    n = len(group[0])
    one = tuple(unit(n, i) for i in range(n))
    inv = {x: next(y for y in group if mm(f, x, y) == one) for x in group}
    comm = {mm(f, mm(f, x, y), mm(f, inv[x], inv[y])) for x in group for y in group}
    seen, layer = {one}, {one}
    while layer:
        layer = {mm(f, x, y) for x in layer for y in comm} - seen
        seen |= layer
    return seen


class Ring:
    def __init__(self, f, n):
        self.f, self.n = f, n
        self.one = {(0,)*n: 1}
        self.x = [{unit(n, i): 1} for i in range(n)]

    def add(self, a, b, c=1):
        out = a.copy()
        for e, v in b.items():
            t = self.f.a[out.get(e, 0)][self.f.m[v][c]]
            if t:
                out[e] = t
            elif e in out:
                del out[e]
        return out

    def sum(self, seq):
        return functools.reduce(self.add, seq, {})

    def mul(self, a, b):
        out = {}
        for e, u in a.items():
            for h, v in b.items():
                k = tuple(i+j for i, j in zip(e, h))
                out[k] = self.f.a[out.get(k, 0)][self.f.m[u][v]]
        return {k: v for k, v in out.items() if v}

    def power(self, a, e):
        r = self.one
        while e:
            if e % 2:
                r = self.mul(r, a)
            e //= 2
            if e:
                a = self.mul(a, a)
        return r

    def prod(self, seq):
        return functools.reduce(self.mul, seq, self.one)

    def lin(self, v):
        return {unit(self.n, j): c for j, c in enumerate(v) if c}

    def ev(self, a, u):
        def term(e, v):
            for i, j in zip(e, u):
                v = self.f.m[v][self.f.pw(j, i)]
            return v
        return self.f.sm(term(e, v) for e, v in a.items())

    def op(self, a, i):
        out = {}
        for e, c in a.items():
            def split(j, left, ex, v):
                if j == self.n:
                    if not left:
                        k = tuple(ex)
                        out[k] = self.f.a[out.get(k, 0)][v]
                    return
                for t in range(min(left, e[j])+1):
                    w = self.f.m[v][math.comb(e[j], t) % self.f.p]
                    if w:
                        split(j+1, left-t, ex+[e[j]+t*(self.f.b-1)], w)
            split(0, i, [], c)
        return {k: v for k, v in out.items() if v}

    def coefficient(self, laws, e):
        coeff = [self.one] + [{} for i in range(e)]
        for i, v in enumerate(laws):
            t = self.lin(v)
            for j in range(min(i+1, e), 0, -1):
                coeff[j] = self.add(coeff[j], self.mul(t, coeff[j-1]))
        return coeff[e]

    def insert(self, basis, row):
        while row:
            k = max(row)
            c = row[k]
            if k not in basis:
                basis[k] = {e: self.f.m[x][self.f.iv[c]] for e, x in row.items()}
                return 1
            row = self.add(row, basis[k], self.f.neg[c])
        return 0

    def seeds(self, gg):
        # Given ordinary generating polynomials (justified separately), Cartan preserves I^2.
        ds = [sum(next(iter(x))) for x in gg]
        survive = []
        for d in sorted(set(ds)):
            mat = {}
            def walk(i, left, factors):
                if left == 0:
                    if len(factors) >= 2:
                        self.insert(mat, self.prod(factors))
                    return
                for j in range(i, len(gg)):
                    if ds[j] <= left:
                        walk(j, left-ds[j], factors+[gg[j]])
            walk(0, d, [])
            for x, h in zip(gg, ds):
                i, rem = divmod(d-h, self.f.b-1)
                if i > 0 and rem == 0:
                    self.insert(mat, self.op(x, i))
            for x, h in zip(gg, ds):
                if h == d and self.insert(mat, x):
                    survive.append(d)
        return tuple(survive)


def char_product(f, cols, forms):
    # Transform actual linear factors under X -> gX; normalization handles the scalar of each.
    cs, targets = 1, set()
    for v in forms:
        raw = tuple(f.dot(v, c) for c in cols)
        targets.add(f.normalized(raw))
        cs = f.m[cs][next(x for x in raw if x)]
    check(targets == forms, "factor permutation")
    return cs


def ortho3():
    f = Field(3)
    group, vs = frames(f, 3, lambda v: f.dot(v, v), f.dot)
    det = {g: determinant(f, g) for g in group}
    special = {g for g in group if det[g] == 1}
    omega = derived(f, group)
    check((len(group), len(special), len(omega)) == (48, 24, 12), "ternary group orders")
    lines = [{f.normalized(v) for v in vs if f.dot(v, v) == t} for t in (1, 2)]
    check(tuple(map(len, lines)) == (3, 6), "two colors")
    chars = {g: tuple(char_product(f, g, a) for a in lines) for g in group}
    check(all(f.m[x][y] == det[g] for g, (x, y) in chars.items()), "determinant sign")
    check({g for g in group if chars[g] == (1, 1)} == omega, "commutator characters")
    for j, bundle in enumerate(lines):
        for u in bundle:
            def refl(v):
                t = f.m[2][f.m[f.dot(u, v)][f.iv[f.dot(u, u)]]]
                return tuple(f.a[x][f.neg[f.m[t][y]]] for x, y in zip(v, u))
            c = chars[tuple(refl(unit(3, i)) for i in range(3))]
            check(c[j] == 2 and c[1-j] == 1, "reflection sign at its own plane")
    r = Ring(f, 3)
    x = r.x
    z = [r.power(v, 2) for v in x]
    e1 = r.sum(z)
    e2 = r.sum(r.mul(z[i], z[j]) for i, j in itertools.combinations(range(3), 2))
    e3 = r.prod(z)
    d0, d1 = [r.prod(r.lin(v) for v in s) for s in lines]
    check(r.power(d0, 2) == e3, "relative square")
    # P^1 e1 = 2(e1^2 - 2 e2) in characteristic three.
    check(r.op(e1, 1) == r.add({}, r.add(r.power(e1, 2), e2), 2), "correct sign")
    ob = [e1, e2, e3]
    results = [r.seeds(ob), r.seeds(ob+[r.mul(d0, d1)]), r.seeds(ob+[d0, d1])]
    check(results == [(2, 6), (2, 6, 9), (2, 3, 6)], "ternary quotient degrees")
    print("O3(3), SO3(3), derived: 48/24/12; factor orbits 3,6; K", results)


def ortho4(q):
    f = Field(q)
    r = Ring(f, 4)
    a, b, c, d = r.x
    quad = r.sum([r.mul(a, b), r.power(c, 2), r.power(d, 2)])
    if q == 2:
        quad = r.add(quad, r.mul(c, d))
    def norm(x):
        return (x[0]*x[1]+x[2]**2+x[3]**2+(q == 2)*x[2]*x[3]) % q
    def pol(v, w):
        return (norm(tuple((a+b) % q for a, b in zip(v, w)))-norm(v)-norm(w)) % q
    group, vs = frames(f, 4, norm, pol)
    check(len(group) == 2*q*q*(q*q-1)*(q*q+1), "four dimensional full group")
    ones = [u for u in vs if norm(u) == 1]
    check(len(ones) == q*(q*q+1), "orthogonal unit orbit")
    null = {f.normalized(v) for v in vs if any(v) and norm(v) == 0}
    check(len(null) == q*q+1, "elliptic quadric")
    check(all(pol(u, v) != 0 for u, v in itertools.combinations(null, 2)), "no rational null plane")
    xx = [r.x]
    for i in (1, 2):
        xx.append([r.power(v, q**i) for v in r.x])
    xi = [r.sum(r.add({}, r.mul(r.x[i], y[j]), pol(unit(4, i), unit(4, j)))
                for i in range(4) for j in range(4)) for y in xx[1:]]
    check(r.op(quad, 1) == xi[0], "polar coefficient")
    check(r.op(xi[0], q) == xi[1], "second polar coefficient")
    e = q*q*(q-1)
    laws = [tuple(pol(unit(4, i), v) for i in range(4)) for v in ones]
    last = r.coefficient(laws, e)
    for v in null:
        hist = collections.Counter(f.dot(v, l) for l in laws)
        check(all(hist[i] == q*q for i in range(1, q)), "orthogonal orbit evaluation")
        check(r.ev(last, v) != 0, "E separates elliptic quadric")
    gpol = [quad] + xi + [last]
    ds = tuple(sum(next(iter(a))) for a in gpol)
    check(math.prod(ds) == len(group), "orthogonal parameter rank")
    k = r.seeds(gpol)
    check(k == (2, e), "four-dimensional quotient")
    if q == 3:
        bundles = [{f.normalized(tuple(pol(unit(4, i), v) for i in range(4)))
                    for v in vs if norm(v) == a} for a in (1, 2)]
        check([len(s) for s in bundles] == [15, 15], "minus four square classes")
        for g in group:
            c0, c1 = (char_product(f, g, s) for s in bundles)
            check(f.m[c0][c1] == determinant(f, g), "minus even determinant")
    print("O4-("+str(q)+"): order", len(group), "unit vectors", len(ones), "parameters", ds, "K", k)


def unitary(q):
    f = Field(q, True)
    r = Ring(f, 3)
    def polar(x, y):
        return f.dot(x, tuple(f.pw(t, q) for t in y))
    def norm(x):
        return polar(x, x)
    group, vs = frames(f, 3, norm, polar)
    gsize = q**3*(q+1)*(q*q-1)*(q**3+1)
    check(len(group) == gsize, "unitary group order")
    dets = [determinant(f, g) for g in group]
    check(set(collections.Counter(dets).values()) == {gsize//(q+1)}, "determinant fibers")
    m = [v for v in vs if norm(v) == 1]
    check(len(m) == q*q*(q**3+1), "unit Hermitian orbit")
    laws = [tuple(f.pw(x, q) for x in v) for v in m]
    forms = {f.normalized(v) for v in laws}
    d = len(forms)
    check(d == q*q*(q*q-q+1), "unitary line product degree")
    # A matrix permutes the normalized polar factors; multiply the actual transport scalars.
    listed = sorted(forms)
    values = {v: [f.dot(u, v) for u in listed] for v in m}
    translate = {u: (f.normalized(u), next(c for c in u if c)) for u in vs if any(u)}
    for g, t in zip(group, dets):
        cc, permuted = 1, set()
        for raw in zip(*(values[v] for v in g)):
            u, c = translate[raw]
            permuted.add(u)
            cc = f.m[cc][c]
        check(permuted == forms and cc == t, "unitary determinant, not its inverse")
    h = r.sum(r.power(x, q+1) for x in r.x)
    j = r.sum(r.power(x, q**3+1) for x in r.x)
    check(r.op(h, q) == j and bool(j), "Hermitian operation")
    null = {f.normalized(v) for v in vs if any(v) and norm(v) == 0}
    e = q**3*(q*q-1)
    check(len(null) == q**3+1, "Hermitian curve")
    for v in null:
        hist = collections.Counter(f.dot(v, l) for l in laws)
        check(hist[0] == q*q*(q+1), "isotropic zero multiplicity")
        check(all(hist[i] == q**3 for i in range(1, f.b)), "isotropic nonzero multiplicity")
        check(any(f.dot(v, l) == 0 for l in forms), "unitary D at isotropic line")
    check((q+1)*(q**3+1)*e == len(group), "unitary parameter rank")
    if q == 2:
        delta = r.prod(r.lin(v) for v in forms)
        ee = r.coefficient(laws, e)
        check(all(r.ev(ee, v) == 1 for v in null), "unitary parameter coefficient")
        k1, k2 = r.seeds([h, j, ee]), r.seeds([h, j, ee, delta])
        check(k1 == (3, 24) and k2 == (3, 12, 24), "small unitary quotient")
    else:
        # E as exact orbit-polynomial coefficient, not expanded in three variables at q=3.
        # Restriction to a rational line and the determinant grading rule out all decompositions/hits.
        iso = next(iter(sorted(null)))
        univar = [1] + [0]*e
        for l in laws:
            val = f.dot(iso, l)
            for z in range(e, 0, -1):
                univar[z] = f.a[univar[z]][f.m[univar[z-1]][val]]
        check(univar[e] != 0 and not any(univar[e-1:e]), "unitary 216 coefficient")
        check((q+1)*d > max(e, q**3+1) and d > q+1, "unitary wraparound")
        k1, k2 = (q+1, e), tuple(sorted([q+1, d, e]))
        check(k1 == (4, 216) and k2 == (4, 63, 216), "large ternary unitary degrees")
    print("U3/SU3 q="+str(q), "orders", len(group), dets.count(1), "unit orbit", len(m), "K", k1, k2)


def split():
    f = Field(2)
    r = Ring(f, 4)
    x, y, z, w = r.x
    def plane(x, y):
        return r.sum([r.power(x, 2), r.mul(x, y), r.power(y, 2)])
    a, c = plane(x, y), plane(z, w)
    b, d = r.op(a, 1), r.op(c, 1)
    h, ac = r.add(a, c), r.mul(a, c)
    dd, mix = r.mul(b, d), r.add(r.mul(a, d), r.mul(b, c))
    check(r.op(ac, 1) == mix, "split mixed class")
    check(r.op(ac, 2) == r.add(dd, r.mul(ac, h)), "split fourth power expansion")
    check(r.seeds([h, r.add(b, d), ac, dd, mix]) == (2, 4), "split quotient")
    f = Field(3)
    def norm(v):
        return (v[0]*v[1]+v[2]*v[3]) % 3
    def pol(v, w):
        return (v[0]*w[1]+v[1]*w[0]+v[2]*w[3]+v[3]*w[2]) % 3
    group, vs = frames(f, 4, norm, pol)
    check(len(group) == 1152, "split orthogonal four")
    bundles = [{f.normalized(tuple(pol(unit(4, i), v) for i in range(4)))
                for v in vs if norm(v) == a} for a in (1, 2)]
    check([len(s) for s in bundles] == [12, 12], "split square classes")
    for g in group:
        c0, c1 = (char_product(f, g, s) for s in bundles)
        check(f.m[c0][c1] == determinant(f, g), "split even determinant")
    print("O4+(2) K (2, 4); O4+(3) 1152 determinant checks, 12+12 factors")


def basics():
    for p in (2, 3):
        f = Field(p, True)
        check(all(f.pw(x, p*p) == x for x in range(f.b)), "field order")
        check(all(f.pw(x, p+1) < p for x in range(f.b)), "norm lands in prime field")
        r = Ring(f, 2)
        x, y = r.x
        l = r.lin((p, 1))
        v = r.prod([l, x, y, y])
        for i in range(6):
            u = r.sum(r.mul(r.op(l, j), r.op(r.prod([x, y, y]), i-j)) for j in range(i+1))
            check(u == r.op(v, i), "Cartan expansion")
        check(r.op(l, 1) == r.power(l, f.b), "field-linear operation on nonprime coefficient")
        check(r.op(r.add({}, v, p), 2) == r.add({}, r.op(v, 2), p), "scalar preserved")
    print("F4 and F9 exact field linearity, Cartan, and instability controls")


def monomial_spaces(r, group, top):
    # All ternary O3 matrices are monomial. An orbit supports one fixed linear combination
    # iff the scalar transport around each loop in its stabilizer is trivial.
    maps = []
    for g in group:
        dirs, coeff = [], []
        for row in zip(*g):
            col = [j for j in range(3) if row[j]]
            check(len(col) == 1, "signed monomial frame")
            dirs.append(col[0])
            coeff.append(row[col[0]])
        maps.append((dirs, coeff))
    spaces = []
    for d in range(top+1):
        unseen = {(i, j, d-i-j) for i in range(d+1) for j in range(d+1-i)}
        inv = []
        while unseen:
            e = min(unseen)
            row, fixed = {}, True
            for p, c in maps:
                v, t = [0]*3, 1
                for j in range(3):
                    v[p[j]] = e[j]
                    t = r.f.m[t][r.f.pw(c[j], e[j])]
                v = tuple(v)
                if v in row and row[v] != t:
                    fixed = False
                row[v] = t
            unseen.difference_update(row)
            if fixed:
                inv.append(row)
        spaces.append(inv)
    return spaces


def direct_seeds(r, spaces):
    out = []
    for d in range(1, len(spaces)):
        mat = {}
        for i in range(1, d//2+1):
            for a in spaces[i]:
                for b in spaces[d-i]:
                    r.insert(mat, r.mul(a, b))
        for i in range(1, (d-1)//(r.f.b-1)+1):
            for a in spaces[d-i*(r.f.b-1)]:
                r.insert(mat, r.op(a, i))
        nd = len(mat)
        for a in spaces[d]:
            if r.insert(mat, a):
                out.append(d)
        check(len(mat) == len(spaces[d]) and nd <= len(mat), "operations land in fixed space")
    return tuple(out)


def more3():
    f, r = Field(3), Ring(Field(3), 3)
    g, vs = frames(f, 3, lambda v: f.dot(v, v), f.dot)
    sub = [g, [a for a in g if determinant(f, a) == 1], derived(f, g)]
    result = [direct_seeds(r, monomial_spaces(r, a, 12)) for a in sub]
    check(result == [(2, 6), (2, 6, 9), (2, 3, 6)], "direct ternary fixed quotient")
    print("Independent monomial fixed spaces through degree 12:", result)


def moreu():
    # First impose norm-one diagonal scalings and permutations. In characteristic two
    # all permutations lie in SU. Impose extra frames; certify generation by group order.
    f = Field(2, True)
    r = Ring(f, 3)
    def polar(x, y):
        return f.dot(x, tuple(f.pw(a, 2) for a in y))
    g, vs = frames(f, 3, lambda v: polar(v, v), polar)
    one = tuple(unit(3, i) for i in range(3))
    sw = [tuple(one[j] for j in p) for p in ((1, 0, 2), (1, 2, 0))]
    def diag(s):
        return tuple(tuple(t*x for t in col) for x, col in zip(s, one))
    herm = [((1, 1, 1), (1, 2, 3), (1, 3, 2)), ((1, 1, 2), (1, 2, 1), (3, 2, 2))]
    check(all(a in g and determinant(f, a) == 1 for a in herm), "extra special frames")
    pw = [[[r.power(r.lin(row), i) for i in range(25)] for row in zip(*a)] for a in herm]
    def moved(m, a):
        return r.prod(root[i] for root, i in zip(pw[a], m))
    totals = []
    for su in (False, True):
        gens = sw + herm + [diag((2, 3, 1)), diag((1, 2, 3))]
        if not su:
            gens.append(diag((2, 1, 1)))
        seen, layer = {one}, {one}
        while layer:
            layer = {mm(f, a, b) for a in layer for b in gens} - seen
            seen |= layer
        check(len(seen) == (216 if su else 648), "unitary generator closure")
        spaces = []
        for d in range(25):
            mat, fixed = {}, []
            for i in range(d+1):
                for j in range(i, d+1):
                    k = d-i-j
                    if k < j or len({i % 3, j % 3, k % 3}) != 1 or (not su and i % 3):
                        continue
                    orbit = {a: 1 for a in itertools.permutations((i, j, k))}
                    row = {}
                    for t in range(len(herm)):
                        diff = r.add(orbit, r.sum(moved(a, t) for a in orbit))
                        row.update({(t, e): v for e, v in diff.items()})
                    witness = orbit
                    while row:
                        key = max(row)
                        c = row[key]
                        if key not in mat:
                            mat[key] = (r.add({}, row, f.iv[c]), r.add({}, witness, f.iv[c]))
                            break
                        rr, ww = mat[key]
                        row, witness = r.add(row, rr, c), r.add(witness, ww, c)
                    else:
                        fixed.append(witness)
            spaces.append(fixed)
        ret = direct_seeds(r, spaces)
        check(ret == ((3, 12, 24) if su else (3, 24)), "direct Hermitian fixed quotient")
        totals.append((sum(map(len, spaces)), ret))
    print("Independent F4 unitary matrix kernels through degree 24 (sum of dimensions, K):", totals)


# Format: test case, unique fragment in the executable algorithm, replacement.
MUTATIONS = [
    ("o3", "if det[g] == 1", "if det[g] != 1 and g[0] == (1, 0, 0)"),
    ("o3", "for t in (1, 2)]", "for t in (2, 1)]"),
    ("o3", "c = self.iv[next(x for x in u if x)]", "c = 1"),
    ("o3", "cs = f.m[cs][next(x for x in raw if x)]", "cs = 1"),
    ("o3", "mm(f, inv[x], inv[y])", "mm(f, inv[y], inv[x])"),
    ("o3", "        r = f.a[r][t]", "        r = t"),
    ("o3", "e3 = r.prod(z)", "e3 = r.sum(z)"),
    ("o3", "e1 = r.sum(z)", "e1 = r.prod(z)"),
    ("o3", "e2 = r.sum(r.mul(z[i], z[j])", "e2 = r.sum(r.mul(z[i], z[i])"),
    ("o3", "ob = [e1, e2, e3]", "ob = [e1, e2, e2]"),
    ("o3", "if len(factors) >= 2:", "if len(factors) >= 1:"),
    ("o3", "if i > 0 and rem == 0:", "if i >= 0 and rem == 0:"),
    ("o3", "        for d in sorted(set(ds)):", "        for d in sorted(set(ds))[1:]:"),
    ("o3", "for t in range(min(left, e[j])+1):", "for t in range(min(left, e[j])):"),
    ("base", "math.comb(e[j], t) % self.f.p", "1"),
    ("base", "ex+[e[j]+t*(self.f.b-1)]", "ex+[e[j]+t*(self.f.p-1)]"),
    ("om2", "ones = [u for u in vs if norm(u) == 1]", "ones = [u for u in vs if norm(u) == 0]"),
    ("om2", "        quad = r.add(quad, r.mul(c, d))", "        quad = r.add(quad, r.mul(b, d))"),
    ("om2", "tuple(pol(unit(4, i), v) for i in range(4)) for v in ones", "unit(4, 0) for v in ones"),
    ("om2", "e = q*q*(q-1)", "e = q*q*(q-1)+1"),
    ("om2", "xx.append([r.power(v, q**i)", "xx.append([r.power(v, i)"),
    ("om2", "gpol = [quad] + xi + [last]", "gpol = [quad] + xi + [quad]"),
    ("om2", "coeff[j] = self.add(coeff[j], self.mul(t, coeff[j-1]))", "coeff[j] = self.mul(t, coeff[j-1])"),
    ("om2", "for j in range(min(i+1, e), 0, -1):", "for j in range(1, min(i+1, e)+1):"),
    ("om3", "xx = [r.x]", "xx = [r.x, r.x]"),
    ("u2", "f.pw(x, q) for x in v) for v in m", "f.pw(x, q+1) for x in v) for v in m"),
    ("u2", "h = r.sum(r.power(x, q+1) for x in r.x)", "h = r.sum(r.power(x, q) for x in r.x)"),
    ("u2", "j = r.sum(r.power(x, q**3+1) for x in r.x)", "j = r.sum(r.power(x, q**2+1) for x in r.x)"),
    ("u2", "e = q**3*(q*q-1)", "e = q**2*(q*q-1)"),
    ("u2", "        delta = r.prod(r.lin(v) for v in forms)", "        delta = r.prod(r.lin(v) for v in laws)"),
    ("u2", "        ee = r.coefficient(laws, e)", "        ee = r.coefficient(laws, e-1)"),
    ("u2", "m = [v for v in vs if norm(v) == 1]", "m = [v for v in vs if norm(v) == 0]"),
    ("u3", "univar[z] = f.a[univar[z]][f.m[univar[z-1]][val]]", "univar[z] = f.m[univar[z-1]][val]"),
    ("u3", "tuple(sorted([q+1, d, e]))", "tuple(sorted([q+1, q*d, e]))"),
    ("sp", "h, ac = r.add(a, c), r.mul(a, c)", "h, ac = r.add(a, c), r.add(a, c)"),
    ("sp", "dd, mix = r.mul(b, d),", "dd, mix = r.mul(a, d),"),
    ("sp", "b, d = r.op(a, 1), r.op(c, 1)", "b, d = r.op(a, 2), r.op(c, 1)"),
    ("fu", "if not su:", "if su:"),
    ("fu", "r.insert(mat, r.op(a, i))", "r.insert(mat, r.op(a, 0))"),
    ("fo", "            if fixed:", "            if True:"),
]


def mutations():
    with open(__file__, "rb") as src:
        raw = src.read().decode("ascii")
    front, tail = raw.split("# Format: test case,", 1)
    opts = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
    lines_used = set()
    with tempfile.TemporaryDirectory() as td:
        for i, (case, old, new) in enumerate(MUTATIONS):
            check(front.count(old) == 1 and "\n" not in old+new, "unique physical edit "+str(i))
            off = front.index(old)
            no = front.count("\n", 0, off)
            check(no not in lines_used, "distinct mutated line "+str(i))
            lines_used.add(no)
            path = os.path.join(td, "variant"+str(i)+".py")
            edited = front.replace(old, new) + "# Format: test case," + tail
            with open(path, "wb") as target:
                target.write(edited.encode("ascii"))
            run = subprocess.run([sys.executable]+opts+[path, "--case", case], capture_output=True, timeout=90)
            check(run.returncode != 0 and b"ValueError: AUDIT:" in run.stderr, "not killed cleanly "+str(i))
    print("Mutations rejected by mathematical checks:", len(lines_used), "of", len(MUTATIONS))


CASES = {"base": basics, "o3": ortho3, "om2": lambda: ortho4(2), "om3": lambda: ortho4(3),
         "u2": lambda: unitary(2), "u3": lambda: unitary(3), "sp": split, "fo": more3, "fu": moreu}


def main():
    if sys.argv[1:] == ["--mutate"]:
        mutations()
    elif len(sys.argv) == 3 and sys.argv[1] == "--case":
        CASES[sys.argv[2]]()
    else:
        check(len(sys.argv) == 1, "unknown argument")
        for case in CASES.values():
            case()


if __name__ == "__main__":
    main()

