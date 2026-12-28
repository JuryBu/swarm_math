"""Standalone blind referee checks. Default: computations. --mutants: dual-mode physical adversarial tests."""
import ast
import itertools as it
import math
import os
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Bad(Exception):
    pass


def eq(actual, expected, label):
    if actual != expected:
        raise Bad(label)


def mul(a, b):
    return tuple(a[x] for x in b)


def inv(a):
    b = [0] * len(a)
    for i, x in enumerate(a):
        b[x] = i
    return tuple(b)


def cycle_type(a):
    seen = set()
    out = []
    for i in range(len(a)):
        if i not in seen:
            j, n = i, 0
            while j not in seen:
                seen.add(j)
                j = a[j]
                n += 1
            out.append(n)
    return tuple(sorted(out))


def even(a):
    return (len(a) - len(cycle_type(a))) % 2 == 0


def cn(g, *xs):
    return [t for t in g if all(mul(t, x) == mul(x, t) for x in xs)]


def strip(n, p):
    while n % p == 0:
        n //= p
    return n


def nilp(c, p):
    # The unique normal Hall complement, if it exists, is exactly the set of p-regular elements.
    hall = {x for x in c if math.lcm(*cycle_type(x)) % p != 0}
    if len(hall) != strip(len(c), p):
        return False
    return all(mul(x, y) in hall for x in hall for y in hall)


def orderp_audit(g, p):
    todo = {x for x in g if math.lcm(*cycle_type(x)) == p}
    output = []
    while todo:
        x = min(todo)
        orbit = {mul(mul(t, x), inv(t)) for t in g}
        c = cn(g, x)
        eq(len(orbit) * len(c), len(g), "orbit-stabilizer")
        output.append((len(c), nilp(c, p)))
        todo -= orbit
    return sorted(output)


def cyc(n, start, k):
    a = list(range(n))
    a[start:start + k] = a[start + 1:start + k] + [start]
    return tuple(a)


def permutations_check():
    rows = (
        (4, 0, 2, ((4, True), (8, True))),
        (5, 0, 2, ((8, True), (12, True))),
        (6, 0, 2, ((16, True), (48, False), (48, False))),
        (5, 0, 3, ((6, True),)),
        (6, 0, 3, ((18, False), (18, False))),
        (4, 1, 2, ((4, True),)),
        (5, 1, 2, ((4, True),)),
        (6, 1, 2, ((8, True),)),
        (7, 1, 2, ((24, True),)),
        (8, 1, 2, ((96, False), (192, False))),
        (5, 1, 3, ((3, True),)),
        (6, 1, 3, ((9, True), (9, True))),
        (7, 1, 3, ((9, True), (36, True))),
        (8, 1, 3, ((18, False), (180, False))),
        (5, 1, 5, ((5, True), (5, True))),
        (6, 1, 5, ((5, True), (5, True))),
        (7, 1, 5, ((5, True),)),
        (8, 1, 5, ((15, True),)),
    )
    groups = {}
    for n, alt, p, targets in rows:
        if (n, alt) not in groups:
            groups[n, alt] = [g for g in it.permutations(range(n)) if not alt or even(g)]
        got = orderp_audit(groups[n, alt], p)
        eq(got, sorted(targets), "centralizer {} {} {}: {}".format(n, alt, p, got))
    for n in (9, 10):
        for alt in (0, 1):
            c = []
            for j in range(5):
                for h in it.permutations(range(5, n)):
                    g = tuple((x + j) % 5 for x in range(5)) + h
                    if not alt or even(g):
                        c.append(g)
            eq(len(c), 5 * math.factorial(n - 5) // (1 + alt), "5-cycle centralizer")
            eq(nilp(c, 5), n == 9, "first odd-prime cutoff")
    print("permutations: {} full class profiles; p=5 single-cycle endpoints n=9,10".format(len(rows)))


def basis(vs, p):
    piv = {}
    for vec in vs:
        x = list(vec)
        for i in sorted(piv):
            d = x[i] % p
            x = [(a - d * b) % p for a, b in zip(x, piv[i])]
        i = next((i for i, a in enumerate(x) if a % p), None)
        if i is not None:
            t = pow(x[i], -1, p)
            piv[i] = [(t * a) % p for a in x]
    return [tuple(v) for v in piv.values()]


def blocks(n):
    # Class-sum algebra in characteristic three, including the split alternating classes.
    g = [a for a in it.permutations(range(n)) if even(a)]
    lookup = {}
    classes = []
    others = set(g)
    while others:
        a = min(others)
        orb = {mul(mul(x, a), inv(x)) for x in g}
        lookup.update({x: len(classes) for x in orb})
        classes.append((a, len(orb)))
        others -= orb
    h = len(classes)
    table = [[[0] * h for _ in classes] for _ in classes]
    inverses = [(lookup[x], inv(x)) for x in g]
    for k, (z, _) in enumerate(classes):
        for i, xinv in inverses:
            j = lookup[mul(xinv, z)]
            table[i][j][k] += 1

    def prod(a, b):
        v = [0] * h
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                if x and y:
                    v = [s + x * y * t for s, t in zip(v, table[i][j])]
        return tuple(t % 3 for t in v)

    vecs = [tuple(int(i == j) for j in range(h)) for i in range(h)]
    for _ in range(h):
        vecs = basis([prod(prod(x, x), x) for x in vecs], 3)
    eq(len(vecs), 2, "absolute number of 3-blocks")
    ids = []
    for coeff in it.product(range(3), repeat=len(vecs)):
        v = tuple(sum(a * b for a, b in zip(coeff, col)) % 3 for col in zip(*vecs))
        if prod(v, v) == v and any(v) and v != (1,) + (0,) * (h - 1):
            ids.append(v)
    eq(len(ids), 2, "absolutely primitive idempotents")
    x, y = cyc(n, 0, 3), cyc(n, 3, 3)
    probes = [(1, g), (3, cn(g, x)), (3, cn(g, mul(x, y))), (9, cn(g, x, y))]
    eq(len(probes[-1][1]), 9, "self-centralizing Sylow")
    signature = []
    for e in ids:
        aug = sum(e[i] * s for i, (_, s) in enumerate(classes)) % 3
        support = [j for j, c in probes if any(e[lookup[t]] for t in c)]
        signature.append((aug, max(support)))
    expected = 1 if n == 6 else 3
    eq(sorted(signature), [(0, expected), (1, 9)], "defect orders")
    print("A{}: {} classes, order {}, (augmentation,defect order) {}".format(n, h, len(g), sorted(signature)))


class Field:
    # 9 uses i^2=-1 and 8 uses t^3=t+1.
    def __init__(self, q):
        self.q = q

    def add(self, a, b):
        if self.q == 8:
            return a ^ b
        if self.q == 9:
            return (a + b) % 3 + 3 * ((a // 3 + b // 3) % 3)
        return (a + b) % self.q

    def neg(self, a):
        return next(b for b in range(self.q) if not self.add(a, b))

    def times(self, a, b):
        if self.q == 8:
            c = 0
            while b:
                if b & 1:
                    c ^= a
                b >>= 1
                a <<= 1
                if a & 8:
                    a ^= 11
            return c
        if self.q == 9:
            x, y = a % 3, a // 3
            z, t = b % 3, b // 3
            return (x * z - y * t) % 3 + 3 * ((x * t + y * z) % 3)
        return a * b % self.q

    def total(self, xs):
        v = 0
        for x in xs:
            v = self.add(v, x)
        return v

    def opposite(self, a):
        return next(b for b in range(1, self.q) if self.times(a, b) == 1)


def matrices(q, projective, special):
    f = Field(q)
    add, tm = f.add, f.times
    sq = {tm(i, i) for i in range(q)}
    nonzero = {i: f.opposite(i) for i in range(1, q)}
    g = []
    for m in it.product(range(q), repeat=4):
        a, b, c, d = m
        det = add(tm(a, d), f.neg(tm(b, c)))
        if not det:
            continue
        if projective:
            if next(i for i in m if i) != 1 or (special and det not in sq):
                continue

            def pt(x, y):
                return tm(x, nonzero[y]) if y else q
            z = tuple(pt(add(tm(a, x), b), add(tm(c, x), d)) for x in range(q))
            g.append(z + (pt(a, c),))
        elif not special or det == 1:
            g.append(tuple(add(tm(a, i), tm(b, j)) + q * add(tm(c, i), tm(d, j))
                           for j in range(q) for i in range(q)))
    return g


def matrix_check():
    for q in (3, 5, 7, 9, 17):
        for special in (False, True):
            g = matrices(q, True, special)
            eq(len(g), q * (q * q - 1) // (1 + special), "projective group order")
            sizes = (2 * (q - 1), 2 * (q + 1))
            if special:
                sizes = (q - 1 if q % 4 == 1 else q + 1,)
            eq(orderp_audit(g, 2), sorted((c, True) for c in sizes), "projective involutions")
    g = matrices(3, False, False)
    eq(orderp_audit(g, 2), [(4, True), (48, False)], "GL2(3) involutions")
    s = matrices(3, False, True)
    eq(orderp_audit(s, 2), [(24, False)], "SL2(3) involutions")
    aa = [a for a in g if math.lcm(*cycle_type(a)) == 8]
    bb = [b for b in g if math.lcm(*cycle_type(b)) == 2]
    eq(any(mul(mul(b, a), b) == mul(a, mul(a, a)) for a in aa for b in bb), True, "semidihedral")
    print("matrix groups: PGL2/PSL2 q=3,5,7,9,17 and GL2(3), SL2(3)")


def semidirect(v, e, step):
    g = []
    orbit = tuple(range(v))
    for _ in range(e):
        for b in range(v):
            g.append(tuple(x ^ b for x in orbit))
        orbit = tuple(step(x) for x in orbit)
    eq(orbit, tuple(range(v)), "action has exponent e")
    eq(len(set(g)), v * e, "faithful complement")
    return g


def wild():
    f = Field(8)
    g = semidirect(8, 7, lambda x: f.times(2, x))
    eq(orderp_audit(g, 2), [(8, True)], "F8 affine centralizers")

    def cyc3(t):
        return (0, 2, 3, 1)[t]
    for both in (False, True):
        act = lambda x: cyc3(x % 4) + 4 * (cyc3(x // 4) if both else x // 4)
        g = semidirect(16, 3, act)
        expect = [(16, True)] * (5 if both else 4) + ([] if both else [(48, False)] * 3)
        eq(orderp_audit(g, 2), expect, "semidirect involution centralizers")
        translations = [tuple(x ^ (1 << j) for x in range(16)) for j in range(4)]
        eq(len(cn(g, *translations)), 16, "inertial quotient denominator")
        eq(sum(1 for x in range(16) if act(x) == x), 1 if both else 4, "fixed subspace")
    for e, want in ((3, {1, 2}), (7, {1, 2, 4})):
        weights = {pow(2, j, e) for j in range(e)}
        eq(weights, want, "first radical weights")
        reach = {0}
        for _ in range(e):
            reach |= {(i + j) % e for i in reach for j in weights}
        eq(len(reach), e, "one block")
    print("wild: F8 affine and both rank-four C3-actions, inertial centralizers and weight graphs")


def periodic():
    for p in (2, 3, 5, 7, 13):
        def prod(x, y):
            return tuple(sum(x[i] * y[j - i] for i in range(j + 1)) % p for j in range(p))
        mon = [tuple(int(i == j) for j in range(p)) for i in range(p)]
        for d in range(1, p):
            if (p - 1) % d:
                continue
            chars = [a for a in range(1, p) if pow(a, d, p) == 1]
            eq(len(chars), d, "conjugation character order")
            u = tuple(sum(pow(a, -1, p) * math.comb(a, j) for a in chars) * pow(d, -1, p) % p
                      if j else 0 for j in range(p))
            eq(u[1], 1, "u generates augmentation")
            powers = [mon[0]]
            for _ in range(p):
                powers.append(prod(powers[-1], u))
            eq(powers[-1], (0,) * p, "nilpotence")
            for a in chars:
                subst = tuple(0 if j == 0 else math.comb(a, j) % p for j in range(p))
                w = mon[0]
                acc = [0] * p
                for c in u:
                    acc = [(s + c * x) % p for s, x in zip(acc, w)]
                    w = prod(w, subst)
                eq(acc, [a * c % p for c in u], "eigenparameter")
                for n in range(-2 * d - 1, 2 * d + 2):
                    s0 = (n + 1) // 2
                    s1 = n // 2
                    j = 1 if n % 2 else p - 1
                    eq(pow(a, s0 - s1 - j, p), 1, "equivariant complete resolution")
            for j in (1, p - 1):
                eq(len(basis([prod(x, powers[j]) for x in mon], p)), p - j, "periodic ranks")
    print("complete resolution: all character subgroups for p=2,3,5,7,13")


def diamond():
    cases = 0
    for d in (2, 3, 4, 6, 8, 12):
        for small in range(1, d + 1):
            if d % small:
                continue
            for v, w in ((d, small), (small, d)):
                mat = [[0] * v for _ in range(w)]
                for j in range(d):
                    eq(mat[j % w][j % v], 0, "unique ordered pair")
                    mat[j % w][j % v] = 1 + (j * j + j) % 28
                for n in range(-2 * d - 1, 2 * d + 2):
                    step = (n + 1) // 2
                    for a in range(d):
                        sel_v = [i for i in range(v) if (i + step - a) % v == 0]
                        sel_w = [j for j in range(w) if (j + step - a) % w == 0]
                        hom = [[mat[j][i] for j in sel_w] for i in sel_v]
                        eq((len(sel_v), len(sel_w), len(basis(hom, 29))), (1, 1, 1), "twisted Hom rank")
                        k = (a - step) % d
                        eq(hom[0][0], 1 + (k * k + k) % 28, "selected arrow")
                        cases += 1
    print("orbit-projected Hom matrices: {} ranks and labeled arrows".format(cases))


def mesh():
    cases = 0
    for e in range(1, 6):
        for m in range(1, 4):
            top = e * m + 1
            vertices = {(i, l) for i in range(e) for l in range(1, top)}
            for v in sorted(vertices):
                seen = {v}
                while True:
                    old = set(seen)
                    for i, l in old:
                        t = ((i + 1) % e, l)
                        seen.add(t)
                        if t in old:
                            seen.update({(i, l + 1), ((i + 1) % e, l - 1)} & vertices)
                    if old == seen:
                        break
                eq(seen, vertices, "Nakayama AR mesh")
                cases += 1
    print("AR mesh full closures: {} starts".format(cases))


def pairing(f, b, v, w):
    return f.total(f.times(x, f.total(f.times(y, t) for y, t in zip(row, w)))
                   for x, row in zip(v, b))


def find_plane(f, b):
    n = len(b)
    # Projective search inside the first four coordinates; the test forms are selected for this search.
    zeros = (0,) * (n - 4)
    lines = []
    for t in it.product(range(f.q), repeat=4):
        if next((a for a in t if a), 0) != 1:
            continue
        v = t + zeros
        if pairing(f, b, v, v) != 0:
            continue
        for w in lines:
            if pairing(f, b, v, w) == 0:
                return v, w
        lines.append(v)
    return None


def retraction(f, b, v, w):
    n = len(v)
    eq(tuple(pairing(f, b, x, y) for x in (v, w) for y in (v, w)), (0, 0, 0, 0), "zero on plane")
    add, tm, neg = f.add, f.times, f.neg
    for i, j in it.combinations(range(n), 2):
        det = add(tm(v[i], w[j]), neg(tm(v[j], w[i])))
        if det:
            break
    else:
        raise Bad("plane is a line")
    recip = f.opposite(det)

    def section(x):
        return (x[0],) + tuple(add(tm(x[1], a), tm(x[2], c)) for a, c in zip(v, w)) + (0,)

    def project(t):
        u = t[1:-1]
        a = tm(recip, add(tm(w[j], u[i]), neg(tm(w[i], u[j]))))
        c = tm(recip, add(tm(v[i], u[j]), neg(tm(v[j], u[i]))))
        return t[0], a, c

    def rad_product(x, y):
        return (tm(x[0], y[0]),) + tuple(add(tm(x[0], z), tm(y[0], t)) for t, z in zip(x[1:], y[1:]))

    def product_a(x, y):
        linear = rad_product(x, y)
        return linear[:-1] + (add(linear[-1], pairing(f, b, x[1:-1], y[1:-1])),)

    def units(d):
        return [tuple(int(i == j) for j in range(d)) for i in range(d)]

    e, h = units(3), units(n + 2)
    for x in e:
        eq(project(section(x)), x, "split composite")
        for y in e:
            eq(product_a(section(x), section(y)), section(rad_product(x, y)), "section multiplicative")
    for x in h:
        for y in h:
            eq(project(product_a(x, y)), rad_product(project(x), project(y)), "projection multiplicative")


def rings():
    f = Field(2)
    good = alt = 0
    for mask in range(1 << 10):
        b = [[0] * 4 for _ in range(4)]
        for t, (i, j) in enumerate(it.combinations_with_replacement(range(4), 2)):
            b[i][j] = b[j][i] = (mask >> t) & 1
        if len(basis(b, 2)) != 4:
            continue
        good += 1
        alt += int(all(b[i][i] == 0 for i in range(4)))
        plane = find_plane(f, b)
        eq(plane is not None, True, "all binary nonsingular symmetric forms split a plane")
        retraction(f, b, *plane)
    eq((good, alt), (448, 28), "binary form census")
    tests = 0
    for n in (4, 5, 6, 8):
        for q in (2, 3, 5, 9):
            f = Field(q)
            # Split forms over the prime field; all square classes from F3 become squares in F9.
            for tag in ("hyperbolic", "diagonal"):
                b = [[int(i == j) for j in range(n)] for i in range(n)]
                if tag == "hyperbolic":
                    for i in range(0, n - 1, 2):
                        b[i][i] = b[i + 1][i + 1] = 0
                        b[i][i + 1] = b[i + 1][i] = 1
                if tag == "diagonal" and q == 9:
                    b[3][3] = 2
                plane = find_plane(f, b)
                eq(plane is not None, True, "isotropic plane in sample forms")
                retraction(f, b, *plane)
                tests += 1
    f = Field(3)
    b = [[0] * 4 for _ in range(4)]
    for i in range(4):
        b[i][i] = 2 if i == 3 else 1
    eq(find_plane(f, b), None, "nonsplit finite field control")
    eq(find_plane(Field(9), b) is not None, True, "quadratic extension removes finite field obstruction")
    print("binary nonsingular forms: {} ({} alternating); {} higher/other retractions".format(good, alt, tests))


def concrete_diamond():
    # K = (F5^2,+) semidirect S3. Twist by sign, with orbits of lengths 2 and 1.
    # Projective covers are induced from S3; on length-two targets only the first radical layer matters.
    # Over F5 it is V tensor the head; average lifts over the six-element complement to get actual arrows.
    ident = [[1, 0], [0, 1]]
    rot, flip = [[0, 4], [1, 4]], [[0, 1], [1, 0]]
    b = [[2, 4], [4, 2]]
    bi = [[4, 2], [2, 4]]

    def mm(x, y):
        return [[sum(s * t for s, t in zip(r, c)) % 5 for c in zip(*y)] for r in x]

    def sign(x, j):
        return [[a * (-1) ** (j % 2) % 5 for a in r] for r in x]

    def homdim(src, dst):
        # Equations hX=Yh in dim(dst) x dim(src) unknowns.
        n, m = len(src[0]), len(dst[0])
        eqs = []
        for x, y in zip(src, dst):
            for i, k in it.product(range(m), range(n)):
                eqs.append([((x[j][k] if l == i else 0) - (y[i][l] if j == k else 0)) % 5
                            for l in range(m) for j in range(n)])
        return n * m - len(basis(eqs, 5))

    rot2 = mm(rot, rot)
    jmat = [[(rot[i][k] - rot2[i][k]) % 5 for k in range(2)] for i in range(2)]
    eq(mm(b, bi), ident, "metric duality")
    eq(mm(rot2, rot), ident, "rotation order 3")
    eq(mm(flip, mm(rot, flip)), rot2, "reflection relation")
    eq(mm(flip, jmat), sign(mm(jmat, flip), 1), "sign intertwiner")
    eq(mm(jmat, jmat), [[2, 0], [0, 2]], "standard simple sign twist nonsingular")
    eq(mm(list(zip(*rot)), mm(b, rot)), b, "invariant perfect form")
    eq(mm(list(zip(*flip)), mm(b, flip)), b, "reflection isometry")

    def simple(kind, a):
        return (rot, sign(flip, a)) if kind else ([[1]], sign([[1]], a))

    def detector(a):
        y = []
        for h, u in zip(simple(0, a), simple(1, a)):
            y.append([[h[0][0], 0, 0], [0] + u[0], [0] + u[1]])
        return y

    count = 0
    for a in range(2):
        for n in range(-8, 9):
            s = (n + 1) // 2
            t = (a - s) % 2
            h = [ident, jmat][t]
            u = detector(a)
            # Socle standard, top sign^a: evaluate the two arrows S -> V tensor sign^j.
            ranks = [homdim(simple(0, s + j), u) for j in range(2)]
            eq(ranks, [int(t == j) for j in range(2)], "only one of the free-head covers survives")
            eq(homdim(simple(1, s), u), 1, "one short-head cover survives")
            eq(len(basis(h, 5)), 2, "nonzero image on the socle")
            for g1, g2 in zip(simple(1, s), simple(1, a)):
                eq(mm(h, g1), mm(g2, h), "actual precomposition is a module map")
            # Dual extension, socle sign^a: vector v acts on top x by the functional B(v,x).
            # Arrow from free head j is the tensor (J^j tensor 1)B^-1. Contract with B(1,h).
            contractions = []
            for u0 in (ident, jmat):
                tensor, pairing_matrix = mm(u0, bi), mm(b, h)
                c = sum(tensor[i][j] * pairing_matrix[i][j] for i, j in it.product(range(2), repeat=2))
                contractions.append(c % 5)
            eq([bool(x) for x in contractions], [j == t for j in range(2)], "dual precomposition rank")
            count += 2
    print("concrete F5^2 semidirect S3: {} unequal-orbit detector tests, two orientations".format(count))



SUITES = {
    "concrete": concrete_diamond,
    "perm": permutations_check,
    "blocks": lambda: (blocks(6), blocks(7)),
    "matrix": matrix_check,
    "wild": wild,
    "periodic": periodic,
    "diamond": diamond,
    "mesh": mesh,
    "rings": rings,
}


def run(name):
    if name == "all":
        for check in SUITES.values():
            check()
    else:
        SUITES[name]()


def mutations():
    # Each edit changes one actual assignment, branch, matrix entry, rank or numerical theorem target.
    # Anchor strings occur both here and in live math; replace only the exact physical line before this def.
    return [
        ("concrete", "bi = [[4, 2], [2, 4]]", "bi = [[4, 0], [0, 4]]"),
        ("concrete", "h = [ident, jmat][t]", "h = [ident, jmat][1 - t]"),
        ("perm", "return (len(a) - len(cycle_type(a))) % 2 == 0", "return True"),
        ("perm", "if len(hall) != strip(len(c), p):", "if len(hall) != len(c):"),
        ("perm", "(5, 0, 2, ((8, True), (12, True))),", "(5, 0, 2, ((8, True), (12, False))),"),
        ("perm", "(6, 1, 3, ((9, True), (9, True))),", "(6, 1, 3, ((9, True), (18, True))),"),
        ("perm", "(7, 1, 3, ((9, True), (36, True))),", "(7, 1, 3, ((9, True), (36, False))),"),
        ("blocks", "expected = 1 if n == 6 else 3", "expected = 3 if n == 6 else 1"),
        ("blocks", "table[i][j][k] += 1", "table[i][j][k] += 3"),
        ("blocks", "eq(len(vecs), 2, \"absolute number of 3-blocks\")", "eq(len(vecs), 3, \"absolute rank\")"),
        ("blocks", "eq(len(probes[-1][1]), 9, \"self-centralizing Sylow\")",
         "eq(len(probes[-1][1]), 3, \"C(P)\")"),
        ("matrix", "if not det:", "if not det or det != 1:"),
        ("matrix", "sizes = (2 * (q - 1), 2 * (q + 1))", "sizes = (q - 1, q + 1)"),
        ("matrix", "sizes = (q - 1 if q % 4 == 1 else q + 1,)", "sizes = (q + 1 if q % 4 == 1 else q - 1,)"),
        ("matrix", "eq(orderp_audit(s, 2), [(24, False)], \"SL2(3) involutions\")",
         "eq(orderp_audit(s, 2), [(24, True)], \"SL2(3) involutions\")"),
        ("wild", "return (0, 2, 3, 1)[t]", "return t"),
        ("wild", "eq(len(cn(g, *translations)), 16, \"inertial quotient denominator\")",
         "eq(len(cn(g, *translations)), 48, \"inertial quotient denominator\")"),
        ("wild", "weights = {pow(2, j, e) for j in range(e)}", "weights = {pow(2, j, e) for j in range(1)}"),
        ("periodic", "s0 = (n + 1) // 2", "s0 = n // 2"),
        ("periodic", "s1 = n // 2", "s1 = (n + 1) // 2"),
        ("periodic", "j = 1 if n % 2 else p - 1", "j = p - 1 if n % 2 else 1"),
        ("periodic", "eq(u[1], 1, \"u generates augmentation\")", "eq(u[1], 0, \"u generates augmentation\")"),
        ("diamond", "sel_v = [i for i in range(v) if (i + step - a) % v == 0]",
         "sel_v = [i for i in range(v) if (i + step - a + 1) % v == 0]"),
        ("diamond", "sel_w = [j for j in range(w) if (j + step - a) % w == 0]",
         "sel_w = [j for j in range(w) if (j - step - a) % w == 0]"),
        ("diamond", "mat[j % w][j % v] = 1 + (j * j + j) % 28", "mat[j % w][j % v] = j % 29"),
        ("mesh", "seen.update({(i, l + 1), ((i + 1) % e, l - 1)} & vertices)",
         "seen.update({(i, l + 1)} & vertices)"),
        ("mesh", "if t in old:", "if t not in seen:"),
        ("rings", "if pairing(f, b, v, v) != 0:", "if pairing(f, b, v, v) == 0:"),
        ("rings", "return t[0], a, c", "return t[0], c, a"),
        ("rings", "b[i][i] = 2 if i == 3 else 1", "b[i][i] = 1"),
        ("rings", "eq((good, alt), (448, 28), \"binary form census\")", "eq((good, alt), (448, 29), \"census\")"),
    ]


def test_edits():
    path = os.path.abspath(__file__)
    with open(path, "rb") as f:
        raw = f.read()
    rows = raw.decode("ascii").splitlines()
    eq(b"\r" in raw, False, "LF source")
    eq(max(map(len, rows)) <= 115, True, "source width")
    tree = ast.parse(raw)
    for node in ast.walk(tree):
        eq(type(node).__name__ in {"Assert", "Div"}, False, "integer-only operations and checks")
        eq(isinstance(node, ast.Constant) and isinstance(node.value, float), False, "integer constants")
    modes = (["-B", "-S"], ["-B", "-S", "-O"])
    outputs = []
    for mode in modes:
        r = subprocess.run([sys.executable] + mode + [path], capture_output=True)
        eq((r.returncode, r.stderr), (0, b""), "pristine subprocess")
        outputs.append(r.stdout)
    eq(outputs[0], outputs[1], "pristine mode equality")
    cutoff = rows.index("def mutations():")
    killed = 0
    with tempfile.TemporaryDirectory() as td:
        for i, (suite, source, dest) in enumerate(mutations(), 1):
            spots = [j for j, line in enumerate(rows[:cutoff]) if line.strip() == source]
            eq(len(spots), 1, "physical target {}".format(i))
            j = spots[0]
            mutant = rows[:]
            mutant[j] = rows[j][:-len(source)] + dest
            eq(sum(x != y for x, y in zip(rows, mutant)), 1, "one changed line")
            name = os.path.join(td, "mathematical_mutant_{:02d}.py".format(i))
            with open(name, "wb") as f:
                f.write(("\n".join(mutant) + "\n").encode("ascii"))
            rejects = []
            for mode in modes:
                r = subprocess.run([sys.executable] + mode + [name, "--only", suite], capture_output=True)
                eq((r.returncode, r.stderr), (37, b""), "mutant {} {}".format(i, r.returncode))
                eq(b"REJECT " in r.stdout, True, "controlled semantic rejection")
                rejects.append(r.stdout)
            eq(rejects[0], rejects[1], "mode-stable detection")
            killed += 1
    eq(killed >= 24, True, "mutation minimum")
    print("pristine identical; {} physical edits, {} semantic rejections, stderr empty".format(killed, 2 * killed))


if __name__ == "__main__":
    try:
        if sys.argv[1:] == ["--mutants"]:
            test_edits()
        elif sys.argv[1:2] == ["--only"]:
            run(sys.argv[2])
        else:
            run("all")
    except Bad as err:
        print("REJECT", err)
        sys.exit(37)
