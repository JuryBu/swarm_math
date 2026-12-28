"""Exact independent checks. No optional imports, installed modules or connectivity."""
import ast
import itertools as it
import math
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Invalid(Exception):
    pass


def chk(b, msg):
    if not b:
        raise Invalid(msg)


def gauss(a):
    a = [[Q(x) for x in row] for row in a]
    piv = []
    for j in range(len(a[0]) if a else 0):
        i = len(piv)
        k = next((k for k in range(i, len(a)) if a[k][j]), None)
        if k is None:
            continue
        a[i], a[k] = a[k], a[i]
        c = a[i][j]
        a[i] = [Q(x, c) for x in a[i]]
        for k in range(len(a)):
            if k != i and a[k][j]:
                c = a[k][j]
                a[k] = [x - c * y for x, y in zip(a[k], a[i])]
        piv.append(j)
    return a, piv


def rank(rows):
    return len(gauss(rows)[1])


def ker(rows):
    a, piv = gauss(rows)
    for j in range(len(a[0])):
        if j not in piv:
            v = [0] * len(a[0])
            v[j] = 1
            for i, k in enumerate(piv):
                v[k] = -a[i][j]
            yield tuple(v)


def det(mat):
    a = [list(r) for r in mat]
    sg, last = 1, 1
    for j in range(len(a) - 1):
        k = next((k for k in range(j, len(a)) if a[k][j]), None)
        if k is None:
            return 0
        if k != j:
            a[j], a[k] = a[k], a[j]
            sg = -sg
        for i in range(j + 1, len(a)):
            for u in range(j + 1, len(a)):
                b = a[j][j] * a[i][u] - a[i][j] * a[j][u]
                a[i][u] = b // last
        last = a[j][j]
    return sg * a[-1][-1]


def hom(points):
    return [tuple(p) + (1,) for p in points]


def ints(row):
    den = math.lcm(*(Q(x).denominator for x in row))
    return tuple(int(x * den) for x in row)


def supports(points):
    d, n = len(points[0]), len(points)
    h = list(map(ints, hom(points)))
    ch = {s: det([h[i] for i in s]) for s in it.combinations(range(n), d + 1)}
    facets = set()
    for base in it.combinations(range(n), d):
        vals = []
        for j in range(n):
            if j in base:
                vals.append(0)
            else:
                s = tuple(sorted(base + (j,)))
                val = (-1) ** sum(k > j for k in base) * ch[s]
                vals.append(val)
        if min(vals) == 0 < max(vals) or min(vals) < 0 == max(vals):
            facets.add(tuple(i for i, v in enumerate(vals) if v == 0))
    return facets


BASE = {(0, 1, 2, 3), (0, 1, 4, 5), (4, 5, 6, 7), (2, 3, 6, 7),
        (2, 4, 6), (0, 2, 4), (1, 3, 5), (3, 5, 7)}
ORDER = [(0, 1, 2, 3), (0, 1, 4, 5), (4, 5, 6, 7), (2, 3, 6, 7),
         (2, 4, 6), (0, 2, 4), (1, 3, 5), (3, 5, 7)]


def lattice(facets, n):
    faces = {frozenset(range(n))}
    for f in facets:
        faces |= {g.intersection(f) for g in faces}
    return faces


def check_poly(p, faces, expected, fvec):
    n = len(p)
    fs = supports(p)
    chk(fs == faces, "all supporting sets")
    h = hom(p)
    lk = lattice(fs, n)
    bins = [0] * (len(p[0]) + 2)
    for g in lk:
        bins[rank([h[i] for i in g])] += 1
    chk(tuple(bins) == fvec, "full face vector")
    rows = []
    for f in fs:
        cols = [h[i] for i in f]
        chk(rank(cols) == len(p[0]), "facet dimension")
        for w in ker(list(zip(*cols))):
            v = [0] * n
            for i, x in zip(f, w):
                v[i] = x
            chk(all(sum(v[i] * h[i][j] for i in range(n)) == 0 for j in range(len(h[0]))), "moments")
            rows.append(v)
    chk(rank(rows) == expected, "total relation rank")
    return n - expected


def poles(s):
    return [(2 + 3 * s, 1, 3 * s), (1, 2, 0), (-2, -1, 0), (-1, -2, 0),
            (-1, -1, 1), (1 + 2 * s, 1, 1 + 2 * s), (1, 1, -1), (-1, -1, -1)]


def prod(v, w):
    return sum(a * b for a, b in zip(v, w))


def polar(s):
    ns = poles(s)
    p = []
    for i in range(8):
        ns_i = [v for f, v in zip(ORDER, ns) if i in f]
        a, piv = gauss([list(v) + [1] for v in ns_i])
        chk(piv == [0, 1, 2], "polar solve")
        w = tuple(r[-1] for r in a[:3])
        chk(all((prod(u, w) == 1 if i in f else prod(u, w) < 1) for u, f in zip(ns, ORDER)), "unit supports")
        p.append(w)
    return p


def dualfaces():
    return {tuple(k for k, f in enumerate(ORDER) if i in f) for i in range(8)}


def base_check():
    for s, r in [(0, 3), (Q(1, 10), 4)]:
        p = polar(s)
        check_poly(p, BASE, r, (1, 8, 14, 8, 1))
        chk(supports(poles(s)) == dualfaces(), "primal polarity")
        want = [(1, 1, 1, 3), (1, 1, -1, 3), (1, -1, 1, 1), (1, -1, -1, 1),
                (-1, 1, 1, 1), (-1, 1, -1, 1), (-1, -1, 1, 3), (-1, -1, -1, 3)]
        if s:
            want[0] = (9, 15, 11, 39)
            want[2] = (9, -11, 11, 13)
        chk(p == [tuple(Q(v, w[3]) for v in w[:3]) for w in want], "dual coordinates")


def suspension(p, fs, heights, top=10, bottom=-10):
    n, d = len(p), len(p[0])
    lifts = [tuple(v) + (z,) for v, z in zip(p, heights)]
    lifts += [(0,) * d + (z,) for z in (top, bottom)]
    faces = {f + (i,) for f in fs for i in (n, n + 1)}
    return lifts, faces


def lifted(s, bend, apex=10):
    p = polar(s)
    h = [bend] * 2 + [0] * 6
    v, fs = suspension(p, BASE, h, top=apex)
    return v, fs


def four_check():
    a = (1, 10, 30, 36, 16, 1)
    for s, bend, apex, rt in [(Q(1, 10), 0, 10, 4), (0, 1, 10, 3), (Q(11, 100), 0, Q(101, 10), 4),
                               (Q(9, 100), 0, Q(99, 10), 4), (0, Q(19, 20), Q(101, 10), 3),
                               (0, Q(21, 20), Q(99, 10), 3), (0, 0, 10, 3)]:
        p, fs = lifted(s, bend, apex)
        chk(rank(hom(p[:8])) == (5 if bend else 4), "equator")
        chk(check_poly(p, fs, rt, a) == 10 - rt, "four-space")
        chk(len(fs) == 16 and sum(10 - len(f) for f in fs) == 88, "support count")


def five_check():
    for s, b, r in [(0, 1, 3), (Q(1, 10), 0, 4)]:
        v, f = lifted(s, b)
        p, fs = suspension(v, f, [0] * 10)
        chk(len(fs) == 32, "five facets")
        chk(check_poly(p, fs, r, (1, 12, 50, 96, 88, 32, 1)) == 12 - r, "five-space")


def cubo_check():
    p = sorted({tuple(v) for a, b in it.product((-1, 1), repeat=2) for v in it.permutations((0, a, b))})
    cubes = {tuple(i for i, v in enumerate(p) if v[k] == t) for k in range(3) for t in (-1, 1)}
    tris = {tuple(i for i, v in enumerate(p) if prod(v, t) == 2) for t in it.product((-1, 1), repeat=3)}
    idx = p.index((-1, -1, 0))
    for z, r in [(0, 5), (Q(1, 5), 6)]:
        p[idx] = (-1, -1, z)
        chk(len(cubes) == 6 and len(tris) == 8, "square and triangle facets")
        chk(check_poly(p, cubes | tris, r, (1, 12, 24, 14, 1)) == 12 - r, "cuboctahedron")


def signature(mat):
    a = [list(row) for row in mat]
    sg = 0
    while a:
        k = next((i for i in range(len(a)) if a[i][i]), None)
        if k is None:
            ij = next(((i, j) for i in range(len(a)) for j in range(i) if a[i][j]), None)
            if ij is None:
                break
            i, j = ij
            a[i] = [x + y for x, y in zip(a[i], a[j])]
            for row in a:
                row[i] += row[j]
            k = i
        q = a[k][k]
        sg += 1 if q > 0 else -1
        keep = [i for i in range(len(a)) if i != k]
        a = [[a[i][j] - Q(a[i][k] * a[k][j], q) for j in keep] for i in keep]
    return sg


def trace_pair(h, e, t, deg, m):
    # Sparse polynomial H, box dimension (D-1)^m; traces by reduced diagonal coefficients.
    box = list(it.product(range(deg - 1), repeat=m))
    g = dict(h)
    for k in range(m):
        u = tuple(deg * (j == k) for j in range(m))
        g[u] = e
    zero = (0,) * m
    w = {u: -t * c for u, c in g.items()}
    w[zero] = w.get(zero, 0) + e
    rhs = []
    for k in range(m):
        term = {tuple(v - (j == k) for j, v in enumerate(u)): -Q(u[k] * c, e * deg)
                for u, c in h.items() if u[k]}
        rhs.append(term)

    def plus(x, y):
        return tuple(a + b for a, b in zip(x, y))

    @lru_cache(None)
    def rem(u):
        k = next((j for j, v in enumerate(u) if v >= deg - 1), None)
        if k is None:
            return {u: 1}
        pre = list(u)
        pre[k] -= deg - 1
        out = {}
        for v, c in rhs[k].items():
            for z, f in rem(plus(pre, v)).items():
                out[z] = out.get(z, 0) + c * f
        return out

    @lru_cache(None)
    def tr(v):
        return sum(rem(plus(v, u)).get(u, 0) for u in box)

    def form(poly):
        return [[sum(c * tr(plus(plus(a, b), j)) for j, c in poly.items()) for b in box] for a in box]

    sq = {}
    for a, c in w.items():
        for b, v in w.items():
            k = plus(a, b)
            sq[k] = sq.get(k, 0) + c * v
    return signature(form(w)), signature(form(sq))


def traces():
    chk(signature([[0, 2], [2, 0]]) == 0 and signature([[-3, 0], [0, 0]]) == -1, "pivot fixtures")
    # Triple critical root at zero: the nilpotent length does not count as three roots.
    chk(trace_pair({}, Q(1, 5), 1, 4, 1) == (1, 1), "nilpotent")
    # H=(x^2-1)^2: two nonzero critical minima, zero is a maximum.
    chk(trace_pair({(4,): 1, (2,): -2, (0,): 1}, Q(1, 100), Q(1, 2), 6, 1) == (1, 3), "double well")
    chk(trace_pair({(0,): 1, (2,): 1}, Q(1, 8), 1, 4, 1) == (-1, 1), "positive minimum")
    chk(trace_pair({(0,): 1, (2,): 1}, Q(1, 8), Q(1, 8), 4, 1) == (0, 0), "strict equality")
    # H=(xy-1)^2+x^2: infimum zero only at infinity. Adding y^6+x^6 cuts off escape.
    h = {(2, 2): 1, (1, 1): -2, (0, 0): 1, (2, 0): 1}
    s, u = trace_pair(h, Q(1, 256), Q(1, 2), 6, 2)
    chk((s, u) == (-3, 3), "escape")


def gram_test():
    # Recover target point/plane vectors from a bona fide reverse peel; do both tie orders and orientations.
    # Cauchy-Binet: det(B B^T) is the sum of squared maximal row minors; use rationals via elimination.
    for reflect, reverse in it.product((-1, 1), repeat=2):
        pp = [tuple([reflect * v[0]] + list(v[1:])) for v in polar(Q(1, 10))]
        vec = hom(pp) + [(reflect * x, y, z, -1) for x, y, z in poles(Q(1, 10))]
        adj = {i: set() for i in range(len(vec))}
        for j, f in enumerate(ORDER, start=8):
            for i in f:
                adj[i].add(j)
                adj[j].add(i)
        left, order = set(adj), []
        while left:
            k = min(left, key=lambda v: (len(adj[v] & left), reverse * v))
            left.remove(k)
            order.append(k)
        got = {}
        for k in reversed(order):
            b = [got[j] for j in sorted(adj[k]) if j in got]
            target = vec[k]
            if not b:
                got[k] = target
                continue
            m = len(b)
            chk(m <= 3, "peeling")
            g = [[prod(x, y) for x in b] for y in b]
            norm = math.prod(math.lcm(*(Q(v).denominator for v in row)) for row in g)
            delta = Q(det(list(map(ints, g))), norm)
            chk(delta > 0, "Gram minor")
            # Add a row combination to the target before projection, so the adjugate term is exercised.
            y = [Q(target[j], delta) + sum(v[j] for v in b) for j in range(4)]
            mat, piv = gauss([r + [prod(v, y)] for r, v in zip(g, b)])
            chk(len(piv) == m, "Gram inversion")
            got[k] = tuple(delta * (y[j] - sum(mat[i][-1] * b[i][j] for i in range(m))) for j in range(4))
            chk(got[k] == target, "reverse peel exact recovery")
        chk(len(got) == 16, "reverse peel coverage")


TESTS = {"base": base_check, "four": four_check, "five": five_check, "cubo": cubo_check, "trace": traces}


def arithmetic():
    chk(det([(0, 1), (7, 2)]) == -7, "odd permutation")
    chk(det([(2, 1, 2), (3, -2, 4), (4, 2, 5)]) == -7, "fraction-free division")
    chk(det([(2, 3), (4, 6)]) == 0, "singular determinant")
    chk(list(ker([[1, 2, 3], [4, 5, 6]])) == [(1, -2, 1)], "kernel coordinates")
    chk(ints((Q(1, 6), Q(-2, 9), 1)) == (3, -4, 18), "positive homogeneous scaling")
    chk(signature([[1, 2], [2, 1]]) == 0, "Schur complement")


TESTS["arith"] = arithmetic
TESTS["gram"] = gram_test

# (scope, unique mathematical expression in production code, replacement).
CHANGES = [
    ("gram", "delta * (y[j] - sum", "delta * (y[j] + sum"),
    ("arith", "sg = -sg", "sg = sg"),
    ("arith", "a[i][u] = b // last", "a[i][u] = b"),
    ("arith", "a[i][j] * a[j][u]", "a[i][j] + a[j][u]"),
    ("arith", "sg * a[-1][-1]", "sg * a[0][0]"),
    ("arith", "v[k] = -a[i][j]", "v[k] = a[i][j]"),
    ("arith", "v[j] = 1", "v[j] = 2"),
    ("arith", "x - c * y for x, y", "x + c * y for x, y"),
    ("arith", "Q(x, c) for x", "Q(c * x) for x"),
    ("arith", "int(x * den)", "int(x) * den"),
    ("arith", "a[i][j] - Q(a[i][k]", "a[i][j] + Q(a[i][k]"),
    ("base", "(2 + 3 * s, 1, 3 * s)", "(2 + 2 * s, 1, 3 * s)"),
    ("base", "(1 + 2 * s, 1, 1 + 2 * s)", "(1 + 2 * s, 1, 1 + 3 * s)"),
    ("base", "(-2, -1, 0), (-1, -2, 0)", "(-2, -1, 1), (-1, -2, 0)"),
    ("base", "(1, 1, -1), (-1, -1, -1)]", "(1, 1, -1), (-1, -1, -2)]"),
    ("base", "list(v) + [1] for v in ns_i", "list(v) + [-1] for v in ns_i"),
    ("base", "prod(u, w) < 1", "prod(u, w) > 1"),
    ("base", "return sum(a * b for a, b", "return sum(a + b for a, b"),
    ("base", "tuple(p) + (1,) for p", "tuple(p) + (0,) for p"),
    ("base", "(-1) ** sum(k > j for k in base)", "1 ** sum(k > j for k in base)"),
    ("base", "if min(vals) == 0 < max(vals) or min(vals) < 0 == max(vals):",
     "if min(vals) < 0 < max(vals):"),
    ("base", "enumerate(vals) if v == 0", "enumerate(vals) if v != 0"),
    ("base", "{g.intersection(f) for g in faces}", "{g.union(f) for g in faces}"),
    ("base", "v[i] = x", "v[i] = abs(x)"),
    ("four", "h = [bend] * 2 + [0] * 6", "h = [bend, 0] + [0] * 6"),
    ("four", "for z in (top, bottom)", "for z in (top, -bottom)"),
    ("four", "for i in (n, n + 1)", "for i in (n, n)"),
    ("four", "return n - expected", "return n + expected"),
    ("cubo", "p[idx] = (-1, -1, z)", "p[idx] = (-1, -1, 0)"),
    ("cubo", "prod(v, t) == 2", "prod(v, t) == 1"),
    ("trace", "sg += 1 if q > 0 else -1", "sg += 1 if q > 0 else 1"),
    ("trace", "tr(plus(plus(a, b), j))", "tr(plus(a, j))"),
    ("trace", "w[zero] = w.get(zero, 0) + e", "w[zero] = w.get(zero, 0) - e"),
    ("trace", "-t * c for u, c", "t * c for u, c"),
    ("trace", "-Q(u[k] * c, e * deg)", "Q(u[k] * c, e * deg)"),
    ("trace", "sq.get(k, 0) + c * v", "sq.get(k, 0) - c * v"),
    ("trace", "return sum(rem(plus(v, u)).get(u, 0) for u in box)", "return rem(v).get(zero, 0)"),
    ("trace", "g[u] = e", "g[u] = 100 * e"),
]


def physical():
    path = Path(__file__)
    data = path.read_bytes()
    src = data.decode("ascii")
    chk(b"\r" not in data and src.endswith("\n") and not src.startswith("#!"), "source encoding")
    chk(max(map(len, src.splitlines())) <= 115, "source line width")
    tree = ast.parse(src)
    chk(not any(isinstance(v, (ast.Assert, ast.Div)) for v in ast.walk(tree)), "disallowed syntax")
    chk(not any(isinstance(v, ast.Constant) and isinstance(v.value, float) for v in ast.walk(tree)), "float")
    expr, tail = src.split("# (scope,", 1)
    flags = []
    if sys.flags.dont_write_bytecode:
        flags.append("-B")
    if sys.flags.no_site:
        flags.append("-S")
    flags += ["-O"] * sys.flags.optimize
    mode = str((sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize))
    with tempfile.TemporaryDirectory() as tmp:
        file = Path(tmp).joinpath("mutated.py")
        for k, (scope, old, new) in enumerate(CHANGES):
            chk(expr.count(old) == 1 and old != new and "\n" not in old + new, "unique mutant " + str(k))
            file.write_bytes((expr.replace(old, new, 1) + "# (scope," + tail).encode("ascii"))
            cmd = [sys.executable] + flags + [str(file), scope, mode]
            res = subprocess.run(cmd, capture_output=True, timeout=8)
            chk(res.returncode == 1 and res.stdout.startswith(b"REJECT:") and res.stderr == b"",
                "mutant " + str(k) + " status " + str(res.returncode) + " " + repr(res.stdout[:110]))
    return len(CHANGES)


def main():
    if len(sys.argv) > 1:
        if sys.argv[2] != str((sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)):
            return 3
        TESTS[sys.argv[1]]()
        return 0
    for fn in TESTS.values():
        fn()
    killed = physical()
    print("PASS: base and polar 8 facets, circuit ranks 3/4.")
    print("PASS: 4D 16 facets, f=(10,30,36,16), 88 strict pairs per configuration, ranks 4/3.")
    print("PASS: each open stratum perturbed twice; flat common-boundary candidate rank 3.")
    print("PASS: 5D 32 facets, f=(12,50,96,88,32), ranks 4/3; cuboctahedra 14 facets, ranks 5/6.")
    print("PASS: reverse Gram recovery in both tie orders and both orientations.")
    print("PASS: Hermite nilpotent, double well, strict threshold, positive minimum, escape test.")
    print("PASS: physical single-line mutants killed:", killed)
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Invalid as exc:
        print("REJECT:", str(exc))
        sys.exit(1)
