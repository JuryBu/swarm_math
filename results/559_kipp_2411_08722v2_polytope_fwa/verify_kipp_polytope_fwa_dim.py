"""Exact certificates for facetwise affine liftings and bent bipyramids."""
import ast
import itertools as it
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction as F

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Rejected(Exception):
    pass


def need(ok, why):
    if not ok:
        raise Rejected(why)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def reduce_rows(rows, n):
    a = [list(map(F, row)) for row in rows]
    pivots = []
    for j in range(n):
        i = len(pivots)
        c = next((k for k in range(i, len(a)) if a[k][j]), None)
        if c is None:
            continue
        a[i], a[c] = a[c], a[i]
        q = a[i][j]
        a[i] = [F(x, q) for x in a[i]]
        for k, v in enumerate(a):
            if k != i and v[j]:
                a[k] = [x - v[j] * y for x, y in zip(v, a[i])]
        pivots.append(j)
    return a, pivots


def kernel(rows, n):
    a, piv = reduce_rows(rows, n)
    out = []
    for j in range(n):
        if j not in piv:
            v = [F(0)] * n
            v[j] = F(1)
            for i, k in enumerate(piv):
                v[k] = -a[i][j]
            out.append(tuple(v))
    return out


def rank(rows):
    return len(reduce_rows(rows, len(rows[0]))[1]) if rows else 0


def homog(v):
    return tuple(v) + (1,)


def support(points, face):
    rows = [homog(points[i]) for i in face]
    n = len(rows[0])
    k = kernel(rows, n)
    need(len(k) == 1, "facet not a hyperplane")
    ds = [dot(k[0], homog(v)) for v in points]
    off = [s for i, s in enumerate(ds) if i not in face]
    need(all(ds[i] == 0 for i in face), "incidence")
    need(off and (min(off) > 0 or max(off) < 0), "strict support")
    return k[0]


def analysis(points, faces):
    d = len(points[0])
    n = len(points)
    need(rank([homog(v) for v in points]) == d + 1, "span")
    need(len(set(faces)) == len(faces), "duplicate facet")
    rows = []
    for face in faces:
        support(points, face)
        local = list(zip(*(homog(points[i]) for i in face)))
        for dep in kernel(local, len(face)):
            row = [F(0)] * n
            for i, v in zip(face, dep):
                row[i] = v
            need(all(dot(row, col) == 0 for col in zip(*(homog(v) for v in points))), "embedded relation")
            rows.append(tuple(row))
    return rows


def points_q(t):
    return [
        (2 + 3 * t, 1, 3 * t),
        (1, 2, 0),
        (-2, -1, 0),
        (-1, -2, 0),
        (-1, -1, 1),
        (1 + 2 * t, 1, 1 + 2 * t),
        (1, 1, -1),
        (-1, -1, -1),
    ]


def facets_q(points):
    all_faces = {}
    for tri in it.combinations(range(len(points)), 3):
        k = kernel([homog(points[i]) for i in tri], 4)
        if len(k) != 1:
            continue
        ds = [dot(k[0], homog(v)) for v in points]
        if max(ds) == 0 or min(ds) == 0:
            s = tuple(i for i, w in enumerate(ds) if w == 0)
            h = k[0]
            need(h[-1] != 0, "center on supporting plane")
            all_faces[s] = tuple(-F(a, h[-1]) for a in h[:-1])
    return sorted(all_faces.items())


def polar(t):
    q = points_q(t)
    items = facets_q(q)
    fs = [s for s, v in items]
    for s, v in items:
        need(all(dot(v, q[i]) == 1 if i in s else dot(v, q[i]) < 1 for i in range(len(q))), "polar")
    p = [v for s, v in items]
    pf = [tuple(j for j, s in enumerate(fs) if i in s) for i in range(len(q))]
    return fs, p, pf


def suspension(p, fs, h):
    n = len(p)
    z = (0,) * len(p[0])
    a = [v + (w,) for v, w in zip(p, h)]
    a += [z + (-10,), z + (10,)]
    facets = [f + (i,) for f in fs for i in (n, n + 1)]
    return a, facets


def det(a):
    if not a:
        return F(1)
    if len(a) == 1:
        return a[0][0]
    return sum((-1) ** j * x * det([r[:j] + r[j + 1:] for r in a[1:]]) for j, x in enumerate(a[0]))


def cofactor_rows(points, faces):
    n = len(points)
    d = len(points[0])
    rows = []
    for f in faces:
        for s in it.combinations(f, d + 1):
            for cols in it.combinations(range(d + 1), d):
                b = [tuple(homog(points[i])[j] for j in cols) for i in s]
                r = [0] * n
                for j, i in enumerate(s):
                    r[i] = (-1) ** j * det(b[:j] + b[j + 1:])
                if any(r):
                    need(all(dot(r, x) == 0 for x in zip(*(homog(v) for v in points))), "cofactor circuit")
                    rows.append(tuple(r))
    return rows


def projection(b, x):
    if not b:
        return tuple(x)
    gram = [[dot(u, v) for v in b] for u in b]
    m = len(b)
    a = det(gram)
    need(a > 0, "Gram pivot")
    adj = [[(-1) ** (i + j) * det([r[:i] + r[i + 1:] for r in gram[:j] + gram[j + 1:]])
            for j in range(m)] for i in range(m)]
    z = [dot(u, x) for u in b]
    w = [dot(r, z) for r in adj]
    return tuple(a * t - sum(w[i] * b[i][j] for i in range(m)) for j, t in enumerate(x))


def incidence_chart(p, fs):
    n = len(p)
    graph = {i: set() for i in range(n + len(fs))}
    for j, f in enumerate(fs, n):
        for i in f:
            graph[i].add(j)
            graph[j].add(i)
    active = set(graph)
    order = []
    while active:
        i = min(active, key=lambda k: (len(active & graph[k]), k))
        active.remove(i)
        nb = sorted(active & graph[i])
        need(len(nb) <= 3, "radial degeneracy")
        order.append((i, nb))
    v = [homog(x) for x in p] + [support(p, f) for f in fs]
    built = {}
    for i, nb in reversed(order):
        b = [built[k] for k in nb]
        scale = det([[dot(x, y) for y in b] for x in b])
        need(scale > 0, "independent neighbors")
        need(projection(b, tuple(F(u, scale) for u in v[i])) == tuple(v[i]), "reverse chart")
        test = (1, 2, 3, 5)
        y = projection(b, test)
        need(all(dot(y, r) == 0 for r in b), "annihilator")
        built[i] = v[i]


def cube_sample(t):
    p = [v for v in it.product((-1, 0, 1), repeat=3) if v.count(0) == 1]
    p[0] = (-1, -1, t)
    quads = [tuple(i for i, v in enumerate(p) if v[k] == b) for k in range(3) for b in (-1, 1)]
    tris = [tuple(i for i, v in enumerate(p) if sum(v[k] == c[k] for k in range(3)) == 2)
            for c in it.product((-1, 1), repeat=3)]
    return p, quads + tris


def all_facets(points):
    d = len(points[0])
    faces = set()
    for s in it.combinations(range(len(points)), d):
        k = kernel([homog(points[i]) for i in s], d + 1)
        if len(k) == 1:
            w = [dot(k[0], homog(v)) for v in points]
            if max(w) > 0 and min(w) < 0:
                continue
            faces.add(tuple(i for i, val in enumerate(w) if val == 0))
    return faces


def signature(a):
    a = [list(map(F, r)) for r in a]
    score = 0
    while a:
        n = len(a)
        p = next((i for i in range(n) if a[i][i]), None)
        if p is None:
            pair = next(((i, j) for i in range(n) for j in range(i) if a[i][j]), None)
            if pair is None:
                break
            i, j = pair
            a[i] = [x + y for x, y in zip(a[i], a[j])]
            for row in a:
                row[i] += row[j]
            p = i
        q = a[p][p]
        ix = [i for i in range(n) if i != p]
        score += 1 if q > 0 else -1
        a = [[a[i][j] - F(a[i][p] * a[p][j], q) for j in ix] for i in ix]
    return score


def univariate_trace(h, degree, delta, eps):
    k = degree - 1
    g = list(map(F, h)) + [F(0)] * (degree + 1 - len(h))
    g[degree] += eps
    need(g[degree] > 0 and degree % 2 == 0, "coercivity")
    rule = [-F((i + 1) * g[i + 1], degree * eps) for i in range(k)]

    def normal(v):
        v = list(v)
        while len(v) > k:
            c = v.pop()
            off = len(v) - k
            for j, r in enumerate(rule):
                v[off + j] += c * r
        return v + [0] * (k - len(v))

    def trace(v):
        return sum(normal([0] * j + v)[j] for j in range(k))

    u = [-delta * c for c in g]
    u[0] += eps
    v = [F(0)] * (2 * degree + 1)
    for i, c in enumerate(u):
        for j, b in enumerate(u):
            v[i + j] += c * b

    def sig(x):
        return signature([[trace([0] * (i + j) + x) for i in range(k)] for j in range(k)])

    return (sig(u) + sig(v)) // 2


BASE_FACES = [(0, 1, 2, 3), (0, 1, 4, 5), (4, 5, 6, 7), (2, 3, 6, 7),
              (2, 4, 6), (0, 2, 4), (1, 3, 5), (3, 5, 7)]
H = (1, 1, 0, 0, 0, 0, 0, 0)
ROWS0 = ((3, -3, -1, 1, 0, 0, 0, 0), (3, -3, 0, 0, -1, 1, 0, 0),
         (0, 0, 0, 0, 1, -1, -3, 3), (0, 0, 1, -1, 0, 0, -3, 3))
ROWS1 = ((3, -3, -1, 1, 0, 0, 0, 0), (39, -36, 0, 0, -13, 10, 0, 0),
         (0, 0, 0, 0, 1, -1, -3, 3), (0, 0, 13, -10, 0, 0, -33, 30))


def whole(child):
    for h, d, expected in [([1, -2, 1], 4, 1), ([1, 0, 2, 0, 1], 6, 0), ([0, 0, 0, 0, 1], 6, 1)]:
        need(univariate_trace(h, d, F(1, 8), F(1, 64)) == expected, "trace decision")
    need(signature([[0, 1], [1, 0]]) == 0, "isotropic trace pivot")
    need(projection([(1, 2, 0, 0)], (1, 2, 3, 5)) == (0, 0, 15, 25), "projection identity")
    for t, r in ((0, 3), (F(1, 10), 4)):
        fs, p, pf = polar(t)
        need(pf == BASE_FACES, "polar face lattice")
        rows = analysis(p, pf)
        expected = ROWS0 if not t else ROWS1
        need(len(rows) == 4 and rank(rows) == r, "base rank")
        need(all(tuple(x * b[-1] for x in a) == b if b[-1] else rank([a, b]) == 1
                 for a, b in zip(rows, expected)), "circuit table")
        need(rank(cofactor_rows(p, pf)) == r, "cofactor rank")
        incidence_chart(p, pf)
        h = (0,) * 8 if t else H
        a, af = suspension(p, pf, h)
        need(rank([homog(v) for v in a[:8]]) == (4 if t else 5), "equator rank")
        need(rank(analysis(a, af)) == r and len(a) - r == (6 if t else 7), "lift rank")
        need(set(af) == all_facets(a), "complete 4-hull")
        if not child:
            a2, f2 = suspension(a, af, [0] * 10)
            rr = analysis(a2, f2)
            need(rank(rr) == r and len(a2) - r == (8 if t else 9), "double suspension")
    for t, r in ((0, 5), (F(1, 5), 6)):
        p, f = cube_sample(t)
        need(len(f) == 14 and len(p) == 12, "cube census")
        need(set(f) == all_facets(p), "complete 3-hull")
        need(rank(analysis(p, f)) == r, "cube relation rank")
        if not child:
            incidence_chart(p, f)


MUT = [
    ("(2 + 3 * t, 1, 3 * t),", "(2 + 4 * t, 1, 3 * t),"),
    ("(2 + 3 * t, 1, 3 * t),", "(2 + 3 * t, 2, 3 * t),"),
    ("(2 + 3 * t, 1, 3 * t),", "(2 + 3 * t, 1, 2 * t),"),
    ("(1, 2, 0),", "(1, 3, 0),"),
    ("(-2, -1, 0),", "(-3, -1, 0),"),
    ("(-1, -2, 0),", "(-1, -3, 0),"),
    ("(-1, -1, 1),", "(-2, -1, 1),"),
    ("(1 + 2 * t, 1, 1 + 2 * t),", "(1 + 3 * t, 1, 1 + 2 * t),"),
    ("(1 + 2 * t, 1, 1 + 2 * t),", "(1 + 2 * t, 1, 1 + t),"),
    ("(1, 1, -1),", "(2, 1, -1),"),
    ("(-1, -1, -1),", "(-1, -2, -1),"),
    ("H = (1, 1, 0, 0, 0, 0, 0, 0)", "H = (1, 0, 0, 0, 0, 0, 0, 0)"),
    ("H = (1, 1, 0, 0, 0, 0, 0, 0)", "H = (0, 0, 0, 0, 0, 0, 0, 0)"),
    ("z + (-10,), z + (10,)", "z + (-10,), z + (-10,)"),
    ("(-1) ** j * det(b[:j]", "1 ** j * det(b[:j]"),
    ("r[i] = (-1) ** j", "r[s[0]] = (-1) ** j"),
    ("(-1) ** (i + j) * det(", "1 ** (i + j) * det("),
    ("a * t - sum(w[i]", "a * t + sum(w[i]"),
    ("a * t - sum(w[i]", "t - sum(w[i]"),
    ("w = [dot(r, z) for r in adj]", "w = [0 for r in adj]"),
    ("p[0] = (-1, -1, t)", "p[0] = (-1, -1, 0)"),
    ("if v[k] == b) for k", "if v[k] != b) for k"),
    ("for k in range(3)) == 2)", "for k in range(3)) == 1)"),
    ("v[k] = -a[i][j]", "v[k] = a[i][j]"),
    ("return tuple(v) + (1,)", "return tuple(v) + (0,)"),
    ("tuple(-F(a, h[-1]) for a", "tuple(F(a, h[-1]) for a"),
    ("g[degree] += eps", "g[degree] -= eps"),
    ("u[0] += eps", "u[0] -= eps"),
    ("v[i + j] += c * b", "v[i + j] -= c * b"),
    ("(sig(u) + sig(v))", "(sig(u) - sig(v))"),
    ("score += 1 if q > 0 else -1", "score += 1 if q > 0 else 1"),
    ("F(1, 8), F(1, 64)", "F(100), F(1, 64)"),
    ("F(1, 10), 4", "F(1, 8), 4"),
]


def mutate():
    path = pathlib.Path(__file__)
    src = path.read_text(encoding="ascii")
    pre, tail = src.split("\nMUT = ", 1)
    with tempfile.TemporaryDirectory() as tmp:
        name = pathlib.Path(tmp, "checked.py")
        for i, (old, new) in enumerate(MUT):
            need(pre.count(old) == 1 and "\n" not in old + new, "mutation anchor " + str(i))
            changed = pre.replace(old, new) + "\nMUT = " + tail
            name.write_bytes(changed.encode("ascii"))
            flags = ["-B", "-S"] + (["-O"] * sys.flags.optimize)
            c = subprocess.run([sys.executable] + flags + [str(name), "--child"], capture_output=True, timeout=8)
            need(c.returncode == 41 and c.stderr == b"" and c.stdout.startswith(b"REJECT:"),
                 "mutation survived or crashed: " + str(i) + " " + str(c.returncode) + " " + repr(c.stderr[:100]))


def main():
    child = sys.argv[1:] == ["--child"]
    need(child or not sys.argv[1:], "arguments")
    whole(child)
    if not child:
        raw = pathlib.Path(__file__).read_bytes()
        need(raw.isascii() and b"\r" not in raw and not raw.startswith(b"#!"), "source encoding")
        need(max(map(len, raw.splitlines())) <= 115, "line length")
        for node in ast.walk(ast.parse(raw)):
            need(not isinstance(node, (ast.Assert, ast.Div)), "forbidden syntax")
            need(not (isinstance(node, ast.Constant) and isinstance(node.value, float)), "float literal")
        mutate()
        print("3D polar: affine-dependence ranks 3,4; dimensions 5,4")
        print("4D suspension: equator homogeneous ranks 5,4; dimensions 7,6; complete 16-facet hulls")
        print("5D double suspension: dimensions 9,8; 32 strict supporting facets each")
        print("Cuboctahedra: six quadrilaterals; ranks 5,6; dimensions 7,6")
        print("Incidence projector replay; trace-form tests; physical mutations rejected:", len(MUT))


if __name__ == "__main__":
    try:
        main()
    except Rejected as error:
        print("REJECT:", error)
        sys.exit(41)
