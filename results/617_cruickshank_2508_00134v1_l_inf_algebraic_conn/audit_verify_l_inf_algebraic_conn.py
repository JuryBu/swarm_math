"""Independent exact referee replay. No input data files or third-party packages."""
import itertools
import math
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Reject(Exception):
    pass


def need(ok, msg):
    if not ok:
        raise Reject(msg)


def adj(n, edges):
    g = [set() for _ in range(n)]
    for a, b in edges:
        need(0 <= a < b < n and b not in g[a], "simple graph")
        g[a].add(b)
        g[b].add(a)
    return g


def signature(g):
    def visit(v, p):
        return "(" + "".join(sorted(visit(w, v) for w in g[v] if w != p)) + ")"
    return min(visit(v, -1) for v in range(len(g)))  # m01


def distances(g, v):
    ds = {v: 0}
    todo = [v]
    for x in todo:
        for w in g[x]:
            if w not in ds:
                ds[w] = ds[x] + 1  # m02
                todo.append(w)
    return ds


def lap(g, scale=1, shift=0):
    return [[scale * (len(r) if i == j else -int(j in r)) - shift * int(i == j)
             for j in range(len(g))] for i, r in enumerate(g)]


def det(matrix):
    a = [row[:] for row in matrix]
    sign = last = 1
    n = len(a)
    if not n:
        return 1
    for k in range(n - 1):
        h = next((h for h in range(k, n) if a[h][k]), n)
        if h == n:
            return 0
        if h != k:
            a[h], a[k] = a[k], a[h]
            sign = -sign
        v = a[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                val = v * a[i][j] - a[i][k] * a[k][j]  # m03
                a[i][j], rem = divmod(val, last)
                need(rem == 0, "fraction-free elimination")
        last = v
    return sign * a[-1][-1]  # m04


def char(m):
    # Faddeev-LeVerrier, high degree first. Require an exact division at every step.
    n = len(m)
    b = [[int(i == j) for j in range(n)] for i in range(n)]
    coeff = [1]
    for k in range(1, n + 1):
        cols = list(zip(*b))
        b = [[sum(x * y for x, y in zip(row, col)) for col in cols] for row in m]
        val = -sum(b[i][i] for i in range(n))  # m05
        q, rem = divmod(val, k)
        need(rem == 0, "Newton divisibility")
        coeff.append(q)
        for i in range(n):
            b[i][i] += q
    need(not any(any(r) for r in b), "Cayley-Hamilton")
    return coeff


def poly(*vs):
    acc = [1]
    for v in vs:
        w = [0] * (len(acc) + len(v) - 1)
        for i, a in enumerate(acc):
            for j, b in enumerate(v):
                w[i+j] += a * b
        acc = w
    return acc


def changes(seq):
    t = [v for v in seq if v]
    return sum(a * b < 0 for a, b in zip(t, t[1:]))  # m06


def inertia(co):
    # All roots real. Descartes on p(x), p(-x); zero roots counted first.
    vals = co[:]
    while vals[-1] == 0:
        vals.pop()
    pos = changes(vals)
    neg = changes([v * (-1)**j for j, v in enumerate(vals)])  # m07
    z = len(co) - len(vals)
    need(pos + neg + z == len(co)-1, "real-root sign counts")
    return neg, z, pos


def enum():
    trees = {"()": ()}
    sizes = [1]
    for n in range(1, 8):  # m08
        new = {}
        for e in trees.values():
            for old in range(n):
                f = e + ((old, n),)  # m09
                new.setdefault(signature(adj(n + 1, f)), f)
        trees = new
        sizes.append(len(trees))
    need(sizes == [1, 1, 1, 2, 3, 6, 11, 23], "unrooted census")
    return trees


def profile_dets():
    return {(3, 2): 1408, (3, 1, 0): 436, (2, 2, 0): 688, (2, 1, 1): 76,
            (3, 0, 0, 0): -176, (2, 1, 0, 0): 112, (1, 1, 1, 0): -95}


def schur(b):
    k = len(b)
    t = [4 - 3 * r for r in b]  # m10
    # Clear all k denominators of 2 before the arrowhead expansion.
    u = (3*k - 1) * math.prod(t)  # m11
    v = 18 * sum(math.prod(t[:i] + t[i+1:]) for i in range(k))  # m12
    d, rem = divmod(2**(7-k) * (u-v), 2**k)  # m13
    need(not rem, "integer arrowhead determinant")
    return d


def check_trees():
    trees = enum()
    prof = {}
    interesting = []
    allstats = []
    for idx, (key, es) in enumerate(sorted(trees.items()), 1):
        g = adj(8, es)
        degree = max(map(len, g))
        ecc = [max(distances(g, i).values()) for i in range(8)]
        diam = max(ecc)
        p = min(range(8), key=ecc.__getitem__)
        m = lap(g, 3, 1)  # m14
        delta = det(m)
        iy = inertia(char(m))
        need(delta != 0 and iy[1] == 0 and (-1)**iy[0]*delta > 0, "shift parity")
        need(iy[0] >= 1 and all(sum(row) == -1 for row in m), "constant eigenvector")
        allstats.append((degree, diam, delta, iy[0]))
        print("tree", idx, key, "edges", es, "D/diam/det/(neg,zero,pos)", degree, diam, delta, iy)
        if degree > 4:
            continue
        if diam > 4:
            need(iy[0] >= 2, "path six")
            continue
        need(ecc[p] <= 2, "radius")
        b = tuple(sorted((len(g[z]) - 1 for z in g[p]), reverse=True))
        need(b not in prof and delta == schur(b), "center determinant")
        prof[b] = delta
        if iy[0] == 1:
            interesting.append(b)
            if b == (1, 1, 1, 0):
                hubs = [v for v in range(8) if len(g[v]) == 4]
                need(len(hubs) == 1 and sum(len(g[w]) == 1 for w in g[hubs[0]]) == 1, "S center")
    need(sum(d <= 4 for d, _, _, _ in allstats) == 18, "degree bound")
    need(prof == profile_dets(), "radius two table")
    need(set(interesting) == {(1, 1, 1, 0), (3, 0, 0, 0)}, "threshold survivors")
    # P6 characteristic polynomial is x(x-1)(x-2)(x-3)(x^2-4x+1).
    p6 = adj(6, [(v, v + 1) for v in range(5)])
    need(char(lap(p6)) == poly([1, 0], [1, -1], [1, -2], [1, -3], [1, -4, 1]), "P6")
    # All possible assignments of the six marked K4 edges to incident trees.
    pairs = list(itertools.combinations(range(4), 2))
    loads = []
    for owner in itertools.product((0, 1), repeat=len(pairs)):
        cnt = Counter(pair[i] for pair, i in zip(pairs, owner))
        need(sum(cnt.values()) == 6, "six marked edges")
        loads.append(max(cnt.values()))
    need(len(loads) == 64 and min(loads) == 2, "four units cannot carry six edges")
    print("K4 orientations: 64; least possible maximum load:", min(loads))


def coloring(points):
    n = len(points)
    d = len(points[0])
    need(len(set(points)) == n, "distinct points")
    colors = [set() for _ in range(d)]
    disps = {}
    for i, j in itertools.combinations(range(n), 2):
        v = tuple(abs(a - b) for a, b in zip(points[i], points[j]))  # m15
        h = max(v)
        need(h > 0 and v.count(h) == 1, "smooth nonzero edge")
        disps[i, j] = v
        colors[v.index(h)].add((i, j))
    need(sum(map(len, colors)) == n*(n-1)//2, "complete coloring")
    return colors, disps


def double_stars():
    for d in range(2, 11):  # m16
        raw = [tuple(4 if j == i else (1 if j > i else -1) for j in range(d)) for i in range(d)]  # m17
        pts = [tuple(s * v for v in row) for row in raw for s in (1, -1)]
        cc, ds = coloring(pts)
        picks = []
        for c, ed in enumerate(cc):
            need(len(ed) == 2*d-1, "double-star edges")
            g = adj(2*d, ed)
            hubs = {2*c, 2*c+1}  # m18
            need((2*c, 2*c+1) in ed, "antipodal edge")
            for v in range(2*d):
                exp = d if v in hubs else 1
                need(len(g[v]) == exp, "balanced centers")
            for i in range(d):
                if i != c:
                    need({w for v in (2*i, 2*i+1) for w in g[v]} == hubs, "one leaf per center per pair")
            need(len(distances(g, 0)) == 2*d, "connected double star")
            picks.append(2*c)
        for a, b in itertools.combinations(range(d), 2):
            for u in (2*a, 2*a+1):
                for w in (2*b, 2*b+1):
                    v = ds[u, w]
                    pair = (5, 3) if u % 2 == w % 2 else (3, 5)
                    need((v[a], v[b]) == pair and all(v[i] <= 2 for i in range(d) if i not in (a, b)), "5:3")
        # Check center capacity also on every actual packing and each mark-pair incidence.
        for x, y in itertools.combinations(picks, 2):
            c = next(i for i, e in enumerate(cc) if (x, y) in e)
            need(c in (x//2, y//2), "incident mark owner")
        need(d*(d-1)//2 <= d*(d-1), "double-star mark capacity")
        ch = [1, 0], [1, -d], [1, -(d+2), 2]  # m19
        need(char(lap(adj(2*d, cc[0]))) == poly(*ch, *([[1, -1]]*(2*d-4))), "double-star polynomial")
        print("double-star", d, "edges", len(ds), "color size", len(cc[0]))
    need(d == 10, "last dimension")


def cyclic():
    u = (6, 2, 1, 8, 4)  # m20
    v = (6, 1, 6, 0, 1)  # m21
    pts = [tuple(w[(j-c) % 5] for c in range(5)) for w in (u, v) for j in range(5)]  # m22
    colors, ds = coloring(pts)
    need(len(ds) == 45, "45 edges")
    print("points in index order", pts)
    for (i, j), row in sorted(ds.items()):
        print("edge", i, j, row, "winner", row.index(max(row)))
    for i, j, raw, win in [
        (0, 1, "42471", 3), (0, 2, "52236", 4), (5, 6, "55165", 3),
        (5, 7, "00651", 2), (0, 5, "03851", 2), (0, 6, "52714", 2),
        (0, 7, "03202", 1), (0, 8, "62751", 2), (0, 9, "54204", 0)
    ]:
        row = tuple(map(int, raw))
        need(ds[i, j] == row and (i, j) in colors[win], "nine prototype rows")
    base = {(0, 9), (1, 3), (2, 3), (3, 6), (3, 8), (3, 9), (4, 6), (5, 8), (7, 8)}  # m23
    for c, e in enumerate(colors):
        perm = [5*(a//5) + (a+c) % 5 for a in range(10)]  # m24
        want = {tuple(sorted((perm[i], perm[j]))) for i, j in base}
        need(e == want and len(e) == 9 and len(distances(adj(10, e), 0)) == 10, "translated spanning trees")
        print("color", c, sorted(e))
    g = adj(10, colors[0])
    q = lap(g, 10, 3)  # m25
    ms = [det([row[:k] for row in q[:k]]) for k in range(11)]
    oracle = [1, 7, 49, 343, 6321, 44247, 309729, -840007, -5880049, -22693223, -11414991]
    need(ms == oracle and changes(ms) == 1 and inertia(char(q)) == (1, 0, 9), "U shifted spectrum")
    ca = char(lap(g))
    f1 = [1, -3, 1]  # m26
    f2 = [1, -13, 56, -95, 57, -10]  # m27
    need(ca == poly([1, 0], [1, -1], [1, -1], f1, f2), "U factorization")
    need(3**2 - 7*3*10 + 2*100 == -1, "T5 bound")
    # Exact comparisons by signs of quadratics on [0,1] (both strictly decreasing).
    need(1-6*3+2*9 > 0 and 1-4*3+9 < 0, "T4 and P6 vs one third")
    # At a(S), x^2=3x-1, so x^2-6x+2=1-3x<0 iff a(S)>1/3.
    need(1-3*3+9 > 0, "S vs T4")
    print("U minors", ms)
    print("U characteristic polynomial descending", ca)
    print("nonpositive shifted U inertia", inertia(char(q))[:2])


def run():
    check_trees()
    double_stars()
    cyclic()
    print("PASS")


def mutate():
    # Each edit is a real arithmetic, combinatorial, geometry or spectral change in the program.
    # Never count syntax errors, crashes, timeouts or edits to the harness as killed.
    changeset = [
        ("m01", "min(", "tuple("), ("m02", "+ 1", "+ 2"),
        ("m03", " - ", " + "), ("m04", "sign *", "-sign *"),
        ("m05", "-sum(", "sum("), ("m06", "< 0", "> 0"), ("m07", "(-1)", "(1)"),
        ("m08", "1, 8", "1, 7"), ("m09", "old, n", "0, n"),
        ("m10", "4 - 3", "4 - 2"), ("m11", "3*k - 1", "3*k + 1"),
        ("m12", "18 *", "9 *"), ("m13", "7-k", "8-k"),
        ("m14", "3, 1", "4, 1"), ("m15", "a - b", "a + b"),
        ("m16", "2, 11", "2, 10"), ("m17", "4 if", "3 if"), ("m18", "2*c+1", "2*c"),
        ("m19", "d+2", "d+1"), ("m20", "1, 8", "1, 7"), ("m21", "6, 0", "6, 1"),
        ("m22", "j-c", "j+c"), ("m23", "(0, 9)", "(0, 8)"), ("m24", "(a+c)", "(a-c)"),
        ("m25", "10, 3", "10, 2"), ("m26", "-3", "-2"), ("m27", "-95", "-94"),
        ("m20", "6, 2", "5, 2"), ("m21", "1, 6", "1, 5"), ("m19", ", 2]", ", 3]"),
        ("m10", "4 - 3", "5 - 3"), ("m14", "3, 1", "3, 2"), ("m27", "57", "56"),
        ("m11", "3*k", "2*k"), ("m20", "8, 4", "8, 5"), ("m13", "u-v", "u+v")
    ]
    src = Path(__file__).read_bytes().decode("ascii").splitlines(True)
    with tempfile.TemporaryDirectory() as td:
        for number, (tag, old, new) in enumerate(changeset, 1):
            rows = src[:]
            ids = [i for i, s in enumerate(rows) if s.rstrip().endswith("# " + tag)]
            need(len(ids) == 1 and rows[ids[0]].count(old) == 1, "edit anchor")
            i = ids[0]
            rows[i] = rows[i].replace(old, new)
            need(sum(x != y for x, y in zip(src, rows)) == 1, "physical single-line edit")
            path = Path(td, "mut_%02d.py" % number)
            path.write_bytes("".join(rows).encode("ascii"))
            flags = ["-O"] if sys.flags.optimize else []
            res = subprocess.run([sys.executable, "-B", "-S"] + flags + [str(path)],
                                 stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=90)
            caught = res.returncode == 1 and not res.stderr and b"REJECT:" in res.stdout
            need(caught, "uncaught mutant " + str(number))
            print("killed", number, tag, "line", i+1, res.stdout.splitlines()[-1].decode("ascii"))
    print("physical single-line mutants killed:", len(changeset))


if __name__ == "__main__":
    try:
        need(sys.argv[1:] in ([], ["--mutate"]), "arguments")
        run()
        if sys.argv[1:]:
            mutate()
    except Reject as err:
        print("REJECT:", err)
        sys.exit(1)
