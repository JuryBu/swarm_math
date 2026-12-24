from itertools import combinations, combinations_with_replacement, permutations, product
from math import comb, isqrt
from pathlib import Path
import ast
import os
import subprocess
import sys
import tempfile

P = 101
N = 6
W = (2, -3, 5, 1, -2, 4, 3, -5, 7, 2, -1, 6, 4, -3, 2, 1, 4, 3, -2, 5)
IDS = range(N)
TRIP = dict(zip(combinations(IDS, 3), W))


class Rejected(Exception):
    pass


def ck(ok, tag):
    if not ok:
        raise Rejected(tag)


def c(i, j, k):
    u = tuple(sorted((i, j, k)))
    if u[0] == u[2]:
        return 1
    return TRIP.get(u, 0)


def atom(i, j):
    if i > j:
        return atom(j, i)
    if i == 0:
        return {j: 1}
    if j <= 6:
        return {7 + t: c(i - 1, j - 1, t) for t in IDS if c(i - 1, j - 1, t)}
    if 1 <= i <= 6 and j == i + 6:
        return {13: 1}
    return {}


def mul(a, b):
    r = {}
    for i, u in a.items():
        for j, v in b.items():
            for k, z in atom(i, j).items():
                r[k] = r.get(k, 0) + u * v * z
    return {i: j for i, j in r.items() if j}


def moment(m):
    v = {0: 1}
    for i in m:
        v = mul(v, {1 + i: 1})
    return v.get(13, 0)


def det(a):
    a = [row[:] for row in a]
    n = len(a)
    s, h = 1, 1
    for j in range(n - 1):
        i = next((i for i in range(j, n) if a[i][j]), None)
        if i is None:
            return 0
        if i != j:
            a[j], a[i] = a[i], a[j]
            s = -s
        v = a[j][j]
        for i in range(j + 1, n):
            for l in range(j + 1, n):
                q, r = divmod(a[i][l] * v - a[i][j] * a[j][l], h)
                ck(r == 0, "DET-DIV")
                a[i][l] = q
        h = v
    return s * a[-1][-1]


def monos(d):
    return list(combinations_with_replacement(IDS, d))


def plus(a, b):
    return tuple(sorted(a + b))


def times(f, g):
    v = {}
    for a, u in f.items():
        for b, w in g.items():
            t = plus(a, b)
            v[t] = v.get(t, 0) + u * w
    return {a: r for a, r in v.items() if r}


def echelon(rows, columns):
    idx = {m: i for i, m in enumerate(columns)}
    piv = {}
    n = len(columns)
    for row in rows:
        v = [0] * n
        for m, val in row.items():
            v[idx[m]] = val % P
        for j in range(n):
            if not v[j]:
                continue
            if j not in piv:
                inv = pow(v[j], -1, P)
                piv[j] = [z * inv % P for z in v[j:]]
                break
            h = v[j]
            b = piv[j]
            v[j:] = [(z - h * t) % P for z, t in zip(v[j:], b)]
        if len(piv) == n:
            break
    return len(piv)


def algebra():
    ck(len(TRIP) == 20 and tuple(TRIP.values()) == W, "CUBIC")
    k = range(14)
    for i in k:
        ck(atom(0, i) == {i: 1}, "UNIT")
    for i in IDS:
        ck(atom(i + 1, i + 1) == {i + 7: 1}, "SQUARE")
        ck(atom(i + 1, i + 7) == {13: 1}, "SOCLE")
    for i, j in product(k, repeat=2):
        ck(atom(i, j) == atom(j, i), "COMM")
        if i and j == 13:
            ck(not atom(i, j), "NIL")
    for i, j, l in product(k, repeat=3):
        ck(mul(atom(i, j), {l: 1}) == mul({i: 1}, atom(j, l)), "ASSOC")
    base = [()] + [(i,) for i in IDS] + [(i, i) for i in IDS] + [(0, 0, 0)]
    g = [[moment(plus(a, b)) for b in base] for a in base]
    ck(det(g) == -1, "GRAM")
    ck(det([[0, 1, 2], [3, 7, 4], [5, 1, 9]]) == -71, "BAREISS")
    ck(moment(()) == 0 and moment((0, 0, 0)) == 1, "TRACE")
    ck(all(moment(t) == z for t, z in TRIP.items()), "CUBIC-MOMENT")
    return base


def vectors(base):
    q = []
    for i, j in combinations(IDS, 2):
        v = {(i, j): 1}
        for t in IDS:
            if c(i, j, t):
                v[(t, t)] = -c(i, j, t)
        ck(all(sum(val * moment(plus(a, b)) for a, val in v.items()) == 0 for b in base), "KERNEL")
        q.append(v)
    ck(len(q) == 15, "QUADRICS")
    quad = [times(a, b) for a, b in combinations_with_replacement(q, 2)]
    ck(len(quad) == 120 and all(quad), "PRODUCTS")
    rows5 = (times({(i,): 1}, row) for row in quad for i in IDS)
    r4 = echelon(quad, monos(4))
    ck(r4 == 120, "RANK-FOUR")
    r5 = echelon(rows5, monos(5))
    ck(r5 == 252, "RANK-FIVE")
    return r4, r5


def jet():
    dim = 14
    ambient = comb(12, 6)
    hermite = dim * (1 + N)
    low = sum(comb(i + 5, 5) for i in range(4))
    ck((ambient, hermite, low) == (924, 98, 84), "JET")
    top = comb(11, 5)
    bad = 120 + 252 + top
    good = ambient - hermite
    ck((bad, good, bad - good) == (834, 826, 8), "GAP")
    ck(2 * 2 + 1 <= 6 and 2 * 3 == 6, "DEGREES")


def adj(a):
    return [[((-1) ** (i + j)) * det([[a[u][v] for v in range(3) if v != i]
             for u in range(3) if u != j]) for j in range(3)] for i in range(3)]


def border(a, r, col, t):
    return det([u + [v] for u, v in zip(a, col)] + [list(r) + [t]])


def dot(r, a, col):
    return sum(r[i] * a[i][j] * col[j] for i, j in product(range(3), repeat=2))


def strassen():
    a = [[3, 1, 2], [2, 5, -1], [-1, 3, 2]]
    r, s, u, v = [1, 3, -2], [4, -2, 1], [5, 1, -3], [-1, 4, 2]
    lhs = dot(r, adj(a), v) - dot(s, adj(a), u)
    rhs = border(a, s, u, 9) - border(a, r, v, 9)
    ck(lhs != 0 and lhs == rhs, "BORDER")
    for x in range(-5, 6):
        inv = [1, -x, x * x]
        ck([inv[0], inv[1] + x * inv[0], inv[2] + x * inv[1]] == [1, 0, 0], "TRUNC")


def lifts():
    for k in range(14, 21):
        m = [1] * k + [0]
        a = 7
        b = -13
        d = 4
        diagonal = [a + b * y + d * y * y for y in m]
        ck(diagonal[-1] == a and all(e == a + b + d for e in diagonal[:-1]), "LIFT")
        ys = [j * 3 - k for j in range(k)]
        def poly(x):
            w = 1
            for y in ys:
                w *= x - y
            return w
        ck(all(poly(y) == 0 for y in ys) and poly(ys[-1] + 1) != 0, "ROOTS")


def kernel():
    ck(P > 1 and all(P % t for t in range(2, isqrt(P) + 1)), "MODULUS")
    base = algebra()
    delta_sample(base)
    interpolation()
    r = vectors(base)
    jet()
    strassen()
    lifts()
    print("OK core", r, "jet 98 codimension 90 gap 8")


def interpolation():
    pts = [(0,) * N]
    for i in IDS:
        for s in [-1, 1]:
            pts.append(tuple(s if j == i else 0 for j in IDS))
    pts.append((1, 1, 0, 0, 0, 0))
    ck(len(set(pts)) == 14, "NODES")
    cols = [m for d in range(3) for m in monos(d)]
    rows = []
    for p in pts:
        row = {}
        for m in cols:
            w = 1
            for j in m:
                w *= p[j]
            if w:
                row[m] = w
        rows.append(row)
    ck(echelon(rows, cols) == 14, "INTERPOLATION")


def delta_sample(base):
    g = [[moment(plus(a, b)) for b in base] for a in base]
    r = [i - 5 for i in range(14)]
    extension = [x + [sum(a * b for a, b in zip(x, r))] for x in g]
    row = [sum(r[i] * extension[i][j] for i in range(14)) for j in range(15)]
    ck(det(extension + [row]) == 0, "DELTA")
    coeff = [((-1) ** (j + 14)) * det([v[:j] + v[j + 1:] for v in extension]) for j in range(15)]
    ck(coeff[-1] != 0 and all(coeff[i] + coeff[-1] * r[i] == 0 for i in range(14)), "DELTA-MIX")


CUT_TABLE = True

def whole_chart():
    b = [()] + [(i,) for i in IDS] + [(i, i) for i in IDS] + [(0, 0, 0)]
    g = [[moment(plus(x, y)) for y in b] for x in b]
    ck(all(sum(g[i][j] * g[j][l] for j in range(14)) == int(i == l)
           for i in range(14) for l in range(14)), "INVERSE-GRAM")
    qs = {2: [], 3: []}
    for deg in (0, 1, 2, 3):
        for m in monos(deg):
            h = [moment(plus(y, m)) for y in b]
            v = {m: 1}
            for i, mon in enumerate(b):
                z = sum(g[i][j] * h[j] for j in range(14))
                v[mon] = v.get(mon, 0) - z
            v = {k: z for k, z in v.items() if z}
            if v:
                ck(all(len(k) == deg for k in v), "HOMOGENEOUS")
                qs[deg].append(v)
    ck([len(qs[i]) for i in (2, 3)] == [15, 55], "CHART-KERNEL")
    rk = []
    for l, h in [(2, 2), (2, 3), (3, 3)]:
        pairs = combinations_with_replacement(qs[l], 2) if l == h else product(qs[l], qs[h])
        rk.append(echelon((times(m, n) for m, n in pairs), monos(l + h)))
    ck(rk == [120, 252, 462] and sum(rk) == 834, "WHOLE-CHART")
    print("chart", rk, "rows 2485 columns 924")


MUTS = [
    ("P = 101", "P = 99", "MODULUS"),
    ("zip(combinations(IDS, 3), W)", "zip(combinations(IDS, 3), W[1:])", "CUBIC"),
    ("return {j: 1}", "return {j: 2}", "UNIT"),
    ("if u[0] == u[2]:", "if u[0] == u[1]:", "SQUARE"),
    ("j == i + 6:", "j == i + 5:", "SOCLE"),
    ("return atom(j, i)", "return {}", "COMM"),
    ("if j <= 6:", "if i == 1 and j == 13: return {13: 1}" + chr(10) + "    if j <= 6:", "NIL"),
    ("u * v * z", "u * v * z + int(i == 2 and j == 1)", "ASSOC"),
    ("+ [(0, 0, 0)]", "+ [(0, 0)]", "GRAM"),
    ("s = -s", "s = 1", "EITHER-DET"),
    ("v.get(13, 0)", "v.get(12, 0)", "GRAM"),
    ("v[(t, t)] = -c", "v[(t, t)] = c", "KERNEL"),
    ("q.append(v)", "q.extend([v, v])", "QUADRICS"),
    ("combinations_with_replacement(q, 2)", "combinations(q, 2)", "PRODUCTS"),
    ("r4 = echelon(quad,", "r4 = echelon(quad[1:],", "RANK-FOUR"),
    ("for row in quad for i in IDS", "for row in quad for i in (0,)", "RANK-FIVE"),
    ("dim * (1 + N)", "dim * N", "JET"),
    ("top = comb(11, 5)", "top = comb(10, 5)", "GAP"),
    ("ambient - hermite", "ambient + hermite", "GAP"),
    ("if v != i]", "if v != j]", "BORDER"),
    ("+ [list(r) + [t]]", "+ [list(reversed(r)) + [t]]", "BORDER"),
    ("[1, -x, x * x]", "[1, -x, -x * x]", "TRUNC"),
    ("[1] * k + [0]", "[0] * k + [1]", "LIFT"),
    ("w *= x - y", "w *= x + y", "ROOTS"),
    ("pts.append((1, 1, 0, 0, 0, 0))", "pts.append((0, 1, 0, 0, 0, 0))", "NODES"),
    ("w *= p[j]", "w *= p[0]", "INTERPOLATION"),
    ("det(extension + [row])", "det([v + [0] for v in g] + [[0] * 14 + [1]])", "DELTA"),
    ("** (j + 14)", "** (2 * j + 14)", "DELTA-MIX"),
]


def physical(src):
    left, m, right = src.partition("CUT_" + "TABLE = True")
    ck(bool(m), "TABLE")
    with tempfile.TemporaryDirectory(prefix="a734_") as d:
        for i, (old, new, tag) in enumerate(MUTS):
            ck(left.count(old) == 1, "PATCH-TARGET-" + str(i + 1))
            path = Path(d).joinpath("mut" + str(i + 1) + ".py")
            data = (left.replace(old, new) + m + right).encode("utf-8")
            path.write_bytes(data)
            ck(path.read_bytes() == data, "BYTES")
            cmd = [sys.executable]
            if sys.flags.optimize:
                cmd.append("-O")
            cmd.extend([str(path), "--kernel"])
            out = subprocess.run(cmd, capture_output=True, env=dict(os.environ, PYTHONUTF8="0"))
            tags = ["GRAM", "BAREISS"] if tag == "EITHER-DET" else [tag]
            ck(out.returncode == 1 and any(("REJECT " + t).encode("ascii") in out.stdout for t in tags),
               "MUTATION-" + str(i + 1) + ":" + str(out.stdout[:100]) + str(out.stderr[:100]))
            print("NEG", i + 1, out.stdout.decode("ascii").strip())
    print("physical", len(MUTS), "of", len(MUTS))


def lint(src):
    ck(chr(47) not in src, "LEXICAL")
    bans = (ast.Div, ast.FloorDiv, getattr(ast, "As" + "sert"))
    tree = ast.parse(src)
    for node in ast.walk(tree):
        ck(not isinstance(node, bans), "SYNTAX")
        ck(not isinstance(node, ast.Constant) or not isinstance(node.value, (float, complex)), "INEXACT")
    main_node = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "main")
    ck(len(main_node.body) >= 2, "ENTRY")


def main():
    sys.stdout.reconfigure(encoding='utf-8', newline=chr(10))
    sys.stderr.reconfigure(encoding='utf-8', newline=chr(10))
    try:
        src = Path(__file__).read_bytes().decode("utf-8")
        lint(src)
        kernel()
        if sys.argv[1:] != ["--kernel"]:
            whole_chart()
            physical(src)
    except Rejected as e:
        print("REJECT", str(e))
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
