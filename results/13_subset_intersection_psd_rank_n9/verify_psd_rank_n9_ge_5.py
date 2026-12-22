import ast
import itertools
import math
import sys
from pathlib import Path


def demand(ok, why):
    if not ok:
        raise ValueError(why)


def quo(n, d):
    return divmod(n, d)[0]


def half(n):
    return quo(n, 2)


def pc(x):
    return bin(x).count("1")


def masks(n, k):
    return [sum(1 << j for j in s) for s in itertools.combinations(range(n), k)]


def basis(rows, p=101):
    piv = {}
    ids = []
    for i, row in enumerate(rows):
        a = [v % p for v in row]
        for k in sorted(piv):
            f = a[k]
            if f:
                a = [(x - f * y) % p for x, y in zip(a, piv[k])]
        k = next((j for j, v in enumerate(a) if v), None)
        if k is not None:
            f = pow(a[k], p - 2, p)
            piv[k] = [v * f % p for v in a]
            ids.append(i)
    return ids


def bits(x, n):
    return [(x >> j) & 1 for j in range(n)]


def upper(n):
    return min(a + b for a in range(1, n) for b in range(1, n) if a * b >= n - 2)


def interval(n):
    g = next(k for k in range(1, n) if k * (k + 1) >= 2 * n)
    return max(g, 4, 5 if n >= 9 else 0), upper(n)


def entry(x, y, r):
    return r - pc(x & y)


def graph_check(n, x, y, extra=0):
    m = n - 1
    r = half(n)
    s, t = x >> m, y >> m
    h, j = r - s, r - t
    inner = m * pc(x & y & ((1 << m) - 1)) - h * j
    residual = (m + 1 + extra) * (s - t) ** 2
    rhs = h * (m - h) + j * (m - j) - 2 * inner + residual
    return 2 * m * entry(x, y, r) == rhs


def family(n):
    r, full = half(n), (1 << n) - 1
    xs = masks(n, r)
    ids = basis([bits(x, n) for x in xs])
    pick = [xs[i] for i in ids]
    minor = [[entry(x, y, r) for y in pick] for x in pick]
    demand(len(pick) == len(basis(minor)) == n, "rank minor")
    zeros = 0
    for x in xs:
        for y in xs:
            j = full ^ y
            d = entry(x, y, r)
            demand(d == pc(x & j), "complement indexing")
            zeros += int(d == 0)
            demand(graph_check(n, x, y), "scalar graph identity")
            for step in (1, 2):
                xx = x | ((1 << n) if step == 2 or n % 2 else 0)
                jj = j | ((1 << (n + 1)) if step == 2 else (0 if n % 2 else (1 << n)))
                demand(pc(xx) == half(n + step) and pc(jj) == n + step - half(n + step), "sizes")
                demand(pc(xx & jj) == d, "exact submatrix")
    m = n - 1
    a = r * (m - r)
    b = (r - 1) * (m + 1 - r)
    h = a + b + m + 1
    demand(a > 0 and b > 0 and a - h + b < 0 and h * h > 4 * a * b, "positive larger root")
    demand(zeros == len(xs), "unique zero")
    return len(xs), n, interval(n), (a, -h, b)


def cubes(I):
    l = [i for i in range(8) if I & (1 << i)]
    r = [i for i in range(8) if not I & (1 << i)]
    for p in itertools.permutations(r):
        yield frozenset(sum(1 << (p[j] if x & (1 << j) else l[j]) for j in range(4)) for x in range(16))


def cube_eval(s, degree=2):
    return [int((s & t) == t) for t in range(16) if pc(t) <= degree]


def cubes_check():
    ev = [cube_eval(s) for s in range(16)]
    for gone in itertools.combinations(range(16), 3):
        demand(len(basis([row for s, row in enumerate(ev) if s not in gone])) == 11, "cube weight")
    for I in masks(8, 4):
        cs = list(cubes(I))
        demand(len(cs) == len(set(cs)) == 24 and all(len(c) == 16 for c in cs), "cube count")
        demand(set.intersection(*(set(c) for c in cs)) == {I, 255 ^ I}, "cube core")
        for k in masks(8, 4):
            d = pc(I & ~k)
            demand(sum(int(k in c) for c in cs) == (24, 6, 4, 6, 24)[d], "cube incidence")
    demand(24 * 4 > 2 * 24 + 7 * 6 and 24 * 4 == 2 * 24 + 8 * 6, "weight at least ten")
    return 560, 70, 24, (24, 6, 4, 6, 24), 10


def gram(ds, c):
    return [[(di if i == j else 0) + c for j in range(len(ds))] for i, di in enumerate(ds)]


def gram_check():
    cnt = 0
    for mask in range(128):
        ds = [((i + 1) if bit else 0) for i, bit in enumerate(bits(mask, 7))]
        m = pc(mask)
        for c in (0, 2, -3):
            g = gram(ds, c)
            rank = len(basis(g))
            if m < 7:
                demand(rank == m + int(c != 0), "bordered diagonal rank")
            else:
                demand(rank >= m - 1, "rank one perturbation")
            if rank <= 4:
                same = 7 - m + int(c == 0)
                demand(same >= 4, "coincident points")
            cnt += 1
    return cnt


def quadratic(z, x):
    return sum(z[i][j] * a * b for i, a in enumerate(x) for j, b in enumerate(x))


def diag(vals):
    return [[v if i == j else 0 for j in range(len(vals))] for i, v in enumerate(vals)]


def endpoint_check():
    e1, e2 = (1, 0, 0, 0), (0, 1, 0, 0)
    w1 = diag((0, 2, 3, 3))
    w2 = diag((2, 0, 3, 3))
    z = [[b - a for a, b in zip(u, v)] for u, v in zip(w1, w2)]
    for i in range(4):
        demand(w1[i][i] + w2[i][i] > 0, "interior")
    demand(quadratic(z, e1) > 0 and quadratic(z, e2) < 0, "normal cuts kernel plane")
    co = [quadratic(z, e1), 0, quadratic(z, e2)]
    demand(3 - len(basis([co])) == 2, "dim of two-plane slice")
    # Rank-one trace-four 2-by-2 matrices: diagonal coordinate at two levels cuts a circle at four points.
    pts = [(1, b, 3) for b in (-1, 1)] + [(3, b, 1) for b in (-1, 1)]
    demand(all(a + d == 4 and a * d == 3 * b * b for a, b, d in pts), "off diagonal in sqrt3 units")
    # For every face, the affine evaluation vector of the complementary sum is label-independent.
    xs = masks(9, 4)
    count = 0
    for j in range(9):
        t = 511 ^ (1 << j)
        for i in xs:
            if i & (1 << j):
                continue
            k = t ^ i
            v = [2 - a - b for a, b in zip(bits(i, 9), bits(k, 9))]
            demand(v == [1 + int(h == j) for h in range(9)], "line normal")
            count += 1
    return count


def fourier_check():
    # Coefficient of each mixed symmetric product in every second Walsh moment of the projection identities.
    signs = list(itertools.product((-1, 1), repeat=5))
    pairs = list(itertools.combinations(range(5), 2))
    for i, j in pairs:
        demand(sum(v[i] * v[j] for v in signs) == 0, "flat coefficient")
        for k, l in pairs:
            c = sum(v[i] * v[j] * v[k] * v[l] for v in signs)
            demand(c == 32 * int((i, j) == (k, l)), "mixed coefficient")
    # All disjoint-edge equations on pair distances have kernel dimension eight.
    edge = list(itertools.combinations(range(8), 2))
    equations = []
    for a, b, c, d in itertools.combinations(range(8), 4):
        for p, q in [(((a, b), (c, d)), ((a, c), (b, d))), (((a, b), (c, d)), ((a, d), (b, c)))]:
            equations.append([int(t in p) - int(t in q) for t in edge])
    demand(len(basis(equations)) == 20, "disjoint edge rank")
    return len(signs), len(pairs), len(basis(equations))


def span_list(n):
    return [(a, b) for a in range(n, 11) for b in range(a, 11) if a + b <= 10 + n]


def residual8(n, a, b):
    return n == 8 and (a, b) in span_list(n) and not (a == n and b - n <= 1)


def negtests():
    cs = list(cubes(15))
    ev = [cube_eval(i) for i in range(16)]
    checks = [
        ("wrong zero map", pc(15 & 15) == 0),
        ("odd diagonal positive", entry(15, 15, 4) > 0),
        ("same new element both sides", pc((3 | 32) & (28 | 32)) == pc(3 & 28)),
        ("odd lift wrong side", pc(3) == half(6)),
        ("truncated incidence full rank", len(basis([bits(x & 127, 8) for x in masks(8, 4)])) == 8),
        ("quadratic root missing layer shift", graph_check(9, 15, 263, extra=-1)),
        ("infer square bound five", upper(9) == 5),
        ("order seven scalar graph four", 7 <= max(a * (4 - a) + 2 for a in range(1, 4))),
        ("order nine scalar graph five", 9 <= max(a * (5 - a) + 2 for a in range(1, 5))),
        ("all face pairs distinct sums needed", len({tuple(sorted((x, 255 ^ x))) for x in masks(8, 4)}) == 70),
        ("allow full spans n9", (10, 10) in span_list(9)),
        ("miss second cube", set(cs[0]) == {15, 240}),
        ("cubic support rule", sum(int((s & 7) == 7) for s in range(16)) >= 4),
        ("quadratic weight five on cube", sum(int((s & 3) == 3) for s in range(16)) >= 5),
        ("cube retained rank after four special deletions", len(basis([row for s, row in enumerate(ev) if s & 3 != 3])) == 11),
        ("constant binary circle functional cuts finitely", any(a + d != 4 for a, d in ((4, 0), (0, 4), (2, 2)))),
        ("forget normal on kernel plane", 3 - len(basis([[2, 0, -2]])) == 3),
        ("invertible singular endpoint", len(basis(diag((3, 2, 3, 0)))) == 4),
        ("Gram rank equals diagonal support always", len(basis(gram([1, 1, 0], 1))) == 2),
        ("zero block rank one impossible", len(basis(gram([0, 0], 1))) != 1),
        ("zero trace implies orthogonal for indefinite", quadratic(diag((1, -1)), (1, 1)) != 0),
        ("drop n8 two-dimensional residual", not residual8(8, 8, 10)),
        ("n8 both affine allowed by strengthened proof", residual8(8, 8, 8)),
        ("rank-one ceiling order eight equals nine", 4 ** 3 + 1 == 4 ** 3),
    ]
    for name, bad in checks:
        demand(not bad, "negative failed: " + name)
    return len(checks)


def hygiene():
    data = Path(__file__).read_bytes()
    demand(bytes((13,)) not in data and not data.startswith(bytes((239, 187, 191))), "LF and UTF-8")
    demand(data.endswith(bytes((10,))) and bytes((47,)) not in data, "no division character")
    demand(max(map(len, data.splitlines())) <= 240, "line byte cap")
    tree = ast.parse(data, feature_version=9)
    for node in ast.walk(tree):
        demand(type(node).__name__ not in ("Assert", "Match", "Div", "FloorDiv"), "AST guard")
        demand(not (isinstance(node, ast.Constant) and isinstance(node.value, (float, complex))), "exact atoms")
        demand(not (isinstance(node, ast.Attribute) and node.attr == "bit_count"), "version guard")
        demand(not (isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow) and isinstance(node.right, ast.UnaryOp)), "pow guard")


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    hygiene()
    expected = [(4, 4), (4, 4), (4, 5), (4, 5), (5, 6), (5, 6), (5, 6)]
    counts = [10, 20, 35, 70, 126, 252, 462]
    for n in range(5, 12):
        cnt, rank, bounds, poly = family(n)
        demand(cnt == counts[n - 5] and bounds == expected[n - 5], "table")
        print("n=%d size=%d rank=%d interval=%s layer_poly=%s" % (n, cnt, rank, bounds, poly))
    print("cube certificates:", cubes_check())
    print("bordered Gram cases:", gram_check())
    print("face responses:", endpoint_check())
    print("Walsh and edge checks:", fourier_check())
    print("n8 possible spans:", [(a, b) for a, b in span_list(8) if residual8(8, a, b)])
    print("source binary bounds:", 4 ** 3 + 1, 4 ** 3)
    print("negative controls rejected:", negtests())
    print("PASS finite exact certificates; universal implications are proved in the report.")


if __name__ == "__main__":
    main()
