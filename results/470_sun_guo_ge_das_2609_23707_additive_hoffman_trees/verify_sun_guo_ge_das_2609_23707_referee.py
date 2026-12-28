"""Independent exact certificates. Polynomials are in ascending order. No nonstdlib dependencies."""
import ast
import hashlib
import itertools
import math
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def check(flag, tag):
    if not flag:
        raise ValueError(tag)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def cut(p):
    p = list(p)
    while p and not p[-1]:
        p.pop()
    return p


def add(p, q, s=1):
    r = [0] * max(len(p), len(q))
    for i, a in enumerate(p):
        r[i] += a
    for i, b in enumerate(q):
        r[i] += s * b
    return cut(r)


def mul(p, q):
    r = [0] * (len(p) + len(q))
    for i, a in enumerate(p):
        if a:
            for j, b in enumerate(q):
                r[i + j] += a * b
    return cut(r)


def prod(seq):
    v = [1]
    for x in seq:
        v = mul(v, x)
    return v


def prim(p):
    g = math.gcd(*p) if p else 1
    return [x // g for x in p] if g else []


def negrem(p, q):
    p = list(p)
    while p and len(p) >= len(q):
        h = len(p) - len(q)
        a, b = q[-1], p[-1]
        sg = 1 if a > 0 else -1
        p = [abs(a) * v for v in p]
        for i, v in enumerate(q):
            p[h + i] -= sg * b * v
        p = prim(cut(p))
    return [-v for v in p]


def chains(p):
    # Signed primitive Euclidean PRS. Recurse on the gcd to count repeated roots with multiplicity.
    out = []
    while len(p) > 1:
        c = [p, prim([i * p[i] for i in range(1, len(p))])]
        while True:
            t = negrem(c[-2], c[-1])
            if not t:
                break
            c.append(t)
        out.append(c)
        p = c[-1]
    return out


def at(p, a, den):
    v = 0
    e = 1
    for b in reversed(p):
        v = a * v + e * b
        e *= den
    return v


def changes(ss):
    signs = [x > 0 for x in ss if x]
    return sum(a != b for a, b in zip(signs, signs[1:]))


def n_above(cs, a, den):
    return sum(changes(at(p, a, den) for p in c) - changes(p[-1] for p in c) for c in cs)


def adjacency(p, sites):
    e = [(i, i + 1) for i in range(p - 1)]
    size = p
    for v, length in sites:
        for _ in range(length):
            e.append((v, size))
            v, size = size, size + 1
    a = [set() for _ in range(size)]
    for i, j in e:
        a[i].add(j)
        a[j].add(i)
    return a


def build(name, n, d):
    if name == "F":
        return adjacency(n - 3, [(1, 1), (d, 1), (n - 5, 1)])
    if name == "D":
        return adjacency(n - 2, [(1, 1), (d, 1)])
    if name == "A":
        return adjacency(n - 2, [(2, 1), (n - 6, 1)])
    if name == "B":
        return adjacency(n - 2, [(2, 1), (n - 5, 1)])
    if name == "C":
        return adjacency(n - 3, [(1, 1), (n - 6, 2)])
    if name == "T":
        return adjacency(n - 2, [(2, 2)])
    if name == "U":
        return adjacency(n - 1, [(d, 1)])
    raise ValueError("name")


def orient(adj):
    u = [0]
    par = {0: -1}
    son = [[] for _ in adj]
    for i in u:
        for j in sorted(adj[i]):
            if j != par[i]:
                check(j not in par, "cycle")
                par[j] = i
                u.append(j)
                son[i].append(j)
    check(len(u) == len(adj), "connected")
    return list(reversed(u)), son


def characteristic(tree):
    order, son = tree
    p, q = {}, {}
    for i in order:
        ch = son[i]
        q[i] = prod(p[j] for j in ch)
        f = [0] + q[i]
        for j in ch:
            f = add(f, prod([q[j]] + [p[h] for h in ch if h != j]), -1)
        p[i] = f
    return p[0]


def inertia(tree, a, den):
    # Sturm-Jacobi leading minors in leaf-first order. All pivots nonzero at nonintegral rationals.
    order, son = tree
    p, q = {}, {}
    neg = 0
    for i in order:
        ch = son[i]
        q[i] = math.prod(p[j] for j in ch)
        v = a * q[i]
        for j in ch:
            v -= den * den * q[j] * math.prod(p[h] for h in ch if h != j)
        p[i] = v
        check(v != 0, "pivot")
        neg += (v < 0) != (q[i] < 0)
    return neg, p[0]


def isol(count, j, bits):
    # Grid nodes are odd over an even power of two, hence not roots of monic integer polynomials.
    den = 2 << bits
    l, h = -2 * den, 2 * den
    while h - l > 1:
        m = (l + h) // 2
        if count(2 * m + 1, den) >= j:
            l = m
        else:
            h = m
    return Q(2 * l + 1, den), Q(2 * h + 1, den)


def qsign(p):
    return (p > 0) - (p < 0)


def eta_cmp(x):
    if x <= 2:
        return -1
    return qsign(x ** 4 - 4 * x * x - 1)


def sgn_interval(lo, hi, k):
    a = eta_cmp(lo - 2 * k + 2)
    b = eta_cmp(hi - 2 * k + 2)
    check(a == b and a != 0, "precision")
    return a


def fmul(p, q):
    z = mul(p, q)
    while len(z) > 4:
        v = z.pop()
        z[-2] += 4 * v
        z[-4] += v
    return cut(z)


def fpow(z, n):
    y = [1]
    for _ in range(n):
        y = fmul(y, z)
    return y


def times(z, a):
    return cut([x * a for x in z])


def fieldtest():
    e = [0, 1]
    ei = [0, -4, 0, 1]
    r = times(add(e, ei, -1), Q(1, 2))
    s = fmul(r, r)
    one = [1]
    rt5 = add(fmul(e, e), [2], -1)
    check(fmul(e, ei) == one and fmul(rt5, rt5) == [5], "quartic")
    check(add(fmul(s, s), s) == one, "golden")
    check(add(fmul(r, e), s, -1) == one, "root-transfer")
    # p2=e/(e^2-1): 2*p2+r=e.
    check(times(e, 2) == fmul(add(e, r, -1), add(fmul(e, e), one, -1)), "starlike")
    # C denominator times (1-s) equals 2 sqrt(5) times (1-s).
    lhs = add(fmul(add(one, fmul(ei, ei)), add(one, s, -1)), times(s, 2))
    check(lhs == times(fmul(rt5, add(one, s, -1)), 2), "C simplification")
    for sign in (-1, 1):
        # Fraction pair top/bottom for horizon 2: ordinary one vertex vs root with two terminal leaves.
        a, b = (one, e) if sign == -1 else (e, add(fmul(e, e), [2], -1))
        for length in range(2, 15):
            u = fpow(s, length)
            den = add(one, u, sign)
            num = add(fmul(r, den), fmul(ei, u), sign)
            check(fmul(a, den) == fmul(b, num), "reflection")
            a, b = b, add(fmul(e, b), a, -1)


def boundtest(x, j):
    y = 0
    for _ in range(j):
        y = Q(1, x - y)
    w = x - Q(1, x) - y
    return 0 < 2 * w <= x and w * (x - w) > 1


def arc(z, depth):
    v = sum(Q((-1) ** i, (2 * i + 1) * z ** (2 * i + 1)) for i in range(depth))
    w = v + Q((-1) ** depth, (2 * depth + 1) * z ** (2 * depth + 1))
    return min(v, w), max(v, w)


def phase(name, n, k, m):
    # Verify nearest-integer and ambiguity strip WITHOUT logarithms, using monotone positive intervals.
    # 16 atan(1/5)-4 atan(1/239) via the tangent addition theorem.
    a, b = arc(5, 9)
    c, d = arc(239, 3)
    pi0, pi1 = 16 * a - 4 * d, 16 * b - 4 * c
    den = 10 ** 12
    rt = math.isqrt(5 * den * den)
    g0, g1 = Q(rt, den), Q(rt + 1, den)
    e0 = Q(math.isqrt(2 * den * den + rt * den), den)
    e1 = Q(1 + math.isqrt(2 * den * den + (rt + 1) * den), den)
    s0, s1 = (g0 - 1) * Q(1, 2), (g1 - 1) * Q(1, 2)
    u = Q(1, 2) if name == "F" else 0
    v = sum((j - u) ** 2 for j in range(1, k))
    gap = (k - u) ** 2 - (k - 1 - u) ** 2
    z0 = Q(n * n, 2 * g1 * e1 * pi1 * pi1 * v) * s0 ** m
    z1 = Q(n * n, 2 * g0 * e0 * pi0 * pi0 * v) * s1 ** m
    h0 = Q(1, s1)
    lim = 1 + Q(gap, 4 * v)
    check(z0 * z0 > Q(1, h0) and z1 * z1 < h0, "nearest")
    return z0 ** 4 > Q(1, h0) and z1 ** 4 < h0 and z0 > Q(1, lim) and z1 < lim


def bare(a):
    a = [r[:] for r in a]
    n = len(a)
    sg, prev = 1, 1
    for j in range(n - 1):
        if not a[j][j]:
            p = next((h for h in range(j + 1, n) if a[h][j]), None)
            if p is None:
                return 0
            a[p], a[j] = a[j], a[p]
            sg = -sg
        piv = a[j][j]
        for h in range(j + 1, n):
            for l in range(j + 1, n):
                val = a[h][l] * piv - a[h][j] * a[j][l]
                check(val % prev == 0, "Bareiss exactness")
                a[h][l] = val // prev
        prev = piv
    return sg * a[-1][-1]


def compound(adj, k, x):
    sets = list(itertools.combinations(range(len(adj)), k))
    idx = {s: i for i, s in enumerate(sets)}
    mat = [[x if i == j else 0 for j in range(len(sets))] for i in range(len(sets))]
    for i, s in enumerate(sets):
        for v in s:
            for w in adj[v]:
                if w not in s:
                    j = idx[tuple(sorted((set(s) - {v}) | {w}))]
                    crosses = sum(min(v, w) < z < max(v, w) for z in s)
                    mat[i][j] = -((-1) ** crosses)
    return mat


def quick():
    fieldtest()
    check(boundtest(Q(101, 50), 2) and boundtest(Q(2037, 1000), 3), "fixed summands")
    check(eta_cmp(Q(2057, 1000)) == -1 and eta_cmp(Q(206, 100)) == 1, "eta sides")
    counts = {"F": (1, 4, 9), "D": (1, 4), "A": (2, 8), "B": (2, 9), "C": (1, 8), "T": (2,), "U": (4,)}
    for name, expected in counts.items():
        a = build(name, 14, 4)
        check(len(a) == 14 and tuple(i for i, s in enumerate(a) if len(s) == 3) == expected, "sites")
        t = orient(a)
        p = characteristic(t)
        mat = [[7 * int(i == j) - 3 * int(j in a[i]) for j in range(14)] for i in range(14)]
        check(p[-3:] == [-13, 0, 1] and at(p, 7, 3) == bare(mat), "charpoly")
        cs = chains(p)
        for den, num in ((3, 7), (5, 2), (4, 7), (8, 17), (3, -4)):
            inv, det = inertia(t, num, den)
            check(at(p, num, den) == det and n_above(cs, num, den) == inv, "root count")
    check(n_above(chains([1, 0, 1]), 1, 3) == 0, "infinite-end variation")
    check(n_above(chains([0, 0, 0, -1, 0, 1]), -1, 2) == 4, "multiplicities")
    check(changes([-1, 0, 1, -2]) == 2 and qsign(-5) == -1, "variations")
    star = adjacency(3, [(1, 1)])
    # K1,3: spectrum -sqrt(3),0,0,sqrt(3); exterior pair sums +-sqrt(3) twice plus 0 twice.
    for k, expected in ((1, 4), (2, 4), (3, 4)):
        check(bare(compound(star, k, 2)) == expected, "wedge")
    check(compound(star, 2, 2)[3][4] == 0, "wedge-structure")
    for name, n, k, m in (("F", 105, 2, 13), ("D", 105, 2, 10), ("F", 365, 3, 13), ("D", 402, 3, 12)):
        check(phase(name, n, k, m), "window")
    return "unit=PASS"


def sample(name, n, d, k, expected, classic):
    a = build(name, n, d)
    t = orient(a)
    p = characteristic(t)
    cs = chains(p) if classic else None
    def count(i, den):
        if cs:
            return n_above(cs, i, den)
        return inertia(t, i, den)[0]
    intervals = [isol(count, j, 29) for j in range(1, k + 2)]
    for j, (l, h) in enumerate(intervals, 1):
        # Lower/upper rational endpoints independently certify ranks and the characteristic sign change.
        u, detl = inertia(t, l.numerator, l.denominator)
        v, deth = inertia(t, h.numerator, h.denominator)
        check(u == j and v == j - 1, "isolated simple root")
        check((detl > 0) != (deth > 0), "root bracket")
        check(at(p, h.numerator, h.denominator) == deth, "full characteristic")
    lo, hi = map(list, zip(*intervals))
    check(sum(lo[:k]) > 2 * k, "lower endpoint")
    side = sgn_interval(sum(lo[:k]), sum(hi[:k]), k)
    runner = sgn_interval(sum(lo[:k-1]) + lo[k], sum(hi[:k-1]) + hi[k], k)
    check(side == expected and runner < 0, "top/runner signs")
    gap = lo[k-1] - hi[k]
    check(gap > 0, "gap")
    nums = ",".join(str(int(x * (2 << 29))) for x in lo)
    return "%s %s %s %s %s %s %s" % (name, n, d, k, side, runner, nums)


def algsign(z):
    # Enclose the real value of a reduced quartic-field element by exact rational interval arithmetic.
    a, b = Q(2), Q(3)
    for _ in range(1024):
        l = sum(c * (a if c >= 0 else b) ** i for i, c in enumerate(z))
        h = sum(c * (b if c >= 0 else a) ** i for i, c in enumerate(z))
        if l > 0 or h < 0:
            return 1 if l > 0 else -1
        m = (a + b) * Q(1, 2)
        if eta_cmp(m) > 0:
            b = m
        else:
            a = m
    raise ValueError("field sign unresolved")


def directbit(name, n, d):
    a = build(name, n, d)
    b = compound(a, 2, 0)  # b=-A^[2]; compute det((2+eta)I+b) without graph eigenvalues.
    h = len(b)
    sparse = [[(j, -x) for j, x in enumerate(row) if x] for row in b]
    cols = [[int(i == j) for j in range(h)] for i in range(h)]
    # Sparse matrix powers, Newton identities. tr(P^j), then characteristic coefficients.
    cf, tr = [1], [0]
    for j in range(1, h + 1):
        cols = [[sum(x * row[q] for q, x in nbr) for nbr in sparse] for row in cols]
        tr.append(sum(row[i] for i, row in enumerate(cols)))
        v = -sum(cf[j-l] * tr[l] for l in range(1, j+1))
        check(v % j == 0, "Newton")
        cf.append(v // j)
    z = []
    for c in cf:
        z = add(fmul(z, [2, 1]), [c])
    s = algsign(z)
    # Independent sign including ALL pairs, using the ordinary characteristic PRS with multiplicities.
    cs = chains(characteristic(orient(a)))
    roots = [isol(lambda i, den: n_above(cs, i, den), j, 22) for j in range(1, n + 1)]
    parity = 1
    for (l, h), (v, w) in itertools.combinations(roots, 2):
        parity *= -sgn_interval(l + v, h + w, 2)
    check(parity == s, "direct field determinant")
    return "%s/%d/%d:dim=%d sign=%d" % (name, n, d, len(b), s)


def pairbit(name, n, d):
    # Independent alternative to the dense compound: exact trace identity on unordered pairs.
    p = characteristic(orient(build(name, n, d)))[::-1]
    h = n * (n - 1) // 2
    tr, w, cf = [n], [0], [1]
    pascal = [1]
    for j in range(1, h + 1):
        v = -sum(p[l] * tr[j - l] for l in range(1, min(n, j - 1) + 1))
        tr.append(v - (j * p[j] if j <= n else 0))
        pascal = [1] + [pascal[i] + pascal[i-1] for i in range(1, len(pascal))] + [1]
        v = sum(b * tr[i] * tr[j-i] for i, b in enumerate(pascal)) - (1 << j) * tr[j]
        check(v % 2 == 0, "pair trace")
        w.append(v // 2)
        v = -sum(cf[j-i] * w[i] for i in range(1, j+1))
        check(v % j == 0, "pair Newton")
        cf.append(v // j)
    z = []
    for val in cf:
        z = add(fmul(z, [2, 1]), [val])
    return algsign(z)


def exhaustive(name, n, target):
    last = n - (8 if name == "F" else 5)
    for d in range(4, last + 1):
        t = orient(build(name, n, d))
        roots = [isol(lambda a, den: inertia(t, a, den)[0], j, 19) for j in (1, 2)]
        l, h = map(sum, zip(*roots))
        check(l > 4, "sweep lower")
        inside = sgn_interval(l, h, 2) < 0
        ok = d >= target and (name != "F" or d <= n - 4 - target)
        check(inside == ok, "sweep shape")
    return "%s/%d f=%d sites=%d" % (name, n, target, last - 3)


def cells(p, sites):
    tree = orient(adjacency(p, [(s, 1) for s in sites]))
    b = len(sites)
    # Exactly b roots in (2.04, 2.08) and all the rest below two (tree interlacing in the report).
    check(inertia(tree, 51, 25)[0] == b and inertia(tree, 52, 25)[0] == 0, "outlier band")
    cs = chains(characteristic(tree))
    check(n_above(cs, 2, 1) == b, "outlier count")


def full():
    quick()
    results = []
    for name in "ABCTU":
        for d in ((2, 3, 30, 56) if name == "U" else (0,)):
            results.append(sample(name, 60, d, 2, -1, True))
    for name, n, k, m, ex in (("F", 105, 2, 13, -1), ("D", 105, 2, 10, -1), ("F", 487, 2, 19, 1),
                               ("D", 372, 2, 15, 1), ("F", 365, 3, 13, 1), ("D", 402, 3, 12, 1)):
        check(phase(name, n, k, m), "canonical site")
        for off in (-1, 0, 1):
            expected = 1 if off == -1 else (-1 if off == 1 else ex)
            results.append(sample(name, n, m + off, k, expected, n == 105))
        if name == "F":
            p = characteristic(orient(build(name, n, m)))
            q = characteristic(orient(build(name, n, n - 4 - m)))
            check(p == q, "mirror")
    print("family n site k sign(S-t) sign(runner-t) lower-odd-numerators (den=2^30,width=2/2^30)")
    print("\n".join(results))
    for name, n, d in (("F", 12, 4), ("D", 12, 4)):
        print("direct " + directbit(name, n, d))
    for name, n, wanted in (("F", 12, 1), ("D", 12, 1), ("F", 24, -1), ("D", 35, -1)):
        check(pairbit(name, n, 4) == wanted, "quartic pair determinant")
        print("pair-det %s/%d/4 sign=%d" % (name, n, wanted))
    for name, n, f in (("F", 60, 10), ("D", 60, 7), ("F", 105, 13), ("D", 105, 10)):
        print("all-sites " + exhaustive(name, n, f))
    for p, sites in ((51, [25]), (61, [15, 41]), (80, [13, 39, 64])):
        cells(p, sites)
    print("three separated-defect samples PASS")
    print("cases=%d; roots/gaps/algebra/compound/reflection PASS" % len(results))


# MUTATION-HARNESS: targets before this separator only.
EDIT = (
    ("r[i + j] += a * b", "r[i + j] -= a * b"),
    ("r[i] += s * b", "r[i] -= s * b"),
    ("p[h + i] -= sg * b * v", "p[h + i] -= sg * b * v * (2 if i == 0 and len(q) > 1 else 1)"),
    ("return [-v for v in p]", "return list(p)"),
    ("p = c[-1]", "p = [1]"),
    ("v = a * v + e * b", "v = a * v - e * b"),
    ("e *= den", "e *= 1"),
    ("sum(a != b for a, b", "sum(a == b for a, b"),
    (" - changes(p[-1] for p in c)", " + changes(p[-1] for p in c)"),
    ("range(p - 1)", "range(p - 2)"),
    ("(n - 5, 1)])\n    if name == \"D\"", "(n - 6, 1)])\n    if name == \"D\""),
    ("[(1, 1), (d, 1)])", "[(1, 1), (d+1, 1)])"),
    ("[(2, 1), (n - 6, 1)])", "[(2, 1), (n - 7, 1)])"),
    ("[(2, 1), (n - 5, 1)])", "[(2, 1), (n - 4, 1)])"),
    ("[(1, 1), (n - 6, 2)])", "[(1, 1), (n - 6, 1)])"),
    ("[(2, 2)])", "[(3, 2)])"),
    ("n - 1, [(d, 1)]", "n - 1, [(d-1, 1)]"),
    ("f = [0] + q[i]", "f = [1] + q[i]"),
    ("if h != j]), -1)", "if h != j]), 1)"),
    ("v -= den * den * q[j]", "v -= den * q[j]"),
    ("neg += (v < 0) !=", "neg += (v < 0) =="),
    ("x ** 4 - 4 * x * x - 1", "x ** 4 - 4 * x * x + 1"),
    ("z[-2] += 4 * v", "z[-2] += 3 * v"),
    ("z[-4] += v", "z[-4] -= v"),
    ("ei = [0, -4, 0, 1]", "ei = [0, -3, 0, 1]"),
    ("r = times(add(e, ei, -1)", "r = times(add(e, ei, 1)"),
    ("fpow(s, length)", "fpow(s, length+1)"),
    ("den = add(one, u, sign)", "den = add(one, u, -sign)"),
    ("add(fmul(e, b), a, -1)", "add(fmul(e, b), a, 1)"),
    ("w = x - Q(1, x) - y", "w = x - 2 * Q(1, x) - y"),
    ("16 * a - 4 * d", "16 * a - 8 * d"),
    ("if name == \"F\" else 0", "if name == \"D\" else 0"),
    ("z0 = Q(n * n, 2", "z0 = Q(n * n, 3"),
    ("mat[i][j] = -((-1) ** crosses)", "mat[i][j] = -1"),
    ("piv = a[j][j]", "piv = -a[j][j]"),
)


def mutations():
    src = Path(__file__).read_bytes()
    block, trailer = src.decode("ascii").split("\n# MUTATION-HARNESS:", 1)
    log = []
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td).joinpath("ref_mut.py")
        for num, (old, new) in enumerate(EDIT, 1):
            check(block.count(old) == 1, "anchor %d" % num)
            raw = (block.replace(old, new) + "\n# MUTATION-HARNESS:" + trailer).encode("ascii")
            ast.parse(raw)
            tmp.write_bytes(raw)
            runs = []
            for opts in ([], ["-O"]):
                cmd = [sys.executable, "-B", "-S"] + opts + [str(tmp), "--unit"]
                rr = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=12)
                check(rr.returncode == 3 and rr.stdout.startswith(b"REJECT ") and not rr.stderr, "kill %d" % num)
                runs.append(rr.stdout)
            check(runs[0] == runs[1], "mode drift")
            log.append("%02d %s %s" % (num, digest(raw), runs[0].decode("ascii").strip()))
    print("\n".join(log))
    print("mutants=%d; child_modes=2; stderr_bytes=0; rejection_pairs_identical=true" % len(log))


def main():
    if sys.argv[1:] == ["--mutations"]:
        mutations()
    elif sys.argv[1:] == ["--unit"]:
        print(quick())
    else:
        check(len(sys.argv) == 1, "arguments")
        full()


if __name__ == "__main__":
    try:
        main()
    except (ValueError, IndexError, ZeroDivisionError, KeyError) as exc:
        print("REJECT %s" % str(exc))
        sys.exit(3)
