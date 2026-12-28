"""Exact clean-room referee checks. Python >=3.9, standard library only.
Default: all checks and physical one-line mutants; --probe GROUP: one test family.
All 2^27 tables are covered, in lexicographic bit-slices, not by sampling.
"""
import ast
import itertools as it
import math
import operator
import subprocess
import sys
import tempfile
from collections import Counter
from functools import reduce
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class MathError(Exception):
    pass


def ck(test, label):
    if not test:
        raise MathError(label)


class Field:
    def __init__(self, q):
        self.q = q
        self.add = [[self.plus(i, j) for j in range(q)] for i in range(q)]
        self.mul = [[self.times(i, j) for j in range(q)] for i in range(q)]
        self.neg = [next(j for j in range(q) if not self.add[i][j]) for i in range(q)]
        self.inv = [0] + [next(j for j in range(q) if self.mul[i][j] == 1) for i in range(1, q)]

    def plus(self, a, b):
        return a ^ b if self.q == 4 else (a + b) % self.q

    def times(self, a, b):
        if self.q != 4:
            return (a * b) % self.q
        u = (a if b & 1 else 0) ^ (a << 1 if b & 2 else 0)
        return u ^ 7 if u & 4 else u

    def dot(self, a, b):
        s = 0
        for x, y in zip(a, b):
            s = self.add[s][self.mul[x][y]]
        return s


def rank(rows, f):
    basis = {}
    for row in rows:
        z = list(row)
        for j in sorted(basis):
            if z[j]:
                k = f.neg[z[j]]
                z = [f.add[a][f.mul[k][b]] for a, b in zip(z, basis[j])]
        p = next((j for j, a in enumerate(z) if a), None)
        if p is not None:
            k = f.inv[z[p]]
            basis[p] = [f.mul[k][a] for a in z]
    return len(basis)


def pts(m, q):
    return [v for v in it.product(range(q), repeat=m) if next((x for x in v if x), 0) == 1]


def wrow(v, f):
    return [f.mul[a][b] for i, a in enumerate(v) for b in v[i:]]  # M01


def gap():
    for m, q in ((3, 2), (2, 3), (2, 4), (2, 5), (3, 3)):
        f = Field(q)
        vs = pts(m, q)
        ck(len(vs) == (q ** m - 1) // (q - 1), "projective points")
        for k in range(1, min(len(vs), 5) + 1):
            for u in it.combinations(vs, k):
                d = rank(u, f)
                r = rank([wrow(v, f) for v in u], f)
                ck(r == d if k == d else d + 1 <= r <= k, "rank gap")
        if (m, q) == (2, 3):
            ck(rank([wrow(v, f) for v in vs], f) == 3, "four-line row rank")
    return "gap: q=2,3,4,5; F3 four-line rank=3"


def binary(q):
    f = Field(q)
    vs = pts(2, q)
    raw = list(it.product(range(q), repeat=4))
    pvals = []
    rvals = []
    mon = []
    cu = []
    for x, y in vs:
        xx = f.mul[x][x]  # M02
        xy = f.mul[x][y]  # M03
        yy = f.mul[y][y]  # M04
        mon.append((xx, xy, xy, yy))  # M05
        cu.append((f.mul[x][xx], f.mul[y][xx], f.mul[x][yy], f.mul[y][yy]))  # M06
    for v, products, cubics in zip(vs, mon, cu):
        x, y = v
        ck(products == tuple(f.times(a, b) for a in v for b in v), "binary bilinear basis products")
        t = [f.times(f.times(a, b), c) for a, b, c in ((x, x, x), (x, x, y), (x, y, y), (y, y, y))]
        ck(list(cubics) == t, "binary cubic basis evaluations")
    for coeff in raw:
        vals = [f.dot(coeff, t) for t in mon]
        pvals.append(tuple(f.mul[y][v] for (x, y), v in zip(vs, vals)))  # M07
        rvals.append(tuple(f.mul[x][v] for (x, y), v in zip(vs, vals)))  # M08
    free = every = 0
    # Each pair is an actual table (four free coefficients per output).
    for p in pvals:
        for r in rvals:
            free += all(a != b for a, b in zip(p, r))  # M09
            every += p == r  # M10
    cf = sum(all(f.dot(c, t) for t in cu) for c in raw)
    irr = (q ** 3 - q) // 3  # M11
    ck(cf == (q - 1) * irr, "cubic root-free")
    ck(free == q ** 4 * cf, "cubic fibers")
    ck(free == {2: 32, 3: 1296, 4: 15360, 5: 100000}[q], "raw table count")
    if q == 3:
        ck(every * q ** 4 == q ** 8 and every * q ** 3 < q ** 8, "four-line strict probability")
    return free


def small():
    return "m=2 labelled line-free: " + str([binary(q) for q in (2, 3, 4, 5)])


def choose(n, k):
    return math.comb(n, k) if 0 <= k <= n else 0


def trunc(x, t, j):
    if x < t:
        return 0
    z = sum((-1) ** i * choose(x - t, i) for i in range(j + 1))  # M12
    return choose(x, t) * z  # M13


def combin():
    for x, t, j in it.product(range(13), range(10), range(10)):
        b = trunc(x, t, j)
        h = int(x == t)
        sign = (-1) ** j  # M14
        ck(sign * (b - h) >= 0, "Bonferroni sign")
        if x > t and x - t > j:
            value = sign * choose(x, t) * choose(x - t - 1, j)  # M15
            ck(value == b, "truncated Pascal")
        else:
            ck(b == h, "boundary")
        y = sum((-1) ** i * choose(t + i, t) * choose(x, t + i) for i in range(j + 1))
        ck(y == b, "factorial product")
    for m in range(2, 20):
        for d in range(2, m):
            spare = (d - 1) * (m - d) - (m - 2)  # M16
            ck(spare == (d - 2) * (m - d - 1) and spare >= 0, "higher-dimensional decay")
            exp = d * (m - d) - (d + 1) * (m - 1)  # M17
            ck(exp == -m - d * d + d + 1, "dependent exponent")
    return "Bonferroni, Pascal, rank and Grassmann exponents: OK"


def bits(x):
    return [i for i in range(x.bit_length()) if (x >> i) & 1]


def parity(x):
    return bin(x).count("1") & 1


def xorall(xs):
    return reduce(operator.xor, xs, 0)


def constraint(x, y, normal):
    # Table bit index: output coordinate fastest, then right, then left input.
    return sum(normal << (9 * i + 3 * j) for i in bits(x) for j in bits(y))  # M18


def events():
    lines = []
    planes = []
    for z in range(1, 8):
        perp = [n for n in range(1, 8) if not parity(n & z)]  # M19
        n, p = perp[:2]
        lines.append([constraint(z, z, h) for h in (n, p)])  # M20
        planes.append([constraint(x, y, z) for x in (n, p) for y in (n, p)])  # M21
    return lines + planes


def slices(low, masks):
    size = 1 << low
    full = (1 << size) - 1
    columns = []
    for i in range(low):
        b = 1 << i
        columns.append((full // ((1 << b) + 1)) << b)
    lookups = []
    for eq in masks:
        lows = [xorall(columns[i] for i in bits(v & (size - 1))) for v in eq]
        cases = []
        for u in range(1 << len(eq)):
            a = full
            for j, c in enumerate(lows):
                a &= c if ((u >> j) & 1) else (full ^ c)  # M22
            cases.append(a)
        lookups.append(([v >> low for v in eq], cases))
    return size, full, lookups


def pop(x):
    return bin(x).count("1")


def census():
    low = 17
    size, full, tabs = slices(low, events())
    linefree = planefree = free = total = 0
    for hi in range(1 << (27 - low)):
        ls = ps = 0
        for j, (norms, cases) in enumerate(tabs):
            u = sum(parity(hi & v) << a for a, v in enumerate(norms))  # M23
            if j < 7:
                ls |= cases[u]  # M24
            else:
                ps |= cases[u]  # M25
        linefree += pop(full ^ ls)  # M26
        planefree += pop(full ^ ps)  # M27
        free += pop(full ^ (ls | ps))  # M28
        total += size
    ck((total, linefree, planefree, free) == (134217728, 17915904, 85250368, 15593472), "bit-slice census")
    return total, linefree, planefree, free


def sliceprobe():
    # Small independent direct evaluations test identical masks and bit-slice kernels.
    ev = events()
    ck(len(ev) == 14 and all(len(e) == 2 for e in ev[:7]) and all(len(e) == 4 for e in ev[7:]), "flags")
    low = 6
    size, _, tabs = slices(low, ev)
    for h in (0, 1, 3, 7, 103, 75431, 870133, 524287, 1934123):
        for j, (norms, cases) in enumerate(tabs):
            u = sum(parity(h & v) << a for a, v in enumerate(norms))
            for k in range(size):
                A = (h << low) | k
                def prod(x, y):
                    return xorall((A >> (9 * i + 3 * t)) & 7 for i in bits(x) for t in bits(y))
                z = (j % 7) + 1
                if j < 7:
                    truth = prod(z, z) in (0, z)
                else:
                    U = [v for v in range(8) if not parity(v & z)]
                    truth = all(prod(x, y) in U for x in U for y in U)
                ck((cases[u] >> k) & 1 == truth, "slice vs direct multiplication")
    return "slices vs direct: OK"


def rref2(rows):
    basis = {}
    for a in rows:
        for p in sorted(basis, reverse=True):
            if (a >> p) & 1:
                a ^= basis[p]
        if a:
            p = a.bit_length() - 1
            basis[p] = a
    return basis


def kernel2(rows, n):
    pivot = rref2(rows)
    basis = []
    for j in range(n):
        if j not in pivot:
            z = 1 << j
            for p in sorted(pivot):
                if parity(pivot[p] & z):
                    z ^= 1 << p
            basis.append(z)
    return basis


def gl3():
    return [g for g in it.product(range(1, 8), repeat=3) if len(rref2(g)) == 3]


def fixeq(g):
    rows = []
    for i, j, k in it.product(range(3), repeat=3):
        n = sum(((g[t] >> k) & 1) << t for t in range(3))  # M29
        lhs = n << (9 * i + 3 * j)  # M30
        rhs = constraint(g[i], g[j], 1 << k)  # M31
        rows.append(lhs ^ rhs)  # M32
    return rows


def dimcheck():
    # Immutable split matrices over F2/F3; expected is also checked by module-block calculations.
    cases = [(2, ((1, 1, 0), (0, 1, 0), (0, 0, 1)), 2, 14),
             (2, ((1, 1, 0), (0, 1, 1), (0, 0, 1)), 1, 7),
             (3, ((1, 1, 0), (0, 1, 0), (0, 0, 1)), 2, 13),
             (3, ((1, 0, 0), (0, 1, 0), (0, 0, 2)), 2, 14),
             (3, ((2, 0), (0, 2)), 2, 0),
             (3, ((1, 1), (0, 1)), 1, 3)]
    ds = []
    for q, g, known_s, expected in cases:
        f = Field(q)
        m = len(g)
        ix = range(m)
        s = max(m - rank([[(g[i][j] - (a if i == j else 0)) % q for j in ix] for i in ix], f)
                for a in range(q))
        eq = []
        for i, j, k in it.product(ix, repeat=3):
            row = []
            for u, v, h in it.product(ix, repeat=3):
                l = g[k][h] if (i, j) == (u, v) else 0
                r = g[u][i] * g[v][j] if h == k else 0
                row.append((l - r) % q)  # M33
            eq.append(row)
        dim = m ** 3 - rank(eq, f)  # M34
        ck(dim == expected and s == known_s and dim <= m * m * s, "intertwiner nullity")
        if q == 2:
            packed = tuple(sum(g[j][i] << j for j in ix) for i in ix)
            ck(len(kernel2(fixeq(packed), m ** 3)) == dim, "independent GF2 kernel")
        ds.append(dim)
    return "intertwiner nullities: " + str(ds)


def stab(free=15593472):
    identity = (1, 2, 4)
    ev = events()
    counts = Counter()
    group = gl3()
    ck(len(group) == 168, "GL order")
    for g in group:
        if g == identity:
            continue
        kernel = kernel2(fixeq(g), 27)
        states = [0]
        for b in kernel:
            states += [x ^ b for x in states]
        for a in states:
            if all(any(parity(a & v) for v in e) for e in ev):
                counts[a] += 1
    hist, mass = weights(counts, free)
    ck(hist == {1: 15593424, 7: 48}, "orders on no-proper-subalgebra tables")
    ck(mass % len(group) == 0 and mass // len(group) == 92820, "orbit count")
    return "stabilizers orders 1/7: %d/%d; orbits=%d" % (hist[1], hist[7], mass // len(group))


def weights(counts, free):
    hist = Counter(1 + k for k in counts.values())  # M35
    hist[1] = free - len(counts)  # M36
    mass = sum(h * n for h, n in hist.items())  # M37
    return hist, mass


def weightprobe():
    h, s = weights({10: 1, 11: 1, 15: 3}, 11)
    ck(h == {1: 8, 2: 2, 4: 1} and s == 16, "weighted histogram")
    return "orbit weighting: OK"

# (test family, old expression, replacement). Only the separately marked production line changes.
MUT = [
    ("gap", "v[i:]", "v[i + 1:]"),
    ("small", "f.mul[x][x]", "0"),
    ("small", "f.mul[x][y]", "0"),
    ("small", "f.mul[y][y]", "0"),
    ("small", "xx, xy, xy, yy", "xx, 0, 0, yy"),
    ("small", "f.mul[x][xx]", "0"),
    ("small", "f.mul[y][v]", "0"),
    ("small", "f.mul[x][v]", "0"),
    ("small", "all(a != b", "any(a != b"),
    ("small", "p == r", "p != r"),
    ("small", "q ** 3 - q", "q ** 3 + q"),
    ("combin", "(-1) ** i", "1"),
    ("combin", "choose(x, t) * z", "z"),
    ("combin", "(-1) ** j", "1"),
    ("combin", "x - t - 1, j", "x - t, j"),
    ("combin", "(d - 1) *", "d *"),
    ("combin", "(d + 1) *", "d *"),
    ("slice", "9 * i + 3 * j", "9 * i + j"),
    ("slice", "not parity", "parity"),
    ("slice", "in (n, p)", "in (n, n)"),
    ("slice", "for y in (n, p)", "for y in (x, x)"),
    ("slice", "(full ^ c)", "c"),
    ("census", "hi & v", "hi ^ v"),
    ("census", "ls |=", "ls ^="),
    ("census", "ps |=", "ps ^="),
    ("census", "full ^ ls", "ls"),
    ("census", "full ^ ps", "ps"),
    ("census", "(ls | ps)", "(ls & ps)"),
    ("dim", "<< t", "<< k"),
    ("dim", "9 * i + 3 * j", "3 * i + 9 * j"),
    ("dim", "1 << k", "1"),
    ("dim", "lhs ^ rhs", "lhs | rhs"),
    ("dim", "(l - r)", "(l + r)"),
    ("dim", "m ** 3 -", "m ** 2 -"),
    ("weights", "1 + k", "k"),
    ("weights", "free - len(counts)", "free"),
    ("weights", "h * n", "n"),
]

PROBES = dict(gap=gap, combin=combin, small=small, slice=sliceprobe, dim=dimcheck,
              census=census, weights=weightprobe)


def sourcecheck(data):
    ck(data.isascii() and b"\r" not in data and data.endswith(b"\n"), "source encoding")
    ck(max(map(len, data.splitlines())) <= 115 and not data.startswith(b"#!"), "physical line rules")
    for node in ast.walk(ast.parse(data)):
        ck(not isinstance(node, (ast.Div, ast.Assert)), "forbidden AST")
        ck(not isinstance(node, ast.Constant) or type(node.value) is not float, "float literal")
        ck(not isinstance(node, ast.Attribute) or node.attr != "bit" + "_count", "forbidden method")


def mutants():
    data = Path(__file__).read_bytes()
    sourcecheck(data)
    lines = data.decode("ascii").splitlines(keepends=True)
    n = 0
    with tempfile.TemporaryDirectory() as tmp:
        for num, (group, old, new) in enumerate(MUT, 1):
            tag = "  # M%02d\n" % num
            hits = [j for j, row in enumerate(lines) if row.endswith(tag)]
            ck(len(hits) == 1 and lines[hits[0]].count(old) == 1, "unique mutation site %d" % num)
            k = hits[0]
            copy = lines[:]
            copy[k] = copy[k].replace(old, new, 1)
            ck(sum(a != b for a, b in zip(lines, copy)) == 1, "one physical line")
            path = Path(tmp, "mut%02d.py" % num)
            path.write_bytes("".join(copy).encode("ascii"))
            args = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            proc = subprocess.run(args + [str(path), "--probe", group], capture_output=True, timeout=120)
            ck(proc.returncode == 7 and proc.stdout.startswith(b"MATH-FAIL: ") and not proc.stderr,
               "mutation %d survived or had a nonmathematical failure: %r %r" % (num, proc.stdout, proc.stderr))
            n += 1
    return "physical one-line mathematical mutants killed: %d/%d" % (n, len(MUT))


def main():
    if len(sys.argv) == 3 and sys.argv[1] == "--probe":
        print(PROBES[sys.argv[2]]())
        return
    ck(len(sys.argv) == 1, "usage")
    for fn in (gap, combin, small, sliceprobe, dimcheck, weightprobe):
        print(fn(), flush=True)
    c = census()
    print("m=3,q=2 total/no-line/no-plane/neither:", *c, flush=True)
    print(stab(c[-1]), flush=True)
    print(mutants(), flush=True)


if __name__ == "__main__":
    try:
        main()
    except MathError as exc:
        print("MATH-FAIL:", exc)
        sys.exit(7)
