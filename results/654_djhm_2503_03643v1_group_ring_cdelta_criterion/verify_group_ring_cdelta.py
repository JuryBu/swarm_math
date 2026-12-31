import ast
import itertools
import math
import os
import pathlib
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def ck(ok, why):
    if not ok:
        raise ValueError("FAIL: " + why)


class Field:
    def __init__(self, n):
        self.q = n
        self.a = [[(i ^ j) if n == 4 else (i + j) % n for j in range(n)] for i in range(n)]
        self.m = [[self.times(i, j) for j in range(n)] for i in range(n)]
        self.neg = [row.index(0) for row in self.a]
        ck(all(1 in row for row in self.m[1:]), "field inverse")
        self.inv = [0] + [row.index(1) for row in self.m[1:]]

    def times(self, i, j):
        if self.q != 4:
            return i * j % self.q
        v = (i if j & 1 else 0) ^ (i << 1 if j & 2 else 0)
        return v ^ 7 if v & 4 else v

    def axpy(self, x, c, y):
        return [self.a[u][self.m[c][v]] for u, v in zip(x, y)]

    def span(self, rows):
        b = {}
        for row in rows:
            x = list(row)
            for i in sorted(b):
                if x[i]:
                    x = self.axpy(x, self.neg[x[i]], b[i])
            i = next((i for i, v in enumerate(x) if v), None)
            if i is not None:
                b[i] = [self.m[self.inv[x[i]]][v] for v in x]
        return [b[i] for i in sorted(b)]

    def maps(self, x, cols):
        v = [0] * len(cols[0])
        for c, col in zip(x, cols):
            if c:
                v = self.axpy(v, c, col)
        return v


def rot(v, b):
    for _ in range(b % 3):
        v = (0, 2, 3, 1)[v]
    return v


def mulg(n, x, y):
    if n == "D8xC3":
        return mulg("D8", x % 8, y % 8) + 8 * ((x // 8 + y // 8) % 3)
    if n in ("C2", "C3"):
        return (x + y) % int(n[1])
    if n == "A4":
        return (x % 4 ^ rot(y % 4, x // 4)) + 4 * ((x // 4 + y // 4) % 3)
    m = 3 if n == "S3" else 4
    a, b = x % m, x // m
    c, d = y % m, y // m
    twist = 2 * b * d if n == "Q8" else 0
    return (a + (-c if b else c) + twist) % m + m * (b ^ d)


SIZES = {"C2": 2, "C3": 3, "S3": 6, "D8": 8, "Q8": 8, "A4": 12, "D8xC3": 24}


def group(n):
    k = SIZES[n]
    tab = [[mulg(n, x, y) for y in range(k)] for x in range(k)]
    ck(all(0 in row for row in tab), "left inverse")
    inv = [row.index(0) for row in tab]
    ck(all(tab[inv[i]][i] == 0 for i in range(k)), "inverse")
    ck(all(tab[tab[i][j]][l] == tab[i][tab[j][l]] for i, j, l in itertools.product(range(k), repeat=3)),
       "association")
    classes = sorted({tuple(sorted({tab[tab[j][i]][inv[j]] for j in range(k)})) for i in range(k)})
    orders = []
    for i in range(k):
        j = i
        order = 1
        while j:
            j = tab[j][i]
            order += 1
        orders.append(order)
    expected = {"C2": 1, "C3": 0, "S3": 3, "D8": 5, "Q8": 1, "A4": 3, "D8xC3": 5}
    ck(orders.count(2) == expected[n], "involutions")
    return tab, classes


def mm(f, a, b):
    n = math.isqrt(len(a))
    out = [0] * len(a)
    for i, j, h in itertools.product(range(n), repeat=3):
        t = i * n + j
        out[t] = f.a[out[t]][f.m[a[i * n + h]][b[h * n + j]]]
    return out


def power(f, a, e):
    n = math.isqrt(len(a))
    b = [int(i == j) for i in range(n) for j in range(n)]
    for _ in range(e):
        b = mm(f, b, a)
    return b


def cyclic(f, m, x):
    q = f.q
    if (q % 2 == 0 and m == 2) or (q == 3 and m == 3):
        return [(1, [1])]
    if m == 2:
        return [(1, [1]), (1, [1 if not x % 2 else f.neg[1]])]
    if q == 2:
        t = (1, 2, 3)[x % 3]
        return [(1, [1]), (0, [t & 1, t >> 1])]
    return [(1, [1]), (1, [(1, 2, 3)[x % 3]]), (1, [(1, 3, 2)[x % 3]])]


def rep(f, n, x):
    q = f.q
    if n == "D8xC3":
        ck(q == 2, "product domain")
        return cyclic(f, 3, x // 8)
    if n in ("C2", "C3"):
        return cyclic(f, int(n[1]), x)
    if n == "A4":
        v, b = x % 4, x // 4
        if q != 3:
            return cyclic(f, 3, b)
        vmat = [0] * 9
        for col in range(3):
            row = (col + b) % 3
            vmat[3 * row + col] = f.neg[1] if rot(v, -row) & 1 else 1
        return [(1, [1]), (3, vmat)]
    m = 3 if n == "S3" else 4
    a, b = x % m, x // m
    if n == "S3":
        if q == 3:
            return cyclic(f, 2, b)
        r = [0, 1, 1, 1]
        s = [0, 1, 1, 0]
        return [(1, [1]), (2, mm(f, power(f, r, a), power(f, s, b)))]
    if q != 3:
        return [(1, [1])]
    r = [0, f.neg[1], 1, 0]
    s = [1, 0, 0, f.neg[1]] if n == "D8" else [1, 1, 1, f.neg[1]]
    chars = [(1, [f.neg[1] if (a * u + b * v) % 2 else 1]) for u, v in itertools.product(range(2), repeat=2)]
    return chars + [(2, mm(f, power(f, r, a), power(f, s, b)))]


def conv(f, tab, a, b):
    v = [0] * len(tab)
    for i, c in enumerate(a):
        if c:
            for j, d in enumerate(b):
                h = tab[i][j]
                v[h] = f.a[v[h]][f.m[c][d]]
    return v


def product_block(f, kind, a, b):
    if kind:
        return mm(f, a, b)
    t = Field(4).m[a[0] + 2 * a[1]][b[0] + 2 * b[1]]
    return [t % 2, t // 2]


def gl(q, n):
    return math.prod(q ** n - q ** i for i in range(n))


class Fiber:
    def __init__(self, q, n, tab, classes):
        self.f = f = Field(q)
        N = len(tab)
        parts = [rep(f, n, i) for i in range(N)]
        self.kinds = [a for a, _ in parts[0]]
        for i, j in itertools.product(range(N), repeat=2):
            expect = [product_block(f, t, a, b) for (t, a), (_, b) in zip(parts[i], parts[j])]
            ck(expect == [v for _, v in parts[tab[i][j]]], "representation")
        self.cols = cols = [sum((v for _, v in part), []) for part in parts]
        d = len(cols[0])
        ext = [row + [int(i == j) for j in range(N)] for i, row in enumerate(cols)]
        kernel = [x[d:] for x in f.span(ext) if not any(x[:d])]
        ck(len(kernel) + d == N, "surjectivity")
        self.rad = q ** len(kernel)
        K = kernel
        for _ in range(N):
            if not K:
                break
            K = f.span(conv(f, tab, a, b) for a in K for b in kernel)
        ck(not K, "kernel nilpotent")
        self.Z = f.span(f.maps([int(i in c) for i in range(N)], cols) for c in classes)
        self.sum_count = self.rad * q ** len(self.Z)
        self.unit_count = self.rad * math.prod(gl(q, t) if t else q * q - 1 for t in self.kinds)

    def flags(self, x):
        f = self.f
        y = f.maps(x, self.cols)
        j = 0
        unit = True
        for t in self.kinds:
            if t:
                mat = [y[j + i * t:j + (i + 1) * t] for i in range(t)]
                unit = unit and len(f.span(mat)) == t
                j += t * t
            else:
                unit = unit and any(y[j:j + 2])
                j += 2
        return unit, not any(y), len(f.span(self.Z + [y])) == len(self.Z)


COEFF = {"F2": (2, (2,)), "F3": (3, (3,)), "F4": (4, (4,)), "Z4": (4, (2,)),
         "Z6": (6, (2, 3)), "Dual2": (4, (2,))}


def coeff(name):
    n = COEFF[name][0]
    if name == "F4":
        f = Field(4)
        return f.a, f.m
    if name == "Dual2":
        return [[i ^ j for j in range(4)] for i in range(4)], [
            [(i & j & 1) ^ ((i & 1) * (j & 2)) ^ ((j & 1) * (i & 2)) for j in range(4)] for i in range(4)]
    return [[(i + j) % n for j in range(n)] for i in range(n)], [[i * j % n for j in range(n)] for i in range(n)]


def direct(name, tab, classes, fibers):
    size = COEFF[name][0]
    N = len(tab)
    a, m = coeff(name)
    vecs = list(itertools.product(range(size), repeat=N))
    one = (1,) + (0,) * (N - 1)

    def plus(x, y):
        return tuple(a[c][d] for c, d in zip(x, y))

    def prod(x, y):
        out = [0] * N
        for i, c in enumerate(x):
            if c:
                for j, d in enumerate(y):
                    h = tab[i][j]
                    out[h] = a[out[h]][m[c][d]]
        return tuple(out)

    def regular_unit(x):
        # Independent exhaustive inverse criterion using determinant modulo the residue fields.
        for fbr in fibers:
            f = fbr.f
            reg = [[0] * N for _ in range(N)]
            for i, j in itertools.product(range(N), repeat=2):
                reg[j][tab[i][j]] = x[i] % f.q
            if len(f.span(reg)) < N:
                return False
        return True

    units = {x for x in vecs if regular_unit(x)}
    center = {x for x in vecs if all(len({x[i] for i in c}) == 1 for c in classes)}
    delta = {x for x in vecs if all(plus(x, u) in units for u in units)}
    radical = {x for x in delta if all(plus(one, prod(y, x)) in units for y in vecs)}
    sums = {plus(z, x) for z in center for x in delta}
    for x in vecs:
        flags = [fb.flags([i % fb.f.q for i in x]) for fb in fibers]
        expected = tuple(all(a) for a in zip(*flags))
        ck(expected == (x in units, x in radical, x in sums) and (x in radical) == (x in delta), "element")
    return len(vecs)


def regular(name, g, tables, fibers):
    tab, classes = tables[g]
    n, qs = COEFF[name]
    fs = [fibers[q, g] for q in qs]
    N = len(tab)
    multiplicity = (n // math.prod(qs)) ** N
    j = multiplicity * math.prod(f.rad for f in fs)
    u = multiplicity * math.prod(f.unit_count for f in fs)
    s = multiplicity * math.prod(f.sum_count for f in fs)
    z = n ** len(classes)
    return (n ** N, z, u, j, j, s), fs



def iprod(tab, a, b):
    z = [0] * len(tab)
    for i, c in enumerate(a):
        for j, d in enumerate(b):
            z[tab[i][j]] += c * d
    return z


def det(mat):
    x = [r[:] for r in mat]
    n = len(x)
    old, sign = 1, 1
    for i in range(n - 1):
        if not x[i][i]:
            h = next((j for j in range(i + 1, n) if x[j][i]), None)
            if h is None:
                return 0
            x[i], x[h] = x[h], x[i]
            sign = -sign
        p = x[i][i]
        for j in range(i + 1, n):
            for k in range(i + 1, n):
                x[j][k] = (p * x[j][k] - x[j][i] * x[i][k]) // old
        old = p
    return sign * x[-1][-1]


def ipdet(tab, x):
    a = [[0] * len(x) for _ in x]
    for i, j in itertools.product(range(len(x)), repeat=2):
        a[tab[i][j]][j] = x[i]
    return det(a)


def la(a, b):
    c = set()
    for i in a:
        for j in b:
            c.symmetric_difference_update([i + j])
    return frozenset(c)


def star(a):
    return frozenset(-j for j in a)


def skew(x, y):
    a, b = x
    c, d = y
    return la(a, c) ^ la(b, star(d)), la(a, d) ^ la(b, star(c))


def norm(x):
    return la(x[0], star(x[0])) ^ la(x[1], star(x[1]))


def boundaries(tabs):
    for n in ("D8", "Q8"):
        tab, _ = tabs[n]
        one = [1] + [0] * 7
        r = [0, 1] + [0] * 6
        s = [0] * 4 + [1] + [0] * 3
        b = iprod(tab, iprod(tab, [u - v for u, v in zip(one, s)], r), [u + v for u, v in zip(one, s)])
        if n == "D8":
            ck(any(b) and not any(iprod(tab, b, b)), "integral bicyclic")
            ck(ipdet(tab, [c + 17 * d for c, d in zip(one, b)]) == 1, "integral unit")
        else:
            for c in itertools.product(range(-2, 3), repeat=4):
                chars = [sum(v * (-1) ** ((j & 1) * i + (j >> 1) * h) for j, v in enumerate(c))
                         for i, h in itertools.product(range(2), repeat=2)]
                ck(sum(x * x for x in chars) == 4 * sum(x * x for x in c), "Fourier")
            for i in range(8):
                ck(abs(ipdet(tab, [int(j == i) for j in range(8)])) == 1, "quaternion units")
    tab, _ = tabs["D8"]
    # Binary polynomial coefficients as a finite map degree -> binary group vectors.
    binary = Field(2)
    e = [1] + [0] * 7
    x = {1: [1, 1, 0, 0, 0, 0, 0, 0], 3: [1, 0, 0, 0, 1, 0, 0, 0]}
    z = {0: e}
    for _ in range(8):
        p = {}
        for i, a in x.items():
            for j, b in z.items():
                p[i + j] = binary.axpy(p.get(i + j, [0] * 8), 1, conv(binary, tab, a, b))
        z = {k: v for k, v in p.items() if any(v)}
    ck(not z, "polynomial augmentation")
    masks = [frozenset(i - 1 for i in range(3) if mask & (1 << i)) for mask in range(8)]
    words = list(itertools.product(masks, repeat=2))
    one = frozenset([0])
    for x, y in itertools.product(words, repeat=2):
        ck(norm(skew(x, y)) == la(norm(x), norm(y)), "Laurent norm")
    for x in words:
        ck(skew(x, (star(x[0]), x[1])) == (norm(x), frozenset()), "adjugate")
    ck(all(star(norm(x)) == norm(x) for x in words), "fixed determinant")
    print("integral, polynomial and infinite dihedral identities: passed")



def conditions(q, tab, classes, fbr):
    n = len(tab)
    p = 2 if q == 4 else q
    inv = [r.index(0) for r in tab]
    comms = {tab[tab[i][j]][inv[tab[j][i]]] for i in range(n) for j in range(n)}
    K = set([0])
    while True:
        nxt = K | {tab[i][j] for i in K for j in comms}
        if nxt == K:
            break
        K = nxt
    killed = set()
    for i in range(n):
        x = i
        for _ in range(n):
            y = 0
            for __ in range(p):
                y = tab[y][x]
            x = y
        if x in K:
            killed.add(i)
    admissible = {tab[c[0]][j] for c in classes if len(c) % p for j in killed}
    return max(fbr.kinds) <= 1, len(admissible) == n


def suite():
    tabs = {g: group(g) for g in SIZES}
    fibers = {(q, g): Fiber(q, g, *tabs[g]) for q in (2, 3, 4) for g in SIZES if g != "D8xC3" or q == 2}
    boundaries(tabs)
    for (q, g), fb in fibers.items():
        tab, cc = tabs[g]
        u = [1] + [0] * (len(tab) - 1)
        b = [0, 1] + [0] * (len(tab) - 2)
        ck(conv(fb.f, tab, u, b) == b, "convolution identity")
        k, l = conditions(q, tab, cc, fb)
        ck((k and l) == (fb.sum_count == q ** len(tab)), "two independent obstructions")
        if q == 3 and g == "S3":
            ck(k and not l, "lifting obstruction")
        if q == 2 and g == "S3":
            ck(l and not k, "simple section obstruction")
    total = 0
    print("base group order center units J Delta center_plus_Delta")
    for name in COEFF:
        for g in SIZES:
            if g == "D8xC3" and name != "F2":
                continue
            counts, fs = regular(name, g, tabs, fibers)
            print(name, g, *counts)
            q = COEFF[name][1]
            expected = g in ("C2", "C3", "D8xC3") or g in ("D8", "Q8") and 3 not in q
            ck((counts[-1] == counts[0]) == expected, "classification")
            if counts[0] <= 729:
                total += direct(name, *tabs[g], fs)
    ck(regular("F2", "C3", tabs, fibers)[0] == (8, 8, 3, 1, 1, 8), "binary cyclic 3")
    ck(regular("F2", "S3", tabs, fibers)[0] == (64, 8, 12, 2, 2, 8), "binary symmetric")
    ck(regular("F3", "S3", tabs, fibers)[0] == (729, 27, 324, 81, 81, 243), "ternary symmetric")
    m_rows = dict(member_rows("F3", "C2"))
    ck(len(m_rows) == 9 and m_rows.get("02") == (1, 1, 0, 0, 1), "members F3 C2 unit 2g")
    ck(m_rows.get("11") == (1, 0, 0, 0, 1) and m_rows.get("00") == (1, 0, 1, 1, 1), "members F3 C2")
    print("direct element comparisons:", total)


def validate_members_args(name, g):
    if name not in COEFF or g not in SIZES or (g == "D8xC3" and name != "F2"):
        raise SystemExit("usage: verifier.py [--mutate | --members BASE GROUP]")


def member_rows(name, g):
    validate_members_args(name, g)
    tab, classes = group(g)
    size, qs = COEFF[name]
    fs = [Fiber(q, g, tab, classes) for q in qs]
    for x in itertools.product(range(size), repeat=len(tab)):
        u, j, s = (all(a) for a in zip(*(f.flags([i % f.f.q for i in x]) for f in fs)))
        z = all(len({x[i] for i in c}) == 1 for c in classes)
        yield "".join(map(str, x)), tuple(int(v) for v in (z, u, j, j, s))


def members(name, g):
    # Stream exact member masks, even for grids too large to materialize.
    for tag, flags in member_rows(name, g):
        print(tag, *flags)

def changes():
    return [
        ("v ^ 7 if", "v ^ 6 if"),
        ("(0, 2, 3, 1)[v]", "(0, 2, 1, 3)[v]"),
        ("2 * b * d if", "0 * b * d if"),
        ("(-c if b else c)", "(c if b else c)"),
        ("(b ^ d)", "(b | d)"),
        ("(x + y) % int", "(x - y) % int"),
        ("(1, 2, 3)[x % 3]", "(1, 3, 3)[x % 3]"),
        ("(1, 3, 2)[x % 3]", "(1, 2, 3)[x % 3]"),
        ("row = (col + b) % 3", "row = (col - b) % 3"),
        ("rot(v, -row) & 1", "rot(v, -row) & 0"),
        ("r = [0, 1, 1, 1]", "r = [1, 1, 1, 1]"),
        ("s = [0, 1, 1, 0]", "s = [1, 0, 0, 1]"),
        ("else [1, 1, 1, f.neg[1]]", "else [1, 0, 0, f.neg[1]]"),
        ("(a * u + b * v) % 2", "(a * u + v) % 2"),
        ("q ** n - q ** i", "q ** n + q ** i"),
        ("self.rad = q ** len(kernel)", "self.rad = q ** (1 + len(kernel))"),
        ("q ** len(self.Z)", "q ** 0"),
        ("q * q - 1 for t", "q * q + 1 for t"),
        ("m[c][d]]", "m[c][c]]"),
        ("int(i in c) for i", "int(i == c[0]) for i"),
        ("n // math.prod(qs)", "n // max(qs)"),
        ("mulg(\"D8\", x % 8, y % 8)", "mulg(\"Q8\", x % 8, y % 8)"),
        ("i % f.f.q for i in x", "i % 2 for i in x"),
    ]


def mutate():
    raw = pathlib.Path(__file__).read_bytes()
    ck(raw.isascii() and b"\r" not in raw, "encoding")
    src = raw.decode("ascii")
    ck(max(len(line) for line in src.splitlines()) <= 115, "line width")
    nodes = list(ast.walk(ast.parse(src)))
    ck(not any(isinstance(o, (ast.Div, ast.Assert)) for o in nodes), "forbidden syntax")
    has_f = any(isinstance(o, ast.Constant) and type(o.value).__name__ == "float" for o in nodes)
    ck(not has_f, "float literal")
    top, sep, tail = src.partition("def changes():")
    ck(sep != "", "partition")
    opts = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
    cmd = [sys.executable] + opts
    base = subprocess.run(cmd + [__file__], stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=True)
    ck(not base.stderr, "baseline stderr")
    kills = 0
    with tempfile.TemporaryDirectory() as temp:
        fn = pathlib.Path(temp).joinpath("mutant.py")
        for i, (a, b) in enumerate(changes()):
            ck(a in top, "site %d" % i)
            # Only one physical site, even when the expression occurs in multiple constructors.
            fn.write_bytes((top.replace(a, b, 1) + sep + tail).encode("ascii"))
            r = subprocess.run(cmd + [str(fn)], stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=90)
            ok = r.returncode != 0 and b"ValueError: FAIL:" in r.stderr and b"SyntaxError" not in r.stderr
            ck(ok, "survivor %d" % i)
            kills += 1
    print("physical mutants:", kills, "killed:", kills, "survivors: 0")


def main():
    if sys.argv[1:] == ["--mutate"]:
        mutate()
    elif len(sys.argv) == 4 and sys.argv[1] == "--members":
        members(sys.argv[2], sys.argv[3])
    elif len(sys.argv) == 1:
        suite()
    else:
        raise SystemExit("usage: verifier.py [--mutate | --members BASE GROUP]")


if __name__ == "__main__":
    main()
