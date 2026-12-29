"""Independent finite tables and linear identities for a skew brace construction."""
import ast
import math
import operator
import subprocess
import sys
import tempfile
from collections import deque
from functools import reduce
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Mismatch(Exception):
    pass


def ck(value, name):
    if not value:
        raise Mismatch(name)


def xor(xs):
    return reduce(operator.xor, xs, 0)


def columns(cols, x):
    ans = 0
    while x:
        bit = x & -x
        ans ^= cols[bit.bit_length() - 1]
        x -= bit
    return ans


class Family:
    def __init__(self, m):
        self.m = m
        self.n = 1 << (m + 1)
        self.h = 1 << (max(2, m) - 1).bit_length()
        self.q = 2 * self.h
        self.mask = self.n - 1
        self.basis = tuple(1 << i for i in range(m + 1))
        self.ap = [self.basis]
        self.fp = [tuple(0 for e in self.basis)]
        self.u = [0]
        for i in range(self.q):
            p = self.ap[-1]
            self.fp.append(tuple(x ^ y for x, y in zip(self.fp[-1], p)))
            self.ap.append(tuple(x ^ self.j(x) for x in p))
            self.u.append(self.u[-1] ^ (p[0] if i & 1 else 0))

    def d(self, x):
        return (x << 1) & self.mask

    def j(self, x):
        return (x << 1) & ((1 << self.m) - 1)

    def c(self, x):
        s = x ^ self.j(x)
        z = 0
        for k in range(self.m + 1):
            z ^= s
            s = self.d(s)
        return z

    def add(self, a, b):
        i, v = divmod(a, self.n)
        j, w = divmod(b, self.n)
        return (i + j) % self.q * self.n + (v ^ columns(self.ap[i], w))

    def shear(self, a, w):
        i, v = divmod(a, self.n)
        return i * self.n + (v ^ columns(self.fp[i], w))

    def hol(self, x, y):
        a, u = x
        b, v = y
        return self.add(a, self.shear(b, u)), u ^ v


def linear(m):
    f = Family(m)
    b = f.basis
    n, q = f.n, f.q
    ck(n == 2 ** (m + 1), "dimension")
    ck(f.h >= max(2, m) and f.h & (f.h - 1) == 0 and f.h < 2 * max(2, m), "minimal h")
    ck(q == 2 * f.h, "period")
    for k, e in enumerate(b):
        d = b[k + 1] if k < m else 0
        j = b[k + 1] if k < m - 1 else 0
        ck(f.d(e) == d, "D columns")
        ck(f.j(e) == j, "J columns")
        ck(f.d(f.j(e)) == f.d(f.d(e)), "DJ")
        c = f.c(e)
        ck(c ^ f.d(c) == e ^ j and f.d(c) == d, "intertwiner")
        ck(f.hol((n, 1), (e, d)) == f.hol((c, f.d(c)), (n, 1)), "hol conjugation")
    ck(f.ap[f.h] == b and f.ap[q] == b, "A period")
    ck(not any(f.fp[q]) and f.u[q] == 0, "full turn")
    # Independent closed form: Pascal coefficients mod two, not step recurrence.
    allk = range(m + 1)
    for i in range(q + 1):
        for k in allk:
            stops = range(max(1, m - k))
            ap = xor(1 << (k + r) for r in stops if r <= i and math.comb(i, r) % 2)
            fp = xor(1 << (k + r) for r in stops if r < i and math.comb(i, r + 1) % 2)
            ck(f.ap[i][k] == ap, "Pascal power")
            ck(f.fp[i][k] == fp, "Pascal prefix")
        ck(f.u[i] == xor(f.ap[z][0] for z in range(1, i, 2)), "odd sum")
        if i < q:
            ck(f.hol((f.u[i] + i*n, i % 2), (n, 1)) == (f.u[i+1] + ((i+1) % q)*n, (i+1) % 2),
               "power pair")
    # Check affine cocycles via doubling/power-of-two jumps, plus explicit periodic endpoint.
    for i in range(q):
        for j in [1 << k for k in range(q.bit_length())]:
            ij = (i + j) % q
            for k in allk:
                val = f.fp[i][k] ^ columns(f.ap[i], f.fp[j][k])
                ck(f.fp[ij][k] == val, "prefix cocycle")
    # A second circle law in normal coordinates: (i,n)(j,z)=(i+j,C^(-j)n+z).
    # For each i,j compare both affine maps on the offset and ALL independent
    # n,z columns. This establishes equality on the entire product V x V.
    ci = [b]
    for j in range(q):
        ci.append(tuple(columns(f.ap[q-1], x ^ f.d(x)) for x in ci[-1]))
    ck(ci[q] == b and all(f.c(x) == y for x, y in zip(ci[1], b)), "C inverse order")
    for j in range(q):
        cp = ci[j]
        ck(all(f.d(x) == f.d(y) for x, y in zip(cp, b)), "lambda normal law")
        left = tuple(x ^ columns(f.fp[j], f.d(x)) for x in b)
        for i in range(q):
            z = (i + j) % q
            off = f.u[j] ^ (f.fp[j][0] if i % 2 else 0)
            ck(f.u[i] ^ columns(f.ap[i], off) == f.u[z], "circle affine offset")
            for k in allk:
                ck(columns(f.ap[i], left[k]) == columns(f.ap[z], cp[k]), "circle n column")
                ck(columns(f.ap[i], f.ap[j][k]) == f.ap[z][k], "circle z column")
    ds, js = set(b), set(b)
    for depth in range(m + 2):
        td = set(b[depth:])
        tj = set(b[depth:m]) if depth else set(b)
        ck(ds == td, "right layers")
        ck(js == tj, "central layers")
        for p in f.fp:
            ck(all(columns(p, x) % (1 << depth) == 0 for x in ds), "tail stability")
        ds = {f.d(x) for x in ds} - {0}
        js = {f.j(x) for x in js} - {0}
    return f


def closure(identity, gens, mul, limit=None):
    new = deque([identity])
    done = {identity}
    g = set(gens) - {identity}
    while new:
        a = new.popleft()
        for b in g:
            c = mul(a, b)
            if c not in done:
                done.add(c)
                if limit is not None and len(done) > limit:
                    return None
                new.append(c)
    return frozenset(done)


def tables(m):
    f = Family(m)
    n = f.n
    t = n
    q = f.q
    gens = [(t, 1)] + [(e, f.d(e)) for e in f.basis]
    orbit = closure((0, 0), gens, f.hol, n*q)
    ck(orbit is not None and len(orbit) == n*q, "hol subgroup size")
    above = dict(orbit)
    ck(len(above) == n*q, "regular projection")
    whole = range(n*q)
    plus = [[f.add(a, b) for b in whole] for a in whole]
    circ = [[f.add(a, f.shear(b, above[a])) for b in whole] for a in whole]
    for a in whole:
        i, v = divmod(a, n)
        nn = columns(f.ap[(-i) % q], v ^ f.u[i])
        ck(above[a] == (i % 2) ^ f.d(nn), "normal form lambda")
    return plus, circ


def groups(p, circle):
    g = range(len(p))
    for a in g:
        ck(len(p[a]) == len(g) and set(p[a]) == set(g), "closure Latin")
        ck(p[a][0] == a and p[0][a] == a, "group identity")
    iv = [p[a].index(0) for a in g]
    ck(all(p[iv[a]][a] == 0 for a in g), "group inverse")
    for a in g:
        row = p[a]
        for b in g:
            ab, br = p[row[b]], p[b]
            if not all(ab[c] == row[br[c]] for c in g):
                raise Mismatch("associative " + circle)
    return iv


def audit(p, o):
    size = len(p)
    g = range(size)
    iv = groups(p, "additive")
    groups(o, "circle")
    la = [[p[iv[a]][o[a][b]] for b in g] for a in g]
    star = [[p[la[a][b]][iv[b]] for b in g] for a in g]
    com = [[p[p[p[a][b]][iv[a]]][iv[b]] for b in g] for a in g]
    for a in g:
        for b in g:
            lhs, br = o[a], p[b]
            rhs, ar = p[p[o[a][b]][iv[a]]], o[a]
            if not all(lhs[br[c]] == rhs[ar[c]] for c in g):
                raise Mismatch("left brace law")
    def product(tab, s, t):
        return closure(0, {tab[a][b] for a in s for b in t}, lambda a, b: p[a][b])
    gset = frozenset(g)
    sq = product(star, g, g)
    l3 = product(star, g, sq)
    ck(l3 == {0}, "left third")
    ck(all(p[a][b] == p[b][a] == o[a][b] for a in sq for b in sq), "abelian square")
    ck(all(la[a][b] == b for b in sq for a in g), "fixed square")
    images = set(map(tuple, la))
    ck(all(all(a[b[i]] == b[a[i]] for i in g) for a in images for b in images), "commuting images")
    r, gamma = [gset, sq], [gset]
    for layers, tab, first in [(r, star, False), (gamma, com, True)]:
        while len(layers[-1]) > 1:
            z = product(tab, g if first else layers[-1], layers[-1] if first else g)
            layers.append(z)
            if layers[-2] == z:
                break
    return tuple(map(len, r)), tuple(map(len, gamma)), sq, star, la


def finite(m):
    p, o = tables(m)
    size = (16, 32, 128)[m-1]
    ck(len(p) == size, "full table order")
    r, c, sq, star, la = audit(p, o)
    n = 2 ** (m + 1)
    ck(sq == set(range(n)), "entire V")
    ck(r == (size,) + tuple(1 << j for j in range(m + 1, -1, -1)), "exact right class")
    ck(c == (size,) + tuple(1 << j for j in range(m - 1, -1, -1)), "exact additive class")
    ck(star[n][n] == 1, "star generator")
    for a in sq:
        ck(star[a][n] == (a*2) % n, "star shift")
        for b in range(size):
            f = la[a][b]
            ck(p[star[a][b]][b] == f, "star right convention")
    return size, r, c


def abelian_anchor():
    # Independent of the shift family: transport the order-eight published cocycle.
    seq = (0, 5, 4, 1, 2, 7, 6, 3)
    g = range(8)
    def pair(a, b, flip):
        j, i = divmod(a, 4)
        l, k = divmod(b, 4)
        return 4 * (j ^ l) + (i + (-k if flip and j else k)) % 4
    p = [[pair(a, b, False) for b in g] for a in g]
    o = [[seq[pair(seq.index(a), seq.index(b), True)] for b in g] for a in g]
    r, c, sq, star, la = audit(p, o)
    ck(sq == {0, 2, 4, 6} and r == (8, 4, 2, 1) and c == (8, 1), "order-eight series")
    ck({star[a][b] for a in sq for b in g} == {0, 4}, "order-eight penultimate")
    ck(la[5][1] == 7 and la[2][1] == 5 and la[5][4] == la[2][4] == 4, "order-eight action")


def sym():
    # S3 labels r+3s mean sigma^r tau^s. C6 coordinates are transported, not shears.
    seq = (0, 5, 2, 3, 1, 4)
    g = range(6)
    def mul(a, b):
        s, r = divmod(a, 3)
        t, w = divmod(b, 3)
        return 3 * (s ^ t) + (r + (-w if s else w)) % 3
    p = [[mul(a, b) for b in g] for a in g]
    o = [[seq[(seq.index(a) + seq.index(b)) % 6] for b in g] for a in g]
    r, c, sq, star, la = audit(p, o)
    ck(sq == {0, 1, 2} and r == c == (6, 3, 3), "S3 boundary stable layers")
    ck(la[5][3] == 4 and star[5][3] == 1, "published action")
    iv = [p[a].index(0) for a in g]
    ck(p[iv[3]][la[5][3]] == 2, "reverse star differs")
    # Enumerate all regular subgroups of Hol(S3). Inner conjugators exhaust Aut(S3):
    # conjugates permute three involutions faithfully, and the center is trivial.
    el = [(a, k) for a in g for k in g]
    def hol(x, y):
        a, k = x
        b, h = y
        return p[a][p[p[k][b]][iv[k]]], p[k][h]
    base = frozenset({(0, 0)})
    seen, more, regular = {base}, [base], []
    while more:
        h = more.pop()
        if len(h) == 6:
            if len(dict(h)) == 6:
                regular.append(h)
            continue
        for a in el:
            if a not in h:
                group = closure((0, 0), h | {a}, hol, 6)
                if group and 6 % len(group) == 0 and group not in seen:
                    more.append(group)
                    seen.add(group)
    fitting = 0
    for h in regular:
        d = dict(h)
        s = [[p[p[d[a]][b]][iv[d[a]]] for b in g] for a in g]
        st = [[p[s[a][b]][iv[b]] for b in g] for a in g]
        nn = closure(0, {x for row in st for x in row}, mul)
        if all(st[a][b] == 0 for a in g for b in nn):
            fitting += 1
            ck(all(mul(x, y) == mul(y, x) for x in nn for y in nn), "all S3 squares")
            ck(all(s[a][s[b][i]] == s[b][s[a][i]] for i in g for a in g for b in g), "all S3 images")
    ck(fitting > 1 and fitting < len(regular), "S3 enumeration nonvacuous")
    return len(regular), fitting


# Physical source mutants: change one mathematical implementation line; do not edit the tests.
# Delimit this list so replacement searches only the source of the audited routines above it.
MUTANTS = [
    ("self.n = 1 << (m + 1)", "self.n = 1 << m", "L"),
    ("max(2, m) - 1", "max(2, m) + 1", "L"),
    ("self.q = 2 * self.h", "self.q = 3 * self.h", "L"),
    ("self.mask = self.n - 1", "self.mask = (self.n - 1) >> 1", "L"),
    ("self.basis = tuple(1 << i", "self.basis = tuple(1 << (i+1)", "L"),
    ("self.fp = [tuple(0", "self.fp = [tuple(1", "L"),
    ("self.u = [0]", "self.u = [1]", "L"),
    ("self.fp[-1], p", "self.fp[-1], self.basis", "L"),
    ("x ^ self.j(x) for x in p", "x ^ self.d(x) for x in p", "L"),
    ("p[0] if i & 1", "p[0] if not i & 1", "L"),
    ("(x << 1) & self.mask", "(x >> 1) & self.mask", "L"),
    ("(1 << self.m) - 1", "(1 << (self.m-1)) - 1", "L"),
    ("s = x ^ self.j(x)", "s = x", "L"),
    ("range(self.m + 1):", "range(self.m):", "L"),
    ("z ^= s", "z = s", "L"),
    ("s = self.d(s)", "s = self.j(s)", "L"),
    ("(i + j) % self.q", "(i - j) % self.q", "L"),
    ("columns(self.ap[i], w)", "columns(self.ap[j], w)", "L"),
    ("columns(self.fp[i], w)", "columns(self.fp[0], w)", "L"),
    ("(v ^ columns(self.fp", "(0 ^ columns(self.fp", "L"),
    ("self.shear(b, u)", "self.shear(b, v)", "L"),
    ("u ^ v", "u | v", "L"),
    ("gens = [(t, 1)]", "gens = [(t, 0)]", "F"),
    ("(e, f.d(e)) for e in f.basis", "(e, 0) for e in f.basis", "F"),
    ("f.shear(b, above[a])", "f.shear(b, above[b])", "F"),
    ("p[la[a][b]][iv[b]]", "p[iv[b]][la[a][b]]", "S"),
    ("p[p[p[a][b]][iv[a]]][iv[b]]", "p[p[a][b]][iv[b]]", "S"),
    ("(0, 5, 2, 3, 1, 4)", "(0, 4, 2, 3, 1, 5)", "S"),
    ("(-w if s else w)", "(w if s else w)", "S"),
    ("seq.index(a) + seq.index(b)", "seq.index(a) - seq.index(b)", "S"),
    ("lambda a, b: p[a][b]", "lambda a, b: p[a][0]", "S"),
]


def syntax(data):
    ck(data.isascii() and b"\r" not in data and data.endswith(b"\n"), "ASCII LF")
    ck(max(map(len, data.splitlines())) <= 115 and not data.startswith(b"#!"), "layout")
    tree = ast.parse(data)
    ck(not any(isinstance(x, (ast.Assert, ast.Div)) for x in ast.walk(tree)), "prohibited operation")
    ck(not any(isinstance(x, ast.Constant) and isinstance(x.value, float) for x in ast.walk(tree)), "float")


def modes():
    return (int(sys.flags.dont_write_bytecode), int(sys.flags.no_site), sys.flags.optimize)


def mutate():
    src = Path(__file__).read_text(encoding="ascii")
    head, tail = src.split("# Physical source mutants:", 1)
    flags = (["-B"] if sys.flags.dont_write_bytecode else []) + (["-S"] if sys.flags.no_site else [])
    flags += ["-O"] * sys.flags.optimize
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp, "changed.py")
        for i, (good, bad, target) in enumerate(MUTANTS, 1):
            ck(head.count(good) == 1, "ambiguous mutation " + str(i))
            edited = head.replace(good, bad) + "# Physical source mutants:" + tail
            ck(sum(a != b for a, b in zip(edited.splitlines(), src.splitlines())) == 1, "line delta")
            compile(edited, str(path), "exec")
            path.write_bytes(edited.encode("ascii"))
            run = subprocess.run([sys.executable] + flags + [str(path), "--child", target], capture_output=True)
            prefix = ("mode=%d,%d,%d math=" % modes()).encode("ascii")
            ck(run.returncode == 37 and not run.stderr and run.stdout.startswith(prefix), "survivor " + str(i))
            print("M%02d:" % i, run.stdout[len(prefix):].decode("ascii").strip())


def main():
    if len(sys.argv) == 3 and sys.argv[1] == "--child":
        try:
            {"L": lambda: linear(3), "F": lambda: finite(2), "S": sym}[sys.argv[2]]()
        except Mismatch as problem:
            print("mode=%d,%d,%d math=%s" % (*modes(), problem))
            return 37
        return 0
    syntax(Path(__file__).read_bytes())
    for m in range(1, 26):
        linear(m)
    print("Linear basis/cocycle certificates: m=1..25")
    for m in (1, 2, 3):
        size, r, c = finite(m)
        print("m=%d size=%d triples=%d R=%s gamma=%s r=1" % (m, size, size**3, r, c))
    abelian_anchor()
    print("Example 7: order=8; right sizes=(8,4,2,1); additive class=1")
    print("S3 Example 6: R2=R3=C3; gamma2=gamma3=C3; regular groups=%d, B^3=1 cases=%d" % sym())
    if sys.argv[1:] == ["--mutate"]:
        mutate()
        print("Physical one-line mathematical mutations rejected:", len(MUTANTS))
    else:
        ck(not sys.argv[1:], "usage")
    return 0


if __name__ == "__main__":
    sys.exit(main())
