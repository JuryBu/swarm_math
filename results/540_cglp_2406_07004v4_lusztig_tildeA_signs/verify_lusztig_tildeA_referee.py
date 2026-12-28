"""Finite exact audit; see the report for the separate uniform proof. No external packages or inputs."""
import ast
import itertools
import math
import os
import subprocess
import sys
import tempfile
from collections import defaultdict, deque
from functools import lru_cache
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def ck(x, tag):
    if not x:
        raise ArithmeticError(tag)


def norm(c):
    return tuple(z - c[-1] for z in c)


def unit(n):
    return (0,) * n, tuple(range(n))


def invperm(p):
    return tuple(p.index(i) for i in range(len(p)))


def mul(x, y):
    c, p = x
    d, k = y
    ip = invperm(p)
    t = norm([a + d[i] for a, i in zip(c, ip)])
    return t, tuple(p[i] for i in k)


def inv(x):
    c, p = x
    return norm([-c[i] for i in p]), invperm(p)


@lru_cache(None)
def generators(n):
    c, p = unit(n)
    out = []
    for s in range(n):
        i, j = (s - 1, s) if s else (0, n - 1)
        k, d = list(p), list(c)
        k[i], k[j] = k[j], k[i]
        if s == 0:
            d[0], d[-1] = 1, -1
        out.append((norm(d), tuple(k)))
    omega = (norm([1] + [0] * (n - 1)), p[1:] + p[:1])
    return tuple(out), omega


@lru_cache(None)
def interior(x):
    c, k = x
    return tuple(len(k) * a - i for a, i in zip(c, invperm(k)))


@lru_cache(None)
def length(x):
    v = interior(x)
    return sum(abs((a - b) // len(v)) for i, a in enumerate(v) for b in v[i + 1:])


@lru_cache(None)
def reduced(x):
    y = x
    n = len(x[1])
    gens, omega = generators(n)
    word = []
    while length(y):
        for s, g in enumerate(gens):
            z = mul(g, y)
            if length(z) == length(y) - 1:
                word.append(s)
                y = z
                break
        else:
            raise ArithmeticError("no length descent")
    z = unit(n)
    for power in range(n):
        if y == z:
            return tuple(word), power
        z = mul(z, omega)
    raise ArithmeticError("invalid length zero")


class Model:
    def __init__(self, lam):
        self.lam = lam
        n = self.n = sum(lam)
        self.one = unit(n)
        self.g, self.omega = generators(n)
        self.rows = tuple(tuple(range(sum(lam[:i]), sum(lam[:i + 1]))) for i in range(len(lam)))
        self.pairs = tuple(ij for row in self.rows for ij in itertools.combinations(row, 2))
        self.row = tuple(i for i, z in enumerate(lam) for j in range(z))
        self.basis = [k for k in itertools.permutations(range(n)) if self.direction(k) == k]
        self.zero = (0,) * len(lam)
        cols = [tuple(row[j] for row in self.rows if j < len(row)) for j in range(lam[0])]
        self.u = sum(cols, ())
        self.J = tuple(sum(map(len, cols[:j])) + h for j, col in enumerate(cols) for h in range(1, len(col)))
        self.p = self.fin(tuple(self.u.index(x) for col in cols for x in reversed(col)))
        self.a = length(self.p)
        self.b = norm(tuple(len(lam) - 1 - i for i in self.row))
        self.rot = [self.one]
        for _ in range(1, n):
            self.rot.append(mul(self.rot[-1], self.omega))
        ck(mul(self.rot[-1], self.omega) == self.one, "omega order")
        ck(self.a == sum(len(c) * (len(c) - 1) // 2 for c in cols), "column lengths")
        ck(len(self.basis) * math.prod(math.factorial(k) for k in lam) == math.factorial(n), "dimension")
        self.steps = {}

    def fin(self, k):
        return self.one[0], tuple(k)

    def direction(self, k):
        idx = [0] * len(self.rows)
        v = []
        for x in k:
            r = self.row[x]
            v.append(self.rows[r][idx[r]])
            idx[r] += 1
        return tuple(v)

    def inside(self, x):
        z = interior(x)
        return all(0 < z[i] - z[j] < self.n for i, j in self.pairs)

    def group(self, a):
        shift = a[0] // self.lam[0]
        return tuple(x - shift * k for x, k in zip(a, self.lam))

    def wt(self, t):
        return self.group([sum(t[i] for i in row) for row in self.rows])

    def plus(self, a, b):
        return self.group([x + y for x, y in zip(a, b)])

    def arcs(self, v, letter):
        # A terminal Omega^k is encoded as n+k. Build simple-generator rows from actual affine alcoves.
        key = v, letter
        if key in self.steps:
            return self.steps[key]
        n = self.n
        start = self.fin(v)
        g = self.g[letter] if letter < n else self.rot[letter - n]
        dest = mul(start, g)
        stay = (v, self.zero)
        arcs = []
        if self.inside(dest):
            arcs.append((self.direction(dest[1]), self.wt(dest[0]), 0, 1))
            if letter < n:
                i, j = (v[letter - 1], v[letter]) if letter else (v[0], v[-1])
                i, j = sorted((i, j))
                z, dz = interior(start), interior(dest)
                if z[i] - z[j] > dz[i] - dz[j]:
                    arcs += [stay + (1, 1), stay + (-1, -1)]
        else:
            ck(letter < n, "rotation left strip")
            arcs = [stay + (-1, -1)]
        self.steps[key] = tuple(arcs)
        return self.steps[key]

    def word(self, x):
        w, t = reduced(x)
        z = self.one
        for s in w:
            z = mul(z, self.g[s])
        ck(mul(z, self.rot[t]) == x and len(w) == length(x), "word replay")
        return w + (self.n + t,)

    def leadrow(self, start, word):
        # Exact Laurent row; discard degrees only if even a +1 at each remaining simple step cannot reach a.
        buf = {(start, self.zero, 0): 1}
        for j, s in enumerate(word):
            rem = sum(x < self.n for x in word[j + 1:])
            out = defaultdict(int)
            for (v, h, d), c in buf.items():
                for k, z, e, m in self.arcs(v, s):
                    if d + e + rem >= self.a:
                        nh = self.plus(h, z) if z != self.zero else h
                        out[k, nh, d + e] += c * m
            buf = {k: c for k, c in out.items() if c}
        ck(all(d <= self.a for k, h, d in buf), "degree bound")
        return {(k, h): c for (k, h, d), c in buf.items() if d == self.a}

    def matrix(self, x):
        word = self.word(x)
        return {(v, k, h): c for v in self.basis for (k, h), c in self.leadrow(v, word).items()}

    def certs(self):
        # Search self-inverse group elements by conjugating known coordinate units; verify each full matrix.
        # No cell labels, distinguished-involution tables, or sign choices are used as input.
        start = self.p
        todo = deque([start])
        sizes = tuple(sum(k > j for k in self.lam) for j in range(self.lam[0]))
        for pattern in sorted(set(itertools.permutations(sizes))):
            blocks, pos = [], 0
            for size in pattern:
                blocks.extend(reversed(range(pos, pos + size)))
                pos += size
            todo.append(self.fin(blocks))
        seen, units = set(), {}
        while todo and len(units) < len(self.basis):
            x = todo.popleft()
            if x in seen:
                continue
            seen.add(x)
            ck(inv(x) == x, "conjugate not involution")
            mat = self.matrix(x)
            if len(mat) != 1:
                continue
            (i, j, h), mult = next(iter(mat.items()))
            if i != j or h != self.zero or mult != 1 or i in units:
                continue
            units[i] = x
            for g in (self.omega, inv(self.omega)) + self.g:
                y = mul(mul(g, x), inv(g))
                if y not in seen:
                    todo.append(y)
        return units, len(seen)

    def bridges(self):
        u = self.fin(self.u)
        tb = self.b, self.one[1]
        hb = self.wt(self.b)
        cnt, terms = 0, 0
        for v in self.basis:
            target = mul(tb, self.fin(v))
            y = mul(inv(u), target)
            w = mul(self.p, y)
            ck(self.inside(target), "translated strip")
            ck(all(length(mul(self.g[j], y)) > length(y) for j in self.J), "parabolic minimality")
            ck(length(w) == self.a + length(y), "bridge length")
            # Entire anchor row and all weights, not just hits at a preselected endpoint.
            lead = self.matrix(w)
            ck(all(i == self.u for i, k, h in lead), "extra rows in bridge")
            row = {(k, h): c for (i, k, h), c in lead.items()}
            ck(row.get((v, hb)) == 1, "exposed coefficient")
            ck(all(k == v and c > 0 for (k, h), c in row.items()), "wrong lead support or sign")
            cnt += 1
            terms += len(row)
        return cnt, terms


def group_tests():
    # Exhaust all Hermitian 2-by-2 matrices over Z[C2] with coefficients -1,0,1.
    vals = tuple(itertools.product((-1, 0, 1), repeat=2))

    def add(a, b):
        return a[0] + b[0], a[1] + b[1]

    def times(a, b):
        return a[0] * b[0] + a[1] * b[1], a[1] * b[0] + a[0] * b[1]

    ck(times((0, 1), (0, 1)) == (1, 0), "C2 generator square")
    hit = 0
    for a, b, c in itertools.product(vals, repeat=3):
        aa = add(times(a, a), times(b, b))
        ab = times(add(a, c), b)
        cc = add(times(c, c), times(b, b))
        if (aa, ab, cc) == (a, b, c):
            ck(b == (0, 0) and a in ((0, 0), (1, 0)) and c in ((0, 0), (1, 0)), "integral projector")
            hit += 1
    ck(hit == 4, "projector count")
    return hit


def probes():
    m = Model((2, 2))
    n, u = m.n, m.u
    c, e = m.one
    ck(norm((6, 2, 5)) == (1, -3, 0), "normalization")
    ck(invperm((2, 0, 1)) == (1, 2, 0), "inverse permutation")
    ck(mul(m.omega, inv(m.omega)) == m.one and inv(inv(m.omega)) == m.omega, "inverse")
    ck(length(m.omega) == 0 and length(m.g[0]) == 1, "walls")
    ck(mul(m.omega, m.g[1]) == mul(m.g[2], m.omega), "rotation action")
    ck(m.plus((1, 1), (1, 1)) == (0, 0) and m.group((1, 1)) != (0, 0), "torsion")
    ck(m.wt((3, 0, -1, 2)) == (1, -1), "row sums")
    ck(m.direction((3, 1, 2, 0)) == (2, 0, 3, 1), "finite coset")
    ck(u == (0, 2, 1, 3) and m.J == (1, 3) and m.a == 2, "column reading")
    ck(m.b == (1, 1, 0, 0), "translation")
    ck(m.inside(m.fin(u)) and not m.inside(m.g[1]), "strip")
    ck(m.arcs(u, 1) == (((2, 0, 1, 3), (0, 0), 0, 1), (u, (0, 0), 1, 1), (u, (0, 0), -1, -1)), "fold")
    ck(m.arcs(e, 1) == ((e, (0, 0), -1, -1),), "bounce")
    ck(m.arcs(u, 2) == ((e, (0, 0), 0, 1),), "negative side")
    ck(m.arcs(u, 0) == (((2, 3, 0, 1), (1, -1), 0, 1),), "affine wall")
    ck(m.arcs(u, n + 1) == (((2, 0, 3, 1), (1, 0), 0, 1),), "terminal endpoint")
    ck(m.matrix(m.p) == {(u, u, (0, 0)): 1}, "parabolic anchor")
    small = Model((2, 1))
    ck(small.bridges()[0] == 3, "small bridges")
    ck(len(small.certs()[0]) == 3, "small units")
    ck(group_tests() == 4, "group ring")


def source_example():
    m = Model((2, 2))
    basis = [m.u, m.one[1]]
    for word in ((1,), (3,), (1, 3), (1, 3, 2)):
        z = m.fin(m.u)
        for j in word:
            z = mul(z, m.g[j])
        basis.append(z[1])
    dwords = ((1, 3), (2, 1, 3, 2), (3, 2, 0, 3), (1, 2, 0, 1), (0, 2), (0, 1, 3, 0))
    wwords = (((1, 3, 2), 0), ((1, 3, 0), 1), ((1, 3, 2), 1), ((1, 3), 1), ((1, 3, 2), 2))
    for i, word in enumerate(dwords):
        z = m.one
        for j in word:
            z = mul(z, m.g[j])
        ck(m.matrix(z) == {(basis[i], basis[i], m.zero): 1}, "published d_i")
    for i, (word, power) in enumerate(wwords, 1):
        z = m.one
        for j in word:
            z = mul(z, m.g[j])
        z = mul(z, m.rot[power])
        h = m.group(((0, 0, 1, 1, 1, 2)[i], 0))
        ck(m.matrix(z) == {(basis[0], basis[i], h): 1}, "published off-diagonal unit")


def parabolic_matrix(m, group):
    # Finite parabolic, hence translation-free. Expand C_p in T_x and multiply generator matrices.
    u = m.fin(m.u)
    support = {mul(u, x)[1]: length(x) for x in group}
    for v in m.basis:
        out = defaultdict(int)
        for x in group:
            word, power = reduced(x)
            ck(power == 0, "finite parabolic rotation")
            buf = {(v, length(x) - m.a): 1}
            for s in word:
                temp = defaultdict(int)
                for (k, d), val in buf.items():
                    for j, h, e, c in m.arcs(k, s):
                        ck(h == m.zero, "finite Hecke weight")
                        temp[j, d + e] += val * c
                buf = {k: val for k, val in temp.items() if val}
            for k, val in buf.items():
                out[k] += val
        seen = {k: val for k, val in out.items() if val}
        expect = {} if v not in support else {(j, m.a - support[v] - d): 1 for j, d in support.items()}
        ck(seen == expect, "full parabolic KL matrix")


def extra(m):
    # Enumerate W_J as a product of ordinary symmetric groups, independently of any descent criterion.
    cols = [[row[j] for row in m.rows if len(row) > j] for j in range(m.lam[0])]
    colpos = [[m.u.index(i) for i in col] for col in cols]
    group = [m.fin(sum(pattern, ())) for pattern in itertools.product(*map(itertools.permutations, colpos))]
    parabolic_matrix(m, group)
    u = m.fin(m.u)
    count = 0
    for v in m.basis:
        y = mul(inv(u), (m.b, v))
        for x in group:
            ck(length(mul(inv(x), y)) == length(x) + length(y), "all parabolic factors")
            count += 1
    return count


def torsion(m):
    k = math.gcd(*m.lam)
    delta = tuple(x // k for x in m.lam)
    for i in range(1, k + 1):
        ck((m.group(tuple(i * x for x in delta)) == m.zero) == (i == k), "torsion order")
    return k


def cyclic_norms():
    for n in (2, 3, 4):
        for a in itertools.product((-1, 0, 1), repeat=n):
            star = [a[(-j) % n] for j in range(n)]
            prod0 = sum(x * star[(-i) % n] for i, x in enumerate(a))
            ck(prod0 == sum(x * x for x in a), "identity coefficient")


# Entries are selected by one distinctive fragment on ONE implementation line (before this table).
# Only arithmetic/geometry is changed; no edits to expected outputs or tests.
MUT = (
    ("tuple(z - c[-1] for z in c)", "tuple(z + c[-1] for z in c)"),
    ("tuple(p.index(i) for i in range(len(p)))", "tuple(p)"),
    ("a + d[i] for a, i in zip(c, ip)", "a - d[i] for a, i in zip(c, ip)"),
    ("tuple(p[i] for i in k)", "tuple(k[i] for i in p)"),
    ("norm([-c[i] for i in p])", "norm([c[i] for i in p])"),
    ("d[0], d[-1] = 1, -1", "d[0], d[-1] = -1, 1"),
    ("p[1:] + p[:1]", "p[-1:] + p[:-1]"),
    ("len(k) * a - i", "len(k) * a + i"),
    ("abs((a - b) // len(v))", "abs((b - a) // len(v))"),
    ("self.a = length(self.p)", "self.a = length(self.p) + 1"),
    ("norm(tuple(len(lam) - 1 - i for i in self.row))", "norm(tuple(i for i in self.row))"),
    ("v.append(self.rows[r][idx[r]])", "v.append(self.rows[r][-1 - idx[r]])"),
    ("0 < z[i] - z[j] < self.n", "0 < z[j] - z[i] < self.n"),
    ("a[0] // self.lam[0]", "a[0] % self.lam[0]"),
    ("tuple(x - shift * k", "tuple(x + shift * k"),
    ("sum(t[i] for i in row)", "sum(t[i] for i in row) + 1"),
    ("x + y for x, y in zip(a, b)", "x - y for x, y in zip(a, b)"),
    ("g = self.g[letter] if", "g = self.g[(letter + 1) % n] if"),
    ("self.rot[letter - n]", "self.rot[(n - letter) % n]"),
    ("self.wt(dest[0]), 0, 1", "self.wt(dest[0]), 0, -1"),
    ("z[i] - z[j] > dz[i] - dz[j]", "z[i] - z[j] < dz[i] - dz[j]"),
    ("(1, 1), stay + (-1, -1)", "(1, -1), stay + (-1, -1)"),
    ("(1, 1), stay + (-1, -1)", "(1, 1), stay + (-1, 1)"),
    ("arcs = [stay + (-1, -1)]", "arcs = [stay + (1, -1)]"),
    ("arcs = [stay + (-1, -1)]", "arcs = [stay + (-1, 1)]"),
    ("buf = {(start, self.zero, 0): 1}", "buf = {(start, self.zero, 1): 1}"),
    ("if d + e + rem >= self.a:", "if d + e + rem > self.a:"),
    ("out[k, nh, d + e] += c * m", "out[k, nh, d - e] += c * m"),
    ("out[k, nh, d + e] += c * m", "out[k, nh, d + e] -= c * m"),
    ("if d == self.a}", "if d < self.a}"),
    ("hb = self.wt(self.b)", "hb = self.zero"),
    ("w = mul(self.p, y)", "w = mul(y, self.p)"),
    ("a[0] * b[0] + a[1] * b[1]", "a[0] * b[0] - a[1] * b[1]"),
    ("ab = times(add(a, c), b)", "ab = add(a, c)"),
    ("star = [a[(-j) % n]", "star = [a[j % n]"),
    ("x * star[(-i) % n]", "x * star[i % n]"),
)


def childflags():
    flags = []
    if sys.flags.dont_write_bytecode:
        flags.append("-B")
    if sys.flags.no_site:
        flags.append("-S")
    flags += ["-O"] * sys.flags.optimize
    return flags


def mutate():
    source = Path(__file__).read_bytes()
    s = source.decode("ascii")
    ck(b"\r" not in source and source.endswith(b"\n"), "LF source")
    ck(max(map(len, s.splitlines())) <= 115 and not s.startswith("#!"), "source format")
    tree = ast.parse(s)
    for node in ast.walk(tree):
        ck(type(node).__name__ not in ("Assert", "Div"), "forbidden AST")
        if isinstance(node, ast.Constant):
            ck(type(node.value).__name__ != "float", "nonintegral literal")
        if isinstance(node, ast.Attribute):
            ck(node.attr not in ("bit" + "_count", "write_text"), "forbidden method")
    core, table = s.split("\nMUT = (", 1)
    flags = childflags()
    with tempfile.TemporaryDirectory(prefix="alcove-ref-") as tmp:
        for i, (a, b) in enumerate(MUT, 1):
            ck(core.count(a) == 1, "nonunique mutation %d" % i)
            body = core.replace(a, b) + "\nMUT = (" + table
            ck(sum(x != y for x, y in zip(s.splitlines(), body.splitlines())) == 1, "not single line")
            path = Path(tmp, "mutant_%02d.py" % i)
            path.write_bytes(body.encode("ascii"))
            proc = subprocess.run([sys.executable] + flags + [str(path), "--probe"] + flags,
                                  stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=40)
            ck(proc.returncode == 19 and b"mathematical failure: " in proc.stderr, "survived/crashed %d" % i)
    return len(MUT)


def main():
    if sys.argv[1:2] == ["--probe"]:
        if sys.argv[2:] != childflags():
            raise RuntimeError("child flags were not inherited")
        try:
            probes()
            cyclic_norms()
        except ArithmeticError as exc:
            sys.stderr.write("mathematical failure: " + str(exc) + "\n")
            return 19
        return 0
    probes()
    cyclic_norms()
    source_example()
    total = [0] * 5
    for lam in ((2,), (1, 1), (3,), (2, 1), (1, 1, 1), (3, 1), (2, 2), (3, 2),
                (2, 2, 1), (4, 2), (3, 3), (3, 2, 1)):
        m = Model(lam)
        units, attempts = m.certs()
        ck(set(units) == set(m.basis), "missing diagonal units")
        rows, terms = m.bridges()
        lens = extra(m)
        counts = len(units), attempts, rows, terms, lens
        total = [x + y for x, y in zip(total, counts)]
        print("lambda=%s torsion=%d units/tries/bridges/monomials/parabolic=%s" % (lam, torsion(m), counts))
    print("totals", tuple(total))
    print("Full C_p matrices: 12; published Example 7.11: 6 diagonal and 5 off-diagonal matrices.")
    print("C2 Hermitian matrices: 729; projections: 4. C2/C3/C4 norm vectors: 117.")
    print("physical single-line mathematical mutants killed: %d of %d" % (mutate(), len(MUT)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
