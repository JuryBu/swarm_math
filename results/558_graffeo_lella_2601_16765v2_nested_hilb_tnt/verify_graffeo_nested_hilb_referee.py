"""Independent characteristic-zero border-chart differential for a nested Hilbert scheme."""
import ast
import itertools as it
import math
import pathlib
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from fractions import Fraction as Rat
from functools import lru_cache

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def check(ok, message):
    if not ok:
        raise ValueError(message)


def add(row, key, value):
    if value:
        t = row.get(key, 0) + value
        if t:
            row[key] = t
        else:
            row.pop(key)


def mons(n, d):
    return tuple(it.combinations_with_replacement(range(1, n + 1), d))


def times(i, mon):
    return tuple(sorted((i,) + mon))


def solve(columns, rhs):
    size = len(rhs)
    mat = [list(c) + [x] for c, x in zip(zip(*columns), rhs)]
    for i in range(size):
        t = next(j for j in range(i, size) if mat[j][i])
        mat[i], mat[t] = mat[t], mat[i]
        pivot = mat[i][i]
        mat[i] = [Rat(v, pivot) for v in mat[i]]
        for j in range(size):
            if i != j:
                a = mat[j][i]
                if a:
                    mat[j] = [x - a * y for x, y in zip(mat[j], mat[i])]
    return tuple(r[-1] for r in mat)


class Algebra:
    """Macaulay pairing in divided powers: coefficients equal evaluated differential monomials."""

    def __init__(self, n, k, s, long_side):
        self.n = n
        self.k = k
        self.s = s
        self.long = long_side
        q = k if long_side else s
        self.basis = [()] + [(a,) for a in range(1, q + 1)]
        if long_side:
            self.basis.extend([(1, 1), (2, 2)])
        self.bydeg = {}
        for d in range(3):
            self.bydeg[d] = [m for m in self.basis if len(m) == d]
        border = {times(i, m) for m in self.basis for i in range(1, n + 1)} - set(self.basis)
        self.border = sorted(border, key=lambda m: (len(m), m))
        self.cols = {}
        self.degs = {}
        for mon in self.border:
            for t in self.basis:
                # Positive and negative Hom weights alike; disjoint IDs for A and B.
                num = (0 if long_side else 1000000) + len(self.cols)
                self.cols[mon, t] = num
                self.degs[num] = len(t) - len(mon)

    def moments(self, m):
        if not m:
            return (1,)
        i = m[0]
        if len(m) == 1:
            if self.long:
                return tuple(int(i == j) for j in range(1, self.k + 1))
            return tuple(i ** a if i <= self.k else 0 for a in range(self.s))
        if len(m) == 2 and self.long:
            ok = int(i == m[1] and i <= self.k)
            return (ok, ok * i ** 2)
        return ()

    @lru_cache(None)
    def nf(self, m):
        if m in self.basis:
            return {m: 1}
        vals = self.moments(m)
        if not any(vals):
            return {}
        basis = self.bydeg[len(m)]
        coeff = solve([self.moments(x) for x in basis], vals)
        return {x: y for x, y in zip(basis, coeff) if y}

    def step(self, i, base, deriv):
        val, delta = {}, {}
        for u, a in base.items():
            b = times(i, u)
            for t, v in self.nf(b).items():
                add(val, t, v * a)
            if b not in self.basis:
                for t in self.basis:
                    add(delta, (t, self.cols[b, t]), a)
        for (u, c), a in deriv.items():
            for t, v in self.nf(times(i, u)).items():
                add(delta, (t, c), v * a)
        return val, delta

    @lru_cache(None)
    def evaljet(self, m):
        b, d = {(): 1}, {}
        for i in m:
            b, d = self.step(i, b, d)
        return b, d


def gather(mat, delta):
    rows = defaultdict(dict)
    for (t, c), a in delta.items():
        rows[t][c] = a
    for row in rows.values():
        mat.insert(row)


class Rank:
    """Integer fraction-free sparse row echelon form, normalized by row content."""

    def __init__(self):
        self.pivots = {}

    def insert(self, row):
        if not row:
            return
        den = math.lcm(*(a.denominator for a in row.values()))
        r = {c: int(v * den) for c, v in row.items()}
        while r:
            p = max(r)
            other = self.pivots.get(p)
            if other is None:
                self.pivots[p] = r
                break
            a, b = r[p], other[p]
            g = math.gcd(a, b)
            a, b = a // g, b // g
            r = {c: b * v for c, v in r.items()}
            for c, v in other.items():
                add(r, c, -a * v)
            if len(r) > 1:
                g = math.gcd(*r.values())
                if g > 1:
                    r = {c: v // g for c, v in r.items()}


@lru_cache(None)
def chart(n, k, s, long_side):
    a = Algebra(n, k, s, long_side)
    rank = Rank()
    for m in a.basis:
        for i, j in it.combinations(range(1, n + 1), 2):
            v, dv = a.step(i, *a.step(j, {m: 1}, {}))
            w, dw = a.step(j, *a.step(i, {m: 1}, {}))
            check(v == w, "commuting special fibre")
            for key, x in dw.items():
                add(dv, key, -x)
            gather(rank, dv)
    return a, rank


def slope(algebra, direction):
    slopes = {}
    for m in algebra.border:
        # Derivative of the defining border polynomial m - NF(m), evaluated in its quotient.
        vec = {}
        for u, coeff in [(m, 1)] + [(t, -c) for t, c in algebra.nf(m).items()]:
            if direction in u:
                rest = list(u)
                rest.remove(direction)
                for t, c in algebra.nf(tuple(rest)).items():
                    add(vec, t, u.count(direction) * coeff * c)
        for t, c in vec.items():
            slopes[algebra.cols[m, t]] = c
    return slopes


def case(n, k, s, test_translations=False):
    b, rb = chart(n, k, 0, True)
    a, ra = chart(n, k, s, False)
    rank = Rank()
    rank.pivots = rb.pivots.copy()
    rank.pivots.update(ra.pivots)
    for m in b.border:
        # Apply the perturbed A evaluation to every perturbed B border relation.
        v, dv = a.evaljet(m)
        v, dv = v.copy(), dv.copy()
        for u, x in b.nf(m).items():
            w, dw = a.evaljet(u)
            for t, y in w.items():
                add(v, t, -x * y)
            for tc, y in dw.items():
                add(dv, tc, -x * y)
        check(not v, "nested special fibre")
        for u in b.basis:
            for t, y in a.nf(u).items():
                add(dv, (t, b.cols[m, u]), -y)
        gather(rank, dv)
    deg = dict(b.degs)
    deg.update(a.degs)
    for p, row in rank.pivots.items():
        check(all(deg[c] == deg[p] for c in row), "graded kernel")
    if test_translations:
        for i in range(1, n + 1):
            vec = slope(b, i)
            vec.update(slope(a, i))
            check(vec and all(deg[c] == -1 for c in vec), "nonzero translations")
            for row in rank.pivots.values():
                check(sum(v * vec.get(c, 0) for c, v in row.items()) == 0, "nested translation equations")
    counts = Counter(deg[c] for c in deg if c not in rank.pivots)
    return tuple(counts[w] for w in range(-3, 2))


def residual(k, s):
    nodes = tuple(range(1, k + 1))
    weights = {x: math.prod(x - y for y in nodes if y != x) for x in nodes}
    for a in range(s):
        for b in range(k - s):
            check(sum(Rat(x ** (a + b), weights[x]) for x in nodes) == 0, "flag pairing")
    for i in nodes:
        val = sum(Rat((x - i) ** 2, (x * x - i * i) * weights[x]) for x in nodes if x != i)
        targ = Rat(2 * i, math.prod(-i - x for x in nodes))
        check(val == targ and val != 0, "Cauchy residue")
    v = [[x ** j for x in nodes[:4]] for j in range(4)]
    check(solve(v, [1 + 2 * x + 3 * x * x + 4 * x ** 3 for x in nodes[:4]]) == (1, 2, 3, 4), "Vandermonde")


def fixture():
    b, unused = chart(4, 4, 0, True)
    a, unused = chart(4, 4, 2, False)
    check(len(mons(4, 3)) == 20 and len(mons(3, 2)) == 6, "monomial count")
    check(times(2, (1, 3)) == (1, 2, 3), "multiply monomial")
    check(b.moments((3, 3)) == (1, 9) and b.moments((2, 3)) == (0, 0), "quadratic inverse system")
    check(b.moments((4,)) == (0, 0, 0, 1), "long cotangent")
    check(a.moments((3,)) == (1, 3), "short inverse system")
    check(a.nf((4,)) == {(1,): -2, (2,): 3}, "short basis reduction")
    check(b.nf((3, 3)) == {(1, 1): Rat(-5, 3), (2, 2): Rat(8, 3)}, "long basis reduction")
    check(case(4, 4, 2, True) == (0, 0, 4, 20, 0), "transverse flags")
    check(case(5, 4, 2, True) == (0, 0, 5, 24, 2), "one graph coordinate")
    residual(4, 2)


def hyperplane(k):
    nodes = range(1, k + 1)
    lam = {i: i * i for i in nodes}
    z = {i: Rat(1, math.prod(i - j for j in nodes if i != j)) for i in nodes}
    diag = {i: -sum(Rat(z[j] ** 2, lam[i] - lam[j]) for j in nodes if j != i) for i in nodes}
    diag = {i: Rat(v, z[i]) for i, v in diag.items()}

    def tensor(i, j, h):
        if i == j == h:
            return diag[i]
        repeated = next((t for t in (i, j, h) if (i, j, h).count(t) == 2), None)
        if repeated is None:
            return 0
        single = i + j + h - 2 * repeated
        return Rat(z[single], lam[repeated] - lam[single])

    for i in nodes:
        for h in nodes:
            val = sum(tensor(i, j, h) * z[j] for j in nodes)
            check(val == 0, "hyperplane contraction")


def expected(n, k, s):
    # Interior: translations; on the boundary use small-case regression values, not rank inputs.
    extra = n - k
    minus2 = 2 if (k, s) == (2, 0) else 0
    if s == 0:
        minus1 = 4 * k
    elif s == k:
        minus1 = 5 * k
    elif s == 1 or s == k - 1:
        minus1 = k + 5
    else:
        minus1 = k
    zero = k * (k + 1) - 4 + s * (k - s)
    return (0, minus2, minus1 + extra, zero + k * extra, 2 * extra)


def extra_witness():
    a, ra = chart(4, 4, 2, False)
    b, rb = chart(4, 4, 0, True)
    check(len(rb.pivots) == 84 and len(ra.pivots) == 15, "individual relation ranks")
    check(len(b.border) == 16 and len(a.border) == 9, "full border")
    b0, d0 = a.step(3, {(): 1}, {})
    check(d0 == {(t, a.cols[(3,), t]): 1 for t in a.basis}, "linear border deformation")
    t = (1, 2)
    bb, jet = b.step(2, {(1,): 2}, {})
    check(not bb and jet == {(m, b.cols[t, m]): 2 for m in b.basis}, "border derivative")
    bb, jet = b.step(3, {}, {((3,), 123): 3})
    check(not bb and jet == {((1, 1), 123): -5, ((2, 2), 123): 8}, "transport derivative")
    rr = Rank()
    rr.insert({2: 2, 1: -1})
    rr.insert({2: -4, 1: 2})
    rr.insert({2: Rat(1, 3), 1: Rat(1, 6)})
    check(set(rr.pivots) == {1, 2}, "exact characteristic zero")
    check(expected(5, 4, 2) == (0, 0, 5, 24, 2), "graded graph fibre")
    check(expected(2, 2, 0) == case(2, 2, 0), "binary exception")
    check(expected(3, 3, 1) == case(3, 3, 1), "line flag")
    check(expected(3, 3, 3) == case(3, 3, 3), "full flag")
    hyperplane(4)



MUTANTS = [
    ("it.combinations_with_replacement(range(1, n + 1), d)",
     "it.combinations(range(1, n + 1), d)"),
    ("tuple(sorted((i,) + mon))",
     "tuple(sorted((i,) + mon, reverse=True))"),
    ("x - a * y for x, y in zip(mat[j], mat[i])",
     "x + a * y for x, y in zip(mat[j], mat[i])"),
    ("int(i == j) for j",
     "int(i >= j) for j"),
    ("i ** a if i <= self.k",
     "i ** (a + 1) if i <= self.k"),
    ("int(i == m[1] and i <= self.k)",
     "int(i <= m[1] and i <= self.k)"),
    ("return (ok, ok * i ** 2)",
     "return (ok, ok * i ** 3)"),
    ("return (ok, ok * i ** 2)",
     "return (ok, -ok * i ** 2)"),
    ("self.degs[num] = len(t) - len(mon)",
     "self.degs[num] = len(mon) - len(t)"),
    ("add(val, t, v * a)",
     "add(val, t, -v * a)"),
    ("add(delta, (t, self.cols[b, t]), a)",
     "add(delta, (t, self.cols[b, t]), -a)"),
    ("add(delta, (t, c), v * a)",
     "add(delta, (t, c), -v * a)"),
    ("if b not in self.basis:",
     "if len(b) > 1 and b not in self.basis:"),
    ("for key, x in dw.items():",
     "for key, x in []:"),
    ("add(dv, key, -x)",
     "add(dv, key, x)"),
    ("for m in b.border:",
     "for m in b.border[1:]:"),
    ("add(dv, tc, -x * y)",
     "add(dv, tc, x * y)"),
    ("add(dv, (t, b.cols[m, u]), -y)",
     "add(dv, (t, b.cols[m, u]), 0)"),
    ("for u in b.basis:",
     "for u in b.basis[1:]:"),
    ("for c in deg if c not in rank.pivots",
     "for c in deg if c in rank.pivots"),
    ("math.prod(x - y for y in nodes if y != x)",
     "math.prod(y - x for y in nodes if y != x)"),
    ("Rat(x ** (a + b), weights[x])",
     "Rat(x ** (a + b + 2), weights[x])"),
    ("Rat((x - i) ** 2,",
     "Rat((x - i) ** 3,"),
    ("(x * x - i * i) * weights[x]",
     "(x - i) * weights[x]"),
    ("Rat(2 * i, math.prod",
     "Rat(i, math.prod"),
    ("math.prod(-i - x for x in nodes)",
     "math.prod(i + x + 1 for x in nodes)"),
    ("x ** j for x in nodes[:4]",
     "(x + 1) ** j for x in nodes[:4]"),
    ("i: -sum(Rat(z[j] ** 2,",
     "i: sum(Rat(z[j] ** 2,"),
    ("diag = {i: Rat(v, z[i])",
     "diag = {i: v * z[i]"),
    ("return Rat(z[single], lam[repeated] - lam[single])",
     "return Rat(z[repeated], lam[repeated] - lam[single])"),
    ("return Rat(z[single], lam[repeated] - lam[single])",
     "return Rat(z[single], lam[single] - lam[repeated])"),
    ("minus2 = 2 if (k, s)",
     "minus2 = 1 if (k, s)"),
    ("minus1 = 4 * k",
     "minus1 = 3 * k"),
    ("minus1 = 5 * k",
     "minus1 = 4 * k"),
    ("minus1 = k + 5",
     "minus1 = k + 4"),
    ("zero = k * (k + 1) - 4",
     "zero = k * (k + 1) - 2"),
    ("zero + k * extra, 2 * extra",
     "zero + k * extra, extra"),
    ("zero + k * extra, 2 * extra",
     "zero + (k + 1) * extra, 2 * extra"),
]


def mutation_runs():
    path = pathlib.Path(__file__)
    original = path.read_bytes()
    check(original.isascii() and b"\r" not in original and b"\t" not in original, "ASCII/LF")
    s = original.decode("ascii")
    check(max(map(len, s.splitlines())) <= 115 and not s.startswith("#!"), "source layout")
    check(not any(isinstance(a, (ast.Div, ast.Assert)) for a in ast.walk(ast.parse(s))), "syntax restrictions")
    check(not any(isinstance(a, ast.Constant) and type(a.value) is float for a in ast.walk(ast.parse(s))), "float")
    main, suffix = s.split("\nMUTANTS = [", 1)
    with tempfile.TemporaryDirectory() as tmp:
        for index, (old, new) in enumerate(MUTANTS):
            check(main.count(old) == 1 and old != new, "mutant site " + str(index))
            mutant = main.replace(old, new) + "\nMUTANTS = [" + suffix
            diff = sum(a != b for a, b in zip(s.splitlines(), mutant.splitlines()))
            check(diff == 1 and len(s.splitlines()) == len(mutant.splitlines()), "single physical line")
            name = pathlib.Path(tmp, "mut_%02d.py" % index)
            name.write_bytes(mutant.encode("ascii"))
            opts = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            cmd = [sys.executable] + opts + [str(name), "--witness"]
            proc = subprocess.run(cmd, capture_output=True, timeout=8)
            check(proc.returncode == 3 and proc.stdout.startswith(b"MATH:") and not proc.stderr,
                  "uncaught or surviving mutant %d: %r %r" % (index, proc.stdout, proc.stderr[:160]))
    return len(MUTANTS)


def main():
    fixture()
    extra_witness()
    if sys.argv[1:] == ["--witness"]:
        print("WITNESS OK")
        return
    check(not sys.argv[1:], "unsupported arguments")
    cases = 0
    for k in range(2, 8):
        hyperplane(k)
        for s in range(k + 1):
            if 2 <= s <= k - 2:
                residual(k, s)
            dims = case(k, k, s)
            check(dims == expected(k, k, s), "scalar table %d:%d" % (k, s))
            # For k=2,3 also test within the original ambient range n>=4.
            n = max(k + 1, 4)
            raised = case(n, k, s)
            check(raised == expected(n, k, s), "ambient graph %d:%d" % (k, s))
            print("k=%d s=%d w=(-3,-2,-1,0,+1): %s; n=%d: %s" % (k, s, dims, n, raised))
            cases += 2
    killed = mutation_runs()
    print("PASS: %d graded Hom kernels; %d physical mutants killed with zero stderr." % (cases, killed))


if __name__ == "__main__":
    try:
        main()
    except ValueError as err:
        print("MATH:", err)
        sys.exit(3)
