"""Rational certificates for local entropy inequalities and a six-variable Hessian."""
import ast
import itertools
import math
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction as Q

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
SCALE = 1 << 60
ROOT_LEFT = Q(66999, 100000)
ROOT_RIGHT = Q(67001, 100000)
GAP = Q(1, 160000)
CUBE = Q(1, 100000)
LOG_TERMS = 25
PERMS = list(itertools.permutations(range(3)))


def need(ok, label):
    if not ok:
        raise ValueError(label)


def inv(x):
    return Q(1, x)


def down(x):
    return Q((x * SCALE).__floor__(), SCALE)


def up(x):
    return Q((x * SCALE).__ceil__(), SCALE)


class Box:
    def __init__(self, lo, hi=None):
        self.lo = down(Q(lo))
        self.hi = up(Q(lo if hi is None else hi))
        need(self.lo <= self.hi, "reversed interval")

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __add__(self, x):
        y = box(x)
        return Box(self.lo + y.lo, self.hi + y.hi)

    __radd__ = __add__

    def __sub__(self, x):
        return self + (-box(x))

    def __rsub__(self, x):
        return box(x) + (-self)

    def __mul__(self, x):
        y = box(x)
        v = [a * b for a in (self.lo, self.hi) for b in (y.lo, y.hi)]
        return Box(min(v), max(v))

    __rmul__ = __mul__

    def recip(self):
        need(self.lo * self.hi > 0, "division interval contains zero")
        return Box(inv(self.hi), inv(self.lo))


def box(x):
    return x if isinstance(x, Box) else Box(x)


def smalllog(x):
    need(1 <= x <= 2, "log domain reduction")
    u = (x - 1) * inv(x + 1)
    n = LOG_TERMS
    v = 2 * sum(u ** (2 * k + 1) * inv(2 * k + 1) for k in range(n))
    rem = 2 * u ** (2 * n + 1) * inv((2 * n + 1) * (1 - u * u))
    return Box(v, v + rem)


def log(x):
    x = Q(x)
    need(x > 0, "log domain")
    k = 0
    while x < 1:
        x *= 2
        k -= 1
    while x >= 2:
        x *= Q(1, 2)
        k += 1
    return smalllog(x) + smalllog(Q(2)) * k


def phi3(p, a):
    return sum(-Q(2, 3) * x * log(x) + Q(1, 6) * (1 - x) * log(1 - x)
               + x * log(y) for x, y in zip(p, a))


def general():
    for k in range(3, 15):
        weights = [Q(math.factorial(s - 1) * math.factorial(k - s), math.factorial(k))
                   * math.comb(k - 2, s - 1) for s in range(1, k)]
        need(sum(weights) == Q(1, 2) and min(weights) > 0, "slope identity")
        a = [k + j * j for j in range(k)]
        quot = {Q(x, y) for x, y in itertools.product(a, repeat=2)}
        r = min(x for x in quot if x > 1)
        need(all(not (r < r * q < r * r) for q in quot), "forbidden odds band")


def shape():
    lo, hi = Q(7), Q(15, 2)
    poly = lambda z: 2 * z ** 4 - (z + 1) * 3 ** 6
    need(poly(lo) < 0 < poly(hi), "optimizer bracket")
    eps = Q(1, 200)
    target = [lo * inv(1 + lo), hi * inv(1 + hi)]
    options = {Q(0), Q(1), Q(1, 2), Q(3, 4), Q(9, 10)}
    direct = {Q(3 * a, 3 * a + b) for a, b in itertools.product([1, 3], repeat=2)}
    need(direct | {Q(0), Q(1)} == options, "pair weights")
    need((lo + 1) * inv(lo + 2) - eps > Q(4, 5), "available mass")
    sep = min(max(target[0] - x, x - target[1], 0) for x in options)
    need(sep == Q(3, 170) and sep - eps * Q(5, 4) > Q(1, 100), "local separation")
    prob = min(Q(math.factorial(k), math.factorial(k + 2)) for k in range(5))
    need(prob == Q(1, 30), "order probability")
    need(min(prob * 2 * Q(1, 100) ** 2, eps ** 2 * Q(1, 4)) == GAP, "uniform gap")
    lower = phi3([Q(4, 5), Q(1, 10), Q(1, 10)], [3, 1, 1])
    need((lower - GAP - Q(1, 2) * log(10)).lo > 0, "two-column cross-check")


def cap():
    p = [Q(4313, 10000), Q(4313, 10000), Q(687, 5000)]
    a = [Q(2, 5), Q(2, 5), Q(1, 5)]
    need(sum(p) == sum(a) == 1, "simplex")
    grad = [log(a[j]) - Q(2, 3) * log(p[j]) + Q(1, 6) * sum(log(p[j] + p[k])
            for k in range(3) if k != j) for j in range(3)]
    tangent = phi3(p, a) + max(g.hi for g in grad) - sum(x * g for x, g in zip(p, grad))
    fr = sum((1 - x) * log(1 - x) for x in a)
    # Machin is not needed: an inscribed regular hexagon gives pi > 3.
    lowrho = log(Q(2, 5)) + Q(2, 5) * (log(Q(15, 8)) + Q(1, 2) * log(3)) - Q(3, 2) * log(Q(3, 5))
    margin = lowrho + fr - tangent
    need(margin.lo > Q(3940756, 1000000000) and margin.hi < Q(3940757, 1000000000), "Gamma margin box")
    need(margin.lo > Q(1, 300), "Gamma branch row bound")
    need(Q(1, 2000) * (1 + Q(5, 2)) < Q(1, 300), "dimension-free neighborhood")


def d_slice(x):
    den = 6 * x ** 3 - 3 * x ** 2 + 1
    return (18 * x * x - 6 * x) * inv(den) + 3 * log(2 * (1 - x) * inv(1 + x))


def local_max():
    need(d_slice(ROOT_LEFT).lo > 0 and d_slice(ROOT_RIGHT).hi < 0, "root signs")
    off = Q(33, 200)
    w = Box(off - CUBE, off + CUBE)
    a = [[1 - 2 * w if j == i else w for j in range(3)] for i in range(3)]
    directions = [(i, j) for i in range(3) for j in range(3) if i != j]

    def dx(i, j, d):
        return int(i == d[0]) * (int(j == d[1]) - int(j == i))

    def jet(ds):
        ans = box(0)
        if len({d[0] for d in ds}) != len(ds):
            return ans
        rr = {d[0]: d for d in ds}
        for s in PERMS:
            term = box(1)
            for i, j in enumerate(s):
                term *= dx(i, j, rr[i]) if i in rr else a[i][j]
            ans += term
        return ans

    pr = jet([]).recip()
    gi = [jet([d]) * pr for d in directions]
    mat = []
    for m, u in enumerate(directions):
        row = []
        for n, v in enumerate(directions):
            fp = sum(dx(i, j, u) * dx(i, j, v) * (1 - a[i][j]).recip()
                     for i, j in itertools.product(range(3), repeat=2))
            row.append(fp + gi[m] * gi[n] - jet([u, v]) * pr)
        mat.append(row)
    pivot_floor = []
    for k in range(6):
        pivot = mat[k][k]
        pivot_floor.append((1000 * pivot.lo).__floor__())
        need(pivot.lo > 0, "not a positive pivot")
        for m, n in itertools.product(range(k + 1, 6), repeat=2):
            mat[m][n] = mat[m][n] - mat[m][k] * mat[k][n] * pivot.recip()
    need(pivot_floor == [5089, 2111, 2874, 1596, 2052, 503], "pivot transcript")
    x = Q(67, 100)
    y = (1 - x) * Q(1, 2)
    lp = log((6 * x ** 3 - 3 * x ** 2 + 1) * Q(1, 4))
    value = lp - 3 * (1 - x) * log(1 - x) - 6 * (1 - y) * log(1 - y)
    need(value.lo > log(Q(269577, 100000)).hi and value.hi < log(Q(26958, 10000)).lo, "slice value")


def perm(rows):
    return sum(math.prod(row[j] for row, j in zip(rows, s)) for s in itertools.permutations(range(len(rows))))


def conditioning():
    opts = {Q(0), Q(1), Q(1, 2), Q(3, 4), Q(9, 10)}
    outcomes = set()
    for u in itertools.permutations([0, 1, 1, 3]):
        for v in itertools.permutations([0, 1, 1, 3]):
            rows = [(3, 1, 1, 0), u, v, (1, 3, 0, 1)]
            for k in (1, 2, 3):
                other = [i for i in (1, 2, 3) if i != k]
                for lo in (1, 2):
                    rest = [j for j in range(4) if j not in (0, lo)]
                    completions = [r for r in itertools.permutations(rest)
                                   if all(rows[i][j] for i, j in zip(other, r))]
                    if not completions:
                        continue
                    for r in completions:
                        count = [0, 0]
                        for s in itertools.permutations(range(4)):
                            if all(s[i] == j for i, j in zip(other, r)):
                                count[int(s[0] == 0)] += math.prod(row[j] for row, j in zip(rows, s))
                        if sum(count):
                            outcomes.add(Q(count[1], sum(count)))
    need(outcomes == opts, "four-row ordered exposure")
    orbits = itertools.product(set(itertools.permutations((3, 1, 1))), repeat=3)
    need(max(perm(rows) for rows in orbits) == 38, "three-row orbit")


CASES = [
    ("math.comb(k - 2, s - 1)", "math.comb(k - 1, s - 1)"),
    ("[5089, 2111, 2874, 1596, 2052, 503]", "[5089, 2111, 2874, 1596, 2052, 504]"),
    ("ROOT_LEFT = Q(66999, 100000)", "ROOT_LEFT = Q(67001, 100000)"),
    ("ROOT_RIGHT = Q(67001, 100000)", "ROOT_RIGHT = Q(66999, 100000)"),
    ("GAP = Q(1, 160000)", "GAP = Q(1, 159999)"),
    ("CUBE = Q(1, 100000)", "CUBE = Q(1, 10)"),
    ("lo, hi = Q(7), Q(15, 2)", "lo, hi = Q(8), Q(15, 2)"),
    ("(z + 1) * 3 ** 6", "(z + 1) * 3 ** 5"),
    ("for k in range(5))", "for k in range(4))"),
    ("eps = Q(1, 200)", "eps = Q(1, 100)"),
    ("Q(687, 5000)", "Q(688, 5000)"),
    ("log(Q(15, 8))", "log(Q(12, 8))"),
    ("== 38,", "== 37,"),
    ("count[int(s[0] == 0)]", "count[int(s[0] != 0)]"),
    ("jet([u, v]) * pr", "jet([u, v]) * pr * 4"),
    ("Q(26958, 10000)", "Q(269577, 100000)"),
]


def main():
    src = pathlib.Path(__file__).read_bytes()
    need(src.isascii() and b"\r" not in src and not src.startswith(b"#!"), "encoding")
    need(max(map(len, src.splitlines())) <= 115, "width")
    tree = ast.parse(src)
    need(not any(isinstance(n, (ast.Div, ast.Assert)) for n in ast.walk(tree)), "syntax")
    need(not any(isinstance(n, ast.Constant) and type(n.value) is float for n in ast.walk(tree)), "float")
    cap()
    shape()
    general()
    local_max()
    conditioning()
    if sys.argv[1:] == ["--mutate"]:
        with tempfile.TemporaryDirectory() as tmp:
            path = pathlib.Path(tmp, "variant.py")
            for before, after in CASES:
                base, tail = src.decode("ascii").split("\nCASES = ", 1)
                need(base.count(before) == 1, "mutation locator: " + before)
                path.write_bytes((base.replace(before, after) + "\nCASES = " + tail).encode("ascii"))
                flags = ["-O"] if sys.flags.optimize else []
                ret = subprocess.run([sys.executable, "-B", "-S"] + flags + [str(path)], capture_output=True)
                need(ret.returncode != 0 and b"ValueError:" in ret.stderr, "surviving mutation: " + before)
        print("Physical mutants rejected:", len(CASES))
    else:
        need(not sys.argv[1:], "unexpected option")
    print("PASS: two-row gap; cap neighborhood; six-dimensional local maximum; exact finite witnesses.")


if __name__ == "__main__":
    main()
