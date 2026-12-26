import sys

sys.stdout.reconfigure(encoding="utf-8", newline="\n")

import ast
import itertools
import math
import os
import subprocess
import tempfile
from fractions import Fraction as F
from pathlib import Path

if hasattr(sys.stdout, 'reconfigure'):
    sys.stdout.reconfigure(encoding='utf-8', newline='\n')
if hasattr(sys.stderr, 'reconfigure'):
    sys.stderr.reconfigure(encoding='utf-8', newline='\n')


def check(value, name):
    if not value:
        raise ValueError(name)


N = 9
ZERO = (0,) * N


class P:
    def __init__(self, other=0):
        if isinstance(other, P):
            self.c = other.c
        elif isinstance(other, dict):
            self.c = {k: v for k, v in other.items() if v}
        else:
            self.c = {ZERO: F(other)} if other else {}

    def __add__(self, other):
        out = self.c.copy()
        for k, v in P(other).c.items():
            out[k] = out.get(k, 0) + v
        return P(out)

    __radd__ = __add__

    def __neg__(self):
        return P({k: -v for k, v in self.c.items()})

    def __sub__(self, other):
        return self + (-P(other))

    def __rsub__(self, other):
        return P(other) + (-self)

    def __mul__(self, other):
        out = {}
        for a, x in self.c.items():
            for b, y in P(other).c.items():
                k = tuple(i + j for i, j in zip(a, b))
                out[k] = out.get(k, 0) + x * y
        return P(out)

    __rmul__ = __mul__

    def __pow__(self, n):
        out = P(1)
        for _ in range(n):
            out = out * self
        return out

    def __eq__(self, other):
        return self.c == P(other).c


V = [P({tuple(int(i == j) for j in range(N)): 1}) for i in range(N)]


def ranks():
    rows = []
    for d in range(5):
        maxh = (d + 1) >> 1
        for h in range(maxh + 1):
            for k in range(1, (d >> 1) + 2):
                n, m = 5 - d + h, k + 4 - d
                for rho in range(min(n, m) + 1):
                    rows.append((d, h, k, n, m, rho, m - rho + h))
    bad = {(1, 1, 1, 5, 4, 0, 5), (2, 1, 2, 4, 4, 0, 5),
           (3, 2, 2, 4, 3, 0, 5), (3, 2, 2, 4, 3, 1, 4),
           (4, 2, 3, 3, 3, 0, 5)}
    special = [row for row in rows if row[1]]
    claimed = set(special) - bad
    check((len(rows), len(special), len(claimed)) == (76, 45, 40), "raw filter")
    omitted = (3, 2, 2, 4, 3, 1, 4)
    check(omitted in bad and omitted not in claimed, "omitted tuple")
    check(all(sum(s) != -3 or sum(max(i + 1, 0) for i in s) <= 5
              for s in itertools.combinations_with_replacement(range(-3, 3), 4)), "splitting")
    model = (2, 1, -3, -3)
    check(sum(model) == -3 and sum(max(i + 1, 0) for i in model) == 5, "extremum")
    even = [[1 ** (i + j) for j in range(4)] for i in range(3)]
    check(even[0][0] == 1 and all(r == even[0] for r in even), "rank one")
    x, y = V[:2]
    equation = y ** 2 - x ** 12 - 1
    check(equation == (y - 1) * (y + 1) - (x - 1) * sum(x ** j for j in range(12)) - 1,
          "odd obstruction")
    check(1 ** 2 != 1 ** 12 + 1, "no lifted point")
    corrected = {r for r in special if r[-1] <= 4}
    check(len(corrected) == 41 and corrected == claimed | {omitted}, "corrected rows")
    small = []
    for d, h, k, n, m, rho, r in sorted(corrected):
        j = 5 - k - h
        size = j + (m + n - 1 if rho == min(m, n) else 2 * rho)
        if size <= 2 * (4 - d):
            small.append((d, h, k, rho, j, 4 - d))
    expected = [(1, 1, 1, 1, 3, 3), (2, 1, 1, 0, 3, 2), (2, 1, 2, 1, 2, 2),
                (3, 1, 2, 0, 2, 1), (3, 2, 1, 0, 2, 1)]
    check(small == expected, "secant exceptions")
    for lo, hi, total, target in ((-4, 1, -7, 3), (-5, 0, -9, 2)):
        maxsec = max(sum(max(u + 1, 0) for u in a)
                     for a in itertools.combinations_with_replacement(range(lo, hi + 1), 4) if sum(a) == total)
        check(maxsec == target, "fixed line fibers")
    if "--table" in sys.argv:
        for r in rows:
            tag = "printed" if r in claimed else "not-printed"
            print(*r, tag, "realizable" if r in corrected else "not-classified" if not r[1] else "excluded")


def exponential(t, degree):
    a = [P(1)]
    for n in range(1, degree + 1):
        z = sum((a[n - k] * k * c for k, c in t.items() if k <= n), P())
        a.append(z * F(1, n))
    return a


def coefficient(t, f, n):
    a = exponential(t, n)
    return sum((v * a[n - j] for j, v in f.items() if j <= n), P())


def cech():
    t, r, z, d, v0, v2, v4 = V[:7]
    times = {1: t, 3: r}
    fa = {0: P(1), 2: z, 4: d}
    for j in range(5, 10):
        value = -coefficient(times, fa, j)
        if j % 2:
            times[j] = value
        else:
            fa[j] = value
        check(coefficient(times, fa, j) == 0, "upper cancellation")
    fb = {0: v0, 2: v2, 4: v4}
    for j in (6, 8):
        fb[j] = -coefficient(times, fb, j)
        check(coefficient(times, fb, j) == 0, "blue cancellation")
    s = r - t ** 3 * F(1, 3)
    b = z + t ** 2 * F(1, 2)
    c = d + s * t + t ** 2 * b * F(1, 2) + t ** 4 * F(1, 8)
    e = t ** 2 * F(1, 2) - b
    f = s * t + t ** 4 * F(3, 8) - t ** 2 * b * F(1, 2) + b ** 2 - c
    w2, w4 = v2 + e * v0, v4 + e * v2 + f * v0
    g1, g2 = coefficient(times, fb, 7), coefficient(times, fb, 9)
    check(g1 == s * w4 - t * c * w2, "upper first")
    check(g2 + b * g1 == -c * (t * w4 + (s + t * b) * w2), "upper second")
    check(v4 == (w4 - e * w2 + (e ** 2 - f) * v0), "unipotent inverse")
    # Finite order coefficients on the two affine opens: cosh and sinh satisfy norm one.
    mod = V[7]
    for j in range(1, 6):
        even = sum((F(1, math.factorial(2 * k) * math.factorial(2 * (j - k))) for k in range(j + 1)), F())
        odd = sum((F(1, math.factorial(2 * k + 1) * math.factorial(2 * (j - k) - 1))
                   for k in range(j)), F())
        check(mod ** j * (even - odd) == 0, "affine norm")
    check(set(range(-8, 2)) - set(range(-8, -5)) - set(range(0, 2)) == set(range(-5, 0)), "odd classes")


def rem(poly, b, d):
    out = list(poly)
    for j in reversed(range(2, len(out))):
        q = out[j]
        out[j - 1] -= b * q
        out[j - 2] -= d * q
    return out[:2]


def torus(a, s, b, d, l, w):
    return s * w - a * d * l, -d * (a * w + (s + a * b) * l)


def divisors():
    a, c, b, d, k, m, l, u, j = V
    # x times V times (k U plus l x plus m).
    q = [k * d + m, k * b + l, k]
    prod = [P() for _ in range(5)]
    for i, h in enumerate(q):
        prod[i + 1] += c * h
        prod[i + 2] += a * h
    c0, c1 = rem(prod, b, d)
    one, two = torus(a, c - a * b, b, d, l, m - b * l)
    check((c1, c0) == (one, two), "exact divisor charts")
    for args, prod2 in [
            ((a, u * d * a, b, d, u * j, j), -a * j * d * (u ** 2 * d + u * b + 1)),
            ((a, u * a, b, j * u, l, j * l), -l * a * u * j * (u + j + b)),
            ((u * c, c, b, d, l, u * d * l), -l * c * d * (u ** 2 * d + u * b + 1))]:
        check(torus(*args) == (0, prod2), "small resolution")
    # t times (l t squared plus m) at a marked ramified fibre.
    c0, c1 = rem([0, m, 0, l], a, d)
    check((c0, c1) == (l * a * d, m + l * (a ** 2 - d)), "marked ramification")
    check(rem([m, 0, l], a, d) == [m - l * d, -l * a], "unmarked ramification")
    check(a * (l * a - l * c) == l * a * (a - c), "marked split")
    check((a + c) * l - c * l == a * l, "unmarked split")
    check(F(1, 3) - (1 - b) * F(1, 2) + (1 - 3 * b) * F(1, 6) == 0, "printed cancellation")
    def det(mat):
        (p, q, r), (s, t, w), (x, y, z) = mat
        return p * (t * z - w * y) - q * (s * z - w * x) + r * (s * y - t * x)
    check(det([[1, 0, 0], [0, 1, 1], [1, 1, 0]]) == -1, "split cubic")
    check(det([[1, 0, 0], [0, 1, 0], [0, 1, 1]]) == 1, "branch cubic")
    w, e, z, p = u * k - j, k, c, a
    check(w * (w - u * e) - z * e ** 2 == -w * j - z * e ** 2, "unfrozen direction")
    for v, expected in [((a, c, l, u * l), c * (1 - b * u)),
                        ((a, -a * u, u * l, l), -a * u * (u - b))]:
        p1, p2, r0, r1 = v
        check(p2 * (r0 - b * r1) == l * expected, "moving root")
    for r0, r1, p1, p2, expected in [
            (l, u * l, -u * c, c, c * (1 - b * u + d * u ** 2)),
            (u * l, l, a, -a * u, -a * (u ** 2 - b * u + d))]:
        check(p1 * r0 + p2 * r1 == 0, "eliminate first row")
        check(-p1 * d * r1 + p2 * (r0 - b * r1) == l * expected, "quadratic pullback")
    for weights, degrees in [((1, 3, 2, 4, 2, 4), (7, 9)), ((1, 2, 1, 2, 1, 2), (4, 5))]:
        for form, degree in zip(torus(*V[:6]), degrees):
            check({sum(u * w for u, w in zip(k, weights)) for k in form.c} == {degree}, "weighted degrees")
    check(c * (1 - b * u + d * u ** 2) == c - c * b * u + c * d * u ** 2, "quadratic first")
    check(-a * (u ** 2 - b * u + d) == -a * d - a * u * (u - b), "quadratic second")


MUT = [
    ("if size <= 2 * (4 - d)", "if size < 2 * (4 - d)"),
    ("(-5, 0, -9, 2)", "(-5, 0, -9, 3)"),
    ("(1, 2, 1, 2, 1, 2), (4, 5)", "(1, 2, 1, 2, 1, 2), (4, 6)"),
    ("-p1 * d * r1 + p2", "p1 * d * r1 + p2"),
    ("5 - d + h, k", "4 - d + h, k"),
    ("m - rho + h))", "m + rho + h))"),
    ("(2, 1, -3, -3)", "(2, 2, -3, -3)"),
    ("y ** 2 - x ** 12 - 1", "y ** 2 - x ** 12 + 1"),
    ("a[n - k] * k * c", "a[n - k] * c"),
    ("fa[j] = value", "fa[j] = -value"),
    ("fb[j] = -coefficient", "fb[j] = coefficient"),
    ("r - t ** 3 * F(1, 3)", "r + t ** 3 * F(1, 3)"),
    ("t ** 4 * F(3, 8)", "t ** 4 * F(1, 8)"),
    ("prod[i + 1] += c", "prod[i + 1] -= c"),
    ("out[j - 2] -= d", "out[j - 2] += d"),
    ("(u + j + b)", "(u - j + b)"),
    ("u * d * l), -l", "u * b * l), -l"),
    ("rem([0, m, 0, l]", "rem([0, m, 0, -l]"),
    ("rem([m, 0, l]", "rem([m, 0, -l]"),
    ("(1 - 3 * b)", "(1 + 3 * b)"),
    ("w, e, z, p = u * k - j", "w, e, z, p = u * k + j"),
    ("c * (1 - b * u)", "c * (1 + b * u)"),
    ("== c - c * b * u", "== c + c * b * u"),
    ("== -a * d - a * u", "== -a * d + a * u"),
]


def mutate(path):
    src = path.read_bytes().decode("utf-8")
    front, tail = src.split("\nMUT = [", 1)
    with tempfile.TemporaryDirectory() as tmp:
        file = Path(os.path.join(tmp, "changed.py"))
        for old, new in MUT:
            check(front.count(old) == 1, "unique mutation: " + old)
            file.write_bytes((front.replace(old, new) + "\nMUT = [" + tail).encode("utf-8"))
            for mode in ([], ["-O"]):
                args = [sys.executable, "-B", "-S"] + mode + [str(file)]
                res = subprocess.run(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
                check(res.returncode != 0 and b"ValueError:" in res.stderr, "survivor: " + old)
    print("physical mutants killed in both modes:", len(MUT))


if __name__ == "__main__":
    path = Path(__file__)
    raw = path.read_bytes()
    check(b"\r" not in raw and raw.endswith(b"\n"), "line endings")
    check(max(map(len, raw.decode("utf-8").splitlines())) <= 115, "width")
    tree = ast.parse(raw)
    check(not any(isinstance(n, (ast.Div, ast.Assert)) for n in ast.walk(tree)), "syntax")
    ranks()
    cech()
    divisors()
    print("Exact algebra passed; the forty-row stability classification fails.")
    if "--mutate" in sys.argv:
        mutate(path)
