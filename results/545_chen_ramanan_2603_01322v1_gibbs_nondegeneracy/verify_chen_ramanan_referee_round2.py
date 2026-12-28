"""Independent closed-interval referee checks; no external packages or manuscript code."""
import ast
import functools
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from pathlib import Path

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")

class Failure(Exception):
    pass


def check(label, value):
    if not value:
        raise Failure(label)


class I:
    def __init__(self, a, b=None):
        self.lo = F(a)
        self.hi = F(a if b is None else b)
        check("ordered interval", self.lo <= self.hi)

    def __add__(self, other):
        other = iv(other)
        return I(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-iv(other))

    def __rsub__(self, other):
        return iv(other) + (-self)

    def __mul__(self, other):
        other = iv(other)
        v = [a * b for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return I(min(v), max(v))

    __rmul__ = __mul__


def iv(x):
    return x if isinstance(x, I) else I(x)


def series(x):
    # x in [1,2]. Tail of 2*atanh(z) after N terms <= 2*z^(2*N+1)/((2*N+1)*(1-z*z)).
    z = F(x - 1, x + 1)
    z2 = z * z
    term = z
    val = F(0)
    nterms = 17
    for j in range(nterms):
        val += F(2 * term, 2 * j + 1)
        term *= z2
    tail = F(2 * term, (2 * nterms + 1) * (1 - z2))
    return I(val, val + tail)


LOG2 = series(F(2))


@functools.lru_cache(None)
def lg(x):
    x = F(x)
    check("positive log argument", x > 0)
    k = 0
    while x < 1:
        x *= 2
        k -= 1
    while x >= 2:
        x *= F(1, 2)
        k += 1
    return series(x) + k * LOG2


def h(parts):
    check("probabilities", sum(parts) == 1 and min(parts) >= 0)
    return -sum((x * lg(x) for x in parts if x), I(0))


def hb(s):
    return h((s, 1 - s))


def gap(k, s, t):
    joint = (1 - s - t, t, t, s - t)
    return (k - 1) * hb(s) - F(k, 2) * h(joint) + s * LOG2


def grouped(w):
    return (1 + w) * h((F(w, 1 + w), F(w, 1 + w), F(1 - w, 1 + w)))


def leading(k, w):
    return k - 1 - F(k, 2) * (1 + w)


def box_value(l, r):
    return 4 * hb(r) + l * LOG2 - F(5, 2) * (hb(F(8, 7) * l) + r * grouped(F(1, 7)))


def exact_ray(k, w, s, u):
    t = w * (s - u)
    cells = (1 - s - t, t, t, s - t)
    vel = (-1 - w, w, w, 1 - w)
    # Differentiate generic x log x by the chain rule, keeping all four coordinates.
    d = (k - 1) * (lg(1 - s) - lg(s)) + F(k, 2) * sum((v * lg(p) for v, p in zip(vel, cells)), I(0))
    dd = (1 - k) * (F(1, s) + F(1, 1 - s)) + F(k, 2) * sum(F(v * v, p) for v, p in zip(vel, cells))
    return d + lg(2), dd


def r_formula(k, w, s, u):
    a, b = 1 + w, 1 - w
    t = w * (s - u)
    aa = 1 - a * s + w * u
    bb = b * s + w * u
    lin = -a * lg(aa) + 2 * w * lg(t) + b * lg(bb)
    first = (k - 1) * lg(F(1 - s, s)) + F(k, 2) * lin + LOG2
    pos = F(a * a, aa) + F(2 * w, s - u) + F(b * b, bb)
    second = -F(k - 1, s * (1 - s)) + F(k, 2) * pos
    return first, second


def g_ratio(s):
    return F(32 * (1 - s)**4, s * (5 - 6 * s)**3)


def g_curve(s):
    return F(9 * s - 5, s * (1 - s) * (5 - 6 * s))


def g_print(s):
    return F((1 - s)**4, 8 * s * (5 - 6 * s)**3)


def prod_ratio():
    return F(8, 5)**4 * F(1, 5)


def outward(slope, delta):
    eps = F(2 * delta, slope)
    return eps, slope * eps


def orbit_transfer(delta, h1, h2):
    return F(-delta, h1 - h2)


def dircoef(k, t, b, g):
    return -t + (F(k, 2) - 1) * b - F(k, 2) * g


def lift(coarse, blocks, prior):
    masses = [sum(q for q, b in zip(prior, blocks) if b == i) for i in range(len(coarse))]
    inner = [F(q, masses[b]) for q, b in zip(prior, blocks)]
    return [[coarse[i][j] * inner[x] * inner[y] for y, j in enumerate(blocks)] for x, i in enumerate(blocks)]


def rate(k, mat, prior):
    p = [sum(row) for row in mat]
    return (k - 1) * h(p) - F(k, 2) * h(sum(mat, [])) - sum((v * lg(x) for v, x in zip(p, prior)), I(0))


def small(c, tol=F(1, 10**12)):
    return -tol < c.lo <= c.hi < tol


def decimal_box(x, places=6):
    unit = 10**places
    return (x.lo * unit).__floor__(), (x.hi * unit).__ceil__()


def formal_product(terms):
    # A rational linear form in logs vanishes if every prime-log coefficient vanishes.
    coeffs = {}
    for key, arg in terms:
        q = F(arg)
        for n, sign in ((q.numerator, 1), (q.denominator, -1)):
            d = 2
            while d * d <= n:
                while n % d == 0:
                    coeffs[d] = coeffs.get(d, 0) + sign * key
                    n //= d
                d += 1
            if n > 1:
                coeffs[n] = coeffs.get(n, 0) + sign * key
    return {p: ex for p, ex in coeffs.items() if ex}


def exact_coefficients():
    for k, w, m, gamma, expected in [
        (3, F(1, 21), 7, F(1), {2: 16, 5: 10, 11: -11}),
        (5, F(1, 7), 14, F(23, 7), {2: -44, 3: 30}),
    ]:
        a = 1 + w
        # C(w) = a log(a) - (1-w) log(1-w) - 2w log(w).
        e = -F(k * m, 2)
        terms = [(m * gamma, 2), (e * a, a), (-e * (1 - w), 1 - w), (-2 * e * w, w)]
        check("formal prime coefficients", formal_product(terms) == expected)


def run_algebra():
    exact_coefficients()
    check("log calibration", F(69314718055994, 10**14) < LOG2.lo < LOG2.hi < F(69314718055995, 10**14))
    w = F(1, 21)
    l3 = LOG2 - F(3, 2) * grouped(w)
    lhs3 = 2**7 * 20**10
    rhs3 = 22**11
    check("cubic integers", (lhs3, rhs3) == (1310720000000000, 584318301411328))
    check("cubic log", small(7 * l3 - lg(F(lhs3, rhs3))) and l3.lo > 0)
    check("cubic leading", leading(3, w) == F(3, 7))
    s = F(7, 18)
    t = w * s
    check("cubic grouping", small(gap(3, s, t) - (2 * hb(s) - F(3, 2) * (hb(s + t) + s * grouped(w)) + s * LOG2)))
    w = F(1, 7)
    factor = F(23, 7)
    c5 = factor * LOG2 - F(5, 2) * grouped(w)
    lhs5 = 6**30
    rhs5 = 2**74
    check("five integers", lhs5 == 221073919720733357899776 and rhs5 == 18889465931478580854784)
    check("five powers", F(2**46 * 6**30, 8**40) == F(lhs5, rhs5) > 1)
    check("five log", small(14 * c5 - lg(F(lhs5, rhs5))) and c5.lo > 0)
    check("five coefficient", leading(5, w) == F(8, 7) and factor == 1 + 2 * leading(5, w))
    # Comparison of limiting thresholds at the two original independent priors.
    for k, aa, ab, bb, c, d, w, typical in [
        (3, 0, -100, 10, 0, 30, F(1, 21), -130), (5, 4, -5, 7, 20, 15, F(1, 7), F(5, 3))
    ]:
        check("typical", k * F(4 * aa + 4 * ab + bb, 9) == typical < c)
        check("range", k * min(aa, ab, bb) < c < k * max(aa, ab, bb))
        check("ray energy", (k * (bb - aa), F(bb - aa, bb + aa - 2 * ab)) == (d, w))
        delta = F(1, 100)
        eps, inc = outward(d, delta)
        check("strict both", eps < 1 and inc == 2 * delta and inc > max(eps * eps, delta))
        check("diagonal cost", small(gap(k, eps, 0) - ((F(k, 2) - 1) * hb(eps) + eps * LOG2)))
    check("affine rescale", [F(v - 1, 6) for v in (4, -5, 7)] == [F(1, 2), -1, 1])


def run_boxes():
    rows = []
    for j in range(50, 80):
        l, r = F(j, 100), F(j + 1, 100)
        check("box monotonic", F(1, 2) <= l < r <= F(4, 5) and F(8, 7) * r < 1 and F(1, 7) < 1 - r)
        val = box_value(l, r)
        check("box certificate", val.lo > F(70, 1000))
        rows.append(decimal_box(val))
    return rows


def run_erratum():
    q = F(4, 5)
    tie = prod_ratio()
    check("E6 exact", tie == F(4096, 3125) > 1 and small(5 * gap(5, q, F(4, 25)) - lg(tie)))
    check("E6 derivatives", g_ratio(q) == 8 and g_print(q) == F(1, 32))
    for j in range(1, 25):
        s = F(j, 30)
        d, dd = exact_ray(5, F(1, 5), s, 0)
        check("G derivative identities", dd == g_curve(s) and small(d - lg(g_ratio(s))))
    l, r = F(731, 1000), F(732, 1000)
    left = gap(5, l, F(l, 5))
    dl, dr = lg(g_ratio(l)), lg(g_ratio(r))
    check("G bracket", -F(1, 100) < dl.lo <= dl.hi < 0 < dr.lo)
    check("G tangent", left.lo > F(2, 1000) and (left + (r - l) * dl).lo > F(199, 100000))
    tiny = F(1, 10**6)
    witness = gap(5, tiny, F(tiny, 5))
    check("no uniform G floor", 0 < witness.lo <= witness.hi < F(199, 100000))
    # Uniform one-sided exclusion of slopes <= 1/4 at s <= 1/16.
    uniform = leading(5, F(1, 4)) * lg(16) + LOG2 - F(5, 2) * grouped(F(1, 4))
    check("uniform origin", uniform.lo > F(1, 10))
    return [decimal_box(v, 9) for v in (dl, dr, left, witness, uniform)]


def run_shifted():
    for k, w in ((3, F(1, 21)), (5, F(1, 7))):
        eta = F(1, 64)
        bound = F(k * w, eta)
        check("out convex", bound == (F(64, 7) if k == 3 else F(320, 7)) and bound > 2 * (k - 1))
        check("in convex", F(k * (1 - w), 2 * eta) > 2 * (k - 1))
        check("left divergence", k * w > 0)
        for j in range(1, 8):
            for u in (F(1, 4096), -F(1, 4096)):
                s = F(9 + j, 4096)
                direct, dd = exact_ray(k, w, s, u)
                printed, ddy = r_formula(k, w, s, u)
                check("R chain rule", small(direct - printed) and dd == ddy)
        # Certified nontrivial samples of both boundary layers. General argument is analytic.
        u = F(1, 2**104)
        s = (1 + eta) * u
        d, dd = r_formula(k, w, s, u)
        check("outer transition", d.lo > 0 and dd > 0)
        v = F(w * u, 1 - w)
        s = (1 + eta) * v
        d, dd = r_formula(k, w, s, -u)
        check("inner transition", d.lo > 0 and dd > 0 and w * (s + u) < s * (1 - s))
        s0 = F(1, 10000)
        u0 = F(s0 * (1 - s0), w) - s0
        v0 = F(w * u0, 1 - w)
        d, dd = r_formula(k, w, s0, -u0)
        check("inner product join", s0 - v0 == F(s0 * s0, 1 - w) and small(d - lg(F(2 * s0, 1 - s0))))
        check("inner join sign", v0 < s0 < (1 + eta) * v0 and d.hi < 0 < dd)


def run_fibres():
    prior = [F(1, 3)] * 3
    block = (0, 0, 1)
    for mat in ([[1, 0], [0, 0]], [[F(3, 4), 0], [0, F(1, 4)]], [[F(1, 2), F(1, 8)], [F(1, 8), F(1, 4)]]):
        a = lift(mat, block, prior)
        check("lift AA", a[0][0] == F(mat[0][0], 4))
        for i in range(2):
            for j in range(2):
                total = sum(a[x][y] for x in range(3) for y in range(3) if (block[x], block[y]) == (i, j))
                check("lift quotient", total == mat[i][j])
        check("lift cost", small(rate(3, a, prior) - rate(3, mat, [F(2, 3), F(1, 3)])))
        alt = [row[:] for row in a]
        # Correlate the two fine labels with fixed row sums and fixed coarse masses.
        z = F(1, 128)
        for x in (0, 1):
            for y in (0, 1):
                alt[x][y] += z if x == y else -z
        check("strict lifting", (rate(3, alt, prior) - rate(3, a, prior)).lo > 0)
        # Break the prior-proportional root split; keep product conditionals.
        bad = lift(mat, block, [F(1, 6), F(1, 2), F(1, 3)])
        check("strict vertex entropy", (rate(3, bad, prior) - rate(3, a, prior)).lo > 0)
    # All nonempty symmetric supports on a ternary alphabet, including pure off-diagonal supports.
    orbits = [(i, j) for i in range(3) for j in range(i, 3)]
    for mask in range(1, 2**len(orbits) - 1):
        present = set()
        for n, (i, j) in enumerate(orbits):
            if mask & (1 << n):
                present.update(((i, j), (j, i)))
        used = {x for x, y in present}
        seen = range(3)
        t = F(sum(x in used and y not in used for x in seen for y in seen), 9)
        b = F((3 - len(used))**2, 9)
        g = F(sum((x, y) not in present for x in used for y in used), 9)
        for k in (2, 3, 5):
            raw = (k - 1) * F(3 - len(used), 3) - F(k, 2) * F(9 - len(present), 9)
            check("direction identity", dircoef(k, t, b, g) == raw)
        check("degree two excludes", dircoef(2, t, b, g) == -t - g < 0)
    for h1, h2, delta in ((-5, 4, F(3, 701)), (10, -100, -F(9, 113))):
        z = orbit_transfer(delta, h1, h2)
        check("orbit repair", delta + z * h1 - z * h2 == 0)
    base = [F(1, 2), F(1, 2), F(0)]
    d = F(1, 17)
    clone = [base[0] * (1 - d), base[1], base[0] * d]
    mats = [[[x * y for y in vec] for x in vec] for vec in (base, clone)]
    check("independent clone", small(rate(3, mats[1], prior) - rate(3, mats[0], prior) + base[0] * hb(d)))


def suite():
    run_algebra()
    run_shifted()
    run_fibres()
    rr = run_erratum()
    rows = run_boxes()
    return rows, rr


# Each mutant replaces a unique entire executable source line, not a supplied numerical result.
# Tokens are assembled from comments-free exact source lines; diagnostic failures only count.
MUTANTS = [
    ("cubic power two", "lhs3 = 2**7 * 20**10", "2**7", "2**6"),
    ("cubic power twenty", "lhs3 = 2**7 * 20**10", "20**10", "20**9"),
    ("cubic denominator", "rhs3 = 22**11", "22**11", "22**12"),
    ("five numerator", "lhs5 = 6**30", "6**30", "6**29"),
    ("five denominator", "rhs5 = 2**74", "2**74", "2**75"),
    ("five coefficient", "factor = F(23, 7)", "23", "24"),
    ("cubic local entropy", "l3 = LOG2 - F(3, 2) * grouped(w)", "3, 2", "2, 3"),
    ("five local entropy", "c5 = factor * LOG2 - F(5, 2) * grouped(w)", "5, 2", "2, 5"),
    ("leading sign", "return k - 1 - F(k, 2) * (1 + w)", "1 + w", "1 - w"),
    ("outward only touches", "eps = F(2 * delta, slope)", "2 * delta", "delta"),
    ("outward scale", "return eps, slope * eps", "slope * eps", "2 * slope * eps"),
    ("near layer width", "eta = F(1, 64)", "64", "4"),
    ("R first marginal", "first = (k - 1) * lg(F(1 - s, s)) + F(k, 2) * lin + LOG2", "k - 1", "k + 1"),
    ("R A shift", "aa = 1 - a * s + w * u", "+ w", "- w"),
    ("R B shift", "bb = b * s + w * u", "+ w", "- w"),
    ("R log A", "lin = -a * lg(aa) + 2 * w * lg(t) + b * lg(bb)", "-a", "a"),
    ("R log t", "lin = -a * lg(aa) + 2 * w * lg(t) + b * lg(bb)", "2 * w", "w"),
    ("R log B", "lin = -a * lg(aa) + 2 * w * lg(t) + b * lg(bb)", "+ b", "- b"),
    ("R curvature AA", "pos = F(a * a, aa) + F(2 * w, s - u) + F(b * b, bb)", "a * a", "a"),
    ("R curvature AB", "pos = F(a * a, aa) + F(2 * w, s - u) + F(b * b, bb)", "2 * w", "w"),
    ("R curvature BB", "pos = F(a * a, aa) + F(2 * w, s - u) + F(b * b, bb)", "b * b", "b"),
    ("R curvature marginal", "second = -F(k - 1, s * (1 - s)) + F(k, 2) * pos", "-F(k - 1", "F(k - 1"),
    ("positive slope bracket", "return F(32 * (1 - s)**4, s * (5 - 6 * s)**3)", "32", "16"),
    ("G first denominator", "return F(32 * (1 - s)**4, s * (5 - 6 * s)**3)", "**3", "**2"),
    ("G curvature", "return F(9 * s - 5, s * (1 - s) * (5 - 6 * s))", "9 * s", "8 * s"),
    ("printed derivative", "return F((1 - s)**4, 8 * s * (5 - 6 * s)**3)", "8 * s", "4 * s"),
    ("product point", "return F(8, 5)**4 * F(1, 5)", "**4", "**3"),
    ("quotient marginal", "inner = [F(q, masses[b]) for q, b in zip(prior, blocks)]", "q, masses[b]", "q, 1"),
    ("degree crossing", "return -t + (F(k, 2) - 1) * b - F(k, 2) * g", "-t", "t"),
    ("degree double missing", "return -t + (F(k, 2) - 1) * b - F(k, 2) * g", "- 1", "+ 1"),
    ("degree internal edge", "return -t + (F(k, 2) - 1) * b - F(k, 2) * g", "- F(k, 2) * g", "+ F(k, 2) * g"),
    ("orbit sign", "return F(-delta, h1 - h2)", "-delta", "delta"),
    ("inward shift", "v0 = F(w * u0, 1 - w)", "1 - w", "1 + w"),
    ("entropy coefficient", "return (k - 1) * hb(s) - F(k, 2) * h(joint) + s * LOG2", "k - 1", "k"),
    ("box missing entropy", "return 4 * hb(r) + l * LOG2 - F(5, 2) * (hb(F(8, 7) * l) + r * grouped(F(1, 7)))",
     "4 * hb(r)", "3 * hb(r)"),
    ("box prior sign", "return 4 * hb(r) + l * LOG2 - F(5, 2) * (hb(F(8, 7) * l) + r * grouped(F(1, 7)))",
     "+ l * LOG2", "- l * LOG2"),
    ("critical ratio at KL", "return F(8, 5)**4 * F(1, 5)", "F(1, 5)", "F(1, 4)"),
]


def constraints():
    data = Path(__file__).read_bytes()
    source = data.decode("ascii")
    check("file gates", b"\r" not in data and data.endswith(b"\n") and not data.startswith(b"#" + b"!"))
    check("line width", max(map(len, source.splitlines())) <= 115)
    for n in ast.walk(ast.parse(source)):
        check("syntax", type(n).__name__ not in ("D" + "iv", "As" + "sert"))
        check("no inexact literals", not (isinstance(n, ast.Constant) and type(n.value).__name__ == "fl" + "oat"))
        check("no population count", not (isinstance(n, ast.Attribute) and n.attr == "bit_" + "count"))
    return source


def flags():
    return (int(sys.flags.dont_write_bytecode), int(sys.flags.no_site), sys.flags.optimize)


def run_mutants(source):
    mode = flags()
    args = (["-B"] if mode[0] else []) + (["-S"] if mode[1] else []) + ["-O"] * mode[2]
    expected = "MATH_FAIL " + str(mode) + " "
    with tempfile.TemporaryDirectory() as tmp:
        for n, (tag, target, old, new) in enumerate(MUTANTS):
            lines = source.splitlines()
            pos = [j for j, line in enumerate(lines) if line.strip() == target]
            check("single line " + tag, len(pos) == 1 and target.count(old) == 1)
            j = pos[0]
            lines[j] = lines[j].replace(old, new)
            path = Path(tmp, "case_%02d.py" % n)
            path.write_bytes(("\n".join(lines) + "\n").encode("ascii"))
            out = subprocess.run([sys.executable] + args + [str(path), "--child"], capture_output=True)
            check("survivor/crash " + tag, out.returncode == 17 and out.stdout.decode().startswith(expected))
            check("child stderr " + tag, not out.stderr)


def main():
    if sys.argv[1:] == ["--child"]:
        try:
            suite()
        except Failure as exc:
            print("MATH_FAIL", flags(), str(exc))
            return 17
        return 0
    source = constraints()
    rows, diagnostics = suite()
    run_mutants(source)
    print("Exact clean-room referee checks: PASS")
    print("Boxes: index = left endpoint * 100; bounds in millionths")
    for j, (low, high) in enumerate(rows, 50):
        print(j, low, high)
    print("G' left, G' right, G left, G tiny, uniform origin (billionths):", diagnostics)
    print("Physical one-line mutants killed: %d/%d" % (len(MUTANTS), len(MUTANTS)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
