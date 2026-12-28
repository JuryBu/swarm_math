"""Rational regression witnesses for the shear, chart, radial and lifting identities."""
import ast
import hashlib
import itertools
import math
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Rejection(Exception):
    pass


COUNT = 0


def eq(tag, actual, expected):
    global COUNT
    if actual != expected:
        raise Rejection(tag)
    COUNT += 1


def ratio(a, b):
    return F(a, b)


def mat(rows):
    return tuple(tuple(F(x) for x in row) for row in rows)


def square(n, fun):
    return mat([[fun(i, j) for j in range(n)] for i in range(n)])


def eye(n):
    return square(n, lambda i, j: int(i == j))


def transpose(a):
    return tuple(zip(*a))


def mul(a, b):
    n = len(a)
    return square(n, lambda i, j: sum(a[i][k] * b[k][j] for k in range(n)))


def add(a, b):
    return square(len(a), lambda i, j: a[i][j] + b[i][j])


def scale(c, a):
    return square(len(a), lambda i, j: c * a[i][j])


def pull(a, g):
    return mul(transpose(a), mul(g, a))  # @01


def tr(a):
    return sum(a[i][i] for i in range(len(a)))


def det(a):
    n = len(a)
    val = 0
    for p in itertools.permutations(range(n)):
        parity = sum(p[i] > p[j] for i in range(n) for j in range(i + 1, n))
        val += (-1) ** parity * math.prod(a[i][p[i]] for i in range(n))
    return val


def inv(a):
    n = len(a)
    z = det(a)
    def cof(i, j):
        minor = tuple(tuple(a[r][c] for c in range(n) if c != i) for r in range(n) if r != j)
        return ratio((-1) ** (i + j) * det(minor), z)
    return square(n, cof)


def unit(n, i, j, s):
    return square(n, lambda r, c: int(r == c) + s * int((r, c) == (i, j)))


def shearmetric(p):
    return mat(((1, p), (p, 1 + p * p)))  # @02


def relative_trace(c, p):
    return 2 + (p - c) ** 2  # @03


def loop_length_sq(c, j, k):
    return (j + c * k) ** 2 + k * k  # @04


def triangular_inverse(p):
    return unit(2, 0, 1, -p)  # @05


def mean_square(c, delta, moment):
    return c * c * (ratio(moment, delta) - 1)  # @06


def bump_peak():
    return F(30, 16)  # @07


def bump():
    return (0, 0, 30, -60, 30)  # @08


def polyint(coeff):
    return sum(ratio(a, j + 1) for j, a in enumerate(coeff))


def polyproduct(a, b):
    c = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            c[i + j] += ai * bj
    return tuple(c)


def horiz_bound(c, n):
    return ratio(4 * c * c, n * n)  # @09


def budget(m):
    return ratio((2 * m + 4) ** 2, 2 ** m)  # @10


def rank_map(i, w):
    return square(len(w), lambda r, c: int(r == c) + int(r == i) * w[c])  # @11


def rank_det(i, w):
    return 1 + w[i]  # @12


def rank_inv(i, w):
    return rank_map(i, tuple(ratio(-z, 1 + w[i]) for z in w))  # @13


def control(a, f, t, ai):
    return ratio(-a * f, 1 + t * f * ai)  # @14


def w_local(t, f, grad, a, slope, j):
    return tuple(t * (f * x + int(k == j) * a * slope) for k, x in enumerate(grad))  # @15


def lie(g, j, adv):
    return add(adv, add(mul(transpose(j), g), mul(g, j)))  # @16


def source_from(gdot, lieb):
    return add(gdot, lieb)  # @17


def g_pull_derivative(a, adot, g, material):
    left = mul(transpose(adot), mul(g, a))  # @18
    right = mul(transpose(a), mul(g, adot))  # @19
    return add(add(left, pull(a, material)), right)


def ebin(g, h):
    k = mul(inv(g), h)
    return tr(mul(k, k))  # @20


def jacobian_density(jac, rho):
    return abs(jac) * rho  # @21


def radial_raw(d, rp):
    return ratio(16 * rp * rp, d)  # @22


def we_weight(d, lam):
    return ratio(d * lam, 4)  # @23


def lift_source(d, f, g):
    return scale(ratio(2 * f, d), g)  # @24


def q_deriv(q, trace):
    return ratio(q * trace, 4)  # @25


def cs_radius(d, kval):
    return ratio(d * kval, 16)  # @26


def cutoff_level(d):
    return F(4, d)  # @27


def velocity_multiplier(q):
    return ratio(1, q * q)  # @28


def upper(a):
    return unit(2, 0, 1, a)


def lower(a):
    return unit(2, 1, 0, a)


def diag_word(u, z):
    a = upper(u - 1)  # @29
    b = lower(z)  # @30
    c = upper(ratio(1, u) - 1)  # @31
    d = lower(-z * u)  # @32
    return mul(mul(a, b), mul(c, d))


def log_jet(cmat, factors, rates):
    d = len(factors)
    g = pull(cmat, square(d, lambda i, j: int(i == j) * factors[i]))
    h = pull(cmat, square(d, lambda i, j: int(i == j) * rates[i] * factors[i]))  # @33
    return g, h


def flow_part(cmat, j):
    return mul(j, cmat)  # @34


def square_derivative(a, g):
    return mul(transpose(a), mul(g, a))


def radial_repair(c, width, r, m2):
    return ratio(2 * (r * c) ** 2 * m2, width)  # @35


def shear_tangent(p, speed):
    return scale(speed, mat(((0, 1), (1, 2 * p))))  # @36


def torus():
    c = F(1, 2)
    eq("pull convention", pull(upper(1), eye(2)), mat(((1, 1), (1, 2))))
    for p in (F(-5, 3), F(0), F(2, 7), c, F(21, 4)):
        q = shearmetric(p)
        eq("gram", q, square_derivative(upper(p), eye(2)))
        eq("area", det(q), 1)
        eq("elementary vertical shape speed", ebin(q, shear_tangent(p, F(2, 3))), F(8, 9))
        eq("shear inverse", mul(upper(p), triangular_inverse(p)), eye(2))
        k = shearmetric(c)
        eq("relative trace", relative_trace(c, p), tr(mul(inv(k), q)))
        eq("trace lower equality", relative_trace(c, p) == 2, p == c)
        eq("trace lower", relative_trace(c, p) >= 2, True)
    for s, want in ((0, 4), (c, 2)):
        lengths = []
        for j, k in itertools.product(range(-3, 4), repeat=2):
            g = shearmetric(s)
            vec = (j, k)
            energy = sum(vec[i] * g[i][l] * vec[l] for i in range(2) for l in range(2))
            eq("loop length", loop_length_sq(s, j, k), energy)
            lengths.append(energy)
        eq("oriented systoles", lengths.count(1), want)
    b = bump()
    eq("C1 polynomial bump mass", polyint(b), 1)
    eq("C1 polynomial bump end", sum(b), 0)
    eq("C1 polynomial peak", bump_peak(), sum(a * F(1, 2) ** k for k, a in enumerate(b)))
    m2 = polyint(polyproduct(b, b))
    eq("C1 polynomial moment", m2, F(10, 7))
    for n in (3, 5, 7, 16, 100):
        delta = F(1, n)
        p = tuple(c * (int(k == 0) - n * a) for k, a in enumerate(b))
        eq("period zero mean", c * (1 - delta) + delta * polyint(p), 0)
        exact = (1 - delta) * c * c + delta * polyint(polyproduct(p, p))
        eq("thin return variance", mean_square(c, delta, m2), exact)
        err = tuple(c * n * x for x in b)
        integrated = 2 * delta ** 3 * polyint(polyproduct(err, err))
        eq("compressed repair", radial_repair(c, delta, delta, m2), integrated)
        eq("linear thin set rate", integrated, 2 * c ** 2 * m2 * delta)
        eq("transport scale", horiz_bound(c, n), (ratio(2 * c, n)) ** 2)
    for m in range(5, 22):
        eq("dyadic log envelope", budget(m) * (2 ** m), (2 * m + 4) * (2 * m + 4))
        eq("dyadic decay", 4 * budget(m + 1) < 3 * budget(m), True)


def chart():
    for d in (2, 3):
        for i in range(d):
            j = (i + 1) % d
            for t, f, slope in ((F(2, 3), F(1, 7), F(-11)), (F(3, 7), F(-1, 9), 1)):
                grad = tuple(F(k + 1, 3) for k in range(d))
                a = F(7, 4)
                w = w_local(t, f, grad, a, slope, j)
                w0 = tuple(t * f * z + (t * a * slope if k == j else 0) for k, z in enumerate(grad))
                eq("localized differentiation", w, w0)
                J = rank_map(i, w)
                ref = square(d, lambda r, k: int(r == k) + (w0[k] if r == i else 0))
                eq("rank one derivative", J, ref)
                eq("jacobian independence", rank_det(i, w), det(ref))
                eq("jacobian formula", det(J), 1 + t * f * grad[i])
                eq("rank one inverse", mul(ref, rank_inv(i, w)), eye(d))
                v = control(a, f, t, grad[i])
                col = tuple(v * J[k][i] for k in range(d))
                eq("Eulerian anchor", col, tuple(-a * f if k == i else 0 for k in range(d)))
                eq("relative volume", jacobian_density(det(ref), F(3, 2)) ** 2,
                   det(pull(ref, square(d, lambda r, k: (F(9, 4) if r == 0 else 1) * int(r == k)))))
    for u, z in ((F(3, 2), 1), (F(7, 3), 1), (F(1), F(5, 9)), (F(1), 0)):
        eq("compact diagonal word", diag_word(u, z), mat(((u, 0), (0, ratio(1, u)))))
    cmat = mat(((1, 2, 0), (0, 1, 1), (0, 0, 1)))
    c2 = mat(((1, 0, 1), (2, 1, 2), (0, 0, 1)))
    g = mat(((2, 1, 0), (1, 4, 0), (0, 0, 3)))
    w = mat(((2, 1, 4), (1, 3, 1), (4, 1, 0)))
    eq("sequential gauge order", pull(c2, pull(cmat, g)), pull(mul(cmat, c2), g))
    eq("trace covariance", ebin(pull(cmat, g), pull(cmat, w)), ebin(g, w))
    eq("Gram action check", ebin(eye(2), mat(((2, 1), (1, 3)))), 15)
    for d, c in ((2, mat(((1, 2), (0, 1)))), (3, cmat)):
        rates = (1, -1) + (0,) * (d - 2)
        for s in range(-3, 4):
            factors = tuple(F(2) ** (r * s) for r in rates)
            g, h = log_jet(c, factors, rates)
            eq("constant density logarithmic interpolation", det(g), 1)
            eq("diagonal log tangent", h, square_derivative(c, square(d, lambda i, j:
               int(i == j) * rates[i] * factors[i])))
            eq("constant log speed in log(2) units", ebin(g, h), 2)
            eq("tracefree log tangent", tr(mul(inv(g), h)), 0)


def differential():
    a = mat(((2, 1), (1, 1)))
    j = mat(((2, -1), (3, 1)))
    g = mat(((2, 1), (1, 3)))
    adv = mat(((1, 2), (2, 0)))
    gdot = mat(((4, -1), (-1, 2)))
    adot0 = mul(j, a)
    eq("Jacobian trajectory", flow_part(a, j), adot0)
    lieb0 = add(add(mul(transpose(j), g), mul(g, j)), adv)
    eq("Lie product rule", lie(g, j, adv), lieb0)
    h = source_from(gdot, lieb0)
    eq("source sign", h, add(lieb0, gdot))
    eq("material pullback equality", g_pull_derivative(a, adot0, g, add(adv, gdot)), pull(a, h))
    for d in (1, 2, 3, 4, 7):
        g = square(d, lambda i, j: int(i == j) * (i + 1))
        lam, f = F(5, 4), F(-3, 5)
        eq("isotropic lift", lift_source(d, f, g), scale(F(-6, 5 * d), g))
        eq("reaction scale", we_weight(d, lam) * d * ratio(2 * f, d) ** 2, lam * f * f)
        for r, rp in ((F(1, 2), F(-3, 4)), (F(3, 5), F(2, 7))):
            rate = ratio(4 * rp, d * r)
            eq("radial volume", radial_raw(d, rp), d * rate * rate * r * r)
            eq("square-root volume derivative", q_deriv(r, d * rate), rp)
            eq("sharp radial Cauchy bound", cs_radius(d, radial_raw(d, rp)), rp * rp)
        eq("radius good-set threshold", cs_radius(d, cutoff_level(d)), F(1, 4))
    for q in (F(1, 2), F(2, 3), F(3, 2), F(7, 4)):
        eq("transport comparison", velocity_multiplier(q) * q ** 2, 1)
        eq("transport factor four", velocity_multiplier(q) <= 4, True)
    eq("orientation absolute Jacobian", jacobian_density(-3, F(1, 2)), F(3, 2))


MUT = (
    ("transpose(a), mul(g, a)", "a, mul(g, transpose(a))"),
    ("1 + p * p", "1 - p * p"),
    ("(p - c)", "(p + c)"),
    ("j + c * k", "j - c * k"),
    ("1, -p", "1, p"),
    ("delta) - 1", "delta) + 1"),
    ("30, 16", "30, 8"),
    ("-60", "-50"),
    ("n * n", "n + n"),
    ("2 ** m", "2 ** (m + 1)"),
    ("r == i", "c == i"),
    ("1 + w[i]", "1 - w[i]"),
    ("ratio(-z,", "ratio(z,"),
    ("ratio(-a", "ratio(a"),
    ("k == j", "k != j"),
    ("mul(transpose(j), g)", "mul(j, g)"),
    ("add(gdot, lieb)", "add(gdot, scale(-1, lieb))"),
    ("transpose(adot), mul(g, a)", "transpose(a), mul(g, a)"),
    ("mul(g, adot)", "mul(g, a)"),
    ("tr(mul(k, k))", "tr(k) ** 2"),
    ("abs(jac)", "jac"),
    ("16 * rp", "4 * rp"),
    ("lam, 4", "lam, 2"),
    ("2 * f, d", "f, d"),
    ("trace, 4", "trace, 2"),
    ("kval, 16", "kval, 8"),
    ("F(4, d)", "F(8, d)"),
    ("q * q", "q"),
    ("u - 1", "1 - u"),
    ("lower(z)", "lower(-z)"),
    ("u) - 1", "u) + 1"),
    ("-z * u", "-z"),
    ("rates[i] * factors[i]", "rates[i] + factors[i]"),
    ("mul(j, cmat)", "mul(cmat, j)"),
    ("(r * c) ** 2", "r * c ** 2"),
    ("2 * p", "p"),
)


def core():
    torus()
    chart()
    differential()


def audit_source(b):
    s = b.decode("ascii")
    eq("LF line endings", "\r" in s, False)
    eq("no shebang", s.startswith(chr(35) + "!"), False)
    eq("width", max(map(len, s.splitlines())) <= 115, True)
    banned = {"D" + "iv", "As" + "sert"}
    eq("syntax subset", any(type(x).__name__ in banned for x in ast.walk(ast.parse(s))), False)
    eq("integer constants", any(isinstance(x, ast.Constant) and type(x.value).__name__ == "fl" + "oat"
                                for x in ast.walk(ast.parse(s))), False)
    return s


def mutate(source):
    lines = source.splitlines(True)
    child_runs = 0
    with tempfile.TemporaryDirectory() as td:
        for n, (old, new) in enumerate(MUT, 1):
            found = [k for k, line in enumerate(lines) if line.rstrip().endswith("# @%02d" % n)]
            eq("unique code site", len(found), 1)
            k = found[0]
            eq("unique code fragment", lines[k].count(old), 1)
            altered = list(lines)
            altered[k] = lines[k].replace(old, new, 1)
            eq("one physical change", sum(x != y for x, y in zip(lines, altered)), 1)
            p = Path(td, "case_%02d.py" % n)
            p.write_bytes("".join(altered).encode("ascii"))
            for opts in ([], ["-O"]):
                cmd = [sys.executable, "-B", "-S"] + opts + [os.fspath(p), "case"]
                r = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)
                eq("semantic refusal %02d" % n, r.returncode, 19)
                eq("diagnosis %02d" % n, r.stdout.startswith(b"REJECT:"), True)
                eq("silent stderr %02d" % n, r.stderr, b"")
                child_runs += 1
    return child_runs


def main():
    core()
    if sys.argv[1:] == ["case"]:
        return 0
    eq("default invocation", sys.argv[1:], [])
    ncore = COUNT - 1
    b = Path(__file__).read_bytes()
    runs = mutate(audit_source(b))
    print("OK exact=%d single_line_mutants=%d semantic_refusals=%d" % (ncore, len(MUT), runs))
    print("source_sha256=" + hashlib.sha256(b).hexdigest())
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Rejection as exc:
        print("REJECT:" + str(exc))
        sys.exit(19)
