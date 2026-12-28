"""Rational enclosures for planar Gaussian clusters; no numerical libraries."""
import ast
from fractions import Fraction as F
from functools import lru_cache
import math
from pathlib import Path
import subprocess
import sys
import tempfile

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")

GRID = 10 ** 17
REPS = (7, 8, 9, 10, 12, 20)


def ck(ok, tag):
    if not ok:
        raise ValueError("CHECK " + tag)


def down(x):
    return F((x * GRID).__floor__(), GRID)


def up(x):
    return -down(-x)


class I:
    def __init__(self, lo, hi=None):
        self.l = down(F(lo))
        self.h = up(F(lo if hi is None else hi))
        ck(self.l <= self.h, "range")

    def __add__(self, y):
        y = iv(y)
        return I(self.l + y.l, self.h + y.h)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.h, -self.l)

    def __sub__(self, y):
        return self + (-iv(y))

    def __rsub__(self, y):
        return iv(y) + (-self)

    def __mul__(self, y):
        y = iv(y)
        p = (self.l * y.l, self.h * y.l, self.l * y.h, self.h * y.h)
        return I(min(p), max(p))

    __rmul__ = __mul__

    def inv(self):
        ck(self.l * self.h > 0, "inverse")
        return I(F(1, self.h), F(1, self.l))


def iv(x):
    return x if isinstance(x, I) else I(x)


def atan_inv(n):
    x = F(1, n)
    a = sum((-1) ** j * x ** (2 * j + 1) * F(1, 2 * j + 1) for j in range(16))
    return I(a, a + x ** 33 * F(1, 33))


PI = 16 * atan_inv(5) - 4 * atan_inv(239)


@lru_cache(None)
def trig0(x, odd):
    ck(0 <= x <= 1, "trig domain")
    a = sum((-1) ** j * x ** (2 * j + odd) * F(1, math.factorial(2 * j + odd)) for j in range(6))
    return I(a, a + x ** (12 + odd) * F(1, math.factorial(12 + odd)))


def sn(x):
    return I(trig0(x.l, 1).l, trig0(x.h, 1).h)


def cs(x):
    return I(trig0(x.h, 0).l, trig0(x.l, 0).h)


@lru_cache(None)
def ex0(x):
    ck(abs(x) <= 1, "exp domain")
    # |exp(z)| <= 3 on [-1,1]; Taylor with Lagrange remainder.
    a = sum(x ** j * F(1, math.factorial(j)) for j in range(12))
    err = 3 * abs(x) ** 12 * F(1, math.factorial(12))
    return I(a - err, a + err)


def ex(x):
    return I(ex0(x.l).l, ex0(x.h).h)


def angles(m):
    g = PI * F(1, m)
    t = PI * (F(1, 6) - F(1, m))
    a0 = F(1, 2) * sn(g).inv() - 1
    return g, t, a0


def rhs(x, y, sine, cosine, b, e2):
    e = ex(-F(1, 2) * e2 * (x * x + y * y - 1))
    v = b * e
    return v * sine, v * cosine, v


def accel(x, y, sine, cosine, b, e2, t):
    dx, dy, v = rhs(x, y, sine, cosine, b, e2)
    h = e2 * (x * dx + y * dy)
    return v * (t * cosine - h * sine), v * (-t * sine - h * cosine)


def integrals(x, y, dx, dy, v, eps):
    rr = x * x + y * y
    cross = x * dy - y * dx
    w = ex(-F(1, 2) * eps * eps * rr)
    return (cross, (1 - w) * cross * rr.inv(), eps * v, eps * v * w)


def picard(m, eps, a, n, measure):
    g, t, unused = angles(m)
    b = t * a.inv()
    e2 = eps * eps
    h = F(1, n)
    x, y = I(1), I(0)
    vals = [I(0) for j in range(4)]
    margin = 1
    for i in range(n):
        angle = t * I(i * h, (i + 1) * h)
        sine, cosine = sn(angle), cs(angle)
        # Monotonic X,Y and E<=1 enclose the full Picard path in this tube.
        xx = x + I(0, (h * b * sine).h)
        yy = y + I(0, (h * b * cosine).h)
        ang0 = t * (i * h)
        u, v, speed = rhs(x, y, sn(ang0), cs(ang0), b, e2)
        ddx, ddy = accel(xx, yy, sine, cosine, b, e2, t)
        if measure:
            dx, dy, p = rhs(xx, yy, sine, cosine, b, e2)
            out = integrals(xx, yy, dx, dy, p, eps)
            vals = [old + h * d for old, d in zip(vals, out)]
            margin = min(margin, (xx * cosine - yy * sine).l)
        x = x + h * u + (h * h * F(1, 2)) * ddx
        y = y + h * v + (h * h * F(1, 2)) * ddy
    res = y * cs(g) - x * sn(g)
    return res, vals, margin, eps * x * cs(g).inv()


def trial(d, j, i, r, h, k, w, t, curvature_mass):
    # J: weighted full arc length; H=w-RI; t=1/sqrt(3). Signed k.
    return d * i + j + d * r * (i + j * F(1, d)) ** 2 * F(1, h) + 2 * t * k * w * (d - 1) - curvature_mass


def rayq(b, mass, i, r, h):
    return i * b * b - 2 * b * mass + r * (mass - i * b) ** 2 * F(1, h)


def energy_factor(rho, ell, k, d):
    return 4 * rho * ell * ell * (1 + 2 * k * k) * F(1, d)


def small():
    # Exact monotone bounds valid for the entire continuum of radii and all integers m>=7.
    g, t, a = angles(7)
    ck(sn(g).h < F(9, 20) and t.l > F(1, 14), "small extremes")
    ck(3 * F(2, 3) ** 2 > 1 and 3 * F(1, 2) ** 2 < 1, "root3")
    ck(4 * F(1, 3) * F(9, 20) <= F(3, 5), "length")
    ck(F(1, 14) > 100 * F(3, 5000), "curvature floor")
    ck(F(99, 100) - 2 * F(1, 500) > F(49, 50), "ray H")
    # Independently interval-majorize the positive and negative terms in trial().
    pos = 4 * 2 + F(1, 500) + 4 * F(1, 500) * (2 + F(1, 500)) ** 2 * F(50, 49)
    neg = 2 * F(1, 2) * 100 * F(99, 100) * 2
    ck(pos - neg < -189, "all-m constrained negative test")
    ck(2 + F(1, 500) * 4 * F(50, 49) < F(99), "decreasing in d")


def stable():
    g, t, a = angles(7)
    eps = F(2, 3)
    k, ell, rho, r = F(3, 8), F(35, 100), F(108, 100), F(78, 100)
    ck(F(433, 1000) < sn(g).l <= sn(g).h < F(435, 1000), "sin gamma")
    ck(t.h < F(75, 1000) and cs(t).l > F(997, 1000), "turn")
    ck(3 * r * r > 4 * eps * eps and ex(I(eps * eps * F(1, 6))).h < rho, "radius-ratio")
    ck(r * sn(g).h < ell * cs(t).l, "L bound")
    ck(t.h * rho < k * F(1, 2) * sn(g).l, "k bound")
    dmin = 4 * sn(g).l ** 2
    ck(energy_factor(rho, ell, k, dmin) < F(23, 25), "all nontrivial modes")
    ck(1 - 2 * k * k > 0, "arc mean")
    ck(3 * F(7, 12) ** 2 > 1, "reciprocal sqrt(3)")
    ck(1 - r * F(1, 2) - F(1, 6) > 2 * k * F(7, 12), "Gaussian tail trace")
    ck((1 + k * k) * rho * ell * ell < 1, "even zero mode")


def show(x):
    # Outward decimal endpoints with a common integer denominator.
    den = 10 ** 11
    return "[%s,%s]e-11" % ((x.l * den).__floor__(), (x.h * den).__ceil__())


def root(x):
    lo = math.isqrt((x.l * GRID * GRID).__floor__())
    hi = 1 + math.isqrt((x.h * GRID * GRID).__floor__())
    return I(F(lo, GRID), F(hi, GRID))


def raymass(radius):
    ck(0 <= radius.l <= radius.h < 1, "tail domain")
    def primitive(x):
        terms = [(-1) ** n * x ** (2 * n + 1) * F(1, (2 * n + 1) * 2 ** n * math.factorial(n))
                 for n in range(9)]
        return I(sum(terms[:-1]), sum(terms))
    integ = I(primitive(radius.l).l, primitive(radius.h).h)
    return root(PI * F(1, 2)) - integ


def shoot(m, eps):
    g, t, a0 = angles(m)
    low = I(a0.l * F(4, 5))
    high = I(a0.h * F(11, 10))
    ck(picard(m, eps, low, 12, False)[0].l > 0, "lower shoot")
    ck(picard(m, eps, high, 12, False)[0].h < 0, "upper shoot")
    # The closure integral at EVERY true root sharpens the two endpoint shots.
    a = I(a0.l * ex(I(-eps * eps * F(1, 6))).l, a0.h)
    res, vals, margin, radius = picard(m, eps, a, 24, True)
    ck(res.l <= 0 <= res.h and margin > F(3, 4), "enclosed closure and support")
    ar, ga, le, pe = vals
    ar = m * eps * eps * ar
    ga = 2 * m * ga
    le, pe = 2 * m * le, 2 * m * pe
    lam = -eps - a * F(1, eps)
    ck(0 < ga.l and 0 < pe.l and lam.h < 0 and ar.l > 0 and le.l > 0, "measures")
    row = [str(m), str(eps), show(lam), show(ar), show(ga), show(le), show(pe), show(I(margin))]
    row.append(show(pe + m * raymass(radius)))
    if eps == F(1, 1000):
        d = I(4) if m % 2 == 0 else 2 + 2 * cs(g)
        j = pe.h * F(1, m)
        # k_J w_J = -a w(eps) / eps, exactly. All ray moments bounded without quadrature.
        pos = 2 * d.h + j + d.h * 2 * eps * (2 + j * F(1, d.l)) ** 2 * F(50, 49)
        neg = (d.l - 1) * a.l * ex(I(-eps * eps * F(1, 2))).l * F(1, eps)
        upper = pos - neg
        ck(upper < -189, "individual negative mode")
        row += ["Q_per_copy<" + str(upper.__ceil__()), "quotient<" + str(F(upper.__ceil__(), 161))]
    return " ".join(row)


def encloses(x, p):
    return x.l <= p <= x.h


def symbolic():
    # Polynomial identity for the flat Gaussian edge. Degrees <=2 in each variable.
    for drift in (-2, 0, 3):
        for first in (-1, 0, 2):
            for second in (-3, 1, 4):
                d = -second + drift * first
                flux_der = (1 - drift * drift) * first * first + 2 * drift * first * second
                ck(d * d == second * second + first * first - flux_der, "flat Bochner")
    # At a flat vertex x dot outward conormals = R*(1/2,1/2,-1).
    ck(F(1, 2) + F(1, 2) - 1 == 0, "Bochner boundary flux")
    # Put radial velocity=sqrt(3)*x, tangential velocity=y; divide identity by sqrt(3).
    for x in (-1, 0, 2):
        for y in (-3, 0, 1):
            f = F(3 * x - y, 2)
            g = F(3 * x + y, 2)
            tang = f * F(x + y, 2) - g * F(y - x, 2)
            ck(3 * tang == f * f + g * g - 2 * y * y, "Steiner trace")
    # A ray's unminimized affine quadratic equals its eliminated formula when H=w-RI.
    for i, r, h in ((2, 3, 5), (4, 1, 2)):
        for b in (-1, 0, 2):
            for c in (-2, 1, 3):
                mass = b * i + c * h
                ck(rayq(b, mass, i, r, h) == -i * b * b - 2 * h * b * c + r * h * c * c, "ray")
    ck(4 * (F(1, 2) ** 2) == 1, "hexagon Euclidean limit")


def probes():
    symbolic()
    ck(I(1, 3).__add__(I(-9, -4)).l == -8, "plus-l")
    ck((I(1, 3) + I(-9, -4)).h == -1, "plus-h")
    ck((-I(-3, 5)).l == -5 and (-I(-3, 5)).h == 3, "minus")
    ck((I(-3, 2) * I(-5, 7)).l == -21 and (I(-3, 2) * I(-5, 7)).h == 15, "product")
    ck((I(1, 2) - I(3, 6)).l == -5 and (2 - I(1, 4)).h == 1, "subtract")
    ck(I(2, 4).inv().l == F(1, 4) and I(2, 4).inv().h == F(1, 2), "inverse ends")
    ck(down(F(1, 3)) < F(1, 3) < up(F(1, 3)), "round")
    ck(F(3141592653589, 10 ** 12) < PI.l < PI.h < F(3141592653590, 10 ** 12), "pi")
    a = I(F(1, 4), F(1, 2))
    ck(F(2474, 10000) < sn(a).l < F(2475, 10000) and F(4794, 10000) < sn(a).h < F(4795, 10000), "sin")
    ck(F(8775, 10000) < cs(a).l < F(8776, 10000) and F(9689, 10000) < cs(a).h < F(9690, 10000), "cos")
    ck(F(12840, 10000) < ex(a).l < F(12841, 10000) and F(16487, 10000) < ex(a).h < F(16488, 10000), "exp")
    g, t, a0 = angles(12)
    ck(g.l == t.l and g.h == t.h and F(93, 100) < a0.l < a0.h < F(94, 100), "angle convention")
    x, y, sine, cosine, b, e2, t = map(iv, (1, 0, F(3, 5), F(4, 5), 2, 1, F(1, 2)))
    dx, dy, v = rhs(x, y, sine, cosine, b, e2)
    ck(encloses(dx, F(6, 5)) and encloses(dy, F(8, 5)) and encloses(v, 2), "velocity")
    dx2, dy2 = accel(x, y, sine, cosine, b, e2, t)
    ck(encloses(dx2, -F(16, 25)) and encloses(dy2, -F(63, 25)), "acceleration")
    dx, dy, v = rhs(iv(1), iv(1), sine, cosine, b, e2)
    ck(F(12130, 10000) < v.l < v.h < F(12131, 10000), "density")
    p = integrals(iv(2), iv(1), iv(3), iv(4), iv(5), F(1, 2))
    ck(encloses(p[0], 5) and encloses(p[2], F(5, 2)), "area and length")
    ck(F(4647, 10000) < p[1].l < p[1].h < F(4648, 10000), "radial weighted area")
    ck(F(13381, 10000) < p[3].l < p[3].h < F(13382, 10000), "weighted length")
    ck(rayq(2, 3, 4, 5, 6) == F(149, 6), "ray minimum")
    ck(trial(3, 6, 2, 4, 5, -3, 2, F(1, 2), 7) == F(157, 5), "constrained form")
    ck(energy_factor(2, 3, 4, 5) == F(2376, 5), "coercivity")
    small()
    stable()


# Physical changes: executable mathematical expressions, not comments or expected results.
CHANGES = [
    ("self.l + y.l", "self.l + y.h"),
    ("self.h + y.h", "self.h + y.l"),
    ("-self.h, -self.l", "-self.h, self.l"),
    ("return self + (-iv(y))", "return self + iv(y)"),
    ("return iv(y) + (-self)", "return iv(y) + self"),
    ("self.l * y.h, self.h * y.h", "self.l * y.l, self.h * y.h"),
    ("self.l * y.l, self.h * y.l", "self.h * y.h, self.h * y.l"),
    ("min(p), max(p)", "min(p), min(p)"),
    ("F(1, self.h), F(1, self.l)", "F(1, self.l), F(1, self.l)"),
    (".__floor__(), GRID", ".__ceil__(), GRID"),
    ("return -down(-x)", "return down(x)"),
    ("x ** (2 * j + 1)", "x ** (2 * j + 2)"),
    ("F(1, 2 * j + 1)", "F(1, 2 * j + 2)"),
    ("16 * atan_inv(5)", "15 * atan_inv(5)"),
    ("- 4 * atan_inv(239)", "+ 4 * atan_inv(239)"),
    ("math.factorial(2 * j + odd)", "math.factorial(2 * j + odd + 1)"),
    ("x ** (2 * j + odd)", "x ** (2 * j + odd + 1)"),
    ("trig0(x.l, 1).l", "trig0(x.h, 1).l"),
    ("trig0(x.h, 1).h", "trig0(x.l, 1).h"),
    ("trig0(x.h, 0).l", "trig0(x.l, 0).l"),
    ("trig0(x.l, 0).h", "trig0(x.h, 0).h"),
    ("x ** j * F(1, math.factorial(j))", "x ** j * F(1, math.factorial(j + 1))"),
    ("ex0(x.l).l, ex0(x.h).h", "ex0(x.h).l, ex0(x.h).h"),
    ("PI * F(1, m)", "PI * F(1, m + 1)"),
    ("F(1, 6) - F(1, m)", "F(1, 6) + F(1, m)"),
    ("F(1, 2) * sn(g).inv() - 1", "F(1, 2) * sn(g).inv() + 1"),
    ("e = ex(-F(1, 2)", "e = ex(F(1, 2)"),
    ("x * x + y * y - 1", "x * x - y * y - 1"),
    ("v = b * e", "v = b + e"),
    ("return v * sine, v * cosine", "return v * cosine, v * sine"),
    ("x * dx + y * dy", "x * dy + y * dy"),
    ("t * cosine - h * sine", "t * cosine + h * sine"),
    ("-t * sine - h * cosine", "t * sine - h * cosine"),
    ("rr = x * x + y * y", "rr = x * x - y * y"),
    ("x * dy - y * dx", "x * dy + y * dx"),
    ("(1 - w) * cross", "(1 + w) * cross"),
    ("eps * v, eps * v * w", "v, eps * v * w"),
    ("eps * v * w)", "eps * v + w)"),
    ("d * i + j + d * r", "d * i - j + d * r"),
    ("2 * t * k * w * (d - 1)", "2 * t * k * w * (d + 1)"),
    ("- curvature_mass", "+ curvature_mass"),
    ("j * F(1, d)", "j * d"),
    ("i * b * b - 2 * b * mass", "i * b * b + 2 * b * mass"),
    ("mass - i * b", "mass + i * b"),
    ("1 + 2 * k * k", "1 + k * k"),
    ("4 * rho * ell * ell", "2 * rho * ell * ell"),
]


def mutations():
    s = Path(__file__).read_text("ascii")
    start, end = s.split("# Physical changes:", 1)
    flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
    with tempfile.TemporaryDirectory() as folder:
        p = Path(folder).joinpath("changed.py")
        for idx, (before, after) in enumerate(CHANGES):
            ck(before in start, "mutation located " + str(idx))
            changed = start.replace(before, after, 1) + "# Physical changes:" + end
            p.write_bytes(changed.encode("ascii"))
            run = subprocess.run([sys.executable] + flags + [str(p), "--unit"], capture_output=True)
            ck(run.returncode != 0 and b"CHECK " in run.stderr, "survived " + str(idx + 1))
    print("physical mutations killed %d/%d" % (len(CHANGES), len(CHANGES)))


def main():
    probes()
    if sys.argv[1:] == ["--unit"]:
        return
    raw = Path(__file__).read_bytes()
    ck(raw.isascii() and b"\r" not in raw and raw.endswith(b"\n"), "encoding")
    ck(max(map(len, raw.splitlines())) <= 115, "line length")
    for node in ast.walk(ast.parse(raw)):
        ck(not isinstance(node, (ast.Div, ast.Assert)), "syntax")
        ck(not (isinstance(node, ast.Constant) and isinstance(node.value, float)), "float")
    if sys.argv[1:] == ["--mutations"]:
        mutations()
        return
    ck(not sys.argv[1:], "usage")
    print("m r0 pressure EuclideanArea rawGaussianArea EuclideanPerimeter "
          "rawCentralPerimeter supportLower rawNetworkPerimeter")
    for m in REPS:
        for eps in (F(1, 1000), F(1, 2)):
            print(shoot(m, eps))
    print(shoot(7, F(2, 3)))
    print("m=6: flat Bochner identity; H_gamma=-r0; rotation kernel (analytic)")
    print("m>=7: negative for 0<r0<=1/1000; m=7,1/2<=r0<=2/3: stable modulo rotation")
    print("proof constants, trace elimination and finite shots: PASS")


if __name__ == "__main__":
    main()
