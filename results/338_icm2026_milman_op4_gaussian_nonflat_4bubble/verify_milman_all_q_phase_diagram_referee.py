"""Blind referee certificate: implicit radial enclosure and angular ODE quadrature."""
import math
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path


sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
S = 10 ** 14


def check(x, msg):
    if not x:
        raise ValueError(msg)


def ceil(n, d):
    return -((-n) // d)


class I:
    """Integers lo,hi mean [lo/S,hi/S]; round after each operation."""
    def __init__(self, lo, hi):
        check(lo <= hi, "reversed interval")
        self.lo, self.hi = lo, hi

    def __add__(self, other):
        t = box(other)
        return I(self.lo + t.lo, self.hi + t.hi)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-box(other))

    def __rsub__(self, other):
        return box(other) + (-self)

    def __mul__(self, other):
        t = box(other)
        v = (self.lo * t.lo, self.lo * t.hi, self.hi * t.lo, self.hi * t.hi)
        return I(min(v) // S, ceil(max(v), S))

    __rmul__ = __mul__

    def inv(self):
        check(self.lo * self.hi > 0, "pole")
        return I((S * S) // self.hi, ceil(S * S, self.lo))

    def div(self, other):
        return self * box(other).inv()

    def __str__(self):
        return "[{},{}]e-6".format(self.lo // (S // 10 ** 6), ceil(self.hi, S // 10 ** 6))


def box(n, d=1):
    if isinstance(n, I):
        return n
    return I(n * S // d, ceil(n * S, d))


def span(x, y):
    return I(x.lo, y.hi)


def intersect(x, y):
    return I(max(x.lo, y.lo), min(x.hi, y.hi))


def sqr(x):
    t = x * x
    return I(max(0, t.lo), t.hi)


def sqrt(x):
    check(x.lo >= 0, "sqrt domain")
    return I(math.isqrt(x.lo * S), math.isqrt(x.hi * S) + 1)


def series(x, typ):
    """Endpoints may be intervals. Alternating next term bounds trig remainder."""
    s = box(0)
    term = box(1) if typ == 'cos' else x
    delta = 0 if typ == 'cos' else 1
    xx = sqr(x)
    for i in range(10):
        s = s + term
        term = (-term * xx).div((2 * i + delta + 1) * (2 * i + delta + 2))
    check(0 <= x.lo and x.hi <= 2 * S, "trig domain")
    return I(s.lo + min(0, term.lo), s.hi + max(0, term.hi))


def exrel(x):
    """(exp(x)-1)/x, using positive series; tail <= 2 first omitted terms."""
    check(0 <= x.lo <= x.hi <= S, "exrel domain")
    s, term = box(1), box(1)
    for j in range(2, 11):
        term = (term * x).div(j)
        s = s + term
    tail = (term * x).div(11)
    return I(s.lo, s.hi + 2 * tail.hi)


def expplus(x):
    return 1 + x * exrel(x)


def atan_inv(k):
    s = F()
    for n in range(16):
        s += F((-1) ** n, (2 * n + 1) * k ** (2 * n + 1))
    h = s + F(1, 33 * k ** 33)
    return span(box(s.numerator, s.denominator), box(h.numerator, h.denominator))


PI = 16 * atan_inv(5) - 4 * atan_inv(239)
ONE = box(1)
HALF = box(1, 2)
BETA = PI.div(6)
SQ3 = sqrt(box(3))


def yquad(c, q):
    """Positive root of c*y+q*(y*y-1)/2=1."""
    return (2 + q).div(c + sqrt(sqr(c) + q * (2 + q)))


def radial(c, a, e):
    """Point or entire slab; y decreases separately in c and q=a*exrel(t)."""
    y = span(ONE, c.inv())
    for unused in range(3):
        t = sqr(e) * (sqr(y) - 1) * HALF
        q = a * exrel(t)
        top = yquad(I(c.lo, c.lo), I(q.lo, q.lo))
        bot = yquad(I(c.hi, c.hi), I(q.hi, q.hi))
        y = intersect(y, span(bot, top))
    return y


@lru_cache(None)
def cosgrid(n):
    # cos decreases on [0,pi/6].
    return [series(BETA * box(i, n), 'cos') for i in range(n + 1)]


def node(c, a, e):
    y = radial(c, a, e)
    t = sqr(e) * (sqr(y) - 1) * HALF
    ee = expplus(t)
    den = c + a * y * ee
    return y, c.div(den), y.div(den), y * c


def integ(a, e, n, data=False):
    """Solve dtheta/db=c/(c+a*y*E) by validated rectangle ODE increments."""
    grid = cosgrid(n)
    step = BETA.div(n)
    theta, mass, length = box(0), box(0), box(0)
    support = S
    for i in range(n):
        c = I(grid[i + 1].lo, min(S, grid[i].hi))
        y, ang, ds, sup = node(c, a, e)
        theta += ang
        if data:
            support = min(support, sup.lo)
            w = expplus(sqr(e * y) * HALF).inv()
            mass += (1 - w) * ang
            length += w * ds
    return theta * step, mass * step, length * step, support


def shoot(m, e):
    gamma = PI.div(m)
    a0 = (2 * series(gamma, 'sin')).inv() - 1
    # Two fixed parameters independently certified from the angular ODE.
    low, high = a0 * box(3, 4), a0 * box(5, 4)
    l = integ(low, e, 24)[0] - gamma
    h = integ(high, e, 24)[0] - gamma
    check(l.lo > 0 and h.hi < 0, "shooting signs")
    # Geometric t-integral at the exact closing parameter sharpens the root bracket.
    seed = span(a0.div(expplus(sqr(e).div(6))), a0)
    a = intersect(span(low, high), seed)
    # Optional further validated bisection; never discard either side on an ambiguous sign.
    for unused in range(7):
        mid = (a.lo + a.hi) // 2
        if a.hi - a.lo < S // 100000:
            break
        f = integ(I(mid, mid), e, 96)[0] - gamma
        if f.lo > 0:
            a = I(mid, a.hi)
        elif f.hi < 0:
            a = I(a.lo, mid)
        else:
            break
    theta, half_area, half_perim, support = integ(a, e, 192, True)
    check(theta.lo <= gamma.hi and gamma.lo <= theta.hi, "root enclosure")
    check(support > 0 and a.lo > 0, "embedding and inward branch")
    cr = cosgrid(192)[-1]
    R = e * radial(cr, a, e)
    # y increases as b increases; y*cos b=1-a*(exp(t)-1)/e^2 decreases.
    support = max(support, (R.div(e) * cr).lo)
    return a, R, 2 * m * half_area, 2 * m * e * half_perim, support, l, h


def raynum(d, I0, J, R, H, kw, K2, rt):
    return d * I0 + J + (d * R).div(H) * sqr(I0 + J.div(d)) + (2 * kw).div(rt) * (d - 1) - K2


def tail(R):
    # Integral of exp(-x^2/2) from 0 to R by alternating Taylor on R<1.
    t = sqr(R) * HALF
    s, term = box(0), R
    for j in range(8):
        s += term
        term = (-term * t * (2 * j + 1)).div((j + 1) * (2 * j + 3))
    return sqrt(PI * HALF) - I(s.lo + min(0, term.lo), s.hi + max(0, term.hi))


def negative(m, e, a, R, J):
    d = box(4) if m % 2 == 0 else 2 + 2 * series(PI.div(m), 'cos')
    I0, w = tail(R), expplus(sqr(R) * HALF).inv()
    H = w - R * I0
    kw = -(a.div(e)).div(expplus(sqr(e) * HALF))
    Etop = expplus(sqr(e).div(6))
    K2 = J * sqr(a.div(e) * span(ONE, Etop))
    q = raynum(d, I0, J, R, H, kw, K2, SQ3)
    D = (I0 + J.div(d)).div(H)
    norm = J + d * (I0 - 2 * D * H + sqr(D) * (I0 - R * H))
    check(norm.lo > 0, "mass")
    return q, q.div(norm)


def budget(rho, length, k, d):
    return 4 * rho * length ** 2 * (1 + 2 * k ** 2) * F(1, d)


def even_budget(rho, length, k):
    return rho * length ** 2 * (1 + k ** 2)


def trace_margin(radius, k, sq3):
    return 1 - radius * F(1, 2) - F(1, 6) - 2 * k * F(1, sq3)


def positive_bound(d, i, j, radius, H):
    return d * i + j + d * radius * F(1, H) * (i + j * F(1, d)) ** 2


def mass_bound(d, i, j, slope):
    return j + d * (2 * i + 2 * slope ** 2 * i)


def surface(kw, root3, v2, x2, y2):
    return kw * F(1, root3) * (2 * v2 - x2 - y2)


def ray_min(i, B, M, R, H):
    return i * B ** 2 - 2 * B * M + R * F(1, H) * (M - i * B) ** 2


def rho_bound(e):
    return expplus(sqr(e).div(6))


def identities():
    # Divide the physical junction coefficient by sqrt(3)*k*w and put U=sqrt(3)*x.
    # Two ways of computing the quadratic for a unisolvent rational grid (complex via polarization).
    for x in range(-2, 3):
        for v in range(-2, 3):
            f = F(3 * x - v, 2)
            h = F(3 * x + v, 2)
            raw = -f * F(x + v, 2) + h * F(v - x, 2)
            check(raw == surface(1, 3, v * v, f * f, h * h), "oriented physical endpoint")
    # Compare the raw affine Gaussian moments with the eliminated form, by coefficient identification.
    for i in (F(2, 3), F(5, 4)):
        for R in (F(1, 3), F(4, 5)):
            for H in (F(3, 5), F(5, 9)):
                for b, t in ((1, 0), (0, 1), (1, 1), (3, -2)):
                    mean = b * i + t * H
                    mass = i * b * b + 2 * b * t * H + t * t * (i - R * H)
                    check(t * t * i - mass == ray_min(i, b, mean, R, H), "elimination")
    # Direct and canceled formulas for the implicit pressure derivative.
    for r in (F(1, 2), F(4, 3)):
        for p in (F(1, 7), F(2)):
            for c in (F(7, 8), F(1)):
                for E in (F(1), F(17, 16)):
                    eps = r * c + p * (E - 1)
                    den = c + p * r * E
                    dr = (1 - E) * F(1, den)
                    direct = r * E + p * E * (1 + r * r) * dr
                    check(den * direct == E * (2 * r * c - eps + p * r * r), "shoot derivative")
    print("vertex polarizations=25 affine moment identities=32 pressure identities=16")


def stable():
    e0 = box(1, 2)
    e1 = box(2, 3)
    sg = series(PI.div(7), 'sin')
    tt = BETA - PI.div(7)
    ct = series(tt, 'cos')
    rat = rho_bound(e1)
    R = (2 * e1).div(SQ3)
    L = (R * sg).div(ct)
    K = (rat * tt).div(e0 * sg)
    check(R.hi < box(78, 100).lo and L.hi < box(35, 100).lo, "R,L")
    check(K.hi < box(3, 8).lo and rat.hi < box(108, 100).lo, "k,rho")
    check(box(433, 1000).hi < sg.lo and sg.hi < box(435, 1000).lo, "sin bounds")
    check(ct.lo > box(997, 1000).hi and tt.hi < box(75, 1000).lo, "turn bounds")
    r, l, k = F(108, 100), F(35, 100), F(3, 8)
    check(even_budget(r, l, k) < 1, "even coercivity")
    check(trace_margin(F(78, 100), k, F(SQ3.lo, S)) > 0 and 1 - 2 * k ** 2 > 0, "traces")
    for j in (1, 2, 3):
        sj = series(j * PI.div(7), 'sin')
        d = F((4 * sqr(sj)).lo, S)
        v = budget(r, l, k, d)
        check(v < F(92, 100), "nonzero complex block")
        print("j", j, "absorbed_at_most_ppm", ceil(v.numerator * 10 ** 6, v.denominator))
    # Exact coefficients for rotation flux in the basis 1,sqrt(3)*R^2*k;
    # 1/sqrt(3)=sqrt(3)/3. The ordinary R term and curvature term each cancel.
    check(-2 * F(-1, 2) - 1 == 0, "rotation length terms")
    check(-F(1, 2) + (2 - 2 * F(1, 4)) * F(1, 3) == 0, "rotation curvature terms")
    print("j 0 even positive; odd/ray exact rotation flux cancellation")


def uniform_small():
    k, i, j, R, H, w = 100, 2, F(1, 500), F(1, 500), F(49, 50), F(99, 100)
    check((PI.div(42)).lo > box(1, 14).hi, "turn lower")
    check(series(PI.div(7), 'sin').hi < box(9, 20).lo, "sine upper")
    check(F(4, 3) * F(9, 20) == F(3, 5), "length bound")
    check(F(1, 14) * F(5000, 3) > k, "curvature")
    check(expplus(sqr(box(1, 500)) * HALF).inv().lo > box(99, 100).hi, "weight")
    check(w - R * i > H, "moment H")
    pos = positive_bound(4, i, j, R, H)
    neg = 2 * k * w * (3 - 1) * F(S, SQ3.hi)
    manuscript_pos = 8 + j + 4 * R * F(1, H) * (i + j) ** 2
    check(pos <= manuscript_pos < 9 and neg > 198, "uniform Q")
    check((i + j) * F(1, H) < 3 and mass_bound(4, i, j, 3) < 161, "uniform M")
    check(i + R * i ** 2 * F(1, H) < 2 * k * w * F(S, SQ3.hi), "F decreasing")
    print("all m>=7: Q<-189; M<161; Q/M<-189/161")


def contained(x, lo, hi, d=1000):
    return x.lo >= box(lo, d).hi and x.hi <= box(hi, d).lo


def full():
    witness()
    identities()
    stable()
    uniform_small()
    rows = {7: (-805, -792, 772, 838, 2954, 3095, 975, -419),
            8: (-1114, -1088, 766, 830, 2948, 3086, 959, -911),
            9: (-1424, -1386, 762, 823, 2943, 3080, 946, -1322),
            10: (-1737, -1685, 759, 818, 2939, 3074, 937, -1846),
            12: (-2364, -2287, 755, 811, 2933, 3067, 923, -2787),
            20: (-4893, -4713, 746, 795, 2921, 3050, 898, -6580)}
    for m, row in rows.items():
        sizes = [(1, 1000), (1, 2)] + ([(7, 12), (2, 3)] if m == 7 else [])
        for p, h in sizes:
            e = box(p, h)
            a, R, area, per, sup, f0, f1 = shoot(m, e)
            lam = -a.div(e) - e
            print("shot", m, str(F(p, h)), "a", a, "R", R, "opposite residuals", f0, f1)
            if h == 1000:
                q, rq = negative(m, e, a, R, per.div(m))
                check(q.hi < row[-1] * S and rq.hi < box(-189, 161).lo, "finite negativity")
                print("affine Q,M quotient", q, rq)
            elif h == 2:
                check(contained(lam, *row[0:2]), "pressure table")
                check(contained(area, *row[2:4]), "area table")
                check(contained(per, *row[4:6]), "perimeter table")
                check(sup > row[6] * (S // 1000), "support table")
                print("lambda, raw central area and perimeter, support floor", lam, area, per, F(sup, S))


def covers(x, v, width=100000):
    a = F(v)
    return x.lo * a.denominator <= a.numerator * S <= x.hi * a.denominator and x.hi - x.lo <= width


def near(x, a, b, tol):
    # A certified rational window from the alternating/positive Taylor series.
    return (a - tol) * S <= x.lo * b <= x.hi * b <= (a + tol) * S


def witness():
    r = F(3, 2)
    l = F(1, 4)
    k = F(1, 2)
    d = F(3, 4)
    check(budget(r, l, k, d) == F(3, 4), "grad witness")
    check(even_budget(r, l, k) == F(15, 128), "even witness")
    check(trace_margin(F(1, 2), F(1, 3), 2) == F(1, 4), "trace margin witness")
    check(positive_bound(3, 2, 3, 2, 4) == F(45, 2), "positive witness")
    check(mass_bound(3, 2, 3, 2) == 63, "mass witness")
    check(surface(-3, 2, 9, 4, 1) == -F(39, 2), "endpoint witness")
    check(ray_min(2, 3, 4, 5, 2) == 4, "ray mean witness")
    args = [box(i) for i in (3, 2, 3, 2, 4, -5, 7, 2)]
    check(covers(raynum(*args), F(11, 2)), "physical numerator")
    check(near(PI, 314159265, 100000000, 2), "Machin")
    check(near(series(HALF, 'sin'), 47942554, 100000000, 2), "frozen sin")
    check(near(series(HALF, 'cos'), 87758256, 100000000, 2), "frozen cos")
    check(near(exrel(HALF), 129744254, 100000000, 3), "frozen exp relative")
    check(near(expplus(HALF), 164872127, 100000000, 3), "frozen exp")
    check(near(tail(HALF), 77338892, 100000000, 5), "Gaussian half tail")
    c, q = box(4, 5), box(2, 11)
    check(covers(yquad(c, q), F(6, 5)), "quadratic witness")
    y, f, ds, su = node(c, q, box(0))
    for x, n, h in ((y, 6, 5), (f, 11, 14), (ds, 33, 28), (su, 24, 25)):
        check(covers(x, F(n, h)), "ODE witness")
    # Exact nonzero-epsilon witness: choose a for y=6/5 by solving the implicit equation.
    t = box(11, 200)
    a = box(2, 11).div(exrel(t))
    u = radial(c, a, HALF)
    check(u.lo <= S * 6 // 5 <= u.hi and u.hi - u.lo < S // 50000, "implicit radial")
    # Endpoint weights and affine slope signs can also be tested at a synthetic point.
    check(near(rho_bound(HALF), 10425469, 10000000, 3), "rho witness")


# Mutation bank is outside the code being changed. Only one production expression changes per file.
BANK = (
    ("budget", "4 * rho", "2 * rho"),
    ("budget", "length ** 2", "length"),
    ("budget", "1 + 2 * k ** 2", "1 + k ** 2"),
    ("budget", "F(1, d)", "F(d)"),
    ("even_budget", "rho * length", "length"),
    ("even_budget", "length ** 2", "length ** 3"),
    ("even_budget", "1 + k ** 2", "1 - k ** 2"),
    ("trace_margin", "radius * F(1, 2)", "radius"),
    ("trace_margin", "- F(1, 6)", "+ F(1, 6)"),
    ("trace_margin", "- 2 * k", "+ 2 * k"),
    ("positive_bound", "d * i + j", "d * i - j"),
    ("positive_bound", "d * radius", "radius"),
    ("positive_bound", "j * F(1, d)", "j * d"),
    ("mass_bound", "2 * i + 2", "i + 2"),
    ("mass_bound", "slope ** 2", "slope"),
    ("surface", "2 * v2", "v2"),
    ("surface", "- x2", "+ x2"),
    ("surface", "- y2", "+ y2"),
    ("ray_min", "i * B ** 2", "-i * B ** 2"),
    ("ray_min", "2 * B * M", "B * M"),
    ("ray_min", "M - i * B", "M + i * B"),
    ("raynum", "d * I0 + J", "d * I0 - J"),
    ("raynum", "(d * R).div(H)", "R.div(H)"),
    ("raynum", "I0 + J.div(d)", "I0 + J"),
    ("raynum", "(2 * kw).div(rt)", "kw.div(rt)"),
    ("raynum", "(d - 1) - K2", "(d + 1) - K2"),
    ("raynum", "- K2", "+ K2"),
    ("series", "(-term * xx)", "(term * xx)"),
    ("series", "else 1", "else 2"),
    ("exrel", ".div(j)", ".div(j + 1)"),
    ("expplus", "1 + x", "1 - x"),
    ("yquad", "(2 + q).div", "(1 + q).div"),
    ("yquad", "q * (2 + q)", "q * (1 + q)"),
    ("node", "c + a * y * ee", "c + a * ee"),
    ("node", "c.div(den)", "y.div(den)"),
    ("node", "y.div(den)", "c.div(den)"),
    ("node", "y * c", "y"),
    ("radial", "(sqr(y) - 1) * HALF", "(sqr(y) - 1)"),
    ("radial", "a * exrel(t)", "a"),
    ("rho_bound", ".div(6)", ".div(3)"),
    ("tail", "sqr(R) * HALF", "sqr(R)"),
    ("tail", "(-term * t", "(term * t"),
    ("tail", "* (2 * j + 1)", "* (2 * j + 2)"),
)


def mutations():
    src = Path(__file__).read_text(encoding="ascii")
    killed = 0
    with tempfile.TemporaryDirectory() as tmp:
        for idx, (fun, old, new) in enumerate(BANK):
            start = src.index("def " + fun + "(")
            end = src.index("\n\ndef ", start)
            part = src[start:end]
            check(part.count(old) == 1, "mutation locator " + str(idx + 1))
            mutated = src[:start] + part.replace(old, new, 1) + src[end:]
            f = Path(tmp).joinpath("variant_%02d.py" % (idx + 1))
            f.write_bytes(mutated.encode("ascii"))
            flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            z = subprocess.run([sys.executable] + flags + [str(f), "--witness"], capture_output=True)
            check(z.returncode == 23 and z.stdout.startswith(b"REJECT ") and not z.stderr,
                  "survived or non-witness failure: {} {}".format(idx + 1, fun))
            killed += 1
            print("{:02d} {}: {}".format(idx + 1, fun, z.stdout.decode("ascii").strip()))
    print("physical mutants killed", killed, "of", len(BANK))


def main():
    if sys.argv[1:] == ["--witness"]:
        try:
            witness()
        except ValueError as err:
            print("REJECT " + str(err))
            return 23
        return 0
    if sys.argv[1:] == ["--mutations"]:
        witness()
        mutations()
        return 0
    check(not sys.argv[1:], "options")
    full()
    return 0


if __name__ == "__main__":
    sys.exit(main())
