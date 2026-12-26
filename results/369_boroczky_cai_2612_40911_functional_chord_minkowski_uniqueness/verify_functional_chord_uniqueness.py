"""Exact polynomial checks for layer integrals, rescaling, transport, and rectangles."""
import ast
import math
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from pathlib import Path


def test(label, lhs, rhs):
    if lhs != rhs:
        raise ValueError("FAIL:" + label + ":" + str(lhs) + "!=" + str(rhs))


def ratio(a, b):
    return F(a, b)


def scale(n, q, s):
    d = n + q - 1  # M01
    a = ratio(1, 1 + s)  # M02
    t = s * a  # M03
    test("scale", (1 - t, t, (1 + s) * a), (a, ratio(s, 1 + s), 1))
    # Unit-volume model; powers combine line offsets, chord length and height Jacobian.
    test("scale", a ** (n - 1) * a ** q * a, a ** (d + 1))
    test("scale", -(d + 1), -(n + q))
    u = F(11, 5)
    test("scale", ratio(a * u - u, s), -a * u)
    # At the origin the derivative of exp(-a*u) carries +u, not -u.
    test("scale", -ratio(a * u - u, t), u)


def plus(a, b):
    return [x + y for x, y in zip(pad(a, len(b)), pad(b, len(a)))]


def pad(a, size):
    return list(a) + [0] * max(0, size - len(a))


def times(a, b):
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i + j] += x * y
    return c


def polynomial(fn, degree):
    # Lagrange interpolation on nonnegative integers; input has degree at most degree.
    p = [0]
    for j in range(degree + 1):
        e = [1]
        for k in range(degree + 1):
            if k != j:
                e = times(e, [ratio(-k, j - k), ratio(1, j - k)])
        p = plus(p, [fn(F(j)) * z for z in e])
    test("interpolate", sum(v * (-2) ** i for i, v in enumerate(p)), fn(F(-2)))
    return p


def tail(p, z):
    # e^z integral_z^infty exp(-u) P(u) du = sum_i P^(i)(z).
    out = 0
    while p:
        out += sum(v * z ** i for i, v in enumerate(p))
        p = [i * p[i] for i in range(1, len(p))]
    return out


def deposit(acc, fn, deg, start, end):
    p = polynomial(fn, deg)
    acc[start] = acc.get(start, 0) + tail(p, start)
    if end is not None:
        acc[end] = acc.get(end, 0) - tail(p, end)  # M04


def clean(p):
    return {i: c for i, c in p.items() if c}


def boxes(rows, p, m):
    # rows = per axis: two (plateau extent, per-segment outward rates) tuples.
    # Widths along each face can stop independently. At u=3 all faces stop.
    cuts = (0, 1, 3, None)
    n = len(rows)
    d = n * p  # M05
    radii = [[F(pair[0]) for pair in axis] for axis in rows]
    top = math.prod(sum(side) ** p for side in radii)
    left = {0: -m * top}  # M06
    mass = {0: top}
    right = {}
    integral = {}
    cliff = {}
    for k, start in enumerate(cuts[:-1]):
        end = cuts[k + 1]
        v = [[F(pair[1][k]) for pair in axis] for axis in rows]
        def ext(j, i, u):
            return radii[j][i] + (u - start) * v[j][i]
        def widths(u):
            return [ext(j, 0, u) + ext(j, 1, u) for j in range(n)]
        def area(u):
            return math.prod(z ** p for z in widths(u))
        def faces(u, kind):
            w = widths(u)
            val = 0
            for j in range(n):
                c = p * math.prod(z ** (p - int(i == j)) for i, z in enumerate(w))
                for i in range(2):
                    speed = v[j][i]
                    if kind == "mass":
                        h = speed  # M07
                    elif speed:
                        h = ext(j, i, u) - (m + u) * speed  # M08
                    else:
                        h = ext(j, i, u)  # M09
                    if kind != "cliff" or not speed:
                        val += c * h
            return val
        deposit(left, lambda u: faces(u, "self"), d, start, end)
        deposit(cliff, lambda u: faces(u, "cliff"), d, start, end)
        deposit(mass, lambda u: faces(u, "mass"), d, start, end)
        deposit(right, lambda u: (d + 1 - m - u) * area(u), d + 1, start, end)  # M10
        deposit(integral, area, d, start, end)
        if end is not None:
            radii = [[ext(j, i, end) for i in range(2)] for j in range(n)]
    test("entropy", clean(left), clean(right))
    test("mass", clean(mass), clean(integral))
    test("cliff", bool(clean(cliff)), True)
    # For a flat profile the two terms are (d-m)I and ((d+1)-m-1)I.
    if all(not z for axis in rows for pair in axis for z in pair[1]):
        test("flat", clean(left), clean({0: (d - m) * top}))


def tents():
    # Each primal is the support function of the indicated interval of slopes.
    dual_a = (-1, 1)
    dual_b = (-2, F(2, 3))
    left = max(dual_a[0], dual_b[0])  # M11
    right = min(dual_a[1], dual_b[1])  # M12
    width = ratio(1, right) - ratio(1, left)  # M13
    test("tent", ratio(width, 2), F(5, 4))
    # Nonconstant translation k*u of [-u,u]; midpoint envelopes both endpoint families.
    # With |k|<1 the dual intersection yields midpoint width (2+|k|)*u, at u>0.
    for k in [F(-3, 5), F(0), F(1, 2)]:
        a = max(-1, ratio(-1, 1 - k))  # M14
        b = min(1, ratio(1, 1 + k))  # M15
        test("slide", ratio(1, b) - ratio(1, a), 2 + abs(k))
    # A realizable unequal-level inclusion, h_0=h_1=r=3+2u-cu^2 on (0,1),
    # except that C_1 is translated by k*u in its first coordinate.
    # Comparing the unequal pair with the balanced candidate gives a strict lower bound.
    c = F(1, 4)
    k = F(1, 2)
    for u in (F(1, 3), F(1, 2)):
        eps = F(1, 10)
        def r(x):
            return 3 + 2 * x - c * x * x
        pair = ratio(r(u - eps) + r(u + eps) + k * (u + eps), 2)  # M16
        balanced = r(u) + ratio(k * u, 2)
        gap = ratio(k * eps, 2) - c * eps ** 2  # M17
        test("slip", pair - balanced, gap)
        test("slip", gap > 0, True)


def moments(power):
    # Double integral on [-a,a]^2 of (x-y)^power, divided by a^(power+2).
    return ratio(2 ** (power + 3), (power + 1) * (power + 2))  # M18


def energy(k, t, derivative=False):
    s = 0
    for j in range(k + 1):
        a = 2 * j + 2  # M19
        b = 2 * (k - j) + 2  # M20
        z = math.comb(k, j) * moments(2 * j) * moments(2 * (k - j))
        factor = (a - b) ** 2 - a - b if derivative else (1 + t) ** a * (1 - t) ** b  # M21
        s += z * factor
    return s


def rectangles():
    oracle = [F(-4), F(-2), F(56, 17), F(306, 29), F(3436, 187)]
    for k, expected in enumerate(oracle):
        test("rectangle", ratio(energy(k, 0, True), energy(k, 0)), expected)
        test("rotation", energy(k, F(1, 2)), energy(k, F(-1, 2)))
    test("unnormalized", (energy(2, 0), energy(2, 0, True), energy(2, F(1, 2))),
         (F(2176, 45), F(7168, 45), F(537, 10)))
    test("ratio", ratio(energy(2, F(1, 2)), energy(2, 0)), F(4833, 4352))
    test("moment", moments(0), 4)
    test("moment", moments(2), F(8, 3))


def arithmetic():
    for n in (1, 2, 5):
        for q in (1, 3, 7):
            for s in (F(1, 17), F(2, 3), F(3)):
                scale(n, q, s)
    axes = [((2, (2, 1, 0)), (1, (3, 0, 0))), ((3, (1, 1, 0)), (2, (2, 1, 0)))]
    third = ((1, (4, 2, 0)), (3, (2, 0, 0)))
    for m in (F(2, 5), F(-3, 4)):
        for p in (1, 2, 3, 4):
            boxes(axes[:1], p, m)
        for profile in (axes, axes + [third]):
            for p in (1, 2):
                boxes(profile, p, m)
        boxes([((1, (0, 0, 0)), (3, (0, 0, 0)))], 2, m)
    tents()
    rectangles()
    print("OK scale; mass and Euler Q[E]; cliff; shear; rectangles 4833/4352")


def audit(src):
    data = src.encode("ascii")
    test("format", (b"\r" in data, data.endswith(b"\n"), max(map(len, data.splitlines())) <= 115),
         (False, True, True))
    tree = ast.parse(src, feature_version=(3, 9))
    for node in ast.walk(tree):
        if isinstance(node, (ast.Div, ast.Assert)):
            raise ValueError("FAIL:source:node")
        if isinstance(node, ast.Constant) and isinstance(node.value, (float, complex)):
            raise ValueError("FAIL:source:number")


CHANGES = [
    (1, "- 1", "+ 1"), (2, "1 + s", "1 + 2 * s"), (3, "s * a", "s + a"),
    (4, "- tail", "+ tail"), (5, "n * p", "n * p + 1"), (6, "-m *", "m *"),
    (7, "= speed", "= 2 * speed"), (8, "- (m + u)", "+ (m + u)"), (9, "= ext", "= 2 * ext"),
    (10, "+ 1 - m", "- 1 - m"), (11, "max(", "min("), (12, "min(", "max("),
    (13, "- ratio", "+ ratio"), (14, "1 - k", "1 + k"), (15, "1 + k", "1 - k"),
    (16, "u + eps), 2", "u - eps), 2"), (17, "- c *", "+ c *"), (18, "power + 3", "power + 4"),
    (19, "2 * j + 2", "2 * j + 1"), (20, "j) + 2", "j) + 1"), (21, "- a - b", "- a + b"),
    (21, "1 - t", "1 + t"), (18, "power + 1", "power + 2"), (10, "- m - u", "+ m - u"),
]


def physical(src):
    def run(path, optimized):
        cmd = [sys.executable, "-B", "-S"] + (["-O"] if optimized else []) + [str(path)]
        return subprocess.run(cmd, capture_output=True, timeout=90)
    with tempfile.TemporaryDirectory(prefix="chord-audit-") as folder:
        original = Path(folder).joinpath("base.py")
        original.write_bytes(src.encode("ascii"))
        refs = [run(original, opt) for opt in (False, True)]
        for obj in refs:
            test("baseline", (obj.returncode, obj.stderr), (0, b""))
        test("mode", refs[0].stdout, refs[1].stdout)
        for j, (marker, old, new) in enumerate(CHANGES):
            lines = src.splitlines(True)
            suffix = "  # M%02d" % marker
            hits = [i for i, v in enumerate(lines) if v.rstrip().endswith(suffix)]
            test("marker", len(hits), 1)
            i = hits[0]
            test("substitution", lines[i].count(old), 1)
            lines[i] = lines[i].replace(old, new)
            path = Path(folder).joinpath("variant_%02d.py" % j)
            path.write_bytes("".join(lines).encode("ascii"))
            for opt in (False, True):
                obj = run(path, opt)
                test("mutation", (obj.returncode != 0, b"ValueError: FAIL:" in obj.stderr), (True, True))
                test("semantic", b"FAIL:source:" in obj.stderr or b"FAIL:format:" in obj.stderr, False)
    print("physical variants killed in both modes: %d/%d" % (len(CHANGES), len(CHANGES)))


def main():
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    src = Path(__file__).read_bytes().decode("ascii")
    audit(src)
    test("args", sys.argv[1:] in ([], ["--mutate"]), True)
    arithmetic()
    if sys.argv[1:]:
        physical(src)


if __name__ == "__main__":
    main()
