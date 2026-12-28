"""Exact circumcylinder identities, coordinate checks and isolated source mutation tests."""
import ast
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class MathFailure(Exception):
    pass


def check(ok, name):
    if not ok:
        raise MathFailure(name)


class Poly:
    """Sparse Z-polynomial in six indeterminates; no evaluation or degree cutoff."""
    def __init__(self, v=0):
        if isinstance(v, dict):
            self.d = {k: c for k, c in v.items() if c}
        else:
            self.d = {(0,) * 6: v} if v else {}

    def __add__(self, other):
        p = lift(other)
        d = self.d.copy()
        for k, c in p.d.items():
            d[k] = d.get(k, 0) + c
        return Poly(d)

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.d.items()})

    def __sub__(self, other):
        return self + (-lift(other))

    def __rsub__(self, other):
        return lift(other) + (-self)

    def __mul__(self, other):
        p = lift(other)
        d = {}
        for a, c in self.d.items():
            for b, e in p.d.items():
                k = tuple(i + j for i, j in zip(a, b))
                d[k] = d.get(k, 0) + c * e
        return Poly(d)

    __rmul__ = __mul__

    def __pow__(self, n):
        v = Poly(1)
        for unused in range(n):
            v = v * self
        return v

    def __eq__(self, other):
        return self.d == lift(other).d


def lift(x):
    return x if isinstance(x, Poly) else Poly(x)


def variables(n=4):
    return [Poly({tuple(int(i == j) for j in range(6)): 1}) for i in range(n)]


def inner(x, y):
    return sum(a * b for a, b in zip(x, y))


def source_chart():
    u, v, t, h = variables()
    w = 1 + t * t
    U, V = 1 + u * u, 1 + v * v
    verts = [(1, 0, 1), (u * u - 1, 2 * u, U), (v * v - 1, 2 * v, V)]
    disp = [(x * w - k * (1 - t * t), y * w - k * 2 * t) for x, y, k in verts]
    d = [w * k for x, y, k in verts]
    p1 = w * h + 4 * t * t  # @01
    p2 = U * w * h + 4 * (t * u - 1)**2  # @02
    p3 = V * w * h + 4 * (t * v - 1)**2  # @03
    for i, p in enumerate([p1, p2, p3]):
        check(d[i] * d[i] * h + inner(disp[i], disp[i]) == d[i] * p, "chart-norm")
    n1 = U * V * w * h + 4 * (u * v + 1) * (t * u - 1) * (t * v - 1)  # @04
    n2 = V * w * h + (2 * t * v - 1)**2 - 1  # @05
    n3 = U * w * h + (2 * t * u - 1)**2 - 1  # @06
    for (i, j), n in zip([(1, 2), (0, 2), (0, 1)], [n1, n2, n3]):
        check(h * d[i] * d[j] + inner(disp[i], disp[j]) == w * n, "chart-dot")
    a, b = u + v, u * v - 1
    A, B, C, D = a, 3 * b, -3 * a, -b
    disc = B**2 * C**2 - 4 * A * C**3 - 4 * B**3 * D - 27 * A**2 * D**2 + 18 * A * B * C * D
    expected = 108 * (a * a + b * b)**2  # @07
    check(disc == expected, "cusp-discriminant")


def kernel():
    x, y, h, k = variables()
    X, Y = 1 + x * x, 1 + y * y
    n = 1 + x * y
    # Pairwise singularity row, with common denominators cleared.
    check(Y - n == y * (y - x), "null-row-i")
    check(X - n == x * (x - y), "null-row-j")
    first = (h * X * Y + n)**2 * (k * X + 1) * (k * Y + 1)
    other = (k * X * Y + n)**2 * (h * X + 1) * (h * Y + 1)
    e1 = (X * Y)**2 * h * k  # @08
    e2 = X * Y * (h + k)  # @09
    e3 = X + Y - X * Y  # @10
    expected = (h - k) * (x - y)**2 * (e1 + e2 + e3)  # @11
    check(first - other == expected, "difference")
    z = h
    Z = 1 + z * z
    sigma = X * Y * Z - X * Y - Y * Z - Z * X  # @12
    signprod = X * Y + sigma * n + n * n * Z  # @13
    first = x * y * z - x + y + z  # @14
    second = x * y * z + x - y + z  # @15
    check(signprod == x * y * first * second, "signed-lift")
    d1 = x * y * z - x - y - z  # @16
    d4 = x * y * z + x + y - z  # @17
    check(sigma**2 - 4 * X * Y * Z == d1 * first * second * d4, "height-discriminant")
    a, b, c, p = variables()
    # The two distinct pair equations force the product, without dividing by a-b.
    l = b * c * (p + a * b * (a + b))
    r = a * b * (p + b * c * (b + c))
    check(l - r == b * (c - a) * (p - a * b * c), "product-elimination")


def pencil():
    a, b, c, d = variables()
    sigma = a * b + b * c + c * a  # @18
    check((a + b) * (a + c) - a**2 == sigma, "rank-one-minor")
    check((a + b) * (b + c) - b**2 == sigma, "laplacian-minor")
    # Difference row for edge 12, under (l1*x1+l2*x2)^2=l3^2*x3^2.
    x, y, z, A, B, C = variables(6)
    row = A * (x + y) + (B + C) * z - (A + B) * x - (A + C) * y
    check(row == B * (z - x) + C * (z - y), "difference-laplacian")
    # Heron identity and cosine-difference numerator in sorted squared side lengths.
    area4 = 2 * (x * y + y * z + z * x) - x * x - y * y - z * z  # @19
    angle = (y + z - x) * (y + x - z) + area4  # @20
    check(angle == 2 * (y * (x + z) - (x - z)**2), "angle-threshold")


def triplet():
    A, B, C = (49, 63), (26, 52), (5, 25)  # @21
    tri = [A, B, C]
    for x, y in tri:
        check((x - 65)**2 + y * y == 65**2, "circle-membership")
    two_area = (B[0] - A[0]) * (C[1] - A[1]) - (C[0] - A[0]) * (B[1] - A[1])
    check(two_area == 390, "oriented-area")
    sides = [sum((i - j)**2 for i, j in zip(x, y)) for x, y in [(B, C), (A, C), (A, B)]]
    check(sides == [1170, 3380, 650], "side-squares")
    small = 130  # @22
    large = 6370  # @23
    check(large > small > 0, "height-order")
    targets = [F(8, 9), F(3, 4), F(24, 25)]  # @24
    normals = []
    for h in (small, large):
        ds, dh = [], []
        for (x, y), f in zip([(B, C), (A, C), (A, B)], targets):
            a, b = h + inner(x, x), h + inner(y, y)
            n = h + inner(x, y)
            check(n > 0 and F(n * n, a * b) == f, "signed-cosine")
            ds.append(f * (-F(2 * (x[1] + y[1]), n) + F(2 * x[1], a) + F(2 * y[1], b)))  # @25
            dh.append(f * (F(2, n) - F(1, a) - F(1, b)))  # @26
        norm = [ds[i - 2] * dh[i - 1] - ds[i - 1] * dh[i - 2] for i in range(3)]
        normals.append(norm)
    for n, p in zip(normals, [(81, -80, 375), (405, -336, 875)]):  # @27
        check(n[0] != 0 and all(n[i] * p[0] == n[0] * p[i] for i in range(3)), "tangent-plane")
    x = [F(v, 130**2) for v in [inner(q, q) for q in tri]]
    check(sum(x) + F(small + large, 130**2) == 1, "height-sum")
    check(x[0] * x[1] * x[2] == F(small * large, 130**4), "height-product")
    s = [F(y, x) for x, y in tri]
    u, v = [F(1 + s[0] * y, y - s[0]) for y in s[1:]]
    t = F(1, s[0])
    check((u, v, t) == (5, 2, F(7, 9)), "canonical-chart")  # @28
    q = (u + v) * t**3 + 3 * (u * v - 1) * t * t - 3 * (u + v) * t - u * v + 1  # @29
    check(q == F(-4160, 729), "regular-generator")
    check(F(small, 65**2) == F(2, 65) and large == 49 * small, "normalization")  # @30


def precedent():
    # Independently reproduce Theorem 1 in the prior fixed-base example.
    bc, ca, ab = F(5161, 16), F(373, 16), F(2767, 7)
    prod = F(ca + ab - bc, 2)
    det = ca * ab - prod**2
    check(det == F(21667827, 3136), "prior-base")
    v, w = F(1 + ab - 400, 2), F(1 + ca - F(441, 16), 2)
    px, py = F(ca * v - prod * w, det), F(ab * w - prod * v, det)
    sq = px * v + py * w
    check(sq == ab * px + ca * py and 1 - sq == F(6350400, 7222609), "prior-projection")
    for vec, scale in [((1, 20, F(21, 4)), 1), ((13, 139, 38), 48)]:
        for i, j, side, g in [(1, 2, bc, F(1, 2)), (2, 0, ca, F(1, 2)), (0, 1, ab, F(1, 7))]:
            check(vec[i]**2 + vec[j]**2 - 2 * g * vec[i] * vec[j] == side * scale, "prior-angles")
    for a, b in zip((1, 20, F(21, 4)), (13, 139, 38)):
        check(F(b * b, 48) - a * a == F(121, 48), "prior-heights")
    sm, med, lg = sorted((bc, ca, ab))
    check((lg - sm)**2 > med * (lg + sm), "prior-shape")
    # Enforce the closed endpoint at 120 degrees for isosceles triangles.
    for lg, yes in [(F(5, 2), False), (F(3), False), (F(7, 2), True)]:
        check(((lg - 1)**2 > lg + 1) == yes, "isosceles-threshold")


def exact_cover():
    # This finite regression is not the proof. The identities above hold symbolically.
    slopes = list(range(-6, 7))
    count = good = 0
    for ss in combinations(slopes, 3):
        aa = [F(1, 1 + x * x) for x in ss]
        X = [(a, a * s) for a, s in zip(aa, ss)]
        b = 1 - sum(aa)
        c = aa[0] * aa[1] * aa[2]
        signs = [inner(i, j) for i, j in combinations(X, 2)]
        actual = b > 0 and b * b > 4 * c and all(c + n * b + n * n > 0 for n in signs)
        prod = abs(ss[0] * ss[1] * ss[2])  # @31
        sector = (min(ss) > 0 or max(ss) < 0) and prod > sum(abs(s) for s in ss)  # @32
        check(actual == sector, "arc-sign-test")
        ds = sorted(sum((u - v)**2 for u, v in zip(i, j)) for i, j in combinations(X, 2))
        sm, med, lg = ds
        side = (lg - sm)**2 > med * (lg + sm)  # @33
        by_endpoint = False
        for k in range(3):
            x, y = X[k]
            inward = (F(1, 2) - x, -y)
            tangent = (-inward[1], inward[0])
            rays = [tuple(a - b for a, b in zip(v, X[k])) for v in (X[k - 1], X[k - 2])]
            dots = [inner(w, inward) for w in rays]
            dets = [inner(w, tangent) for w in rays]
            by_endpoint |= dets[0] * dets[1] > dots[0] * dots[1]  # @34
        check(side == by_endpoint, "two-angle-sides")
        if actual:
            good += 1
            check(side, "witness-shape")
        count += 1
    return count, good


def algebra():
    source_chart()
    kernel()
    pencil()
    triplet()
    precedent()
    return exact_cover()


# Each change targets an executable mathematical expression, not a comparison harness.
changes = [
    ("4 * t", "5 * t"), ("t * u - 1", "t * u + 1"), ("t * v - 1", "t * v + 1"),
    ("u * v + 1", "u * v - 1"), ("2 * t", "3 * t"), ("- 1)**2", "+ 1)**2"),
    ("108", "107"), ("**2", "**3"), ("h + k", "h - k"), ("X + Y", "X - Y"),
    ("h - k", "h + k"), ("- Z * X", "+ Z * X"), ("+ sigma", "- sigma"),
    ("- x + y", "+ x + y"), ("+ x - y", "- x - y"), ("- x - y", "- x + y"),
    ("+ y - z", "+ y + z"), ("+ c * a", "- c * a"), ("2 *", "3 *"),
    ("+ area4", "- area4"), ("49, 63", "48, 63"), ("130", "131"),
    ("6370", "6369"), ("24, 25", "23, 25"), ("-F(2 *", "-F(3 *"),
    ("F(2, n)", "F(3, n)"), ("-80", "-79"), ("7, 9", "8, 9"),
    ("3 * (u * v", "4 * (u * v"), ("49 * small", "48 * small"),
    ("ss[0] * ss[1]", "ss[0] + ss[1]"), ("prod > sum", "prod >= sum"),
    ("lg + sm", "lg - sm"), ("dets[0] * dets[1] >", "dets[0] * dets[1] >="),
]


def mode():
    return (int(sys.flags.dont_write_bytecode), int(sys.flags.no_site), sys.flags.optimize)


def main():
    if len(sys.argv) == 3 and sys.argv[1] == "--mutant":
        if tuple(map(int, sys.argv[2])) != mode():
            return 74
        try:
            algebra()
        except MathFailure as e:
            print("MATH-REJECT:", e)
            return 41
        return 0
    if len(sys.argv) != 1 or mode() not in [(1, 1, 0), (1, 1, 1)]:
        print("Use -B -S, optionally with -O.")
        return 72
    raw = Path(__file__).read_bytes()
    src = raw.decode("ascii")
    tree = ast.parse(src)
    if any(isinstance(n, (ast.Div, ast.Assert)) for n in ast.walk(tree)):
        raise RuntimeError("unexpected syntax")
    if any(isinstance(n, ast.Constant) and isinstance(n.value, float) for n in ast.walk(tree)):
        raise RuntimeError("unexpected constant")
    if b"\r" in raw or not raw.endswith(b"\n") or max(map(len, src.splitlines())) > 115:
        raise RuntimeError("format")
    count, good = algebra()
    flags = ["-B", "-S"] + (["-O"] if mode()[2] else [])
    with tempfile.TemporaryDirectory() as temp:
        for idx, (old, new) in enumerate(changes, 1):
            lines = src.splitlines(keepends=True)
            marks = [i for i, line in enumerate(lines) if line.rstrip().endswith("# @%02d" % idx)]
            if len(marks) != 1 or lines[marks[0]].count(old) != 1:
                raise RuntimeError("ambiguous change %d" % idx)
            lines[marks[0]] = lines[marks[0]].replace(old, new)
            file = Path(temp, "case_%02d.py" % idx)
            file.write_bytes("".join(lines).encode("ascii"))
            result = subprocess.run([sys.executable] + flags + [str(file), "--mutant", "".join(map(str, mode()))],
                                    capture_output=True, timeout=60)
            if not (result.returncode == 41 and not result.stderr and result.stdout.startswith(b"MATH-REJECT: ")):
                raise RuntimeError("survived or nonmathematical failure %d" % idx)
    print("Universal polynomial, signed-angle and transverse-plane checks: PASS")
    print("Ordered-by-slope bases: %d; fixed-origin collisions: %d" % (count, good))
    print("Single-line mathematical mutations rejected: %d/%d" % (len(changes), len(changes)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
