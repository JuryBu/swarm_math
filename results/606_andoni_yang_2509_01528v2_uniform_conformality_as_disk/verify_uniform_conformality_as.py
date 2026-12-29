"""Exact checks for the disk-similarity argument. No network access."""
import ast
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def ck(ok, label):
    if not ok:
        raise ValueError(label)


def add(a, b):
    return (a[0] + b[0], a[1] + b[1])  # m01


def sub(a, b):
    return (a[0] - b[0], a[1] - b[1])  # m02


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1]  # m03


def sq(a):
    return dot(a, a)


def cross(a, b):
    return a[0] * b[1] - a[1] * b[0]  # m04


def nonempty(rho, r):
    return 0 < r < 1 + rho  # m05


def full(rho, r):
    return 0 < r < 1 - rho  # m06


def circle_member(rho, r, cosine):
    return rho * rho + 2 * rho * r * cosine + r * r < 1  # m07


def physical_norm2(rho, r, z):
    return (rho + r * z[0]) ** 2 + (r * z[1]) ** 2  # m08


def scaled_margin(rho, r, z):
    return 1 - rho * rho - 2 * rho * r * z[0] - r * r * sq(z)  # m09


def factor_up(k):
    return 1 + k  # m10


def factor_down(k):
    return Q(k, k + 1)  # m11


def transport(k):
    return 2 * (1 + k)  # m12


def dyadic(k, j):
    return factor_down(k) ** j  # m13


def inner_from_boundary(d, k):
    return Q(d, k)  # m14


def outer_from_inner(m, k):
    return m + Q(m, k)  # m15


def protected_gap(d1, d2, k):
    return Q(d1 + d2, k)  # m16


def mid(a, b):
    return ((a[0] + b[0]) * Q(1, 2), (a[1] + b[1]) * Q(1, 2))  # m17


def midpoint_defect(a, b, w):
    return 2 * (sq(sub(a, w)) + sq(sub(b, w))) - sq(sub(a, b))  # m18


def same_length(u, v):
    return sq(u) == sq(v)  # m19


def diagonal_gap(u, v):
    return sq(add(u, v)) - sq(sub(u, v))  # m20


def linear(u, v, z):
    return (u[0] * z[0] + v[0] * z[1], u[1] * z[0] + v[1] * z[1])  # m21


def distance_gap(c, d, z):
    return sq(sub(z, c)) - sq(sub(z, d))  # m22


def linear_gap(c, d, z):
    return 2 * dot(sub(d, c), z) + sq(c) - sq(d)  # m23


def squared_power(z):
    x, y = z
    return (x * x - y * y, 2 * x * y)  # m24


def cmp_sq(n, d, t):
    return n <= t * t * d  # m25


def cap_offset(c, radius):
    return (c[0] - radius, c[1])  # m26


def arc_sum_upper(slope):
    return Q(1) + slope * slope  # m27


def radius_bound_for_ball(delta):
    return 2 * delta  # m28


def scale_bound(r, t):
    return (1 + t) * r  # m29


def solve2(a, b, v, w):
    det = cross(a, b)
    return (Q(v * b[1] - w * a[1], det), Q(a[0] * w - b[0] * v, det))  # m30


def rational_unit(s):
    return (Q(1 - s * s, 1 + s * s), Q(2 * s, 1 + s * s))  # m31


def checks():
    a, b = (2, -3), (5, 7)
    ck(add(a, b) == (7, 4) and sub(a, b) == (-3, -10), "vector")
    ck(dot(a, b) == -11 and cross(a, b) == 29, "polarization")
    for rho in (Q(0), Q(1, 3), Q(3, 5), Q(7, 8)):
        candidates = (Q(1, 16), 1 - rho, Q(1), 1 + rho, Q(2))
        for r in candidates:
            ck(nonempty(rho, r) == ((rho - r) ** 2 < 1), "open nonempty")
            ck(full(rho, r) == ((rho + r) ** 2 < 1), "entire compact circle")
            for t in (Q(-3), Q(-1), Q(0), Q(1, 3), Q(3, 2)):
                z = rational_unit(t)
                ck(sq(z) == 1, "rational circle")
                n = (rho + r * z[0]) ** 2 + r ** 2 * z[1] ** 2
                ck(physical_norm2(rho, r, z) == n, "disk blowup")
                ck(scaled_margin(rho, r, z) == 1 - n, "half-plane expansion")
                ck(circle_member(rho, r, z[0]) == (n < 1), "relative sphere")
    ck(not circle_member(Q(3, 5), Q(4, 5), 0), "excluded circle intersection")
    ck(rational_unit(Q(1)) == (0, 1), "positive semicircle")
    for k in range(1, 6):
        for m in range(1, 8):
            ck(factor_up(k) * m == m + k * m, "two radial steps")
            ck(factor_down(k) * (k + 1) == k, "shrink")
            ck(transport(k) * m == 2 * (m + k * m), "overlapping ball transport")
            ck(k * inner_from_boundary(m, k) == m, "inscribed radius")
            ck(k * outer_from_inner(m, k) == (k + 1) * m, "radial ray")
            ck(k * protected_gap(m, 2 * m, k) == 3 * m, "disjoint target balls")
        for j in range(6):
            ck(dyadic(k, j) * (k + 1) ** j == k ** j, "iteration")
    ck(mid(a, b) == (Q(7, 2), Q(2)), "midpoint")
    for w in ((0, 0), (1, 1), mid(a, b)):
        ck(midpoint_defect(a, b, w) == 4 * sq(sub(w, mid(a, b))), "midpoint identity")
    ck(same_length((3, 4), (0, 5)) and not same_length((3, 4), (3, 5)), "Gram norm")
    ck(diagonal_gap(a, b) == 4 * dot(a, b), "Gram off-diagonal")
    ck(linear(a, b, (2, 3)) == (19, 15), "two columns")
    for v in ((-4, 3), (4, -3)):
        u = (3, 4)
        ck(same_length(u, v) and diagonal_gap(u, v) == 0, "orthogonal pair")
        for z in ((-2, 3), (3, -5), (Q(1, 5), Q(4, 3))):
            ck(sq(linear(u, v, z)) == 25 * sq(z), "similarity in either orientation")
    c, d, e = (-3, 0), (-3, 1), (-4, 2)
    for z in ((0, 0), (0, 4), (2, -1), (Q(1, 5), Q(-5, 2))):
        coords = []
        for p in (d, e):
            gap = sq(sub(z, c)) - sq(sub(z, p))
            ck(distance_gap(c, p, z) == gap == linear_gap(c, p, z), "three anchors")
            coords.append(Q(gap - sq(c) + sq(p), 2))
        ck(solve2(sub(d, c), sub(e, c), *coords) == z, "unique distance reconstruction")
    ck(cap_offset(c, 5) == (-8, 0) and sq(sub((0, 4), c)) == 25, "inward comparator")
    ck(not cmp_sq(9, 4, Q(7, 5)) and cmp_sq(9, 4, Q(3, 2)), "fixed t includes equality")
    ck(squared_power((2, 3)) == (-5, 12), "complex square algebra")
    for n in range(3, 13):
        h = Q(1, 2 ** n)
        rho = 1 - h
        ck(nonempty(rho, 2 * h) and not full(rho, 2 * h), "cusp clipped circle")
        ck(circle_member(rho, 2 * h, -1) and circle_member(rho, 2 * h, 0), "two admissible rays")
        base = squared_power((h, 0))
        inward = squared_power((3 * h, 0))
        lateral = squared_power((h, -2 * h))
        ck(sq(sub(inward, base)) == 64 * h ** 4, "cusp inward chord")
        ck(sq(sub(lateral, base)) == 32 * h ** 4, "cusp lateral chord")
        ck(sq(sub(inward, base)) == 2 * sq(sub(lateral, base)), "cusp obstruction")
        # Circle arc in stereographic coordinates, endpoints at parameters -h and h.
        # For parameter v in [-h,h], chord to endpoint has denominator sqrt(1+v*v).
        # Sum over the endpoints is chord(endpoints)*sqrt((1+h*h)/(1+v*v)).
        for v in (-h, -h * Q(1, 3), Q(0), h * Q(2, 3), h):
            left, right, pt = rational_unit(-h), rational_unit(h), rational_unit(v)
            ck(sq(sub(right, left)) == Q(16 * h * h, (1 + h * h) ** 2), "boundary chord")
            den = (1 + h * h) * (1 + v * v)
            ck(sq(sub(pt, left)) * den == 4 * (v + h) ** 2, "arc left chord")
            ck(sq(sub(pt, right)) * den == 4 * (h - v) ** 2, "arc right chord")
            ratio2 = Q((2 * h) ** 2 * 4, den) * Q(1, sq(sub(right, left)))
            ck(ratio2 == Q(1 + h * h, 1 + v * v), "arc exact squared sum")
            ck(1 <= ratio2 <= arc_sum_upper(h) and arc_sum_upper(h) == 1 + h ** 2, "arc bound")
        ck(radius_bound_for_ball(h) == h + h, "ball diameter convention")
        ck(scale_bound(h, Q(5, 3)) == h + Q(5, 3) * h, "shrinking triple")


WRONG = (
    "(a[0] - b[0], a[1] + b[1])",
    "(a[0] - b[0], a[1] + b[1])",
    "a[0] * b[0] - a[1] * b[1]",
    "a[0] * b[1] + a[1] * b[0]",
    "0 < r <= 1 + rho",
    "0 < r <= 1 - rho",
    "rho * rho + 2 * rho * r * cosine + r * r <= 1",
    "(rho - r * z[0]) ** 2 + (r * z[1]) ** 2",
    "1 - rho * rho - rho * r * z[0] - r * r * sq(z)",
    "k",
    "Q(k, k + 2)",
    "1 + k",
    "factor_down(k) ** (j + 1)",
    "Q(d, k + 1)",
    "m - Q(m, k)",
    "Q(max(d1, d2), k)",
    "((a[0] + b[0]) * Q(1, 3), (a[1] + b[1]) * Q(1, 2))",
    "2 * (sq(sub(a, w)) + sq(sub(b, w))) + sq(sub(a, b))",
    "sq(u) != sq(v)",
    "sq(add(u, v)) + sq(sub(u, v))",
    "(u[0] * z[0] + v[0] * z[1], v[1] * z[0] + u[1] * z[1])",
    "sq(sub(z, d)) - sq(sub(z, c))",
    "2 * dot(sub(c, d), z) + sq(c) - sq(d)",
    "(x * x + y * y, 2 * x * y)",
    "n < t * t * d",
    "(c[0] + radius, c[1])",
    "Q(1) - slope * slope",
    "delta",
    "t * r",
    "(Q(v * b[1] + w * a[1], det), Q(a[0] * w - b[0] * v, det))",
    "(Q(1 - s * s, 1 + s * s), Q(s, 1 + s * s))",
)


def lint(data):
    ck(data.isascii() and b"\r" not in data and data.endswith(b"\n"), "file encoding")
    ck(not data.startswith(b"#!") and max(map(len, data.splitlines())) <= 115, "file format")
    for item in ast.walk(ast.parse(data)):
        ck(not isinstance(item, (ast.Div, ast.Assert)), "forbidden syntax")
        ck(not (isinstance(item, ast.Constant) and isinstance(item.value, float)), "floating literal")


def mutations(data):
    lines = data.decode("ascii").splitlines(True)
    with tempfile.TemporaryDirectory() as directory:
        for j, formula in enumerate(WRONG, 1):
            tag = "  # m%02d\n" % j
            hits = [i for i, line in enumerate(lines) if line.endswith(tag)]
            ck(len(hits) == 1, "mutation site")
            i = hits[0]
            altered = lines.copy()
            altered[i] = "    return " + formula + tag
            ck(sum(x != y for x, y in zip(lines, altered)) == 1, "one changed line")
            raw = "".join(altered).encode("ascii")
            lint(raw)
            path = Path(os.path.join(directory, "mutant_%02d.py" % j))
            path.write_bytes(raw)
            ck(path.read_bytes() == raw, "mutant readback")
            flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            proc = subprocess.run([sys.executable] + flags + [str(path)], capture_output=True)
            ck(proc.returncode == 1 and not proc.stderr and proc.stdout.startswith(b"FAIL "), "not killed")
            print("KILLED %02d: %s" % (j, proc.stdout.decode("ascii").strip()[5:]))
    print("PASS %d unique single-line physical mutations." % len(WRONG))


def main():
    data = Path(__file__).read_bytes()
    lint(data)
    checks()
    if sys.argv[1:] == ["--mutate"]:
        mutations(data)
    else:
        ck(not sys.argv[1:], "usage")
        print("PASS: relative circles and moving disks; compactness and tangent-ball estimates.")
        print("PASS: midpoint and Gram rigidity; three-anchor recovery; normalized ratios.")
        print("PASS: clipped-circle cusp obstruction and small-arc algebra.")
        print("Exact finite models; the compactness and topological steps are proved in the manuscript.")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except ValueError as exc:
        print("FAIL " + str(exc))
        sys.exit(1)
