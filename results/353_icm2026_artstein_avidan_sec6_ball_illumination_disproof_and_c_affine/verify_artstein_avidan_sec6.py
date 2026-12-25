"""Exact finite certificates accompanying the analytic proof. Python 3.9+."""
import ast
import itertools
import math
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from pathlib import Path


def need(truth, label):
    if not truth:
        raise ValueError("certificate: " + label)


def sq(x):
    return x * x


def schema():
    radius = pow(10, 18)
    thin = Q(2, radius)
    cut = Q(300, radius)
    return radius, thin, cut


def triangles():
    return [(40, Q(1)), (80, Q(1, 4)), (60, Q(5, 8))]


def triangle(x, y):
    side2 = (4, sq(x + 1) + sq(y), sq(x - 1) + sq(y))
    center = (sq(x) + sq(y) - 1) * Q(1, 2) * Q(1, y)
    rho2 = 1 + sq(center)
    mass = y * sum(side2) * Q(1, 12)
    return side2, rho2, mass


def geometry():
    r, eta, delta = schema()
    need((r, r * eta, r * delta) == (pow(10, 18), 2, 300), "locked rational inputs")
    d = Q(20002, r)
    diameter = 100
    rho = 13000
    mult = Q(1001, 1000)
    need(0 < eta < 1 and r * eta > 1, "strict ellipsoid curvature")
    need(r > eta + diameter, "support sphere admissible")
    d0 = sq(diameter) * Q(1, r - eta)
    need(0 < d0 < r - eta and eta + d0 <= d, "projection collar")
    need(sq(r - eta - d0) + sq(diameter) <= sq(r - eta), "support containment")
    min_s2 = sq(r - eta) - sq(rho)
    need(min_s2 > 0 and sq(mult) * min_s2 >= sq(r), "cap multiplier")
    inflation = 2 * r * eta
    need(inflation == 4, "inflated cap")
    rim = 300 * d + 4 * sq(d)
    fringe = (sq(rho) + inflation) * rim
    need(0 < fringe < Q(1, 100), "collar negligible")
    need(r * 8 * sq(eta) < 1, "nonzero ellipsoid subtraction bounded")
    pts = triangles()
    need(all(pts[0][i] + pts[1][i] == 2 * pts[2][i] for i in range(2)), "midpoint")
    mass_expected = (Q(802, 3), Q(102449, 384), Q(1153085, 3072))
    cr_expected = (Q(640001), Q(10482688289, 64), Q(53066196721, 6400))
    cap_bounds = (Q(81484403, 300000), Q(2573491921, 9600000))
    for index, (x, y) in enumerate(pts):
        edges, cr2, mass = triangle(x, y)
        need(max(edges) < sq(diameter) and cr2 < sq(rho), "triangle dimensions")
        need(cr2 == cr_expected[index] and mass == mass_expected[index], "moments and circumradii")
        # Degree-two barycentric quadrature: three edge midpoints, equal weights.
        midpoints = [
            (Q(0), Q(0)),
            ((x + 1) * Q(1, 2), y * Q(1, 2)),
            ((x - 1) * Q(1, 2), y * Q(1, 2)),
        ]
        c = (sq(x) + sq(y) - 1) * Q(1, 2 * y)
        mean_w = Q(1, 3) * sum(cr2 - sq(px) - sq(py - c) for px, py in midpoints)
        need(mass == y * mean_w, "independent edge midpoint quadrature")
        upper = mult * (mass + inflation * y + fringe)
        if index < 2:
            need(upper < cap_bounds[index] < 280 < r * delta, "both endpoints inside")
        else:
            need(mass > 370 and mass - r * 8 * sq(eta) > 369 > r * delta, "midpoint outside")
    # Section 3.1 Fubini cap penetration at the midpoint edge center p = (a + z_m) * (1 : 2).
    xm, ym = pts[2]
    w_edge_mid = (sq(xm + 1) + sq(ym)) * Q(1, 4)
    need(w_edge_mid > 4 and w_edge_mid * Q(1, 2 * r) > eta, "cap exceeds slab")
    # Concrete off-center fiber intersection illustration: R = 5, vertices (+-3,0,0), centers (0,0,+-4).
    r_ex, w_ex = 5, 9
    e_ex = r_ex - 4
    need(sq(r_ex) - w_ex == sq(4) and e_ex >= Q(w_ex, 2 * r_ex), "off-center fiber check")
    return mass_expected


def trace_second(n, r, lam):
    m = n - 1
    a, b = Q(n, n + 1), Q(1, n + 1)
    ri, si = Q(1, r), Q(1, 1 - r)
    slope = a * ri - b * si
    penalty = a * sq(ri) + b * sq(si)
    t = m - lam
    trace2 = (1 - lam) * t
    return sq(slope * t) - penalty * trace2 - m * slope * t * ri


def numerator(n, r, lam):
    return n * (lam - 2 * n) + (n + 1) * r * (3 * n - 1 - (n + 1) * r)


def spectrum():
    rows = 0
    for n, q, k in itertools.product(range(2, 12), range(2, 12), range(1, 12)):
        for i in range(1, q):
            r = Q(i, q)
            lam = k * (k + n - 2)
            den = sq((n + 1) * r * (1 - r))
            val = trace_second(n, r, lam)
            need(val * den == (n - 1 - lam) * numerator(n, r, lam), "factored constrained Hessian")
            need((k == 1 and val == 0) or (k >= 2 and val < 0), "harmonic signs")
            rows += 1
    # Polynomial identity certificate after removing the common translation factor:
    # variables (n, r, lambda) have separate degree bounds (3, 2, 1) on each side.
    for n, r, lam in itertools.product(range(2, 6), [Q(1, 6), Q(2, 5), Q(7, 8)], [-2, 0]):
        t = n - 1 - lam
        num_l = n - (n + 1) * r
        num_d = n * sq(1 - r) + sq(r)
        poly = sq(num_l) * t - (n + 1) * num_d * (1 - lam)
        poly -= (n - 1) * (n + 1) * num_l * (1 - r)
        need(poly == numerator(n, r, lam), "independent cleared polynomial")
    return rows


def ellipsoid_cross_check():
    # Independent degree-2 verification via volume-preserving ellipsoids r * diag(e^t, e^(-t), 1, ..., 1).
    checks = 0
    for n, q in itertools.product(range(2, 12), range(2, 12)):
        m = n - 1
        lam2 = 2 * n
        t2 = m - lam2
        ea2 = Q(4, n * (n + 2))
        eb0 = Q(2, n)
        for i in range(1, q):
            r = Q(i, q)
            eu2 = sq(r) * ea2
            ew = r * (2 * eb0 - ea2)
            need(r * ew + t2 * eu2 == 0, "ellipsoid volume constraint")
            etr_u2 = sq(r) * (8 - Q(16, n)) + (m + 8) * eu2
            need(etr_u2 == (1 - lam2) * t2 * eu2, "ellipsoid trace square")
            al, be = Q(n, n + 1), Q(1, n + 1)
            inv_r, inv_s = Q(1, r), Q(1, 1 - r)
            ll = al * inv_r - be * inv_s
            dd = al * sq(inv_r) + be * sq(inv_s)
            direct = sq(ll * t2) * eu2 - dd * etr_u2 + ll * m * ew
            need(direct == trace_second(n, r, lam2) * eu2, "ellipsoid spectral match")
            checks += 1
    return checks


def curvature_product():
    cases = 0
    for m in range(1, 7):
        for xs in itertools.combinations_with_replacement(range(5), m):
            # For k_i - 1 = xs[i]^m, expansion and AM-GM on k-element products.
            g = math.prod(xs)
            left = pow(1 + g, m)
            right = math.prod(1 + pow(a, m) for a in xs)
            need(left <= right, "pointwise geometric mean")
            if m >= 2:
                need((left == right) == (min(xs) == max(xs)), "AM-GM rigidity")
            cases += 1
    return cases


def core():
    masses = geometry()
    return masses, spectrum(), ellipsoid_cross_check(), curvature_product()


def audit(src):
    raw = src.encode("ascii")
    need(not src.startswith("#!"), "no shebang")
    need(bytes([13]) not in raw and raw.endswith(bytes([10])), "LF")
    need(max(map(len, raw.splitlines())) <= 115, "physical column limit")
    need(chr(47) not in src and chr(92) not in src, "no slash or backslash")
    need("*" * 2 not in src, "no double star")
    need(".bit" + "_count(" not in src, "Python 3.9 int ops only")
    tree = ast.parse(src)
    for node in ast.walk(tree):
        need(
            not isinstance(node, (ast.Assert, ast.Div, ast.FloorDiv, ast.Pow)),
            "forbidden ast node",
        )
        if isinstance(node, ast.Constant):
            need(
                isinstance(node.value, (int, str, bytes, bool, type(None))),
                "exact constant type",
            )


MUTANTS = (
    ("locked rational inputs", "radius = pow(10, 18)", "radius = pow(10, 16)"),
    ("locked rational inputs", "thin = Q(2, radius)", "thin = Q(1, radius)"),
    ("locked rational inputs", "cut = Q(300, radius)", "cut = Q(400, radius)"),
    ("midpoint", "(60, Q(5, 8))", "(61, Q(5, 8))"),
    ("moments and circumradii", "sq(x - 1) + sq(y)", "sq(x - 2) + sq(y)"),
    ("moments and circumradii", "sq(y) - 1) * Q(1, 2)", "sq(y) + 1) * Q(1, 2)"),
    ("moments and circumradii", "rho2 = 1 + sq(center)", "rho2 = 2 + sq(center)"),
    ("moments and circumradii", "sum(side2) * Q(1, 12)", "sum(side2) * Q(1, 11)"),
    ("projection collar", "d = Q(20002, r)", "d = Q(9000, r)"),
    ("triangle dimensions", "diameter = 100", "diameter = 80"),
    ("triangle dimensions", "rho = 13000", "rho = 12000"),
    ("cap multiplier", "mult = Q(1001, 1000)", "mult = Q(999, 1000)"),
    ("inflated cap", "inflation = 2 * r * eta", "inflation = r * eta"),
    ("collar negligible", "rim = 300 * d", "rim = 30000 * d"),
    ("both endpoints inside", "upper = mult * (mass", "upper = mult * (2 * mass"),
    ("factored constrained Hessian", "slope = a * ri - b * si", "slope = a * ri + b * si"),
    ("factored constrained Hessian", "penalty = a * sq(ri) + b * sq(si)", "penalty = a * sq(ri) - b * sq(si)"),
    ("factored constrained Hessian", "trace2 = (1 - lam) * t", "trace2 = (2 - lam) * t"),
    ("factored constrained Hessian", "- m * slope * t * ri", "+ m * slope * t * ri"),
    ("factored constrained Hessian", "n * (lam - 2 * n)", "n * (lam - 3 * n)"),
    ("factored constrained Hessian", "(3 * n - 1 - (n + 1) * r)", "(3 * n + 1 - (n + 1) * r)"),
    ("harmonic signs", "lam = k * (k + n - 2)", "lam = k * (k + n - 1)"),
    ("pointwise geometric mean", "left = pow(1 + g, m)", "left = pow(2 + g, m)"),
    ("pointwise geometric mean", "right = math.prod(1 + pow(a, m)", "right = math.prod(pow(a, m)"),
)


def run_mutants(src):
    sep = chr(10) + "MUTANTS = ("
    body, marker, catalog = src.partition(sep)
    need(bool(marker), "mutation catalog marker")
    killed = 0
    with tempfile.TemporaryDirectory() as tmp:
        for ix, (tag, before, after) in enumerate(MUTANTS):
            need(body.count(before) == 1, "unique production owner: " + tag)
            changed = body.replace(before, after, 1) + marker + catalog
            path = Path(tmp).joinpath("mutant_%02d.py" % ix)
            path.write_bytes(changed.encode("ascii"))
            expected = ("ValueError: certificate: " + tag).encode("ascii")
            for extra in ([], ["-O"]):
                cmd = [sys.executable, "-B", "-S"] + extra + [str(path), "--core"]
                proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=30)
                need(
                    proc.returncode != 0 and proc.stderr.rstrip().endswith(expected),
                    "mutation detection: " + tag,
                )
                killed += 1
    return len(MUTANTS), killed


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    src = Path(__file__).read_bytes().decode("ascii")
    audit(src)
    masses, harmonics, ellipsoids, products = core()
    if sys.argv[1:] == ["--core"]:
        print("CORE_PASS")
        return
    need(not sys.argv[1:], "unexpected arguments")
    count, runs = run_mutants(src)
    print("A: exact J =", ", ".join(map(str, masses)))
    print("A: R*added volume endpoints < 280, midpoint > 369, threshold = 300")
    print(
        "B and C: constrained spectral rows =",
        harmonics,
        "; ellipsoid cross-checks =",
        ellipsoids,
        "; curvature-product rows =",
        products,
    )
    print(
        "Physical source mutations: %d of %d killed in EACH mode (%d child rejections)."
        % (count, count, runs)
    )


if __name__ == "__main__":
    main()
