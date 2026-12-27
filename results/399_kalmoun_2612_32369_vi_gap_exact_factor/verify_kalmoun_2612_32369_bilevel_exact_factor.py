"""Exact interval and identity certificates for a variational-inequality gap example.

Run with -B -S, optionally -O. By default both physical-mutant modes are tested.
The algebraic inequalities in the paper, not sampling, treat general operators.
"""
import ast
import hashlib
import itertools
import math
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Failure(Exception):
    pass


def check(condition, name):
    if not condition:
        raise Failure(name)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def matvec(m, p):
    return tuple(dot(row, p) for row in m)


def norm2(a):
    return dot(a, a)


def norm1(a):
    return sum(map(abs, a))


def plus(a, b):
    return tuple(x + y for x, y in zip(a, b))


def scalar_gap(r, t, val):
    return (r + abs(t)) * abs(val)  # M:scalar_support


def skew(n, b):
    return ((n, -b), (b, n))  # M:skew


def psi(t, h):
    w = abs(t - 1)
    if w <= h:
        return Q(1)  # M:plateau
    if w < 2 * h:
        return 2 - w * Q(1, h)  # M:shoulder
    return Q(0)  # M:outside


def derivative(t, h, n, ell):
    return ell - (ell - n) * psi(t, h)  # M:gradient


def primitive(t, h, n, ell):
    # Integrate the represented broken line exactly; no mesh discretization.
    if t < 0:
        return ell * t  # M:negative
    pts = [Q(0)] + [v for v in [1 - 2*h, 1 - h, 1 + h, 1 + 2*h] if 0 < v < t] + [t]
    total = Q(0)
    for lft, rgt in zip(pts, pts[1:]):
        ends = derivative(lft, h, n, ell) + derivative(rgt, h, n, ell)
        total += (rgt - lft) * ends * Q(1, 2)  # M:integration
    return total


def certificate_global(n, b, ell, r):
    h = Q(1, 16*r)  # M:width
    eta = r * ell  # M:eta
    k = Q(ell, n)  # M:kappa
    check(h * r == Q(1, 16), "width")
    check(eta == r * ell and k * n == ell, "moduli")
    m = skew(n, b)
    c1, c2 = tuple(zip(*m))
    check(m[0][1] == -b and m[1][0] == b and b > 0, "orientation")
    check(dot(c1, c2) == 0 and norm2(c1) == norm2(c2) == ell**2, "scaled rotation")
    check(m[0][0] == m[1][1] == n and m[0][1] + m[1][0] == 0, "strong monotonicity")
    pts = [-r, Q(0), 1 - 2*h, 1 - h, Q(1), 1 + h, 1 + 2*h, r]
    slopes = [ell, ell, ell, n, n, n, ell, ell]
    check([derivative(t, h, n, ell) for t in pts] == slopes, "derivative knots")
    check(derivative(1 + Q(3, 2)*h, h, n, ell) == Q(ell+n, 2), "shoulder midpoint")
    check(primitive(Q(0), h, n, ell) == 0, "solution")
    v = primitive(-r, h, n, ell)
    check(v == -r*ell, "left endpoint")
    for i, (lft, rgt) in enumerate(zip(pts, pts[1:])):
        delta = rgt - lft
        lo, hi = slopes[i:i+2]
        check(delta > 0 and min(lo, hi) >= n and max(lo, hi) <= ell, "whole linear segment")
        check(v == primitive(lft, h, n, ell), "primitive interface")
        # A(l+delta*s)=v+e1*s+e2*s^2; integrate its two endpoint slopes.
        e1 = delta * lo  # M:first_coefficient
        e2 = delta * (hi - lo) * Q(1, 2)  # M:second_coefficient
        check(v + e1 + e2 == primitive(rgt, h, n, ell), "piece integral")
        # G_scalar - eta*abs(t), including the entire negative interval.
        sgn = -1 if rgt <= 0 else 1
        c0 = (r + sgn*lft)*sgn*v - eta*sgn*lft  # M:slack_constant
        a1 = (r + sgn*lft)*sgn*e1 + delta*v - eta*sgn*delta  # M:slack_linear
        a2 = (r + sgn*lft)*sgn*e2 + delta*e1  # M:slack_quadratic
        a3 = delta * e2  # M:slack_cubic
        coeffs = (c0, a1, a2, a3)
        for s in (Q(0), Q(1, 3), Q(2, 3), Q(1)):
            point = lft + delta*s
            actual = scalar_gap(r, point, primitive(point, h, n, ell)) - eta*abs(point)
            check(sum(a*s**j for j, a in enumerate(coeffs)) == actual, "interval polynomial")
        # Exact conversion from power basis to cubic Bernstein coefficients.
        bern = tuple(sum(Q(math.comb(i0, j), math.comb(3, j))*coeffs[j] for j in range(i0+1))
                     for i0 in range(4))
        check(min(bern) >= 0, "global interval certificate")
        v += e1 + e2
    deficit = ell*r - v
    check(deficit == 3*h*(ell-n), "notch area")
    # Near zero: exact scalar gap equals r*ell*t+ell*t^2, so no larger eta works.
    probe = Q(1, 5)
    check(scalar_gap(r, probe, primitive(probe, h, n, ell)) == eta*probe + ell*probe**2, "sharp eta")
    return m, h, eta


def transverse_gap(r, m, u):
    bu = matvec(m, u)
    return dot(u, bu) + r*norm1(bu)  # M:box_support


def certificate_local(n, b, ell, r, m, h, eta):
    a = primitive(Q(1), h, n, ell)
    check(a == ell - Q(3, 2)*h*(ell-n), "central primitive")
    g = a + (r+1)*n  # M:central_slope
    mu = Q(1, g)  # M:penalty
    beta = Q(1)  # M:objective
    check(mu*(a + (r+1)*n) == beta == 1 and mu > 0, "tilt cancellation")
    check(a > 0 and scalar_gap(r, 1, a) > 0, "infeasible")
    for v in (Q(0), Q(-1, 2)*h, Q(1, 2)*h, h):
        diff = scalar_gap(r, 1+v, primitive(1+v, h, n, ell)) - scalar_gap(r, 1, a)
        check(diff == g*v + n*v**2, "plateau polynomial")
        for u in ((0, 0), (0, 1), (-1, 0), (1, -1), (Q(1, 7), Q(-2, 9))):
            bu = matvec(m, u)
            support = max(dot(bu, (u[0]-i*r, u[1]-j*r)) for i, j in itertools.product((-1, 1), repeat=2))
            block = transverse_gap(r, m, u)
            check(block == support and block == n*norm2(u) + r*norm1(bu), "box vertex check")
            check(norm1(bu)**2 >= ell**2*norm2(u), "block lower bound")
            linear = g*v + r*norm1(bu)  # M:full_direction
            quad = n*(v**2 + norm2(u))  # M:full_curvature
            check(diff + block == linear + quad, "direction and curvature")
            for x in (0, 1):
                actual = x**2 - v + mu*(diff + block)
                expected = x**2 + mu*(n*v**2 + block)
                check(actual == expected and ((actual == 0) == (x == v == norm2(u) == 0)), "strict minimum")
    # An explicit almost-sharp c. The independent construction below also works for any fixed c<k.
    c = Q(ell, n) - Q(2*ell*(n+ell), r*n**2)  # M:target
    check(0 < c < Q(ell, n) and c < mu*eta < Q(ell, n), "sharpness ratio")
    check(r*(ell-c*n) > c*(ell+n), "radius sufficient")
    return mu*eta


def upper_algebra(n, ell, eta):
    k = Q(ell, n)
    R = Q(eta, ell)
    cut = Q(R, 3*k)  # M:cut
    # At a=cut the polynomial nu*r^2 - nu*R*r + eta*a is a square plus positive slack.
    center = Q(R, 2)  # M:square_center
    slack = n*R**2*Q(1, 12)  # M:square_slack
    check(-2*n*center == -n*R and n*center**2 + slack == eta*cut and slack > 0, "far square")
    check((1+k)*cut < R and ell*cut < eta, "ball and normal clearance")
    # In R-a<=r<R, write r=R-a+s. The descent numerator is
    # nu*r*s + a*(eta-nu*r), strictly positive for a>0 and k>=1.
    # Match coefficients in formal polynomial variables r and a.
    def numerator(r, a):
        return n*r**2 - n*R*r + eta*a  # M:descent
    for r in (0, 1, 2):
        for a in (0, 1):
            check(numerator(r, a) == n*r*(r-R+a) + a*(eta-n*r), "near polynomial")
    check(n*R <= eta and n*R == Q(eta, k), "radius price")


def abstract_endpoint():
    v, e = (3, 4), (1, 0)
    d = (Q(-9, 5), Q(-12, 5))  # M:abstract_d
    minus = ((3, 4), (-4, 3))
    check(norm2(d) == 9 and norm2(v) == 25, "step data")
    check(matvec(minus, d) == (-15, 0) and dot(plus(v, matvec(minus, d)), plus(e, d)) == 0, "step sum")
    check(plus(e, d)[0] < 0, "strip endpoint")


def run_certificates(quiet=False):
    abstract_endpoint()
    for n, b, ell in ((3, 4, 5), (4, 3, 5), (5, 12, 13), (8, 15, 17), (Q(7, 3), 8, Q(25, 3))):
        last = Q(0)
        for r in (64, 127, 509):
            m, h, eta = certificate_global(n, b, ell, r)
            ratio = certificate_local(n, b, ell, r, m, h, eta)
            upper_algebra(n, ell, eta)
            check(ratio > last, "approach from below")
            last = ratio
        if not quiet:
            print("nu=%s L=%s k=%s largest tested mu*eta=%s" % (n, ell, Q(ell, n), last))


# Each marker belongs to one actual production line. Compile and run a new physical file.
MUTATIONS = (
    ("scalar_support", "+ abs(t)", "- abs(t)"),
    ("skew", "-b", "b"),
    ("plateau", "Q(1)", "Q(0)"),
    ("shoulder", "2 -", "3 -"),
    ("outside", "Q(0)", "Q(1)"),
    ("gradient", "ell - (", "ell + ("),
    ("negative", "ell * t", "ell * t + 1"),
    ("integration", "Q(1, 2)", "Q(1, 3)"),
    ("width", "16*r", "18*r"),
    ("eta", "r * ell", "r * n"),
    ("kappa", "Q(ell, n)", "Q(n, ell)"),
    ("first_coefficient", "delta * lo", "delta * hi"),
    ("second_coefficient", "hi - lo", "lo - hi"),
    ("slack_constant", "- eta*", "+ eta*"),
    ("slack_linear", "+ delta*v", "- delta*v"),
    ("slack_quadratic", "+ delta*e1", "- delta*e1"),
    ("slack_cubic", "delta * e2", "-delta * e2"),
    ("box_support", "+ r*", "- r*"),
    ("central_slope", "(r+1)", "(r-1)"),
    ("penalty", "Q(1, g)", "Q(2, g)"),
    ("objective", "Q(1)", "Q(2)"),
    ("full_direction", "+ r*", "- r*"),
    ("full_curvature", "+ norm2", "- norm2"),
    ("target", " - Q(", " + Q("),
    ("cut", "3*k", "4*k"),
    ("square_center", "Q(R, 2)", "Q(R, 3)"),
    ("square_slack", "Q(1, 12)", "Q(1, 10)"),
    ("descent", "+ eta*a", "- eta*a"),
    ("abstract_d", "Q(-9, 5)", "Q(9, 5)"),
)


def audit(path):
    raw = path.read_bytes()
    txt = raw.decode("ascii")
    check(b"\r" not in raw and raw.endswith(b"\n") and not raw.startswith(b"#!"), "source bytes")
    check(max(map(len, txt.splitlines())) <= 115, "source width")
    nodes = list(ast.walk(ast.parse(txt)))
    check(not any(isinstance(n, (ast.Div, ast.Assert)) for n in nodes), "source syntax")
    check(not any(isinstance(n, ast.Constant) and isinstance(n.value, float) for n in nodes), "source floats")
    return txt


def physical_suite(txt):
    seen = set()
    with tempfile.TemporaryDirectory() as td:
        for mark, old, new in MUTATIONS:
            lines = txt.splitlines(True)
            ids = [i for i, s in enumerate(lines) if s.rstrip().endswith("# M:" + mark)]
            check(len(ids) == 1 and lines[ids[0]].count(old) == 1, "mutation owner " + mark)
            lines[ids[0]] = lines[ids[0]].replace(old, new)
            path = Path(td).joinpath(mark + ".py")
            path.write_bytes("".join(lines).encode("ascii"))
            seen.add(hashlib.sha256(path.read_bytes()).digest())
            for opts in ([], ["-O"]):
                argv = [sys.executable, "-B", "-S"] + opts + [str(path), "--child"]
                run = subprocess.run(argv, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=15)
                check(run.returncode == 3 and run.stderr.startswith(b"CERT_FAIL:"),
                      "survivor or nonmathematical error: " + mark + " " + str(opts))
            print("KILLED normal/optimized " + mark)
    check(len(seen) == len(MUTATIONS) >= 22, "mutant hashes")
    print("PHYSICAL_MUTANTS=%d in each mode" % len(seen))


def main():
    args = sys.argv[1:]
    check(args in ([], ["--child"], ["--certificates"]), "usage")
    if args == ["--child"]:
        run_certificates(True)
        print("CHILD_OK")
        return
    txt = audit(Path(__file__))
    run_certificates()
    if not args:
        physical_suite(txt)
    print("PASS")


if __name__ == "__main__":
    try:
        main()
    except Failure as exc:
        print("CERT_FAIL:" + str(exc), file=sys.stderr)
        sys.exit(3)
