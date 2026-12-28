"""Exact finite checks accompanying the plane two-form arguments. Run with no options."""
import ast
import math
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as Q

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Failure(Exception):
    pass


def require(ok, label):
    if not ok:
        raise Failure(label)


def mono(i, j, c=1):
    return {(i, j): Q(c)} if c else {}


def add(a, b):
    c = a.copy()
    for k, v in b.items():
        c[k] = c.get(k, 0) + v  # M01
    return {k: v for k, v in c.items() if v}


def mul(a, b):
    c = {}
    for (i, j), v in a.items():
        for (r, s), w in b.items():
            k = (i + r, j + s)  # M02
            c[k] = c.get(k, 0) + v * w  # M03
    return {k: v for k, v in c.items() if v}


def scale(a, c):
    return {k: v * c for k, v in a.items() if c}  # M04


def power(a, n):
    c = mono(0, 0)
    for _ in range(n):
        c = mul(c, a)  # M05
    return c


def diff(a, axis):
    out = {}
    for (i, j), v in a.items():
        k = i if axis == 0 else j
        if k:
            out[i - int(axis == 0), j - int(axis == 1)] = k * v  # M06
    return out


def jac(a, b):
    return add(mul(diff(a, 0), diff(b, 1)), scale(mul(diff(a, 1), diff(b, 0)), -1))  # M07


def degree(a):
    return max(i + j for i, j in a)  # M08


def subst(a, b, c):
    out = {}
    for (i, j), val in a.items():
        require(min(i, j) >= 0, "polynomial substitution")
        out = add(out, scale(mul(power(b, i), power(c, j)), val))  # M09
    return out


def pullorder(r, e):
    return e * (r + 1) - 1  # M10


def blow(r, s):
    return r + s + 1  # M11


def residue(e, r):
    return e * r  # M12


def plane_infty(d):
    return d - 3  # M13


def cone_degree(a, n):
    return a + 2 * n  # M14


def binary_floor(m, top, gap):
    return m * top - gap  # M15


def jac_ceiling(u, v):
    return u + v - 2  # M16


def cone_floor(m, top):
    return (m - 1) * top + 2  # M17


def exact_height(m):
    return 3 * m - 1  # M18


def plane_genus(d):
    return (d - 1) * (d - 2) // 2  # M19


def quotient_genus(m):
    return (m - 1) ** 2  # M20


def euler_curve(g):
    return 2 - 2 * g  # M21


def quadratic_cone(a, p, q):
    return mul(a, power(p, 2)), mul(a, mul(p, q)), mul(a, power(q, 2))  # M22


def rotated(m):
    return add(power(add(ONE, Y), 2 * m), scale(power(Y, 2 * m), -1))  # M23


def upper_flag(m):
    return scale(add(ONE, mul(power(X, m), rotated(m))), 2)  # M24


def intersections(xs, ys):
    return xs[0] * ys[0] - sum(i * j for i, j in zip(xs[1:], ys[1:]))  # M25


def det2(a, b, c, d):
    return a * d - b * c  # M26


def compose_degree(indices, degrees):
    return sum(e * f for e, f in zip(indices, degrees))  # M27


def elliptic_composite_degree(e, f):
    return e * e * f  # M28


def ratio(a, b):
    return Q(a, b)  # M29


X, Y, ONE = mono(1, 0), mono(0, 1), mono(0, 0)
MUTATIONS = [
    ("+ v", "- v"), ("j + s", "j - s"), ("v * w", "v + w"), ("v * c", "v + c"),
    ("mul(c, a)", "add(c, a)"), ("k * v", "v"), (", -1)", ", 1)"), ("i + j", "i - j"),
    ("power(c, j)", "power(c, i)"), ("r + 1", "r - 1"), ("s + 1", "s - 1"), ("e * r", "e + r"),
    ("d - 3", "d - 2"), ("2 * n", "3 * n"), ("- gap", "+ gap"), ("v - 2", "v - 1"),
    ("m - 1", "m + 1"), ("m - 1", "m + 1"), ("d - 2", "d + 2"), ("m - 1", "m + 1"),
    ("2 - 2", "2 + 2"), ("power(q, 2)", "power(q, 3)"), (", -1)", ", 1)"), (", 2)", ", 3)"),
    ("- sum", "+ sum"), ("b * c", "b + c"), ("e * f", "e + f"), ("e * e", "e + e"), ("Q(a, b)", "Q(b, a)")
]


def check_degree_four():
    p = add(power(X, 3), scale(X, -1))
    a = power(add(power(X, 2), ONE), 2)
    b = scale(p, 4)
    w = add(mul(diff(a, 0), b), scale(mul(a, diff(b, 0)), -1))
    left = scale(mul(b, add(power(a, 3), scale(mul(a, power(b, 2)), -1))), 4)
    require(left == mul(p, power(w, 2)), "cleared duplication differential")
    require(degree(a) == 4 and degree(b) == 3, "degree-four map")
    for root in (Q(-1), Q(0), Q(1)):
        require(sum(v * root ** i for (i, _), v in a.items()) != 0, "no cancellation at branch points")
    require(elliptic_composite_degree(2, 1) == 4, "duplication degree")


def cases():
    require(add(mono(1, 1, 4), mono(1, 1, -1)) == mono(1, 1, 3), "sum")
    require(mul(mono(1, -1, 2), mono(1, 3, 4)) == mono(2, 2, 8), "product")
    require(scale(X, 7) == mono(1, 0, 7), "scalar")
    require(power(Y, 3) == mono(0, 3), "power")
    require(diff(mono(-2, 1, 3), 0) == mono(-3, 1, -6), "Laurent derivative")
    require(jac(Y, X) == mono(0, 0, -1), "orientation")
    require(degree(mono(3, 4)) == 7, "total degree")
    require(subst(mono(1, 2), Y, X) == mono(2, 1), "substitution")
    require(pullorder(-3, 2) == -5 and pullorder(-1, 5) == -1, "ramification order")
    require(blow(-3, 0) == -2 and blow(-1, -1) == -1, "exceptional order")
    require(residue(3, Q(2, 5)) == Q(6, 5), "tame residue")
    require(plane_infty(6) == 3, "canonical infinity")
    require(cone_degree(1, 1) == 3, "cone coordinates")
    require(binary_floor(3, 3, 1) == 8, "simple root")
    require(jac_ceiling(3, 5) == 6, "Jacobian degree")
    require(cone_floor(3, 3) == 8, "quotient lower bound")
    require(exact_height(5) == 14, "sharp height")
    require(plane_genus(6) == 10 and quotient_genus(3) == 4, "genus")
    require(euler_curve(4) == -6, "Riemann-Hurwitz")
    require(quadratic_cone(X, ONE, Y) == (X, mono(1, 1), mono(1, 2)), "rank-one cone")
    require(rotated(2) == {(0, i): math.comb(4, i) for i in range(4)}, "leading cancellation")
    require(upper_flag(2).get((0, 0)) == 2, "flag scale")
    require(intersections((1, 2), (1, 3)) == -5, "intersection")
    require(det2(4, 1, 2, 3) == 10, "determinant")
    require(compose_degree((1, 3), (2, 4)) == 14, "finite degree")
    require(elliptic_composite_degree(3, 2) == 18, "isogeny degree")
    require(ratio(2, 3) * 3 == 2, "rational multiplier")
    # Independent Laurent computation of quotient maps and exceptional chart.
    u, v = mono(2, 0), mono(-1, 1)
    require(jac(u, v) == mono(0, 0, 2), "quotient Jacobian")
    require(jac(mono(-1, 0), mono(1, 1)) == mono(-1, 0, -1), "nonzero exact Weyl residue")
    check_degree_four()
    count = 0
    for m in range(3, 13):
        g = upper_flag(m)
        f = add(ONE, add(power(add(X, Y), 2 * m), scale(power(Y, 2 * m), -1)))
        require(subst(g, u, v) == mul(f, jac(u, v)), "sharp quotient identity")
        require(degree(f) == 2 * m and degree(g) == exact_height(m), "exact degrees")
        require(euler_curve(plane_genus(2 * m)) == 2 * euler_curve(quotient_genus(m)) - 2 * m, "branch count")
        for n in range(1, 6):
            for ell in range(n):
                for ad in (1, 2):
                    top, gap = cone_degree(ad, n), n - ell
                    pol = add(power(add(mono(ell, 0), mono(0, n)), 2 * m), scale(mono(0, 2 * m * n), -1))
                    dnum = degree(mul(mono(ad * m, 0), pol))
                    require(dnum == binary_floor(m, top, gap), "weighted top")
                    require(dnum - (top - gap) + 2 == cone_floor(m, top), "lower witness")
                    count += 1
    for r in range(-5, 6):
        for e in range(1, 8):
            for d in range(1, 6):
                require(pullorder(pullorder(r, e), d) == pullorder(r, e * d), "tower")
                require(pullorder(r, e) < 0 if r < 0 else pullorder(r, e) >= 0, "sign")
    for a, b in [(-3, -2), (-1, 0), (0, 0), (2, -1)]:
        # x=t, y=t*s in the exceptional chart.
        require(mul(mono(a + b, b), jac(X, mono(1, 1))) == mono(blow(a, b), b), "blowup chart")
    for a, b in [(1, 3), (2, -1), (-2, 5)]:
        for c, d in [(0, 2), (4, 1), (-1, -2)]:
            lhs = jac(mono(a, b), mono(c, d))
            require(lhs == mono(a + c - 1, b + d - 1, det2(a, b, c, d)), "monomial map")
    require(compose_degree([2], [1]) == 2, "quadratic ramification")
    # Negative definiteness survives one blowdown (the old exceptional basis is diagonal).
    a, b = (0, 1, -1), (0, 0, 1)
    aa, ab, bb = intersections(a, a), intersections(a, b), intersections(b, b)
    require(aa == -2 and bb == -1 and ab == 1 and det2(aa, ab, ab, bb) == 1, "exceptional matrix")
    return count


def run_mutants(raw):
    lines = raw.decode("ascii").splitlines(True)
    modes = (("-B", "-S"), ("-B", "-S", "-O"))
    with tempfile.TemporaryDirectory() as td:
        for i, (before, after) in enumerate(MUTATIONS, 1):
            marker = "# M%02d" % i
            idx = [j for j, line in enumerate(lines) if line.rstrip().endswith(marker)]
            require(len(idx) == 1, "mutation marker")
            j = idx[0]
            require(lines[j].count(before) == 1, "mutation context")
            changed = list(lines)
            changed[j] = changed[j].replace(before, after)
            require(sum(x != y for x, y in zip(lines, changed)) == 1, "physical line count")
            filename = os.path.join(td, "case_%02d.py" % i)
            with open(filename, "wb") as fp:
                fp.write("".join(changed).encode("ascii"))
            for mode in modes:
                res = subprocess.run([sys.executable, *mode, filename, "--cases"], capture_output=True)
                require(res.returncode == 23 and res.stdout.startswith(b"REJECT ") and not res.stderr, "mutant")
    return len(MUTATIONS)


def main():
    raw = open(__file__, "rb").read()
    require(raw.isascii() and raw.endswith(b"\n") and b"\r" not in raw, "encoding")
    require(max(map(len, raw.splitlines())) <= 115, "width")
    tree = ast.parse(raw)
    bad = {"Div", "Assert"}
    require(not any(type(t).__name__ in bad for t in ast.walk(tree)), "syntax")
    require(not any(isinstance(t, ast.Constant) and isinstance(t.value, float) for t in ast.walk(tree)), "float")
    count = cases()
    if sys.argv[1:] == ["--cases"]:
        print("PASS", count)
    else:
        require(not sys.argv[1:], "arguments")
        mutants = run_mutants(raw)
        print("Exact Jacobian, degree, ramification, residue and intersection checks: PASS")
        print("Weighted top-degree witnesses:", count)
        print("Physical single-line mutants rejected in each of two modes:", mutants)
        print("Heights for the sextic and its fixed subfield: 6 and 8")


if __name__ == "__main__":
    try:
        main()
    except Failure as exc:
        print("REJECT", str(exc))
        sys.exit(23)
