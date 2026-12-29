"""Exact finite controls; none represents an infinite-dimensional M-ideal."""
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from itertools import product
from pathlib import Path


class Mismatch(Exception):
    pass


def need(test, label):
    if not test:
        raise Mismatch(label)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def scale(a, x):
    return tuple(a * z for z in x)


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def sub(x, y):
    return add(x, scale(-1, y))


def gm(x, y):
    a, b = x
    c, d = y
    return (a*c - b*d, a*d + b*c)  # @gprod


def conj(x):
    return x[0], -x[1]


def abs2(x):
    return dot(x, x)


def shear_test():
    # Eventually constant diagonal; last coordinate is the actual infinite tail.
    for n in range(2, 14):
        ident = (1,) * (n + 1)
        p = (1,) + (0,) * n
        def u(x):
            return sub(x, scale(x[-1], p))  # @shear
        def norm(x):
            return max(map(abs, u(x)))
        need(norm(ident) == norm(scale(-1, p)) == 1, "shear normalization")
        for k in range(1, n + 1):
            cut = (1,) * k + (0,) * (n + 1 - k)
            diff = sub(sub(ident, p), cut)  # @minus
            need(u(diff)[0] == -2 and norm(diff) == 2, "corner obstruction")
            need(u(cut) == cut, "compact fixed")
            need(add(u(diff), scale(diff[-1], p)) == diff, "inverse")
        for a in range(-3, 4):
            t = add(scale(a, ident), p)
            need(u(t)[0] == 1 and u(t)[-1] == a, "tail coordinate")


half = F(1, 2)
verts = tuple((s, t * half) for s, t in product((-1, 1), repeat=2)) + ((0, 1), (0, -1))
facets = ((1, 0), (-1, 0)) + tuple((s * half, t) for s, t in product((-1, 1), repeat=2))


def norm(x):
    return max(abs(x[0]), half * abs(x[0]) + abs(x[1]))  # @polygon


def apply(a, x):
    return dot(a[:2], x), dot(a[2:], x)


def radii(a):
    op = max(norm(apply(a, x)) for x in verts)
    vals = [dot(g, apply(a, x)) for x in verts for g in facets if dot(g, x) == 1]  # @incidence
    return op, max(map(abs, vals)), max(vals)  # @radius


def polygon():
    need(all(norm(x) == 1 for x in verts), "all vertices")
    matrices = product(range(-2, 3), repeat=4)
    if sys.argv[1:] == ["--child"]:
        matrices = [(1, -2, 0, 1), (0, 1, 0, 0), (0, 0, 0, 0)]
    for a in matrices:
        op, v, mu = radii(a)
        facop = max(dot(g, apply(a, x)) for g in facets for x in verts)
        need(op == facop and mu <= v <= op, "facet controls")
        need(bool(v) == any(a), "finite positive real index")
        need(radii(tuple(-k for k in a))[1] == v, "symmetric radius")
    need(radii((0, 1, 0, 0)) == (1, half, half), "low real index")
    need(radii((-1, 1, 0, -1))[2] == -half, "real abscissa")
    # For E(x,y)=(y,0), an active modulus facet bounds |f1| by its first coefficient.
    # A tie allows convex mixtures; a zero coordinate allows any smaller modulus.
    profile = ((0, 1), (1, half), (1, 0))
    rows = ((1, 0), (half, 1))
    bound = max(g[0] * x[1] for x in profile for g in rows if dot(g, x) == 1)  # @complexbound
    need(bound == half, "active complex-profile bound")
    for r, i, d in ((1, 0, 1), (3, 4, 5), (-5, 12, 13), (0, -1, 1)):
        theta = F(r, d), F(i, d)
        eta = scale(half, conj(theta))  # @phase
        # Complex unit input (0,1) and norming functional (eta,1).
        need(abs2(eta) == half ** 2 and gm(eta, theta) == (half, 0), "abscissa equality")
        # For each u=t/m the exact inverse is k*I + u*k^2*theta*E.
        for t in (0, 1, 2, 3, 7, 11):
            for m in (1, 2, 3, 5, 9, 12):
                u = F(t, m)
                k = F(1, 1 + u)  # @k
                need(k * (1 + u) == 1, "resolvent diagonal identity")
                diag = k ** m  # @diag
                off = m * u * k ** (m + 1)  # @off
                b, c = F(1), (F(0), F(0))
                for _ in range(m):
                    c = add(scale(k, c), scale(b * u * k * k, theta))  # @rec
                    b *= k
                need(b == diag and c == scale(off, theta), "Gaussian inverse powers")
                exact = max(diag + off * half, off)  # @opformula
                byverts = max(norm((diag*x + off*y, diag*y)) for x, y in profile)
                need(exact == byverts, "complex shear norm")
                ceiling = F(1, 1 + u * half) ** m  # @ceiling
                need(exact <= ceiling and (u != 0 or exact == 1), "decay bound")
                need(exact < 1 or u == 0, "strict dissipativity")


def geometry():
    # Square in Auerbach coordinates. Along each portion the norm is convex.
    sides = [((1, -1), (1, 1)), ((1, 1), (-1, 1)), ((-1, 1), (-1, -1)), ((-1, -1), (1, -1))]
    for m in (3, 9, 17, 31):
        total = F(0)
        loss_count = 0
        for a, b in sides:
            d = sub(b, a)
            gs = []
            us = []
            fs = []
            for i in range(m + 1):
                w = add(a, scale(F(i, m), d))
                f = norm(w)
                g = next(g for g in facets if dot(g, w) == f)
                gs.append(g)
                us.append(scale(F(1, f), w))  # @normalize
                fs.append(f)
            err = F(0)
            actual = us[0]
            weight = F(1)
            for i in range(1, m + 1):
                g, h = gs[i], gs[i-1]
                alpha = dot(g, us[i-1])
                loss = 1 - alpha  # @loss
                gap = dot(sub(g, h), d)  # @slope
                exact = F(fs[i-1] - fs[i] + F(dot(g, d), m), fs[i-1])  # @edge
                need(loss == exact and 0 <= loss <= F(gap, m), "supporting-slope bound")
                actual = scale(dot(g, actual), us[i])  # @proj
                weight *= alpha
                need(actual == scale(weight, us[i]), "exact projection product")
                err += loss
                loss_count += int(loss > 0)
            need(norm(sub(actual, us[-1])) <= err <= F(4, m), "edge product")
            total += err
        need(loss_count and 0 < total <= F(16, m), "corner crossing")
    # Real Euclidean rotations: a nonzero D has zero diagonal states.
    def skew(x):
        return (-x[1], x[0])  # @skew
    for x in product(range(-4, 5), repeat=2):
        need(dot(x, skew(x)) == 0 and abs2(x) == abs2(skew(x)), "real rotation")
    # On C^2 the same matrix has eigenvector (1,i) at eigenvalue -i.
    lam = (0, -1)
    need(gm(lam, (1, 0)) == (0, -1) and gm(lam, (0, 1)) == (1, 0), "complex detection")
    # Nonconstant bounded entire exponential excluded: first Cauchy coefficient <= M/R.
    for rad in (2, 4, 17, 251):
        need(F(1, rad) * rad == 1 and F(1, rad) < 1, "Cauchy coefficient control")
    rot = (F(3, 5), F(4, 5))
    def motion(x, n):
        v = rot if n >= 0 else conj(rot)  # @reverse
        for _ in range(abs(n)):
            x = gm(v, x)
        return x
    x = (F(2, 5), F(-7, 11))
    w = x
    z = x
    for j, axis in enumerate(((1, 0), (0, 1), (F(5, 13), F(12, 13)), rot)):
        def relaxed(y):
            p = scale(dot(y, axis), axis)
            return add(p, scale(F(1, 16), sub(y, p)))  # @relax
        z = relaxed(z)
        w = motion(relaxed(motion(w, -j)), j + 1)  # @moving
        need(w == motion(z, j + 1) and abs2(w) <= abs2(x), "moving-frame telescoping")
    need(relaxed((-rot[1], rot[0])) == scale(F(1, 16), (-rot[1], rot[0])), "transverse damping")
    need(motion(motion(x, 7), -7) == x, "inverse target")


def suite():
    shear_test()
    polygon()
    geometry()


# tag, original fragment, replacement; only the tagged executable line is changed.
changes = (
    ("gprod", "a*c - b*d", "a*c + b*d"),
    ("shear", "x[-1]", "x[0]"),
    ("minus", "sub(ident, p)", "add(ident, p)"),
    ("polygon", "half *", "2 *"),
    ("incidence", "== 1", "!= 1"),
    ("radius", "max(map(abs, vals))", "min(map(abs, vals))"),
    ("complexbound", "g[0] * x[1]", "g[1] * x[1]"),
    ("phase", "conj(theta)", "theta"),
    ("k", "1 + u", "1 + 2*u"),
    ("diag", "** m", "** (m+1)"),
    ("off", "m + 1", "m + 2"),
    ("rec", "k * k", "k"),
    ("opformula", "off * half", "off"),
    ("ceiling", "u * half", "u"),
    ("normalize", "F(1, f)", "F(f)"),
    ("loss", "1 - alpha", "alpha - 1"),
    ("slope", "sub(g, h)", "sub(h, g)"),
    ("edge", "fs[i-1] - fs[i]", "fs[i] - fs[i-1]"),
    ("proj", "dot(g, actual)", "dot(g, us[i])"),
    ("skew", "-x[1]", "x[1]"),
    ("reverse", "else conj(rot)", "else rot"),
    ("relax", "F(1, 16)", "F(1, 8)"),
    ("moving", "-j)", "j)"),
)


def mutants():
    lines = Path(__file__).read_bytes().decode("ascii").splitlines(True)
    with tempfile.TemporaryDirectory(prefix="geometry-check-") as td:
        for tag, old, new in changes:
            out = list(lines)
            ix = [i for i, line in enumerate(out) if line.rstrip().endswith("# @" + tag)]
            need(len(ix) == 1 and out[ix[0]].count(old) == 1, "mutation target " + tag)
            out[ix[0]] = out[ix[0]].replace(old, new)
            need(sum(x != y for x, y in zip(lines, out)) == 1, "physical single line")
            path = Path(td, tag + ".py")
            path.write_bytes("".join(out).encode("ascii"))
            for opts in ([], ["-O"]):
                cmd = [sys.executable, "-B", "-S"] + opts + [os.fspath(path), "--child"]
                proc = subprocess.run(cmd, capture_output=True, check=False)
                need(proc.returncode == 13 and proc.stdout.startswith(b"MATH ") and not proc.stderr,
                     "mutant survived or wrong failure: " + tag)
    print("MUTATIONS %d/%d killed in each mode; arithmetic rejections only" % (len(changes), len(changes)))


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    if sys.argv[1:] == ["--child"]:
        try:
            suite()
        except Mismatch as exc:
            print("MATH " + str(exc))
            return 13
        return 0
    need(sys.argv[1:] in ([], ["--mutate"]), "arguments")
    suite()
    print("PASS shear, 625 polygon matrices, 144 Gaussian Euler powers")
    print("PASS real rotation, complex detection, supporting slopes, moving coordinates")
    if sys.argv[1:]:
        mutants()
    return 0


if __name__ == "__main__":
    sys.exit(main())
