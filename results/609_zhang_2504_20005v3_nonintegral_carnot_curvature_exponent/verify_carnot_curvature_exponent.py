"""Finite exact checks accompanying the deformation argument; not a proof of compactness."""
import itertools
import math
from fractions import Fraction as F
import os
from pathlib import Path
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Failure(Exception):
    pass


def check(ok, name):
    if not ok:
        raise Failure(name)


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def mul(c, x):
    return tuple(c * a for a in x)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def basis(n):
    return [tuple(int(i == j) for i in range(n)) for j in range(n)]


def cross(x, y):
    return (x[1] * y[2] - x[2] * y[1],
            x[2] * y[0] - x[0] * y[2],
            x[0] * y[1] - x[1] * y[0])


def bracket(a, x, y):
    u = mul(x[0], y[1:])
    v = mul(-y[0], x[1:])
    w = mul(a, cross(x[1:], y[1:]))
    return add(add(u, v), w)


def J(a, v, x):
    b, c, d = v
    h, i, j, k = x
    return (-b * i - c * j - d * k,
            b * h - a * d * j + a * c * k,
            c * h + a * d * i - a * b * k,
            d * h - a * c * i + a * b * j)


def det(cols):
    rows = [list(map(F, row)) for row in zip(*cols)]
    result = F(1)
    for j in range(len(rows)):
        pivot = next((i for i in range(j, len(rows)) if rows[i][j]), None)
        if pivot is None:
            return F(0)
        if pivot != j:
            rows[j], rows[pivot] = rows[pivot], rows[j]
            result = -result
        h = rows[j][j]
        result *= h
        for i in range(j + 1, len(rows)):
            b = F(rows[i][j], h)
            for k in range(j + 1, len(rows)):
                rows[i][k] -= b * rows[j][k]
    return result


def gram(a, x):
    h = x[0] ** 2
    s = dot(x[1:], x[1:])
    f = h + a ** 2 * s
    g = h + s
    return g * f ** 2


def logjet(a, x, v):
    # Half the horizontal derivative of log(det Gram) in direction J_v x.
    h = x[0]
    s = dot(x[1:], x[1:])
    numerator = 2 * h * (a ** 2 - 1) * dot(v, x[1:])
    denominator = h ** 2 + a ** 2 * s
    return F(numerator, denominator)


def jet(a, x, v):
    """Time-one endpoint as a polynomial in rv through order two."""
    y = J(a, v, x)
    z = J(a, v, y)
    x1 = mul(F(1, 2), y)
    x2 = mul(F(1, 6), z)
    z1 = mul(F(1, 12), bracket(a, x, y))
    z2 = mul(F(1, 24), bracket(a, x, z))
    return (x1, x2, z1, z2)


def flowjet(a, x, v):
    # Integrate x'=exp(sJ)xi, z'=[x,x']/2 coefficientwise, independently.
    p = [x]
    for i in range(2):
        p.append(J(a, v, p[-1]))
    b = []
    for n in (1, 2):
        z = (0, 0, 0)
        for i in range(n + 1):
            j = n - i
            den = 2 * (n + 2) * math.factorial(i + 1) * math.factorial(j)
            z = add(z, mul(F(1, den), bracket(a, p[i], p[j])))
        b.append(z)
    return mul(F(1, 2), p[1]), mul(F(1, 6), p[2]), b[0], b[1]


def jacjet(a, x, v):
    """Differentiate homogeneous endpoint jets by exact polarization, then det by columns."""
    z = (0, 0, 0)
    cols = []
    ders = []
    h1, h2, c1, c2 = flowjet(a, x, v)
    for e in basis(4):
        cols.append(e + z)
        b1, _, d1, _ = flowjet(a, e, v)
        _, _, together, _ = flowjet(a, add(x, e), v)
        ders.append(b1 + add(together, mul(-1, add(c1, d1))))
    for e in basis(3):
        b1, b2, d1, d2 = flowjet(a, x, e)
        _, bh, _, dh = flowjet(a, x, add(v, e))
        cols.append(b1 + d1)
        ders.append(add(bh, mul(-1, add(h2, b2))) + add(dh, mul(-1, add(c2, d2))))
    return det(cols), sum(det(cols[:i] + [d] + cols[i+1:]) for i, d in enumerate(ders))


def harmonic(s):
    """Alternating, nested rational bounds on sine/cosine for 0 <= s <= 1."""
    def partial(n, odd):
        return sum(F((-1) ** j * s ** (2 * j + odd), math.factorial(2 * j + odd))
                   for j in range(n + 1))
    return tuple((partial(3, odd), partial(4, odd)) for odd in (1, 0))


def polar(a, x, v):
    m = dot(v, v)
    for y in basis(4):
        check(dot(v, bracket(a, x, y)) == dot(J(a, v, x), y), "bracket-J")
        check(dot(J(a, v, y), x) == -dot(J(a, v, x), y), "skew")
    for t in (0, 1, -3):
        b = [add(mul(t, e), mul(-1, J(a, v, e))) for e in basis(4)]
        left = t * t + m
        right = t * t + a * a * m
        check(det(b) == left * right, "characteristic polynomial")
    ejs = [J(a, e, x) for e in basis(3)]
    gc = [tuple(dot(y, z) for y in ejs) for z in ejs]
    check(det(gc) == gram(a, x), "Gram determinant")
    check(flowjet(a, x, v) == jet(a, x, v), "ODE coefficient")
    val, slope = jacjet(a, x, v)
    check(val * 12 ** 3 == gram(a, x), "straight Jacobian")
    check(slope == val * logjet(a, x, v), "logarithmic radial derivative")


def cutdata(T, x, u, h, w):
    # At an H-type full period, with |u|=1; T stands for the formal period.
    p = dot(u, w)
    n = dot(x, x)
    dx = mul(T * p, x)
    dz1 = mul(T * dot(x, h), u)
    dz2 = mul(F(T, 2) * n, add(w, mul(-p, u)))
    dz3 = mul(-T * n * p, u)
    return dx + add(dz1, add(dz2, dz3))


def cuttests():
    # Constant terms from sin(T)=0, cos(T)=1, slopes from sin'=cos, cos'=-sin.
    # Rational formal substitutions of T test the coefficient identities, not a numerical pi.
    x, u = (1, 2, -2, 1), (F(3, 5), F(4, 5), F(0))
    for T in (1, 2, 7):
        zero = (0, 0, 0)
        for h in ((-2, 1, 0, 0), (2, 0, 1, 0), (-1, 0, 0, 1)):
            check(cutdata(T, x, u, h, zero) == (0,) * 7, "vertical kernel")
            # terminal velocity variation h belongs to K; orthogonal projection fixes it
            projection = add(h, mul(-F(dot(x, h), dot(x, x)), x))
            check(dot(projection, h) == dot(h, h), "positive crossing")
        es = basis(4)
        for h in es:
            check(cutdata(T, x, u, h, zero)[4:] == mul(T * dot(x, h), u), "horizontal derivative")
        for w in basis(3):
            xx, zz = cutdata(T, x, u, (0,) * 4, w)[:4], cutdata(T, x, u, (0,) * 4, w)[4:]
            check(xx == mul(T * dot(w, u), x), "radial horizontal derivative")
            for j in range(3):
                expect = T * dot(x, x) * (w[j] - 3 * u[j] * dot(u, w))
                check(2 * zz[j] == expect, "center derivative")


def run():
    xs = [(1, 2, 3, -1), (2, 0, 1, 3), (0, 2, -3, 1), (1, 1, 0, 0)]
    vs = [(1, -2, 3), (2, 3, -1), (-1, 0, 0)]
    for a, x, v in itertools.product([F(1, 3), F(4, 5), F(1), F(7, 6)], xs, vs):
        polar(a, x, v)
    for a in (F(1, 3), F(9, 10)):
        check(logjet(a, (1, 1, 0, 0), (-1, 0, 0)) == F(2 * (1 - a * a), 1 + a * a), "witness")
    cuttests()
    for s in (F(1, 7), F(2, 3), F(1)):
        (sl, sh), (cl, ch) = harmonic(s)
        check(0 < sl < sh <= s and 0 < cl < ch <= 1, "Taylor sign")
        check(sh - sl == F(s ** 9, math.factorial(9)), "sine interval")
        check(ch - cl == F(s ** 8, math.factorial(8)), "cosine interval")
        check(sl * sl + cl * cl < 1 < sh * sh + ch * ch, "unit circle enclosure")


# Unique marker-free source lines before this section; changes are made only to the implementation.
MUTANTS = [
    ("x[1] * y[2] - x[2]", "x[1] * y[2] + x[2]"),
    ("x[2] * y[0] - x[0]", "x[2] * y[0] + x[0]"),
    ("x[0] * y[1] - x[1]", "x[0] * y[1] + x[1]"),
    ("mul(x[0], y[1:])", "mul(-x[0], y[1:])"),
    ("mul(-y[0], x[1:])", "mul(y[0], x[1:])"),
    ("mul(a, cross(", "mul(-a, cross("),
    ("(-b * i - c * j", "(b * i - c * j"),
    ("b * h - a * d", "b * h + a * d"),
    ("c * h + a * d", "c * h - a * d"),
    ("d * h - a * c", "d * h + a * c"),
    ("h + a ** 2 * s", "h + a ** 3 * s"),
    ("g = h + s", "g = h - s"),
    ("g * f ** 2", "g * f ** 3"),
    ("2 * h * (a ** 2 - 1)", "h * (a ** 2 - 1)"),
    ("denominator = h ** 2 +", "denominator = 2 * h ** 2 +"),
    ("x1 = mul(F(1, 2)", "x1 = mul(F(1, 3)"),
    ("x2 = mul(F(1, 6)", "x2 = mul(F(1, 5)"),
    ("z1 = mul(F(1, 12)", "z1 = mul(F(1, 11)"),
    ("z2 = mul(F(1, 24)", "z2 = mul(F(1, 23)"),
    ("den = 2 * (n + 2)", "den = 2 * (n + 1)"),
    ("left = t * t + m", "left = t * t - m"),
    ("right = t * t + a * a * m", "right = t * t + a * m"),
    ("T * p, x", "-T * p, x"),
    ("T * dot(x, h), u", "2 * T * dot(x, h), u"),
    ("F(T, 2) * n", "F(T, 3) * n"),
    ("-T * n * p", "T * n * p"),
    ("partial(3, odd)", "partial(2, odd)"),
    ("partial(4, odd)", "partial(5, odd)"),
    ("math.factorial(2 * j + odd))", "math.factorial(2 * j + odd + 1))"),
    ("(-1) ** j * s", "1 ** j * s"),
]


def mutate():
    whole = Path(__file__).read_bytes().decode("ascii")
    cut = whole.index("# Unique marker-free source")
    head, tail = whole[:cut], whole[cut:]
    flags = ["-B"] * sys.flags.dont_write_bytecode + ["-S"] * sys.flags.no_site + ["-O"] * sys.flags.optimize
    expected = str((sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize))
    with tempfile.TemporaryDirectory() as tmp:
        for i, (old, new) in enumerate(MUTANTS):
            # Match exactly one source line (the two T*h lines have distinct tails).
            lines = [j for j, line in enumerate(head.splitlines()) if old in line]
            if old == "T * dot(x, h), u":
                lines = [j for j in lines if "dz1 =" in head.splitlines()[j]]
            check(len(lines) == 1, "mutation anchor " + str(i))
            src = head.splitlines(keepends=True)
            j = lines[0]
            src[j] = src[j].replace(old, new, 1)
            f = Path(tmp, "mutation_%02d.py" % (i + 1))
            f.write_bytes(("".join(src) + tail).encode("ascii"))
            env = dict(os.environ, VERIFIED_MODE=expected)
            p = subprocess.run([sys.executable] + flags + [str(f)], env=env, capture_output=True)
            check(p.returncode == 1 and p.stdout.startswith(b"FAIL math:") and not p.stderr, "mutant " + str(i))
    print("PASS %d physical mathematical mutants" % len(MUTANTS))


def main():
    mode = str((sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize))
    if os.environ.get("VERIFIED_MODE", mode) != mode:
        return 3
    try:
        if sys.argv[1:] == ["--mutate"]:
            mutate()
        elif not sys.argv[1:]:
            run()
            print("PASS 48 rational bracket/spectrum/Gram/ODE and Jacobian-jet cases")
            print("PASS H-type crossing identities, witness signs and rational trigonometric enclosures")
        else:
            return 2
    except Failure as e:
        print("FAIL math:", e)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
