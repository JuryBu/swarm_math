"""Exact companion checks for polynomial counterexamples and exterior Hessian identities."""

import ast
from fractions import Fraction as Q
from pathlib import Path
import subprocess
import sys
import tempfile

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")


class MathFailure(Exception):
    pass


def ck(ok, label):
    if not ok:
        raise MathFailure(label)


def trim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return tuple(p)


def diff(p):
    return trim(i * p[i] for i in range(1, len(p)))


def ev(p, t):
    s = 0
    for v in reversed(p):
        s = s * t + v
    return s


def mul(a, b):
    z = [0] * (len(a) + len(b))
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            z[i + j] += x * y
    return trim(z)


def shift(p, c):
    z = list(p) if p else [0]
    z[0] += c
    return trim(z)


def rem(a, b):
    while a and len(a) >= len(b):
        q = Q(a[-1], b[-1])
        z = list(a)
        k = len(a) - len(b)
        for i, t in enumerate(b):
            z[i + k] -= q * t
        a = trim(z)
    return a


def sturm(p):
    a, b = trim(p), diff(p)
    ck(bool(a), "zero polynomial")
    seq = [a]
    while b:
        seq.append(b)
        r = rem(a, b)
        a, b = b, tuple(-x for x in r)
    return seq


def sign(x):
    return (x > 0) - (x < 0)


def side(p, t, right):
    if t is None:
        parity = (len(p) - 1) % 2  # M01
        return sign(p[-1]) * (-1 if right and parity else 1)
    degree = 0
    while p:
        s = sign(ev(p, t))
        if s:
            odd = degree % 2  # M02
            return -s if not right and odd else s
        p = diff(p)
        degree += 1
    raise MathFailure("identically zero chain member")


def var(seq, t, right):
    s = [side(p, t, right) for p in seq]
    return sum(x != y for x, y in zip(s, s[1:]))


def count(p, a=None, b=None):
    s = sturm(p)
    return var(s, a, True) - var(s, b, False)  # open interval; None means the respective infinity


def isolate(p, a, b, bits):
    ck(count(p, a, b) == 1, "isolating bracket")
    a, b = Q(a), Q(b)
    for _ in range(bits):
        c = Q(a + b, 2)  # M03
        if ev(p, c) == 0:
            return c, c
        if count(p, a, c):
            b = c
        else:
            a = c
    return a, b


def mono_images(g, knots):
    ends = [ev(g, k) for k in knots]
    return [(None, ends[0]), (ends[1], ends[2]), (ends[3], None)]


def multiplicity(images, t):
    return sum((a is None or a < t) and (b is None or t < b) for a, b in images)


def sextic():
    a6 = 1  # M04
    a4 = -25  # M05
    a2 = 135  # M06
    tilt = 500  # M07
    f = (0, -tilt, a2, 0, a4, 0, a6)
    grad = diff(f)
    g = shift(grad, tilt)
    h = diff(grad)
    k = 30  # M08
    one = 1  # M09
    nine = 9  # M10
    fac = mul((-one, 0, 1), (-nine, 0, 1))
    ck(h == tuple(k * x for x in fac), "sextic curvature factorization")
    knots = (-3, -1, 1, 3)
    ck(count(h) == 4 and all(ev(h, z) == 0 for z in knots), "sextic turning set")
    ck([sign(ev(h, z)) for z in (-4, -2, 0, 2, 4)] == [1, -1, 1, -1, 1], "sextic branch signs")
    imgs = mono_images(g, knots)
    ck(imgs == [(None, 432), (-176, 176), (-432, None)], "branch image endpoints")
    target = -500  # M11
    ck(target + tilt == 0, "witness target translation")
    ck([multiplicity(imgs, y) for y in (-501, -432, -176, 0, 176, 432, 500)] == [1, 1, 2, 3, 2, 1, 1],
       "open branch image multiplicities")
    ck(count(g) == 5 and count(grad) == 1, "global real root counts")
    fibre = shift(grad, -target)
    pieces = [(None, -3), (-3, -1), (-1, 1), (1, 3), (3, None)]
    ck([count(fibre, l, r) for l, r in pieces] == [1] * 5, "five pieces of witness fiber")
    ck([count(grad, l, r) for l, r in pieces] == [0, 0, 0, 0, 1], "zero fiber by branch")
    hmax_at = -3  # M12
    scl = ev(f, hmax_at)
    ck(scl == 1419, "level on left boundary")
    level = shift(f, -scl)
    ck(count(level) == 2 and count(level, -3, None) == 1, "level incl/excl boundary")
    for p, a, b in ((grad, 3, 4), (level, 5, 6), (g, 1, 2), (g, 3, 4)):
        lo, hi = isolate(p, a, b, 10)
        ck(a < lo <= hi < b and hi - lo <= Q(b - a, 1024), "sextic rational isolation")
    ck(not rem((1,), (1,)) and len(sturm(level)[-1]) == 1, "regularity gcd")
    cut = 3  # M13
    ck([ev(level, i) <= 0 and ev(h, i) > 0 for i in (-4, -3, -2, 0, 2, cut, 4, 6)]
       == [False, False, False, True, False, False, True, False], "residual branch cells")


def quartic():
    a4 = 1  # M14
    a2 = -2  # M15
    tilt = 4  # M16
    f = (0, -tilt, a2, 0, a4)
    grad = diff(f)
    h = diff(grad)
    ck(h == (-4, 0, 12), "quartic curvature")
    ck(count(h) == 2 and count(h, Q(1, 2), Q(3, 5)) == 1, "positive inflection isolation")
    ck(count(grad) == 1 and count(grad, 1, 2) == 1, "quartic critical point")
    target = -4  # M17
    ck([ev(grad, i) for i in (-1, 0, 1)] == [target] * 3 and count(shift(grad, -target)) == 3,
       "quartic witness fiber")
    ck([ev(h, i) > 0 for i in (-1, 0, 1)] == [True, False, True], "PD filtering")
    # Arithmetic in Q[d]/(3*d^2-1), given a+b*d as a pair.
    d2 = Q(1, 3)  # M18
    u, v = 0, 0
    for coeff in reversed(f):
        u, v = coeff - d2 * v, -u
    ck((u, v) == (Q(-5, 9), 4), "quartic f(-d)")
    k = 9  # M19
    b = 5  # M20
    rad = 432  # M21
    lin = shift(tuple(k * i for i in f), b)
    eq = shift(mul(lin, lin), -rad)
    ck((k * u + b) == 0 and (k * v) ** 2 * d2 == rad, "isolated level polynomial")
    ck(count(eq, 2, 3) == 1 and ev(lin, 2) > 0 and ev(lin, 3) > 0, "upper threshold root")
    digit = 8  # M22
    ck(digit ** 2 < 27 * tilt ** 2 and Q(digit, 3) == -2 * a2 - 4 * a4 * d2, "extremum below tilt")


def bdiff(poly, dim):
    result = {}
    for (i, j), c in poly.items():
        e = (i, j)[dim]
        if e:
            result[i - (dim == 0), j - (dim == 1)] = e * c
    return result


def beval(p, x, y):
    return sum(c * x ** i * y ** j for (i, j), c in p.items())


def planar():
    p = {(4, 0): 1, (2, 2): 2, (0, 4): 1, (2, 0): -2, (0, 2): 2, (1, 0): -10}
    px, py = (bdiff(p, i) for i in (0, 1))
    xx, xy, yy = bdiff(px, 0), bdiff(px, 1), bdiff(py, 1)
    tilt = 10  # M23
    linx = -1  # M24
    liny = 1  # M25
    k = 4  # M26
    rank1 = 8  # M27
    c4 = 3  # M28
    c2 = 2  # M29
    c0 = -1  # M30
    for a in range(-4, 5):
        for b in range(-4, 5):
            x, y = Q(a, 3), Q(b, 3)
            s = x * x + y * y
            gr = (k * x * (s + linx) - tilt, k * y * (s + liny))
            ck(gr == (beval(px, x, y), beval(py, x, y)), "Cassini gradient")
            m, t, n = (beval(h, x, y) for h in (xx, xy, yy))
            ck((m, t, n) == (k * (s + linx) + rank1 * x * x, rank1 * x * y, k * (s + liny) + rank1 * y * y),
               "Cassini Hessian")
            ck(m * n - t * t == 16 * (c4 * s * s + c2 * (x * x - y * y) + c0), "Cassini determinant")
            ck(n > 0 and (s <= 1 or m * n > t * t), "exterior definiteness sample")
    ck([beval(px, i, 0) for i in (-1, 1)] == [-10, -10], "Cassini repeated fiber")
    ck(count((-10, -4, 0, 4)) == 1 and count((-10, -4, 0, 4), 1, 2) == 1, "axis minimum")
    ck(beval(p, 1, 0) == -11 and beval(p, 0, 0) == 0, "regularity gap")


def polar():
    for r in (Q(1), Q(17, 16), Q(3, 2), Q(2)):
        for h1, h2, q, q1, q2 in ((2, 3, 5, 7, 11), (-1, 9, 4, 1, -3), (0, 1, -1, 0, 0)):
            fr = r - 1 + q
            ft = h1 + (r - 1) * q1
            ftt = h2 + (r - 1) * q2
            v = Q(q1, r) - Q(ft, r ** 2)
            w = Q(fr, r) + Q(ftt, r ** 2)
            cross = q1 - h1  # M31
            slope = r + q + q2  # M32
            edge = q + h2  # M33
            ck(v * r ** 2 == cross, "polar off-diagonal")
            ck(r ** 2 * (w - v * v) == (r - 1) * slope + edge - Q(cross ** 2, r ** 2), "polar determinant")
    # Rational center jets of the symmetric perturbations; not a substitute for the uniform smooth proof.
    for a in (Q(1, 100), Q(1, 1000)):
        r = 1 + a  # M34
        q = -a  # M35
        h2 = 2 * a  # M36
        ck(r - 1 + q == 0 and q + h2 == a, "radial critical point and angular slack")


def checks():
    ck(count((-1, 0, 1), None, -1) == 0 and count((-1, 0, 1), -1, 1) == 0, "excluded endpoints")
    ck(count(mul((1, -2, 1), (2, 1))) == 2, "distinct roots repeated factor")
    sextic()
    quartic()
    planar()
    polar()


# Every rule changes an actual coefficient, operation, level, or evaluation argument.
SWAPS = (
    ("(len(p) - 1) % 2", "0"), ("degree % 2", "0"), ("a + b, 2", "a + b, 3"),
    ("= 1", "= 2"), ("-25", "-24"), ("135", "134"), ("500", "501"),
    ("30", "29"), ("= 1", "= 2"), ("= 9", "= 8"), ("-500", "-499"), ("-3", "-2"), ("= 3", "= 4"),
    ("= 1", "= 2"), ("-2", "-3"), ("= 4", "= 5"), ("-4", "-3"), ("1, 3", "1, 4"),
    ("= 9", "= 8"), ("= 5", "= 6"), ("432", "431"), ("= 8", "= 9"),
    ("10", "11"), ("-1", "-2"), ("= 1", "= 2"), ("= 4", "= 3"), ("= 8", "= 7"),
    ("= 3", "= 2"), ("= 2", "= 1"), ("-1", "-2"), ("q1 - h1", "q1 + h1"),
    ("r + q + q2", "r + q - q2"), ("q + h2", "q - h2"), ("1 + a", "1 - a"),
    ("-a", "a"), ("2 * a", "3 * a"),
)


def flags():
    return (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)


def mode_id():
    return ",".join(map(str, (int(v) for v in flags())))


def quality(src):
    ck(b"\r" not in src and src.endswith(b"\n") and not src.startswith(b"#!"), "LF source")
    t = src.decode("ascii")
    ck(max(map(len, t.splitlines())) <= 115, "line width")
    tree = ast.parse(t)
    ck(not any(isinstance(x, (ast.Div, ast.Assert)) for x in ast.walk(tree)), "syntax discipline")
    ck(not any(isinstance(x, ast.Constant) and type(x.value).__name__ == "float" for x in ast.walk(tree)),
       "exact literals")
    bad_attr = "bit" + "_count"
    ck(not any(isinstance(x, ast.Attribute) and x.attr == bad_attr
               for x in ast.walk(tree)), "API discipline")
    return t


def mutation_pass(t):
    args = [sys.executable]
    b, s, o = flags()
    args += ["-B"] * b + ["-S"] * s + ["-O"] * o
    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp, "mutant.py")
        lines = t.splitlines(True)
        for i, (old, new) in enumerate(SWAPS, 1):
            marker = "# M%02d" % i
            ix = [j for j, line in enumerate(lines) if line.rstrip().endswith(marker)]
            ck(len(ix) == 1, "mutation site")
            k = ix[0]
            ck(lines[k].count(old) == 1, "mutation source token")
            alt = lines[:]
            alt[k] = alt[k].replace(old, new)
            p.write_bytes("".join(alt).encode("ascii"))
            run = subprocess.run(args + [str(p), "--child", mode_id()], capture_output=True, timeout=10)
            ck(run.returncode == 7 and run.stderr.startswith(b"MATH:") and not run.stdout,
               "surviving or invalid mutation %02d: %r" % (i, run.stderr))


def main():
    if len(sys.argv) > 1:
        if sys.argv[1:] != ["--child", mode_id()]:
            raise RuntimeError("child mode mismatch")
        checks()
        return
    t = quality(Path(__file__).read_bytes())
    checks()
    mutation_pass(t)
    print("Sextic: scl=1419; valence/critical/components=3/1/2.")
    print("Quartic: valence/critical/components=2/1/1. Cassini: gradient, Hessian, determinant checked.")
    print("Sturm isolation and polar Hessian checks passed. Physical mutations: %d/%d." % ((len(SWAPS),) * 2))


if __name__ == "__main__":
    try:
        main()
    except MathFailure as exc:
        print("MATH:" + str(exc), file=sys.stderr)
        sys.exit(7)
