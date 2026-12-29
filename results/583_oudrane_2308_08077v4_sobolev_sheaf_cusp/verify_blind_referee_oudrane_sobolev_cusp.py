"""Finite rational audit. The analytic and limiting arguments are in the referee report."""
import ast
import math
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Wrong(Exception):
    pass


def check(condition, key):
    if not condition:
        raise Wrong(key)


def shape(x, y, q):
    ball = 0 < x*x + y*y < F(1, 4)
    radius_arc = x*x + x**(2*q)  # @radial
    p = x < 0 or (x == 0 and y > 0) or (x > 0 and y > 0 and x*x + y*y > radius_arc)
    lower = x < 0 or y < 0  # @lower
    return bool(ball and p), bool(ball and lower)


def sectors():
    count = 0
    grid = [F(j, 12) for j in range(-6, 7)]
    for q in range(2, 6):
        points = [(x, y) for x in grid for y in grid]
        for n in (4, 8, 16, 32):
            t = F(1, n)
            points.extend([(t, t**q*d) for d in (F(1, 2), 1, 2)])
            points.extend([(t, 0), (0, t), (0, -t), (-t, 0)])
            grad_dot = t + q*t**(2*q-1)  # @transverse
            check(grad_dot == t + t**q * (q*t**(q-1)) and grad_dot > 0, "transverse")
        for x, y in points:
            p, v = shape(x, y, q)
            disk = x*x + y*y < F(1, 4)
            wantp = disk and (x < 0 or (x >= 0 and y > x**q))
            wantv = disk and (x < 0 or ((x, y) != (0, 0) and y < 0))
            check(p == wantp, "upper-sector")
            check(v == wantv, "lower-sector")
            check((p and v) == (disk and x < 0), "overlap")
            check((p or v) == (disk and not (x >= 0 and 0 <= y <= x**q)), "complement")
            count += 1
    return count


def levels(k):
    E = 8**k  # @exponent
    check(E == 2**(3*k), "exponent")
    return E, F(1, 1 << E)


def squares(k):
    E, a = levels(k)
    R = a*F(1, 8)  # @radius
    check(8*R == a, "radius")
    lo, hi = a - R, a + R
    ap = a**8
    check(ap == F(1, 1 << (8*E)) and 2*ap <= a, "lacunary")
    check(9*ap*F(1, 8) <= 9*a*F(1, 16) < lo, "separation")
    check(0 < lo < hi < F(1, 2) and hi*hi + R*R < F(1, 4) and R <= 1, "disk")
    il = a - R*F(1, 4)  # @xleft
    ir = a + R*F(1, 4)  # @xright
    check(il == 31*a*F(1, 32), "xleft")
    check(ir == 33*a*F(1, 32), "xright")
    check(0 < il < ir < 1 and ir**2 == F(1089, 1024)*a*a < 2*a*a, "horn-envelope")
    return a, R, il, ir


def gap(k, m, q):
    a, R, il, ir = squares(k)
    bot = 4*a*a  # @hfloor
    cap = R*F(1, 8*m)  # @hcap
    check(bot == 256*R*R, "hfloor")
    check(cap*64*m == a, "hcap")
    check(0 < bot < cap, "retained-level")
    check(F(cap, bot) == F(1, 256*m)*F(1, a), "logratio")
    c = F(11, 9)
    for h in (F(15*bot+cap, 16), F(cap+bot, 2), F(bot+15*cap, 16)):
        zl = -h*F(1, 2)  # @zleft
        zr = -h*F(1, 4)  # @zright
        check(zl + h == F(h, 2), "zleft")
        check(zr + h == F(3*h, 4), "zright")
        area = (ir-il)*(zr-zl)  # @area
        check(8*area == R*h, "area")
        for x in (il, F(il+ir, 2), ir):
            check(x**q <= x**2 < 2*a*a < F(h, 2), "clearance")
            for z in (zl, F(zl+zr, 2), zr):
                y = z - (m-1)*h  # @translate
                check(y+(m-1)*h == z, "translate")
                ys = [y+j*h for j in range(m+1)]
                check(-R*F(1, 8) < min(ys) <= max(ys) < R*F(1, 8), "plateau")
                check(max(ys[:-1]) < 0 < x**q < ys[-1], "all-samples")
                vals = [c if u > x**q else 0 for u in ys]
                coeffs = [(-1)**(m-j)*math.comb(m, j) for j in range(m+1)]  # @coeff
                check(sum(t*v for t, v in zip(coeffs, vals)) == c and sum(coeffs) == 0, "coeff")
                for d in range(m):
                    check(sum(t*j**d for j, t in enumerate(coeffs)) == 0, "moments")


def gag(k):
    E, _ = levels(k)
    a, R, il, ir = squares(k)
    H = 4*a*a
    prev = 0
    count = 0
    while H <= R*F(1, 8):
        check(prev <= H and H > ir**2 and ir + H < a + F(R, 2), "dyad-positions")
        check(il > a - F(R, 2) and 2*H <= F(R, 2), "dyad-plateaus")
        dy = 2*H - (-2*H)  # @height
        d2 = H*H + dy*dy  # @distance
        check(dy == 4*H, "height")
        check(d2 == 17*H**2, "distance")
        measure = (ir-il)*H*(2*H-H)*(-H+2*H)  # @measure
        check(2*measure == R*H**3, "measure")
        check(F(measure**2, d2**3) == F(R**2, 4*17**3), "endpoint-contribution")
        prev = 2*H
        H *= 2
        count += 1
    predicted = max(0, E-7)  # @count
    check(count == predicted, "count")
    return count


def exponents():
    # Each expression gives a power, not the value of a nonrational power.
    orders = [F(1, 2), F(3, 4), F(1), F(5, 4), F(8, 5), F(13, 8), F(2), F(9, 4), F(7)]
    for s in orders:
        m = int(s)+1
        z = 2*m-1-2*s  # @zero
        infinity = -1-2*s  # @infty
        check(z+1 == 2*(m-s) and z > -1, "zero")
        check(infinity+1 == -2*s and infinity < -1, "infty")
        amp = s-1  # @amp
        check(2*amp+2-2*s == 0, "amp")
        hom = 4-2-2*s  # @hom
        check(2*amp+hom == 0, "hom")
        p = 1-2*s  # @sign
        check(-p == 2*s-1 and p <= 0, "sign")
        check((2*p+1)-hom == p, "power-gain")
        # Raise to the positive denominator to test the energy inequality using only rationals.
        n, d = s.numerator, s.denominator
        h, R = F(1, 128), F(1, 8)
        check(h**(d-2*n) >= R**(d-2*n), "log-unification")
        for k in range(1, 6):
            term = F(8**k, 4**k)  # @divergence
            check(term == 2**k, "divergence")
    for s, q, alpha in [(F(3, 4), 4, F(3, 8)), (F(2, 3), 6, F(1, 3)), (F(5, 8), 8, F(1, 4))]:
        check(2*s < q*(2*s-1) and 2*s-1 < 2*alpha < q*(2*s-1)-1, "room-fractional")
        tail = 2*s-2-2*alpha  # @laplace
        check(tail == -2*(1+alpha-s) and tail < -1, "laplace")
        dist = 1 + (2-(-1))**2  # @ten
        check(dist == 10, "ten")
        lower = 2*alpha + 3*q - q*(2+2*s)  # @three-boxes
        check(lower == 2*alpha+q*(1-2*s) and lower < -1, "three-boxes")
    integer = 2*F(3, 4)-4  # @acl
    check(integer == F(-5, 2), "acl")
    # The irrational endpoint is certified by rational enclosure, not by floating-point comparison.
    L, U = F(8, 5), F(13, 8)
    check(L*L-L-1 < 0 < U*U-U-1 and L > 1, "phi-enclosure")
    for L, U, q, alpha in [(L, U, 3, F(5, 4)), (F(5, 4), F(5, 4), 5, F(1))]:
        check(U-F(1, 2) < alpha < q*(L-1), "holder-interval")
        for s in (L, U):
            power = alpha - q*(s-1)  # @holder
            check(power == alpha+q-q*s and power < 0, "holder")
            check(3-2*s > -1 and 1-2*s < -1, "polar")
    for q in range(2, 6):
        for alpha in (F(1, 20), F(1, 2), F(2), F(7, 2)):
            loc = F(2*alpha, q)  # @local
            mass = F(2*alpha+1, q)  # @mass
            check(q*loc == 2*alpha and loc > -1, "local")
            check(q*mass == 2*alpha+1 and mass > -1, "mass")
            check(2*alpha > -1 and 2*alpha-1 > -1 and -1-2*alpha < -1, "endpoint-integrals")
    for d in (F(1, 19), F(2, 3), F(1, 2)):
        for h in (F(d, 7), d, F(1+d, 2), 1, 3):
            envelope = min(F(h*h, d), h, 1)  # @vertical
            weighted = F(envelope, h*h)
            target = F(1, d) if h <= d else (F(1, h) if h <= 1 else F(1, h*h))
            check(weighted == target, "vertical")
    return len(orders)


def trace_gap():
    # Complete squares on each outside half-line. The boundary term is |trace| squared.
    for val in (F(1), F(4, 3), F(-7, 9)):
        for deriv in (-3, 0, 2):
            correction = -2*val*deriv  # @trace
            check((deriv+val)**2 + correction == deriv**2 + val**2, "trace")
    for r in (F(1, 4), F(1, 2), F(2, 3)):
        outside = 2*F(1)  # @ends
        check(2*r + outside == 2*r+2 > 2*r, "ends")
        # Disk area cancels; each horizontal chord has two exterior endpoints.
        disk_gap = 2*r*outside  # @disk-gap
        check(disk_gap == 4*r > 0, "disk-gap")


def verify():
    count = sectors()
    for k in (2, 3):
        for m in range(1, 5):
            for q in range(2, 6):
                gap(k, m, q)
    dyads = [gag(k) for k in (1, 2, 3)]
    n = exponents()
    trace_gap()
    return "PASS sector_pts=%d gap_configs=32 dyad_counts=%s rational_orders=%d" % (count, dyads, n)


# Each replacement is applied to executable production arithmetic in a new source file.
# The independent oracle must fail under the indicated name; syntax failures never count.
CASES = [
    ("radial", "x**(2*q)", "x**(2*q+2)", "upper-sector"),
    ("lower", "y < 0", "y <= 0", "lower-sector"),
    ("transverse", "q*t**", "(q+1)*t**", "transverse"),
    ("exponent", "8**k", "7**k", "exponent"),
    ("radius", "1, 8", "1, 7", "radius"),
    ("xleft", "1, 4", "1, 3", "xleft"),
    ("xright", "1, 4", "1, 3", "xright"),
    ("hfloor", "4*a*a", "3*a*a", "hfloor"),
    ("hcap", "8*m", "7*m", "hcap"),
    ("zleft", "1, 2", "1, 3", "zleft"),
    ("zright", "1, 4", "1, 5", "zright"),
    ("area", "(ir-il)", "(ir-a)", "area"),
    ("translate", "(m-1)", "(m+1)", "translate"),
    ("coeff", "m-j", "m-j+1", "coeff"),
    ("height", "(-2*H)", "(-H)", "height"),
    ("distance", "H*H +", "2*H*H +", "distance"),
    ("measure", "(ir-il)", "(a-il)", "measure"),
    ("count", "E-7", "E-8", "count"),
    ("zero", "2*m-1", "m-1", "zero"),
    ("infty", "-1-2*s", "-2-2*s", "infty"),
    ("amp", "s-1", "s+1", "amp"),
    ("hom", "4-2", "4-1", "hom"),
    ("sign", "1-2*s", "2-2*s", "sign"),
    ("divergence", "4**k", "8**k", "divergence"),
    ("laplace", "2*s-2", "2*s-1", "laplace"),
    ("ten", "2-(-1)", "2-(-2)", "ten"),
    ("three-boxes", "3*q", "2*q", "three-boxes"),
    ("acl", "3, 4", "3, 2", "acl"),
    ("holder", "(s-1)", "(s+1)", "holder"),
    ("local", "2*alpha", "alpha", "local"),
    ("mass", "alpha+1", "alpha+2", "mass"),
    ("vertical", "h*h, d", "h, d", "vertical"),
    ("trace", "-2*val", "-val", "trace"),
    ("ends", "2*F(1)", "F(1)", "ends"),
    ("disk-gap", "2*r", "r", "disk-gap"),
]


def hygiene(raw):
    check(raw.isascii() and b"\r" not in raw and raw.endswith(b"\n") and not raw.startswith(b"#!"), "bytes")
    check(max(map(len, raw.splitlines())) <= 115, "width")
    tree = ast.parse(raw)
    for node in ast.walk(tree):
        check(not isinstance(node, (ast.Div, ast.Assert)), "syntax")
        check(not (isinstance(node, ast.Constant) and isinstance(node.value, float)), "floating")


def mutations():
    raw = Path(__file__).read_bytes()
    hygiene(raw)
    lines = raw.decode("ascii").splitlines(keepends=True)
    # Propagate the actual parent interpreter mode, including optimization, to every child.
    flags = []
    if sys.dont_write_bytecode:
        flags.append("-B")
    if sys.flags.no_site:
        flags.append("-S")
    if sys.flags.optimize:
        flags.append("-" + "O"*sys.flags.optimize)
    with tempfile.TemporaryDirectory() as tmp:
        for key, old, new, expected in CASES:
            tag = "# @" + key + "\n"
            ids = [i for i, line in enumerate(lines) if line.endswith(tag)]
            check(len(ids) == 1, "mutation-owner-" + key)
            i = ids[0]
            check(lines[i].count(old) == 1, "mutation-site-" + key)
            revised = lines.copy()
            revised[i] = lines[i].replace(old, new, 1)
            path = Path(tmp).joinpath(key + ".py")
            path.write_bytes("".join(revised).encode("ascii"))
            proc = subprocess.run([sys.executable, *flags, str(path)], capture_output=True)
            check(proc.returncode == 13 and proc.stderr == ("FAIL " + expected + "\n").encode(), "survivor-" + key)
    return "PASS physical=%d killed=%d" % (len(CASES), len(CASES))


if __name__ == "__main__":
    try:
        check(sys.version_info >= (3, 9), "python")
        check(sys.argv[1:] in ([], ["--mutate"]), "arguments")
        print(verify())
        if sys.argv[1:]:
            print(mutations())
    except Wrong as err:
        print("FAIL " + str(err), file=sys.stderr)
        sys.exit(13)
