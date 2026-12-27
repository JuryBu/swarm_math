"""Exact finite witnesses and algebraic regression tests; the analytic proofs are in the paper."""
import ast
import math
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
I = (1, 0, 0, 1)
P = (1, 2, 0, 1)
Q = (1, 0, 2, 1)


class WitnessError(Exception):
    pass


def check(ok, tag):
    if not ok:
        raise WitnessError(tag)


def mul(g, h):
    a, b, c, d = g
    e, f, g_, h_ = h
    return (a*e+b*g_, a*f+b*h_, c*e+d*g_, c*f+d*h_)  # M01


def det(g):
    a, b, c, d = g
    return a*d-b*c  # M02


def tr(g):
    return g[0]+g[3]  # M03


def inv(g):
    a, b, c, d = g
    return tuple(F(x, det(g)) for x in (d, -b, -c, a))  # M04


def power(g, n):
    h = I
    for _ in range(n):
        h = mul(h, g)  # M05
    return h


def comm(a, b):
    return mul(mul(a, b), mul(inv(a), inv(b)))  # M06


def cosh_d(g):
    return F(sum(x*x for x in g), 2)  # M07


def norm(g):
    return max(abs(g[0])+abs(g[1]), abs(g[2])+abs(g[3]))  # M08


def sh2_at_iy(g, y):
    a, b, c, d = g
    return F((a-d)**2*y*y+(b+c*y*y)**2, 4*y*y)  # M09


def diag(s):
    return (s, 0, 0, F(1, s))  # M10


def rotate(u):
    h = F(u+F(1, u), 2)  # M11
    j = F(u-F(1, u), 2)  # M12
    return (h, j, j, h)


def reflector(g):
    a, b, c, d = g
    return (a-d, 2*b, 2*c, d-a)  # M13


def conj(r, g):
    return mul(mul(r, g), inv(r))  # M14


def var(k):
    return F((k+1)*(2*k+1), 6)  # M15


def moments(k, exceptional):
    m = 2*k+exceptional  # M16
    p = F(exceptional, m)  # M17
    et = F(1-p, p)  # M18
    return p, et, et+1, et*var(k)  # M19


def atanh_log(x):
    # log(x) = 2*sum of z^(2h+1)/(2h+1), z=(x-1)/(x+1), here 1<=x<=2.
    check(1 <= x <= 2, "log-domain")
    z = F(x-1, x+1)  # M20
    lo = sum(F(2*z**(2*h+1), 2*h+1) for h in range(8))  # M21
    err = F(2*z**17, 17*(1-z*z))  # M22
    return lo, lo+err


def log_bounds(x):
    check(x >= 1, "positive-log")
    i = 0
    while x > 2:
        x = F(x, 2)
        i += 1  # M23
    a, b = atanh_log(x)
    c, d = atanh_log(F(2))
    return a+i*c, b+i*d


def sqrt_bounds(q):
    scale = 1 << 40
    n = math.isqrt((q.numerator*scale*scale)//q.denominator)  # M24
    return F(n, scale), F(n+1, scale)


def dist_bounds(g):
    c = cosh_d(g)
    x, y = sqrt_bounds(c*c-1)  # M25
    return log_bounds(c+x)[0], log_bounds(c+y)[1]


def decay(t):
    k = 2**t
    cusp = F(4*t+6, k)  # M26
    closed = F(60*t+146, k)  # M27
    return cusp, closed


def cyclic_match(colors):
    rem = colors[:]
    count = 0
    while len(set(rem)) > 1:
        c = rem.pop()
        rem.pop(next(i for i, j in enumerate(rem) if j != c))
        count += 1  # M28
    return count, len(rem)


def poly(n, x):
    a, b = 1, x
    for _ in range(1, n):
        a, b = b, 2*(2-x)*b-a  # M29
    return b


def normal():
    check(mul(P, Q) == (5, 2, 2, 1) and tr(mul(P, Q)) == 6, "product")
    check(det((1, 2, 3, 4)) == -2 and tr((1, 2, 3, 4)) == 5, "invariants")
    check(inv(P) == (1, -2, 0, 1) and inv(Q) == (1, 0, -2, 1), "inverse")
    check(comm(P, Q) == (21, -8, 8, -3), "commutator")
    check(cosh_d(P) == 3 and norm((2, -3, -5, 7)) == 12, "geometry")
    check(diag(F(2)) == (2, 0, 0, F(1, 2)), "diagonal")
    check(rotate(2) == (F(5, 4), F(3, 4), F(3, 4), F(5, 4)), "rotation")
    check(reflector((1, 2, 3, 4)) == (-3, 4, 6, 3), "mirror")
    check(conj(P, Q) == (5, -8, 2, -3), "conjugation")
    for k in range(1, 41):
        sk = power(P, k)
        check(sk == (1, 2*k, 0, 1) and det(sk) == 1, "Gamma2")
        for y in (1, 2, 7):
            check(sh2_at_iy(sk, y) == F(k*k, y*y) and sh2_at_iy(Q, y) == y*y, "cusp")
        powers = list(range(-k, 0))+list(range(1, k+1))
        check(len(set(powers)) == 2*k and sum(powers) == 0, "support")
        check(var(k) == F(sum(j*j for j in powers), 2*k), "variance")
        for q in (2, 6):
            p, et, ec, es2 = moments(k, q)
            check(p == F(q, q+2*k) and et == F(2*k, q), "geom")
            check(ec*p == 1 and es2*p == (1-p)*var(k), "cycle")
            hi_root = sqrt_bounds(es2)[1]
            if q == 2:
                # arsinh(z)=log(z+sqrt(1+z*z)); use upper rational endpoints.
                hyp = hi_root+sqrt_bounds(1+hi_root**2)[1]
                cap = p*(2*log_bounds(hyp)[1]+2)
                check(0 < cap <= F(4*k.bit_length()+6, k+1), "renewal-cusp-upper")
        # Exact two-block law of total variance (bounded direct enumeration).
        if k <= 5:
            check(sum((i+j)**2 for i in powers for j in powers) == 2*var(k)*(2*k)**2, "iid")
    for k in (2, 3, 4, 8, 13, 32, 64, 127, 256):
        s = 1+F(1, k*k)
        u = 8*k*k
        a, b = diag(s), rotate(u)
        w = comm(a, b)
        r = reflector(w)
        pred = 2-(s-F(1, s))**2*b[1]**2
        check(tr(w) == pred and pred < -5, "Fricke")
        check(s*(u-1) > u+1 and tr(a) > 2 and tr(b) > 2 and tr(mul(a, b)) > 2, "Fricke-domain")
        check(r == tuple(2*x-tr(w)*y for x, y in zip(w, I)), "mirror-form")
        check(det(r) == 4-pred**2 and mul(r, w) == mul(w, r), "mirror-axis")
        ap, bp = conj(r, a), conj(r, b)
        check(comm(ap, bp) == w and ap != a and bp != b, "double")
        for g in (a, b, ap, bp):
            check(det(g) == 1 and tr(g) > 2 and mul(g, inv(g)) == I, "isometry")
            check(norm(g) <= 256*u**5 and 1 <= cosh_d(g) <= 2*(256*u**5)**2, "bound")
        for g, x in ((a, s), (b, u)):
            lo, hi = dist_bounds(g)
            p, q = log_bounds(x)
            check(cosh_d(g) == F(x*x+F(1, x*x), 2), "axis-distance")
            check(lo <= 2*q and 2*p <= hi and hi-lo < F(1, 10000), "length-bracket")
        check(F(2, k*k+1) <= 2*log_bounds(s)[0] and 2*log_bounds(s)[1] <= F(2, k*k), "pinching")
    # Independent rational bounds, including tail sign and scale extraction.
    p, q = atanh_log(2)
    check(F(69314717, 10**8) < p < F(69314718055, 10**11) < q < F(69314719, 10**8), "log-two")
    p, q = log_bounds(16)
    check(F(2772588, 10**6) < p < q < F(2772589, 10**6), "fixed-Schottky")
    for n in (0, 1, 2, 3, 13, 1001):
        s = F(n, 7)
        x, y = sqrt_bounds(s)
        check(x*x <= s < y*y and (y-x)*(1 << 40) == 1, "root-bound")
    for t in range(1, 129):
        x, y = decay(t)
        k = 1 << t
        check(x*k == 2+(4*t+4) and y*k == 2+3*(48+20*t), "dyadic")
        xx, yy = decay(t+1)
        check(xx <= F(3, 4)*x and yy <= F(3, 4)*y, "geometric-tail")
        check(sum(1 << i for i in range(t)) == (1 << t)-1, "sparse")
    for n in range(4, 22):
        for r in range(1, n):
            colors = [j//r for j in range(n)]
            k, left = cyclic_match(colors)
            check(2*k+left == n and left <= r, "matching")
    # Published finite-factor drifts: x3=1/2; x4=(3-sqrt(5))/2.
    check(poly(3, F(1, 2)) == 1 and poly(4, F(1, 2)) == F(5, 2), "traffic")
    # F4(x)-1 = -8(x-1)(x-2)(x^2-3x+1), identically (5 points).
    for x in range(-2, 4):
        check(poly(4, x)-1 == -8*(x-1)*(x-2)*(x*x-3*x+1), "traffic-irrational")
    print("Gamma2 and 9 rational closed doubles; Fricke traces, mirrors, axis and distance bounds: PASS")
    print("40 variances, 80 renewal laws, 128 dyadic tails, cyclic matchings and traffic factors: PASS")


# Physical mutants replace exactly one expression in exactly one tagged production line.
MUTATIONS = (
    ("a*e+b*g_", "a*e-b*g_"), ("a*d-b*c", "a*d+b*c"), ("g[0]+g[3]", "g[0]-g[3]"),
    ("d, -b, -c, a", "d, b, -c, a"), ("mul(h, g)", "mul(h, I)"), ("inv(a), inv(b)", "inv(b), inv(a)"),
    ("in g), 2", "in g), 3"), ("abs(g[2])+abs(g[3])", "abs(g[2])-abs(g[3])"),
    ("4*y*y", "2*y*y"), ("F(1, s)", "F(2, s)"), ("u+F(1, u)", "u-F(1, u)"),
    ("u-F(1, u)", "u+F(1, u)"), ("2*c, d-a", "c, d-a"), ("mul(r, g)", "mul(g, r)"),
    ("2*k+1", "2*k-1"), ("2*k+exceptional", "3*k+exceptional"), ("exceptional, m", "1, m"),
    ("1-p, p", "1+p, p"), ("et+1", "et"), ("x+1", "x+2"), ("range(8)", "range(7)"),
    ("2*z**17", "z**17"), ("i += 1", "i += 2"), ("scale*scale", "scale"),
    ("c*c-1", "c*c+1"), ("4*t+6", "4*t+5"), ("60*t+146", "60*t+145"),
    ("count += 1", "count += 2"), ("2*(2-x)", "2*(2+x)"),
)


def mutate():
    src = Path(__file__).read_bytes()
    src.decode("ascii")
    check(b"\r" not in src and max(map(len, src.splitlines())) <= 115 and not src.startswith(b"#!"), "style")
    tree = ast.parse(src)
    forbidden = (ast.Assert, getattr(ast, "D"+"iv"))
    check(not any(isinstance(n, forbidden) for n in ast.walk(tree)), "syntax")
    check(not any(isinstance(n, ast.Constant) and isinstance(n.value, float) for n in ast.walk(tree)), "number")
    check(("bit_"+"count").encode() not in src, "forbidden-token")
    outputs = []
    for opt in ([], ["-O"]):
        args = [sys.executable, "-B", "-S"]+opt
        base = subprocess.run(args+[__file__], capture_output=True)
        check(base.returncode == 0 and not base.stderr, "baseline")
        outputs.append(base.stdout)
        with tempfile.TemporaryDirectory() as tmp:
            for j, (old, new) in enumerate(MUTATIONS, 1):
                tag = ("# M%02d" % j).encode()
                lines = src.splitlines(keepends=True)
                owners = [i for i, ln in enumerate(lines) if ln.rstrip().endswith(tag)]
                check(len(owners) == 1, "owner")
                i = owners[0]
                check(lines[i].count(old.encode()) == 1, "single-site")
                lines[i] = lines[i].replace(old.encode(), new.encode(), 1)
                f = Path(tmp).joinpath("case_%02d.py" % j)
                f.write_bytes(b"".join(lines))
                ast.parse(f.read_bytes())
                r = subprocess.run(args+[str(f)], capture_output=True)
                check(r.returncode == 7 and r.stderr.startswith(b"witness:"), "survivor-or-crash-%02d" % j)
    check(outputs[0] == outputs[1], "mode-difference")
    print("physical_mutants=%d modes=2 survivors=0 baseline_bytes=%d" % (len(MUTATIONS), len(outputs[0])))


if __name__ == "__main__":
    try:
        if sys.argv[1:] == ["--mutate"]:
            mutate()
        else:
            check(not sys.argv[1:], "arguments")
            normal()
    except WitnessError as exc:
        print("witness:"+str(exc), file=sys.stderr)
        sys.exit(7)
