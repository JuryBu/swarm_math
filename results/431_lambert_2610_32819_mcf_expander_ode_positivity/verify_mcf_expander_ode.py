from __future__ import annotations

import ast
import math
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")

D = 1 << 86


def need(condition, message):
    if not condition:
        raise ValueError(message)


def ceilq(v, w):
    return -((-v) // w)


def enc(p, q=1):
    return p * D // q, ceilq(p * D, q)


def plus(x, y):
    return x[0] + y[0], x[1] + y[1]


def neg(x):
    return -x[1], -x[0]


def sub(x, y):
    return plus(x, neg(y))


def mul(x, y):
    v = [s * t for s in x for t in y]
    return min(v) // D, ceilq(max(v), D)


def times(x, n):
    need(n >= 0, "positive scale")
    return n * x[0], n * x[1]


def cut(x, n):
    need(n > 0, "positive divisor")
    return x[0] // n, ceilq(x[1], n)


def inv(x):
    need(x[0] > 0, "reciprocal domain")
    return D * D // x[1], ceilq(D * D, x[0])


def root(x):
    need(x[0] >= 0, "square-root domain")
    return math.isqrt(x[0] * D), math.isqrt(x[1] * D) + 1


def powers(z):
    # exp(z) and exprel(z) via the same positive Taylor terms.
    need(0 <= z[0] <= z[1] <= 4 * D, "Taylor domain")
    t = e = l = enc(1)
    for j in range(1, 37):
        t = cut(mul(t, z), j)
        e = plus(e, t)
        l = plus(l, cut(t, j + 1))
    remainder = ceilq(2 * 4 ** 37 * D, math.factorial(37))
    return (e[0], e[1] + remainder), (l[0], l[1] + remainder)


def y_and_w(a, r):
    z = mul(r, r)
    y = mul(mul(a, a), inv(powers(z)[0]))
    w = sub(plus(z, mul(a, a)), y)
    return y, w


def numerator(y, w, k):
    alpha = plus(times(k, 6), enc(4))
    beta = plus(mul(k, k), times(k, 2))
    gamma = sub(times(y, 8), times(k, 2))
    return plus(plus(times(mul(y, y), 8), mul(alpha, y)), plus(beta, mul(gamma, w)))


def integrand(a, x):
    e, l = powers(mul(x, x))
    return mul(a, inv(root(plus(e, mul(mul(a, a), l)))))


def simpson_weight(j, n):
    if j in (0, n):
        return 1
    return 4 if j % 2 else 2


def quadrature(a, m, n):
    need(0 <= m[0] <= m[1] <= 2 * D and n >= 2 and n % 2 == 0, "Simpson domain")
    total = enc(0)
    for j in range(n + 1):
        v = integrand(a, cut(times(m, j), n))
        total = plus(total, times(v, simpson_weight(j, n)))
    estimate = cut(mul(total, m), 3 * n)
    error = ceilq(7000 * m[1] ** 5, 180 * n ** 4 * D ** 4)
    return estimate[0] - error, estimate[1] + error


def trig(x, parity):
    need(0 <= x[0] <= x[1] <= 2 * D, "trig domain")
    t = enc(1) if parity == 0 else x
    ans = t
    z = mul(x, x)
    for i in range(1, 13):
        n = 2 * i + parity
        t = cut(mul(t, z), n * (n - 1))
        ans = sub(ans, t) if i % 2 else plus(ans, t)
    n = 26 + parity
    err = cut(mul(t, z), n * (n - 1))
    return ans[0] - err[1], ans[1]


def residual(a, k, left, right, n):
    y0, w0 = y_and_w(a, left)
    y1, w1 = y_and_w(a, right)
    need(numerator(y0, w0, k)[0] > 0 > numerator(y1, w1, k)[1], "unique peak bracket")
    mid = cut(plus(left, right), 2)
    rad = cut(sub(right, left), 2)[1]
    tm = quadrature(a, mid, n)
    th = tm[0] - rad, tm[1] + rad
    y, w = y_and_w(a, (left[0], right[1]))
    part1 = mul(plus(k, times(y, 2)), trig(th, 0))
    part2 = times(mul(root(mul(y, w)), trig(th, 1)), 2)
    return sub(part1, part2), th


def p_original(s, u, p):
    return 2*u*p**3*s - 2*u*u*p*p + 4*p*p*s*s - 6*u*p*s + 2*u*u + 3*p*p + 3


def p_support(s, d, p):
    return -2*p**3*d*s - 2*p*p*d*d - 2*p*d*s + 3*p*p + 2*d*d + 3


def comparison_num(a, i, z, k):
    return 2*a*a*i*z - k*z - 2*k*a*a*(1-i)


def derivative_caps():
    return (4, 18, 88, 460)


def algebra():
    # Polynomial identities: Cartesian grids exceed each separate degree.
    for s in range(7):
        for u in range(7):
            for p in range(7):
                d = u - s*p
                val = p_original(s, u, p)
                need(val == p_support(s, d, p), "support polynomial")
                need(val == 3*(1+p*p) + 2*d*d - 2*p*d*(s+p*u), "rotated polynomial")
    for b in range(1, 8):
        for t in range(1, 8):
            for k in range(1, 6):
                y, w = b*b, t*t
                v = k + 2*y
                num = b*(4*y*w+v*v) + 8*b**3*w + 2*b*v*(1+y-w)
                expect = numerator(enc(y), enc(w), enc(k))
                need(expect == enc(num // b) and num % b == 0, "angular derivative")
    for a in range(1, 6):
        for i in range(5):
            for z in range(5):
                for k in range(1, 5):
                    y = a*a*i
                    h = a*a*(1-i)
                    dp = (2*y-k)*(z+h) - (k+2*y)*h
                    need(dp == comparison_num(a, i, z, k), "parameter derivative")
    c1, c2, c3, c4 = derivative_caps()
    # D^j(exp(u*x^2))/exp(u*x^2) at u=1,x=2 by polynomial recurrence.
    poly = [1]
    caps = []
    for j in range(4):
        new = [0]*(len(poly)+1)
        for i, v in enumerate(poly):
            if i:
                new[i-1] += i*v
            new[i+1] += 2*v
        poly = new
        caps.append(sum(v*2**i for i, v in enumerate(poly)))
    need(caps == list(derivative_caps()), "exponential derivative bounds")
    bound = F(105, 16)*c1**4 + F(45, 4)*c1*c1*c2 + F(9, 4)*c2*c2 + 3*c1*c3 + F(c4, 2)
    need(bound == 6935 and bound < 7000, "Simpson fourth derivative")
    need(2*4 < 38 and F(4, 38) < F(1, 2), "positive Taylor tail ratio")
    for n in (2, 6, 32):
        for j in range(4):
            got = sum(simpson_weight(i, n)*i**j for i in range(n+1))
            need((j+1)*got == 3*n**(j+1), "Simpson moments")


def unit():
    # Reference rational endpoints and nontrivial outward rounding, both signs.
    p, q = (D+13, 2*D-19), (-D+7, D+31)
    px, qx = [F(x, D) for x in p], [F(x, D) for x in q]
    def hull(lo, hi):
        l, h = lo*D, hi*D
        return l.numerator // l.denominator, ceilq(h.numerator, h.denominator)
    def ck(got, vals):
        need(got == hull(min(vals), max(vals)), "rational interval primitive")
    ck(plus(p, q), [x+y for x in px for y in qx])
    ck(neg(q), [-y for y in qx])
    ck(mul(p, q), [x*y for x in px for y in qx])
    ck(times(q, 3), [3*y for y in qx])
    ck(cut(q, 7), [F(y, 7) for y in qx])
    ck(inv(p), [F(1, x) for x in px])
    ck(enc(7, 11), [F(7, 11)])
    need(ceilq(17, 6) == 3 and ceilq(-17, 6) == -2, "ceiling")
    l, h = root(p)
    need(l*l <= p[0]*D < (l+1)**2 and (h-1)**2 <= p[1]*D < h*h, "root endpoints")
    # Independent reference power-series intervals, using exact fractions.
    z = F(9, 4)
    for h, actual in enumerate(powers(enc(9, 4))):
        ref = sum(F(z**i, math.factorial(i+h)) for i in range(65))
        need(F(actual[0], D) <= ref <= F(actual[1], D), "exp or exprel reference")
    for j in (0, 1):
        ref = sum(F((-1)**i * F(5, 4)**(2*i+j), math.factorial(2*i+j)) for i in range(25))
        lo, hi = trig(enc(5, 4), j)
        need(F(lo, D) <= ref <= F(hi, D), "trig reference")
    y, w = y_and_w(enc(1), enc(1))
    need(3678*D < 10000*y[0] < 10000*y[1] < 3680*D, "normal support witness")
    need(16320*D < 10000*w[0] < 10000*w[1] < 16322*D, "tangential support witness")


def geometry():
    # Reduce the Frenet checks to rational unit-circle points, p = sine/cosine.
    for h in range(1, 9):
        t0 = F(h, 10)
        co = F(1-t0*t0, 1+t0*t0)
        si = F(2*t0, 1+t0*t0)
        p = F(si, co)
        for x in range(5):
            for u in range(6):
                b, t = (u-x*p)*co, x*co+u*si
                need(co*co+si*si == 1 and x == t*co-b*si and u == t*si+b*co, "frame")
                need((1+p*p)*(u-x*p)*co**3 == b, "Frenet curvature")
                bt, tt = -b*t, 1+b*b
                need(bt == -(x*co+u*si)*b and tt == co*co+si*si+(u*co-x*si)*b, "Frenet rate")
                if b:
                    need(2*t*tt+2*b*bt+F(2*bt, b) == 0, "first integral")
    # E denotes exp(-z). With L=(exp(z)-1)/z the two expressions for f^2 agree.
    for a in range(1, 5):
        for z in range(1, 7):
            for den in range(2, 7):
                e = F(1, den)
                y, w = a*a*e, z+a*a*(1-e)
                need(F(z*y, w) == F(a*a, den + F(a*a*(den-1), z)), "angle quadrature")
                need(y > 0 and 1+y > 0 and w > 0, "global parameter")
    for k in (F(119, 40), F(3)):
        # Signs of the positive-coefficient numerator/negative-slope denominator.
        need(k >= 1 and min(8, 6*k+4, k*k+2*k) > 0 and 2*k > 0, "unique extremum")
    need(all(math.factorial(i+1) <= math.factorial(i+2) for i in range(37)), "exprel tail")


def convolution(a, b):
    return [sum(x*y for i, x in enumerate(a) for j, y in enumerate(b) if i+j == k)
            for k in range(len(a)+len(b)-1)]


def majorant():
    a, k = F(8, 5), F(119, 40)
    left, right = F(313, 200), F(783, 500)
    g = [F(v, 1000) for v in (849, -673, 152, 9)]
    e = [right**(2*i)*(F(1, math.factorial(i))+F(a*a, math.factorial(i+1))) for i in range(8)]
    poly = convolution(convolution(g, g), e)
    poly[0] -= a*a
    n = len(poly)-1
    bs = [sum(poly[i]*F(math.comb(j, i), math.comb(n, i)) for i in range(j+1)) for j in range(n+1)]
    floors = [int(10**6*v) for v in bs]
    need(floors == [6051, 3133, 2249, 2837, 4304, 6056, 7546, 8340, 8177, 7058, 5373, 4101, 5060, 11332],
         "Bernstein coefficients")
    need(min(bs) > F(1, 500) and g[0]+g[1] > 0 and min(g[2:]) > 0, "positive normalizer")
    area = right*sum(F(v, 2*i+1) for i, v in enumerate(g))
    angle = F(257, 250)
    need(area == F(17987337, 17500000) and area < angle, "integrated cubic")
    def fenc(v):
        return enc(v.numerator, v.denominator)
    a0, k0 = fenc(a), fenc(k)
    yl, wl = y_and_w(a0, fenc(left))
    yr, wr = y_and_w(a0, fenc(right))
    nl, nr = numerator(yl, wl, k0), numerator(yr, wr, k0)
    need(1000*nl[0] > D and 1000*nl[1] < 2*D, "left station")
    need(-59*D < 1000*nr[0] <= 1000*nr[1] < -58*D, "right station")
    Y, B, T = F(2203, 10000), F(4702, 10000), F(21891, 10000)
    need(yr[0] > (Y*D) and yl[1] < B*B*D and wr[1] < T*T*D, "elementary endpoint bounds")
    v = F(829, 500)
    su = sum(F((-1)**i*angle**(2*i+1), math.factorial(2*i+1)) for i in range(5))
    cl = sum(F((-1)**i*angle**(2*i), math.factorial(2*i)) for i in range(6))
    need(su < v*cl and cl > 0 and 2*B*T*v < k+2*Y, "last rational comparison")
    print("Cubic majorant: 14 Bernstein coefficients > 1/500; integrated bound 17987337/17500000.")


def main():
    geometry()
    majorant()
    algebra()
    unit()
    rows = (
        (8, 5, 119, 40, 15650244, 15650246, 10**7, 32, 1),
        (160998079, 10**8, 3, 1, 156578815569, 156578815571, 10**11, 1024, 1),
        (160998081, 10**8, 3, 1, 156578815746, 156578815748, 10**11, 1024, -1),
    )
    for p, q, j, h, l, u, den, n, sign in rows:
        val, th = residual(enc(p, q), enc(j, h), enc(l, den), enc(u, den), n)
        need(val[0] > 0 if sign == 1 else val[1] < 0, "signed extremum enclosure")
        print("a=%s K=%s N=%d theta*1e12=[%d,%d] R*1e12=[%d,%d]" %
              (F(p,q), F(j,h), n, th[0]*10**12//D, ceilq(th[1]*10**12,D),
               val[0]*10**12//D, ceilq(val[1]*10**12,D)))
    print("P >= 1/40; unique critical height in (1.60998079,1.60998081).")


def changes():
    return [
        ("return -((-v) // w)", "return v // w"),
        ("p * D // q, ceilq", "p * D // q + 1, ceilq"),
        ("x[1] + y[1]", "x[1] + y[0]"),
        ("-x[1], -x[0]", "-x[0], -x[1]"),
        ("min(v) // D", "max(v) // D"),
        ("ceilq(max(v), D)", "max(v) // D"),
        ("n * x[1]", "n * x[0]"),
        ("ceilq(x[1], n)", "x[1] // n"),
        ("D * D // x[1]", "D * D // x[0]"),
        ("ceilq(D * D, x[0])", "D * D // x[0]"),
        ("math.isqrt(x[0] * D),", "math.isqrt(x[0] * D) + 1,"),
        ("math.isqrt(x[1] * D) + 1", "math.isqrt(x[1] * D)"),
        ("t = cut(mul(t, z), j)", "t = cut(mul(t, z), j+1)"),
        ("plus(l, cut(t, j + 1))", "plus(l, cut(t, j + 2))"),
        ("inv(powers(z)[0])", "inv(powers(z)[1])"),
        ("plus(z, mul(a, a))", "plus(z, a)"),
        ("times(k, 6)", "times(k, 5)"),
        ("times(k, 2))\n    gamma", "times(k, 3))\n    gamma"),
        ("sub(times(y, 8)", "sub(times(y, 7)"),
        ("times(mul(y, y), 8)", "times(mul(y, y), 7)"),
        ("4 if j % 2 else 2", "2 if j % 2 else 4"),
        ("n * (n - 1))\n        ans", "n * (n + 1))\n        ans"),
        ("if i % 2 else plus(ans, t)", "if i % 2 == 0 else plus(ans, t)"),
        ("- 2*u*u*p*p", "- u*u*p*p"),
        ("+ 4*p*p*s*s", "+ 3*p*p*s*s"),
        ("- 6*u*p*s", "- 5*u*p*s"),
        ("-2*p**3*d*s", "-p**3*d*s"),
        ("- 2*p*p*d*d", "- 3*p*p*d*d"),
        ("- 2*p*d*s", "- 3*p*d*s"),
        ("2*a*a*i*z - k*z", "a*a*i*z - k*z"),
        ("(4, 18, 88, 460)", "(4, 18, 86, 460)"),
        ("times(mul(root(mul(y, w)), trig(th, 1)), 2)", "times(mul(root(mul(y, w)), trig(th, 1)), 1)"),
        ("(849, -673, 152, 9)", "(849, -674, 152, 9)"),
        ("F(313, 200), F(783, 500)", "F(314, 200), F(783, 500)"),
        ("F(v, 2*i+1) for i, v in enumerate(g)", "F(v, 2*i+2) for i, v in enumerate(g)"),
        ("F(829, 500)","F(828, 500)"),
        ("bt, tt = -b*t, 1+b*b", "bt, tt = -b*t, 1-b*b"),
        ("2*t*tt+2*b*bt+F(2*bt, b)", "2*t*tt+2*b*bt+F(bt, b)"),
        ("den + F(a*a*(den-1), z)", "den + F(a*a*(den+1), z)"),
    ]


def mutate():
    path = Path(__file__)
    source = path.read_text(encoding="ascii")
    body, tail = source.split("\ndef changes():", 1)
    with tempfile.TemporaryDirectory() as temp:
        for j, (old, new) in enumerate(changes(), 1):
            need(body.count(old) == 1, "unambiguous mutation %d" % j)
            mutated = body.replace(old, new) + "\ndef changes():" + tail
            name = Path(temp, "m%02d.py" % j)
            name.write_bytes(mutated.encode("ascii"))
            compile(mutated, str(name), "exec")
            flags = ["-B", "-S"] + ["-O"]*int(sys.flags.optimize > 0)
            cp = subprocess.run([sys.executable] + flags + [str(name)], capture_output=True)
            need(cp.returncode != 0 and b"ValueError:" in cp.stderr, "survivor or invalid kill %d" % j)
    print("physical mutants: %d killed; 0 survivors; 0 syntax-error kills" % len(changes()))


if __name__ == "__main__":
    text = Path(__file__).read_bytes()
    need(all(c < 128 for c in text) and b"\r" not in text and text.endswith(b"\n"), "ASCII LF")
    need(max(map(len, text.splitlines())) <= 115, "line width")
    tree = ast.parse(text)
    for node in ast.walk(tree):
        need(not isinstance(node, (ast.Div, ast.Assert)), "language restriction")
        need(not (isinstance(node, ast.Constant) and isinstance(node.value, float)), "float literal")
    if sys.argv[1:] == ["--mutate"]:
        mutate()
    else:
        need(not sys.argv[1:], "unexpected arguments")
        main()
