"""Exact rational checks for rank-two Witten zeta values."""
import ast
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial, prod
from pathlib import Path
import os
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Mismatch(Exception):
    pass


def test(cond, label):
    if not cond:
        raise Mismatch(label)


@lru_cache(None)
def bern(k):
    if k == 0:
        return F(1)
    if k == 1:
        return F(-1, 2)
    if k % 2:
        return F(0)
    total = F(1) + (k + 1) * bern(1)
    for j in range(2, k, 2):
        total += comb(k + 1, j) * bern(j)
    return -total * F(1, k + 1)


def zeta(t):
    if t == 0:
        return F(-1, 2)
    return -bern(t + 1) * F(1, t + 1)


def coeff(r):
    # (1+3x+2x^2)^r via logarithmic differentiation.
    vals = [1]
    for k in range(1, 2 * r + 1):
        a = 3 * (r + 1 - k) * vals[-1]
        b = 2 * (2 * r + 2 - k) * (vals[-2] if k > 1 else 0)
        z, rem = divmod(a + b, k)
        test(rem == 0, "coefficient recurrence is not integral")
        vals.append(z)
    return vals


def direct(r):
    p = coeff(r)
    h = 3 * r + 1
    neglog = sum(F((-1)**(h-j) * (1 + 2**(h-j)), h-j) * q for j, q in enumerate(p))
    both = neglog * (1 + F(1, 2**(h-r)))
    c = sum(q * zeta(r+j) * zeta(3*r-j) for j, q in enumerate(p))
    return both * zeta(4*r+1) * F(1, 3) + c


def pieces(n):
    r = 2 * n - 1
    c = sum(q * zeta(r+j) * zeta(3*r-j) for j, q in enumerate(coeff(r)) if not j % 2)
    beta = F(factorial(n-1) * factorial(2*n-1), 2 * factorial(3*n-1))
    main = (1 + F(1, 2**(4*n-1))) * beta * zeta(8*n-3) * F(1, 3)
    return main, c


def scale(n):
    return F(2**(3*n+3) * n * factorial(3*n), factorial(n)**2)


def vp(a, p):
    if a == 0:
        raise ValueError("valuation of zero")
    a = F(a)
    def val(t):
        v = 0
        while t % p == 0:
            t //= p
            v += 1
        return v
    return val(a.numerator) - val(a.denominator)


def res(x, p, m):
    q = p**m
    return (x.numerator * pow(x.denominator, -1, q)) % q


def digits(n, p):
    ans = 0
    while n:
        n, t = divmod(n, p)
        ans += t
    return ans


def lowbound(n):
    # The powers of two in the pair of positive even Bernoulli indices:
    # one has valuation exactly 1; the other is at most floor(log2(6*n-2)).
    d = (6*n-2).bit_length()-1
    return 4*n + vp(n, 2) + 2*digits(n, 2) - digits(3*n, 2) - d


def normalized(n):
    a, b = pieces(n)
    return (a+b)*F(1, 3**(2*n-2)), (a+b)*scale(n)


def check(small=False):
    table = [F(3, 8), F(-11, 4480), F(0), F(-4581, 1576960),
             F(0), F(-287820799443, 256502005760), F(0)]
    for k, v in enumerate(table):
        test(direct(k) == v, "source table at index " + str(k))
    test([bern(i) for i in (2, 4, 6, 8)] == [F(1, 6), F(-1, 30), F(1, 42), F(-1, 30)], "Bernoulli")
    cap = 8 if small else 72
    us, ws = [None], [None]
    for n in range(1, cap+1):
        for k in range(8*n-10 if n > 1 else 2, 8*n, 2):
            test(vp(bern(k), 3) == -1 and vp(bern(k), 2) == -1, "von Staudt")
        a, b = pieces(n)
        if n <= 14:
            detail(n, a, b)
        if n <= 12:
            test(a+b == direct(2*n-1), "beta integral")
        u, w = normalized(n)
        test(vp(u, 3) == 0 and vp(w, 2) == 0, "unit")
        odd = prod(range(1, 2*n, 2))
        test(a*scale(n) == 4*odd*(1+2**(4*n-1))*zeta(8*n-3), "scaled boundary")
        test(vp(b*scale(n), 2) >= lowbound(n), "convolution denominator bound")
        test(lowbound(n) == vp(scale(n), 2)-3-((6*n-2).bit_length()-1), "Legendre")
        exp = -5-vp(n, 2)-vp(comb(3*n, n), 2)
        test(vp(b, 2) == exp and vp(w-scale(n)*a, 2) == 4*n-2, "sharp binary error")
        L, pow3 = 0, 3
        while pow3 <= 6*n-2:
            L, pow3 = L+1, pow3*3
        test(vp(a+b, 3) >= 2*n-2-L, "uniform ternary lower bound")
        p = coeff(2*n-1)
        for k, z in enumerate(p):
            rhs = 0 if k % 2 else (-1)**(k//2) * comb(2*n-1, k//2)
            test((z-rhs) % 3 == 0, "polynomial reduction")
        us.append(u)
        ws.append(w)
    test([res(u, 3, 5) for u in us[1:5]] == [181, 241, 106, 43], "fixed ternary residues")
    for m in range(2, 6):
        step = 3**(m-2)
        for n in range(m//2+1, cap-step+1):
            test(res(us[n+step], 3, m) == res(us[n], 3, m), "ternary period")
    for m in range(3, 8):
        step = 2**(m-1)
        for n in range((m+1)//4+1, cap-step+1):
            test(res(ws[n+step], 2, m) == res(ws[n], 2, m), "binary period")
    for n in range(1, 3 if small else 6):
        local(n)
    if not small:
        anchors(us)
        for n in range(1, 3):
            err = interpolant(n)-us[n]
            test(not err or vp(err, 3) >= 2*n-1, "exact interpolant after bounded integration")
    sister(small)
    return cap


def root_poly(x, y):
    return x * y * (x+y) * (x+2*y)


def prim(r, x, y):
    return sum(c * F(x**(3*r-k) * y**(r+k+1), r+k+1) for k, c in enumerate(coeff(r)))


def gvalue(r):
    slopes = (F(1), F(2), F(3), F(3, 2))
    p = [2**r]
    for t in slopes:
        for _ in range(r):
            p = [v+t*w for v, w in zip(p+[0], [0]+p)]
    h = 5*r+1
    logc = sum(q*F((-1)**(h-k), h-k)*sum(t**(h-k) for t in slopes) for k, q in enumerate(p))
    boundary = logc * (1+F(1, 3**(3*r+1))) * zeta(6*r+1) * F(1, 5)
    return boundary + sum(q*zeta(r+k)*zeta(5*r-k) for k, q in enumerate(p))


def detail(n, a, b):
    r = 2*n-1
    ksum = 8*n-2
    ps = coeff(r)
    beta = F(3, 2*n*comb(3*n, n))
    d = 1-2**(2*r+1)
    twist = sum(c * zeta(r+k) * (1-2**(3*r-k+1))*zeta(3*r-k) for k, c in enumerate(ps))
    test(twist == d*b, "twisted convolution")
    cc = beta*F(1, 4**(r+1))
    test(cc*(1+2**(2*r+1))*zeta(4*r+1)*F(1, 3) == a, "polar cancellation")
    for x in (1, 2, 3):
        test(prim(r, x, -x) == 0, "paired roots")
        test(prim(r, x, F(-x, 2)) == cc*x**(4*r+1), "central root")
    wval = -5-vp(n, 2)-vp(comb(3*n, n), 2)
    test(vp(b, 2) == wval, "exact convolution valuation")
    ds = sum(F(c, (2*n+k)*(6*n-2-k)) for k, c in enumerate(ps))
    err = b - bern(ksum)*F(1, 2)*ds
    test(not err or vp(err, 2) >= -4, "Bernoulli polar approximation")
    err = ds-beta*F(1, 2*ksum)
    test(not err or vp(err, 2) >= -1, "reciprocal integrals")
    va = -vp(n*comb(3*n, n), 3)
    test(vp(a, 3) == va and vp(b, 3) == va, "both ternary poles")
    for e in range(2, 2*n+1, 2):
        j = sum(comb(e, i)*2**i*bern(i) for i in range(e+1))
        test(j == 2*(1-2**(e-1))*bern(e), "odd residue moments")
    if n <= 8:
        for x in range(-3, 5):
            for y in range(-3, 5):
                test(root_poly(x, y) % 3 == 0, "projective lines")


def sister(small):
    tab = [F(5, 12), F(33205, 2612736), F(0), F(313071820474581425, 1580471680499712),
           F(0), F(34067192614177690045793856810696875, 2320107746327814532497408), F(0)]
    for i, target in enumerate(tab):
        test(gvalue(i) == target, "exceptional table")
    cap = 3 if small else 18
    vs = [None] + [gvalue(2*n-1)*F(1, 5**(2*n-2+n%2)) for n in range(1, cap+1)]
    test(all(vp(v, 5) == 0 for v in vs[1:]), "quinary units")
    for m in (1, 2):
        for n in range(m//2+1, cap-2*5**(m-1)+1):
            test(res(vs[n+2*5**(m-1)], 5, m) == res(vs[n], 5, m), "quinary periods")


def series(a, b, c, r, k):
    # [z^k](a+b*z+c*z^2)^r, including negative integer r.
    ans = F(0)
    for j in range((k+1)//2, k+1):
        choose = F(prod(r-i for i in range(j)), factorial(j))
        ans += F(a)**(r-j)*choose*comb(j, k-j)*F(b)**(2*j-k)*F(c)**(k-j)
    return ans


def bp(j, x):
    return sum(comb(j, k)*bern(k)*x**(j-k) for k in range(j+1))


def parts3(j, beta):
    omit = (-res(beta, 3, 1)) % 3
    u = sum(3**j*bp(j, (beta+b)*F(1, 3)) for b in range(3) if b != omit)
    delta = (beta+omit)*F(1, 3)
    test(u+3**j*bp(j, delta) == 3*bp(j, beta), "three-disc distribution")
    return u, delta


def local(n):
    r = 2*n-1
    for x in (1, 2, 4):
        roots = [F(0), F(-x), F(-x, 2)]
        actual, clean = F(0), F(0)
        for ell in range(2*r+1):
            j = r+ell+1
            residue = F(0)
            for t in roots:
                a = x*(x*x+6*x*t+6*t*t)
                b = x*(3*x+6*t)
                residue += series(a, b, 2*x, -ell-1, ell)
                g = series(a, b, 2*x, r, ell)
                beta = (res(t, 3, 1)-t)*F(1, 3)
                tj, unused = parts3(j, beta)
                clean += F(3**ell, j)*g*tj
                actual += F(3**(ell+1), j)*g*bp(j, beta)
            test(residue == 0, "rational residue cancellation")
        test(actual == clean or vp(actual-clean, 3) >= r, "unit-disc depletion")
    for i in range(1, 15, 3):
        test(series(2, 3, 1, (i-1)//3, i) == 0, "degree removes the other pole")
    for x in (1, 2, 3):
        actual, clean = F(0), F(0)
        for i in range(2*r+1):
            j = 3*r+1-i
            ci = series(2, 3, 1, r, i)
            tj, unused = parts3(j, F(0))
            fac = F(3**i, j)*ci*x**(r+i)
            actual += fac*3*bern(j)
            if x % 3:
                clean += fac*tj
        test(actual == clean or vp(actual-clean, 3) >= r, "scaled-disc depletion")


def anchors(us):
    for low, count, shift, m in [(2, 9, 1, 2), (2, 27, 3, 3), (3, 9, 9, 4)]:
        for n in range(low, low+count):
            test(res(us[n], 3, m) == res(us[n+shift], 3, m), "Tate derivative certificate")
    test([res(us[n], 3, 4) for n in range(3, 12)] == [25, 43, 79, 25, 16, 25, 25, 70, 52], "mod 81 anchor")

def class_moment(fun, a, q, deg):
    # For x=a+q*z, mass moments of binom(z,h) are signed coefficients of 1/(2+u).
    vals = [fun(a+q*z) for z in range(deg+1)]
    ans = F(0)
    for h in range(deg+1):
        ans += F((-1)**(a-1+h), 2**(h+1))*vals[0]
        vals = [v-u for u, v in zip(vals, vals[1:])]
    return ans


def interpolant(n):
    r = 2*n-1
    def outer(x):
        ans = F(0)
        for t in (F(0), F(-x), F(-x, 2)):
            a = x*(x*x+6*x*t+6*t*t)
            b = x*(3*x+6*t)
            beta = (res(t, 3, 1)-t)*F(1, 3)
            for ell in range(2*r+1):
                j = r+ell+1
                tj = parts3(j, beta)[0]
                ans += F(3**ell, j)*series(a, b, 2*x, r, ell)*tj
        return ans
    # Exceptional removable value of c_i(r)/(3*r+1-i); its derivative is a log coefficient.
    i = 3*r+1
    deriv = F(0)
    for k in range(2*r+1):
        deriv += series(2, 3, 1, r, k)*F((-1)**(i-k+1), i-k)*(1+F(1, 2**(i-k)))
    inner_coeff = [F(3**h, 3*r+1-h)*series(2, 3, 1, r, h)*parts3(3*r+1-h, F(0))[0] for h in range(2*r+1)]
    def inner(x):
        val = sum(c*x**(r+h) for h, c in enumerate(inner_coeff))
        return val + 2*3**(i-1)*deriv*x**(r+i)
    sa = sum(class_moment(outer, a, 9, 4*r+1) for a in range(1, 10) if a % 3)
    sb = sum(class_moment(inner, a, 3, 4*r+1) for a in (1, 2))
    return -(sa+sb)*F(1, 1-2**(2*r+1))


MUTATIONS = [
    ("residue += series(a, b, 2*x, -ell-1, ell)", "residue += series(a, b, 2*x, -ell-2, ell)"),
    ("zeta(6*r+1) * F(1, 5)", "zeta(6*r+1) * F(1, 7)"),
    ("if x % 3:", "if x % 2:"),
    ("u+3**j*bp(j, delta)", "u+3**(j+1)*bp(j, delta)"),
    ("if k == 1:", "if k == -1:"),
    ("return -total * F(1, k + 1)", "return total * F(1, k + 1)"),
    ("return -bern(t + 1) * F(1, t + 1)", "return bern(t + 1) * F(1, t + 1)"),
    ("a = 3 * (r + 1 - k)", "a = 4 * (r + 1 - k)"),
    ("b = 2 * (2 * r + 2 - k)", "b = 3 * (2 * r + 2 - k)"),
    ("h = 3 * r + 1", "h = 3 * r + 2"),
    ("(1 + 2**(h-j))", "(1 - 2**(h-j))"),
    ("2**(h-r)", "2**(h-r+1)"),
    ("both * zeta(4*r+1)", "both * zeta(4*r+3)"),
    ("factorial(3*n-1))", "factorial(3*n))"),
    ("1 + F(1, 2**(4*n-1))", "1 + F(1, 2**(4*n+1))"),
    ("beta * zeta(8*n-3)", "beta * zeta(8*n-1)"),
    ("2**(3*n+3) * n", "2**(3*n+2) * n"),
    ("3**(2*n-2)), (a+b)", "3**(2*n-1)), (a+b)"),
    ("return x * y * (x+y) * (x+2*y)", "return x * y * (x+y) * (x+3*y)"),
    ("x**(3*r-k) * y", "x**(3*r-k+1) * y"),
    ("slopes = (F(1), F(2), F(3), F(3, 2))", "slopes = (F(1), F(2), F(3), F(5, 2))"),
    ("q*F((-1)**(h-k), h-k)", "q*F((-1)**(h-k+1), h-k)"),
    ("3**(3*r+1))) * zeta(6*r+1)", "3**(3*r+2))) * zeta(6*r+1)"),
    ("d = 1-2**(2*r+1)", "d = 1+2**(2*r+1)"),
    ("cc = beta*F(1, 4**(r+1))", "cc = beta*F(1, 4**r)"),
    ("wval = -5-vp(n, 2)", "wval = -4-vp(n, 2)"),
    ("err = ds-beta*F(1, 2*ksum)", "err = ds-beta*F(1, 4*ksum)"),
    ("j = sum(comb(e, i)*2**i*bern(i)", "j = sum(comb(e, i)*3**i*bern(i)"),
    ("va = -vp(n*comb(3*n, n), 3)", "va = -vp(n*comb(3*n, n), 3)-1"),
    ("F(1, 5**(2*n-2+n%2))", "F(1, 5**(2*n-2))"),
]


def physical():
    src = Path(__file__).read_bytes()
    test(src.isascii() and b"\r" not in src and not src.startswith(b"#!"), "source encoding")
    test(max(map(len, src.splitlines())) <= 115, "source width")
    tree = ast.parse(src)
    test(not any(isinstance(n, (ast.Div, ast.Assert)) for n in ast.walk(tree)), "syntax contract")
    test(not any(isinstance(n, ast.Constant) and isinstance(n.value, float) for n in ast.walk(tree)), "no floats")
    head, foot = src.split(b"\nMUTATIONS = [", 1)
    flags = []
    if sys.dont_write_bytecode:
        flags.append("-B")
    if sys.flags.no_site:
        flags.append("-S")
    if sys.flags.optimize:
        flags.append("-" + "O"*sys.flags.optimize)
    with tempfile.TemporaryDirectory() as td:
        for i, (old, new) in enumerate(MUTATIONS):
            a, b = old.encode("ascii"), new.encode("ascii")
            test(head.count(a) == 1 and b"\n" not in a+b, "one physical edit " + str(i))
            path = Path(td, "mutant" + str(i) + ".py")
            path.write_bytes(head.replace(a, b) + b"\nMUTATIONS = [" + foot)
            p = subprocess.run([sys.executable, *flags, str(path), "--probe"], capture_output=True, timeout=90)
            test(p.returncode == 19 and p.stdout.startswith(b"REJECT ") and not p.stderr, "mutant " + str(i))
    return len(MUTATIONS)


def run():
    args = sys.argv[1:]
    if args == ["--probe"]:
        check(True)
        return
    test(args in ([], ["--mutate"]), "options")
    n = check()
    print("Exact B2 indices 1.." + str(n) + "; ternary periods m=2,3,4,5; binary periods m=3..7.")
    print("Source tables: B2 and G2 at 0 through -6. G2 units 1..18; periods m=1,2.")
    print("Beta boundary, primitive roots, polar moments, and convolution valuations checked.")
    if args:
        print("Physical single-line mathematical mutations killed: " + str(physical()))


if __name__ == "__main__":
    try:
        run()
    except Mismatch as ex:
        print("REJECT " + str(ex))
        sys.exit(19)

