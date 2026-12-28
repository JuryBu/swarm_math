"""Independent exact finite witnesses. Run with -B -S, then repeat with -B -S -O."""
import ast
from fractions import Fraction as Q
from itertools import product
from math import factorial
from pathlib import Path
import os
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Disproved(Exception):
    pass


def ck(pred, name):
    if not pred:
        raise Disproved(name)


def norm(p):
    p = list(map(Q, p))
    while p and p[-1] == 0:
        p.pop()
    return tuple(p)


X = (0, 1)
ONE = (1,)


def add(a, b):
    return norm((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)
                for i in range(max(len(a), len(b))))


def scale(a, k):
    return norm(x * k for x in a)


def sub(a, b):
    return add(a, scale(b, -1))


def mul(a, b):
    p = [0] * (len(a) + len(b))
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            p[i+j] += x*y
    return norm(p)


def power(a, n):
    b = ONE
    for _ in range(n):
        b = mul(b, a)
    return b


def der(a):
    return norm(i*a[i] for i in range(1, len(a)))


def compose(a, b):
    out = ()
    for coeff in reversed(a):
        out = add(mul(out, b), (coeff,))
    return out


def ev(p, x):
    return sum((v*x**i for i, v in enumerate(p)), Q(0))


def quot(a, b):
    out = ()
    while len(a) >= len(b):
        term = (0,) * (len(a)-len(b)) + (Q(a[-1], b[-1]),)
        a = sub(a, mul(term, b))
        out = add(out, term)
    ck(not a, "exact polynomial division")
    return out


def mean(p):
    return sum((p[2*i]*Q(factorial(2*i), 2**i*factorial(i)) for i in range((len(p)+1)//2)), Q(0))


def dyn():
    d = Q(1, 31)
    k0, k1 = Q(1, 3), Q(2)
    weight = Q(k0, 2*k1)  # @2*k1>3*k1
    ck(-k0 + weight*k1 == -Q(k0, 2), "dini weight")
    for k, x, y in product((k0, k1), (-3, 2), (-2, 0, 5)):
        e = d*y
        w = x+e  # @x+e>x-e
        dv = Q(-k*x-y, d)
        dw = -k*w+k*e  # @+k*e>-k*e
        de = -k*w+(k-Q(1, d))*e  # @k-Q>k+Q
        ck((dw, de) == (y+d*dv, d*dv), "frozen columns")
        slope = lambda z, dz: dz*(1 if z > 0 else -1) if z else abs(dz)
        upper = (-k0+weight*k1)*abs(w)+(k1+weight*(k1-Q(1, d)))*abs(e)
        ck(slope(w, dw)+weight*slope(e, de) <= upper, "dini signs")
        ck(upper <= -Q(k0, 2)*(abs(w)+weight*abs(e)), "small mass")
    for z, m, u, drive in product((-2, 4), (Q(1, 13), Q(2, 17)), (-3, 1), (2, 9)):
        zz, a0, slope, c = 1, 3, -5, Q(2, 3)
        aa = a0+slope*(z-zz)
        err = z-zz
        q = -slope
        w = err+m*u  # @+m*u>-m*u
        muprime = aa-u-m*c*u*u+drive  # @-m*c>+m*c
        eprime = u-a0-drive  # @-drive>+drive
        target = -q*w+m*q*u-m*c*u**2  # @+m*q>-m*q
        ck(eprime+muprime == target, "compensated error")
        P, V, zd, ap, al, cp, f = 3, -2, 5, -4, -7, 3, 6
        t = P-zd+m*V  # @+m*V>-m*V
        mv = (ap-m*cp*u*u)*P-(1+2*m*c*u)*V+f  # @+2*m>-2*m
        direct = V-(al*zd+f)+mv
        rhs = ap*t-m*ap*V+(ap-al)*zd-m*cp*P*u**2-2*m*c*u*V  # @-m*cp>+m*cp
        ck(rhs == direct, "directional compensation")
        sr, ss = Q(4, 3), Q(5, 7)
        trans = Q(sr, ss)**2  # @**2>**3
        ds = ss*c*u
        log_der = -Q(1, m)-2*Q(ds, ss)  # @-2*Q>+2*Q
        ck(trans*ss*ss == sr*sr and m*log_der == -(1+2*m*c*u), "fast factor")
        # Arbitrary cubic slow position and affine resolvent, hence Lq=L'.
        path, ell = (4, 2, 3, 1), (3, 4)
        prod = mul(der(ell), der(path))  # @der(ell)>ell
        prim = (0,) + tuple(Q(x, i+1) for i, x in enumerate(prod))
        a, b, ini = -1, 2, Q(3, 5)
        bzero, j = 4, Q(1, 7)
        l0, lt = ev(ell, a), ev(ell, b)
        ellw = d*(ini*l0+ev(prim, b)-ev(prim, a))
        # Independent integral of L' Z_m' = 4*(2+6s+3s^2) from -1 to 2.
        direct_int = 4*(ev(path, b)-ev(path, a))
        direct_r = Q(d*(ini*l0+direct_int), lt)-d*bzero  # @-d*bzero>+d*bzero
        kinetic = Q(j, d)+bzero  # @+bzero>-bzero
        e = Q(ellw, lt)-d*kinetic
        ck(direct_r == e+j, "formula five")


def ibp():
    # g=chi/v polynomial; this tests variable v and nonconstant weight, not a density estimate.
    s, b = (1, 2, 0, 1), (2, -1, 1)
    v, bd = der(s), der(b)
    g = (1, 2, 1)
    chi = mul(g, v)
    hpolys = [ONE, X]
    for n in range(1, 7):
        hpolys.append(sub(mul(X, hpolys[-1]), scale(hpolys[-2], n)))
    for phi in hpolys[1:]:
        primitive = (0,) + tuple(Q(c, i+1) for i, c in enumerate(phi))
        delta = sub(compose(primitive, s), compose(primitive, b))  # @primitive, b>primitive, s
        score = sub(mul(X, g), der(g))  # @sub(>add(
        defect = mul(mul(g, compose(phi, b)), sub(bd, v))  # @sub(bd, v)>sub(v, bd)
        lhs = mean(mul(chi, sub(compose(phi, s), compose(phi, b))))
        ck(lhs == mean(add(mul(delta, score), defect)), "localized Gaussian adjoint")
    # A variable reference derivative; choose A=v^4*(1+x) for exact polynomial division twice.
    A = mul(power(v, 4), (1, 1))
    def adj(w):
        t = quot(w, v)
        return sub(mul(X, t), der(t))  # @sub(>add(
    for phi in hpolys[2:]:
        target = mean(mul(compose(der(der(phi)), s), A))
        out = adj(adj(A))  # @adj(adj(A))>adj(A)
        ck(target == mean(mul(compose(phi, s), out)), "double Gaussian adjoint")
    for theta, k in product((Q(1, 5), Q(2, 3)), (Q(2, 7), Q(5, 9))):
        st = sub(s, scale(X, theta*k))  # @sub(>add(
        ak = sub(scale(v, k), (theta*k*k,))  # @sub(>add(
        for phi in hpolys[2:]:
            left = mean(mul(scale(X, k), compose(der(phi), st)))
            right = mean(mul(ak, compose(der(der(phi)), st)))
            ck(left == right, "correlated deletion")


def geometry():
    # With D=1+z^2 write an x-derivative as S^-j P(z) D^-n.
    D = (1, 0, 1)
    def nxt(P, j, n):
        top = sub(mul(D, der(P)), mul(P, (j, 2*n)))  # @2*n>3*n
        return top, j+1, n+1
    data = [(ONE, 0, 1, 4), ((-1, -1, -1), 0, 1, 3)]
    # Numerators from separately expanded product rule (D^{-n} S^{-j} convention).
    table = [[(1,), (0, -2), (-2, 2, 6), (6, 20, -22, -24)],
             [(-1, -1, -1), (-1, 0, 1), (1, 6, -1, -2)]]
    for (p, j, n, count), expected in zip(data, table):
        for i in range(count):
            ck(norm(p) == norm(expected[i]), "global derivative numerator")
            ck(len(p)-1 <= 2*n, "global rational degree bound")
            envelope = 9**j*sum(map(abs, p))
            ck(envelope > 0, "nonzero rational envelope")
            for z in (Q(-11, 2), Q(-1), Q(0), Q(2, 5), Q(7)):
                coeff = Q(ev(p, z), (1+z*z)**n)
                ck(abs(coeff)*9**j <= envelope, "finite derivative checks")
            p, j, n = nxt(p, j, n)
    # S_z/S=c; differentiate it recursively also in z, not x.
    sig = (1,)
    for n, expected in enumerate([(1,), (1,), (1, -2), (-1, -6, 6)]):
        ck(norm(sig) == norm(expected), "S derivative expansion")
        sig = add(mul(D, der(sig)), mul(sig, (1, -2*n)))  # @-2*n>2*n
    # e < sum_(0..3) 1/n! + (1/4!)/(1-1/5) < 3; hence e^2 < 9.
    eub = sum(Q(1, factorial(i)) for i in range(4)) + Q(5, 4*factorial(4))
    ck(eub < 3 and eub*eub < 9, "exponential bound")
    cut = 8  # @8>7
    tail = Q(2, cut**2)  # @2, cut>3, cut
    fourth = 3  # @3>4
    ck(tail*fourth == Q(6, 64) < Q(1, 4), "slow-fast tail")
    mult = Q(1, 1+cut**2)  # @1+cut>2+cut
    fast = Q(1, 9)  # @1, 9>1, 8
    kept = Q(1, 2)  # @1, 2>1, 3
    width = Q(1, 2)  # @1, 2>1, 3
    kernel = Q(1, 2)  # @1, 2>1, 3
    liminf = mult**2 * fast * kept * width * kernel  # @mult**2>mult
    slack = Q(1, 2)  # @1, 2>1, 4
    tv = Q(liminf*slack, 4)  # @slack, 4>slack, 3
    ck(liminf == Q(1, 72*65**2) and tv == Q(1, 576*65**2), "event TV constant")


def grid():
    count = 0
    for hi in range(9, 16):
        H = Q(hi, 16)
        d = 2*H-1  # @2*H-1>2*H+1
        beta = 2*H-2  # @2*H-2>2*H-1
        unit = Q(2*H*(2*H-1), (beta+1)*(beta+2))  # @2*H*(2>H*(2
        ck(unit == 1, "canonical square")
        power_eta = H+Q(1, 2)  # @H+Q>H-Q
        ck(power_eta-1 == Q(hi-8, 16), "MVN derivative")
        sharp = H-1  # @H-1>H+1
        force = 1+2*sharp  # @2*sharp>3*sharp
        ck(force == d and 0 < d < H < 1 and 1+sharp == H, "sharp force")
        ck(1-H == H-d and 2*H > 1, "lower and additive remainders")
        for gi in range(17, 2*hi):
            g = Q(gi, 32)
            for ti in range(1, 32):
                th = Q(ti, 32)
                if th <= Q(1-g, g):
                    continue
                ck(g+g*th > 1 and 2*g > 1, "Young strict exponents")
                conjugate = Q(1, 1-th)  # @1-th>1+th
                ck(Q(1, conjugate)+th == 1, "Young absorption")
                count += 1
        # Choose rates with exact fractional powers, without evaluating irrational numbers.
        den = 16
        a, b = 2**den, 3**den
        A = Q(1, 2**(2*hi))
        B = Q(1, 3**(2*hi))
        D = Q(b-a, b+a)  # @b-a>b+a
        cross = Q(a*A+b*B, a+b)  # @+b*B>-b*B
        raw = Q(A+B-2*cross, D**2)  # @2*cross>cross
        simple = Q(A-B, D)  # @A-B>A+B
        ck(raw == simple and D < 1, "cross exponential coefficients")
        for kap in (Q(2, 3), Q(3, 2), Q(4)):
            # Solve m alpha^2-alpha+k=0 and D^2=1-4*k*m to first order.
            a1 = kap**2  # @**2>**3
            dd = -2*kap  # @-2*kap>2*kap
            ck(kap*kap-a1 == 0 and 2*dd == -4*kap, "implicit first jet")
            pa = -2*H*Q(a1, kap)  # @-2*H>2*H
            coeff = pa-dd  # @pa-dd>pa+dd
            ck(coeff == (2-2*H)*kap > 0, "variance ratio slope")
    return count


def witnesses():
    dyn()
    ibp()
    geometry()
    return grid()


def static(src):
    ck(src.endswith(b"\n") and b"\r" not in src and not src.startswith(b"#!"), "LF")
    s = src.decode("ascii")
    ck(max(map(len, s.splitlines())) <= 115, "width")
    for n in ast.walk(ast.parse(s)):
        ck(not isinstance(n, (ast.Div, ast.Assert)), "syntax")
        ck(not (isinstance(n, ast.Constant) and isinstance(n.value, float)), "numeric type")
        ck(not (isinstance(n, ast.Attribute) and n.attr == "write_text"), "write mode")
    return s.splitlines(keepends=True)


def main():
    c = witnesses()
    if sys.argv[1:] == ["--child"]:
        return
    lines = static(Path(__file__).read_bytes())
    tag = "  # " + "@"
    killed = 0
    with tempfile.TemporaryDirectory() as td:
        for i, line in enumerate(lines):
            if tag not in line:
                continue
            body, spec = line.rstrip("\n").split(tag)
            a, b = spec.split(">")
            ck(body.count(a) == 1, "unique mutation token at line " + str(i+1))
            p = Path(os.path.join(td, "m%03d.py" % i))
            data = lines[:i] + [body.replace(a, b)+"\n"] + lines[i+1:]
            p.write_bytes("".join(data).encode("ascii"))
            for flags in ([], ["-O"]):
                cmd = [sys.executable, "-B", "-S"] + flags + [str(p), "--child"]
                res = subprocess.run(cmd, capture_output=True, timeout=20)
                ck(res.returncode == 17 and res.stderr.startswith(b"WITNESS:"),
                   "undetected or non-witness failure: line " + str(i+1) + " " + str(res.stderr[:120]))
            killed += 1
    ck(killed >= 40, "mutation coverage")
    print("python=" + sys.version.split()[0] + " | stdlib | exact Fraction")
    print("PASS frozen drift; compensation (2),(5); fast factor; polynomial Gaussian adjoints (3),(6)")
    print("PASS derivative numerators; tail and TV constant 1/2433600; covariance cancellation and first jet")
    print("PASS admissible (H,g,theta) triples=" + str(c))
    print("physical single-line mutants=" + str(killed) + " killed in both modes; runs=" + str(2*killed))


if __name__ == "__main__":
    try:
        main()
    except Disproved as exc:
        print("WITNESS:", exc, file=sys.stderr)
        sys.exit(17)
