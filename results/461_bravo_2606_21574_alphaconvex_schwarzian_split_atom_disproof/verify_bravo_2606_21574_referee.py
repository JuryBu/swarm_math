"""Referee's exact audit. Python 3.9+, stdlib only. See --mutations for physical tests."""
import ast
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from math import comb
from pathlib import Path


class Rejected(Exception):
    pass


def need(x, label):
    if not x:
        raise Rejected(label)


def trim(p):
    p = list(map(Q, p))
    while len(p) > 1 and not p[-1]:
        p.pop()
    return tuple(p) or (Q(0),)


def add(a, b):
    p = [Q(0)] * max(len(a), len(b))
    for v in (a, b):
        for i, c in enumerate(v):
            p[i] += c
    return trim(p)


def mul(a, b):
    p = [Q(0)] * (len(a) + len(b) - 1)
    for i, c in enumerate(a):
        for j, d in enumerate(b):
            p[i + j] += c * d
    return trim(p)


def neg(a):
    return tuple(-v for v in a)


def diff(a):
    return trim(i * a[i] for i in range(1, len(a)))


def divrem(a, b):
    q = [Q(0)] * max(1, len(a) - len(b) + 1)
    while any(a) and len(a) >= len(b):
        j = len(a) - len(b)
        c = Q(a[-1], b[-1])
        q[j] = c
        a = add(a, mul((0,) * j + (-c,), b))
    return trim(q), a


class R:
    """Rational functions over Q in one indeterminate, coefficient arrays low to high."""
    def __init__(self, a, b=(1,)):
        if isinstance(a, R):
            self.a, self.b = a.a, a.b
            return
        a = trim(a if isinstance(a, tuple) else (a,))
        b = trim(b)
        need(any(b), "rational denominator")
        g, h = a, b
        while any(h):
            g, h = h, divrem(g, h)[1]
        a, b = divrem(a, g)[0], divrem(b, g)[0]
        self.a, self.b = [tuple(Q(x, b[-1]) for x in p) for p in (a, b)]

    def inv(self):
        return R(self.b, self.a)

    def __neg__(self):
        return R(neg(self.a), self.b)

    def __add__(self, x):
        x = R(x)
        return R(add(mul(self.a, x.b), mul(x.a, self.b)), mul(self.b, x.b))

    __radd__ = __add__

    def __sub__(self, x):
        return self + (-R(x))

    def __rsub__(self, x):
        return -self + x

    def __mul__(self, x):
        x = R(x)
        return R(mul(self.a, x.a), mul(self.b, x.b))

    __rmul__ = __mul__

    def __pow__(self, k):
        need(isinstance(k, int) and k >= 0, "power")
        y = R(1)
        for unused in range(k):
            y *= self
        return y

    def der(self):
        return R(add(mul(diff(self.a), self.b), neg(mul(self.a, diff(self.b)))), mul(self.b, self.b))

    def __eq__(self, x):
        x = R(x)
        return self.a == x.a and self.b == x.b


def ratio(x, y):
    return R(x) * R(y).inv()


def sym():
    n = R((0, 1))
    rho = n.inv()
    b = 2 - rho
    # V is a common linear factor: work with V=1. x=1/t; integral divides coefficient j by 2n+j-1.
    # -2*n*sum w log(1-i*x*u): centered term vanishes, i^2=-1 and V=1.
    log_a2 = Q(-1, 2)*(2*n)
    j2 = ratio(log_a2 * (2*n-1), 2*n+1)
    d = rho * j2
    # Falling factorial derivative ratios for F=t^(-b)*(1+d*t^-2). Divide third by first etc.
    def ff(x, k):
        y = R(1)
        for i in range(k):
            y *= x - i
        return y
    v = [ff(-b, k) for k in range(4)]
    w = [d * ff(-b-2, k) for k in range(4)]
    p0 = ratio(v[2], v[1])
    p2 = ratio(w[2] - p0*w[1], v[1])
    q0 = ratio(v[3], v[1])
    q2 = ratio(w[3] - q0*w[1], v[1])
    s0 = 4*q0 - 6*p0**2
    s2 = 4*q2 - 12*p0*p2
    need(s0 == -2*(3-rho)*(1-rho), "variance base")
    need(s2 == -ratio(8*(2-b)*(b+2)*(2*n-1), b*(2*n+1)), "variance sign/factor")
    print("variance: exact identity in Q(n), K/V=8*(4*n-1)/(n*(2*n+1))")
    need(-s2 == ratio(8*(4*n-1), n*(2*n+1)), "simplified K")
    # J_alpha's coefficients: (1+alpha)*a2, 2*(1+2*alpha)*a3-(1+3*alpha)*a2^2.
    # m2 and m1^2 enter linearly; testing their two coordinate vectors is an identity.
    for m1, m2 in [(0, 1), (1, 0)]:
        a2 = ratio(2*m1, 1+rho)
        a3 = ratio(2*m2 + (1+3*rho)*a2**2, 2*(1+2*rho))
        val = 6*(a3-a2**2)
        need(val == ratio(6*n, n+2)*(m2-ratio(2*n, n+1)*m1**2), "moment identity")
    print("origin: m2 and m1^2 coefficients equal as rational functions; n=2,3 pass")
    need(Q(6*2, 2+2) > Q(5, 2) and Q(6*3, 3+2) > Q(32, 9), "origin cases")

    z = R((0, 1))
    H = ratio(z**2*(3-z), 3*(1-z)**3)
    need(H.der() == ratio(2*z, (1-z)**4), "integral k squared")
    p = ratio(H.der().der(), H.der()) - ratio(H.der(), 2*H)
    need(p == ratio(5, 2*(1-z)) + ratio(1, 2*(3-z)), "Koebe logarithmic derivative")
    sk = p.der() - Q(1, 2)*p**2
    need(sk == -ratio(3*z**2-16*z+18, 2*(3-z)**2*(1-z)**2), "Koebe Schwarzian")
    pf = -ratio(5, 8*(1-z)**2) + ratio(3, 8*(3-z)**2) - ratio(5, 4*(1-z)*(3-z))
    need(sk == pf, "Koebe partial fractions")
    gap = ratio((1-z)**2*(27+4*z-3*z**2), 2*(3-z)**2)
    need(Q(5, 2) + (1-z**2)**2*sk == gap, "Koebe norm gap")
    print("Koebe: primitive, pre-Schwarzian, Schwarzian, partial fractions and gap polynomial exact")


def product(a, b, order):
    return tuple(sum(a[j]*b[k-j] for j in range(k+1)) for k in range(order+1))


def power(a, v, order):
    """Binomial recurrence from A*B'=v*A'*B; divide off a[0]^v, even for a fractional v."""
    y = [Q(1)]
    for k in range(1, order+1):
        y.append(Q(sum(((v+1)*j-k)*a[j]*y[k-j] for j in range(1, k+1)), k*a[0]))
    return y


def cert(n, t):
    h = Q(1, 2**48)
    D = 1-h*t
    E = t*t + D
    need(0 < D < 1 and n < t*t, "interior")
    # Denominator comes from multiplying the conjugate factors, not fitted to a polynomial.
    cs = 1-Q(h*h, 2)
    need(Q(1-2*cs*D+D*D, h*h) == E, "chord")
    a = Q(D**(n-1), E**n)
    dz = (D, -h, 0)
    eq = (E, 2*t-h, 1)
    aj = product(power(dz, n-1, 2), power(eq, -n, 2), 2)
    # Independently cross-check derivative data from logarithms.
    p = -Q((n-1)*h, D) - Q(n*(2*t-h), E)
    pp = -Q((n-1)*h*h, D**2) - Q(n*(2*E-(2*t-h)**2), E**2)
    need(aj[1] == p and 2*aj[2] == pp+p*p, "integrand jets")
    u = Q(1, (2*n-1)*t**(2*n-1))
    L = Q(0)
    for k in range(18):
        oracle = Q((-1)**k*comb(n+k-1, k), (2*n+2*k-1)*t**(2*n+2*k-1))
        need(u == oracle, "integral term")
        L += u
        f = Q((n+k)*(2*n+2*k-1), (k+1)*(2*n+2*k+1)*t*t)
        need(0 < f < Q(n, t*t) < 1, "alternation")
        u *= -f
    need(k == 17 and oracle < 0 < u, "last included term")
    M = Q(h, 2*(1+t*t)**(n-1))
    # d/dt M = -(n-1)*h*t*(1+t^2)^(-n), and primitive vanishes at infinity.
    need(Q(2*(1-n)*t*M, 1+t*t) == -Q((n-1)*h*t, (1+t*t)**n), "moment primitive")
    L -= M
    need(L > 0, "L positive")
    # Form the Taylor series of J^rho about t with J(t) artificially replaced by L.
    jj = (L, -a, -Q(a*aj[1], 2), -Q(a*aj[2], 3))
    y = power(jj, Q(1, n), 3)
    s = Q(6*y[3], y[1]) - 6*Q(y[2], y[1])**2
    weight = Q((1-D**2)**2, h*h)
    U = weight*s
    # Independent chain-rule oracle for these data.
    U0 = (2*t-h*t*t)**2*(pp-Q(p*p, 2)+Q((n*n-1)*a*a, 2*n*n*L*L))
    need(U == U0, "composition")
    C = 2*(3-Q(1, n))*(1-Q(1, n))
    return -U-C


def run():
    sym()
    for n, t, low, den in [(2, 4, 303, 1000), (10, 4, 77, 1000),
                           (50, 32, 306, 10**6), (100, 32, 154, 10**6)]:
        x = cert(n, t)
        need(Q(low, den) < x < Q(low+1, den), "table enclosure")
        floor = (x.numerator*10**12) // x.denominator
        print("n=%d t=%d floor(10^12*(-U-C))=%d" % (n, t, floor))


# Mutation index. Only the source above this line may be changed.
EDITS = [
    ("b = 2 - rho", "b = 2 + rho"),
    ("Q(-1, 2)*(2*n)", "Q(1, 2)*(2*n)"),
    ("log_a2 * (2*n-1)", "log_a2 * (2*n+1)"),
    ("2*n+1)\n    d =", "2*n+3)\n    d ="),
    ("d = rho * j2", "d = 2*rho * j2"),
    ("ff(-b-2, k)", "ff(-b-1, k)"),
    ("p0*w[1]", "p0*w[2]"),
    ("q0*w[1]", "q0*w[2]"),
    ("4*q0 - 6", "4*q0 + 6"),
    ("4*q2 - 12", "4*q2 - 6"),
    ("2*m1, 1+rho", "2*m1, 1+2*rho"),
    ("2*m2 + (1+3*rho)", "2*m2 - (1+3*rho)"),
    ("2*(1+2*rho))", "2*(1+rho))"),
    ("6*(a3-a2**2)", "6*(a3+a2**2)"),
    ("z**2*(3-z)", "z**2*(3+z)"),
    ("3*(1-z)**3", "3*(1-z)**2"),
    ("2*H)", "3*H)"),
    ("Q(1, 2)*p**2", "Q(1, 3)*p**2"),
    ("3*z**2-16*z+18", "3*z**2+16*z+18"),
    ("+ ratio(3, 8*", "- ratio(3, 8*"),
    ("27+4*z-3*z**2", "27+4*z+3*z**2"),
    ("1-Q(h*h, 2)", "1-Q(h*h, 3)"),
    ("dz = (D, -h, 0)", "dz = (D, h, 0)"),
    ("eq = (E, 2*t-h, 1)", "eq = (E, 2*t+h, 1)"),
    ("power(eq, -n, 2)", "power(eq, n, 2)"),
    ("2*E-(2*t-h)**2", "E-(2*t-h)**2"),
    ("for k in range(18):", "for k in range(17):"),
    ("u *= -f", "u *= f"),
    ("(n+k)*(2*n+2*k-1)", "(n+k+1)*(2*n+2*k-1)"),
    ("2*(1+t*t)**(n-1)", "2*(1+t*t)**n"),
    ("-Q(a*aj[2], 3)", "-Q(a*aj[2], 6)"),
    ("power(jj, Q(1, n), 3)", "power(jj, Q(2, n), 3)"),
    ("(1-D**2)**2", "(1-D)**2"),
    ("2*(3-Q(1, n))", "2*(3+Q(1, n))"),
]


def source(path):
    raw = path.read_bytes()
    need(raw.isascii() and b"\r" not in raw and raw.endswith(b"\n"), "source ASCII LF")
    need(not raw.startswith(b"#!") and max(map(len, raw.splitlines())) <= 115, "source format")
    txt = raw.decode("ascii")
    for node in ast.walk(ast.parse(txt)):
        bad = isinstance(node, (ast.Div, ast.Assert))
        bad |= isinstance(node, ast.Constant) and type(node.value) not in (int, bool, str, bytes, type(None))
        need(not bad, "source nodes")
    return txt


def mutations(path):
    txt = source(path)
    main, rest = txt.split("\n# Mutation index.", 1)
    with tempfile.TemporaryDirectory(prefix="r26-ref-") as d:
        for i, (old, new) in enumerate(EDITS, 1):
            need(main.count(old) == 1, "edit not unique %d" % i)
            f = Path(d, "mutant_%02d.py" % i)
            f.write_bytes((main.replace(old, new, 1) + "\n# Mutation index." + rest).encode("ascii"))
            source(f)
            flags = [sys.executable, "-B", "-S"]
            if sys.flags.optimize:
                flags.append("-O")
            proc = subprocess.run(flags+[str(f)], stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                                  env=dict(os.environ, PYTHONIOENCODING="utf-8"))
            need(proc.returncode == 23 and not proc.stderr and b"REJECT: " in proc.stdout, "survivor %d" % i)
            print("mutation %02d: %s" % (i, proc.stdout.decode("utf-8").splitlines()[-1]))
    print("physical mathematical mutations killed: %d/%d" % (len(EDITS), len(EDITS)))


def entry():
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8", newline="\n")
    path = Path(__file__)
    source(path)
    need(sys.argv[1:] in ([], ["--mutations"]), "arguments")
    run()
    if sys.argv[1:]:
        mutations(path)
    print("PASS")


if __name__ == "__main__":
    try:
        entry()
    except Rejected as exc:
        print("REJECT: " + str(exc))
        sys.exit(23)
