"""Exact certificates for the two-curvature and low-dimensional three-curvature calculations."""
import ast
import itertools
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from pathlib import Path

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")


def check(ok, name):
    if not ok:
        raise ValueError(name)


class P:
    """Sparse rational polynomials in three formal variables."""
    def __init__(self, x=0):
        if isinstance(x, P):
            self.d = x.d
        elif isinstance(x, dict):
            self.d = {k: Q(v) for k, v in x.items() if v}
        else:
            self.d = {(0, 0, 0): Q(x)} if x else {}

    def __add__(self, y):
        v = dict(self.d)
        for key, b in P(y).d.items():
            v[key] = v.get(key, 0) + b
        return P(v)

    __radd__ = __add__

    def __neg__(self):
        return P({k: -v for k, v in self.d.items()})

    def __sub__(self, y):
        return self + (-P(y))

    def __rsub__(self, y):
        return P(y) + (-self)

    def __mul__(self, y):
        d = {}
        for i, x in self.d.items():
            for j, v in P(y).d.items():
                k = tuple(e + f for e, f in zip(i, j))
                d[k] = d.get(k, 0) + x * v
        return P(d)

    __rmul__ = __mul__

    def __pow__(self, e):
        check(isinstance(e, int) and e >= 0, "power")
        z = P(1)
        for _ in range(e):
            z = z * self
        return z

    def deriv(self, axis):
        d = {}
        for k, b in self.d.items():
            if k[axis]:
                i = list(k)
                i[axis] -= 1
                d[tuple(i)] = k[axis] * b
        return P(d)

    def coeff(self, axis, index):
        return P({tuple(0 if j == axis else e for j, e in enumerate(k)): b
                  for k, b in self.d.items() if k[axis] == index})

    def plug(self, axis, value):
        return sum((self.coeff(axis, i) * value ** i
                    for i in range(1 + max((k[axis] for k in self.d), default=0))), P())

    def __eq__(self, y):
        return self.d == P(y).d


def var(j):
    return P({tuple(int(i == j) for i in range(3)): 1})


def two():
    m, p, r = map(var, range(3))
    n = m - 1
    b = m + 2*p - 4
    d = m*(m+2*p-2)
    s = 3*m + 2*p - 4
    den = 4*n
    b1 = n*b*b + s*s + den*m*(p-2)
    b2 = b*d
    resonance = 2*p - (m-2)**2
    h = d-(m-2)*s
    check(h == 2*resonance, "resonance")
    check(s+n*b == d, "gap")
    check(2*n*b + 4*n*m == 2*n*s, "trace")
    check((2*d-n*s)*(b1+b2)-h*b1 == 2*m*m*(2*p-1)*b*(2*m+2*p-3), "obstruction")
    check((m-r)*(r*b+2*m)+(m-r)**2*b == (m-r)*m*(b+2), "general multiplicities")
    check((b1+b2).plug(0, 2).plug(1, 2) == 56, "surface beta sum times four")
    return "two: gap, multiplicity, resonance, cleared obstruction and surface"


def sylvester(f, g):
    rows = []
    for h, deg, shifts in ((f, 2, 3), (g, 3, 2)):
        for j in range(shifts):
            rows.append([P(0)]*j + [h.coeff(2, i) for i in range(deg, -1, -1)]
                        + [P(0)]*(shifts-j-1))
    acc = P()
    for perm in itertools.permutations(range(5)):
        sign = sum(perm[i] > perm[j] for i in range(5) for j in range(i+1, 5))
        term = P((-1)**sign)
        for i, j in enumerate(perm):
            term = term * rows[i][j]
        acc += term
    return acc


def horner(a, cs):
    h = P()
    for c in cs:
        h = h*a+c
    return h


def three(t):
    a, x, w = map(var, range(3))
    y = 1-x
    xx, yy = x, Q(1, t)*y
    g = -x*y*((a+xx)*w+a+yy)
    k = 2*a*w*(1+w)
    ell = -(a+xx)*x*w + (a+yy)*y
    tr = x*w-y
    c = a*a + x*xx + y*yy + Q(1, 2)*(3*a-1)*(1-a)
    f = 2*(2*ell**2 + g*ell.deriv(1) + k*ell.deriv(2) - a*(1+w)*ell + tr*ell - w*c)
    j = g*f.deriv(1) + k*f.deriv(2)
    check(max(i[2] for i in f.d) == 2 and max(i[2] for i in j.d) == 3, "Sylvester degrees")
    s = sylvester(f.plug(1, -1), j.plug(1, -1))
    if t == 1:
        cs = [2, 87, 1260, 3583, -3258, -5895, -1620, 81]
        factor = 576*(a-1)*(a+1)**3*(a+2)
        v = Q(1, 2)
        mid = sylvester(f.plug(1, v), j.plug(1, v))
        k0 = -9*a*a*(a+1)**2*(a+2)**2*(2*a+1)**2*(4*a-3)**2*(a*a+3*a-1)
        check(256*mid == k0, "removable resonance at a=3/4")
    else:
        cs = [36, 1101, 11077, 20157, -30291, -31457, -9753, -1641, -189]
        factor = 32*a*(a-1)*(a+1)**2
    check(s == factor*horner(a, cs), "resultant")
    # Map a=(1+3v)/(3+3v) and clear its positive denominator.
    num, den = 1+3*a, 3+3*a
    h = sum((v*num**(len(cs)-1-i)*den**i for i, v in enumerate(cs)), P())
    check(all(v < 0 for v in h.d.values()) and h.d.get((0, 0, 0), 0) < 0, "sign on interval")
    check(f.plug(1, 1).coeff(2, 1) == -2*(a*(a+1)+c.plug(1, 1)), "zero block")
    return "three: multiplicities 1,1,%s; symbolic resultant and interval sign" % t


def controls():
    # Independently re-expand the leading power after S=P+T*U, J=h'+B*h*U.
    u, T, B = map(var, range(3))
    for n, r, t in ((2, 1, 1), (3, 1, 2)):
        q = Q(r*t, n)
        s = 7+T*u
        j = 11+B*13*u
        e = (17+19*u+T*(-Q(1, n)*u*u+23)-Q(26, 1)*q**(-1)*B*j+Q(2, n)*s*u)*s
        e -= T*q**(-1)*j*j
        check(e.coeff(0, 3) == Q(1, n)*T*T, "leaf leading coefficient")
        odd_square = (Q(2*(t-r), n)*q**(-1))**2*j*j*s**3
        check(odd_square.coeff(0, 6) == 0, "leaf odd term degree")
    return "leaf: nonzero cubic vs degree-five squared correction"


def shape(raw):
    check(raw.isascii() and b"\r" not in raw and raw.endswith(b"\n"), "ASCII LF")
    check(not raw.startswith(b"#!") and max(map(len, raw.splitlines())) <= 115, "line format")
    for v in ast.walk(ast.parse(raw)):
        check(not isinstance(v, (ast.Assert, ast.Div)), "proscribed AST")
        check(not (isinstance(v, ast.Constant) and isinstance(v.value, float)), "float")


def mutate(raw):
    pairs = [
        ("b = m + 2*p - 4", "b = m + 2*p - 3"),
        ("h = d-(m-2)*s", "h = d-(m-1)*s"),
        ("b2 = b*d", "b2 = b*s"),
        ("yy = x, Q(1, t)*y", "yy = x, Q(2, t)*y"),
        ("k = 2*a*w*(1+w)", "k = 2*a*w*(1-w)"),
        ("- a*(1+w)*ell", "+ a*(1+w)*ell"),
        ("tr = x*w-y", "tr = x*w+y"),
        ("Q(2, n)*s*u)*s", "Q(3, n)*s*u)*s"),
        ("-30291, -31457", "-30290, -31457"),
    ]
    cut = raw.index(b"def mutate(raw):")
    with tempfile.TemporaryDirectory() as td:
        for i, (before, after) in enumerate(pairs):
            old, new = before.encode(), after.encode()
            check(raw[:cut].count(old) == 1, "unique physical site")
            path = Path(td, "m%d.py" % i)
            path.write_bytes(raw[:cut].replace(old, new)+raw[cut:])
            for opts in (["-B", "-S"], ["-B", "-S", "-O"]):
                run = subprocess.run([sys.executable]+opts+[str(path)], capture_output=True)
                check(run.returncode != 0 and b"ValueError:" in run.stderr, "mutant survived or misfired")
    print("mutants: 9 physical edits rejected under normal and optimized execution")


def main():
    raw = Path(__file__).read_bytes()
    shape(raw)
    check(sys.argv[1:] in ([], ["--mutate"]), "arguments")
    for msg in (two(), controls(), three(1), three(2)):
        print(msg)
    if sys.argv[1:]:
        mutate(raw)
    print("PASS")


if __name__ == "__main__":
    main()
