"""Exact certificates for the numerical part of the blind referee audit; no packages required."""
import ast
import math
import subprocess
import sys
import tempfile
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def require(ok, why):
    if not ok:
        raise ValueError(why)


class Poly(dict):
    """Sparse polynomial with integer coefficients; monomials are sorted tuples of variable names."""

    def __add__(self, other):
        z = Poly(self)
        for m, v in poly(other).items():
            z[m] = z.get(m, 0) + v
            if z[m] == 0:
                del z[m]
        return z

    __radd__ = __add__

    def __neg__(self):
        return Poly({m: -v for m, v in self.items()})

    def __sub__(self, other):
        return self + -poly(other)

    def __rsub__(self, other):
        return poly(other) + -self

    def __mul__(self, other):
        z = {}
        for a, i in self.items():
            for b, j in poly(other).items():
                m = tuple(sorted(a + b))
                z[m] = z.get(m, 0) + i * j
        return Poly({m: v for m, v in z.items() if v})

    __rmul__ = __mul__


def poly(z):
    if isinstance(z, Poly):
        return z
    return Poly({(): z}) if z else Poly()


def span(n, r):
    return (r + 1) * (n + 1 - r)  # M01


def plane(x, g):
    return 3 * x + g - 1  # M02


def extras2(r, x):
    return (r - 2) * (x + 1)  # M03


def branch(x, g):
    return 2 * g + 2 * x - 2  # M04


def extras1(r, x):
    return (r - 1) * (x + 1)  # M05


def equations(d, x, p):
    return d * x + 1 - p  # M06


def base(n, d, r):
    return r * (d - n - 2) - n + 3  # M07


def gap(s, t, b, p, k):
    return b + s * (t - 1) - k * p  # M08


def f(s, t, b):
    return 2 * b + 2 * s * (t - 1) - (s + 1) * (s + 1)  # M09


def h(s, t, b):
    return 4 * b + 4 * s * (t - 1) - 3 * (s + 1) * (s + 1)  # M10


def fend(t, b):
    return 2 * b - 13 + t * (t - 4)  # M11


def hend(t, b):
    return 4 * b + (t - 5) * (t - 5) - 28  # M12


def stair(x, r):
    return sum(range(x - r, 0, 1 - r))  # M13


def staircase_q(x, r):
    q, e = divmod(x - 1, r - 1)  # M14
    return (r - 1) * (q * (q - 1) // 2) + q * e  # M15


def cap(s):
    return ((s + 1) * (s + 1)) // 4  # M16


def reg(x, r):
    return x + 2 - r  # M17


def onto(x, r):
    return reg(x, r) - 1  # M18


def nonspecial(x, r):
    return reg(x, r) - 2  # M19


def poly_dim(k):
    return math.comb(k + 2, 2) - 1  # M20


def plane_cost(a, d):
    return poly_dim(d) - poly_dim(a) - poly_dim(d - a)  # M21


def plane_motion(n):
    return 3 * (n - 1)  # M22


def fzero(b):
    return 2 * b - 1  # M23


def hzero(b):
    return 4 * b - 3  # M24


def integer_min_d(n):
    return (3 * n + 5) // 2  # M25


def proof1_end(t):
    return t + 2  # M26


def proof2_end(t):
    return t  # M27


def gens():
    return [Poly({(c,): 1}) for c in "nrdstpgkbua"]


def symbols():
    n, r, d, s, t, p, g, k, b, u, a = gens()
    x = r + s
    D = r + t
    S = span(n, r)
    A = S + plane(x, g) + extras2(r, x)
    Z = S + branch(x, g) + extras1(r, x)
    B = base(n, D, r)
    # p and g are independent (not identified with P until taking the worst-case bound).
    first = equations(D, x, p) - A
    require(first == B + s * (t - 1) - p - g, "symbolic incidence")
    require(Z - A == g, "branch versus plane")
    require(equations(D, x, p) - Z == B + s * (t - 1) - p - 2 * g, "symbolic line")
    require(gap(s, t, B, p, 2) == B + s * (t - 1) - 2 * p, "plane worst case")
    require(gap(s, t, B, p, 3) == B + s * (t - 1) - 3 * p, "line worst case")
    slack = (s + 1) * (s + 1) - 4 * p
    require(2 * gap(s, t, b, p, 2) - f(s, t, b) == slack, "f floor slack")
    require(4 * gap(s, t, b, p, 3) - h(s, t, b) == 3 * slack, "h floor slack")
    for fun, end, c, at0, at1 in [(f, proof1_end(t), 1, fzero, fend), (h, proof2_end(t), 3, hzero, hend)]:
        y = (end - s) * at0(b) + s * at1(t, b)
        require(fun(0, t, b) == at0(b) and fun(end, t, b) == at1(t, b), "endpoints")
        require(end * fun(s, t, b) - y == c * end * s * (end - s), "chord identity")
    b2 = 2 * base(n, d, r)
    require(b2 == (r - 2) * n + 6 + r * (2 * d - 3 * n - 4), "B lower certificate")
    require(2 * (d - r) - n - 2 == 2 * d - 3 * n - 4 + 2 * (n + 1 - r), "t lower certificate")
    require(fend(4 + u, 7 + b) == 1 + 2 * b + u * (u + 4), "first wide")
    require(fend(8 + u, 6 + b) == 31 + 2 * b + u * (u + 12), "first narrow")
    require(hend(t, 8 + b) == 4 + 4 * b + (t - 5) * (t - 5), "second wide")
    require(hend(8 + u, 6 + b) == 5 + 4 * b + u * (u + 6), "second narrow")
    # For the staircase: cap for even s=2k is k(k+1); for odd s=2k+1 it is (k+1)^2.
    require((2 * k + 1) * (2 * k + 1) == 4 * k * (k + 1) + 1, "even parity")
    require((2 * k + 2) * (2 * k + 2) == 4 * (k + 1) * (k + 1), "odd parity")
    # Induction from empty staircases: add the leading 2k or 2k+1 term, respectively.
    require(k * (k + 1) - (k - 1) * k == 2 * k, "even induction step")
    require((k + 1) * (k + 1) - k * k == 2 * k + 1, "odd induction step")
    require((s - 2 * k) - (x - 1 - (k + 1) * (r - 1)) == k * (r - 3), "termwise domination")
    # With q=k, e=a and R=r-1, double the ordinary triangular sum to stay in Z.
    trial = k * (k - 1) * (r - 1) + 2 * k * a
    require(trial == 2 * k * (k * (r - 1) + a) - (r - 1) * k * (k + 1), "Euclidean form")
    require(a * (d - a) - 2 * (d - 2) == (a - 2) * (d - 2 - a), "plane factor endpoints")
    w = lambda i: i * (i + 3)
    require(w(d) - w(a) - w(d - a) == 2 * a * (d - a), "linear system product")
    require(2 * (d - 2) - plane_motion(n) == 2 * d - 3 * n - 4 + 3, "moving plane margin")
    require((d + 1) * (d + 2) - 2 * plane_motion(n) ==
            d * (d - 1) + 2 * (2 * d - 3 * n - 4) + 16, "plane exclusion")


def rows(n, d, r, x):
    s, t = x - r, d - r
    b, p = base(n, d, r), stair(x, r)
    g1, g2 = (gap(s, t, b, p, i) for i in (2, 3))
    require(p == staircase_q(x, r) and p <= cap(s), "staircase sum")
    require(p == sum(max(0, x - 1 - j * (r - 1)) for j in range(1, x)), "Castelnuovo index")
    require(cap(s) == sum(range(s, 0, -2)), "parity sum")
    require(r != 3 or p == cap(s), "sharp staircase")
    require(2 * t >= n + 2 and 2 * b >= (r - 2) * n + 6, "numerical lower bounds")
    require(onto(x, r) == x + 1 - r and nonspecial(x, r) == x - r, "regularity shifts")
    require(d >= onto(x, r) > nonspecial(x, r), "GLP permitted")
    require((d == onto(x, r)) == (r == 3 and x == d + 2), "exact equality locus")
    require(g1 > 0 and 2 * g1 >= f(s, t, b) > 0, "first range")
    if s <= t:
        require(g2 > 0 and 4 * g2 >= h(s, t, b) > 0, "second range")
    return g1, g2


def window():
    nxs = nl = edge = np = 0
    minima = [None, None]
    for n in range(6, 26):
        lo = integer_min_d(n)
        require(2 * lo >= 3 * n + 4 > 2 * (lo - 1), "integer endpoints")
        for d in range(lo, 2 * n + 5):
            require(poly_dim(d) + 1 > span(n, 2), "no planes")
            for a in range(2, d - 1):
                cost = plane_cost(a, d)
                require(cost == a * (d - a) and cost - plane_motion(n) >= 3, "planar incidence")
                np += 1
            for r in range(3, n + 2):
                for x in range(r, d + 3):
                    pair = rows(n, d, r, x)
                    nxs += 1
                    edge += int(x == d + 2 and r == 3)
                    nl += int(x <= d)
                    for i in range(1 + int(x <= d)):
                        if minima[i] is None or minima[i] > pair[i]:
                            minima[i] = pair[i]
    require(rows(6, 11, 3, 13) == (16, -14), "scope witness")
    require(rows(7, 13, 3, 15) == (32, -10), "second endpoint witness")
    return nxs, nl, edge, np, minima


def style(path):
    data = path.read_bytes()
    lines = data.decode("ascii").splitlines()
    require(data.endswith(b"\n") and b"\r" not in data and not data.startswith(b"#!"), "lines")
    require(max(map(len, lines)) <= 115 and len(lines) == data.count(b"\n"), "width")
    nodes = list(ast.walk(ast.parse(data)))
    require(not any(isinstance(v, (ast.Assert, ast.Div)) for v in nodes), "forbidden syntax")
    require(not any(isinstance(v, ast.Constant) and isinstance(v.value, float) for v in nodes), "float")


def mutants(path):
    # Replace a specific expression in each marked live formula. Tests and all unmutated formulas stay intact.
    changes = [
        ("n + 1", "n + 2"), ("3 * x", "2 * x"), ("r - 2", "r - 1"), ("2 * g", "3 * g"),
        ("r - 1", "r - 2"), ("1 - p", "1 + p"), ("n - 2", "n - 1"), ("t - 1", "t + 1"),
        ("s + 1", "s + 2"), ("3 * (s", "2 * (s"), ("b - 13", "b - 12"), ("- 28", "- 29"),
        ("1 - r", "-r"), ("x - 1", "x + 1"), ("+ q * e", "- q * e"), ("// 4", "// 3"),
        ("+ 2", "+ 1"), ("- 1", "- 2"), ("- 2", "- 1"), ("k + 2", "k + 3"),
        ("- poly_dim(a)", "+ poly_dim(a)"), ("n - 1", "n + 1"), ("- 1", "+ 1"), ("- 3", "- 2"),
        ("+ 5", "+ 4"), ("+ 2", "+ 1"), ("return t", "return t + 1"),
    ]
    lines = path.read_text(encoding="ascii").splitlines(True)
    with tempfile.TemporaryDirectory() as tmp:
        for idx, (old, new) in enumerate(changes, 1):
            tag = "  # M%02d" % idx
            matches = [j for j, line in enumerate(lines) if tag in line]
            require(len(matches) == 1, "mutation anchor")
            j = matches[0]
            require(old in lines[j], "mutation token")
            edited = lines.copy()
            edited[j] = lines[j].replace(old, new, 1)
            mutant = Path(tmp).joinpath("mutation_%02d.py" % idx)
            mutant.write_bytes("".join(edited).encode("ascii"))
            for opt in ([], ["-O"]):
                proc = subprocess.run([sys.executable, "-B", "-S"] + opt + [str(mutant)], capture_output=True)
                require(proc.returncode == 1 and proc.stderr == b"" and b"FAIL " in proc.stdout,
                        "surviving or malformed mutation %02d" % idx)
                require(b"FAIL width" not in proc.stdout, "mutation killed only by style gate")
    return len(changes)


def main(args):
    require(args in ([], ["--mutations"]), "usage")
    path = Path(__file__)
    style(path)
    symbols()
    print("Exact polynomial identities: incidence, both chords, endpoint certificates, parity and plane costs")
    nxs, nl, edge, np, minima = window()
    print("n=6..25, d=ceil((3n+4)/2)..2n+4: plane=%d line=%d GLP-equalities=%d factorizations=%d" %
          (nxs, nl, edge, np))
    print("Minimum certified bounds in window: plane=%d line=%d" % tuple(minima))
    print("At (n,d,x,r)=(6,11,13,3): first=16 second=-14; second used outside its proven range")
    if args:
        number = mutants(path)
        print("Physical formula mutants killed in both child modes: %d/%d (%d subprocesses, stderr empty)" %
              (number, number, 2 * number))
    print("PASS")


if __name__ == "__main__":
    try:
        main(sys.argv[1:])
    except ValueError as error:
        print("FAIL " + str(error))
        sys.exit(1)
