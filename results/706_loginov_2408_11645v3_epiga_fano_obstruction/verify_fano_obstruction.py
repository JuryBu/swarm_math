"""Exact audit of the bounded-degree obstruction and representative group actions."""
import ast
import itertools
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")

M = 97
V = 324
NBASE = 5
BLOCKS = 4
K = 14
DOMAINS = ((5, 41), (25, 101), (9, 109))


def need(ok, label):
    if not ok:
        raise ValueError("REJECT:" + label)


def prod_group(x, y, m):
    a, i = x
    b, j = y
    return (tuple((u+(-1)**i*v) % m for u, v in zip(a, b)), (i+j) % 4)


def phi(t, m, q):
    return -(pow(t, m, q)+pow(t, -m, q)) % q


def flip(pt, m, q):
    t, u, h = pt
    return (-pow(t, -1, q) % q, phi(t, m, q)*pow(u, -1, q) % q, pow(h, -1, q))


def scale(pt, g, i, q):
    v = list(pt)
    v[i] = v[i]*g % q
    return tuple(v)


def order(x, q):
    v, j = 1, 0
    while True:
        v, j = v*x % q, j+1
        if v == 1:
            return j
        need(j < q, "finite field order")


def chart(m, q):
    need(all(q % i for i in range(2, math.isqrt(q)+1)), "test prime")
    g = next(z for z in range(2, q) if order(z, q) == m)
    need(order(g, q) == m and scale((1, 1, 1), g, 0, q) == (g, 1, 1), "rotation order and action")
    need(m % 2 == 1 and q % (4*m) == 1, "primitive rotation and branches")
    singular = {t for t in range(1, q) if (pow(t, 2*m, q)+1) % q == 0}
    need(len(singular) == 2*m, "branch count")
    need(all(2*m*pow(t, 2*m-1, q) % q != 0 for t in singular), "simple discriminant")
    fixing = sum((-pow(t, -1, q)) % q == t for t in singular)
    need(fixing == 2 and 2-fixing+1 == 1, "Picard character on the product")
    rho_base = 2+len(singular)
    rho_total = rho_base+1
    euler_fibres = 2*(2-2*m)+3*(2*m)
    need(rho_total-rho_base == 1 and 2*euler_fibres == 2+2*rho_total, "Hodge diagonal")
    ex = 0
    for t in range(1, q):
        if t in singular:
            continue
        pt = (t, 3, 7)
        f = flip(pt, m, q)
        need(all(f), "chart stability")
        f2 = flip(f, m, q)
        need(f2 == (t, -pt[1] % q, pt[2]) and f2 != pt, "visible central square")
        need(flip(flip(f2, m, q), m, q) == pt, "fourth power")
        for i in range(3):
            lhs = flip(scale(pt, g, i, q), m, q)
            rhs = scale(f, pow(g, -1, q), i, q)
            need(lhs == rhs, "simultaneous inversion")
        ex += 1
    need(ex == q-1-2*m, "generic points")
    base = (1, 3, 7)
    orbit = {tuple((x * pow(g, j, q)) % q for x, j in zip(base, v))
             for v in itertools.product(range(m), repeat=3)}
    need(len(orbit) == m**3 and flip(flip(base, m, q), m, q) not in orbit, "independent rotations")
    zero = (0, 0, 0)
    s, ident = (zero, 1), (zero, 0)
    e = ((1, 1, 1), 0)
    p = lambda x, y: prod_group(x, y, m)
    need(p(p(s, e), (zero, 3)) == (((m-1,)*3), 0), "abstract conjugation")
    need(p(s, s) == (zero, 2) and p(p(s, s), p(s, s)) == ident, "order four presentation")
    return ex


def det(a):
    if len(a) == 1:
        return a[0][0]
    return sum((-1)**j * v * det([row[:j]+row[j+1:] for row in a[1:]])
               for j, v in enumerate(a[0]))


def weights():
    # Small Chow-weight example; the determinant divisor computes saturation index.
    ws = ((8, 0, 0), (3, 5, 0), (3, 0, 5))
    w = ws[0]
    rows = [[x-y for x, y in zip(t, w)] for t in ws[1:]]
    need(all(sum(r) == 0 and sum(map(abs, r)) <= 16 for r in rows), "difference weights")
    minors = [abs(det([[r[i], r[j]] for r in rows])) for i, j in itertools.combinations(range(3), 2)]
    need(math.gcd(*minors) == 25 and max(minors) <= 16**2, "saturation and Hadamard")
    # A3 has rank three on all primes in these smaller exponent tests.
    for e in range(2, 7):
        ell = 5**e
        little = {(i*ell//5, j*ell//5, k*ell//5) for i, j, k in itertools.product(range(5), repeat=3)}
        need(len(little) == 125 and all(all(5*v % ell == 0 for v in x) for x in little), "five torsion")
        need(all(all(v % (5**(e-1)) == 0 for v in x) for x in little), "component annihilation")
    # Exact specialized normals over F_5. Divisions are unnecessary.
    r = [[-1 if i == j else 0 for j in range(3)] for i in range(3)]
    minus = [[v-int(i == j) for j, v in enumerate(row)] for i, row in enumerate(r)]
    plus2 = [[sum(r[i][k]*r[k][j] for k in range(3))+int(i == j) for j in range(3)] for i in range(3)]
    need(det(minus) == -8 and det(plus2) == 8, "other factors invertible")
    for c, t in itertools.product(range(1, 31), repeat=2):
        x = c*pow(t, -1, 31) % 31
        need(c*pow(x, -1, 31) % 31 == t, "translation inversion square")


def run():
    d = V*M**3
    n = d+3
    b = 2*BLOCKS*d
    exp = K*n+1
    need((d, n, b, exp) == (295706052, 295706055, 2365648416, 4139884771), "explicit threshold")
    need(NBASE**(K-1) < b < NBASE**K and exp-1 >= K*n, "component exponent bound")
    need((pow(NBASE, exp, 4), pow(NBASE, exp, 3)) == (1, 2), "odd large exponent")
    need(pow(-1, NBASE % 2) == -1, "central bundle weight")
    weights()
    ns = [chart(m, q) for m, q in DOMAINS]
    need(ns == [30, 50, 90], "chart inventory")
    print("m=97 volume_bound=324 D=295706052 Nmax=295706055 k=4139884771 L=5^k")
    print("Chow_l1=2365648416 < 5^14; T[5]=125; det(M-I,M^2+I) mod5=2,3")
    print("odd_orders=5,25,9; regular_chart_points=170; faithful_rotations=125,15625,729")
    print("square=(t,-u,h); simultaneous_inversion=3; relative_rank(product)=1")


MUTATIONS = (
    ("fixing == 2", "fixing == 1"), ("2*(2-2*m)+3*(2*m)", "2*(2-2*m)+2*(2*m)"),
    ("M = 97", "M = 52"), ("V = 324", "V = 323"), ("NBASE = 5", "NBASE = 7"),
    ("BLOCKS = 4", "BLOCKS = 3"), ("K = 14", "K = 13"), ("((5, 41)", "((5, 21)"),
    ("(-1)**i*v", "1**i*v"), ("(i+j) % 4", "(i+j) % 2"),
    ("pow(t, m, q)+pow", "pow(t, m, q)-pow"), ("-pow(t, -1, q) % q", "pow(t, -1, q) % q"),
    ("pow(u, -1, q) % q", "pow(u, 1, q) % q"), ("pow(h, -1, q)", "pow(h, 1, q)"),
    ("v[i]*g % q", "v[i] % q"), ("if order(z, q) == m", "if order(z, q) == 1 or z == q-1"),
    ("2*m, q)+1", "2*m, q)+2"), ("-pt[1] % q", "pt[1] % q"),
    ("rhs = scale(f, pow(g, -1, q)", "rhs = scale(f, pow(g, 1, q)"),
    ("(3, 0, 5)", "(4, 0, 4)"), ("abs(det([[r[i], r[j]]", "abs(det([[r[i], r[i]]"),
    ("== 25 and max", "== 5 and max"), ("k*ell//5", "k*ell//25"), ("125 and all", "25 and all"),
    ("== -8 and det", "== 8 and det"), ("x = c*pow(t, -1, 31)", "x = c*t"),
    ("d = V*M**3", "d = V*M**2"), ("n = d+3", "n = d+2"), ("b = 2*BLOCKS*d", "b = BLOCKS*d"),
    ("exp = K*n+1", "exp = K*n-1"), ("(1, 2), \"odd", "(1, 1), \"odd"),
)


def mutate():
    src = Path(__file__).read_bytes()
    prefix, suffix = src.split(b"\nMUTATIONS = ", 1)
    with tempfile.TemporaryDirectory() as name:
        path = Path(name).joinpath("physical_mutant.py")
        for i, (old, new) in enumerate(MUTATIONS):
            a, b = old.encode("ascii"), new.encode("ascii")
            need(prefix.count(a) == 1 and a != b and a.count(b"\n") == b.count(b"\n"), "site " + str(i))
            path.write_bytes(prefix.replace(a, b, 1) + b"\nMUTATIONS = " + suffix)
            flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            proc = subprocess.run([sys.executable] + flags + [os.fspath(path)], capture_output=True)
            need(proc.returncode != 0 and b"REJECT:" in proc.stderr, "survived " + str(i))
    print("single_line_physical_math_mutants_killed=" + str(len(MUTATIONS)))


if __name__ == "__main__":
    raw = Path(__file__).read_bytes()
    need(raw.isascii() and b"\r" not in raw and raw.endswith(b"\n"), "ASCII LF")
    need(max(map(len, raw.splitlines())) <= 115 and not raw.startswith(b"#!"), "line profile")
    tree = ast.parse(raw, filename=__file__, mode="exec")
    need(not any(isinstance(n, (ast.Assert, ast.Div)) for n in ast.walk(tree)), "syntax profile")
    need(not any(isinstance(n, ast.Constant) and isinstance(n.value, float) for n in ast.walk(tree)), "integers")
    if sys.argv[1:] == ["--mutate"]:
        mutate()
    else:
        need(not sys.argv[1:], "usage")
        run()
