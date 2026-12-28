"""Finite exact checks for positive power-mixture recognition. Python 3.9+."""

import ast
import itertools
import math
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Mismatch(Exception):
    pass


def chk(ok, label):
    if not ok:
        raise Mismatch(label)


def frac(a, b):
    return Q(a) * Q(b) ** -1


def grid(n, m):
    return tuple(1 + Q(k, n * n) for k in range((m - 1) * n * n + 1))  # @grid


def down(x, n):
    return 1 + Q(((x - 1) * n * n).__floor__(), n * n)  # @down


def inflation(n):
    return (1 + Q(1, n * n)) ** (2 * n)  # @inflation


def basis(u, v, i, j):
    return u ** i * v ** j  # @basis


def mass(atoms, i, j):
    return sum(w * basis(u, v, i, j) for u, v, w in atoms)  # @mass


def rounded(atoms, n):
    return [(down(u, n), down(v, n), w * inflation(n)) for u, v, w in atoms]  # @rounded


def code_diff(a, b):
    i, j, k = a
    u, v, ell = b
    if k == ell:  # @tie
        return None
    return (Q(i - u, k - ell), Q(j - v, k - ell))  # @slope


def candidates(terms):
    res = set()
    for a, b in itertools.combinations(terms, 2):
        h = code_diff(a, b)
        if h is not None and min(h) >= 0:  # @orthant
            res.add(h)
    return res


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1]  # @dot


def face(supp, q):
    h = max(dot(a, q) for a in supp)  # @max
    return tuple(a for a in supp if dot(a, q) == h)  # @face


def weight(term, q, h):
    i, j, k = term
    return k * h - i * q[0] - j * q[1]  # @weight


def base_term(terms, q, h):
    w = max(weight(a, q, h) for a in terms)
    layer = [a for a in terms if weight(a, q, h) == w]
    return min(layer, key=lambda a: a[2])  # @minlayer


def algebraic_examples():
    for den in range(1, 6):
        for i in range(3):
            for j in range(4):
                # x^i y^j T^den = 1: single rational exposed gradient.
                t = [(i, j, den), (0, 0, 0)]
                g = (Q(i, den), Q(j, den))
                chk(candidates(t) == {g}, "algebraic slope")
                for q in [(2, 1), (1, 3)]:
                    h = dot(g, q)
                    chk(weight(t[0], q, h) == weight(t[1], q, h) == 0, "balance")
    chk(code_diff((1, 3, 1), (0, 4, 1)) is None, "parallel degree")
    chk(not candidates([(0, 2, 0), (2, 0, 1)]), "negative component")
    supp = [(2, 0), (0, 2), (0, 0)]
    for q, exp in [((1, 4), ((0, 2),)), ((3, 1), ((2, 0),)), ((1, 1), ((2, 0), (0, 2)))]:
        chk(face(supp, q) == exp, "exposed face")
    # x^2 y^2 T = x^2+y^2; interior chamber, then the competing-degree tie.
    terms = [(2, 2, 1), (2, 0, 0), (0, 2, 0)]
    chk(candidates(terms) == {(2, 0), (0, 2)}, "two atoms")
    chk(base_term(terms, (1, 3), 6) == (2, 0, 0), "lowest power at top weight")
    chk(dot((2, 4), (3, 5)) == 26, "dot product")


def moment_examples():
    atoms = [(Q(19, 12), Q(11, 7), Q(2, 7)), (Q(5, 3), Q(15, 8), Q(3, 11))]
    for n in range(1, 9):
        g = grid(n, 2)
        chk(len(g) == n * n + 1 and g[0] == 1 and g[-1] == 2, "grid endpoints")
        chk(all(b - a == Q(1, n * n) for a, b in zip(g, g[1:])), "grid mesh")
        e = inflation(n)
        chk(e == Q((n * n + 1) ** (2 * n), n ** (4 * n)), "inflation formula")
        for x in [Q(1), Q(2), Q(109, 85), Q(19, 12), Q(5, 3)]:
            a = down(x, n)
            chk(a in g and a <= x < a + Q(1, n * n), "round to grid")
        rr = rounded(atoms, n)
        chk(mass(rr, 0, 0) == e * Q(43, 77), "rounded total")
        for i, j in itertools.product(range(n + 1), repeat=2):
            true = sum(w * pow(u, i) * pow(v, j) for u, v, w in atoms)
            chk(true == mass(atoms, i, j), "moment summation")
            fit = mass(rr, i, j)
            chk(true <= fit <= e * true, "uniform rounding enclosure")
        for r, s in itertools.product(range(2), repeat=2):
            # Half-grid samples: square the nodes to keep every evaluation rational.
            aa = [(u * u, v * v, w) for u, v, w in atoms]
            lo = mass(aa, 1, 2)
            mid = mass(atoms, 2 + r, 4 + s)
            chk(lo <= mid <= 16 * lo, "cell enclosure")
    chk(grid(1, 4) == (1, 2, 3, 4), "support upper endpoint")
    # A nonnegative rectangle polynomial is a dual sign constraint.
    for u, v, w in atoms:
        left = mass([(u, v, w)], 1, 1) + w - w * u - w * v
        chk(left == w * (u - 1) * (v - 1) and left > 0, "mixed moment")
    # For data (1,4,4,1), D < 4 makes the dual moment upper bound 2D-8 negative.
    # Independently from this bound, exact feasibility at 4: weight 4 on (1,1).
    for d in [Q(1), Q(7, 2), Q(399, 100)]:
        chk(2 * d - 8 < 0, "dual mismatch")
    chk(all(q <= 4 <= 4 * q for q in [1, 4, 4, 1]), "dual sharpness")


def pivot_solve(mat):
    mat = [list(map(Q, r)) for r in mat]
    for k in range(3):
        pivot = next((a for a in range(k, 3) if mat[a][k]), None)
        if pivot is None:
            return None
        mat[pivot], mat[k] = mat[k], mat[pivot]
        inv = mat[k][k] ** -1  # @inverse
        mat[k] = [v * inv for v in mat[k]]
        for i in range(3):
            if i != k:
                t = mat[i][k]
                mat[i] = [x - t * y for x, y in zip(mat[i], mat[k])]  # @eliminate
    return [r[-1] for r in mat]  # @extract


def lpsmall(a, b, m):
    # Coordinates w_1,w_M,D, inequalities with right side in the final column.
    inequalities = [[1, 0, 0, 0], [0, 1, 0, 0], [1, 1, 0, a], [1, m, 0, b],
                    [-1, -1, a, 0], [-1, -m, b, 0]]
    vals = []
    for triple in itertools.combinations(inequalities, 3):
        sol = pivot_solve(triple)
        if sol is not None and all(sum(v * w for v, w in zip(r[:3], sol)) >= r[3] for r in inequalities):
            vals.append(sol[2])  # @vert
    return min(vals)  # @optimum


def lp_examples():
    for a, b, m in [(2, 14, 3), (8, 2, 4), (3, 7, 3), (2, 2, 2), (1, 2, 2)]:
        expect = max(Q(1), Q(a, b), Q(b, a * m))
        chk(lpsmall(a, b, m) == expect, "LP against ratio formula")


def valley(x, y):
    return frac((y - 2 * x) ** 2 + x ** 4, x ** 2 * y ** 2)  # @valley


def refsum(x, y):
    return x ** -2 + y ** -2  # @reference


def cayley_im(x, y):
    return 2 * x * y  # @imag


def qnorm(x, y):
    return x * x + y * y  # @norm


def poisson(x, y):
    return frac(cayley_im(x, y), qnorm(x, y) ** 2)  # @poisson


def density(x, y):
    return frac(4 * qnorm(x, y), cayley_im(x, y) ** 2)  # @density


def lap_num(x, y, m):
    q = qnorm(x, y)
    p = cayley_im(x, y)
    grad = 4 * x * y + 4 * y * x  # @cross
    sq = 4 * q  # @sqgrad
    lap = 4  # @lapq
    return -2 * m * q * grad + (m * (m + 1) * sq - m * q * lap) * p  # @lapnum


def cone_eig(j):
    return (2 * j) ** 2  # @eigen


def diffcoef(n, k):
    return (-1) ** k * math.comb(n, k)  # @diffcoef


def divided(n):
    # Pairing in the exact moment identity int_0^1 t^n (1-t)^n dt.
    return sum(Q(diffcoef(n, k), n + k + 1) for k in range(n + 1))  # @beta


def pde_examples():
    for k in range(1, 18):
        x, y = Q(1, 2 ** k), Q(2, 3 ** k)
        q = x ** 2 + y ** 2
        chk(density(x, y) == frac(1, x * x) + frac(1, y * y), "quarter-plane pullback")
        chk(poisson(x, y) == frac(2 * x * y, q * q), "Poisson coefficient")
        chk(lap_num(x, y, 2) == 0 and lap_num(x, y, 1) != 0, "harmonic rational")
        chk(cayley_im(x, y) > 0, "harmonic positivity")
        chk(k * k * 4 == cone_eig(k), "quadrant sine eigenvalue")
        chk(frac(valley(x, 2 * x), refsum(x, 2 * x)) == frac(x * x, 5), "off-ray valley")
        chk(frac(valley(x, x), refsum(x, x)) == frac(1 + x * x, 2), "central ray")
        chk(divided(k) == Q(math.factorial(k) ** 2, math.factorial(2 * k + 1)), "beta moment")


def dyadic_atoms(tails):
    vals = [tails[k] - tails[k + 1] for k in range(len(tails) - 1)]  # @taildiff
    return vals, tails[-1]  # @tailend


def line_atom(a, b, p, q, d):
    return a - p * d, b - q * d  # @lineatom


def shell_examples():
    for n in range(2, 15):
        tails = [Q(1, 3) + Q(1, (k + 1) ** 2) for k in range(n)]
        vals, top = dyadic_atoms(tails)
        chk(all(v > 0 for v in vals), "positive depth masses")
        for j, t in enumerate(tails):
            chk(top + sum(vals[j:]) == t, "telescoping tail")
            d = Q(1, 2 ** j)
            a, b = line_atom(3, 4, 2, 1, d)
            chk(a >= 0 and b >= 0 and dot((a, b), (3, 5)) == 29 - 11 * d, "depth push-forward")


def check_source(raw):
    chk(raw.isascii() and not raw.startswith(b"#!") and b"\r" not in raw, "ASCII source")
    chk(raw.endswith(b"\n") and max(map(len, raw.splitlines())) <= 115, "line width")
    for a in ast.walk(ast.parse(raw)):
        chk(not isinstance(a, (ast.Div, ast.Assert)), "syntax restrictions")
        chk(not (isinstance(a, ast.Constant) and type(a.value) is float), "no float")


EDITS = {
    "grid": ("+ 1)", ")"), "down": ("__floor__", "__ceil__"),
    "inflation": ("2 * n", "n"), "basis": ("v ** j", "v ** i"),
    "mass": ("w * basis", "basis"), "rounded": ("w * inflation(n)", "w"),
    "tie": ("k == ell", "k != ell"), "slope": ("j - v", "v - j"),
    "orthant": ("min(h)", "max(h)"), "dot": ("b[1]", "b[0]"),
    "max": ("max(", "min("), "face": ("== h", "!= h"),
    "weight": ("- j *", "+ j *"), "minlayer": ("min(", "max("),
    "inverse": ("** -1", "** 1"), "eliminate": ("x - t", "x + t"),
    "extract": ("r[-1]", "r[0]"), "vert": ("sol[2]", "sol[1]"),
    "optimum": ("min(", "max("), "valley": ("x ** 4", "x ** 3"),
    "reference": ("+ y", "+ 2 * y"), "imag": ("2 * x", "3 * x"),
    "norm": ("+ y * y", "+ 2 * y * y"), "poisson": ("** 2", "** 1"),
    "density": ("4 * qnorm", "2 * qnorm"), "cross": ("+ 4 *", "+ 3 *"),
    "sqgrad": ("4 * q", "2 * q"), "lapq": ("4", "2"),
    "lapnum": ("m + 1", "m - 1"), "eigen": ("2 * j", "3 * j"),
    "taildiff": (" - tails", " + tails"), "tailend": ("[-1]", "[0]"), "lineatom": ("a - p", "a + p"),
    "diffcoef": ("(-1) ** k", "1"), "beta": ("n + k + 1", "n + k + 2"),
}


def physical(src):
    base = src.read_text(encoding="ascii").splitlines(keepends=True)
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp, "changed.py")
        for name, (old, new) in EDITS.items():
            lines = base.copy()
            hits = [i for i, line in enumerate(lines) if line.rstrip().endswith("# @" + name)]
            chk(len(hits) == 1 and lines[hits[0]].count(old) == 1, "mutation target " + name)
            i = hits[0]
            lines[i] = lines[i].replace(old, new)
            path.write_bytes("".join(lines).encode("ascii"))
            for flags in [[], ["-O"]]:
                args = [sys.executable, "-B", "-S"] + flags + [str(path), "--child"]
                p = subprocess.run(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)
                chk(p.returncode == 1 and p.stdout.startswith(b"FAIL ") and not p.stderr, "survivor " + name)
    print("physical semantic mutations caught in ordinary and optimized subprocesses:", len(EDITS))


def main():
    src = Path(__file__)
    raw = src.read_bytes()
    if sys.argv[1:] != ["--child"]:
        check_source(raw)
    algebraic_examples()
    moment_examples()
    lp_examples()
    pde_examples()
    shell_examples()
    print("PASS exact slope, grid, primal/dual, shell, valley, harmonic, and moment checks")
    if sys.argv[1:] == ["--mutations"]:
        physical(src)
    elif sys.argv[1:] not in ([], ["--child"]):
        raise Mismatch("argument")


if __name__ == "__main__":
    try:
        main()
    except (Mismatch, ZeroDivisionError, ValueError, IndexError) as error:
        print("FAIL", type(error).__name__, str(error))
        sys.exit(1)
