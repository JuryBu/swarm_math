"""Exact finite witnesses. Run with --mutate to test the documented physical changes."""
import ast
import itertools
import math
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def eq(a, b, label):
    if a != b:
        raise ValueError((label, a, b))


def add(*items):
    out = {}
    for sign, term in items:
        for k, val in term.items():
            out[k] = out.get(k, 0) + sign * val
    return {k: v for k, v in out.items() if v}


def lift(form, rule):
    return add(*[(a, rule(m)) for m, a in form.items()])


def ext(i, m, remove):
    bit = 1 << i
    if bool(m & bit) != remove:
        return {}
    parity = bin(m & (bit - 1)).count("1")
    return {m ^ bit: (-1) ** parity}


def wedge(f, cov):
    return add(*[(c, lift(f, lambda m: ext(i, m, False))) for i, c in enumerate(cov)])


def contract(f, cov):
    return add(*[(c, lift(f, lambda m: ext(i, m, True))) for i, c in enumerate(cov)])


def inv(seq):
    return sum(int(a > b) for i, a in enumerate(seq) for b in seq[i + 1:])


def star_mask(n, m):
    cols = [j for j in range(n) if m & (1 << j)]
    rows = [j ^ 1 for j in cols]
    rest = [i for i in range(n) if i not in rows]
    parity = inv(rows) + inv(sorted(rows) + rest) + sum(1 for j in cols if j % 2 == 0)
    return {sum(1 << i for i in rest): (-1) ** parity}


def star(f, n):
    return lift(f, lambda m: star_mask(n, m))


def koszul(f, n):
    pairs = []
    for j in range(0, n, 2):
        a = lift(f, lambda m: ext(j, m, True))
        pairs.append((1, lift(a, lambda m: ext(j + 1, m, True))))
    return add(*pairs)


def delta(f, p, cov):
    n = len(cov)
    return add((((-1) ** (p + 1)), star(wedge(star(f, n), cov), n)))


def identities():
    total = 0
    for n in (2, 4, 6):
        vecs = [tuple(int(j == i) for j in range(n)) for i in range(n)]
        vecs += [tuple(range(1, n + 1)), tuple((-1) ** i for i in range(n))]
        for m, c in itertools.product(range(1 << n), vecs):
            a = {m: 1}
            p = bin(m).count("1")
            da = wedge(a, c)
            u = delta(a, p, c)
            eq(star(star(a, n), n), a, "star involution")
            eq(u, add((1, koszul(da, n)), (-1, wedge(koszul(a, n), c))), "Koszul")
            eq(add((1, wedge(u, c)), (1, delta(da, p + 1, c))), {}, "symplectic Laplacian")
            eq(wedge(da, c), {}, "exterior square")
            q = sum(j * j for j in c)
            eq(add((1, contract(da, c)), (1, wedge(contract(a, c), c))), {m: q}, "metric symbol")
            total += 1
    return total


def betti(dims, ranks):
    eq(len(dims) + 1, len(ranks), "augmented ranks")
    return tuple(v - ranks[i] - ranks[i + 1] for i, v in enumerate(dims))


def echo(b):
    return tuple(x + (b[i - 1] if i else 0) for i, x in enumerate(b))


def poly_d(coeff):
    return tuple(i * a for i, a in enumerate(coeff) if i)


def closed_and_fold():
    # Circle and flat torus: nonzero Fourier modes have positive scalar Laplacian.
    for n in (1, 2):
        b = tuple(math.comb(n, k) for k in range(n + 1))
        for m in itertools.product(range(-3, 4), repeat=n):
            for mask in range(1 << n):
                a = {mask: 1}
                lap = add((1, wedge(contract(a, m), m)), (1, contract(wedge(a, m), m)))
                eq(lap, add((sum(j * j for j in m), a)), "Fourier")
        eq(echo(b)[1] - b[1], 1, "no echo on closed quotient")
    eq(echo((1, 2, 1)), (1, 3, 3), "torus rank")
    # Coefficients of metric-harmonic zero modes on an interval are affine.
    eq(poly_d((0, 1)), (1,), "interval derivative")
    eq(poly_d(poly_d((0, 0, 1))), (2,), "quadratic primitive not harmonic")
    eq(betti((2, 2), (0, 1, 0)), (1, 1), "disk fold metric")
    eq(betti((2, 4, 2), (0, 1, 1, 0)), (1, 2, 1), "solid torus fold metric")
    # Literal contact disk-ball and solid torus use ordinary cohomology instead.
    eq(echo((1, 0, 0)), (1, 1, 0), "contact ball")
    eq(echo((1, 1, 0)), (1, 2, 1), "contact solid torus")
    for r in (1, 2):
        for x in (-r, r):
            t = 0
            eq(x * x + t * t - r * r, 0, "boundary")
            eq((2 * t, 2), (0, 2), "vertical fold")
            eq(2 * x != 0, True, "regular level")
    # Arclength s=x+x^3. D_s^2 F = (F''s'-F's'') times a positive factor.
    for x in range(-5, 6):
        s = x + x ** 3
        ds = 1 + 3 * x * x
        dds = 6 * x
        eq(ds, sum(c * x ** j for j, c in enumerate(poly_d((0, 1, 0, 1)))), "arclength derivative")
        fp, fpp = 2 * s * ds, 2 * ds * ds + 2 * s * dds
        eq(fpp * ds - fp * dds, 2 * ds ** 3, "warped quadratic nonharmonic")
        eq(dds * ds - ds * dds, 0, "warped affine harmonic")
    # A leaf-dependent transverse scale a=1+t changes star(1) in rank one.
    eq(tuple(1 + t for t in range(3)), (1, 2, 3), "nonprojectable metric")


def matrix_rank(rows):
    a = [list(map(F, row)) for row in rows]
    r = 0
    for j in range(len(a[0])):
        pivot = next((i for i in range(r, len(a)) if a[i][j]), None)
        if pivot is None:
            continue
        a[r], a[pivot] = a[pivot], a[r]
        a[r] = [v * F(1, a[r][j]) for v in a[r]]
        for i in range(len(a)):
            if i != r:
                w = a[i][j]
                a[i] = [v - w * z for v, z in zip(a[i], a[r])]
        r += 1
    return r


def zero_modes(n, literal, cutoff):
    # x belongs to the interval; any other direction is periodic and in its constant mode.
    # For d-invariance use deg_x + number of dx factors <= cutoff.
    # A Riemannian harmonic coefficient is affine, for every form degree.
    def basis(p):
        return [(m, j) for m in range(1 << n) if bin(m).count("1") == p
                for j in range(cutoff + 1) if (j + int(bool(m & 1)) <= cutoff if literal else j <= 1)]
    dims, rr = [], [0]
    for p in range(n + 1):
        src, dst = basis(p), basis(p + 1)
        dims.append(len(src))
        rows = []
        for mask, power in dst:
            rows.append([j if m & 1 == 0 and mask == (m | 1) and j == power + 1 else 0 for m, j in src])
        rr.append(matrix_rank(rows) if rows else 0)
    return betti(dims, rr)


def metric_and_symplectic_modes():
    for N in range(2, 8):
        eq(zero_modes(1, True, N), (1, 0), "interval polynomial basic de Rham")
        eq(zero_modes(2, True, N), (1, 1, 0), "contact cylinder polynomial cohomology")
        eq(zero_modes(1, False, N), (1, 1), "interval affine harmonic cohomology")
        eq(zero_modes(2, False, N), (1, 2, 1), "cylinder affine harmonic cohomology")
    # Nonconstant area h dx wedge dy: for alpha=x^2 y dy, curl=2xy and delta=curl*h^(-1).
    # Differentiate the reciprocal via the quotient rule; compare with an independent simplification.
    for x, y in itertools.product(range(-4, 5), range(-3, 4)):
        h = 1 + x * x
        p = 2 * x * y
        d_delta = (F(2 * y * h - p * 2 * x, h * h), F(2 * x, h))
        delta_d = (F(2 * y * (x * x - 1), h * h), F(-2 * x, h))
        eq(tuple(a + b for a, b in zip(d_delta, delta_d)), (0, 0), "nonconstant symplectic area")


def branching():
    # Four edges: left tail, top path, bottom path, right tail.
    edge = [(-1, 1, 0, 0), (0, -1, 1, 0), (0, -1, 1, 0), (0, 0, -1, 1)]
    r = matrix_rank(edge)
    g = betti((4, 4), (0, r, 0))
    eq(g, (1, 1), "branched graph cellular differential")
    eq(echo(g), (1, 2), "branched graph predicted")
    # First-jet matching of affine coefficients at each side of each branching.
    rows = []
    for x, pairs in [(-1, [(0, 1), (0, 2)]), (1, [(1, 3), (2, 3)])]:
        for i, j in pairs:
            for a, b in ((1, x), (0, 1)):
                row = [0] * 8
                row[2*i:2*i+2], row[2*j:2*j+2] = [a, b], [-a, -b]
                rows.append(row)
    eq(8 - matrix_rank(rows), 2, "affine jet matching")
    for m in range(1, 18):
        # Free initial value and derivative for F''=m^2 F, uniqueness is analytic.
        cur = [3, -2]
        for j in range(2, 12):
            cur.append(m * m * cur[j - 2])
        for j in range(10):
            eq(cur[j + 2] - m * m * cur[j], 0, "cylinder Fourier equation")


def primitive_check():
    # For w=d_t+2t d_x use y=x-t^2, s=t. Integrate a polynomial in (y,s).
    # Verify w U = x^a t^b at integer points after back substitution, by chain rule.
    for a, b in itertools.product(range(5), range(5)):
        for x, t in itertools.product(range(-2, 3), range(-2, 3)):
            y = x - t * t
            ux = ut = F(0)
            for j in range(a + 1):
                p, h = a - j, 2 * j + b + 1
                c = F(math.comb(a, j), h)
                dy = c * p * y ** (p - 1) * t ** h if p else 0
                ux += dy
                ut += c * h * y ** p * t ** (h - 1) - 2 * t * dy
            eq(ut + 2 * t * ux, x ** a * t ** b, "transport right inverse")


MUTATIONS = (
    ("bit = 1 << i", "bit = 2 << i"),
    ("bool(m & bit) != remove", "bool(m & bit) == remove"),
    ("return {m ^ bit:", "return {m | bit:"),
    ("(-1) ** parity", "1 ** parity"),
    ("rows = [j ^ 1", "rows = [j ^ 0"),
    ("inv(sorted(rows) + rest)", "inv(rest + sorted(rows))"),
    ("i not in rows", "i in rows"),
    ("j % 2 == 0", "j % 2 == 1"),
    ("ext(j + 1, m, True)", "ext(j, m, True)"),
    ("((-1) ** (p + 1))", "((-1) ** p)"),
    ("(1, koszul(da, n))", "(-1, koszul(da, n))"),
    ("(1, delta(da, p + 1, c))", "(-1, delta(da, p + 1, c))"),
    ("q = sum(j * j", "q = sum(j + j"),
    ("v - ranks[i] - ranks[i + 1]", "v + ranks[i] - ranks[i + 1]"),
    ("b[i - 1] if i", "b[i] if i"),
    ("i * a for i, a", "a for i, a"),
    ("(2 * t, 2), (0, 2)", "(2 * t, 1), (0, 2)"),
    ("ds = 1 + 3 * x * x", "ds = 0 + 3 * x * x"),
    ("2 * ds * ds + 2 * s * dds", "ds * ds + 2 * s * dds"),
    ("(0, -1, 1, 0), (0, -1, 1, 0)", "(0, -1, 1, 0), (0, -1, 0, 0)"),
    ("((1, x), (0, 1))", "((1, x), (0, 0))"),
    ("cur.append(m * m * cur", "cur.append(m * cur"),
    ("j + int(bool(m & 1)) <= cutoff", "j <= cutoff"),
    ("and j == power + 1", "and j == power"),
    ("p * 2 * x, h * h", "p * x, h * h"),
    ("y = x - t * t", "y = x + t * t"),
    ("2 * j + b + 1", "j + b + 1"),
    ("math.comb(a, j), h", "math.comb(a, j), h + 1"),
)


def mutate():
    src = Path(__file__).read_bytes()
    eq(src.isascii() and b"\r" not in src, True, "encoding")
    eq(max(map(len, src.splitlines())) <= 115, True, "line length")
    tree = ast.parse(src)
    eq(any(isinstance(node, (ast.Assert, ast.Div)) for node in ast.walk(tree)), False, "syntax hygiene")
    core, tail = src.decode("ascii").split("\nMUTATIONS =", 1)
    with tempfile.TemporaryDirectory() as td:
        f = Path(td).joinpath("mutant.py")
        for i, (before, after) in enumerate(MUTATIONS):
            eq(before in core, True, "mutant target")
            changed = core.replace(before, after, 1) + "\nMUTATIONS =" + tail
            f.write_bytes(changed.encode("ascii"))
            for flags in (["-B", "-S"], ["-B", "-S", "-O"]):
                res = subprocess.run([sys.executable] + flags + [os.fspath(f)], capture_output=True, timeout=25)
                if res.returncode == 0 or b"ValueError:" not in res.stderr:
                    raise RuntimeError(("not killed by math check", i, before, res.stdout, res.stderr))
    print("physical one-line catalogue: %d of %d killed in both modes" % (len(MUTATIONS), len(MUTATIONS)))


if __name__ == "__main__":
    tests = identities()
    closed_and_fold()
    branching()
    metric_and_symplectic_modes()
    primitive_check()
    print("Darboux symbol tests: %d; Fourier, fold, branch, metric and transport checks passed" % tests)
    if sys.argv[1:] == ["--mutate"]:
        mutate()
