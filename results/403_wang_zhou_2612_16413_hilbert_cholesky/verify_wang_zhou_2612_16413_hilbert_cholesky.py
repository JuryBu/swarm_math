"""Exact independent checks for odd tangent character pairings. Python 3.9 and later."""

import ast
import collections
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import comb, factorial as fac, prod


class Disagreement(Exception):
    pass


def eq(got, want, label):
    if got != want:
        raise Disagreement("{}: {} != {}".format(label, got, want))


@lru_cache(None)
def partitions(n, cap):
    if n == 0:
        return ((),)
    return tuple((k,) + tail for k in range(1, min(cap, n) + 1) for tail in partitions(n - k, k))


def boxes(shape):
    for row, width in enumerate(shape):
        for col in range(width):
            arm = width - col - 1
            leg = sum(w > col for w in shape[row + 1:])
            yield arm, leg


def roots(shape, x, y):
    for a, l in boxes(shape):
        yield (a + 1) * x - l * y
        yield (l + 1) * y - a * x


def degree(i):
    return 2 * i - 1


def triples(n):
    for na in range(n + 1):
        for nb in range(n - na + 1):
            nc = n - na - nb
            yield na, nb, nc


def loc_table(n, weights):
    # Sum over actual triples of monomial ideals, not a connected vertex.
    charts = [tuple(w - base for w in weights if w != base) for base in weights]
    data = []
    for x, y in charts:
        bysize = []
        for k in range(n + 1):
            level = []
            for part in partitions(k, k):
                rr = tuple(roots(part, x, y))
                euler = prod(rr)
                eq(len(rr), 2 * k, "rank")
                if not euler:
                    raise Disagreement("nongeneric torus specialization")
                moments = tuple(sum(v ** degree(i) for v in rr) for i in range(1, n + 1))
                level.append((euler, moments))
            bysize.append(level)
        data.append(bysize)
    vals = [Q(0) for _ in range((n + 1) // 2)]
    visits = 0
    for na, nb, nc in triples(n):
        for p, r, s in product(data[0][na], data[1][nb], data[2][nc]):
            visits += 1
            euler = p[0] * r[0] * s[0]
            for a in range(len(vals)):
                b = n - 1 - a
                f = p[1][a] + r[1][a] + s[1][a]
                g = p[1][b] + r[1][b] + s[1][b]
                vals[a] += Q(f * g, euler)
    return [v * Q(1, fac(degree(i)) * fac(degree(n + 1 - i))) for i, v in enumerate(vals, 1)], visits


def tri(i, j):
    return comb(degree(i), i - j) ** 2 if i >= j else 0


def beta(i, j):
    return Q(tri(i, j), fac(degree(i)))


def gram(i, k):
    return (-1) ** (i + k) * sum(degree(j) * beta(i, j) * beta(k, j) for j in range(1, min(i, k) + 1))


def bessel_coeff(i, j):
    # Coefficient of degree 2i-1 in I_0(2u) I_{2j-1}(2u).
    m = i - j
    return sum(Q(1, fac(a) ** 2 * fac(m - a) * fac(m - a + degree(j))) for a in range(m + 1))


def rayleigh_coeff(n):
    # Inverse of J_0(2 sqrt(x)), via its differential equation.
    p = [Q(0)]
    a = [Q(1)]
    for m in range(1, n + 1):
        p.append(Q(int(m == 1) + sum(p[k] * p[m - k] for k in range(1, m)), m))
        a.append(Q(sum(p[k] * a[m - k] for k in range(1, m + 1)), m))
    return a


def inverse(i, j, a):
    if i < j:
        return 0
    d = i - j
    s = sum(a[r] * Q(fac(i + j + r - 2), fac(d - r)) for r in range(d + 1))
    return (-1) ** d * Q(degree(i), fac(degree(j))) * s


def det(matrix):
    mat = [r[:] for r in matrix]
    out = Q(1)
    for i in range(len(mat)):
        piv = mat[i][i]
        if not piv:
            return Q(0)
        out *= piv
        for j in range(i + 1, len(mat)):
            f = mat[j][i] * Q(1, piv)
            for k in range(i + 1, len(mat)):
                mat[j][k] -= f * mat[i][k]
    return out


def matrix_tests(m):
    a = rayleigh_coeff(m)
    G = []
    D = Q(1)
    for i in range(1, m + 1):
        eq(sum(Q((-1) ** r, fac(r) ** 2) * a[i - r] for r in range(i + 1)), 0, "reciprocal")
        for j in range(1, i + 1):
            eq(bessel_coeff(i, j), beta(i, j), "Bessel column")
            u = inverse(i, j, a)
            kval = abs(u) * Q(fac(degree(j)), degree(i))
            eq(kval.denominator, 1, "row radical integral")
            eq(u.denominator, 1, "inverse integral")
            eq(u * (-1) ** (i - j) > 0, True, "inverse positive")
            eq(sum(tri(i, k) * inverse(k, j, a) for k in range(j, i + 1)), int(i == j), "TM")
            eq(sum(inverse(i, k, a) * tri(k, j) for k in range(j, i + 1)), int(i == j), "MT")
        G.append([gram(i, k) * Q(1, 2) for k in range(1, m + 1)])
        D *= Q(degree(i), 2 * fac(degree(i)) ** 2)
        eq(det([r[:i] for r in G]), D, "printed B determinant")
    eq(gram(1, 2), Q(-3, 2), "first mixed coefficient")
    eq(gram(2, 2), Q(7, 3), "second diagonal")


def convolve_at(a, b, n):
    return sum(a[k] * b[n - k] for k in range(n + 1))


def hook_series(i, k, n):
    # Direct Poissonized hook sums, no fermions or toric charts.
    one, two, joint = [], [], []
    for h in range(n + 1):
        x, y, xy = Q(0), Q(0), Q(0)
        for p in partitions(h, h):
            hooks = [a + l + 1 for a, l in boxes(p)]
            weight = Q(1, prod(hooks) ** 2)
            f = Q(sum(t ** (degree(i) - 1) for t in hooks), fac(degree(i) - 1))
            g = Q(sum(t ** (degree(k) - 1) for t in hooks), fac(degree(k) - 1))
            x += weight * f
            y += weight * g
            xy += weight * f * g
        one.append(x)
        two.append(y)
        joint.append(xy)
    vac = [Q((-1) ** j, fac(j)) for j in range(n + 1)]
    means = [[convolve_at(vac, arr, j) for j in range(n + 1)] for arr in [one, two]]
    return [convolve_at(vac, joint, j) - convolve_at(*means, j) for j in range(n + 1)]


def divide_series(num, den):
    eq(den[0], 1, "vertex unit")
    out = []
    for t, val in enumerate(num):
        out.append(val - sum(den[r] * out[t - r] for r in range(1, t + 1)))
    return out


def local_vertex(i, k, x, y):
    n = i + k - 1
    z, p, r, mix = [], [], [], []
    for h in range(n + 1):
        h0, h1, h2, h12 = Q(0), Q(0), Q(0), Q(0)
        for sh in partitions(h, h):
            vals = tuple(roots(sh, x, y))
            weight = Q(1, prod(vals))
            u = Q(sum(w ** degree(i) for w in vals), fac(degree(i)))
            v = Q(sum(w ** degree(k) for w in vals), fac(degree(k)))
            h0 += weight
            h1 += weight * u
            h2 += weight * v
            h12 += weight * u * v
        z.append(h0)
        p.append(h1)
        r.append(h2)
        mix.append(h12)
    return divide_series(mix, z)[n] - convolve_at(divide_series(p, z), divide_series(r, z), n)


def maya_test(max_n):
    for n in range(max_n + 1):
        for sh in partitions(n, n):
            obs = collections.Counter(a + l + 1 for a, l in boxes(sh))
            # Evaluate rational Maya character at T=4, using T^(1/2)=2.
            for root in [Q(2), Q(3)]:
                q = root ** 2
                zeta = root - Q(1, root)
                plus, minus = Q(1, zeta), -Q(1, zeta)
                for r, w in enumerate(sh):
                    plus += root ** (-2 * r - 1) * (q ** w - 1)
                    minus += root ** (2 * r + 1) * (q ** (-w) - 1)
                got = -plus * minus - Q(1, zeta ** 2)
                want = sum(cnt * (q ** h + q ** (-h)) for h, cnt in obs.items())
                eq(got, want, "Maya-hook")


def check(tiny):
    max_n = 5 if tiny else 12
    small = 4 if tiny else 9
    matrix_tests(6 if tiny else 14)
    maya_test(4 if tiny else 9)
    visits, pairs = 0, 0
    for n in range(1, max_n + 1):
        vals, hits = loc_table(n, (0, 1, 37))
        visits += hits
        pairs += len(vals)
        if n <= small:
            other, hits = loc_table(n, (3, 14, 419))
            eq(other, vals, "second torus")
            for i in range(1, len(vals) + 1):
                k = n + 1 - i
                if n <= 6:
                    for x, y in [(1, 19), (7, -23), (1, -1)]:
                        ref = gram(i, k) * Q((x + y) ** 2, x * y)
                        eq(local_vertex(i, k, x, y), ref, "local Laurent rigidity")
                coeff = hook_series(i, k, n + 1)
                eq((-1) ** (i + k) * coeff[n], gram(i, k), "connected hook coefficient")
                eq(coeff[n + 1], 0, "connected degree bound")
        for i, v in enumerate(vals, 1):
            eq(v, 9 * gram(i, n + 1 - i), "compact fixed points")
    return max_n, small, pairs, visits


# Physical source mutations: each replacement modifies the production formula in a fresh file.
MUTATIONS = (
    ("arm endpoint", "width - col - 1", "width - col"),
    ("leg excludes touching row", "sum(w > col", "sum(w > col + 1"),
    ("vertical tangent", "(l + 1) * y - a * x", "(l + 1) * y + a * x"),
    ("horizontal tangent", "(a + 1) * x - l * y", "(a + 1) * x + l * y"),
    ("omit a chart", "f = p[1][a] + r[1][a] + s[1][a]", "f = p[1][a] + r[1][a]"),
    ("mispaired diagonal", "b = n - 1 - a", "b = a"),
    ("forget Euler sign", "euler = p[0] * r[0] * s[0]", "euler = abs(p[0] * r[0] * s[0])"),
    ("extra factorial", "fac(degree(n + 1 - i))", "fac(degree(n + 1 - i) + 1)"),
    ("change surface number", "9 * gram(i, n + 1 - i)", "8 * gram(i, n + 1 - i)"),
    ("missing Gram sign", "(-1) ** (i + k) * sum(degree", "sum(degree"),
    ("mode multiplicity", "sum(degree(j) * beta", "sum(j * beta"),
    ("single binomial", "comb(degree(i), i - j) ** 2", "comb(degree(i), i - j)"),
    ("missing flat mode", "range(1, min(i, k) + 1)", "range(2, min(i, k) + 1)"),
    ("wrong moment parity", "return 2 * i - 1", "return 2 * i + 1"),
    ("wrong Bessel order", "fac(m - a + degree(j))", "fac(m - a + degree(j) + 1)"),
    ("wrong Bessel product", "fac(a) ** 2 * fac(m - a)", "fac(a) * fac(m - a)"),
    ("wrong Riccati sign", "int(m == 1) + sum", "int(m == 1) - sum"),
    ("missing reciprocal derivative", "p[k] * a[m - k]", "k * p[k] * a[m - k]"),
    ("wrong Neumann offset", "fac(i + j + r - 2)", "fac(i + j + r - 1)"),
    ("Neumann alternating sign", "(-1) ** d * Q(degree(i)", "Q(degree(i)"),
    ("omit reciprocal tail", "for r in range(d + 1)", "for r in range(max(1, d))"),
    ("wrong Cholesky scale", "G.append([gram(i, k) * Q(1, 2)", "G.append([gram(i, k) * Q(1)"),
    ("square diagonal lost", "2 * fac(degree(i)) ** 2", "2 * fac(degree(i))"),
    ("remove Poisson centering", "- convolve_at(*means, j)", "+ convolve_at(*means, j)"),
    ("wrong Poisson normalization", "Q((-1) ** j, fac(j))", "Q(1, fac(j))"),
    ("single hook product", "Q(1, prod(hooks) ** 2)", "Q(1, prod(hooks))"),
    ("wrong local differentiation", "fac(degree(i) - 1))", "fac(degree(i)))"),
    ("wrong hook exponent", "t ** (degree(k) - 1)", "t ** degree(k)"),
    ("missing sea subtraction", "-plus * minus - Q(1, zeta ** 2)", "-plus * minus"),
    ("affine disconnected term", "[n] - convolve_at(divide_series(p", "[n] + convolve_at(divide_series(p"),
    ("wrong local surface numerator", "(x + y) ** 2, x * y", "(x - y) ** 2, x * y"),
    ("unnormalized affine mixed", "divide_series(mix, z)[n]", "mix[n]"),
    ("wrong Maya hole", "q ** (-w) - 1", "q ** (-w) + 1"),
)


def mutants():
    source = pathlib.Path(__file__).read_text(encoding="ascii")
    core, tail = source.split("# Physical source mutations:", 1)
    with tempfile.TemporaryDirectory(prefix="odd-pairings-") as folder:
        path = pathlib.Path(folder).joinpath("variant.py")
        for label, old, new in MUTATIONS:
            eq(core.count(old), 1, "mutation site " + label)
            physical = core.replace(old, new) + "# Physical source mutations:" + tail
            path.write_bytes(physical.encode("ascii"))
            args = [sys.executable, "-B", "-S"]
            if sys.flags.optimize:
                args.append("-O")
            res = subprocess.run(args + [str(path), "--probe"], capture_output=True, check=False)
            if res.returncode != 3 or not res.stdout.startswith(b"REJECT: ") or res.stderr:
                raise Disagreement("surviving/invalid mutation {}: {} {}".format(label, res.stdout, res.stderr))
            print("KILL {:02d} {} :: {}".format(MUTATIONS.index((label, old, new)) + 1, label,
                                                 res.stdout.decode("utf-8").strip().split(":")[1].strip()))


def style():
    source = pathlib.Path(__file__).read_bytes()
    s = source.decode("ascii")
    eq(b"\r" in source, False, "LF")
    eq(max(map(len, s.splitlines())) <= 115, True, "width")
    eq(s.startswith("#!"), False, "header")
    eq(("bit_" + "count") in s, False, "portable integer API")
    for node in ast.walk(ast.parse(s)):
        eq(isinstance(node, (ast.Div, ast.Assert)), False, "arithmetic/verification syntax")
        if isinstance(node, ast.Constant):
            eq(type(node.value).__name__ in ("flo" + "at", "com" + "plex"), False, "exact constants")


def main():
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8", newline="\n")
    if sys.argv[1:] == ["--probe"]:
        try:
            check(True)
        except Disagreement as exc:
            print("REJECT: " + str(exc))
            return 3
    elif not sys.argv[1:]:
        style()
        n, s, p, v = check(False)
        print("P2: n=1..{}, {} pairs, {} fixed triples; second torus and Poisson through {}".format(n, p, v, s))
        print("Affine connected vertex at three slopes through n=6")
        print("Maya-hook n<=9; Bessel columns, two-sided inverse and B determinants m<=14")
        mutants()
        print("PASS: {}/{} physical mathematical mutations".format(len(MUTATIONS), len(MUTATIONS)))
    else:
        raise ValueError("unexpected arguments")
    return 0


if __name__ == "__main__":
    sys.exit(main())
