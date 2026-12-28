"""Exact finite tests for a numerical-index referee report. No author code."""
import ast
from fractions import Fraction as Q
from itertools import product
from math import gcd
from pathlib import Path
import os
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Disagreement(Exception):
    pass


def need(ok, name):
    if not ok:
        raise Disagreement(name)


def quotient(x, y):
    return Q(x) * Q(1, y)


def peak(m, n, u):
    return u ** (m - n) * (1 - u) ** n


def critical(m, n):
    return Q(m - n, m)


def lower_power(m, n):
    return Q(1, 2 ** (2 * (m - n)))


def factor(u):
    return (4 * u - 1) ** 2 * (16 * (1 - u) ** 2 + 8 * (1 - u) + 3)


def calculus():
    count = 0
    for m in range(2, 12):
        for n in range(1, m):
            if gcd(m, n) != 1:
                continue
            a = critical(m, n)
            need(0 < a < 1 and (m - n) * (1 - a) == n * a, "stationarity")
            need(peak(m, n, a) == Q((m - n) ** (m - n) * n ** n, m ** m), "shift maximum")
            for i in range(41):
                u = Q(i, 40)
                need(peak(m, n, u) <= peak(m, n, a), "global maximum")
                need((m - n - m * u) * (a - u) >= 0, "derivative sign")
                count += 1
            for s, t in product(range(7), repeat=2):
                one = s ** n + t ** n
                hp = (s ** m + t ** m) ** n
                need(one ** m <= hp * 2 ** (m - n), "Holder")
                need(one ** m >= hp, "lower Holder")
                if s == t and s != 0:
                    need(lower_power(m, n) * one ** (2 * m) == hp ** 2, "sharp twice")
    for m, n, v, lo in ((4, 3, Q(27, 256), Q(1, 4)), (3, 2, Q(4, 27), Q(1, 4)),
                        (5, 4, Q(256, 3125), Q(1, 4)), (2, 1, Q(1, 4), Q(1, 4))):
        need(peak(m, n, critical(m, n)) == v and lower_power(m, n) == lo, "control values")
    for i in range(-5, 55):
        u = Q(i, 48)
        need(27 - 256 * u * (1 - u) ** 3 == factor(u), "quartic identity")
    for s, t in product(range(-7, 8), repeat=2):
        rotated = (-t, s)
        need(s * rotated[0] + t * rotated[1] == 0, "real skew radius")
        need(sum(i * i for i in rotated) == s * s + t * t, "real skew norm")
    return count


# A Laurent monomial represents c*z^a*w^b for arbitrary independent unit phases.
def mul(x, y):
    return (x[0] * y[0], x[1] + y[1], x[2] + y[2])


def adj(x):
    return (x[0], -x[1], -x[2])


def monomials():
    count = 0
    for m, n in ((4, 3), (2, 1), (3, 2), (5, 4)):
        for s, t in product(range(6), repeat=2):
            if not s + t:
                continue
            x = (s ** n, 1, 0)
            y = (t ** n, 0, 1)
            g = adj((s ** (m - n), 1, 0))
            d = adj((t ** (m - n), 0, 1))
            a, b = mul(g, x), mul(d, y)
            size = s ** m + t ** m
            need(a[1:] == b[1:] == (0, 0) and a[0] + b[0] == size, "support pairing")
            need(g[0] ** m == (s ** m) ** (m - n), "dual exponent")
            need(d[0] ** m == (t ** m) ** (m - n), "second dual exponent")
            z = mul(g, y)
            need(z[1:] == (-1, 1), "shift phase")
            need(mul(z, adj(z)) == (z[0] ** 2, 0, 0), "absolute square")
            u = Q(s ** m, size)
            need(Q(z[0], size) ** m == peak(m, n, u), "normalized support")
            count += 1
    return count


def raw(x):
    return sum(max(abs(a), abs(b)) for a, b in x)


def defect(x):
    return max(min(abs(a), abs(b)) for a, b in x)


def norm(x):
    return raw(x) + defect(x)


def block_face(x, j):
    return raw(x) + min(abs(x[j][0]), abs(x[j][1]))


def gain(x):
    return sum(a + b for a, b in x[:-1])


def transfer(x):
    g = gain(x)
    return [(0, 0)] * (len(x) - 1) + [(g, g)]


def faces(x):
    # Positive x, positive T: inactive signs can be made positive. A facet
    # has both signs in its special block, one maximal coordinate elsewhere.
    for j in range(len(x)):
        if block_face(x, j) == norm(x):
            yield j


def support(x, y, j):
    value = 0
    for i, ((a, b), (c, d)) in enumerate(zip(x, y)):
        if i == j:
            value += c + d
        elif a > b:
            value += c
        elif b > a:
            value += d
        else:
            value += max(c, d)
    return value


def transfer_test(k):
    # Layer cake: all positive indicators normalized by N are enough;
    # each active supporting facet norms every nonzero layer separately.
    op, rad = Q(0), Q(0)
    for x in product(((0, 0), (1, 0), (0, 1), (1, 1)), repeat=k):
        nx = norm(x)
        if not nx:
            continue
        y = transfer(x)
        need(transfer(y) == [(0, 0)] * k, "non-diagonal nilpotent")
        op = max(op, Q(norm(y), nx))
        active = list(faces(x))
        need(bool(active), "nonempty norming face")
        support_value = max(support(x, y, j) for j in active)
        rad = max(rad, Q(support_value, nx))
    need(op == Q(4 * (k - 1), k), "exact transfer norm")
    need(rad == Q(4 * (k - 1), k + 1), "exact transfer radius")
    need(quotient(rad, op) == Q(k, k + 1) and 4 * rad >= op, "ratio and atom bound")
    return (k, op, rad)


def mixed():
    # Use the three-block transfer as S. Scalar first component in R oplus_1 W.
    # Enumerate all active facets of W at positive indicator vectors; for the
    # transfer the signs on other vectors cannot increase the radius.
    best = Q(0)
    strict = 0
    for x in product(((0, 0), (1, 0), (0, 1), (1, 1)), repeat=3):
        n = norm(x)
        if not n:
            continue
        y = transfer(x)
        for j in faces(x):
            v = support(x, y, j)
            need(support(x, x, j) == n, "state of W")
            for a in range(5):
                for b in range(1, 5):
                    mass = a + b * n
                    val = Q(b * v, mass)
                    need(Q(a + b * support(x, x, j), mass) == 1, "mixed state pairing")
                    need(val <= Q(b * n, mass) * 2, "zero extension bound")
                    if a and v:
                        need(val < Q(v, n), "nontrivial mixing")
                        strict += 1
                    best = max(best, val)
    need(best == 2 and strict > 0, "zero extension radius")
    return strict


def transfer_columns():
    # Signed, coupled matrices, not just diagonal and positive examples.
    for k in range(3, 7):
        for seed in range(5):
            size = 2 * k
            cols = []
            for c in range(size):
                vals = [((r + 1) * (c + 2) + 3 * seed + r * r) % 9 - 4 for r in range(size)]
                cols.append(list(zip(vals[::2], vals[1::2])))
            witnesses = [block_face(col, j // 2) for j, col in enumerate(cols)]
            for j, col in enumerate(cols):
                need(witnesses[j] >= raw(col), "column state")
                need(norm(col) <= 2 * raw(col), "output distortion")
            for shift in range(9):
                x = [(i * i + 3 * i + shift) % 7 - 3 for i in range(size)]
                y = [(sum(x[c] * cols[c][j][0] for c in range(size)),
                      sum(x[c] * cols[c][j][1] for c in range(size))) for j in range(k)]
                blocks = list(zip(x[::2], x[1::2]))
                need(sum(map(abs, x)) <= 2 * raw(blocks), "input distortion")
                need(norm(y) <= 4 * max(witnesses) * norm(blocks), "coupled signed matrix")
    return 20


def gauge_grid():
    count = 0
    D = 16
    for dual, m, n in ((2, 2, 1), (4, 4, 3)):
        dualgrid = [(a, b) for a, b in product(range(D + 1), repeat=2) if a ** dual + b ** dual <= D ** dual]
        for s, t in product(range(6), repeat=2):
            a, b = s ** n, t ** n
            hp = (s ** m + t ** m) ** n
            h = Q(max(a * u + b * v for u, v in dualgrid), D)
            need(h ** m <= hp <= (h + Q(a + b, D)) ** m, "rational rounding enclosure")
            if not a * b:
                need(h == a + b, "axis calibration")
            for k in range(1, 20):
                atom = Q(a + b, k)
                diffuse = quotient(h, k)
                penalized = atom + (k - 1) * diffuse
                need(penalized - h == quotient(a + b - h, k), "equal-mass defect")
                need(k * diffuse == h, "diffuse raw mass")
                count += 1
    return count


def atom_phases():
    # Gaussian rational arithmetic. All amplitudes and support phases are exact.
    units = [(Q(1), Q(0)), (Q(-1), Q(0)), (Q(0), Q(1)), (Q(0), Q(-1)),
             (Q(3, 5), Q(4, 5)), (Q(-5, 13), Q(12, 13))]
    def cm(x, y):
        return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])
    def conj(z):
        return (z[0], -z[1])
    def scale(t, z):
        return (t * z[0], t * z[1])
    count = 0
    for k in range(3, 7):
        for j in range(k):
            for s in (0, 1):
                for seed in range(9):
                    mags = [[(r * 5 + c + seed) % 4 for c in range(2)] for r in range(k)]
                    ph = [[units[(r + 3 * c + seed) % len(units)] for c in range(2)] for r in range(k)]
                    target = ph[j][s] if mags[j][s] else units[0]
                    terms = []
                    for i, block in enumerate(mags):
                        supp = (0, 1) if i == j else (block.index(max(block)),)
                        for c in supp:
                            f = cm(target, conj(ph[i][c]))
                            if (i, c) == (j, s):
                                f = units[0]
                            need(cm(f, conj(f)) == units[0], "Hahn-Banach phase magnitude")
                            terms.append(cm(f, scale(block[c], ph[i][c])))
                    aligned = tuple(map(sum, zip(*terms)))
                    need(aligned == scale(block_face(mags, j), target), "fixed scalar coefficient alignment")
                    count += 1
    return count


def style(data):
    data.decode("ascii")
    need(b"\r" not in data and data.endswith(b"\n") and not data.startswith(b"#!"), "format")
    need(all(len(s) <= 115 for s in data.splitlines()), "width")
    tree = ast.parse(data)
    forbidden = {"As" + "sert", "D" + "iv"}
    for node in ast.walk(tree):
        need(type(node).__name__ not in forbidden, "syntax subset")
        if isinstance(node, ast.Constant):
            need(type(node.value).__name__ != "fl" + "oat", "exact constants")
        if isinstance(node, ast.Attribute):
            need(node.attr not in {"bit_" + "count", "write_" + "text"}, "portable methods")


CHECKS = {"calculus": calculus, "monomials": monomials, "blocks": lambda: [transfer_test(k) for k in range(3, 7)],
          "mixed": mixed, "columns": transfer_columns, "grid": gauge_grid, "phases": atom_phases}


# Every edit changes an executed mathematical expression on a single physical line.
EDITS = [
    ("calculus", "u ** (m - n)", "u ** (m - n + 1)"),
    ("calculus", "(1 - u) ** n", "(1 + u) ** n"),
    ("calculus", "Q(m - n, m)", "Q(n, m)"),
    ("calculus", "2 ** (2 * (m - n))", "2 ** (m - n)"),
    ("calculus", "4 * u - 1", "4 * u + 1"),
    ("calculus", "16 * (1 - u)", "15 * (1 - u)"),
    ("calculus", "8 * (1 - u) + 3", "8 * (1 - u) + 2"),
    ("calculus", "s ** n + t ** n", "s ** n + t ** n + 1"),
    ("calculus", "hp = (s ** m + t ** m) ** n", "hp = (s ** m + t ** m) ** (n + 1)"),
    ("calculus", "rotated = (-t, s)", "rotated = (t, s)"),
    ("monomials", "x[0] * y[0], x[1]", "x[0] + y[0], x[1]"),
    ("monomials", "x[1] + y[1], x[2]", "x[1] - y[1], x[2]"),
    ("monomials", "x[2] + y[2])", "x[2] - y[2])"),
    ("monomials", "x[0], -x[1], -x[2]", "x[0], x[1], -x[2]"),
    ("monomials", "x[0], -x[1], -x[2]", "x[0], -x[1], x[2]"),
    ("monomials", "x = (s ** n, 1, 0)", "x = (s ** n, 0, 1)"),
    ("monomials", "y = (t ** n, 0, 1)", "y = (t ** m, 0, 1)"),
    ("monomials", "g = adj((s ** (m - n)", "g = adj((s ** n"),
    ("monomials", "d = adj((t ** (m - n)", "d = adj((t ** n"),
    ("monomials", "size = s ** m + t ** m", "size = s ** m + t ** n"),
    ("monomials", "z = mul(g, y)", "z = mul(d, x)"),
    ("blocks", "sum(max(abs(a), abs(b))", "sum(min(abs(a), abs(b))"),
    ("blocks", "return max(min(abs(a), abs(b))", "return max(max(abs(a), abs(b))"),
    ("blocks", "return raw(x) + defect(x)", "return raw(x) + 2 * defect(x)"),
    ("blocks", "sum(a + b for a, b in x[:-1])", "sum(a + b for a, b in x)"),
    ("blocks", "+ [(g, g)]", "+ [(g, 0)]"),
    ("mixed", "value += c + d", "value += c"),
    ("mixed", "value += max(c, d)", "value += 2 * max(c, d)"),
    ("mixed", "mass = a + b * n", "mass = a + 2 * b * n"),
    ("mixed", "val = Q(b * v, mass)", "val = Q((a + b) * v, mass)"),
    ("grid", "if a ** dual + b ** dual <= D ** dual", "if a ** dual + b ** dual <= 2 * D ** dual"),
    ("grid", "atom = Q(a + b, k)", "atom = Q(a + b, k + 1)"),
    ("grid", "diffuse = quotient(h, k)", "diffuse = quotient(h, k + 1)"),
    ("grid", "atom + (k - 1) * diffuse", "atom + k * diffuse"),
    ("phases", "x[0] * y[0] - x[1] * y[1]", "x[0] * y[0] + x[1] * y[1]"),
    ("phases", "x[0] * y[1] + x[1] * y[0]", "x[0] * y[1] - x[1] * y[0]"),
    ("phases", "return (z[0], -z[1])", "return (z[0], z[1])"),
    ("phases", "cm(target, conj(ph[i][c]))", "cm(target, ph[i][c])"),
    ("phases", "if i == j else (block.index(max(block)),)", "if i == j else (block.index(min(block)),)"),
    ("columns", "raw(x) + min(abs(x[j][0]), abs(x[j][1]))", "raw(x) - min(abs(x[j][0]), abs(x[j][1]))"),
]


def mutations(src):
    pre, sep, tail = src.partition("\nEDITS = [")
    need(bool(sep), "edit table boundary")
    with tempfile.TemporaryDirectory() as td:
        for i, (section, old, new) in enumerate(EDITS):
            lines = pre.splitlines(True)
            hits = [j for j, line in enumerate(lines) if old in line]
            # Some expressions recur elsewhere. The first occurrence is the implementation above its tests.
            need(bool(hits), "missing edit target " + str(i))
            j = hits[0]
            lines[j] = lines[j].replace(old, new, 1)
            altered = "".join(lines) + sep + tail
            need(sum(a != b for a, b in zip(src.splitlines(), altered.splitlines())) == 1, "physical delta")
            compile(altered, "altered", "exec")
            path = Path(td, "change_" + str(i) + ".py")
            path.write_bytes(altered.encode("ascii"))
            cmd = [sys.executable, "-B", "-S"]
            if sys.flags.optimize:
                cmd.append("-O")
            proc = subprocess.run(cmd + [os.fspath(path), "--probe", section], capture_output=True, timeout=60)
            if proc.returncode != 3 or proc.stderr or not proc.stdout.startswith(b"math mismatch: "):
                raise Disagreement("mutant survived or crashed: " + str(i) + " " + str((proc.stdout, proc.stderr)))
    return len(EDITS)


def main(args):
    if len(args) == 2 and args[0] == "--probe":
        CHECKS[args[1]]()
        return
    need(args in ([], ["--mutations"]), "usage")
    data = Path(__file__).read_bytes()
    style(data)
    for name, check in CHECKS.items():
        print(name, check())
    if args:
        print("physical single-line mathematical rejections:", mutations(data.decode("ascii")))
    print("PASS")


if __name__ == "__main__":
    try:
        main(sys.argv[1:])
    except Disagreement as err:
        print("math mismatch:", err)
        sys.exit(3)
