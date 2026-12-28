"""Independent exact finite certificates. Infinite-dimensional claims require the written proof."""
import ast
import itertools
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
FAIL = 37


class Failed(Exception):
    pass


def check(flag, group):
    if not flag:
        raise Failed(group)


def cube(d):
    return list(itertools.product((-1, 1), repeat=d))


def abs2(z):
    x, y = z
    return x * x + y * y  # M01


def plus(z, w):
    return z[0] + w[0], z[1] + w[1]  # M02


def times(z, w):
    x, y = z
    a, b = w
    return x * a - y * b, x * b + y * a  # M03


def bilinear(x, y):
    v = (0, 0)
    for a, b in zip(x, y):
        v = plus(v, times(a, b))
    return v


def moments():
    cases = 0
    grid = ((-1, 0), (0, 0), (2, 0), (0, 1), (1, -1))
    for d in range(1, 5):
        signs = cube(d)
        for a in itertools.product(grid, repeat=d):
            s = sum(abs2(z) for z in a)  # M04
            fourth = sum(abs2(z) ** 2 for z in a)  # M05
            re = sum(x * x - y * y for x, y in a)  # M06
            im = sum(2 * x * y for x, y in a)  # M07
            exact = 2 * s * s + re * re + im * im - 2 * fourth  # M08
            vals = [(sum(x * t for (x, y), t in zip(a, e)),
                     sum(y * t for (x, y), t in zip(a, e))) for e in signs]
            e2 = sum(x * x + y * y for x, y in vals)  # M09
            e4 = sum((x * x + y * y) ** 2 for x, y in vals)  # M10
            check(e2 == len(signs) * s and e4 == len(signs) * exact, "moment")
            check(exact <= 3 * s ** 2, "moment")
            cases += 1
    # Homogeneity extends integer data to Gaussian rationals. Also test a fractional mixed phase.
    a, b = F(2, 3), F(3, 5)
    z = (a, b)
    check(abs2(z) == F(181, 225), "moment")
    check(times(z, z) == (F(19, 225), F(4, 5)), "moment")
    vectors = (((F(1, 2), F(2, 3)), (F(-3, 5), F(1, 4)), (F(3, 7), F(0))),
               ((F(-4, 7), F(0)), (F(3, 8), F(0)), (F(-2, 5), F(0))))
    for coeff in vectors:
        z2 = [x*x + y*y for x, y in coeff]
        u = sum(x*x - y*y for x, y in coeff)
        v = sum(2*x*y for x, y in coeff)
        moment4 = 2*sum(z2)**2 + u*u + v*v - 2*sum(t*t for t in z2)
        signs = cube(len(coeff))
        direct = sum((sum(e*x for e, (x, _) in zip(sigma, coeff))**2
                      + sum(e*y for e, (_, y) in zip(sigma, coeff))**2)**2 for sigma in signs)
        check(direct == len(signs)*moment4 and moment4 <= 3*sum(z2)**2, "moment")
    # For equal real coefficients the ratio is 3 - 2/d: constant 3 is limiting, not achieved.
    for d in range(1, 9):
        val = sum(sum(e) ** 4 for e in cube(d))  # M11
        check(val == (1 << d) * (3 * d * d - 2 * d), "moment")
    return cases


def cube_lp():
    count = 0
    for d in range(1, 7):
        w = cube(d)
        n = len(w)
        c = F(2, 5)
        # Columns of extension of the coefficient map c*I; atoms have L1 norm one.
        cols = [tuple(c * s for s in e) for e in w]  # M12
        cap = max(sum(abs(x) for x in v) for v in cols)  # M13
        for j, k in itertools.product(range(d), repeat=2):
            entry = sum(e[j] * v[k] for e, v in zip(w, cols))  # M14
            check(entry == n * c * int(j == k), "cube")
        # Maximum of the columns' l1 masses = LP value. Trace multiplier I
        # and mass 1/n per atom give a feasible dual lower bound for ANY columns.
        multipliers = [[int(j == k) for k in range(d)] for j in range(d)]
        dual = c * sum(multipliers[j][j] for j in range(d))  # M15
        masses = [F(1, n) for _ in w]  # M16
        check(sum(masses) == 1 and all(a >= 0 for a in masses), "cube")
        for e, a in zip(w, masses):
            for k in range(d):
                load = sum(e[j] * multipliers[j][k] for j in range(d))  # M17
                check(F(abs(load), n) <= a, "cube")
        check(dual == cap == d * c, "cube")
        count += 1
    for m in range(1, 21):
        d = m ** 4  # M18
        scale = F(1, m ** 3)  # M19
        check(d * scale == m and 3 * d * scale ** 2 == F(3, m * m), "cube")
    return count


def matvec(a, x):
    return tuple(bilinear(row, x) for row in a)


def transpose():
    rows = (((1, 2), (2, -1), (0, 1)), ((-1, 0), (1, 1), (3, -1)))
    t = tuple(zip(*rows))  # M20
    # Pair against scalar unit vectors, their imaginary multiples and a dense-support sample.
    def probes(n):
        v = [tuple((int(i == j), 0) for i in range(n)) for j in range(n)]
        return v + [tuple((i + 1, 1 - i) for i in range(n))]
    for x, y in itertools.product(probes(3), probes(2)):
        lhs = bilinear(matvec(rows, x), y)  # M21
        rhs = bilinear(x, matvec(t, y))  # M22
        check(lhs == rhs, "transpose")
    normsq = max(abs2(v) for row in t for v in row)  # M23
    check(normsq == 10 and max(abs2(v) for row in rows for v in row) == normsq, "transpose")
    # Inclusion i: (u,v) -> (u,u,v); compute (Ai)^t and i^t A^t on probes.
    restricted = tuple((plus(row[0], row[1]), row[2]) for row in rows)  # M24
    for y in probes(2):
        z = matvec(t, y)
        check(matvec(tuple(zip(*restricted)), y) == (plus(z[0], z[1]), z[2]), "transpose")
    return len(probes(2)) * len(probes(3))


def retract():
    n = 4
    # Per cell two singleton atoms and one distinct 'point at infinity'.
    for k in range(3 * n):
        mu = [int(j == k) for j in range(3 * n)]
        total = [sum(mu[3*j:3*j+3]) for j in range(n)]  # M25
        atoms = [sum(mu[3*j:3*j+2]) for j in range(n)]  # M26
        got = [a - b for a, b in zip(total, atoms)]  # M27
        want = [int(k == 3 * j + 2) for j in range(n)]  # M28
        check(got == want and sum(abs(x) for x in got) <= 1, "retract")
    return 3 * n


def lusky():
    # X=l1^2, W=linfty^2; rows below are the two images of the unit vectors.
    T = ((2, -3), (-1, 4))
    flat = [(a, b) for a in range(-3, 4) for b in range(-3, 4)]
    def colerr(j, v):
        x, y = T[j]
        return max(abs(x - v[j]), abs(y))  # M29
    def op(v):
        return max(colerr(j, v) for j in range(2))  # M30
    # F is only the horizontal axis here. Projection is optimal among ALL real columns.
    lb = max(abs(y) for _, y in T)  # M31
    best = min(op(v) for v in flat)  # M32
    check(lb == best == op((2, -1)) == 4, "lusky")
    # Periodically repeat two choices after an arbitrary prefix: quotient norm ignores the prefix.
    count = 0
    for a, b in itertools.product(flat, repeat=2):
        period = (a, b)
        lhs = max(max(colerr(j, v) for v in period) for j in range(2))  # M33
        rhs = max(op(v) for v in period)  # M34
        check(lhs == rhs >= best, "lusky")
        count += 1
    # F_n eventually W in this second model. T lifts via an exact constant tail.
    longtail = (((0, 0), (0, 0)), T, T)
    tailerr = max(abs(x - y) for w in longtail[1:] for r, s in zip(T, w) for x, y in zip(r, s))  # M35
    check(tailerr == 0, "lusky")
    return count


def run():
    print("moment-tuples=%d cube-LP=%d bilinear-pairs=%d retraction-atoms=%d periodic-pairs=%d"
          % (moments(), cube_lp(), transpose(), retract(), lusky()))


# One physical arithmetic/index edit per row. No checksum-based rejection of mutants.
EDITS = [
    ("+ y * y", "- y * y"), ("z[1] + w[1]", "z[1] - w[1]"), ("x * a - y * b", "x * a + y * b"),
    ("sum(abs2(z)", "1 + sum(abs2(z)"), ("** 2", "** 3"), ("x * x - y * y", "x * x + y * y"),
    ("2 * x * y", "x * y"), ("- 2 * fourth", "- fourth"), ("x * x + y * y", "x * x - y * y"),
    ("** 2", "** 3"), ("** 4", "** 2"), ("c * s", "c + s"), ("max(sum(abs(x)", "max(max(abs(x)"),
    ("e[j]", "e[(j + 1) % d]"), ("c * sum", "c + sum"), ("F(1, n)", "F(1, n + 1)"),
    ("sum(e[j]", "sum(2 * e[j]"), ("m ** 4", "m ** 3"), ("m ** 3", "m ** 2"),
    ("zip(*rows)", "zip(*rows[::-1])"), ("rows, x", "rows[::-1], x"), ("t, y", "t[::-1], y"),
    ("max(abs2", "min(abs2"), ("row[1]", "row[2]"), ("3*j+3", "3*j+2"), ("3*j+2", "3*j+1"),
    ("a - b", "a + b"), ("3 * j + 2", "3 * j + 1"), ("abs(y)", "abs(y) + 1"), ("max(", "min("),
    ("max(", "min("), ("min(", "max("), ("max(max(", "min(max("), ("max(", "min("), ("[1:]", "[:]"),
]


def mutate():
    src = Path(__file__).read_bytes()
    check(src.isascii() and b"\r" not in src and src.endswith(b"\n") and not src.startswith(b"#!"), "source")
    lines = src.decode("ascii").splitlines()
    check(max(map(len, lines)) <= 115, "source")
    tree = ast.parse(src)
    check(not any(isinstance(v, (ast.Div, ast.Assert)) for v in ast.walk(tree)), "source")
    allowed = (int, bool, str, bytes, type(None))
    check(all(type(v.value) in allowed for v in ast.walk(tree) if isinstance(v, ast.Constant)), "source")
    check(not any(isinstance(v, ast.Attribute) and v.attr == ("bit" + "_count") for v in ast.walk(tree)), "source")
    with tempfile.TemporaryDirectory() as td:
        dst = Path(td, "ref.py")
        expected = ["moment"] * 11 + ["cube"] * 8 + ["transpose"] * 5 + ["retract"] * 4 + ["lusky"] * 7
        expected[1] = "transpose"
        for i, (old, new) in enumerate(EDITS):
            tag = "# M%02d" % (i + 1)
            matches = [k for k, line in enumerate(lines) if line.endswith(tag)]
            check(len(matches) == 1, "mutator")
            j = matches[0]
            check(lines[j].count(old) == 1, "mutator")
            copy = lines[:]
            copy[j] = copy[j].replace(old, new)
            dst.write_bytes(("\n".join(copy) + "\n").encode("ascii"))
            for flags in ([], ["-O"]):
                proc = subprocess.run([sys.executable, "-B", "-S"] + flags + [str(dst)], capture_output=True)
                target = ("FAIL " + expected[i] + "\n").encode("ascii")
                check((proc.returncode, proc.stdout, proc.stderr) == (FAIL, target, b""), "mutant%02d" % (i + 1))
    total = len(EDITS)
    print("physical=%d children=%d killed=%d stderr=empty exit=%d" % (total, 2 * total, 2 * total, FAIL))


if __name__ == "__main__":
    try:
        if sys.argv[1:] == ["--mutate"]:
            mutate()
        elif not sys.argv[1:]:
            run()
        else:
            raise Failed("arguments")
    except Failed as exc:
        print("FAIL " + str(exc))
        sys.exit(FAIL)
