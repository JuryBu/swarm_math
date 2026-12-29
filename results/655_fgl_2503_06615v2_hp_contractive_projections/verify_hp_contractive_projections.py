"""Finite exact tests for the second variation, reproducing formula, and rotation witness."""
import ast
import math
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction as F


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def binom(b, k):
    h = F(1)
    for j in range(k):
        h *= (b - j) * F(1, j + 1)  # m01
    return h


def independent(b, k):
    num = math.prod(b.numerator - j * b.denominator for j in range(k))
    den = b.denominator ** k * math.factorial(k)
    return F(num, den)


def angular_coeff(b, degree):
    acc = F(0)
    for i in range(degree + 1):
        j = degree - i  # m02
        if i == j:  # m03
            acc += binom(b, i) * binom(b, j)  # m04
    return acc


def angular():
    for d in range(2, 11):
        for u in range(1, d):
            b = F(u, 2 * d)  # m05
            check(angular_coeff(b, 2) == F(u * u, 4 * d * d), "second variation")
            for k in range(15):
                c = angular_coeff(b, k)
                target = independent(b, k // 2) ** 2 if k % 2 == 0 else 0
                check(c == target, "angular diagonal")


ZERO = (F(0), F(0))
ONE = (F(1), F(0))


def add(x, y):
    return (x[0] + y[0], x[1] + y[1])  # m06


def mul(x, y):
    return (x[0] * y[0] - x[1] * y[1], x[1] * y[0] + x[0] * y[1])  # m07


def star(x):
    return (x[0], -x[1])  # m08


def inner(u, v):
    h = ZERO
    for x, y in zip(u, v):
        h = add(h, mul(x, star(y)))  # m09
    return h


def project(u, v):
    norm = inner(u, u)[0]
    k = mul(inner(v, u), (F(1, norm), F(0)))  # m10
    return [mul(k, a) for a in u]  # m11


def eval_poly(co, a):
    h = ZERO
    for f in reversed(co):  # m12
        h = add(mul(h, a), f)
    return h


def kernel(a, n):
    out = [ONE]
    for unused in range(1, n):
        out.append(mul(out[-1], star(a)))  # m13
    return out


def hilbert():
    check(mul((1, 2), (3, -4)) == (11, 2), "Gaussian product")
    check(add((2, 3), (5, 7)) == (7, 10), "Gaussian sum")
    check(star((2, 3)) == (2, -3), "complex conjugation")
    check(inner([(2, 1)], [(3, 4)]) == (10, -5), "inner product convention")
    tests = 0
    for n in range(2, 6):
        u = [(F(k + 1), F(2 - k)) for k in range(n)]
        for ax, ay in [(1, 2), (0, -1), (-2, 1), (-1, -1), (0, 0)]:
            a = (F(ax, 4), F(ay, 4))
            ker = kernel(a, n)
            check(sum(z * z for z in a) < 1, "open disk")
            check(inner(u, ker) == eval_poly(u, a), "polynomial reproducer")
            check(project(u, u) == u, "range fixed")
            pk = project(u, ker)
            for j in range(n):
                mono = [ONE if k == j else ZERO for k in range(n)]
                col = project(u, mono)
                check(project(u, col) == col, "idempotent")
                check(eval_poly(col, a) == star(pk[j]), "adjoint kernel identity")
                diff = [add(x, (-y[0], -y[1])) for x, y in zip(mono, col)]
                check(inner(col, diff) == ZERO, "orthogonal remainder")
                check(inner(col, col)[0] + inner(diff, diff)[0] == 1, "squared norms")
                tests += 1
    return tests


def boundary():
    count = 0
    for j in range(17):
        r = F(j, 16)
        for k in range(-16, 17):
            c = F(k, 16)
            dist = 1 - 2 * r * c + r * r  # m14
            chord = 2 - 2 * c  # m15
            check(dist == (1 - r) ** 2 + r * chord, "squared chord identity")
            check(chord <= 4 * dist, "uniform kernel majorant")
            count += 1
    for d in range(2, 13):
        for u in range(1, d):
            p = F(u, d)
            endpoint = 1 - p  # m16
            integral = F(1, endpoint)  # m17
            check(integral == F(d, d - u), "integrated kernel power")
    rho = F(1, 2)
    poisson = (1 + rho) * F(1, 1 - rho)  # m18
    check(poisson == 3, "Poisson bound")
    for n in range(16):
        cauchy = rho ** (-n)  # m19
        check(cauchy == 1 << n, "Cauchy radius")
    return count


def tests_for_counterexamples():
    for k in range(2, 24):
        eps = F(1, 4)
        witness = {k - 1: eps, k: F(1), k + 1: eps}  # m20
        fixed = {n: a for n, a in witness.items() if n % k == 0}  # m21
        check(fixed == {k: 1}, "cyclic average")
        check(witness.get(k - 1, 0) == witness.get(k + 1, 0) == F(1, 4), "symmetric sidebands")
        check(1 - 2 * eps == F(1, 2) and eps != 0, "positive nonconstant Jensen test")
    for d in range(2, 13):
        for u in range(1, d):
            p = F(u, d)
            for m in range(1, 10):
                # The mean of (z + z^{-1})^{2m} is the middle binomial coefficient.
                constant = binom(p, 2 * m) * math.comb(2 * m, m)  # m22
                check(constant == independent(p, 2 * m) * math.comb(2 * m, m), "Jensen series")
                check(constant < 0, "strict concavity coefficients")
            w = p * p * F(1, 16)  # m23
            mass2 = sum(w * F(4 ** j, 8 ** j) for j in range(1, 11))  # m24
            check(mass2 == F(u * u, 16 * d * d) * (1 - F(1, 1024)), "unbounded-support model partial moment")


def suite():
    angular()
    h = hilbert()
    b = boundary()
    tests_for_counterexamples()
    check((h, b) == (70, 561), "test traversal")


MUT = [
    ("(b - j)", "(b + j)"), ("degree - i", "degree + i"), ("i == j", "i != j"),
    ("binom(b, i) * binom(b, j)", "binom(b, i) + binom(b, j)"), ("2 * d", "3 * d"),
    ("x[1] + y[1]", "x[1] - y[1]"), ("- x[1] * y[1]", "+ x[1] * y[1]"),
    ("-x[1]", "x[1]"), ("mul(x, star(y))", "mul(x, y)"),
    ("inner(v, u)", "inner(u, v)"), ("mul(k, a)", "mul(star(k), a)"),
    ("reversed(co)", "co"), ("star(a)", "a"), ("- 2 * r * c", "+ 2 * r * c"),
    ("2 - 2 * c", "2 + 2 * c"), ("1 - p", "1 + p"), ("F(1, endpoint)", "F(2, endpoint)"),
    ("1 + rho", "1 - rho"), ("-n", "n"), ("k + 1: eps", "k + 2: eps"),
    ("n % k == 0", "n % k != 0"), ("2 * m, m", "2 * m, m - 1"),
    ("F(1, 16)", "F(1, 32)"), ("4 ** j", "2 ** j"),
]


def flags():
    f = sys.flags
    return (int(f.dont_write_bytecode), int(f.no_site), int(f.optimize))


def mutated_source(lines, idx):
    marker = "# m%02d" % (idx + 1)
    ids = [i for i, line in enumerate(lines) if line.rstrip().endswith(marker)]
    if len(ids) != 1:
        raise RuntimeError("marker must select one source line")
    i = ids[0]
    old, new = MUT[idx]
    if lines[i].count(old) != 1:
        raise RuntimeError("mutation must change one expression")
    return "".join(lines[:i] + [lines[i].replace(old, new)] + lines[i + 1:])


def mutate(source):
    lines = source.splitlines(keepends=True)
    opts = ["-B"] * flags()[0] + ["-S"] * flags()[1] + ["-O"] * flags()[2]
    sig = ",".join(map(str, flags()))
    with tempfile.TemporaryDirectory() as tmp:
        for j in range(-1, len(MUT)):
            text = source if j == -1 else mutated_source(lines, j)
            path = pathlib.Path(tmp, "trial_%02d.py" % (j + 1))
            path.write_bytes(text.encode("ascii"))
            run = subprocess.run([sys.executable, *opts, str(path), "--worker", sig], capture_output=True)
            if j == -1:
                if (run.returncode, run.stdout, run.stderr) != (0, b"BASELINE\n", b""):
                    raise RuntimeError("child baseline failed")
            elif run.returncode != 3 or run.stdout or not run.stderr.startswith(b"MATH:"):
                raise RuntimeError("not a mathematical kill: %s %r" % (j + 1, run.stderr))


def main():
    args = sys.argv[1:]
    if args[:1] == ["--worker"]:
        if args != ["--worker", ",".join(map(str, flags()))]:
            raise RuntimeError("child mode mismatch")
        try:
            suite()
        except ArithmeticError as e:
            if type(e) is not ArithmeticError:
                raise
            print("MATH:" + str(e), file=sys.stderr)
            return 3
        print("BASELINE")
        return 0
    if args not in ([], ["--mutate"]):
        raise ValueError("use no arguments or --mutate")
    raw = pathlib.Path(__file__).read_bytes()
    text = raw.decode("ascii")
    check(b"\r" not in raw and raw.endswith(b"\n") and not raw.startswith(b"#!"), "format")
    check(max(map(len, text.splitlines())) <= 115, "line width")
    for node in ast.walk(ast.parse(text)):
        check(not isinstance(node, (ast.Assert, ast.Div)), "disallowed AST")
        check(not isinstance(node, ast.Constant) or type(node.value) not in (float, complex), "inexact literal")
    suite()
    if args:
        mutate(text)
        print("Physical mathematical mutants killed: 24/24; child mode checked.")
    print("PASS: angular diagonals, 70 adjoint probes, 561 chord probes, cyclic tests and tail moments.")
    return 0


if __name__ == "__main__":
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8", newline="\n")
    sys.exit(main())
