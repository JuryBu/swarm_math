import argparse
import ast
import math
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from pathlib import Path


sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def power(a, n):
    result = [Q(1)]
    for j in range(1, n):
        result.append(result[-1] * (j - 1 - a) * Q(1, j))
    return result


def conv(f, g, n):
    return [sum(f[i] * g[j - i] for i in range(j + 1)) for j in range(n)]


def shift(f):
    return [0] + f


def back(f):
    return f[1:]


def entry(k):
    if k >= 0:
        return (2 * k + 1, k - 3, k * k, 5 - k)
    return (3 * k, 4 - k, k + 2, k * k - 4)


def act(k, v):
    a, b, c, d = entry(k)
    return (a * v[0] + b * v[1], c * v[0] + d * v[1])


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def sub(x, y):
    return tuple(a - b for a, b in zip(x, y))


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def col(f, i):
    s = (0, 0)
    for j, v in enumerate(f):
        s = add(s, act(i - j, v))
    return s


def subt(x, b):
    return [a - b[j] for j, a in enumerate(x)]


def block_identities():
    f = [(2, 1), (-3, 2), (4, 5), (1, -4), (0, 2)]
    g = [(2, -1), (-1, 3), (3, 1)]
    h = [col(f, i) for i in range(12)]
    sf = [(0, 0)] + f
    sh = [col(sf, i) for i in range(13)]
    c = sh[0]
    check(sh[1:] == h, "forward graph lift")
    a, b = f[0]
    check(entry(1) == (3, -2, 1, 4) and entry(-2) == (-6, 6, 0, 0), "matrix parameters")
    check(act(1, (2, 3)) == (0, 14) and act(-2, (1, 3)) == (12, 0), "matrix orientation")
    check(add((2, 1), (3, 4)) == (5, 5) and sub((2, 1), (3, 4)) == (-1, -3), "graph arithmetic")
    check(h[:2] == [tuple(sum(act(i - j, v)[k] for j, v in enumerate(f)) for k in range(2)) for i in (0, 1)],
          "column orientation")
    check([col(f[1:], i) for i in range(11)] == [sub(h[i], act(i, (a, b))) for i in range(1, 12)],
          "backward graph correction")
    pairs = lambda x, y: sum(dot(i, j) for i, j in zip(x, y))
    check(dot((2, 1), (3, 5)) == 11, "duality")
    for n in range(1, 8):
        v = [(j + 1, 1 - 2 * j) for j in range(n)]
        kv = [tuple(sum(dot(act(i - j, u), w) for i, w in enumerate(g))
                    for u in [(1, 0), (0, 1)]) for j in range(n + 1)]
        hv = [col(v, i) for i in range(len(g))]
        check(pairs(hv, g) == pairs(v, kv), "adjoint columns")
        lhs = pairs([(0, 0)] + v, kv) - pairs([(0, 0)] + hv, g)
        check(lhs == dot(col([(0, 0)] + v, 0), g[0]), "frame lift")
    check(c == col(sf, 0), "lift constant")


def obstruction():
    for n in range(2, 21):
        x = Q(1, 2 ** n)
        out = [x * 2 ** (n - j) for j in range(n)]
        check(out == [Q(1, 2 ** j) for j in range(n)], "geometric coefficients")
        check(sum(out) == 2 - Q(1, 2 ** (n - 1)), "geometric sum")
        u = [Q(2 ** ((n - j) ** 2), 2 ** (n * n)) for j in range(n)]
        check(u[0] == 1 and sum(u[1:]) <= n * Q(1, 2 ** (2 * n - 1)), "superexponential tail")
        test = [2, -3, 1] + [0] * n
        y = [sum(2 ** (j - i) * test[i] for i in range(j)) for j in range(n)]
        for j in range(3, n):
            check(Q(y[j], 2 ** j) == Q(3, 4), "point evaluation defect")
        kill = [-1, 2] + [0] * n
        check(all(sum(2 ** (j - i) * kill[i] for i in range(j)) == 0 for j in range(2, n)),
              "adjoint pole cancellation")


def branches():
    n = 15
    for p in [Q(6, 5), Q(3, 2), Q(2), Q(5, 2), Q(8), Q(127, 3)]:
        q = p * Q(1, p - 1)
        ep = min(Q(1, p), Q(1, q)) * Q(1, 4)
        a = Q(1, p) - ep
        b = Q(1, q) - ep
        check(a + b - 1 == -2 * ep and 0 < a * p < 1 and 0 < b * q < 1, "power thresholds")
        check(2 * ep * max(p, q) < 1 and p * q == p + q, "symbol integrability")
        check(4 * ep * max(p, q) == 1, "fixed exponent convention")
        check(conv(power(a, n), power(-a, n), n) == [1] + [0] * (n - 1), "analytic cancellation")
        for t in (a, b):
            left = conv(power(t - 1, n), power(1, n), n)
            check(left == power(t, n), "coanalytic branch product")
            check(power(t, 3) == [1, -t, t * (t - 1) * Q(1, 2)], "branch orientation")
        anti = power(b - 1, n)
        strict = [-c for c in shift(power(a - 1, n))]
        check(anti[0] == 1 and strict[0] == 0 and strict[1] == -1, "graph separation")
        for z in [Q(-3), Q(2), Q(7, 3), Q(-2, 3)]:
            zb = Q(1, z)
            check(Q(1, 1 - z) == -zb * Q(1, 1 - zb), "reflected pole")
    u = power(Q(-1, 2), n + 2)
    check(conv(u, u, n) == [1] * n, "boundary pole")
    v = subt(shift(u)[:n], u[:n])
    check(conv(v, u, n) == [-1] + [0] * (n - 1), "outside row forward lift")
    diff = subt(back(u)[:n], u[:n])
    check(conv(diff, u, n) == [-w for w in back(u)[:n]], "outside row backward lift")
    check(power(Q(-1, 2), 3) == [1, Q(1, 2), Q(3, 8)], "half-power normalization")


def source_checks(data):
    text = data.decode("ascii")
    check(not text.startswith("#!") and "\r" not in text and text.endswith("\n"), "source encoding")
    check(max(map(len, text.splitlines())) <= 115, "line length")
    for node in ast.walk(ast.parse(text)):
        check(not isinstance(node, (ast.Assert, ast.Div)), "forbidden syntax")
        if isinstance(node, ast.Constant):
            check(not isinstance(node.value, float), "numeric literals")
        if isinstance(node, ast.Attribute):
            check(node.attr not in {"write_text"}, "forbidden method")


def replacements():
    return [
        ("j - 1 - a", "j - 1 + a"),
        ("result[-1] *", "result[0] *"),
        ("g[j - i]", "g[i]"),
        ("[0] + f", "[1] + f"),
        ("return f[1:]", "return f[:-1]"),
        ("2 * k + 1", "2 * k - 1"),
        ("k - 3, k * k", "k + 3, k * k"),
        ("4 - k, k + 2", "4 + k, k + 2"),
        ("a * v[0] + b", "a * v[1] + b"),
        ("c * v[0] + d", "c * v[1] + d"),
        ("tuple(a + b for", "tuple(a - b for"),
        ("tuple(a - b for", "tuple(b - a for"),
        ("sum(a * b for", "sum(a + b for"),
        ("act(i - j, v))", "act(j - i, v))"),
        ("a - b[j] for", "a + b[j] for"),
        ("Q(1, 2 ** n)", "Q(1, 3 ** n)"),
        ("x * 2 ** (n - j)", "x * 2 ** (n + j)"),
        ("((n - j) ** 2)", "((n + j) ** 2)"),
        ("test = [2, -3, 1]", "test = [2, -3, 2]"),
        ("kill = [-1, 2]", "kill = [-1, 3]"),
        ("p * Q(1, p - 1)", "p * Q(1, p + 1)"),
        ("Q(1, q)) * Q(1, 4)", "Q(1, q)) * Q(1, 3)"),
        ("a = Q(1, p) - ep", "a = Q(1, p) + ep"),
        ("b = Q(1, q) - ep", "b = Q(1, q) + ep"),
        ("strict = [-c for", "strict = [c for"),
        ("zb = Q(1, z)", "zb = Q(-1, z)"),
        ("u = power(Q(-1, 2)", "u = power(Q(-1, 3)"),
    ]


def run(path, optimize):
    args = [sys.executable, "-B", "-S"]
    if optimize:
        args.append("-O")
    return subprocess.run(args + [str(path)], capture_output=True, check=False)


def mutate(path):
    data = path.read_bytes()
    prefix, tail = data.decode("ascii").split("\ndef replacements():", 1)
    baseline = [run(path, opt) for opt in (False, True)]
    check(all(r.returncode == 0 and not r.stderr for r in baseline), "clean subprocess")
    check(baseline[0].stdout == baseline[1].stdout, "optimization parity")
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td).joinpath("trial.py")
        for a, b in replacements():
            check(prefix.count(a) == 1, "mutation locator: " + a)
            mutant = prefix.replace(a, b) + "\ndef replacements():" + tail
            ast.parse(mutant)
            tmp.write_bytes(mutant.encode("ascii"))
            for opt in (False, True):
                result = run(tmp, opt)
                check(result.returncode != 0 and b"ArithmeticError" in result.stderr, "survivor: " + a)
    print("physical mutations killed in both modes:", len(replacements()))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--mutate", action="store_true")
    args = parser.parse_args()
    path = Path(__file__).resolve()
    source_checks(path.read_bytes())
    block_identities()
    obstruction()
    branches()
    print("exact graph identities, pole obstructions and defect pairings: passed")
    if args.mutate:
        mutate(path)


if __name__ == "__main__":
    main()
