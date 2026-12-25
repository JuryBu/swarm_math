"""Independent exact verifier for Randelovic et al. 2609.06975v1 q=3^k strict local maximality."""
import os
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from itertools import product


class Bad(Exception):
    pass


def ck(ok, msg):
    if not ok:
        raise Bad(msg)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def hcheck(q):
    n = divmod(q, 3)[0]
    u = [9 if i % 3 == 0 else 2 for i in range(q)]
    a = [[0] * q for _ in u]
    for i, t in product(range(q), repeat=2):
        j = (3 * t - i) % q
        a[i][j] += 2
        a[j][i] += 2
        x, y, z = u[i], u[j], 3 * u[t]
        ck(z != x + y and z > abs(x - y), "Strict branch")
        if z < x + y:
            s = [(i, 1), (j, 1), (t, -3)]
            for (k, h), (l, b) in product(s, repeat=2):
                a[k][l] -= h * b
    grad = [dot(row, u) for row in a]
    ck(len(set(grad)) == 1 and dot(grad, u) * 13 == 60 * pow(13 * n, 2), "Stationarity and 5:13 value")
    h = [[F(-a[i][j] + a[i][-1] + a[-1][j] - a[-1][-1]) for j in range(q - 1)] for i in range(q - 1)]
    for k in range(q - 1):
        piv = h[k][k]
        ck(piv > 0, "Tangent negative definite")
        for i in range(k + 1, q - 1):
            c = h[i][k] * F(1, piv)
            for j in range(k + 1, q - 1):
                h[i][j] -= c * h[k][j]


def verify_core():
    scales = (3, 9, 27)
    for q in scales:
        hcheck(q)
    # Explicit q=9 counterexamples to naive shortcuts.
    ck((0 + 0 - 3 * 0) % 9 == 0 and (3 + 3 - 3 * 3) % 9 != 0, "Shift-by-3 counterexample")
    g = [F(0)] * 9
    g[3] = F(1, 3)
    for t in (2, 5, 8):
        g[t] = F(2, 9)
    u_mass = sum(g[i] for i in range(9) if i % 3 == 0)
    block = F(0)
    for t in (2, 5, 8):
        x, y, z = g[3], g[3], 3 * g[t]
        ck(z == x + y, "Boundary branch")
        block += x * y
    ck(block == F(1, 3) and block > 2 * u_mass * u_mass, "Naive 2u^2 block counterexample")
    return scales, block


def mutations():
    return [
        ("(3 * t - i) % q", "(3 * t + i) % q"),
        ("a[i][j] += 2", "a[i][j] += 1"),
        ("(t, -3)", "(t, -2)"),
        ("if z < x + y:", "if z > x + y:"),
        ("60 * pow(13 * n, 2)", "59 * pow(13 * n, 2)"),
        ("block > 2 * u_mass * u_mass", "block < 2 * u_mass * u_mass"),
    ]


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if "--probe" in sys.argv:
        try:
            verify_core()
        except Bad:
            print("SEMANTIC_REJECT")
            return 19
        return 0
    scales, block = verify_core()
    src = pathlib.Path(__file__).read_bytes().decode("ascii")
    front, tail = src.split("def mutations():", 1)
    killed = 0
    with tempfile.TemporaryDirectory() as tmp:
        path = pathlib.Path(os.path.join(tmp, "mut.py"))
        for old, new in mutations():
            ck(front.count(old) == 1, "Mutation site " + old)
            path.write_bytes((front.replace(old, new) + "def mutations():" + tail).encode("ascii"))
            args = [sys.executable, "-B", "-S"] + (["-O"] if not __debug__ else []) + [str(path), "--probe"]
            r = subprocess.run(args, capture_output=True, timeout=60)
            ck((r.returncode, r.stdout, r.stderr) == (19, b"SEMANTIC_REJECT" + bytes([10]), b""), "Mutant " + old)
            killed += 1
    print("Randelovic 2609.06975v1 scales:", scales, "q9_block:", block, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
