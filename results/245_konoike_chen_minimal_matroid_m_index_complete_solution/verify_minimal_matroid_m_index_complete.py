"""Independent exact verifier for Konoike 2504.21395v1 Q5.5 & Chen et al. 2610.32050v1 Q1."""
import math
import os
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction as F


class Bad(Exception):
    pass


def ck(ok, msg):
    if not ok:
        raise Bad(msg)


def divi(n, d):
    q, r = divmod(n, d)
    ck(r == 0, "Exact integer division")
    return q


def times_lin(arr, x, y):
    return [x * a + y * b for a, b in zip(arr + [0], [0] + arr)]


def mat_basis(m, k, sigma):
    d = k - 1
    b = [0]
    g = [1]
    for j in range(k):
        w = math.comb(m - 1 + j, j) * divi(math.factorial(d), math.factorial(j))
        b = [x + w * y for x, y in zip(b, g)]
        if j < d:
            b = times_lin(b, 1, -1)
            g = times_lin(g, j + 1, sigma - j - 1)
    return b


def verify_core():
    for m in range(1, 42):
        for j in range(1, m + 1):
            val = sum(pow(-1, h) * math.comb(j - 1, h) * math.comb(m - 1 + h, h) for h in range(j))
            ck(val == pow(-1, j - 1) * math.comb(m - 1, j - 1), "Alternating roots identity")
    cells = 0
    for k in range(1, 33):
        d = k - 1
        rows = [mat_basis(k + i, k, k + i) for i in range(2 * d + 2)]
        for _ in range(2 * d + 1):
            ck(min(rows[0]) >= 0, "Newton forward-difference positivity")
            cells += k
            rows = [[v - u for u, v in zip(a, b)] for a, b in zip(rows, rows[1:])]
        ck(all(v == 0 for v in rows[0]), "Polynomial degree bound")
        m = k + 1
        b = mat_basis(m, k, k)
        ck(b[-1] == k * math.factorial(d), "Odd-critical leading term")
        for sigma in range(1, m):
            q = [1]
            for j in range(1, m + 1):
                q = times_lin(q, j, sigma - j)
            z = F(m, m - sigma)
            ck(sum(v * pow(z, i) for i, v in enumerate(q)) == 0, "Lower-bound positive t-zero")
    ck(cells == 22352, "Newton census")
    return 32, cells


def mutations():
    return [
        ("sigma - j - 1)", "sigma - j)"),
        ("times_lin(b, 1, -1)", "times_lin(b, 1, 1)"),
        ("F(m, m - sigma)", "F(m + 1, m - sigma)"),
        ("math.comb(m - 1 + j, j)", "math.comb(m + j, j)"),
        ("pow(-1, j - 1)", "pow(-1, j)"),
        ("b[-1] == k * math.factorial(d)", "b[-1] == (k + 1) * math.factorial(d)"),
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
    res = verify_core()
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
    print("Minimal matroid m-index full theorem k<=32 Newton cells:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
