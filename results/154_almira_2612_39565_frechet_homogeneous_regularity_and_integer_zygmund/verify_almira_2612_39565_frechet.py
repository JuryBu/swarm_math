from fractions import Fraction as F
from itertools import product
from math import comb
from pathlib import Path
import subprocess
import sys
import tempfile


def ck(ok, label):
    if not ok:
        raise ValueError("REJECT " + label)


def sign(i):
    return -1 if i % 2 else 1


def delta(v, m, j):
    return sum(sign(m - i) * comb(m, i) * v[j + i] for i in range(m + 1))


def choose(n, k):
    return comb(n, k) if n >= k >= 0 else 0


def kernel(n, r, u):
    return choose(2 * r - 1 - u, n)


def total(n, r):
    return choose(2 * r, n + 1)


def halfcoef(left, right):
    return F(left + right, 2), F(right - left, 2)


def tail(m, k):
    return F(k * (m - k), m)


def scale(j, n, x):
    row = []
    for r in range(n + 1):
        term = F(1)
        for v in range(n + 1):
            if v != r:
                term *= F(x - v, r - v)
        row.append(term)
    return sum(b * pow(r, j) for r, b in enumerate(row))


def run_math():
    for n in range(1, 6):
        for r in range(n + 1, n + 5):
            data = [pow(a + 2, n + 2) - 3 * pow(a, n + 1) + 7 for a in range(2 * r + 1)]
            terms = [kernel(n, r, u) for u in range(2 * r - n)]
            ck(sum(terms) == total(n, r), "mass")
            interp = sum(comb(2 * r, i) * delta(data, i, 0) for i in range(n + 1))
            rem = sum(k * delta(data, n + 1, j) for j, k in enumerate(terms))
            ck(data[-1] == interp + rem, "newton")
        for k in range(1, n + 1):
            ck(tail(n + 1, k) == k * (1 - F(k, n + 1)), "resonance")
    for u, v in product(range(1, 6), range(6, 12)):
        a, b = halfcoef(u, v)
        def f(t):
            return pow(t, 5) + t * t
        def diff(t, h):
            return f(t + 2 * h) - 2 * f(t + h) + f(t)
        ck(f(u + v) - f(u) - f(v) + f(0) == diff(0, a) - diff(u, b), "mixed")
    for n in range(1, 5):
        for j in range(n + 1):
            for r in range(n + 1):
                ck(scale(j, n, 2 * r) == pow(2, j) * pow(r, j), "vandermonde")

# MUTATIONS
MUT = [
    ("sign(m - i) * comb(m, i)", "sign(i) * comb(m, i)"),
    ("2 * r - 1 - u, n", "2 * r - u, n"),
    ("choose(2 * r, n + 1)", "choose(2 * r + 1, n + 1)"),
    ("F(left + right, 2)", "F(left + right, 3)"),
    ("F(right - left, 2)", "F(right + left, 2)"),
    ("F(k * (m - k), m)", "F(k * (m - k + 1), m)"),
    ("term *= F(x - v, r - v)", "term *= F(x + v, r - v)"),
    ("sum(b * pow(r, j) for", "sum(b * pow(r, j + 1) for"),
]


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    run_math()
    if "--probe" in sys.argv:
        return
    body, trailer = Path(__file__).read_text(encoding="ascii").split("# MUTATIONS", 1)
    with tempfile.TemporaryDirectory() as folder:
        for i, (old, new) in enumerate(MUT):
            ck(body.count(old) == 1, "unique_" + str(i))
            payload = body.replace(old, new) + "# MUTATIONS" + trailer
            path = Path(folder, "m" + str(i) + ".py")
            path.write_bytes(payload.encode("ascii"))
            cmd = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else []) + [str(path), "--probe"]
            r = subprocess.run(cmd, capture_output=True, timeout=20)
            ck(r.returncode != 0 and b"ValueError: REJECT " in r.stderr, "escape_" + str(i))
    print("ALMIRA 2612.39565v1: discrete Taylor kernel, Vandermonde scaling, Zygmund midpoint identity verified")
    print("Physical mathematical mutants rejected:", len(MUT))


if __name__ == "__main__":
    main()
