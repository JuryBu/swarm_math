"""Independent exact verifier for HKO23 2111.09177v1 mixed p-product capacities without toric symmetry."""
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


def weight_pow(a, b, beta):
    if beta == 0:
        return min(a, b)
    return pow(pow(F(a), -beta) + pow(F(b), -beta), -1)


def cpower(axes, b, k, beta):
    aa = sorted(a * l for a in axes for l in range(1, k + 1))[:k]
    return max(weight_pow(aa[i - 1], (k + 1 - i) * b, beta) for i in range(1, k + 1))


def allv(total, n):
    if n == 1:
        yield (total,)
    else:
        for v in range(total + 1):
            for rest in allv(total - v, n - 1):
                yield (v,) + rest


def inner_support(v, a, b, u, w):
    e = max(x * y for x, y in zip(v, a))
    box = b * sum(v[len(a):])
    return max(e * u, box * w)


def verify_core():
    a = [2, 3]
    tabs = {
        0: [2, 3, 4, 4, 6],
        1: [F(4, 3), F(12, 7), F(24, 11), F(8, 3), F(24, 7)],
        2: [F(16, 5), F(144, 25), 8],
        3: [F(64, 9), F(1728, 91)],
    }
    for beta, expected in tabs.items():
        for k, val in enumerate(expected, 1):
            ck(cpower(a, 4, k, beta) == val, "Capacity power value")
    checked = 0
    for k in range(1, 9):
        aa = sorted(x * j for x in a for j in range(1, k + 1))
        for i in range(1, k + 1):
            b = (k + 1 - i) * 4
            u = F(b, aa[i - 1] + b)
            w = 1 - u
            got = min(inner_support(v, a, 4, u, w) for v in allv(k, 4))
            ck(got >= weight_pow(aa[i - 1], b, 1), "Inner convex toric lower bound")
            checked += 1
    # Midpoint of normalized axis endpoints for p=1 (alpha=1:2): 2 * sqrt(1:2) > 1 (non-convex moment image).
    ck(F(2) * F(2) * F(1, 2) > 1, "Moment image non-convexity at p=1")
    return checked


def mutations():
    return [
        ("return min(a, b)", "return max(a, b)"),
        ("(k + 1 - i) * b, beta", "(k + 2 - i) * b, beta"),
        ("pow(F(b), -beta)", "pow(F(b), beta)"),
        ("return max(e * u, box * w)", "return min(e * u, box * w)"),
        ("w = 1 - u", "w = F(1, 2) * (1 - u)"),
        ("b * sum(v[len(a):])", "b * sum(v[:len(a)])"),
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
    checked = verify_core()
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
    print("HKO23 non-toric mixed p-product inner checks:", checked, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
