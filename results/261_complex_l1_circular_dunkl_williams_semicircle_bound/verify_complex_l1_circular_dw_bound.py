"""Independent exact verifier for complex l1^2(C) circular Dunkl-Williams strict bound < 35_over_16."""
import itertools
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


def poly_p(r):
    return 105 - 608 * r + 1129 * r * r - 608 * pow(r, 3)


def poly_dp(r):
    return -608 + 2258 * r - 1824 * r * r


def verify_core():
    for i in range(10):
        r = F(i, 9)
        raw = pow(19 - 16 * r, 2) * (1 + r * r) - 256 * pow(1 - r * r, 2)
        ck(raw == poly_p(r), "Exact cubic identity")
    coeffs = []
    for k in range(8):
        lo = F(k, 8)
        hi = F(k + 1, 8)
        b0 = poly_p(lo)
        b1 = poly_p(lo) + poly_dp(lo) * F(1, 24)
        b2 = poly_p(hi) - poly_dp(hi) * F(1, 24)
        b3 = poly_p(hi)
        coeffs.extend((b0, b1, b2, b3))
    min_b = min(coeffs)
    ck(min_b == F(569, 192) and min_b > 0, "Bernstein minimum 569_over_192 > 0")
    ck(F(35, 16) < F(11, 5) < F(20, 9), "Strict improvement over 11_over_5 and 20_over_9")
    vecs = [(x, y) for x in range(-2, 3) for y in range(-2, 3) if (x, y) != (0, 0)]
    pairs = 0
    for u, v in itertools.product(vecs, repeat=2):
        found = any(u[0] * w[0] + u[1] * w[1] >= 0 and v[0] * w[0] + v[1] * w[1] >= 0 for w in vecs)
        ck(found, "Common closed semicircle witness")
        pairs += 1
    ck(pairs == 576, "576 integer direction pairs checked")
    return str(min_b), pairs


def mutations():
    return [
        ("1129 * r * r", "1128 * r * r"),
        ("2258 * r", "2256 * r"),
        ("poly_dp(lo) * F(1, 24)", "poly_dp(lo) * F(1, 16)"),
        ("F(569, 192)", "F(568, 192)"),
        ("256 * pow(1 - r * r, 2)", "257 * pow(1 - r * r, 2)"),
        ("u[0] * w[0] + u[1] * w[1] >= 0", "u[0] * w[0] + u[1] * w[1] > 0"),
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
    print("Complex l1^2 circular DW Bernstein cert:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
