"""Independent exact verifier for Wood 2301.09687v1 OP 3.15 group-ring universality moments."""
import itertools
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


def moment_crt(n):
    ans = F(0)
    for a, b, c in itertools.product(range(n + 1), repeat=3):
        z = n - a - b - c
        if z < 0 or min(a + c, b + c) == 0:
            continue
        w = math.comb(n, a) * math.comb(n - a, b) * math.comb(n - a - b, c) * pow(3, b + c)
        u = pow(F(-3, 5), a + c)
        v = pow(F(1, 5), b + c)
        t = pow(F(-3, 5), a) * v
        p = (1 + u + 3 * v + 3 * t) * F(1, 8)
        ans += w * pow(p, n + 1)
    return ans


def ringmul_c3(x, y):
    h = 0
    for i, j in itertools.product(range(3), repeat=2):
        if (x >> i) & (y >> j) & 1:
            h ^= 1 << ((i + j) % 3)
    return h


def moment_direct(n):
    total = 0
    for row in itertools.product(range(8), repeat=n):
        space = {0}
        for x in row:
            space = {v ^ ringmul_c3(x, y) for v in space for y in range(8)}
        if len(space) != 8:
            continue
        counts = {0: 1}
        for x in row:
            nxt = {}
            for v, w in counts.items():
                for y in (0, 1, 2, 4, 7):
                    h = v ^ ringmul_c3(x, y)
                    nxt[h] = nxt.get(h, 0) + w
            counts = nxt
        total += pow(counts[0], n + 1)
    return F(total, pow(5, n * (n + 1)))


def verify_core():
    ck(F(1, 2) > pow(F(1, 2), 2), "Adjacent 4th-root counterexample to naive 1 - delta*alpha")
    ck(moment_crt(1) == moment_direct(1) == F(3, 25), "n=1 cross-check")
    ck(moment_crt(2) == moment_direct(2) == F(2817, 15625), "n=2 cross-check")
    z20 = moment_crt(20)
    ck(F(15238435, 100000000) < z20 < F(15238436, 100000000), "n=20 exact rational bracket")
    ck(str(z20.numerator).startswith("56278459316739") and str(z20.numerator).endswith("1919089"), "n=20 num")
    ck(str(z20.denominator).startswith("36931914471142") and str(z20.denominator).endswith("6640625"), "n=20 den")
    return z20.numerator % 1000000, z20.denominator % 1000000


def mutations():
    return [
        ("F(-3, 5), a + c)", "F(-2, 5), a + c)"),
        ("3 * v + 3 * t", "3 * v + 2 * t"),
        ("pow(3, b + c)", "pow(2, b + c)"),
        ("for y in (0, 1, 2, 4, 7):", "for y in (0, 1, 2, 3, 7):"),
        ("((i + j) % 3)", "((i + j) % 2)"),
        ("pow(p, n + 1)", "pow(p, n)"),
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
    print("Wood OP3.15 group-ring exact n=20 tail:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
