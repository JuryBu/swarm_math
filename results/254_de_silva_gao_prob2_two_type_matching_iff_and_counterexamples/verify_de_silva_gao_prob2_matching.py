"""Independent exact verifier for De Silva-Gao 2603.13737v1 Prob 2 matching threshold & cuts."""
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


def spectral_pm(nn, probs, level):
    states = {(0, 0)}
    for _ in range(sum(nn)):
        for a, b in sorted(states.copy()):
            for i, j in ((0, 0), (0, 1), (1, 1)):
                u = a + int(i == 0) + int(j == 0)
                v = b + int(i == 1) + int(j == 1)
                if u <= nn[0] and v <= nn[1] and max(nn[i], nn[j]) * probs[i][j] >= level:
                    states.add((u, v))
    return nn in states


def verify_core():
    n1, n2 = 1000, 1002
    d1, d2 = 1000, 40
    total = n1 * d1 + n2 * d2
    p12 = min(F(1), F(d1 * d2, total))
    p22 = min(F(1), F(d2 * d2, total))
    ck(n2 * p22 < 2 < 30 < n1 * p12, "Two-block probability separation")
    ck(math.comb(n2, 2) * p22 > 700, "Abundant low-low edges")
    nn = (8, 2)
    probs = ((F(1, 2), F(1, 8)), (F(1, 8), F(1, 32)))
    ck(spectral_pm(nn, probs, F(1)) and not spectral_pm(nn, probs, F(1001, 1000)), "Spectral threshold")
    e_hi = F(2718282, 1000000)
    e_lo = F(2718281, 1000000)
    ck(pow(e_lo, 6) > pow(2 * e_hi, 3), "Tutte-Berge constant margin 12 - 3*log(2e) > 6")
    for ratio in (2, 4, 8, 16):
        ck(pow(ratio, 6) * pow(e_lo, 12) > pow(e_lo, 6) * pow(2 * e_hi * ratio, 3), "Tutte-Berge ratio margin")
    return str(p12), str(p22)


def mutations():
    return [
        ("F(d1 * d2, total)", "F(d2 * d2, total)"),
        ("F(d2 * d2, total)", "F(d1 * d2, total)"),
        ("max(nn[i], nn[j])", "min(nn[i], nn[j])"),
        ("F(1001, 1000)", "F(999, 1000)"),
        ("pow(e_lo, 12)", "pow(e_lo, 3)"),
        ("math.comb(n2, 2) * p22 > 700", "math.comb(n2, 2) * p22 > 900"),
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
    print("De Silva-Gao Prob2 two-block cert:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
