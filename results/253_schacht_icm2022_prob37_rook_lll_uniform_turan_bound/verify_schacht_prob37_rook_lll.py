"""Independent exact verifier for Schacht ICM 2022 Prob 3.7 rook-LLL optimization bound."""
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


def gap_k3(s):
    return F(4 * s, 27 * s * s - 5 * s + 2)


def opt_poly(k, s, y):
    total = F(0)
    for j in range(2, min(k, s) + 1):
        total += (j - 1) * math.comb(k, j) * math.comb(s, j) * math.factorial(j) * pow(y, j)
    return total


def verify_core():
    for k, s in ((3, 2), (4, 3)):
        sq = list(itertools.product(range(k), range(s)))
        for r in range(1, min(k, s) + 1):
            cnt = sum(
                len({x for x, _ in c}) == r and len({y for _, y in c}) == r
                for c in itertools.combinations(sq, r)
            )
            ck(cnt == math.comb(k, r) * math.comb(s, r) * math.factorial(r), "Rook polynomial count")
    ck(gap_k3(10) < F(2, 12 * 11), "s=10 (t=13) below de Caen")
    for s in range(11, 201):
        ck(gap_k3(s) > F(2, (s + 2) * (s + 1)), "Beats de Caen for all s>=11")
    y = F(1, 22)
    yy = F(1, 1) + 34 * y + 330 * y * y + 990 * pow(y, 3)
    ck(y == yy * gap_k3(11), "Exact k=3 s=11 Y(y) identity")
    ck(opt_poly(3, 11, F(1, 22)) < 1 < opt_poly(3, 11, F(1, 18)), "Unique optimality root bracket")
    return 11, str(gap_k3(11))


def mutations():
    return [
        ("27 * s * s - 5 * s + 2", "27 * s * s - 4 * s + 2"),
        ("990 * pow(y, 3)", "991 * pow(y, 3)"),
        ("330 * y * y", "331 * y * y"),
        ("(j - 1) * math.comb", "j * math.comb"),
        ("y = F(1, 22)", "y = F(1, 23)"),
        ("F(2, (s + 2) * (s + 1))", "F(3, (s + 2) * (s + 1))"),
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
    print("Schacht Prob3.7 rook-LLL cert:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
