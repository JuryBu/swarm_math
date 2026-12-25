"""Independent exact verifier for Haim-Kislev-Ostrover polydisc p-product GH capacities."""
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


def cap_exact(a, b, k, p):
    vals = [(i * a, (k + 1 - i) * b) for i in range(1, k + 1)]
    if p == 2:
        return max(min(s, t) for s, t in vals)
    return max(F(pow(s * t, p), pow(s, p) + pow(t, p)) for s, t in vals)


def verify_core():
    ck([cap_exact(1, 2, k, 2) for k in range(1, 7)] == [1, 2, 2, 3, 4, 4], "Ellipsoid p=2")
    p1_11 = [cap_exact(1, 1, k, 1) for k in range(1, 11)]
    exp_11 = [F(1, 2), F(2, 3), F(1, 1), F(6, 5), F(3, 2), F(12, 7), F(2, 1), F(20, 9), F(5, 2), F(30, 11)]
    ck(p1_11 == exp_11, "Harmonic p=1 (1,1)")
    p1_12 = [cap_exact(1, 2, k, 1) for k in range(1, 9)]
    exp_12 = [F(2, 3), F(1, 1), F(4, 3), F(12, 7), F(2, 1), F(12, 5), F(30, 11), F(40, 13)]
    ck(p1_12 == exp_12, "Harmonic p=1 (1,2)")
    p43_sq = [cap_exact(1, 1, k, 2) for k in range(1, 5)]
    ck(p43_sq == [1, 1, 2, 2], "Ellipsoid (1,1)")
    sq_vals = []
    for k in range(1, 5):
        vals = [F(pow(i * (k + 1 - i), 2), pow(i, 2) + pow(k + 1 - i, 2)) for i in range(1, k + 1)]
        sq_vals.append(max(vals))
    ck(sq_vals == [F(1, 2), F(4, 5), F(2, 1), F(36, 13)], "Squared p=4:3 values")
    for k in range(1, 10):
        ck(cap_exact(1, 2, k, 1) <= cap_exact(1, 2, k + 1, 1), "Monotone k")
        ck(cap_exact(1, 2, k, 1) <= cap_exact(2, 2, k, 1), "Monotone radius")
    return len(p1_11), sq_vals[-1]


def mutations():
    return [
        ("return max(min(s, t)", "return min(min(s, t)"),
        ("F(pow(s * t, p), pow(s, p) + pow(t, p))", "F(pow(s + t, p), pow(s, p) + pow(t, p))"),
        ("(i * a, (k + 1 - i) * b)", "(i * a, (k + 2 - i) * b)"),
        ("pow(i * (k + 1 - i), 2)", "pow(i * (k + 2 - i), 2)"),
        ("F(36, 13)", "F(35, 13)"),
        ("F(40, 13)", "F(39, 13)"),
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
    cnt, top_sq = verify_core()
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
    print("HKO23 polydisc p-product verified:", cnt, "sq4:", top_sq, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
