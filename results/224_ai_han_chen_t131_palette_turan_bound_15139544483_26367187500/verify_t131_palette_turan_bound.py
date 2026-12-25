"""Independent exact verifier for T_{1,3,1} finite-m out-degree-square Turan upper bound."""
import os
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction as Q


class Bad(Exception):
    pass


def ck(ok, msg):
    if not ok:
        raise Bad(msg)


def envelope(c):
    a = Q(3, 2) * (1 - c)
    b = Q(30, 7) * (Q(13, 15) - c)
    u1, u2 = Q(3, 5), Q(16, 25)
    intercept = Q(3, 4) * pow(1 - c, 2)
    lift = intercept - Q(15, 7) * pow(Q(13, 15) - c, 2)
    ck(0 < a < u1 < u2 < b < 1 and a < Q(8, 13), "Knots")
    ck(Q(3, 4) < pow(Q(13, 15), 2) and pow(3 - 2 * u2, 2) < 3, "Radicals")
    ck(lift >= 0, "Tangent lift")
    for u in (u1, u2):
        gap = intercept + c * u - (u * u + Q(3, 4) * pow(1 - u, 2))
        ck(gap >= 0, "Middle concavity gap")
    z = Q(19, 30)

    def sq(h, x, y):
        return h * Q(1, 3) * (x * x + x * y + y * y)

    return a, b, lift, sq(a, 1, c) + sq(b - a, c, c) + sq(1 - b, c, z)


def verify_core():
    old = envelope(Q(27, 40))
    new = envelope(Q(421, 625))
    ck(old == (Q(39, 80), Q(23, 28), Q(67, 134400), Q(993281, 1728000)), "Prior slope")
    ck(new == (Q(306, 625), Q(724, 875), Q(232, 8203125), Q(15139544483, 26367187500)), "Improved slope")
    ck(Q(9, 16) < new[3] < old[3] < Q(23, 40) < Q(7, 12), "Strict ordering")
    return old[3], new[3]


def mutations():
    return [
        ("Q(3, 2) * (1 - c)", "Q(2, 3) * (1 - c)"),
        ("Q(30, 7) * (Q(13, 15) - c)", "Q(29, 7) * (Q(13, 15) - c)"),
        ("lift = intercept -", "lift = intercept +"),
        ("x * x + x * y + y * y", "x * x - x * y + y * y"),
        ("Q(421, 625)", "Q(420, 625)"),
        ("Q(15139544483, 26367187500)", "Q(15139544482, 26367187500)"),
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
    old_val, new_val = verify_core()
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
    print("T131 Turan bound:", old_val, "->", new_val, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
