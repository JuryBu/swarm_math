"""Independent exact verifier for Albanese et al. 2612.38577v1 eq.(10) cutoff witness."""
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


def verify_core():
    checked = 0
    for h in range(4, 151):
        a, c = 1, 2

        def d(i, z):
            return a if i <= a else c if i <= c else z

        x = int(d(3, h) > 3) - int(d(3, 3) > 3)
        weight = Q(1, d(3, h)) + Q(1, d(3, 3))
        ck(x == 1 and 3 * weight == 1 + Q(3, h) and 3 * weight > 1, "Cutoff coefficient 3")
        if h == 7:
            ck(2 * weight == Q(20, 21) and 2 * weight < 1, "Lower coefficient 2 fails at h=7")
        checked += 1
    return checked, Q(20, 21)


def mutations():
    return [
        ("c if i <= c else z", "c if i <= c + 1 else z"),
        ("int(d(3, h) > 3) -", "int(d(3, h) < 3) -"),
        ("Q(1, d(3, h)) +", "Q(1, d(3, h)) -"),
        ("3 * weight == 1 + Q(3, h)", "3 * weight == 1 + Q(2, h)"),
        ("2 * weight == Q(20, 21)", "2 * weight == Q(21, 21)"),
        ("a, c = 1, 2", "a, c = 1, 3"),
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
    checked, sharp = verify_core()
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
    print("Albanese cutoff verified h=4..150:", checked, "h7_2w:", sharp, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
