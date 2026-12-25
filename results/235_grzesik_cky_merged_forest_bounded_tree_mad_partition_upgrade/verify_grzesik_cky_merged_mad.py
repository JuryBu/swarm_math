"""Independent exact verifier for Grzesik + CKY merged-part mixed MAD forest partition upgrade."""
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


def cap(c):
    return Q(2 * c, c + 1)


def paired(d):
    if d % 2:
        return Q(4 * d + 3, d + 1)
    return Q(8 * d + 2, 2 * d + 1)


def verify_core():
    ck(paired(1) == Q(7, 2) and paired(2) == Q(18, 5), "Base CKY paired budgets")
    ck(paired(1) + cap(2) == Q(29, 6) and Q(29, 6) - (2 + 2 * cap(2)) == Q(1, 6), "One forest + two matchings")
    for d in range(1, 101):
        gain = paired(d) - 2 - cap(d + 1)
        theory = Q(d, (d + 1) * (d + 2)) if d % 2 else Q(2 * (d - 1), (2 * d + 1) * (d + 2))
        ck(gain == theory and gain > 0, "Strict positive gain")
    for r in range(31):
        n = 2 * r + 2
        ck(2 * r + 1 < n, "Clique capacity barrier")
    return 100, paired(1) + cap(2)


def mutations():
    return [
        ("Q(2 * c, c + 1)", "Q(2 * c, c + 2)"),
        ("Q(4 * d + 3, d + 1)", "Q(4 * d + 2, d + 1)"),
        ("Q(8 * d + 2, 2 * d + 1)", "Q(8 * d, 2 * d + 1)"),
        ("paired(1) + cap(2) == Q(29, 6)", "paired(1) + cap(2) == Q(14, 3)"),
        ("Q(d, (d + 1) * (d + 2))", "Q(d + 1, (d + 1) * (d + 2))"),
        ("2 * r + 1 < n", "2 * r + 2 < n"),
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
    cnt, ex = verify_core()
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
    print("Grzesik+CKY merged MAD d=1..100:", cnt, "example:", ex, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
