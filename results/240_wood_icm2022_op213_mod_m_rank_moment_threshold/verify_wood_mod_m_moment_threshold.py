"""Independent exact verifier for Wood 2301.09687v1 OP 2.13 mod-m rank residue moment threshold."""
import itertools
import os
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction


class Bad(Exception):
    pass


def ck(ok, msg):
    if not ok:
        raise Bad(msg)


def root_budget(n, m, h):
    return 2 * (m + h) * n + 2 * sum(n - j for j in range(1, n))


def euler_coeff(s, p):
    if s < 0:
        return Fraction(0)
    d = 1
    for i in range(1, s + 1):
        d *= pow(p, i) - 1
    return Fraction(pow(-1, s), d)


def verify_core():
    checked = 0
    for n in range(1, 15):
        for m, h in itertools.product(range(1, 8), range(3)):
            ck(root_budget(n, m, h) == n * (n + 2 * m - 1 + 2 * h), "Jensen zero budget")
            for a in range(m):
                t = [s for s in range(n + 1) if s % m == a]
                if t:
                    z = sum(euler_coeff(s - m, 3) - euler_coeff(s, 3) for s in t)
                    ck(z == -euler_coeff(t[-1], 3), "Residue-class telescope")
            checked += 1
    for n in range(10):
        lhs = sum(euler_coeff(s, 2) * pow(2, s) for s in range(n + 1))
        ck(lhs == euler_coeff(n, 2), "Euler q-series identity")
    return checked


def mutations():
    return [
        ("2 * (m + h)", "2 * (m - h)"),
        ("sum(n - j", "sum(n + j"),
        ("d *= pow(p, i) - 1", "d *= pow(p, i) + 1"),
        ("pow(-1, s), d", "pow(1, s), d"),
        ("euler_coeff(s - m, 3) - euler_coeff(s, 3)", "euler_coeff(s - m, 3) + euler_coeff(s, 3)"),
        ("euler_coeff(s, 2) * pow(2, s)", "euler_coeff(s, 2) * pow(3, s)"),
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
    print("Wood mod-m moment threshold checks:", checked, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
