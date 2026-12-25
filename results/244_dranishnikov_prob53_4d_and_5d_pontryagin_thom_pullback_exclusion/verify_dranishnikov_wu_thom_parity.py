"""Independent exact verifier for Dranishnikov 2612.41366v1 Problem 5.3 Wu-Thom & Freudenthal checks."""
import itertools
import os
import pathlib
import subprocess
import sys
import tempfile


class Bad(Exception):
    pass


def ck(ok, msg):
    if not ok:
        raise Bad(msg)


def wu(a, b, c, x, y):
    sq = a * x * x + 2 * b * x * y + c * y * y
    char = a * x + c * y
    return (sq + char) % 2


def freudenthal_check(dim_e, dim_a, target_sphere):
    # [K, S^n] -> pi_s^n(K) is bijective for dim K <= 2n - 2, surjective for dim K <= 2n - 1.
    return dim_e <= 2 * target_sphere - 2 and dim_a <= 2 * target_sphere - 2


def verify_core():
    checked = 0
    for a, b, c, x, y in itertools.product(range(-1, 3), repeat=5):
        ck(wu(a, b, c, x, y) == 0, "Mod-2 Wu characteristic pairing")
        if x % 2:
            ck((a * x + c * y + x) % 2 != (a * x + c * y) % 2, "Non-characteristic negative control")
        checked += 1
    ck(freudenthal_check(3, 4, 3), "Freudenthal range for (E', A) -> S^3")
    ck(not freudenthal_check(5, 4, 3), "Freudenthal boundary tightness")
    return checked


def mutations():
    return [
        ("char = a * x + c * y", "char = a * x + b * y"),
        ("2 * b * x * y + c * y * y", "b * x * y + c * y * y"),
        ("(sq + char) % 2", "(sq + char + 1) % 2"),
        ("2 * target_sphere - 2 and", "2 * target_sphere - 4 and"),
        ("dim_a <= 2 * target_sphere - 2", "dim_a <= 2 * target_sphere - 3"),
        ("a * x * x + 2", "a * x * y + 2"),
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
    print("Dranishnikov Wu-Thom parity checks:", checked, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
