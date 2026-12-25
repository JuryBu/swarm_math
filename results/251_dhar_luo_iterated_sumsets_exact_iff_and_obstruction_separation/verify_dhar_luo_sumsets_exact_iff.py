"""Independent exact verifier for Dhar-Luo 2510.08857v1 exact iff and obstruction separation."""
import itertools
import math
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


def sumset_sizes(p, a, steps):
    n = len(a)
    zero = (0,) * n
    moves = [tuple(int(i == j) for j in range(n)) for i in range(n)] + [a]
    reached = {zero}
    sizes = [1]
    for _ in range(steps):
        reached |= {tuple((x + y) % p for x, y in zip(v, step)) for v in reached for step in moves}
        sizes.append(len(reached))
    return sizes


def verify_core():
    checked = 0
    for p, n in ((3, 2), (3, 3), (5, 2)):
        steps = (n - 1) * (p - 1)
        full = pow(p, n)
        for a in itertools.product(range(p), repeat=n):
            supp = sum(v != 0 for v in a)
            rank_q = supp - int(sum(a) % p == 1)
            covered = sumset_sizes(p, a, steps)[-1] == full
            ck(covered == (rank_q >= 2), "Exact iff coverage vs rank(Q)>=2")
            checked += 1
    sep = sumset_sizes(3, (1, 1, 1, 2), 5)
    ck(sep == [1, 6, 21, 50, 81, 81], "Separation counterexample n=4 p=3 covers in 4 < 6 steps")
    for p in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47):
        half, r = divmod(p - 1, 2)
        ck(r == 0 and math.comb(p - 1, half) % p != 0, "Odd-prime binomial nonvanishing")
    return checked, sep


def mutations():
    return [
        ("(n - 1) * (p - 1)", "(n - 1) * (p - 1) - 1"),
        ("sum(a) % p == 1", "sum(a) % p == 0"),
        ("rank_q >= 2", "rank_q >= 1"),
        ("(1, 1, 1, 2)", "(1, 1, 1, 0)"),
        ("[1, 6, 21, 50, 81, 81]", "[1, 6, 21, 50, 80, 81]"),
        ("math.comb(p - 1, half)", "math.comb(p, half)"),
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
    print("Dhar-Luo sumset exact iff checked_sep:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
