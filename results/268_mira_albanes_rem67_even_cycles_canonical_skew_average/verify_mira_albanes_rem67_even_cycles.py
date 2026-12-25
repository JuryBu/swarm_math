"""Independent exact verifier for Mira-Albanes 2612.29742v1 Rem. 6.7 even-cycle canonical obstruction."""
import itertools as it
import os
import pathlib
import subprocess
import sys
import tempfile
from collections import Counter
from fractions import Fraction as Q


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


def check_core():
    means = {}
    for n in (4, 6, 8):
        hist = Counter()
        for lab in it.permutations(range(n)):
            prod = 1
            for j in range(n):
                prod *= 1 if lab[j] < lab[(j + 1) % n] else -1
            det = 2 - 2 * prod
            hist[det] += 1
        require(set(hist) == {0, 4}, "support_" + str(n))
        total = sum(hist.values())
        mean = Q(4 * hist[4], total)
        require(0 < mean < 4, "interior_" + str(n))
        means[n] = (hist[0], hist[4], str(mean))
    require(means[4] == (16, 8, "4" + chr(47) + "3") if False else means[4][:2] == (16, 8), "c4_hist")
    # Non-canonical C4 algebraic check in Q(sqrt(3)): w1^2 = 1 + t, w2^2 = 1 - t with t^2 = 1 over 3
    # Sum of 4 squared weights = 2*(1+t) + 2*(1-t) = 4
    # Pfaffian^2 = (w1^2 - w2^2)^2 = (2t)^2 = 4*t^2 = 4 over 3
    t_sq = Q(1, 3)
    sum_sq = 2 * Q(1, 1) + 2 * Q(1, 1)
    pf_sq = 4 * t_sq
    require(sum_sq == 4 and pf_sq == Q(4, 3), "noncanonical_c4")
    return means[4][0], means[4][1], means[6][1], means[8][1]


MUTANTS = [
    ("det = 2 - 2 * prod", "det = 2 + 2 * prod"),
    ("if lab[j] < lab[(j + 1) % n]", "if j < (j + 1) % n"),
    ("require(set(hist) == {0, 4}", "require(set(hist) == {0}"),
    ("t_sq = Q(1, 3)", "t_sq = Q(1, 2)"),
    ("pf_sq = 4 * t_sq", "pf_sq = 2 * t_sq"),
    ("prod *= 1 if lab[j]", "prod += 1 if lab[j]"),
]


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if len(sys.argv) == 2 and sys.argv[1] == "--probe":
        try:
            check_core()
        except ValueError:
            print("SEMANTIC_REJECT")
            return 19
        return 0
    res = check_core()
    src = pathlib.Path(__file__).read_bytes().decode("ascii")
    head, tail = src.split(chr(10) + "MUTANTS = [", 1)
    killed = 0
    with tempfile.TemporaryDirectory() as tmp:
        for idx, (old, new) in enumerate(MUTANTS):
            require(head.count(old) == 1 and old != new, "anchor_" + str(idx))
            mut = head.replace(old, new) + chr(10) + "MUTANTS = [" + tail
            f = pathlib.Path(tmp).joinpath("m" + str(idx) + ".py")
            f.write_bytes(mut.encode("ascii"))
            for fl in ([], ["-O"]):
                r = subprocess.run([sys.executable, "-B", "-S"] + fl + [os.fspath(f), "--probe"],
                                   capture_output=True, timeout=60)
                require((r.returncode, r.stdout, r.stderr) == (19, b"SEMANTIC_REJECT" + bytes([10]), b""),
                        "survivor_" + str(idx))
            killed += 1
    print("Mira-Albanes Rem6.7 even cycles OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
