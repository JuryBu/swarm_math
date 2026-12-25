"""Independent exact verifier for Liu-Wei-Xu 2612.38730v1 Witten 6-spin TRR rational slices."""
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


def primary_6spin(labels):
    n = len(labels)
    if n < 3 or sum(labels) != 4 + 6 * (n - 3):
        return F(0)
    weights = {0: 1}
    for lab in labels:
        t = 4 - lab
        nxt = {}
        for h, mult in weights.items():
            for nh in range(abs(h - t), h + t + 1, 2):
                nxt[nh] = nxt.get(nh, 0) + mult
        weights = nxt
    inv_mult = weights.get(0, 0)
    return F(math.factorial(n - 3) * inv_mult, pow(6, n - 3))


def build_trr_evaluator():
    memo = {}

    def corr(items):
        key = tuple(sorted(items))
        if key in memo:
            return memo[key]
        n = len(key)
        if n < 3:
            return F(0)
        tot_d = sum(d for _, d in key)
        if tot_d == 0:
            val = primary_6spin([a for a, _ in key])
            memo[key] = val
            return val
        # Pick first item with positive descendant degree
        idx = next(i for i, (_, d) in enumerate(key) if d > 0)
        ai, di = key[idx]
        rest = [key[m] for m in range(n) if m != idx]
        j_item, k_item = rest[0], rest[1]
        tail = rest[2:]
        total = F(0)
        for mask in range(1 << len(tail)):
            left_sub = [(ai, di - 1)]
            right_sub = [j_item, k_item]
            for b, item in enumerate(tail):
                if (mask >> b) & 1:
                    left_sub.append(item)
                else:
                    right_sub.append(item)
            if len(left_sub) < 2:
                continue
            for mu in range(5):
                lv = corr(left_sub + [(mu, 0)])
                if lv:
                    rv = corr(right_sub + [(4 - mu, 0)])
                    if rv:
                        total += lv * rv
        memo[key] = total
        return total

    return corr


def verify_core():
    corr = build_trr_evaluator()
    ck(primary_6spin((4, 4, 3, 3, 2)) == F(1, 18), "Primary (4,4,3,3,2)=1_over_18")
    ck(primary_6spin((4, 4, 4, 3, 1)) == F(0), "Primary (4,4,4,3,1)=0")
    ck(primary_6spin((4, 4, 4, 2, 2)) == F(1, 18), "Primary (4,4,4,2,2)=1_over_18")
    ck(primary_6spin((4, 3, 3, 3, 3)) == F(1, 9), "Primary (4,3,3,3,3)=1_over_9")

    expected = {
        (0, 3, 3, 3, 3): (F(1, 3), F(4, 9), F(1, 9)),
        (1, 1, 3, 3, 4): (F(1, 6), F(2, 9), F(1, 18)),
        (1, 2, 2, 3, 4): (F(5, 18), F(1, 3), F(1, 12)),
        (1, 2, 3, 3, 3): (F(7, 18), F(4, 9), F(1, 9)),
        (2, 2, 2, 2, 4): (F(1, 3), F(1, 3), F(1, 12)),
        (2, 2, 2, 3, 3): (F(1, 2), F(2, 3), F(1, 6)),
        (0, 0, 4, 4, 4): (F(0), F(0), F(0)),
        (0, 1, 3, 4, 4): (F(0), F(0), F(0)),
        (0, 2, 2, 4, 4): (F(1, 6), F(2, 9), F(1, 18)),
        (0, 2, 3, 3, 4): (F(1, 6), F(2, 9), F(1, 18)),
        (1, 1, 2, 4, 4): (F(1, 6), F(2, 9), F(1, 18)),
    }
    all_tuples = [t for t in itertools.combinations_with_replacement(range(5), 5) if sum(t) == 12]
    ck(len(all_tuples) == 11, "Exactly 11 sorted label 5-tuples summing to 12")
    eq_hits = []
    for tup in all_tuples:
        prim = [(x, 0) for x in tup]
        a0 = corr([(4, 0), (0, 2)] + prim)
        a1 = corr([(4, 1), (0, 1)] + prim)
        a2 = corr([(4, 2), (0, 0)] + prim)
        ck((a0, a1, a2) == expected[tup], "Exact TRR triple")
        ck(a1 >= a0, "Balancing inequality A1 >= A0")
        if a0 > 0:
            ck(a1 * a1 > a0 * a2, "Strict log-concavity A1^2 > A0 A2")
            if a1 == a0:
                eq_hits.append(tup)
    ck(eq_hits == [(2, 2, 2, 2, 4)], "Unique nonzero balancing equality (2,2,2,2,4)")
    return len(all_tuples), eq_hits[0]


def mutations():
    return [
        ("t = 4 - lab", "t = 3 - lab"),
        ("range(abs(h - t), h + t + 1, 2)", "range(abs(h - t), h + t + 1, 1)"),
        ("right_sub + [(4 - mu, 0)]", "right_sub + [(mu, 0)]"),
        ("pow(6, n - 3)", "pow(5, n - 3)"),
        ("sum(labels) != 4 + 6 * (n - 3)", "sum(labels) != 5 + 6 * (n - 3)"),
        ("[(2, 2, 2, 2, 4)]", "[(2, 2, 2, 3, 3)]"),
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
    print("Witten 6-spin TRR slices_eq:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
