"""Independent exact verifier for Mira-Albanes 2612.29742v1 Remark 6.10 unicyclic polynomial deck."""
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


def qint(a, b):
    q, r = divmod(a, b)
    ck(r == 0, "Exact integer division")
    return q


def match_count(edges, k):
    if k < 0:
        return 0
    return sum(len(set(sum((list(e) for e in m), []))) == 2 * k for m in itertools.combinations(edges, k))


def cycle_weight(g):
    acc = 0
    for z in itertools.permutations(range(g)):
        desc = sum(z[j] > z[(j + 1) % g] for j in range(g))
        acc -= 2 * pow(-1, desc)
    return F(acc, math.factorial(g))


def verify_core():
    checked = 0
    for g, want_c in ((4, F(-2, 3)), (6, F(4, 15))):
        c = cycle_weight(g)
        ck(c == want_c and abs(c) < 1, "Exact even cycle weight")
        base = [(i, (i + 1) % g) for i in range(g)]
        for i, j in ((0, 1), (0, g), (2, 2), (0, 2)):
            ed = base + [(i, g), (j, g + 1)]
            vs = set(range(g + 2))

            def coeff(w, k):
                ee = [e for e in ed if set(e) <= w]
                val = match_count(ee, k)
                if set(range(g)) <= w:
                    rr = [e for e in ee if min(e) >= g]
                    val += c * match_count(rr, k - qint(g, 2))
                return val

            m = qint(g + 2, 2)
            alpha = coeff(vs, m)
            if j == g:
                ck(alpha == 2 + c, "Perfectly matched forest gives 2+c")
            deck_vals = [coeff(vs - {v}, m - 1) for v in vs]
            ck(alpha == min(deck_vals), "Leaf-neighbor minimum reconstruction formula")
            checked += 1
    return checked, str(cycle_weight(4)), str(cycle_weight(6))


def mutations():
    return [
        ("acc -= 2 * pow(-1, desc)", "acc += 2 * pow(-1, desc)"),
        ("val += c * match_count", "val -= c * match_count"),
        ("alpha == 2 + c", "alpha == 2 - c"),
        ("alpha == min(deck_vals)", "alpha == max(deck_vals)"),
        ("k - qint(g, 2)", "k - qint(g, 2) - 1"),
        ("F(4, 15)", "F(4, 13)"),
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
    print("Mira-Albanes Rem6.10 unicyclic deck cert:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
