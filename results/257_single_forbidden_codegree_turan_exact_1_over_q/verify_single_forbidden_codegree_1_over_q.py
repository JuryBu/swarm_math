"""Independent exact verifier for single-forbidden codegree density 1_over_Q (k>=5, gcd(k,Q)>1) and (4,6) wall."""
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


def phi(vec, p):
    ones = sum(x % p == 1 for x in vec)
    zeros = sum(x % p == 0 for x in vec)
    return 1 if (ones == 1 and zeros == len(vec) - 1) else 0


def verify_core():
    for p, k in ((2, 6), (3, 6), (5, 5), (7, 7)):
        vals = {}
        for a, b in itertools.product((0, 1), repeat=2):
            vec = (a, (-a) % p, b, (-b) % p, 1) + (0,) * (k - 5)
            ck(sum(vec) % p == 1, "Primary sum 1")
            vals[a, b] = phi(vec, p)
        defect = vals[0, 0] - vals[1, 0] - vals[0, 1] + vals[1, 1]
        ck(defect == 1, "Unit four-corner defect")

    p, q, k = 2, 3, 6
    labels = [(i, t) for i in range(p) for t in range(q)]
    comp_count = 0
    for pref in itertools.product(labels, repeat=k - 1):
        si = sum(x[0] for x in pref) % p
        st = sum(x[1] for x in pref) % q
        i_last = (1 - si) % p
        target_phi = phi(tuple(x[0] for x in pref) + (i_last,), p)
        t_last = (target_phi - st) % q
        matches = [
            lb for lb in labels
            if (si + lb[0]) % p == 1
            and (st + lb[1]) % q == phi(tuple(x[0] for x in pref) + (lb[0],), p)
        ]
        ck(matches == [(i_last, t_last)], "Unique completion")
        comp_count += 1
    ck(comp_count == pow(6, 5), "All 7776 prefixes checked")

    sym_sq = []
    for rows in itertools.product(itertools.permutations(range(3)), repeat=3):
        if all(len({rows[r][c] for r in range(3)}) == 3 for c in range(3)):
            if all(rows[r][c] == rows[c][r] for r in range(3) for c in range(3)):
                sym_sq.append(rows)
    ck(len(sym_sq) == 6, "Exactly 6 symmetric order-3 Latin squares")
    cubes = []
    for perm in itertools.permutations(range(3)):
        cube = [[[perm[(x + y + z) % 3] for z in range(3)] for y in range(3)] for x in range(3)]
        cubes.append(cube)
    pairs = 0
    for ca, cb in itertools.product(cubes, repeat=2):
        b_fix = ca[0][0][0]
        a_fix = cb[0][0][0]
        ck(ca[a_fix][a_fix][a_fix] == b_fix and cb[b_fix][b_fix][b_fix] == a_fix, "Forced 2-element closed box")
        pairs += 1
    ck(pairs == 36, "All 36 Latin cube pairs closed on {a,b}")
    return comp_count, len(sym_sq), pairs


def mutations():
    return [
        ("ones == 1 and zeros == len(vec) - 1", "ones >= 1"),
        ("i_last = (1 - si) % p", "i_last = (2 - si) % p"),
        ("t_last = (target_phi - st) % q", "t_last = (target_phi + st) % q"),
        ("vals[0, 0] - vals[1, 0] - vals[0, 1] + vals[1, 1]", "vals[1, 0] - vals[0, 0] - vals[0, 1] + vals[1, 1]"),
        ("perm[(x + y + z) % 3]", "perm[(x + y) % 3]"),
        ("len(sym_sq) == 6", "len(sym_sq) == 8"),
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
    print("Single-forbidden codegree 1_over_Q cert:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
