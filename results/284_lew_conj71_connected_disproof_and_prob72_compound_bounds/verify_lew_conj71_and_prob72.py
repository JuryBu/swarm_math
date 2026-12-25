"""Independent exact verifier for Lew 2601.17575v1 Conj. 7.1 disproof & Prob. 7.2 bounds."""
import itertools
import os
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction as Q


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def compound(n, edges, k):
    sets = list(itertools.combinations(range(n), k))
    rows = []
    for s in sets:
        row = []
        for t in sets:
            dif = sorted(set(s).symmetric_difference(t))
            if not dif:
                val = -sum(not set(s).intersection(e) for e in edges)
            elif tuple(dif) in edges:
                i, j = dif
                val = 2 * (sum(i < h < j for h in s) % 2) - 1
            else:
                val = 0
            row.append(val)
        rows.append(row)
    return rows


def check_core():
    # Necklace connected K_{1,r}-free lower bound (incl. r=3, m>=5 paths)
    for r, m in itertools.product(range(3, 20), range(2, 15)):
        edges = divmod(m * r * (r - 1), 2)[0] - 1
        lower = edges - Q(2 * (m - 1), r) - Q((r - 1) * (m * (r - 1) + 1), 2)
        require(lower == (m - 1) * (Q(r - 1, 2) - Q(2, r)) - 1, "necklace_id")
        if (r == 3 and m >= 5) or (r == 4 and m >= 3) or r >= 5:
            require(lower > 0, "connected_counterexample")

    # Exhaustive ex(4, C4) = 4 across all 64 labeled 4-vertex graphs
    es4 = list(itertools.combinations(range(4), 2))
    ex4 = 0
    for bits in itertools.product((0, 1), repeat=6):
        es = {e for e, present in zip(es4, bits) if present}
        nb = [{b for b in range(4) if tuple(sorted((a, b))) in es} for a in range(4)]
        if all(len(nb[i] & nb[j]) <= 1 for i, j in es4):
            ex4 = max(ex4, len(es))
    require(ex4 == 4, "ex4_c4")

    # Exact integer Rayleigh witnesses for B_k(G) and (n-1)-duality
    paw = {(0, 1), (0, 2), (0, 3), (1, 2)}
    h3 = {(0, 1), (0, 2), (0, 3), (0, 4), (1, 4), (2, 3), (3, 4), (3, 5), (4, 5)}
    cases = [(4, paw, 2, Q(211, 100)), (5, paw | {(0, 4)}, 2, Q(531, 250)), (6, h3, 3, Q(331, 100))]
    for n, es, k, lim in cases:
        mat = compound(n, es, k)
        v = [1] + [0] * (len(mat) - 1)
        shift = n + len(es)
        for _ in range(140):
            v = [dot(row, v) + shift * t for row, t in zip(mat, v)]
        require(sum(dot(r, v) * t for r, t in zip(mat, v)) > lim * dot(v, v), "rayleigh_lb")
        dual = compound(n, es, n - 1)
        for i, row in enumerate(reversed(dual)):
            for j, val in enumerate(reversed(row)):
                require(val * pow(-1, i + j) == int(tuple(sorted((i, j))) in es), "duality")
    return ex4, len(cases)


MUTANTS = [
    ("2 * (sum(i < h < j for h in s) % 2) - 1", "0 * (sum(i < h < j for h in s) % 2) - 1"),
    ("not set(s).intersection(e)", "bool(set(s).intersection(e))"),
    ("Q(2 * (m - 1), r)", "Q(20 * (m - 1), r)"),
    ("Q(331, 100)", "Q(400, 100)"),
    ("len(nb[i] & nb[j]) <= 1", "len(nb[i] & nb[j]) <= 2"),
    ("pow(-1, i + j)", "pow(1, i + j)"),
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
    print("Lew Conj7.1 & Prob7.2 exact OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
