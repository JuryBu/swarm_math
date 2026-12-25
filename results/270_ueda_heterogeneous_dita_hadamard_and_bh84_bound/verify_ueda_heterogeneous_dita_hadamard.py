"""Independent exact verifier for Ueda 2609.39677v1 heterogeneous Dita bound & BH(8,4) audit."""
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


def energy_mod4(rows):
    return sum(
        pow(sum(1 if (x - y) % 2 == 0 else -1 for x, y in zip(r1, r2)), 2)
        for i, r1 in enumerate(rows) for j, r2 in enumerate(rows) if i != j
    )


def check_core():
    # Heterogeneous order-8 matrix with two distinct order-4 blocks b0 (F4) and b1 (real H4)
    b0 = ((0, 0, 0, 0), (0, 1, 2, 3), (0, 2, 0, 2), (0, 3, 2, 1))
    b1 = ((0, 0, 0, 0), (0, 2, 0, 2), (0, 0, 2, 2), (0, 2, 2, 0))
    h_mat = tuple(
        tuple((2 * a * c + (b0, b1)[c][b][d]) % 4 for c, d in it.product(range(2), range(4)))
        for a, b in it.product(range(2), range(4))
    )
    e_h = energy_mod4(h_mat)
    e_b0 = energy_mod4(b0)
    e_b1 = energy_mod4(b1)
    require(e_b0 == 64 and e_b1 == 192 and e_h >= 4 * (e_b0 + e_b1), "block_energy_ineq")
    delta_h = Q(5, 16) + Q(e_h, 8192)
    delta_b0 = Q(1, 8) + Q(e_b0, 512)
    delta_b1 = Q(1, 8) + Q(e_b1, 512)
    rhs = Q(1, 4) + Q(1, 4) * (delta_b0 + delta_b1)
    require(delta_h >= rhs and rhs >= Q(3, 8), "dita_delta_bound")

    # Exact F8 discrepancy = 3 over 8
    f8_energy = sum(64 for i, j in it.product(range(8), repeat=2) if i != j and 2 * (i - j) % 8 == 0)
    require(f8_energy == 512 and Q(5, 16) + Q(f8_energy, 8192) == Q(3, 8), "f8_exact")

    # Independent finite verification of BH(8,4) Z4-difference graph (max 4 rows, Lampio 2015)
    second = (0, 0, 1, 1, 2, 2, 3, 3)

    def agree(a, b):
        res = Counter((x - y) % 4 for x, y in zip(a, b))
        return all(res[t] == 2 for t in range(4))

    rows = sorted({(0,) + v for v in it.permutations(second[1:]) if agree((0,) + v, second)})
    adj = [{j for j in range(i + 1, len(rows)) if agree(row, rows[j])} for i, row in enumerate(rows)]
    require(len(rows) == 80 and sum(map(len, adj)) == 352, "bh84_graph")
    require(not any(adj[i] & adj[j] for i in range(len(rows)) for j in adj[i]), "triangle_free")
    return e_h, e_b0, e_b1, len(rows)


MUTANTS = [
    ("(x - y) % 4", "(x + y) % 4"),
    ("2 * (i - j) % 8 == 0", "3 * (i - j) % 8 == 0"),
    ("e_h >= 4 * (e_b0 + e_b1)", "e_h >= 12 * (e_b0 + e_b1)"),
    ("sum(1 if (x - y) % 2 == 0 else -1", "sum(1 if (x - y) % 2 == 0 else 0"),
    ("len(rows) == 80", "len(rows) == 81"),
    ("rhs >= Q(3, 8)", "rhs >= Q(7, 8)"),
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
    print("Ueda heterogeneous Dita Hadamard OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
