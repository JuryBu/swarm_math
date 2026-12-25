"""Independent exact verifier for Saha 2603.14048v1 Q2.15 hypergraph Seidel energy monotonicity."""
import itertools
import math
import os
import pathlib
import subprocess
import sys
import tempfile


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


def exact(a, b):
    c, r = divmod(a, b)
    require(r == 0, "inexact")
    return c


def pd(a):
    b = [row[:] for row in a]
    den = 1
    for k in range(len(b)):
        piv = b[k][k]
        if piv <= 0:
            return False
        for i in range(k + 1, len(b)):
            for j in range(k + 1, len(b)):
                b[i][j] = exact(piv * b[i][j] - b[i][k] * b[k][j], den)
        den = piv
    return True


def seidel(n, cut, k):
    ed = [e for e in itertools.combinations(range(n), k) if e[0] < cut <= e[-1]]
    mat = [[0 if i == j else 2 * sum(i in e and j in e for e in ed) - 1 for j in range(n)] for i in range(n)]
    return ed, mat


def remove_edge(mat, e):
    return [[z - 2 * int(i != j and i in e and j in e) for j, z in enumerate(row)] for i, row in enumerate(mat)]


def neg_on_hyperplane(mat):
    n = len(mat)
    # Basis b_i = e_i - e_0 for i=1..n-1; check -b_i^T M b_j is positive definite
    gram = [[mat[i][0] + mat[0][j] - mat[i][j] - mat[0][0] for j in range(1, n)] for i in range(1, n)]
    return pd(gram)


def check_core():
    checked = 0
    for n in range(4, 9):
        for k in range(4, n + 1):
            for cut in range(1, n):
                edges, mat = seidel(n, cut, k)
                require(len(edges) == math.comb(n, k) - math.comb(cut, k) - math.comb(n - cut, k), "edge_cnt")
                reps = {next(y for y in edges if sum(v < cut for v in y) == s)
                        for s in {sum(v < cut for v in y) for y in edges}}
                for e in reps:
                    b = remove_edge(mat, e)
                    if n == k:
                        require(b == [[-v for v in row] for row in mat], "nk_flip")
                    else:
                        require(neg_on_hyperplane(mat) and neg_on_hyperplane(b), "inertia")
                        require(min(b[i][j] for i, j in itertools.combinations(range(n), 2)) >= 1, "pos_offdiag")
                        require(sum(map(sum, mat)) - sum(map(sum, b)) == 2 * k * (k - 1), "entry_drop")
                        disj = next((y for y in edges if not set(e).intersection(y)), None)
                        if disj is not None:
                            require(neg_on_hyperplane(remove_edge(b, disj)), "disjoint_two")
                    checked += 1
    return checked


MUTANTS = [
    ("2 * sum(i in e and j in e for e in ed) - 1", "sum(i in e and j in e for e in ed) - 1"),
    ("z - 2 * int(i != j and i in e and j in e)", "z - int(i != j and i in e and j in e)"),
    ("if e[0] < cut <= e[-1]", "if e[0] <= cut <= e[-1]"),
    ("2 * k * (k - 1)", "2 * k * k"),
    ("if piv <= 0:", "if piv >= 0:"),
    ("mat[i][0] + mat[0][j] - mat[i][j] - mat[0][0]", "mat[i][0] + mat[0][j] + mat[i][j] - mat[0][0]"),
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
    print("Saha Q2.15 hypergraph Seidel energy OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
