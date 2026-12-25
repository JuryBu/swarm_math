"""Independent exact verifier for BCGS 2606.13928v1 Sec. 5 quantum isomorphism QP(A) channel & 10->4 witness."""
import itertools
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


def perm_vec(p):
    return [int(p[i] == j) for i, j in itertools.product(range(len(p)), repeat=2)]


def average(m, n):
    out = [F(0)] * (n * n)
    for x, y in itertools.product((0, 1), repeat=2):
        perm = [x, 1 - x, 2 + y, 3 - y] + list(range(4, n))
        for a, b in itertools.product(range(n), repeat=2):
            idx = n * perm[a] + perm[b]
            out[n * a + b] += F(m[idx], 4)
    return out


def rank_q(matrix):
    rows = [list(map(F, r)) for r in matrix]
    piv = 0
    for j in range(len(rows[0])):
        z = next((z for z in range(piv, len(rows)) if rows[z][j]), None)
        if z is None:
            continue
        rows[piv], rows[z] = rows[z], rows[piv]
        for z in range(piv + 1, len(rows)):
            rat = rows[z][j] * pow(rows[piv][j], -1)
            rows[z] = [x - rat * y for x, y in zip(rows[z], rows[piv])]
        piv += 1
    return piv


def matmul(a, b):
    n = len(a)
    return [[sum(a[i][k] * b[k][j] for k in range(n)) for j in range(n)] for i in range(n)]


def trace2(a, b):
    v = matmul(a, b)
    return F(v[0][0] + v[1][1], 2)


def verify_core():
    i2 = [[1, 0], [0, 1]]
    p = [[1, 0], [0, 0]]
    q = [[F(1, 2), F(1, 2)], [F(1, 2), F(1, 2)]]
    comp = lambda a: [[i2[i][j] - a[i][j] for j in range(2)] for i in range(2)]
    ck(matmul(p, q) != matmul(q, p), "Noncommuting projections")
    for a, b in itertools.product([p, comp(p)], [q, comp(q)]):
        ck(trace2(a, b) == F(1, 4), "Cross-block trace 1:4")
    zero = [[0, 0], [0, 0]]
    ranks = []
    for n in (4, 5):
        v = [[zero for _ in range(n)] for _ in range(n)]
        for start, proj in [(0, p), (2, q)]:
            v[start][start] = v[start + 1][start + 1] = proj
            v[start][start + 1] = v[start + 1][start] = comp(proj)
        if n == 5:
            v[4][4] = i2
        for u, w in itertools.product(range(n), repeat=2):
            m = [int(t == u * n + w) for t in range(n * n)]
            exact = [trace2(v[u][a], v[w][b]) for a, b in itertools.product(range(n), repeat=2)]
            ck(exact == average(m, n), "Tracial channel equals 4-group average")
        basis = [perm_vec(list(t) + list(range(4, n))) for t in itertools.permutations(range(4))]
        imgs = [average(vec, n) for vec in basis]
        r_in, r_out = rank_q(basis), rank_q(imgs)
        ck(r_in == 10 and r_out == 4, "Commutant and image ranks 10 -> 4")
        ck(all(average(vec, n) == vec and vec[2] == vec[3] for vec in imgs), "Idempotent projection")
        orig = perm_vec([2, 3, 0, 1] + list(range(4, n)))
        ck(orig[2:4] == [1, 0] and average(orig, n)[2:4] == [F(1, 2)] * 2, "Omitted classical automorphism")
        ranks.append((n, r_in, r_out))
    return ranks


def mutations():
    return [
        ("2 + y, 3 - y", "2 + x, 3 - x"),
        ("F(m[idx], 4)", "F(m[idx], 3)"),
        ("v[0][0] + v[1][1], 2", "v[0][0] + v[1][1], 4"),
        ("x - rat * y for x, y", "x + rat * y for x, y"),
        ("perm = [x, 1 - x", "perm = [x, x"),
        ("r_in == 10 and r_out == 4", "r_in == 11 and r_out == 4"),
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
    ranks = verify_core()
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
    print("BCGS quantum iso QP(A) ranks:", ranks, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
