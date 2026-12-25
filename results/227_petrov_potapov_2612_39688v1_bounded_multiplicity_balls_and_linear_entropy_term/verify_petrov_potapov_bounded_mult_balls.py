"""Independent exact verifier for Petrov-Potapov 2612.39688v1 bounded-multiplicity metric balls."""
import itertools as it
import math
import os
import pathlib
import subprocess
import sys
import tempfile
from collections import Counter


class Bad(Exception):
    pass


def ck(ok, msg):
    if not ok:
        raise Bad(msg)


def ce(n, k):
    return divmod(n + k - 1, k)[0]


def fball(n, k):
    if n == 1:
        return 1
    p = divmod(n, 2)[0]
    q = n - p
    return fball(p, k) + fball(q, k) + ce(p, k) + ce(q, k) - 1


def metrics(n, k):
    if n == 1:
        return [[0]]
    p = divmod(n, 2)[0]
    q = n - p
    a_mat, c_mat = metrics(p, k), metrics(q, k)
    mat = [[0 for _ in range(n)] for _ in range(n)]
    height = max(max(map(max, a_mat)), max(map(max, c_mat))) + 1
    for i, j in it.combinations(range(n), 2):
        if j < p:
            z = a_mat[i][j]
        elif i >= p:
            z = c_mat[i - p][j - p]
        else:
            z = height + divmod(i, k)[0] * ce(q, k) + divmod(j - p, k)[0]
        mat[i][j] = mat[j][i] = z
    return mat


def ball_family(mat, k):
    fam = set()
    for i, row in enumerate(mat):
        if max(Counter(z for j, z in enumerate(row) if j != i).values(), default=0) > k:
            return None
        for rad in set(row):
            fam.add(sum(1 << j for j, z in enumerate(row) if z <= rad))
    ck(0 not in fam and (1 << len(mat)) - 1 in fam, "Extreme balls")
    return len(fam)


def verify_core():
    for k in range(1, 6):
        for n in range(1, 25):
            mat = metrics(n, k)
            h_max = max(map(max, mat)) + 1
            ck(all(0 < mat[i][j] < h_max for i, j in it.combinations(range(n), 2)), "Strict metric order")
            ck(ball_family(mat, k) == fball(n, k), "Recursive ball count")
    for m in range(1, 11):
        ck(fball(1 << m, 2) == (m + 1) * (1 << (m - 1)) + 1, "Binary power formula")
    ck(pow(3, 5) < pow(2, 8), "Entropy certificate 3^5 < 2^8")
    for n in range(2, 13):
        for code in range(1, 1 << (n - 1)):
            cuts = [0] + [i for i in range(1, n) if code & (1 << (i - 1))] + [n]
            ns = [v - u for u, v in zip(cuts, cuts[1:])]
            j_cnt = ns.count(1)
            for s in range(n, n + 3):
                slack = j_cnt * ((s - 1) % 2)
                power = 5 * ((len(ns) - 1) * s + slack) - j_cnt
                ck(pow(2, power) * math.prod(pow(h, 5 * h) for h in ns) >= pow(n, 5 * n), "Integer entropy charge")
    edges = tuple(it.combinations(range(4), 2))
    tally = Counter()
    total = 0
    for h in range(1, 7):
        for x in it.product(range(1, h + 1), repeat=6):
            if len(set(x)) != h:
                continue
            total += 1
            mat = [[0] * 4 for _ in range(4)]
            for (i, j), z in zip(edges, x):
                mat[i][j] = mat[j][i] = z
            cnt = ball_family(mat, 2)
            if cnt is not None:
                tally[cnt] += 1
    ck(total == 4683 and min(tally) == 7 and tally[7] == 45, "Four-point enumeration")
    return total, sorted(tally.items())


def mutations():
    return [
        ("divmod(i, k)[0] * ce(q, k)", "divmod(i, k)[0] * 0"),
        ("divmod(j - p, k)[0]", "divmod(j - p, k)[1]"),
        ("if z <= rad", "if z < rad"),
        ("range(1, 7):", "range(1, 6):"),
        (").values(), default=0) > k", ").values(), default=0) >= k"),
        ("pow(3, 5) < pow(2, 8)", "pow(3, 5) > pow(2, 8)"),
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
    total, spec = verify_core()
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
    print("Petrov-Potapov weak orders:", total, "spectrum:", spec, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
