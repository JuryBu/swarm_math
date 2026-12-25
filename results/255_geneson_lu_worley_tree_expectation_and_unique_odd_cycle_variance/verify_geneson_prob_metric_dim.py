"""Independent exact verifier for Geneson-Lu-Worley 2612.35538v1 tree sum & odd-cycle variance."""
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


def graph_moments(n, edges):
    ds = [[0 if u == v else n for v in range(n)] for u in range(n)]
    for u, v in edges:
        ds[u][v] = ds[v][u] = 1
    for k, i, j in itertools.product(range(n), repeat=3):
        ds[i][j] = min(ds[i][j], ds[i][k] + ds[k][j])
    p = []
    for k in range(n):
        ct = sum(
            len({tuple(row[j] for j in s) for row in ds}) < n
            for s in itertools.combinations(range(n), k)
        )
        p.append(F(ct, math.comb(n, k)))
    mu = [F(n, n - k) for k in range(n)]
    exp_val = sum(x * y for x, y in zip(mu, p))
    var = sum(F(n * k, pow(n - k, 2)) * p[k] for k in range(n))
    var += sum(mu[k] * mu[k] * p[k] * (1 - p[k]) for k in range(n))
    var += 2 * sum(mu[i] * mu[j] * p[j] * (1 - p[i]) for i, j in itertools.combinations(range(n), 2))
    m2 = F(0)
    for k in range(1, n + 1):
        mass = p[k - 1] - (p[k] if k < n else 0)
        m2 += mass * (pow(sum(mu[:k]), 2) + sum(F(n * j, pow(n - j, 2)) for j in range(k)))
    ck(var == m2 - exp_val * exp_val, "Nested variance matches exact second moment")
    return exp_val, var


def tree_rational_sum(n, clusters):
    choices = []
    for cl in clusters:
        subs = []
        for r in range(len(cl) + 1):
            if r == 1:
                continue
            for comb in itertools.combinations(cl, r):
                h = 1 if r == 0 else pow(-1, r - 1) * (r - 1)
                subs.append((h, sum(comb)))
        choices.append(subs)
    acc = F(0)
    for tup in itertools.product(*choices):
        denom = sum(b for _, b in tup)
        if denom == 0:
            continue
        prod_h = 1
        for h, _ in tup:
            prod_h *= h
        acc += F(prod_h, denom)
    return -n * acc


def verify_core():
    for n in (5, 6, 7):
        path = [(i, i + 1) for i in range(n - 1)]
        pv = graph_moments(n, path)[1]
        ck(pv == F(3 * (n - 2), pow(n - 1, 2)), "Path variance closed form")
        cv = graph_moments(n, path + [(n - 1, 0)])[1]
        want_c = F(n, pow(n - 1, 2)) if n % 2 else F(2 * n, pow(n - 2, 2))
        ck(cv == want_c, "Cycle variance closed form")
        if n % 2:
            ck(cv < pv, "Odd cycle strictly below path for n>=5")
    sp_e, _ = graph_moments(7, [(0, 1), (0, 2), (0, 3), (1, 4), (2, 5), (3, 6)])
    ck(sp_e == tree_rational_sum(7, [(2, 2, 2)]) == F(35, 12), "Balanced spider rational sum")
    asym_edges = [(0, 1), (0, 2), (0, 3), (3, 4), (1, 5), (1, 6), (5, 7)]
    ae, _ = graph_moments(8, asym_edges)
    ck(ae == tree_rational_sum(8, [(1, 2), (1, 2)]), "Two-major-vertex asymmetric tree rational sum")
    kv = graph_moments(6, list(itertools.combinations(range(6), 2)))[1]
    sv = graph_moments(6, [(0, i) for i in range(1, 6)])[1]
    ck(kv == sv, "Clique and star equal variance")
    return str(sp_e), str(ae)


def mutations():
    return [
        ("F(n * k, pow(n - k, 2))", "F(k, pow(n - k, 2))"),
        ("2 * sum(mu[i] * mu[j]", "3 * sum(mu[i] * mu[j]"),
        ("pow(-1, r - 1) * (r - 1)", "pow(-1, r) * (r - 1)"),
        ("F(35, 12)", "F(37, 12)"),
        ("[(1, 2), (1, 2)]", "[(1, 2), (1, 1)]"),
        ("F(3 * (n - 2), pow(n - 1, 2))", "F(3 * (n - 1), pow(n - 1, 2))"),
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
    print("Geneson-Lu-Worley tree_sum & odd_cycle cert:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
