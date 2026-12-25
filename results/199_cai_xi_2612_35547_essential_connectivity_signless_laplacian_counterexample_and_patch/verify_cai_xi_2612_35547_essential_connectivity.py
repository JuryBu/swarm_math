import ast
import io
import itertools
import math
import subprocess
import sys
import tempfile
import tokenize
from collections import Counter
from fractions import Fraction as F
from pathlib import Path


def check(ok, name):
    if not ok:
        raise ValueError("CHECK:" + name)


def popcount(x):
    return bin(x).count("1")


def style(raw):
    check(bool(raw) and raw[-1] == 10 and 13 not in raw, "style:LF")
    check(all(v < 128 for v in raw), "style:ASCII")
    check(max(map(len, raw.splitlines())) <= 115, "style:width")
    check(not any(bytes([v]) in raw for v in (47, 92)), "style:slash")
    check(bytes([42, 42]) not in raw, "style:power")
    nodes = ast.walk(ast.parse(raw))
    check(not any(isinstance(n, ast.Assert) for n in nodes), "style:assert")
    for tok in tokenize.tokenize(io.BytesIO(raw).readline):
        if tok.type == tokenize.NUMBER:
            check(isinstance(ast.literal_eval(tok.string), int), "style:integer")


def adjacency(n, edges):
    g = [0] * n
    for i, j in edges:
        g[i] |= 1 << j
        g[j] |= 1 << i
    return g


def sizes(g, left):
    out = []
    while left:
        fresh = left & -left
        done = 0
        while fresh:
            bit = fresh & -fresh
            done |= bit
            fresh = (fresh | (g[bit.bit_length() - 1] & left)) & ~done
        out.append(popcount(done))
        left &= ~done
    return out


def essential(g):
    n = len(g)
    whole = (1 << n) - 1
    if len(sizes(g, whole)) != 1:
        return -2
    for size in range(1, n - 3):
        for cut in itertools.combinations(range(n), size):
            parts = sizes(g, whole ^ sum(1 << i for i in cut))
            if sum(p >= 2 for p in parts) >= 2:
                return size
    return -1


def charpoly(g):
    n = len(g)
    q = [[popcount(g[i]) if i == j else (g[i] >> j) & 1 for j in range(n)] for i in range(n)]
    eye = [[int(i == j) for j in range(n)] for i in range(n)]
    a = eye
    coeff = [1]
    for step in range(1, n + 1):
        a = [[sum(q[i][k] * a[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
        c, rest = divmod(-sum(a[i][i] for i in range(n)), step)
        check(rest == 0, "exact-trace")
        coeff.append(c)
        for i in range(n):
            a[i][i] += c
    return tuple(coeff)


def shift(p, a):
    n = len(p) - 1
    return [sum(p[j] * math.comb(n - j, i - j) * pow(a, i - j) for j in range(i + 1)) for i in range(n + 1)]


def pairtype(n, old):
    if old:
        es = [(0, i) for i in range(1, n - 1)] + [(1, 2), (1, n - 1)]
        es += list(itertools.combinations(range(3, n - 1), 2))
    else:
        es = list(itertools.combinations(range(n - 2), 2)) + [(0, n - 2), (n - 2, n - 1)]
    return adjacency(n, es)


def enough(n, k, d):
    return n >= k + 2 * max(2, d - k + 1)


def graphs():
    p5 = (1, -8, 21, -20, 5, 0)
    f5 = (1, -10, 34, -48, 27, -4)
    h5 = (1, -10, 33, -44, 23, -4)
    f6 = (1, -16, 96, -278, 404, -264, 48)
    h6 = (1, -14, 72, -174, 209, -118, 24)
    counts = Counter()
    def orbit(g):
        n = len(g)
        return {tuple(sum(((g[i] >> j) & 1) << idx for idx, j in enumerate(p)) for i in p)
                for p in itertools.permutations(range(n))}
    path = orbit(adjacency(5, [(0, 1), (1, 2), (2, 3), (3, 4)]))
    tail = orbit(pairtype(5, False))
    check(len(path) == len(tail) == 60 and not path & tail, "orbits")
    seen = set()
    connected = 0
    n = 5
    pairs = list(itertools.combinations(range(n), 2))
    for mask in range(1 << len(pairs)):
        g = adjacency(n, [p for i, p in enumerate(pairs) if mask & (1 << i)])
        k = essential(g)
        connected += k != -2
        if k == 1 and min(popcount(x) for x in g) == 1:
            counts[charpoly(g)] += 1
            seen.add(tuple(g))
    check(connected == 728 and (1 << len(pairs)) == 1024, "all-labelled")
    check(seen == path | tail, "isomorphism-census")
    check(counts == {p5: 60, f5: 60}, "spectral-census")
    check(essential(pairtype(5, True)) == -1, "old-five")
    check(essential(pairtype(5, False)) == 1, "new-five")
    check(charpoly(pairtype(5, True)) == h5 and charpoly(pairtype(5, False)) == f5, "char-five")
    t = F(19, 4)
    check(min(shift(f5, t)) > 0 and shift(h5, t)[-1] < 0, "order-five")
    check(essential(pairtype(6, True)) == essential(pairtype(6, False)) == 1, "both-six")
    check(charpoly(pairtype(6, True)) == h6 and charpoly(pairtype(6, False)) == f6, "char-six")
    check(min(shift(h6, 6)) > 0 and shift(f6, 6)[-1] < 0, "order-six")
    check(not enough(6, 1, 3) and enough(7, 1, 3) and enough(5, 1, 1), "feasibility")


def candidates(n, k, d):
    for a in range(2, n - k - 1):
        groups = [list(range(k)), list(range(k, k + a)), list(range(k + a, n))]
        def block(i):
            return 0 if i < k else 1 if i < k + a else 2
        for w in (groups[0][0], groups[1][0]):
            def allowed(i, j):
                return {block(i), block(j)} != {1, 2}
            free = [[j for j in cell if j != w and allowed(w, j)] for cell in groups]
            base = [(i, j) for i, j in itertools.combinations(range(n), 2) if w not in (i, j) and allowed(i, j)]
            for u in range(len(free[0]) + 1):
                for v in range(len(free[1]) + 1):
                    z = d - u - v
                    if not 0 <= z <= len(free[2]):
                        continue
                    hood = free[0][:u] + free[1][:v] + free[2][:z]
                    g = adjacency(n, base + [(w, i) for i in hood])
                    local = v > 0 and z > 0 if w < k else a >= 3 or v > 0
                    check(local == (essential(g) == k), "local-cut")
                    if min(popcount(row) for row in g) == d and local:
                        yield g


def repair():
    specs = [(5, 1, 1), (5, 1, 2), (6, 1, 3), (7, 1, 3), (6, 2, 1)]
    for n, k, d in specs:
        pool = list(candidates(n, k, d))
        check(bool(pool) == enough(n, k, d), "repair-feasible")
    p = {charpoly(g) for g in candidates(5, 1, 1)}
    check(p == {charpoly(pairtype(5, False))}, "repair-five")
    p = {charpoly(g) for g in candidates(6, 1, 1)}
    check(charpoly(pairtype(6, False)) in p, "repair-six")
    for n, t, size in [(6, F(51, 8), 3), (7, F(8), 4)]:
        goal = charpoly(pairtype(n, False))
        pool = {charpoly(g) for g in candidates(n, 1, 1)}
        check(len(pool) == size and shift(goal, t)[-1] < 0, "pendant-goal")
        check(all(min(shift(p, t)) > 0 for p in pool if p != goal), "pendant-rivals")
        shape = sorted(popcount(row) for row in pairtype(n, False))
        edge_max = math.comb(n - 2, 2) + 2
        for g in candidates(n, 1, 1):
            if charpoly(g) == goal:
                check(sum(popcount(row) for row in g) == 2 * edge_max, "pendant-edges")
                check(sorted(popcount(row) for row in g) == shape, "pendant-degrees")
    for k in range(1, 7):
        for d in range(1, k + 1):
            n = 2 * k + d + 5
            edge_cap = math.comb(n - 3, 2) + 2 * k + 1 + d
            check(n - 2 + F(2 * edge_cap, n - 1) == 2 * (n - 3), "large-order-threshold")


def anchors():
    return [
        ("2 * k + d", " + 5", "2 * k + d + 4"),
        ("(6, F(51", ", 8), 3)", "(6, F(50, 8), 3)"),
        ("retu", "rn -2", "return -1"),
        ("range(1", ", n - 3)", "range(1, n - 4)"),
        ("sum(p >= 2 for ", "p in parts) >= 2", "sum(p >= 3 for p in parts) >= 2"),
        ("popcount(g[i])", " if i == j", "0 if i == j"),
        ("enumerate(pairs) ", "if mask & (1 << i)", "enumerate(pairs) if mask & (2 << i)"),
        ("connected ", "+= k != -2", "connected += k == -2"),
        ("if k == 1", " and min(", "if k == 2 and min("),
        ("itertools.combination", "s(range(3, n - 1), 2)", "itertools.combinations(range(4, n - 1), 2)"),
        ("[(0, n - 2), (", "n - 2, n - 1)]", "[(0, n - 2), (0, n - 1)]"),
        ("t = F(", "19, 4)", "t = F(20, 4)"),
        ("d - k", " + 1)", "d - k - 1)"),
        ("z = d ", "- u - v", "z = d + u + v"),
    ]


def mutation_test(source, raw):
    baseline = []
    for opts in ([], ["-O"]):
        run = subprocess.run([sys.executable, *opts, str(source), "--core"], capture_output=True, timeout=40)
        check(run.returncode == 0 and not run.stderr, "baseline")
        baseline.append(run.stdout)
    check(baseline[0] == baseline[1], "baseline-modes")
    table = anchors()
    before = set()
    with tempfile.TemporaryDirectory() as folder:
        for i, (head, tail, replace) in enumerate(table):
            old = (head + tail).encode()
            new = replace.encode()
            check(old not in before and raw.count(old) == 1 and old != new, "anchor-" + str(i))
            before.add(old)
            changed = raw.replace(old, new)
            style(changed)
            dest = Path(folder).joinpath("case" + str(i) + ".py")
            dest.write_bytes(changed)
            check(dest.read_bytes() == changed, "physical")
            for opts in ([], ["-O"]):
                run = subprocess.run([sys.executable, *opts, str(dest), "--core"], capture_output=True, timeout=40)
                check(run.returncode != 0 and b"ValueError: CHECK:" in run.stderr, "survivor-" + str(i))
                check(b"ValueError: CHECK:style:" not in run.stderr, "style-kill")
    print("CAIXI_PATCH_MUTANTS=" + str(len(table)) + " BOTH_MODES=PASS")


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    source = Path(__file__).resolve()
    raw = source.read_bytes()
    style(raw)
    graphs()
    repair()
    print("CAIXI_COUNTEREXAMPLE_6_1_1=STRICT_DISPROOF Q_H6_LT_6_LT_Q_F6")
    print("CAIXI_CENSUS_N5=1024_LABELLED_728_CONN_60_P5_60_F5")
    if sys.argv[1:] != ["--core"]:
        check(not sys.argv[1:], "arguments")
        mutation_test(source, raw)


if __name__ == "__main__":
    main()
