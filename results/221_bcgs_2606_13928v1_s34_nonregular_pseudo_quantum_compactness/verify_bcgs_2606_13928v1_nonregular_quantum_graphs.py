"""Independent exact verifier for BCGS 2606.13928v1 non-regular pseudo quantum compactness."""
import itertools
import math
import os
import pathlib
import subprocess
import sys
import tempfile
from collections import Counter
from fractions import Fraction as F


class Bad(Exception):
    pass


def ck(ok, msg):
    if not ok:
        raise Bad(msg)


def mult(a, b):
    c = Counter()
    for (i, k), x in a.items():
        for (h, j), y in b.items():
            if k == h:
                c[i, j] += x * y
    return {p: v for p, v in c.items() if v}


def rank(rr):
    basis = {}
    for z in rr:
        a = {k: v for k, v in z.items() if v}
        while a:
            k = min(a)
            if k not in basis:
                basis[k] = a
                break
            b = basis[k]
            x, y = a[k], b[k]
            a = {i: y * a.get(i, 0) - x * b.get(i, 0) for i in set(a) | set(b)}
            g = math.gcd(*a.values())
            a = {i: divmod(c, g)[0] for i, c in a.items() if c}
    return len(basis)


def signature(adj, colors, u):
    return colors[u], tuple(sum(adj[u][v] for v in range(len(adj)) if colors[v] == c)
                            for c in sorted(set(colors)))


def graphcase(adj):
    n = len(adj)
    colors = [0] * n
    while True:
        keys = [signature(adj, colors, u) for u in range(n)]
        lab = {k: i for i, k in enumerate(sorted(set(keys)))}
        new = [lab[k] for k in keys]
        if new == colors:
            break
        colors = new
    ids = {(i, i): 1 for i in range(n)}
    one = {(i, j): 1 for i in range(n) for j in range(n)}
    mat = {(i, j): 1 for i in range(n) for j in range(n) if adj[i][j]}
    bins = [[u for u, c in enumerate(colors) if c == v] for v in sorted(set(colors))]
    avg = {(i, j): F(1, len(cell)) for cell in bins for i in cell for j in cell}
    ck(mult(avg, mat) == mult(mat, avg), "Mean commutation")
    ck(all(sum(avg.get((i, j), 0) for j in range(n)) == 1 for i in range(n)), "Row stochastic")
    ck(all(sum(avg.get((i, j), 0) for i in range(n)) == 1 for j in range(n)), "Col stochastic")
    gen = [one, mat]

    def closure(gs):
        basis, todo = [ids], [ids]
        while todo:
            a = todo.pop()
            for b in gs:
                c = mult(a, b)
                if rank(basis + [c]) > len(basis):
                    basis.append(c)
                    todo.append(c)
        return len(basis)

    base = closure(gen)
    adds = [{(i, i): 1 for i in cell} for cell in bins]
    return base, closure(gen + adds), sorted(map(len, bins))


def verify_core():
    k23 = [[int((i < 2) != (j < 2)) for j in range(5)] for i in range(5)]
    p4 = [[int(abs(i - j) == 1) for j in range(4)] for i in range(4)]
    ck(graphcase(k23) == (5, 6, [2, 3]), "K2,3 algebra dimensions")
    ck(graphcase(p4)[1:] == (8, [2, 2]), "P4 algebra dimension")
    count = 0
    for mask in range(64):
        a = [[0] * 4 for _ in range(4)]
        for h, (i, j) in enumerate(itertools.combinations(range(4), 2)):
            a[i][j] = a[j][i] = (mask >> h) & 1
        t, u, cs = graphcase(a)
        ck(t <= u and sum(cs) == 4, "Four-vertex graph")
        count += 1
    return count


def mutations():
    return [
        ("if colors[v] == c", "if colors[v] != c"),
        ("F(1, len(cell))", "F(2, len(cell))"),
        ("gen = [one, mat]", "gen = [one, ids]"),
        ("graphcase(k23) == (5, 6, [2, 3])", "graphcase(k23) == (5, 5, [2, 3])"),
        ("graphcase(p4)[1:] == (8, [2, 2])", "graphcase(p4)[1:] == (7, [2, 2])"),
        ("t <= u and sum(cs) == 4", "t > u and sum(cs) == 4"),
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
    count = verify_core()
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
    print("BCGS non-regular quantum graphs verified:", count, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
