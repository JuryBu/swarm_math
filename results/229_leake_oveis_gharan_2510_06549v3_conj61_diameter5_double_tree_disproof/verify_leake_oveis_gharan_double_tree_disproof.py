"""Independent exact verifier for Leake-Oveis Gharan 2510.06549v3 Conj 6.1 double-tree disproof."""
import itertools
import os
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction as Q


class Bad(Exception):
    pass


def ck(ok, msg):
    if not ok:
        raise Bad(msg)


def passage(a, deg, depth):
    r = a
    for _ in range(depth):
        r = Q(a, deg - (deg - 1) * a * r)
    return r


def gauss(mat):
    a = [list(map(Q, row)) for row in mat]
    for i in range(len(a)):
        k = next(k for k in range(i, len(a)) if a[k][i])
        a[i], a[k] = a[k], a[i]
        a[i] = [Q(v, a[i][i]) for v in a[i]]
        for j in range(len(a)):
            if j != i:
                scale = a[j][i]
                a[j] = [b - scale * c for b, c in zip(a[j], a[i])]
    return [row[-1] for row in a]


def hit_by_system(a, adj, goal, start):
    n = len(adj)
    mat = []
    for i, nbrs in enumerate(adj):
        row = [int(j == i) for j in range(n)] + [int(i == goal)]
        if i != goal:
            for j in nbrs:
                row[j] -= Q(a, len(nbrs))
        mat.append(row)
    return gauss(mat)[start]


def double_tree(d):
    g = [[1], [0]]
    front = [0, 1]
    for _ in range(2):
        nxt = []
        for i in front:
            for _ in range(d - 1):
                g[i].append(len(g))
                nxt.append(len(g))
                g.append([i])
        front = nxt
    return g


def def44_k3_eval(vec):
    # Direct recursive evaluation of Def. 4.4 cubic polynomial for K_3, q=5, eps=2:3 (a=1:3).
    # h_k = (1:3) over (2 - (k-2):3): h_3 = 1:5, h_2 = 1:6.
    h_tab = {3: Q(1, 5), 2: Q(1, 6)}

    def rec(uncolored, used_colors, vals):
        k = len(uncolored)
        if k == 0:
            return Q(1, 60)
        tot = Q(0)
        hk = h_tab.get(k, Q(0))
        for u in uncolored:
            rem_u = tuple(w for w in uncolored if w != u)
            for c in range(5):
                if c in used_colors:
                    continue
                t_uc = vals[u][c]
                if t_uc == 0:
                    continue
                if rem_u:
                    nvals = [list(row) for row in vals]
                    for w in rem_u:
                        for s in range(5):
                            nvals[w][s] = vals[w][s] - hk * t_uc
                    sub = rec(rem_u, used_colors | {c}, nvals)
                else:
                    sub = Q(1, 60)
                tot += t_uc * sub
        return Q(tot, k)

    return rec((0, 1, 2), frozenset(), vec)


def trilinear(v1, v2, v3):
    tot = Q(0)
    for mask in range(1, 8):
        bits = [(mask >> i) & 1 for i in range(3)]
        vec = [[Q(0)] * 5 for _ in range(3)]
        for use, vv in zip(bits, (v1, v2, v3)):
            if use:
                for u in range(3):
                    for c in range(5):
                        vec[u][c] += vv[u][c]
        sgn = 1 if (3 - sum(bits)) % 2 == 0 else -1
        tot += sgn * def44_k3_eval(vec)
    return tot


def verify_core():
    for d in (2, 3, 4):
        adj = double_tree(d)
        a = Q(1, 3)
        ck(hit_by_system(a, adj, 0, 1) == passage(a, d, 2), "Double tree system vs closed form")
    ck(len(double_tree(3)) == 14 and passage(Q(1, 2), 3, 2) == Q(5, 28) < Q(1, 5), "14-vertex witness")
    ck(passage(Q(2, 3), 12, 2) == Q(32, 543) < Q(1, 14), "eps=1:3 witness")
    for d in range(2, 7):
        a = Q(1, 3)
        adj = [set(range(d)) - {i} for i in range(d)]
        ck(hit_by_system(a, adj, 0, 1) == Q(a, 1 + (1 - a) * (d - 2)), "Complete graph formula")
    checked = 0
    for a in (Q(1, 3), Q(1, 2), Q(3, 4), Q(9, 10), Q(99, 100)):
        for c in (1, 3, 27):
            d = 3
            while True:
                h = passage(a, d, 2)
                closed = Q(a * (d * (1 - a * a) + a * a), d * d * (1 - a * a) + a * a)
                ck(closed == h, "Closed form identity")
                if (d + c - 1) * h < 1:
                    break
                d *= 2
                ck(d < 100000, "Counterexample degree bound")
            checked += 1
    adj4 = ((1,), (0, 2, 3), (1,), (1,))
    counts = {}
    for seq in itertools.product(range(4), repeat=4):
        if all(seq[i] != seq[j] for i, ns in enumerate(adj4) for j in ns):
            counts[seq[:2]] = counts.get(seq[:2], 0) + 1
    ck(len(counts) == 12 and set(counts.values()) == {9}, "Uniform adjacent color pairs")
    alpha = [[Q(1, 5)] * 5, [Q(1, 5)] * 5, [Q(1)] * 5]
    u_vec = [[Q(1)] * 5, [Q(1)] * 5, [Q(0)] * 5]
    v_vec = [[Q(1), Q(-1), Q(0), Q(0), Q(0)], [Q(-1), Q(1), Q(0), Q(0), Q(0)], [Q(0)] * 5]
    p_uu = trilinear(alpha, u_vec, u_vec)
    p_uv = trilinear(alpha, u_vec, v_vec)
    p_vv = trilinear(alpha, v_vec, v_vec)
    ck((p_uu, p_uv, p_vv) == (Q(112, 75), Q(0), Q(14, 375)), "Def 4.4 trilinear positive block")
    return checked, (p_uu, p_vv)


def mutations():
    return [
        ("deg - (deg - 1) * a * r", "deg + (deg - 1) * a * r"),
        ("r = a", "r = 1 - a"),
        ("row[j] -= Q(a, len(nbrs))", "row[j] += Q(a, len(nbrs))"),
        ("1 + (1 - a) * (d - 2)", "1 + a * (d - 2)"),
        ("vals[w][s] - hk * t_uc", "vals[w][s] + hk * t_uc"),
        ("3: Q(1, 5), 2: Q(1, 6)", "3: Q(1, 4), 2: Q(1, 6)"),
    ]


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if "--probe" in sys.argv:
        try:
            verify_core()
        except (Bad, ZeroDivisionError, StopIteration):
            print("SEMANTIC_REJECT")
            return 19
        return 0
    checked, diag = verify_core()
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
    print("Leake-Oveis Gharan double-tree disproof regimes:", checked, "K3_diag:", diag, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
