"""Independent exact verifier for Paone-Paone 2026 line-graph signature f(c)<=c-3 (c>=6) & f(6)=3, f(7)=4."""
import itertools
import os
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from operator import truediv as divide


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


def solve_lin(mat, rhs):
    n = len(mat)
    a = [[Q(x) for x in row] + [Q(b)] for row, b in zip(mat, rhs)]
    for i in range(n):
        piv = next(r for r in range(i, n) if a[r][i] != 0)
        a[i], a[piv] = a[piv], a[i]
        inv = divide(Q(1), a[i][i])
        a[i] = [v * inv for v in a[i]]
        for r in range(n):
            if r != i and a[r][i] != 0:
                fac = a[r][i]
                a[r] = [u - fac * v for u, v in zip(a[r], a[i])]
    return [row[-1] for row in a]


def inertia_exact(mat):
    n = len(mat)
    a = [[Q(x) for x in row] for row in mat]
    pos = zero = neg = 0
    i = 0
    while i < n:
        if a[i][i] != 0:
            p = a[i][i]
            pos += int(p > 0)
            neg += int(p < 0)
            for r in range(i + 1, n):
                fac = divide(a[r][i], p)
                if fac != 0:
                    for c in range(r, n):
                        a[r][c] -= fac * a[i][c]
                        a[c][r] = a[r][c]
            i += 1
        else:
            j = next((k for k in range(i + 1, n) if a[i][k] != 0), None)
            if j is None:
                zero += 1
                i += 1
            else:
                if j != i + 1:
                    a[i + 1], a[j] = a[j], a[i + 1]
                    for row in a:
                        row[i + 1], row[j] = row[j], row[i + 1]
                # 2x2 hyperbolic pivot [[0, b], [b, d]] always has inertia (1, 0, 1)
                b_val, d_val = a[i][i + 1], a[i + 1][i + 1]
                pos += 1
                neg += 1
                b2 = b_val * b_val
                for r in range(i + 2, n):
                    u_r, v_r = a[r][i], a[r][i + 1]
                    for c in range(r, n):
                        u_c, v_c = a[c][i], a[c][i + 1]
                        delta = divide(-d_val * u_r * u_c + b_val * (u_r * v_c + v_r * u_c), b2)
                        a[r][c] -= delta
                        a[c][r] = a[r][c]
                i += 2
    return pos, zero, neg


def line_graph_adj(edges):
    m = len(edges)
    return [[int(i != j and bool(set(edges[i]) & set(edges[j]))) for j in range(m)] for i in range(m)]


def q_minus_2i(n, edges):
    mat = [[0] * n for _ in range(n)]
    for u, v in edges:
        mat[u][u] += 1
        mat[v][v] += 1
        mat[u][v] += 1
        mat[v][u] += 1
    for i in range(n):
        mat[i][i] -= 2
    return mat


def check_core():
    # 1) Exact rational Schur costs for all 6 arm types (with loop-leaf diagonal raised to 3)
    arms_spec = [
        (1, 1, [[3]], [1]),
        (1, 3, [[1, 1, 1], [1, 3, 0], [1, 0, 3]], [1, 0, 0]),
        (2, 2, [[1, 1], [1, 3]], [0, 0]),
        (3, 1, [[1]], [1]),
        (1, 3, [[1, 0, 0], [0, 1, 1], [0, 1, 3]], [1, 0, 0]),
        (2, 2, [[1, 0], [0, 1]], [1, 1]),
    ]
    arm_table = []
    for p_cnt, a_cnt, amat, vvec in arms_spec:
        sol = solve_lin(amat, vvec)
        k_val = 3 * sum(x * y for x, y in zip(vvec, sol))
        require(k_val.denominator == 1, "int_k")
        k_int = k_val.numerator
        require(a_cnt <= 3 * p_cnt and 3 * a_cnt <= 3 * p_cnt + 2 * k_int, "arm_ineq")
        arm_table.append((p_cnt, a_cnt, k_int))
    require(arm_table == [(1, 1, 1), (1, 3, 9), (2, 2, 0), (3, 1, 3), (1, 3, 3), (2, 2, 6)], "six_arms")

    # 2) Verify all three center budgets (d=4 h=0 PD, d=3 h=1 PD, d=3 h=0 PSD) across all loops l >= 0
    def max_b_and_count(d, hx, strict):
        combos = 0
        best_b = 1
        for ell in range(divmod(d, 2)[0] + 1):
            p_lim = d - 2 * ell
            k_lim = 3 * (d - 2 + 2 * hx + 2 * ell)
            def dfs(idx, p_sum, a_sum, k_sum):
                nonlocal combos, best_b
                if p_sum == p_lim:
                    ok = (k_sum < k_lim) if strict else (k_sum <= k_lim)
                    if ok:
                        combos += 1
                        best_b = max(best_b, 1 + a_sum)
                    return
                if idx == len(arm_table):
                    return
                p_i, a_i, k_i = arm_table[idx]
                c_max = divmod(p_lim - p_sum, p_i)[0]
                for mult in range(c_max + 1):
                    dfs(idx + 1, p_sum + mult * p_i, a_sum + mult * a_i, k_sum + mult * k_i)
            dfs(0, 0, 0, 0)
        return combos, best_b

    b1 = max_b_and_count(4, 0, True)
    b2 = max_b_and_count(3, 1, True)
    b3 = max_b_and_count(3, 0, False)
    require(b1 == (12, 7) and b1[1] < 9, "budget_a")
    require(b2 == (10, 8) and b2[1] < 10, "budget_b1")
    require(b3 == (7, 6) and b3[1] <= 6, "budget_b2")

    # 3) Full exact line-graph inertia witnesses for c=6 (27v, 32e) and c=7 (32v, 38e) + Q-2I cross-check
    def build_witness(n_amp, n_neu):
        edges = [(i, (i + 1) % 5) for i in range(5)]
        nxt = 5
        for _ in range(n_amp):
            sq = [nxt + j for j in range(4)]
            pg = [nxt + 4 + j for j in range(5)]
            nxt += 9
            edges.append((0, sq[0]))
            edges += [(sq[j], sq[(j + 1) % 4]) for j in range(4)]
            edges.append((sq[1], pg[0]))
            edges += [(pg[j], pg[(j + 1) % 5]) for j in range(5)]
        for _ in range(n_neu):
            sq = [nxt + j for j in range(4)]
            nxt += 4
            edges.append((0, sq[0]))
            edges += [(sq[j], sq[(j + 1) % 4]) for j in range(4)]
        return nxt, edges

    for n_amp, n_neu, want_n, want_m, want_in in (
        (2, 1, 27, 32, (17, 1, 14)),
        (3, 0, 32, 38, (21, 0, 17)),
    ):
        nv, es = build_witness(n_amp, n_neu)
        c_rank = len(es) - nv + 1
        require((nv, len(es)) == (want_n, want_m), "witness_size")
        in_lg = inertia_exact(line_graph_adj(es))
        in_q = inertia_exact(q_minus_2i(nv, es))
        require(in_lg == want_in, "witness_inertia")
        require(in_lg[0] - in_lg[2] == (in_q[0] - in_q[2]) - c_rank + 1, "eq1_identity")

    # 4) K4-subdivision + bridge-triangle graph at c=6 (outside PR 146 & PR 150) satisfies s <= 3
    k4_sub = [(0, 2), (0, 3), (1, 2), (1, 3), (2, 3), (0, 4), (4, 5), (5, 6), (6, 1)]
    nxt = 7
    for h_pt in (4, 5, 6):
        tri = [nxt, nxt + 1, nxt + 2]
        nxt += 3
        k4_sub += [(h_pt, tri[0]), (tri[0], tri[1]), (tri[1], tri[2]), (tri[2], tri[0])]
    require(len(k4_sub) - nxt + 1 == 6, "k4_sub_c6")
    in_k4 = inertia_exact(line_graph_adj(k4_sub))
    require(in_k4[0] - in_k4[2] <= 3, "k4_sub_bound")
    return b1[1], b2[1], b3[1]


MUTANTS = [
    ("3 * a_cnt <= 3 * p_cnt + 2 * k_int", "3 * a_cnt <= 3 * p_cnt + k_int"),
    ("b1 == (12, 7)", "b1 == (12, 8)"),
    ("(17, 1, 14)", "(18, 0, 14)"),
    ("(21, 0, 17)", "(22, 0, 16)"),
    ("(in_q[0] - in_q[2]) - c_rank + 1", "(in_q[0] - in_q[2]) - c_rank"),
    ("edges.append((sq[1], pg[0]))", "edges.append((sq[2], pg[0]))"),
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
    print("Paone-Paone line-graph signature f(6)=3 f(7)=4 OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
