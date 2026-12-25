"""Independent exact verifier for Freslon et al. 2504.13808v1 quantum isomorphic Gromov hyperbolicity."""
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


def mat_mul(a, b):
    n = len(a)
    return [[sum(a[i][k] * b[k][j] for k in range(n)) for j in range(n)] for i in range(n)]


def mat_add(a, b):
    return [[x + y for x, y in zip(r1, r2)] for r1, r2 in zip(a, b)]


def all_pairs_dist(adj):
    n = len(adj)
    dist = [[0 if i == j else (1 if adj[i][j] else 99) for j in range(n)] for i in range(n)]
    for k in range(n):
        dk = dist[k]
        for i in range(n):
            dik = dist[i][k]
            di = dist[i]
            for j in range(n):
                if dik + dk[j] < di[j]:
                    di[j] = dik + dk[j]
    return dist


def interp_poly(z, support):
    prod = F(1)
    for c in support:
        prod *= F(c - z, c)
    return 1 - prod


def build_mermin_graphs():
    # Six contexts (3 rows parity 0, 3 cols parity 0 or 1 on last col), 4 assignments each = 24 vertices
    even3 = [(a, b, a ^ b) for a in (0, 1) for b in (0, 1)]
    odd3 = [(a, b, a ^ b ^ 1) for a in (0, 1) for b in (0, 1)]
    graphs = []
    for twist in (0, 1):
        verts = []
        for r in range(3):
            for vals in even3:
                verts.append((0, r, vals))
        for c in range(3):
            pool = odd3 if (twist == 1 and c == 2) else even3
            for vals in pool:
                verts.append((1, c, vals))
        n = len(verts)
        adj = [[0] * n for _ in range(n)]
        for i in range(n):
            ti, idx_i, vi = verts[i]
            for j in range(i + 1, n):
                tj, idx_j, vj = verts[j]
                if ti != tj:
                    r_idx, r_val = (idx_i, vi) if ti == 0 else (idx_j, vj)
                    c_idx, c_val = (idx_j, vj) if ti == 0 else (idx_i, vi)
                    if r_val[c_idx] != c_val[r_idx]:
                        adj[i][j] = adj[j][i] = 1
        graphs.append((verts, adj))
    return graphs


def four_tuple_histogram(dist):
    n = len(dist)
    hist = {}
    max_twice_delta = 0
    for i in range(n):
        di = dist[i]
        for j in range(n):
            d_ij = di[j]
            dj = dist[j]
            for k in range(n):
                d_ik = di[k]
                d_jk = dj[k]
                dk = dist[k]
                for l in range(n):
                    key = (d_ij, d_ik, di[l], d_jk, dj[l], dk[l])
                    hist[key] = hist.get(key, 0) + 1
                    s1 = d_ij + dk[l]
                    s2 = d_ik + dj[l]
                    s3 = di[l] + d_jk
                    w = sorted((s1, s2, s3))
                    diff = w[2] - w[1]
                    if diff > max_twice_delta:
                        max_twice_delta = diff
    return hist, max_twice_delta


def verify_core():
    # 1. Verify entrywise shared walk-count distance indicator Z_t on a 6-vertex diameter-3 graph
    adj6 = [[0] * 6 for _ in range(6)]
    for u, v in ((0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (0, 2)):
        adj6[u][v] = adj6[v][u] = 1
    d6 = all_pairs_dist(adj6)
    n6 = 6
    ident6 = [[int(i == j) for j in range(n6)] for i in range(n6)]
    w_mats = [ident6]
    pw = ident6
    for _ in range(1, 5):
        pw = mat_mul(pw, adj6)
        w_mats.append(mat_add(w_mats[-1], pw))
    for t in range(4):
        st_cur = sorted({w_mats[t][i][j] for i in range(n6) for j in range(n6) if w_mats[t][i][j] > 0})
        st_prev = []
        if t > 0:
            wm = w_mats[t - 1]
            st_prev = sorted({wm[i][j] for i in range(n6) for j in range(n6) if wm[i][j] > 0})
        for i in range(n6):
            for j in range(n6):
                p_cur = interp_poly(w_mats[t][i][j], st_cur)
                p_prev = interp_poly(w_mats[t - 1][i][j], st_prev) if t > 0 else F(0)
                zt = p_cur - p_prev
                ck(zt == int(d6[i][j] == t), "Exact entrywise distance indicator Z_t")

    # 2. Verify 24-vertex Mermin-Peres quantum isomorphic pair: exact 24^4 histogram & delta=1
    (v0, g0), (v1, g1) = build_mermin_graphs()
    d0 = all_pairs_dist(g0)
    d1 = all_pairs_dist(g1)
    h0, td0 = four_tuple_histogram(d0)
    h1, td1 = four_tuple_histogram(d1)
    ck(h0 == h1 and sum(h0.values()) == pow(24, 4), "Identical 24^4 six-distance histogram")
    ck(td0 == 2 and td1 == 2, "Exact Gromov hyperbolicity delta = 1 (twice delta = 2)")

    # 3. Verify explicit 4x4 real signed-permutation quantum isomorphism intertwining A_g0 U = U A_g1
    # Two-qubit real Pauli observables (X, Z, Y_real=XZ) scaled by integers:
    xi = [[0, 0, 1, 0], [0, 0, 0, 1], [1, 0, 0, 0], [0, 1, 0, 0]]
    ix = [[0, 1, 0, 0], [1, 0, 0, 0], [0, 0, 0, 1], [0, 0, 1, 0]]
    xx = mat_mul(xi, ix)
    zi = [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, -1, 0], [0, 0, 0, -1]]
    iz = [[1, 0, 0, 0], [0, -1, 0, 0], [0, 0, 1, 0], [0, 0, 0, -1]]
    zz = mat_mul(zi, iz)
    r3_0 = mat_mul(xi, iz)
    r3_1 = mat_mul(ix, zi)
    r3_2 = mat_mul(r3_0, r3_1)
    grid = [[xi, ix, xx], [iz, zi, zz], [r3_0, r3_1, r3_2]]
    i4 = [[int(a == b) for b in range(4)] for a in range(4)]

    def proj(obs, sign):
        return [[(i4[a][b] + sign * obs[a][b]) for b in range(4)] for a in range(4)]

    def ctx_proj(ops, bits):
        p = i4
        for op, bit in zip(ops, bits):
            p = mat_mul(p, proj(op, -1 if bit else 1))
        ck(mat_mul(p, p) == [[8 * x for x in row] for row in p], "Scaled projector P^2 = 8P")
        return p

    # Build projectors for each of the 6 contexts (3 rows, 3 cols)
    ctx_ops = [grid[r] for r in range(3)] + [[grid[r][c] for r in range(3)] for c in range(3)]
    proj_map = {}
    for idx, (t_flag, c_idx, vals) in enumerate(v1):
        c_id = c_idx if t_flag == 0 else 3 + c_idx
        proj_map[idx] = ctx_proj(ctx_ops[c_id], vals)
    # Construct magic unitary block matrix U[i][j] (4x4 each) via XOR matching in each context
    z4 = [[0] * 4 for _ in range(4)]
    u_mat = [[z4 for _ in range(24)] for _ in range(24)]
    for i, (ti, ci, vi) in enumerate(v0):
        for j, (tj, cj, vj) in enumerate(v1):
            if ti == tj and ci == cj:
                xor_bits = tuple(a ^ b for a, b in zip(vi, vj))
                c_id = ci if ti == 0 else 3 + ci
                u_mat[i][j] = ctx_proj(ctx_ops[c_id], xor_bits)
    # Check A_g0 * U == U * A_g1 blockwise
    for i in range(24):
        for j in range(24):
            lhs = z4
            rhs = z4
            for k in range(24):
                if g0[i][k]:
                    lhs = mat_add(lhs, u_mat[k][j])
                if g1[k][j]:
                    rhs = mat_add(rhs, u_mat[i][k])
            ck(lhs == rhs, "Quantum isomorphism intertwining A_G U = U A_H")
    return len(h0), td0


def mutations():
    return [
        ("prod *= F(c - z, c)", "prod *= F(c + z, c)"),
        ("pw = mat_mul(pw, adj6)", "pw = mat_mul(pw, ident6)"),
        ("r_val[c_idx] != c_val[r_idx]", "r_val[0] != c_val[0]"),
        ("r3_2 = mat_mul(r3_0, r3_1)", "r3_2 = r3_1"),
        ("diff = w[2] - w[1]", "diff = w[2] - w[0]"),
        ("tuple(a ^ b for a, b in zip(vi, vj))", "tuple(a for a, b in zip(vi, vj))"),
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
            r = subprocess.run(args, capture_output=True, timeout=120)
            ck((r.returncode, r.stdout, r.stderr) == (19, b"SEMANTIC_REJECT" + bytes([10]), b""), "Mutant " + old)
            killed += 1
    print("Quantum-iso Gromov hyperbolicity hist_2delta:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
