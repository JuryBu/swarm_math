import ast
import hashlib
import itertools
import math
import os
import subprocess
import sys
import tempfile


class AuditError(Exception):
    pass


def check(cond, msg):
    if not cond:
        raise AuditError(msg)


def fdiv(a, b):
    check(b > 0, "fdiv nonpositive divisor")
    return divmod(a, b)[0]


def cdiv(a, b):
    check(b > 0, "cdiv nonpositive divisor")
    q_part, r_part = divmod(a, b)
    return q_part + (1 if r_part > 0 else 0)


def isqrt_ceil(m_val):
    check(m_val >= 0, "negative sqrt argument")
    root = math.isqrt(m_val)
    return root if root * root == m_val else root + 1


def n_choose_k(n_val, k_val):
    if k_val < 0 or k_val > n_val:
        return 0
    if k_val == 0 or k_val == n_val:
        return 1
    k_use = k_val if k_val <= n_val - k_val else n_val - k_val
    num = 1
    den = 1
    for step in range(1, k_use + 1):
        num = num * (n_val - k_use + step)
        den = den * step
    q_comb, r_comb = divmod(num, den)
    check(r_comb == 0, "binomial remainder nonzero")
    return q_comb


def read_self_bytes_and_text():
    self_path = os.path.abspath(__file__)
    with open(self_path, "rb") as fh:
        raw = fh.read()
    src = raw.decode("ascii").replace("\r\n", "\n")
    return raw, src


def audit_source_hygiene(raw_bytes, src_text):
    for b_val in raw_bytes:
        check(b_val < 128, "non-ascii byte detected")
    check(chr(47) not in src_text, "forbidden slash character detected")
    tree = ast.parse(src_text)
    forbidden_type_name = "fl" + "oat"
    for node in ast.walk(tree):
        check(not isinstance(node, ast.Div), "forbidden ast.Div")
        check(not isinstance(node, ast.FloorDiv), "forbidden ast.FloorDiv")
        check(not isinstance(node, ast.Assert), "forbidden ast.Assert")
        if isinstance(node, ast.Constant):
            check(
                type(node.value).__name__ != forbidden_type_name,
                "forbidden floating literal",
            )
        if isinstance(node, ast.Name):
            check(node.id != forbidden_type_name, "forbidden floating builtin")


def build_dual_matrix(n, p_edges, n_edges):
    w_pos_edge = n - 2
    mat = [[0] * n for _ in range(n)]
    for idx in range(n):
        mat[idx][idx] = -(n - 2)
    for u_pos, v_pos in p_edges:
        mat[u_pos][u_pos] += w_pos_edge
        mat[v_pos][v_pos] += w_pos_edge
        mat[u_pos][v_pos] -= w_pos_edge
        mat[v_pos][u_pos] -= w_pos_edge
    for u_neg, v_neg in n_edges:
        mat[u_neg][u_neg] += 1
        mat[v_neg][v_neg] += 1
        mat[u_neg][v_neg] += 1
        mat[v_neg][u_neg] += 1
    return mat


def quad_form(mat, vec):
    n = len(vec)
    total = 0
    for i in range(n):
        vi = vec[i]
        row = mat[i]
        acc = 0
        for j in range(n):
            acc += row[j] * vec[j]
        total += vi * acc
    return total


def verify_section1_identities():
    test_cases = [
        (4, [1, 1, -1, -1], [1, -1, 1, -1], [(0, 1), (2, 3)]),
        (5, [2, -1, -1, 1, -1], [1, 2, -1, -2, 0], []),
        (5, [3, -1, -2, 0, 0], [0, 2, -1, -1, 0], [(0, 1), (1, 2), (2, 3), (3, 4)]),
        (6, [4, -1, -1, -1, -1, 0], [1, 1, 1, -1, -1, -1], [(0, 2), (1, 3), (2, 4), (3, 5), (0, 5)]),
    ]
    for n, x_vec, y_vec, g_edges in test_cases:
        check(len(x_vec) == n and len(y_vec) == n, "vector length mismatch")
        check(sum(x_vec) == 0 and sum(y_vec) == 0, "vectors not zero-mean")
        edge_set = set()
        for u, v in g_edges:
            a, b = (u, v) if u < v else (v, u)
            edge_set.add((a, b))
        comp_edges = []
        p_edges = []
        for i in range(n):
            for j in range(i + 1, n):
                if (i, j) in edge_set:
                    p_edges.append((i, j))
                else:
                    comp_edges.append((i, j))

        norm_x = sum(v * v for v in x_vec)
        norm_y = sum(v * v for v in y_vec)
        l1_x = sum(abs(v) for v in x_vec)

        deg_g = [0] * n
        eg = 0
        edge_prod_sum = 0
        for u, v in p_edges:
            deg_g[u] += 1
            deg_g[v] += 1
            diff = x_vec[u] - x_vec[v]
            eg += diff * diff
            edge_prod_sum += x_vec[u] * x_vec[v]

        xdx = sum(deg_g[i] * x_vec[i] * x_vec[i] for i in range(n))
        check(xdx - eg == 2 * edge_prod_sum, "degree minus energy mismatch")

        xbx_bar = 0
        for u, v in comp_edges:
            s_uv = x_vec[u] + x_vec[v]
            xbx_bar += s_uv * s_uv

        lhs_id1 = (n - 1) * eg - 2 * xdx
        rhs_id1 = (n - 2) * (eg - norm_x) + xbx_bar
        check(lhs_id1 == rhs_id1, "identity 1 failed")

        mg_full = build_dual_matrix(n, p_edges, comp_edges)
        check(quad_form(mg_full, x_vec) == lhs_id1, "dual matrix identity 1 mismatch")

        lhs_e2 = 4 * edge_prod_sum
        rhs_e2 = l1_x * l1_x - 2 * norm_x
        check(lhs_e2 <= rhs_e2, "energy bound 2 failed")

        lhs_q4 = 0
        for i in range(n):
            for j in range(i + 1, n):
                dx = x_vec[i] - x_vec[j]
                dy = y_vec[i] - y_vec[j]
                lhs_q4 += dx * dx * dy * dy
        sum_x2y2 = sum(x_vec[i] * x_vec[i] * y_vec[i] * y_vec[i] for i in range(n))
        dot_xy = sum(x_vec[i] * y_vec[i] for i in range(n))
        rhs_q4 = norm_x * norm_y + n * sum_x2y2 + 2 * dot_xy * dot_xy
        check(lhs_q4 == rhs_q4, "quartic overlap identity failed")


def hand_bound_holds(n):
    q = n - 1
    q4 = q * q * q * q
    s1_hand = q * q
    s2_hand = q * (q - 2)
    s3_hand = q * q - 8 * q + 8
    check(s1_hand > 0 and s2_hand > 0 and s3_hand > 0, "nonpositive S_j in hand bound")
    sum_s2 = s1_hand * s1_hand + s2_hand * s2_hand + s3_hand * s3_hand
    num_hand = (n - 3) * sum_s2 - (n + 1) * q4
    return num_hand > 0 and num_hand * num_hand > 2 * q4 * q4 * (n - 3) * (n - 3)


def verify_analytic_tail():
    check(not hand_bound_holds(38), "hand bound unexpectedly passed at n=38")
    for n in range(39, 488):
        check(hand_bound_holds(n), "hand bound failed at n=" + str(n))


def verify_track3_barrier_and_s4():
    for n in range(18, 25):
        q = n - 1
        x0_c = q * q
        x1_c = q * q
        x2_c = q * (q - 4)
        s4_paw = q * q - 18 * q + 24
        s4_cheb = q * q * q - 9 * 2 * q * q + 12 * 4 * q - 4 * 8
        lhs_paw = q * ((x2_c - x0_c) + (x2_c - x1_c) + (x2_c - s4_paw))
        rhs_paw = 3 * 2 * x2_c
        check(lhs_paw == rhs_paw, "paw head s4 eigenvector mismatch")
        check(q * s4_paw < s4_cheb, "paw head must strictly beat P4 Chebyshev")

        bp_gap = (n * n - 4 * n + 6) ** 2 - (n - 2) ** 2 * ((n - 2) ** 2 + 4)
        check(bp_gap == 4, "Bueno-Perez strict gap discriminant mismatch")

    witnesses = ((18, 3, 4), (19, 4, 5), (20, 4, 5))
    scale = 10000
    for n, pa, qa in witnesses:
        q = n - 1
        q4 = q * q * q * q
        e_num = n * pa * pa - 2 * qa * qa
        e_den = (n - 3) * qa * qa
        check(0 < e_num < e_den, "witness energy out of (0,1)")

        v_num = 2 * pa * pa - qa * qa
        check(v_num > 0, "witness overlap nonpositive")
        lhs_num = qa * qa * qa * qa + v_num * v_num
        lhs_den = qa * qa * qa * qa

        s_vec = (q * q, q * (q - 2), q * q - 8 * q + 8, q * q - 18 * q + 24)
        u0_num = 2 * q4
        u0_den = sum(sv * sv for sv in s_vec)
        check(
            2 * e_num * u0_num * lhs_den > lhs_num * e_den * u0_den,
            "barrier witness U0 failed at n=" + str(n),
        )
        for k in (1, 2, 3, 4):
            pref_k = sum(s_vec[:k])
            rad_arg = 2 * k * (n - 2 * k) * (qa * qa - pa * pa) * scale * scale
            g_low = 2 * k * pa * scale + math.isqrt(rad_arg)
            uk_num = g_low * g_low * q4
            uk_den = n * qa * qa * scale * scale * pref_k * pref_k
            check(
                2 * e_num * uk_num * lhs_den > lhs_num * e_den * uk_den,
                "barrier witness Uk failed at n=" + str(n) + " k=" + str(k),
            )


def verify_interval_order(n, d_grid, use_bueno_perez):
    K = 1000000
    k2_grid = K * K
    d2_grid = d_grid * d_grid
    q = n - 1
    q4 = q * q * q * q
    s1 = q * q
    s2 = q * (q - 2)
    s3 = q * q - 8 * q + 8
    check(s1 > 0 and s2 > 0 and s3 > 0, "nonpositive S_l in grid")
    sum_s2 = s1 * s1 + s2 * s2 + s3 * s3
    h0 = cdiv(2 * K * q4, sum_s2)
    check(h0 * sum_s2 >= 2 * K * q4, "h0 under-rounded")
    pref = (s1, s1 + s2, s1 + s2 + s3)

    C = [0] * d_grid
    A = [0] * d_grid
    H = [0] * d_grid
    pos_ok = [False] * d_grid
    bp_ok = [False] * d_grid

    for i in range(d_grid):
        rem_i = d2_grid - i * i
        ci_val = isqrt_ceil(rem_i)
        check(ci_val * ci_val >= rem_i, "C_i under-rounded")
        C[i] = ci_val

        num_e = n * (i + 1) * (i + 1) - 2 * d2_grid
        if num_e > 0:
            pos_ok[i] = True
            ai_raw = cdiv(K * num_e, (n - 3) * d2_grid)
            A[i] = K if ai_raw > K else ai_raw
            if use_bueno_perez:
                bp_ok[i] = (n - 2) * num_e >= (n - 3) * (n - 3) * d2_grid
            else:
                bp_ok[i] = True

        true_upper_e = n * (i + 1) * (i + 1) - 2 * d2_grid
        if true_upper_e > 0:
            check(
                A[i] == K or A[i] * (n - 3) * d2_grid >= K * true_upper_e,
                "A_i under-rounded",
            )

        best_h = h0
        for idx_k in range(3):
            k = idx_k + 1
            rad_k = isqrt_ceil(2 * k * (n - 2 * k) * rem_i)
            check(rad_k * rad_k >= 2 * k * (n - 2 * k) * rem_i, "rad_k under-rounded")
            top_k = 2 * k * (i + 1) + rad_k
            hk_denom = n * d2_grid * pref[idx_k] * pref[idx_k]
            hk_val = cdiv(K * q4 * top_k * top_k, hk_denom)
            check(hk_val * hk_denom >= K * q4 * top_k * top_k, "H_i under-rounded")
            if hk_val < best_h:
                best_h = hk_val
        H[i] = best_h

    retained = 0
    min_margin = None
    for i in range(d_grid):
        if not bp_ok[i]:
            continue
        ci_cur = C[i]
        ai_cur = A[i]
        hi_cur = H[i]
        for j in range(i + 1):
            if not pos_ok[j]:
                continue
            prod_ij = i * j - ci_cur * C[j]
            v_val = fdiv(K * prod_ij, d2_grid) if prod_ij > 0 else 0
            check(prod_ij <= 0 or v_val * d2_grid <= K * prod_ij, "V over-rounded")
            margin_ij = k2_grid + v_val * v_val - ai_cur * H[j] - A[j] * hi_cur
            check(margin_ij > 0, "nonpositive box margin at n=" + str(n))
            if min_margin is None or margin_ij < min_margin:
                min_margin = margin_ij
            retained += 1

    check(retained > 0 and min_margin is not None and min_margin > 0, "empty grid")
    return retained, min_margin


TAIL_TYPES = [
    (e0, e1, e2, e3)
    for e0 in (0, 1)
    for e1 in (0, 1)
    for e2 in (0, 1)
    for e3 in (0, 1)
    if (e1, e2) != (0, 0) and (e0, e3) != (1, 1)
]


def tau_mask(e_mask):
    return (1 - e_mask[2], 1 - e_mask[0], 1 - e_mask[3], 1 - e_mask[1])


def build_c4_perms():
    check(len(TAIL_TYPES) == 9, "tail types count != 9")
    p1 = []
    for t_idx in range(9):
        img = tau_mask(TAIL_TYPES[t_idx])
        check(img in TAIL_TYPES, "tau_mask left TAIL_TYPES")
        p1.append(TAIL_TYPES.index(img))
    check(len(set(p1)) == 9, "tau_mask not bijective")
    p2 = [p1[p1[idx]] for idx in range(9)]
    p3 = [p1[p2[idx]] for idx in range(9)]
    p4 = [p1[p3[idx]] for idx in range(9)]
    check(p4 == list(range(9)), "tau_mask order does not divide 4")
    for t_idx in range(9):
        e_orig = TAIL_TYPES[t_idx]
        e_rev = (e_orig[3], e_orig[2], e_orig[1], e_orig[0])
        check(TAIL_TYPES[p2[t_idx]] == e_rev, "tau^2 != path reversal")
    return tuple(p1), tuple(p2), tuple(p3)


def burnside_reps(n):
    m = n - 4
    f_id = n_choose_k(m + 8, 8)
    f_rho = n_choose_k(fdiv(m, 2) + 4, 4)
    f_tau = n_choose_k(fdiv(m, 4) + 2, 2)
    num_orb = f_id + f_rho + 2 * f_tau
    q_orb, r_orb = divmod(num_orb, 4)
    check(r_orb == 0, "Burnside sum not divisible by 4")
    return q_orb


def count_and_collect_reps(n, perms, collect_list):
    p1, p2, p3 = perms
    p1_0, p1_1, p1_2, p1_3, p1_4, p1_5, p1_6, p1_7, p1_8 = p1
    p2_0, p2_1, p2_2, p2_3, p2_4, p2_5, p2_6, p2_7, p2_8 = p2
    p3_0, p3_1, p3_2, p3_3, p3_4, p3_5, p3_6, p3_7, p3_8 = p3
    m = n - 4
    total_h = 0
    rep_count = 0
    reps = []
    for c0 in range(m + 1):
        r0 = m - c0
        for c1 in range(r0 + 1):
            r1 = r0 - c1
            for c2 in range(r1 + 1):
                r2 = r1 - c2
                for c3 in range(r2 + 1):
                    r3 = r2 - c3
                    for c4 in range(r3 + 1):
                        r4 = r3 - c4
                        for c5 in range(r4 + 1):
                            r5 = r4 - c5
                            for c6 in range(r5 + 1):
                                r6 = r5 - c6
                                for c7 in range(r6 + 1):
                                    c8 = r6 - c7
                                    total_h += 1
                                    h = (c0, c1, c2, c3, c4, c5, c6, c7, c8)
                                    if h[p1_0] < c0 or h[p2_0] < c0 or h[p3_0] < c0:
                                        continue
                                    h1 = (
                                        h[p1_0], h[p1_1], h[p1_2], h[p1_3], h[p1_4],
                                        h[p1_5], h[p1_6], h[p1_7], h[p1_8],
                                    )
                                    if h1 < h:
                                        continue
                                    h2 = (
                                        h[p2_0], h[p2_1], h[p2_2], h[p2_3], h[p2_4],
                                        h[p2_5], h[p2_6], h[p2_7], h[p2_8],
                                    )
                                    if h2 < h:
                                        continue
                                    h3 = (
                                        h[p3_0], h[p3_1], h[p3_2], h[p3_3], h[p3_4],
                                        h[p3_5], h[p3_6], h[p3_7], h[p3_8],
                                    )
                                    if h3 < h:
                                        continue
                                    rep_count += 1
                                    if collect_list:
                                        reps.append(h)
    check(total_h == n_choose_k(n + 4, 8), "histogram count != C(n+4,8)")
    check(rep_count == burnside_reps(n), "orbit rep count != Burnside formula")
    return total_h, rep_count, reps


def is_pd_bareiss_general(mat):
    m = len(mat)
    b_mat = [row[:] for row in mat]
    prev = 1
    for k in range(m):
        piv = b_mat[k][k]
        if piv <= 0:
            return False
        for i in range(k + 1, m):
            bik = b_mat[i][k]
            for j in range(k + 1, m):
                num_ij = piv * b_mat[i][j] - bik * b_mat[k][j]
                q_ij, r_ij = divmod(num_ij, prev)
                check(r_ij == 0, "Bareiss general remainder nonzero")
                b_mat[i][j] = q_ij
        prev = piv
    return True


def is_pd_dense_zero_mean(n, mat):
    m = n - 1
    m00 = mat[0][0]
    gram = [[0] * m for _ in range(m)]
    for i in range(1, n):
        mi0 = mat[i][0]
        for j in range(i, n):
            val = mat[i][j] - mi0 - mat[0][j] + m00
            gram[i - 1][j - 1] = val
            gram[j - 1][i - 1] = val
    return is_pd_bareiss_general(gram)


def sylv4_scaled_det_and_witness(r_mat):
    a_val = r_mat[0][0]
    b_val = r_mat[0][1]
    c_val = r_mat[0][2]
    d_val = r_mat[0][3]
    e_val = r_mat[1][1]
    f_val = r_mat[1][2]
    g_val = r_mat[1][3]
    h_val = r_mat[2][2]
    i_val = r_mat[2][3]
    j_val = r_mat[3][3]

    if a_val <= 0:
        return False, (1, 0, 0, 0), None
    p_val = a_val * e_val - b_val * b_val
    if p_val <= 0:
        return False, (-b_val, a_val, 0, 0), None
    q_val = a_val * f_val - b_val * c_val
    r_val = a_val * g_val - b_val * d_val
    s_val = a_val * h_val - c_val * c_val
    t_val = a_val * i_val - c_val * d_val
    u_val = a_val * j_val - d_val * d_val
    d3_val = p_val * s_val - q_val * q_val
    m23_val = p_val * t_val - q_val * r_val
    det4_scaled = d3_val * (p_val * u_val - r_val * r_val) - m23_val * m23_val

    if d3_val <= 0:
        return False, (b_val * q_val - c_val * p_val, -a_val * q_val, a_val * p_val, 0), det4_scaled
    if det4_scaled <= 0:
        y2 = -m23_val
        y3 = d3_val
        z1 = -(q_val * y2 + r_val * y3)
        z2 = p_val * y2
        z3 = p_val * y3
        a_vec = (-(b_val * z1 + c_val * z2 + d_val * z3), a_val * z1, a_val * z2, a_val * z3)
        return False, a_vec, det4_scaled
    return True, None, det4_scaled


def schur_pd_and_witness(n, M):
    m_tail = n - 4
    check(m_tail >= 1, "tail empty")
    visited = [False] * m_tail
    S = [[0] * 5 for _ in range(5)]
    l_den = 1

    for start in range(m_tail):
        if visited[start]:
            continue
        visited[start] = True
        comp = [start]
        head = 0
        while head < len(comp):
            cur = comp[head]
            head += 1
            w_cur = 4 + cur
            row_cur = M[w_cur]
            for nxt in range(m_tail):
                if not visited[nxt] and row_cur[4 + nxt] != 0:
                    visited[nxt] = True
                    comp.append(nxt)

        s_len = len(comp)
        if s_len == 1:
            w = 4 + comp[0]
            det_k = M[w][w]
            check(det_k > 0, "tail diagonal nonpositive")
            u_vec = (M[w][0], M[w][1], M[w][2], M[w][3], 1)
            num_k = [[u_vec[a] * u_vec[b] for b in range(5)] for a in range(5)]
        else:
            u_mat = []
            b_aug = []
            for r_i in range(s_len):
                w = 4 + comp[r_i]
                u_row = [M[w][0], M[w][1], M[w][2], M[w][3], 1]
                u_mat.append(u_row)
                d_row = [M[w][4 + comp[c_i]] for c_i in range(s_len)]
                b_aug.append(d_row + u_row)

            prev = 1
            for k in range(s_len):
                piv = b_aug[k][k]
                check(piv > 0, "tail component not PD")
                nxt_aug = [r[:] for r in b_aug]
                for i in range(s_len):
                    if i == k:
                        continue
                    bik = b_aug[i][k]
                    for j in range(s_len + 5):
                        num_ij = piv * b_aug[i][j] - bik * b_aug[k][j]
                        q_ij, r_ij = divmod(num_ij, prev)
                        check(r_ij == 0, "Jordan-Bareiss remainder nonzero")
                        nxt_aug[i][j] = q_ij
                b_aug = nxt_aug
                prev = piv

            det_k = prev
            num_k = [[0] * 5 for _ in range(5)]
            for a in range(5):
                for b in range(a, 5):
                    acc = 0
                    for r_i in range(s_len):
                        acc += u_mat[r_i][a] * b_aug[r_i][s_len + b]
                    num_k[a][b] = acc
                    num_k[b][a] = acc

        g_den = math.gcd(l_den, det_k)
        m1 = fdiv(det_k, g_den)
        m2 = fdiv(l_den, g_den)
        l_den = l_den * m1
        for a in range(5):
            for b in range(5):
                S[a][b] = S[a][b] * m1 + num_k[a][b] * m2

    s44 = S[4][4]
    check(l_den > 0 and s44 > 0, "Schur denominator nonpositive")
    r_tilde = [[0] * 4 for _ in range(4)]
    for a_idx in range(4):
        for b_idx in range(a_idx, 4):
            rank1_ab = (l_den - S[a_idx][4]) * (l_den - S[b_idx][4])
            r_entry = s44 * (l_den * M[a_idx][b_idx] - S[a_idx][b_idx]) + rank1_ab
            r_tilde[a_idx][b_idx] = r_entry
            r_tilde[b_idx][a_idx] = r_entry

    ok, a_vec, _ = sylv4_scaled_det_and_witness(r_tilde)
    if ok:
        return True, None

    check(quad_form(r_tilde, a_vec) <= 0, "4x4 witness failed nonpositivity")
    mu_num = -sum((l_den - S[r_idx][4]) * a_vec[r_idx] for r_idx in range(4))
    z_proxy = [0] * n
    for w in range(4, n):
        wa = sum(M[w][r_idx] * a_vec[r_idx] for r_idx in range(4))
        rhs_w = mu_num - s44 * wa
        z_proxy[w] = fdiv(1024 * rhs_w, M[w][w])
    return False, z_proxy


def det_leibniz(mat):
    m = len(mat)
    total = 0
    indices = list(range(m))
    for perm in itertools.permutations(indices):
        inv = 0
        for i in range(m):
            for j in range(i + 1, m):
                if perm[i] > perm[j]:
                    inv += 1
        sgn = -1 if (inv % 2 == 1) else 1
        prod = sgn
        for i in range(m):
            prod = prod * mat[i][perm[i]]
        total += prod
    return total


def verify_sylvester_4x4_identity():
    samples = [
        [[2, 1, 1, 1], [1, 3, 2, 1], [1, 2, 4, 2], [1, 1, 2, 5]],
        [[3, -1, 2, 0], [-1, 4, -2, 1], [2, -2, 5, -1], [0, 1, -1, 3]],
        [[4, 2, 1, 1], [2, 2, 1, 0], [1, 1, 3, 2], [1, 0, 2, 1]],
        [[2, 1, 0, -1], [1, 2, 1, 0], [0, 1, 2, 1], [-1, 0, 1, 1]],
    ]
    for mat in samples:
        a_v = mat[0][0]
        p_v = a_v * mat[1][1] - mat[0][1] * mat[0][1]
        check(a_v > 0 and p_v > 0, "sample minor nonpositive")
        ok, _, det4_scaled = sylv4_scaled_det_and_witness(mat)
        det4_exact = det_leibniz(mat)
        check(det4_scaled == a_v * a_v * p_v * det4_exact, "sylvester 4x4 polynomial mismatch")
        check(ok == is_pd_bareiss_general(mat), "4x4 PD mismatch vs Bareiss")

    diag2_i5 = [[2 if r == c else 0 for c in range(5)] for r in range(5)]
    ok_s, _ = schur_pd_and_witness(5, diag2_i5)
    ok_d = is_pd_dense_zero_mean(5, diag2_i5)
    check(ok_s and ok_d and (ok_s == ok_d), "schur vs dense mismatch on 2I5")


def add_edge_in_place(n, mg, mb, u, v, assign_to_g):
    w_p = n - 2
    if assign_to_g:
        mg[u][u] += w_p
        mg[v][v] += w_p
        mg[u][v] -= w_p
        mg[v][u] -= w_p
        mb[u][u] += 1
        mb[v][v] += 1
        mb[u][v] += 1
        mb[v][u] += 1
    else:
        mg[u][u] += 1
        mg[v][v] += 1
        mg[u][v] += 1
        mg[v][u] += 1
        mb[u][u] += w_p
        mb[v][v] += w_p
        mb[u][v] -= w_p
        mb[v][u] -= w_p


def exhaust_p4_tree(n, mg, mb, undecided, check_dense):
    ok_g, wit_g = schur_pd_and_witness(n, mg)
    if check_dense:
        check(ok_g == is_pd_dense_zero_mean(n, mg), "Schur vs Dense mismatch on MG")
    if ok_g:
        return 1

    ok_b, wit_b = schur_pd_and_witness(n, mb)
    if check_dense:
        check(ok_b == is_pd_dense_zero_mean(n, mb), "Schur vs Dense mismatch on MB")
    if ok_b:
        return 1

    check(len(undecided) > 0, "unpruned full graph counterexample at n=" + str(n))

    span_g = max(abs(x) for x in wit_g[4:])
    span_b = max(abs(x) for x in wit_b[4:])
    if span_g <= 0:
        span_g = 1
    if span_b <= 0:
        span_b = 1

    best_idx = 0
    best_score = -1
    for idx, (u, v) in enumerate(undecided):
        dg = fdiv(1024 * abs(wit_g[u] - wit_g[v]), span_g)
        db = fdiv(1024 * abs(wit_b[u] - wit_b[v]), span_b)
        sc = dg * dg + db * db
        if sc > best_score:
            best_score = sc
            best_idx = idx

    u_pick, v_pick = undecided[best_idx]
    rest = undecided[:best_idx] + undecided[best_idx + 1 :]

    mg1 = [r[:] for r in mg]
    mb1 = [r[:] for r in mb]
    add_edge_in_place(n, mg1, mb1, u_pick, v_pick, True)
    nodes_pos = exhaust_p4_tree(n, mg1, mb1, rest, check_dense)

    mg2 = [r[:] for r in mg]
    mb2 = [r[:] for r in mb]
    add_edge_in_place(n, mg2, mb2, u_pick, v_pick, False)
    nodes_neg = exhaust_p4_tree(n, mg2, mb2, rest, check_dense)

    return 1 + nodes_pos + nodes_neg


def verify_p4_order(n, perms, run_tree, check_dense):
    total_h, rep_count, reps = count_and_collect_reps(n, perms, run_tree)
    if not run_tree:
        return total_h, rep_count, 0, 0

    root_p = [(0, 1), (1, 2), (2, 3)]
    root_n = [(0, 2), (0, 3), (1, 3)]
    all_tail_pairs = [(u, v) for u in range(4, n) for v in range(u + 1, n)]

    need_branch = 0
    branch_nodes = 0
    for h in reps:
        p_edges = list(root_p)
        n_edges = list(root_n)
        w_cur = 4
        for t_idx in range(9):
            cnt = h[t_idx]
            if cnt == 0:
                continue
            mask = TAIL_TYPES[t_idx]
            for _ in range(cnt):
                for r_idx in range(4):
                    if mask[r_idx] == 1:
                        p_edges.append((r_idx, w_cur))
                    else:
                        n_edges.append((r_idx, w_cur))
                w_cur += 1
        check(w_cur == n, "tail vertex count mismatch")

        mg = build_dual_matrix(n, p_edges, n_edges)
        mb = build_dual_matrix(n, n_edges, p_edges)

        ok_g, _ = schur_pd_and_witness(n, mg)
        if check_dense:
            check(ok_g == is_pd_dense_zero_mean(n, mg), "root MG Schur vs Dense mismatch")
        if ok_g:
            continue
        ok_b, _ = schur_pd_and_witness(n, mb)
        if check_dense:
            check(ok_b == is_pd_dense_zero_mean(n, mb), "root MB Schur vs Dense mismatch")
        if ok_b:
            continue

        need_branch += 1
        branch_nodes += exhaust_p4_tree(n, mg, mb, all_tail_pairs, check_dense)

    return total_h, rep_count, need_branch, branch_nodes


def mat_mul(a_mat, b_mat):
    m = len(a_mat)
    out = [[0] * m for _ in range(m)]
    for i in range(m):
        ai = a_mat[i]
        oi = out[i]
        for k in range(m):
            aik = ai[k]
            if aik == 0:
                continue
            bk = b_mat[k]
            for j in range(m):
                oi[j] += aik * bk[j]
    return out


def faddeev_leverrier_psd_status(g_mat):
    m = len(g_mat)
    b_cur = [[1 if r == c else 0 for c in range(m)] for r in range(m)]
    elem_sym = []
    for step in range(1, m + 1):
        gb = mat_mul(g_mat, b_cur)
        tr_val = sum(gb[idx][idx] for idx in range(m))
        c_step, rem_step = divmod(-tr_val, step)
        check(rem_step == 0, "Faddeev-LeVerrier trace not divisible")
        e_step = -c_step if (step % 2 == 1) else c_step
        elem_sym.append(e_step)
        if step < m:
            b_cur = [
                [gb[r][c] + (c_step if r == c else 0) for c in range(m)]
                for r in range(m)
            ]
    for e_val in elem_sym:
        if e_val < 0:
            return -1
    if elem_sym[-1] == 0:
        return 0
    for e_val in elem_sym:
        if e_val == 0:
            return -1
    return 1


def classify_graph_threshold(n, adj):
    seen = [False] * n
    seen[0] = True
    queue = [0]
    head = 0
    while head < len(queue):
        cur = queue[head]
        head += 1
        row = adj[cur]
        for nxt in range(n):
            if row[nxt] and not seen[nxt]:
                seen[nxt] = True
                queue.append(nxt)
    if len(queue) < n:
        return -1

    deg = [sum(adj[idx]) for idx in range(n)]
    q = n - 1
    k_mat = [[0] * n for _ in range(n)]
    for v_idx in range(n):
        k_diag_val = (n - 3) * deg[v_idx]
        k_mat[v_idx][v_idx] = k_diag_val
        for u_idx in range(v_idx + 1, n):
            if adj[v_idx][u_idx]:
                k_mat[v_idx][u_idx] = -q
                k_mat[u_idx][v_idx] = -q

    d0 = deg[0]
    d0_sq = d0 * d0
    k00 = k_mat[0][0]
    m = n - 1
    gram = [[0] * m for _ in range(m)]
    for i in range(1, n):
        di = deg[i]
        ki0 = k_mat[i][0]
        for j in range(i, n):
            dj = deg[j]
            val = di * dj * k00 - d0 * di * k_mat[0][j] - d0 * dj * ki0 + d0_sq * k_mat[i][j]
            gram[i - 1][j - 1] = val
            gram[j - 1][i - 1] = val

    if is_pd_bareiss_general(gram):
        return 1
    return faddeev_leverrier_psd_status(gram)


def exhaust_labeled_graphs(n):
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    e_total = len(pairs)
    total_masks = 1 << e_total
    full_mask = total_masks - 1
    strict_labeled = 0
    eq_labeled = 0

    for mask in range(total_masks):
        comp_mask = full_mask ^ mask
        if mask > comp_mask:
            continue
        adj_g = [[0] * n for _ in range(n)]
        adj_b = [[0] * n for _ in range(n)]
        for bit_idx, (u, v) in enumerate(pairs):
            if (mask >> bit_idx) & 1:
                adj_g[u][v] = 1
                adj_g[v][u] = 1
            else:
                adj_b[u][v] = 1
                adj_b[v][u] = 1

        cls_g = classify_graph_threshold(n, adj_g)
        if cls_g == 1:
            strict_labeled += 2
            continue
        cls_b = classify_graph_threshold(n, adj_b)
        best_cls = cls_g if cls_g >= cls_b else cls_b
        check(best_cls >= 0, "counterexample found at n=" + str(n))
        if best_cls == 1:
            strict_labeled += 2
        else:
            eq_labeled += 2

    check(strict_labeled + eq_labeled == total_masks, "labeled graph count mismatch")
    return total_masks, eq_labeled


def verify_unreduced_benchmarks(run_n6):
    adj_p4 = [
        [0, 1, 0, 0],
        [1, 0, 1, 0],
        [0, 1, 0, 1],
        [0, 0, 1, 0],
    ]
    cls_p4 = classify_graph_threshold(4, adj_p4)
    check(cls_p4 == -1, "P4 must violate n=4 threshold")

    tot5, eq5 = exhaust_labeled_graphs(5)
    check(tot5 == 1024 and eq5 == 30, "n=5 benchmark expected 1024 total and 30 equalities")

    tot6 = 0
    eq6 = 0
    if run_n6:
        tot6, eq6 = exhaust_labeled_graphs(6)
        check(tot6 == 32768 and eq6 == 0, "n=6 benchmark expected 32768 total and 0 equalities")
    return tot5, eq5, tot6, eq6


def run_fast_core_checks():
    verify_section1_identities()
    verify_analytic_tail()
    verify_track3_barrier_and_s4()
    verify_sylvester_4x4_identity()
    verify_interval_order(18, 2048, True)
    perms = build_c4_perms()
    for n in range(5, 9):
        verify_p4_order(n, perms, True, True)
    verify_unreduced_benchmarks(False)


MUTATIONS = (
    (
        "M01_ID1_SIGN",
        "rhs_id1 = (n - 2) * (eg - ",
        "norm_x) + xbx_bar",
        "rhs_id1 = (n - 2) * (eg - norm_x) - xbx_bar",
    ),
    (
        "M02_E2_DIAG",
        "rhs_e2 = l1_x * ",
        "l1_x - 2 * norm_x",
        "rhs_e2 = l1_x * l1_x - 3 * norm_x",
    ),
    (
        "M03_QUARTIC_N",
        "rhs_q4 = norm_x * norm_y + ",
        "n * sum_x2y2 + 2 * dot_xy * dot_xy",
        "rhs_q4 = norm_x * norm_y + (n - 4) * sum_x2y2 + 2 * dot_xy * dot_xy",
    ),
    (
        "M04_HAND_S3",
        "s3_hand = q * q - ",
        "8 * q + 8",
        "s3_hand = q * q - 10 * q + 8",
    ),
    (
        "M05_HAND_RAD2",
        "num_hand * num_hand > ",
        "2 * q4 * q4 * (n - 3) * (n - 3)",
        "num_hand * num_hand > 3 * q4 * q4 * (n - 3) * (n - 3)",
    ),
    (
        "M06_PAW_S4",
        "s4_paw = q * q - ",
        "18 * q + 24",
        "s4_paw = q * q - 18 * q + 48",
    ),
    (
        "M07_BP_DISC",
        "bp_gap = (n * n - 4 * n + 6) ** 2 - ",
        "(n - 2) ** 2 * ((n - 2) ** 2 + 4)",
        "bp_gap = (n * n - 4 * n + 6) ** 2 - (n - 2) ** 2 * ((n - 2) ** 2 + 5)",
    ),
    (
        "M08_CI_CEIL",
        "ci_val = ",
        "isqrt_ceil(rem_i)",
        "ci_val = math.isqrt(rem_i)",
    ),
    (
        "M09_AI_ENDPT",
        "num_e = n * ",
        "(i + 1) * (i + 1) - 2 * d2_grid",
        "num_e = n * i * i - 2 * d2_grid",
    ),
    (
        "M10_HI_CEIL",
        "hk_val = ",
        "cdiv(K * q4 * top_k * top_k, hk_denom)",
        "hk_val = fdiv(K * q4 * top_k * top_k, hk_denom)",
    ),
    (
        "M11_V_FLOOR",
        "v_val = ",
        "fdiv(K * prod_ij, d2_grid) if prod_ij > 0 else 0",
        "v_val = cdiv(K * prod_ij, d2_grid) if prod_ij > 0 else 0",
    ),
    (
        "M12_MARGIN_V2",
        "margin_ij = k2_grid + ",
        "v_val * v_val - ai_cur * H[j] - A[j] * hi_cur",
        "margin_ij = k2_grid - v_val * v_val - ai_cur * H[j] - A[j] * hi_cur",
    ),
    (
        "M13_C4_TAU",
        "return (1 - e_mask[2], ",
        "1 - e_mask[0], 1 - e_mask[3], 1 - e_mask[1])",
        "return (1 - e_mask[2], 1 - e_mask[1], 1 - e_mask[3], 1 - e_mask[0])",
    ),
    (
        "M14_DUAL_WP",
        "w_pos_edge = ",
        "n - 2",
        "w_pos_edge = n - 1",
    ),
    (
        "M15_BN_SIGN",
        "mat[u_neg][v_neg] ",
        "+= 1",
        "mat[u_neg][v_neg] -= 1",
    ),
    (
        "M16_SCHUR_R1",
        "r_entry = s44 * (l_den * M[a_idx][b_idx] - S[a_idx][b_idx]) + ",
        "rank1_ab",
        "r_entry = s44 * (l_den * M[a_idx][b_idx] - S[a_idx][b_idx]) - rank1_ab",
    ),
    (
        "M17_SYLV4_DET",
        "det4_scaled = d3_val * (p_val * u_val - r_val * r_val) - ",
        "m23_val * m23_val",
        "det4_scaled = d3_val * (p_val * u_val - r_val * r_val) - (p_val * t_val + q_val * r_val) ** 2",
    ),
    (
        "M18_KER_DIAG",
        "k_diag_val = ",
        "(n - 3) * deg[v_idx]",
        "k_diag_val = (n - 2) * deg[v_idx]",
    ),
)


def run_physical_mutations(src_text):
    check(len(MUTATIONS) >= 16, "fewer than 16 mutations")
    killed = 0
    for tag, left_half, right_half, replacement in MUTATIONS:
        target = left_half + right_half
        cnt = src_text.count(target)
        check(cnt == 1, "split-anchor count != 1 for " + tag + " got " + str(cnt))
        check(target != replacement, "noop mutation " + tag)
        mutated = src_text.replace(target, replacement, 1)
        mut_bytes = mutated.encode("ascii")
        audit_source_hygiene(mut_bytes, mutated)

        fd, tmp_path = tempfile.mkstemp(prefix="mut_nlap_", suffix=".py")
        try:
            os.close(fd)
            with open(tmp_path, "wb") as out_fh:
                out_fh.write(mut_bytes)
            proc = subprocess.run(
                [sys.executable, "-B", "-S", tmp_path, "--worker-check"],
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )
            check(proc.returncode != 0, "mutant survived: " + tag)
            killed += 1
        finally:
            if os.path.exists(tmp_path):
                os.remove(tmp_path)
    return killed


def main():
    args = sys.argv[1:]
    raw_bytes, src_text = read_self_bytes_and_text()
    audit_source_hygiene(raw_bytes, src_text)

    if "--worker-check" in args:
        run_fast_core_checks()
        return 0

    if "--order" in args:
        idx = args.index("--order")
        check(idx + 1 < len(args), "missing order value")
        n_target = int(args[idx + 1])
        check(n_target >= 5, "order must be >= 5")
        perms = build_c4_perms()
        th, rc, nb, bn = verify_p4_order(n_target, perms, True, n_target <= 10)
        sys.stdout.write(
            "ORDER " + str(n_target)
            + " hist=" + str(th)
            + " reps=" + str(rc)
            + " branch_reps=" + str(nb)
            + " tree_nodes=" + str(bn) + "\n"
        )
        return 0

    run_fast_core_checks()

    total_boxes_bp = 0
    global_min_bp = None
    key_margins = {}
    for n in range(18, 40):
        boxes_n, min_m_n = verify_interval_order(n, 2048, True)
        total_boxes_bp += boxes_n
        if global_min_bp is None or min_m_n < global_min_bp:
            global_min_bp = min_m_n
        if n in (18, 21, 39):
            key_margins[n] = (boxes_n, min_m_n)

    standalone_21 = verify_interval_order(21, 1024, False)
    standalone_39 = verify_interval_order(39, 1024, False)

    expected_reps_5_17 = (
        3, 13, 43, 129, 327, 761, 1619, 3238, 6098, 10974, 18930, 31550, 50930,
    )
    perms = build_c4_perms()
    sum_hist_17 = 0
    sum_reps_17 = 0
    p4_branch_summary = []
    for n in range(5, 18):
        do_tree = n <= 11
        do_dense = n <= 10
        th, rc, nb, bn = verify_p4_order(n, perms, do_tree, do_dense)
        check(rc == expected_reps_5_17[n - 5], "table rep mismatch at n=" + str(n))
        sum_hist_17 += th
        sum_reps_17 += rc
        if do_tree:
            p4_branch_summary.append((n, nb, bn))

    check(sum_hist_17 == 497419, "total histograms 5..17 != 497419")
    check(sum_reps_17 == 124615, "total reps 5..17 != 124615")

    tot5, eq5, tot6, eq6 = verify_unreduced_benchmarks(True)
    killed = run_physical_mutations(src_text)

    digest = hashlib.sha256(
        (
            str(total_boxes_bp) + ":" + str(global_min_bp)
            + ":" + str(standalone_21) + ":" + str(standalone_39)
            + ":" + str(p4_branch_summary) + ":" + str((tot5, eq5, tot6, eq6, killed))
        ).encode("ascii")
    ).hexdigest()[:16]

    lines = [
        "INDEPENDENT_COLD_AUDIT_5_487_VERIFIER PASS",
        "HYGIENE ascii7=1 slash_count=0 ast_div=0 fl_type=0 assert_count=0",
        "ANALYTIC_TAIL sharp_fail_38=1 closed_39_to_487=1 track3_s4_barrier_18_20=1",
        "INTERVAL_18_39_D2048 boxes=" + str(total_boxes_bp) + " min_margin=" + str(global_min_bp)
        + " n18=" + str(key_margins[18][0]) + ":" + str(key_margins[18][1])
        + " n21=" + str(key_margins[21][0]) + ":" + str(key_margins[21][1])
        + " n39=" + str(key_margins[39][0]) + ":" + str(key_margins[39][1]),
        "STANDALONE_NO_BP_D1024 n21=" + str(standalone_21[0]) + ":" + str(standalone_21[1])
        + " n39=" + str(standalone_39[0]) + ":" + str(standalone_39[1]),
        "P4_CENSUS_5_17 hist=" + str(sum_hist_17) + " reps=" + str(sum_reps_17)
        + " tree_5_11_ok=1 schur_eq_dense_5_10=1",
        "UNREDUCED p4_n4_viol=1 n5=" + str(tot5) + ":eq" + str(eq5)
        + " n6=" + str(tot6) + ":eq" + str(eq6),
        "PHYSICAL_MUTATIONS killed=" + str(killed) + " digest=" + digest,
    ]
    sys.stdout.write("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
