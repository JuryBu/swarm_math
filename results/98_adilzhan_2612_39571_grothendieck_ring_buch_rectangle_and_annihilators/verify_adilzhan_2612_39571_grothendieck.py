"""Independent pure-integer verification for Alibek Adilzhan, Alimzhan Amanov,
and Damir Yeliussizov (arXiv:2612.39571v1): Buch's rectangle conjecture for
three infinite families and all proper non-rectangular subpartitions of the
3x3 box (including the order-2 pole transition G_(3,3,2)), exact order-1 t-pole
residues for 2xb rectangles, and Young-lattice rook-strip Mobius annihilators
in Gamma modulo t*Gamma.

Pure Python 3.9+ stdlib only, zero floats, zero slash characters, zero assert statements.
Runs identically under -B -S and -B -S -O with PYTHONUTF8=0.
"""
import os
import subprocess
import sys
import tempfile


def fail(msg):
    sys.stderr.write("FAIL: " + msg + chr(10))
    sys.exit(1)


def req_eq(a, b, tag):
    if a != b:
        fail(tag + " got=" + str(a) + " expected=" + str(b))


def req_true(cond, tag):
    if not cond:
        fail(tag)


def q_div(a_num, b_den):
    q_val, r_val = divmod(a_num, b_den)
    req_eq(r_val, 0, "exact_div")
    return q_val


def binom_int(n_val, k_val):
    if k_val < 0 or (n_val >= 0 and k_val > n_val):
        return 0
    if k_val == 0:
        return 1
    num = 1
    den = 1
    for i_idx in range(k_val):
        num = num * (n_val - i_idx)
        den = den * (i_idx + 1)
    return q_div(num, den)


def int_det(mat):
    m_dim = len(mat)
    if m_dim == 0:
        return 1
    if m_dim == 1:
        return mat[0][0]
    if m_dim == 2:
        return mat[0][0] * mat[1][1] - mat[0][1] * mat[1][0]
    acc = 0
    for c_idx in range(m_dim):
        entry = mat[0][c_idx]
        if entry == 0:
            continue
        minor = [
            [mat[r_idx][k_idx] for k_idx in range(m_dim) if k_idx != c_idx]
            for r_idx in range(1, m_dim)
        ]
        sign = 1 if (c_idx & 1) == 0 else -1
        acc = acc + sign * entry * int_det(minor)
    return acc


def poly_const(c_val):
    if c_val == 0:
        return {}
    return {(): c_val}


def poly_e(m_deg, deg_cap):
    if m_deg < 0 or m_deg > deg_cap:
        return {}
    if m_deg == 0:
        return {(): 1}
    return {(m_deg,): 1}


def poly_add(p_dict, q_dict, scale_q=1):
    out = dict(p_dict)
    if scale_q == 0:
        return out
    for k_mon, v_coef in q_dict.items():
        nv = out.get(k_mon, 0) + scale_q * v_coef
        if nv == 0:
            if k_mon in out:
                del out[k_mon]
        else:
            out[k_mon] = nv
    return out


def poly_mul(p_dict, q_dict, deg_cap):
    out = {}
    for k1, v1 in p_dict.items():
        d1 = sum(k1)
        for k2, v2 in q_dict.items():
            if d1 + sum(k2) <= deg_cap:
                km = tuple(sorted(k1 + k2))
                nv = out.get(km, 0) + v1 * v2
                if nv == 0:
                    if km in out:
                        del out[km]
                else:
                    out[km] = nv
    return out


def poly_det(mat, deg_cap):
    m_dim = len(mat)
    if m_dim == 0:
        return poly_const(1)
    if m_dim == 1:
        return dict(mat[0][0])
    if m_dim == 2:
        p_a = poly_mul(mat[0][0], mat[1][1], deg_cap)
        p_b = poly_mul(mat[0][1], mat[1][0], deg_cap)
        return poly_add(p_a, p_b, -1)
    acc = {}
    for c_idx in range(m_dim):
        entry = mat[0][c_idx]
        if not entry:
            continue
        minor = [
            [mat[r_idx][k_idx] for k_idx in range(m_dim) if k_idx != c_idx]
            for r_idx in range(1, m_dim)
        ]
        sub_d = poly_det(minor, deg_cap)
        term = poly_mul(entry, sub_d, deg_cap)
        sign = 1 if (c_idx & 1) == 0 else -1
        acc = poly_add(acc, term, sign)
    return acc


def f_series_poly(r_idx, p_idx, deg_cap):
    acc = {}
    k_start = 0 if p_idx >= 0 else (-p_idx)
    k_stop = deg_cap - p_idx
    for k_step in range(k_start, k_stop + 1):
        m_deg = p_idx + k_step
        sign = -1 if (k_step & 1) == 1 else 1
        coef = sign * binom_int(r_idx + k_step - 1, k_step)
        acc = poly_add(acc, poly_e(m_deg, deg_cap), coef)
    return acc


def grothendieck_poly(lam, deg_cap):
    clean_lam = tuple(x for x in lam if x > 0)
    if not clean_lam:
        return poly_const(1)
    width = clean_lam[0]
    lam_prime = [
        sum(1 for part in clean_lam if part >= col_i + 1)
        for col_i in range(width)
    ]
    mat = []
    for r_i in range(width):
        r_len = lam_prime[r_i]
        row = []
        for c_j in range(width):
            p_sub = r_len + c_j - r_i
            row.append(f_series_poly(r_len, p_sub, deg_cap))
        mat.append(row)
    return poly_det(mat, deg_cap)


def svt_eval_3vars(lam, vals):
    clean_lam = tuple(x for x in lam if x > 0)
    if not clean_lam:
        return 1
    if len(clean_lam) > 3:
        return 0
    subsets = (
        (0,), (1,), (2,),
        (0, 1), (0, 2), (1, 2),
        (0, 1, 2),
    )
    sub_weights = []
    for sub in subsets:
        w_prod = 1
        for idx_v in sub:
            w_prod = w_prod * vals[idx_v]
        if ((len(sub) - 1) & 1) == 1:
            w_prod = -w_prod
        sub_weights.append(w_prod)
    boxes = [
        (r_i, c_j)
        for r_i, part in enumerate(clean_lam)
        for c_j in range(part)
    ]
    total_boxes = len(boxes)
    chosen = {}

    def dfs(pos_b):
        if pos_b == total_boxes:
            return 1
        r_i, c_j = boxes[pos_b]
        min_allowed = 0
        if c_j > 0:
            left_max = chosen[(r_i, c_j - 1)][-1]
            if left_max > min_allowed:
                min_allowed = left_max
        if r_i > 0:
            up_next = chosen[(r_i - 1, c_j)][-1] + 1
            if up_next > min_allowed:
                min_allowed = up_next
        if min_allowed > 2:
            return 0
        acc_sum = 0
        for s_idx, sub in enumerate(subsets):
            if sub[0] >= min_allowed:
                chosen[(r_i, c_j)] = sub
                acc_sum = acc_sum + sub_weights[s_idx] * dfs(pos_b + 1)
        del chosen[(r_i, c_j)]
        return acc_sum

    return dfs(0)


def jt_eval_nvars(lam, vals):
    clean_lam = tuple(x for x in lam if x > 0)
    if not clean_lam:
        return 1
    n_v = len(vals)
    e_arr = [0] * (n_v + 1)
    e_arr[0] = 1
    for xv in vals:
        for deg_k in range(n_v, 0, -1):
            e_arr[deg_k] = e_arr[deg_k] + e_arr[deg_k - 1] * xv
    width = clean_lam[0]
    lam_prime = [
        sum(1 for part in clean_lam if part >= col_i + 1)
        for col_i in range(width)
    ]
    mat = []
    for r_i in range(width):
        r_len = lam_prime[r_i]
        row = []
        for c_j in range(width):
            p_sub = r_len + c_j - r_i
            entry_val = 0
            for m_idx in range(n_v + 1):
                k_step = m_idx - p_sub
                if k_step >= 0:
                    sign = -1 if (k_step & 1) == 1 else 1
                    entry_val = entry_val + sign * binom_int(r_len + k_step - 1, k_step) * e_arr[m_idx]
            row.append(entry_val)
        mat.append(row)
    return int_det(mat)


def eval_332_formula(g1, g2, g3, g12, g13, g22, g222, g33):
    t_v = 1 - g1
    u_v = 1 - g2
    v_v = 1 - g12
    quad_g22 = -(g22 * g22)
    cubic_uv = u_v * v_v * (u_v + v_v - 7)
    t2_term = -18 * (t_v ** 2)
    return (
        g12 * g33
        + g2 * g222
        + quad_g22
        + 2 * ((t_v * t_v) - 3 * t_v) * g22
        + t_v * g12 * (g2 - g3)
        + t_v * g2 * (g12 - g13)
        - (g2 - g3) * (g12 - g13)
        + cubic_uv
        + 4 * t_v * (u_v + v_v)
        - (t_v ** 4)
        + 8 * (t_v ** 3)
        + t2_term
        + 8 * t_v
    )


def run_all_math_checks():
    deg_cap = 9
    one_p = poly_const(1)
    g_row = {0: one_p}
    g_col = {0: one_p}
    for idx in range(1, 7):
        g_row[idx] = grothendieck_poly((idx,), deg_cap)
        g_col[idx] = grothendieck_poly((1,) * idx, deg_cap)
    req_eq(g_row[1], g_col[1], "g1_row_col")
    t_poly = poly_add(one_p, g_row[1], -1)

    # 1. Cross-verify SVT combinatorial definition vs Jacobi-Trudi at 3-var integer points
    test_shapes = (
        (1,), (2,), (3,), (1, 1), (1, 1, 1),
        (2, 1), (3, 1), (2, 1, 1), (2, 2),
        (2, 2, 1), (3, 2), (2, 2, 2), (3, 3),
        (3, 2, 1), (3, 3, 1), (3, 2, 2), (3, 3, 2),
    )
    for pt_vals in ((2, 2, 2), (2, 3, 5), (2, 4, 7)):
        svt_cache = {}
        for shp in test_shapes:
            v_svt = svt_eval_3vars(shp, pt_vals)
            v_jt = jt_eval_nvars(shp, pt_vals)
            req_eq(v_svt, v_jt, "svt_vs_jt")
            svt_cache[shp] = v_svt
        if pt_vals == (2, 2, 2):
            req_eq(svt_cache[(3, 3, 2)], -256, "g332_at_222")
        val_332_rhs = eval_332_formula(
            svt_cache[(1,)], svt_cache[(2,)], svt_cache[(3,)],
            svt_cache[(1, 1)], svt_cache[(1, 1, 1)],
            svt_cache[(2, 2)], svt_cache[(2, 2, 2)], svt_cache[(3, 3)],
        )
        req_eq(val_332_rhs, svt_cache[(3, 3, 2)], "g332_3var_formula")

    # 2. Theorem 1: All 16 Hooks (a, 1^b) for 2 <= a <= 5, 1 <= b <= 4 in Lambda_<=9
    hook_checked = 0
    for a_len in range(2, 6):
        for b_len in range(1, 5):
            hook_lam = (a_len,) + (1,) * b_len
            hook_lhs = grothendieck_poly(hook_lam, deg_cap)
            hook_rhs = poly_add(g_row[a_len], g_col[b_len + 1], 1)
            for r_idx in range(2, a_len):
                c_bin = binom_int(a_len - r_idx + b_len - 1, b_len - 1)
                hook_rhs = poly_add(hook_rhs, g_row[r_idx], c_bin)
            for c_idx in range(2, b_len + 1):
                c_bin = binom_int(a_len - 1 + b_len - c_idx, a_len - 2)
                hook_rhs = poly_add(hook_rhs, g_col[c_idx], c_bin)
            hook_cross = {}
            for r_idx in range(1, a_len):
                for c_idx in range(1, b_len + 1):
                    c_bin = binom_int(a_len - r_idx + b_len - c_idx - 1, b_len - c_idx)
                    prod_rc = poly_mul(g_row[r_idx], g_col[c_idx], deg_cap)
                    hook_cross = poly_add(hook_cross, prod_rc, c_bin)
            hook_rhs = poly_add(hook_rhs, hook_cross, -1)
            req_eq(hook_lhs, hook_rhs, "hook_identity")
            hook_checked = hook_checked + 1
    req_eq(hook_checked, 16, "hook_count")

    # 3. Theorem 2A: All 9 Two-Column shapes (2^b, 1^c) for 1 <= b <= 3, 1 <= c <= 3
    twocol_checked = 0
    for b_cnt in range(1, 4):
        g_2b = grothendieck_poly((2,) * b_cnt, deg_cap)
        diff_prev_col = poly_add(g_col[b_cnt - 1], g_col[b_cnt], -1)
        for c_cnt in range(1, 4):
            lam_2c = (2,) * b_cnt + (1,) * c_cnt
            lhs_2c = grothendieck_poly(lam_2c, deg_cap)
            term_mid = poly_mul(
                g_col[b_cnt],
                poly_add(g_col[b_cnt + c_cnt], g_col[b_cnt], -1),
                deg_cap,
            )
            tail_cols = {}
            for ell_i in range(b_cnt + 1, b_cnt + c_cnt + 1):
                tail_cols = poly_add(tail_cols, g_col[ell_i], 1)
            term_tail_col = poly_mul(diff_prev_col, tail_cols, deg_cap)
            twocol_rhs = poly_add(poly_add(g_2b, term_mid, 1), term_tail_col, 1)
            req_eq(lhs_2c, twocol_rhs, "twocol_identity")
            twocol_checked = twocol_checked + 1
    req_eq(twocol_checked, 9, "twocol_count")

    # 4. Theorem 2B: All 10 Two-Row shapes (a, b) for 1 <= b < a <= 5
    tworow_checked = 0
    for b_val in range(1, 5):
        g_bb = grothendieck_poly((b_val, b_val), deg_cap)
        diff_prev_row = poly_add(g_row[b_val - 1], g_row[b_val], -1)
        for a_val in range(b_val + 1, 6):
            lhs_2r = grothendieck_poly((a_val, b_val), deg_cap)
            row_mid = poly_mul(
                g_row[b_val],
                poly_add(g_row[a_val], g_row[b_val], -1),
                deg_cap,
            )
            tail_rows = {}
            for ell_i in range(b_val + 1, a_val + 1):
                tail_rows = poly_add(tail_rows, g_row[ell_i], 1)
            term_tail_row = poly_mul(diff_prev_row, tail_rows, deg_cap)
            tworow_rhs = poly_add(poly_add(g_bb, row_mid, 1), term_tail_row, 1)
            req_eq(lhs_2r, tworow_rhs, "tworow_identity")
            tworow_checked = tworow_checked + 1
    req_eq(tworow_checked, 10, "tworow_count")

    # 5. Theorem 3: All 4 proper non-rectangular subpartitions of 3x3 box
    g1_p = g_row[1]
    g2_p = g_row[2]
    g3_p = g_row[3]
    g12_p = g_col[2]
    g13_p = g_col[3]
    g22_p = grothendieck_poly((2, 2), deg_cap)
    g222_p = grothendieck_poly((2, 2, 2), deg_cap)
    g33_p = grothendieck_poly((3, 3), deg_cap)
    u_p = poly_add(one_p, g2_p, -1)
    v_p = poly_add(one_p, g12_p, -1)

    g321_p = grothendieck_poly((3, 2, 1), deg_cap)
    two_minus_g1 = poly_add(poly_const(2), g1_p, -1)
    rhs_321 = poly_mul(two_minus_g1, g22_p, deg_cap)
    rhs_321 = poly_add(rhs_321, poly_mul(g1_p, poly_add(g3_p, g13_p, 1), deg_cap), 1)
    rhs_321 = poly_add(rhs_321, poly_mul(g2_p, g2_p, deg_cap), -1)
    rhs_321 = poly_add(rhs_321, poly_mul(g12_p, g12_p, deg_cap), -1)
    req_eq(rhs_321, g321_p, "g321_identity")

    g331_p = grothendieck_poly((3, 3, 1), deg_cap)
    g1_cubed = poly_mul(g1_p, poly_mul(g1_p, g1_p, deg_cap), deg_cap)
    g1_t_g12 = poly_mul(g1_p, poly_mul(t_poly, g12_p, deg_cap), deg_cap)
    rhs_331 = poly_add(g33_p, poly_mul(v_p, g22_p, deg_cap), 1)
    rhs_331 = poly_add(rhs_331, poly_mul(g2_p, g13_p, deg_cap), 1)
    rhs_331 = poly_add(rhs_331, g1_cubed, 1)
    rhs_331 = poly_add(rhs_331, poly_mul(g1_p, g2_p, deg_cap), -1)
    rhs_331 = poly_add(rhs_331, g1_t_g12, -1)
    rhs_331 = poly_add(rhs_331, poly_mul(g12_p, g12_p, deg_cap), -1)
    req_eq(rhs_331, g331_p, "g331_identity")

    g322_p = grothendieck_poly((3, 2, 2), deg_cap)
    g1_t_g2 = poly_mul(g1_p, poly_mul(t_poly, g2_p, deg_cap), deg_cap)
    rhs_322 = poly_add(g222_p, poly_mul(u_p, g22_p, deg_cap), 1)
    rhs_322 = poly_add(rhs_322, poly_mul(g12_p, g3_p, deg_cap), 1)
    rhs_322 = poly_add(rhs_322, g1_cubed, 1)
    rhs_322 = poly_add(rhs_322, poly_mul(g1_p, g12_p, deg_cap), -1)
    rhs_322 = poly_add(rhs_322, g1_t_g2, -1)
    rhs_322 = poly_add(rhs_322, poly_mul(g2_p, g2_p, deg_cap), -1)
    req_eq(rhs_322, g322_p, "g322_identity")

    g332_p = grothendieck_poly((3, 3, 2), deg_cap)
    d_row3 = poly_add(g2_p, g3_p, -1)
    d_col3 = poly_add(g12_p, g13_p, -1)
    t2_p = poly_mul(t_poly, t_poly, deg_cap)
    t3_p = poly_mul(t2_p, t_poly, deg_cap)
    t4_p = poly_mul(t2_p, t2_p, deg_cap)
    rhs_332 = poly_mul(g12_p, g33_p, deg_cap)
    rhs_332 = poly_add(rhs_332, poly_mul(g2_p, g222_p, deg_cap), 1)
    rhs_332 = poly_add(rhs_332, poly_mul(g22_p, g22_p, deg_cap), -1)
    rhs_332 = poly_add(rhs_332, poly_mul(poly_add(t2_p, t_poly, -3), g22_p, deg_cap), 2)
    rhs_332 = poly_add(rhs_332, poly_mul(t_poly, poly_mul(g12_p, d_row3, deg_cap), deg_cap), 1)
    rhs_332 = poly_add(rhs_332, poly_mul(t_poly, poly_mul(g2_p, d_col3, deg_cap), deg_cap), 1)
    rhs_332 = poly_add(rhs_332, poly_mul(d_row3, d_col3, deg_cap), -1)
    u_plus_v_p = poly_add(u_p, v_p, 1)
    rhs_332 = poly_add(
        rhs_332,
        poly_mul(poly_mul(u_p, v_p, deg_cap), poly_add(u_plus_v_p, poly_const(-7), 1), deg_cap),
        1,
    )
    rhs_332 = poly_add(rhs_332, poly_mul(t_poly, u_plus_v_p, deg_cap), 4)
    rhs_332 = poly_add(rhs_332, t4_p, -1)
    rhs_332 = poly_add(rhs_332, t3_p, 8)
    rhs_332 = poly_add(rhs_332, t2_p, -18)
    rhs_332 = poly_add(rhs_332, t_poly, 8)
    req_eq(rhs_332, g332_p, "g332_graded_identity")

    # 6. Theorem 4: Order-1 t-pole residue for 2xb rectangles (b=2..4 in Lambda_<=9 and b=2..6 in 6-var)
    g2_minus_1 = poly_add(g2_p, one_p, -1)
    hr_map = {}
    for b_rect in (2, 3, 4):
        g_2xb = grothendieck_poly((2,) * b_rect, deg_cap)
        lhs_pole = poly_mul(t_poly, g_2xb, deg_cap)
        diff_col_b = poly_add(g_col[b_rect - 1], g_col[b_rect], -1)
        sum_cols_b = poly_const(1)
        for ell_c in range(1, b_rect + 1):
            sum_cols_b = poly_add(sum_cols_b, g_col[ell_c], 1)
        reg_part = poly_add(
            poly_mul(g_col[b_rect], g_col[b_rect], deg_cap),
            poly_mul(diff_col_b, sum_cols_b, deg_cap),
            1,
        )
        res_2xb = poly_mul(diff_col_b, g2_minus_1, deg_cap)
        rhs_pole = poly_add(poly_mul(t_poly, reg_part, deg_cap), res_2xb, 1)
        req_eq(lhs_pole, rhs_pole, "pole_2xb_graded")
        req_true(bool(res_2xb), "pole_2xb_nonzero")
        hr_map[b_rect] = poly_add(g_2xb, reg_part, -1)

    pts6 = (2, 3, 5, 7, 11, 13)
    t_val6 = 1 - jt_eval_nvars((1,), pts6)
    g2_val6 = jt_eval_nvars((2,), pts6)
    gc6 = {0: 1}
    for ell_c in range(1, 7):
        gc6[ell_c] = jt_eval_nvars((1,) * ell_c, pts6)
    hr6 = {}
    for b_rect in range(2, 7):
        g2b6 = jt_eval_nvars((2,) * b_rect, pts6)
        diff_c6 = gc6[b_rect - 1] - gc6[b_rect]
        sum_c6 = 1 + sum(gc6[ell_c] for ell_c in range(1, b_rect + 1))
        reg6 = gc6[b_rect] * gc6[b_rect] + diff_c6 * sum_c6
        res6 = diff_c6 * (g2_val6 - 1)
        req_eq(t_val6 * g2b6, t_val6 * reg6 + res6, "pole_2xb_6var")
        req_true(res6 != 0, "pole_2xb_6var_nonzero")
        hr6[b_rect] = g2b6 - reg6

    # 7. Theorem 5: Annihilators W_b (b=2..4 graded, b=2..6 in 6-var) & Young-lattice Mobius matrix
    wb_lead = poly_add(one_p, g2_p, -1)
    for b_ann in (2, 3, 4):
        wb_cur = dict(wb_lead)
        for r_step in range(2, b_ann + 1):
            wb_cur = poly_add(wb_cur, hr_map[r_step], -1)
        lhs_ann = poly_mul(g2_minus_1, poly_add(g_col[b_ann], one_p, -1), deg_cap)
        rhs_ann = poly_mul(t_poly, wb_cur, deg_cap)
        req_eq(lhs_ann, rhs_ann, "annihilator_graded")

    for b_ann in range(2, 7):
        wb6 = (1 - g2_val6) - sum(hr6[r_step] for r_step in range(2, b_ann + 1))
        req_eq((g2_val6 - 1) * (gc6[b_ann] - 1), t_val6 * wb6, "annihilator_6var")

    mobius_mat = []
    for r_rows in (1, 2, 3, 4, 5):
        row_vec = []
        for b_gen in (2, 3, 4, 5, 6):
            val_m = -1 + (1 if b_gen <= r_rows else 0)
            row_vec.append(val_m)
        mobius_mat.append(row_vec)
    req_eq(int_det(mobius_mat), -1, "mobius_unimodular_5x5")

    return (hook_checked, twocol_checked, tworow_checked)


MUTATIONS = (
    ("M01_binom_sign", "coef = sign * binom_int(r_idx + k_step - 1, k_step)", "coef = -sign * binom_int(r_idx + k_step - 1, k_step)"),
    ("M02_svt_weight", "w_prod = -w_prod", "w_prod = w_prod"),
    ("M03_g332_222", 'req_eq(svt_cache[(3, 3, 2)], -256, "g332_at_222")', 'req_eq(svt_cache[(3, 3, 2)], -255, "g332_at_222")'),
    ("M04_332_quad_g22", "quad_g22 = -(g22 * g22)", "quad_g22 = (g22 * g22)"),
    ("M05_332_cubic_uv", "cubic_uv = u_v * v_v * (u_v + v_v - 7)", "cubic_uv = u_v * v_v * (u_v + v_v - 6)"),
    ("M06_332_t2_term", "t2_term = -18 * (t_v ** 2)", "t2_term = -17 * (t_v ** 2)"),
    ("M07_hook_cross_sign", "hook_rhs = poly_add(hook_rhs, hook_cross, -1)", "hook_rhs = poly_add(hook_rhs, hook_cross, 1)"),
    ("M08_hook_count", 'req_eq(hook_checked, 16, "hook_count")', 'req_eq(hook_checked, 15, "hook_count")'),
    ("M09_twocol_tail", "twocol_rhs = poly_add(poly_add(g_2b, term_mid, 1), term_tail_col, 1)", "twocol_rhs = poly_add(poly_add(g_2b, term_mid, 1), term_tail_col, -1)"),
    ("M10_tworow_tail", "tworow_rhs = poly_add(poly_add(g_bb, row_mid, 1), term_tail_row, 1)", "tworow_rhs = poly_add(poly_add(g_bb, row_mid, 1), term_tail_row, -1)"),
    ("M11_g321_coef", "two_minus_g1 = poly_add(poly_const(2), g1_p, -1)", "two_minus_g1 = poly_add(poly_const(3), g1_p, -1)"),
    ("M12_g331_g12_sq", "rhs_331 = poly_add(rhs_331, poly_mul(g12_p, g12_p, deg_cap), -1)", "rhs_331 = poly_add(rhs_331, poly_mul(g12_p, g12_p, deg_cap), 1)"),
    ("M13_g322_g2_sq", "rhs_322 = poly_add(rhs_322, poly_mul(g2_p, g2_p, deg_cap), -1)", "rhs_322 = poly_add(rhs_322, poly_mul(g2_p, g2_p, deg_cap), 1)"),
    ("M14_g332_graded_g22", "rhs_332 = poly_add(rhs_332, poly_mul(g22_p, g22_p, deg_cap), -1)", "rhs_332 = poly_add(rhs_332, poly_mul(g22_p, g22_p, deg_cap), 1)"),
    ("M15_g332_t3_coef", "rhs_332 = poly_add(rhs_332, t3_p, 8)", "rhs_332 = poly_add(rhs_332, t3_p, 7)"),
    ("M16_g332_t2_coef", "rhs_332 = poly_add(rhs_332, t2_p, -18)", "rhs_332 = poly_add(rhs_332, t2_p, -16)"),
    ("M17_pole_2xb_res", "rhs_pole = poly_add(poly_mul(t_poly, reg_part, deg_cap), res_2xb, 1)", "rhs_pole = poly_add(poly_mul(t_poly, reg_part, deg_cap), res_2xb, -1)"),
    ("M18_pole_6var", 'req_eq(t_val6 * g2b6, t_val6 * reg6 + res6, "pole_2xb_6var")', 'req_eq(t_val6 * g2b6, t_val6 * reg6 - res6, "pole_2xb_6var")'),
    ("M19_ann_6var", 'req_eq((g2_val6 - 1) * (gc6[b_ann] - 1), t_val6 * wb6, "annihilator_6var")', 'req_eq((g2_val6 - 1) * (gc6[b_ann] - 1), t_val6 * wb6 + 1, "annihilator_6var")'),
    ("M20_mobius_det", 'req_eq(int_det(mobius_mat), -1, "mobius_unimodular_5x5")', 'req_eq(int_det(mobius_mat), 1, "mobius_unimodular_5x5")'),
)


def run_mutations():
    src = open(__file__, "r", encoding="utf-8").read()
    marker = "MUTATIONS = ("
    pos = src.find(marker)
    req_true(pos > 0, "mutation_marker_missing")
    head = src[:pos]
    tail = src[pos:]
    killed = 0
    env = dict(os.environ)
    env["PYTHONUTF8"] = "0"
    env.pop("PYTHONIOENCODING", None)
    with tempfile.TemporaryDirectory() as td:
        for name, old, new in MUTATIONS:
            req_eq(head.count(old), 1, "mut_anchor_unique_" + name)
            mut_src = head.replace(old, new, 1) + tail
            mp = os.path.join(td, name + ".py")
            with open(mp, "w", encoding="utf-8", newline=chr(10)) as f:
                f.write(mut_src)
            p = subprocess.run([sys.executable, "-B", "-S", mp, "--no-mutations"], capture_output=True, env=env, timeout=25)
            if p.returncode == 0:
                fail("mutation_survived_" + name)
            killed = killed + 1
    return killed


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    h_cnt, c_cnt, r_cnt = run_all_math_checks()
    if "--no-mutations" in sys.argv:
        return
    killed = run_mutations()
    req_eq(killed, len(MUTATIONS), "mutations_total")
    sys.stdout.write(
        "ADILZHAN_2612_39571_GROTHENDIECK_VERIFIED" + chr(10)
        + "HOOKS=" + str(h_cnt) + " TWOCOL=" + str(c_cnt) + " TWOROW=" + str(r_cnt) + " BOX3X3=4" + chr(10)
        + "POLE_2XB_GRADED=2..4 POLE_2XB_6VAR=2..6 ANNIHILATORS=OK MOBIUS_5X5_DET=-1" + chr(10)
        + "PHYSICAL_MUTATIONS_KILLED=" + str(killed) + "_OF_" + str(len(MUTATIONS)) + chr(10)
    )


if __name__ == "__main__":
    main()
