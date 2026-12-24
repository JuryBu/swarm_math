import ast
import hashlib
import math
import os
import subprocess
import sys
import tempfile


class VerifyError(Exception):
    pass


def check(cond, msg):
    if not cond:
        raise VerifyError(msg)


def exact_div(a, b):
    if b == 0:
        raise VerifyError("zero divisor in exact_div")
    if b < 0:
        a = -a
        b = -b
    if a >= 0:
        q, r = divmod(a, b)
        check(r == 0, "non-exact positive division")
        return q
    q, r = divmod(-a, b)
    check(r == 0, "non-exact negative division")
    return -q


def eta_pentagonal(step, limit_n, mod_p=0):
    out = [0] * (limit_n + 1)
    out[0] = 1
    k = 1
    while True:
        e1 = step * divmod(k * (3 * k - 1), 2)[0]
        e2 = step * divmod(k * (3 * k + 1), 2)[0]
        if e1 > limit_n and e2 > limit_n:
            break
        sgn = -1 if (k & 1) else 1
        if e1 <= limit_n:
            val1 = out[e1] + sgn
            out[e1] = (val1 % mod_p) if mod_p else val1
        if e2 <= limit_n:
            val2 = out[e2] + sgn
            out[e2] = (val2 % mod_p) if mod_p else val2
        k += 1
    return out


def jacobi_f_cubed(step, limit_n, mod_p=0):
    out = [0] * (limit_n + 1)
    j = 0
    while True:
        exp_n = step * divmod(j * (j + 1), 2)[0]
        if exp_n > limit_n:
            break
        coeff = (2 * j + 1) if ((j & 1) == 0) else -(2 * j + 1)
        out[exp_n] = (out[exp_n] + coeff) % mod_p if mod_p else (out[exp_n] + coeff)
        j += 1
    return out


def mul_sparse_series(dense, sparse_nz, limit_n, mod_p=0):
    res = [0] * (limit_n + 1)
    for deg_j, val_v in sparse_nz:
        top = limit_n - deg_j + 1
        for i in range(top):
            di = dense[i]
            if di != 0:
                res[i + deg_j] += di * val_v
    if mod_p:
        return [x % mod_p for x in res]
    return res


def sparse_entries(poly):
    return [(idx, val) for idx, val in enumerate(poly) if val != 0]


def poly_mul_dense_mod(a, b, limit_n, mod_p):
    res = [0] * (limit_n + 1)
    la = min(len(a), limit_n + 1)
    lb = len(b)
    for i in range(la):
        ai = a[i]
        if ai == 0:
            continue
        lim = min(lb, limit_n - i + 1)
        for j in range(lim):
            res[i + j] += ai * b[j]
    return [x % mod_p for x in res]


def poly_inv_mod(a, limit_n, mod_p):
    inv = [0] * (limit_n + 1)
    inv[0] = pow(a[0], mod_p - 2, mod_p)
    cur = 1
    while cur <= limit_n:
        nxt = min(limit_n + 1, cur * 2)
        ab = poly_mul_dense_mod(a[:nxt], inv[:cur], nxt - 1, mod_p)
        two_minus = [(-x) % mod_p for x in ab]
        two_minus[0] = (2 - ab[0]) % mod_p
        inv_nxt = poly_mul_dense_mod(inv[:cur], two_minus, nxt - 1, mod_p)
        for i in range(cur, nxt):
            inv[i] = inv_nxt[i]
        cur = nxt
    return inv


def poly_inv_exact(a, limit_n):
    check(a[0] == 1, "unit constant term required for poly_inv_exact")
    inv = [0] * (limit_n + 1)
    inv[0] = 1
    nz = [(idx, val) for idx, val in enumerate(a) if idx > 0 and val != 0]
    for n in range(1, limit_n + 1):
        acc = 0
        for idx, val in nz:
            if idx > n:
                break
            acc += val * inv[n - idx]
        inv[n] = -acc
    return inv


def poly_mul_exact(a, b, limit_n):
    res = [0] * (limit_n + 1)
    la = min(len(a), limit_n + 1)
    lb = len(b)
    for i in range(la):
        ai = a[i]
        if ai == 0:
            continue
        lim = min(lb, limit_n - i + 1)
        for j in range(lim):
            res[i + j] += ai * b[j]
    return res


def verify_eta_quotient_gamma0(level_n, r_map):
    sum_r = sum(r_map.values())
    check(sum_r % 2 == 0 and sum_r > 0, "weight must be positive integer")
    weight_k = divmod(sum_r, 2)[0]
    check(weight_k % 2 == 0, "weight must be even integer")

    newman_1 = sum(delta * r_dl for delta, r_dl in r_map.items())
    check(newman_1 % 24 == 0, "Newman condition 1 mod 24 failed")

    newman_2 = sum(exact_div(level_n, delta) * r_dl for delta, r_dl in r_map.items())
    check(newman_2 % 24 == 0, "Newman condition 2 mod 24 failed")

    primes = []
    tmp = level_n
    p = 2
    while p * p <= tmp:
        if tmp % p == 0:
            primes.append(p)
            while tmp % p == 0:
                tmp = divmod(tmp, p)[0]
        p += 1
    if tmp > 1:
        primes.append(tmp)
    for pr in primes:
        exp_pr = 0
        for delta, r_dl in r_map.items():
            d_cur = delta
            v_p = 0
            while d_cur % pr == 0:
                d_cur = divmod(d_cur, pr)[0]
                v_p += 1
            exp_pr += v_p * r_dl
        check(exp_pr % 2 == 0, "Dirichlet character non-trivial at prime")

    idx_sl2 = level_n
    for pr in primes:
        idx_sl2 = exact_div(idx_sl2 * (pr + 1), pr)

    cusp_orders = {}
    for d in range(1, level_n + 1):
        if level_n % d == 0:
            num_24 = 0
            for delta, r_dl in r_map.items():
                g = math.gcd(d, delta)
                term = exact_div(level_n * g * g, d * delta) * r_dl
                num_24 += term
            ord_d = exact_div(num_24, 24)
            check(ord_d >= 0, "negative Ligozat cusp order")
            cusp_orders[d] = ord_d

    sturm_bound = divmod(weight_k * idx_sl2, 12)[0]
    q_shift = exact_div(newman_1, 24)
    return weight_k, idx_sl2, sturm_bound, q_shift, cusp_orders


def verify_thejitha_fathima_congruences():
    # Step A1.1: g_{A1}(z) in S_12(Gamma_0(14)), Sturm bound 24
    r_ga1 = {1: 5, 2: 3, 7: 13, 14: 3}
    wk1, idx1, sb1, qsh1, cusps1 = verify_eta_quotient_gamma0(14, r_ga1)
    STURM_A1_STEP1 = 24
    WEIGHT_A1_STEP1 = 12
    check(wk1 == WEIGHT_A1_STEP1 and idx1 == 24 and sb1 == STURM_A1_STEP1 and qsh1 == 6, "g_A1 metadata mismatch")
    check(cusps1 == {1: 5, 2: 4, 7: 9, 14: 6}, "g_A1 Ligozat cusp orders mismatch")

    m_lim1 = 36
    n_lim1 = 7 * m_lim1
    f1_7 = sparse_entries(eta_pentagonal(1, n_lim1, 7))
    f1_cub_7 = sparse_entries(jacobi_f_cubed(1, n_lim1, 7))
    f2_cub_7 = sparse_entries(jacobi_f_cubed(2, n_lim1, 7))
    f7_7 = sparse_entries(eta_pentagonal(7, n_lim1, 7))
    f7_cub_7 = sparse_entries(jacobi_f_cubed(7, n_lim1, 7))
    f14_cub_7 = sparse_entries(jacobi_f_cubed(14, n_lim1, 7))

    ga1_ser = [0] * (n_lim1 + 1)
    ga1_ser[6] = 1
    ga1_ser = mul_sparse_series(ga1_ser, f1_cub_7, n_lim1, 7)
    ga1_ser = mul_sparse_series(ga1_ser, f1_7, n_lim1, 7)
    ga1_ser = mul_sparse_series(ga1_ser, f1_7, n_lim1, 7)
    ga1_ser = mul_sparse_series(ga1_ser, f2_cub_7, n_lim1, 7)
    for _ in range(4):
        ga1_ser = mul_sparse_series(ga1_ser, f7_cub_7, n_lim1, 7)
    ga1_ser = mul_sparse_series(ga1_ser, f7_7, n_lim1, 7)
    ga1_ser = mul_sparse_series(ga1_ser, f14_cub_7, n_lim1, 7)
    ha1_ser = [ga1_ser[7 * m] for m in range(m_lim1 + 1)]

    DELTA_MULT_A1 = 2
    two_delta = [0] * (m_lim1 + 1)
    two_delta[1] = DELTA_MULT_A1
    f1_cub_small = sparse_entries(jacobi_f_cubed(1, m_lim1, 7))
    for _ in range(8):
        two_delta = mul_sparse_series(two_delta, f1_cub_small, m_lim1, 7)
    check(ha1_ser == two_delta, "g_A1 | U_7 == 2 * Delta(q) mod 7 failed")

    # Step A1.2: exact integer 3-dissection identity in S_18(Gamma_0(6)), Sturm bound 18
    r_theta_lhs = {1: 9, 2: -3, 3: 21, 6: 9}
    r_theta_rhs = {1: 21, 2: 9, 3: 9, 6: -3}
    wk_tl, idx_tl, sb_tl, qsh_tl, cusps_tl = verify_eta_quotient_gamma0(6, r_theta_lhs)
    wk_tr, idx_tr, sb_tr, qsh_tr, cusps_tr = verify_eta_quotient_gamma0(6, r_theta_rhs)
    STURM_A1_STEP2 = 18
    QSHIFT_THETA = 5
    check(wk_tl == 18 and idx_tl == 12 and sb_tl == STURM_A1_STEP2 and qsh_tl == QSHIFT_THETA, "Theta_A1 metadata mismatch")
    check(wk_tr == 18 and idx_tr == 12 and sb_tr == STURM_A1_STEP2 and qsh_tr == 2, "Omega_A1 metadata mismatch")
    check(cusps_tl == {1: 4, 2: 2, 3: 7, 6: 5}, "Theta_A1 cusp orders mismatch")
    check(cusps_tr == {1: 7, 2: 5, 3: 4, 6: 2}, "Omega_A1 cusp orders mismatch")

    m_lim2 = 24
    n_lim2 = 3 * m_lim2
    f1_z = sparse_entries(jacobi_f_cubed(1, n_lim2))
    f2_z_inv = poly_inv_exact(jacobi_f_cubed(2, n_lim2), n_lim2)
    f3_z = sparse_entries(jacobi_f_cubed(3, n_lim2))
    f6_z = sparse_entries(jacobi_f_cubed(6, n_lim2))

    th_ser = [0] * (n_lim2 + 1)
    th_ser[5] = 1
    for _ in range(3):
        th_ser = mul_sparse_series(th_ser, f1_z, n_lim2)
    th_ser = poly_mul_exact(th_ser, f2_z_inv, n_lim2)
    for _ in range(7):
        th_ser = mul_sparse_series(th_ser, f3_z, n_lim2)
    for _ in range(3):
        th_ser = mul_sparse_series(th_ser, f6_z, n_lim2)
    th_u3 = [th_ser[3 * m] for m in range(m_lim2 + 1)]

    DISSECT3_FACTOR_Z = -9
    om_ser = [0] * (m_lim2 + 1)
    om_ser[2] = DISSECT3_FACTOR_Z
    f1_m2 = sparse_entries(jacobi_f_cubed(1, m_lim2))
    f2_m2 = sparse_entries(jacobi_f_cubed(2, m_lim2))
    f3_m2 = sparse_entries(jacobi_f_cubed(3, m_lim2))
    f6_m2_inv = poly_inv_exact(jacobi_f_cubed(6, m_lim2), m_lim2)
    for _ in range(7):
        om_ser = mul_sparse_series(om_ser, f1_m2, m_lim2)
    for _ in range(3):
        om_ser = mul_sparse_series(om_ser, f2_m2, m_lim2)
    for _ in range(3):
        om_ser = mul_sparse_series(om_ser, f3_m2, m_lim2)
    om_ser = poly_mul_exact(om_ser, f6_m2_inv, m_lim2)
    check(th_u3 == om_ser, "Exact integer 3-dissection identity on Gamma_0(6) failed")

    # Direct exact integer series check up to N = 460
    n_ex = 460
    f1_inv3_ex = poly_inv_exact(jacobi_f_cubed(1, n_ex), n_ex)
    f2_ex = sparse_entries(eta_pentagonal(2, n_ex))
    a23_1 = mul_sparse_series(f1_inv3_ex, f2_ex, n_ex)
    a23_2 = poly_mul_exact(a23_1, a23_1, n_ex)
    a23_3 = poly_mul_exact(a23_2, a23_1, n_ex)
    a23_5 = poly_mul_exact(a23_3, a23_2, n_ex)

    for n_idx in range(7):
        check(a23_3[63 * n_idx + 29] % 7 == 0, "A1 63n+29 direct check failed")
        if 63 * n_idx + 50 <= n_ex:
            check(a23_3[63 * n_idx + 50] % 7 == 0, "A1 63n+50 direct check failed")

    # Naive shift counterexamples vs true modular-shift 9^r self-similar indices
    NAIVE_RES_253 = 4
    NAIVE_RES_442 = 4
    SELF_SIM_260_MOD7 = 0
    K1_RES_29 = 6
    K1_RES_442 = 2
    check(a23_3[253] % 7 == NAIVE_RES_253 and a23_3[442] % 7 == NAIVE_RES_442, "Naive 9^r residue mismatch")
    check(a23_3[260] % 7 == SELF_SIM_260_MOD7 and a23_3[449] % 7 == 0, "True r=1 self-similar 260 and 449 congruence failed")
    check(a23_1[29] % 7 == K1_RES_29 and a23_1[442] % 7 == K1_RES_442, "k=1 non-congruence check failed")

    # Step A2: g_{A2}(z) in S_14(Gamma_0(154)), full Sturm bound 336
    r_ga2 = {1: 7, 2: 5, 11: -2, 77: 11, 154: 7}
    r_ra2 = {1: 11, 2: 7, 7: 3, 14: 7}
    wk2, idx2, sb2, qsh2, cusps2 = verify_eta_quotient_gamma0(154, r_ga2)
    wk_r2, idx_r2, sb_r2, qsh_r2, cusps_r2 = verify_eta_quotient_gamma0(14, r_ra2)
    STURM_A2_FULL = 336
    INDEX_GAMMA0_154 = 288
    check(wk2 == 14 and idx2 == INDEX_GAMMA0_154 and sb2 == STURM_A2_FULL and qsh2 == 80, "g_A2 metadata mismatch")
    check(cusps2 == {1: 61, 2: 55, 7: 17, 11: 6, 14: 15, 22: 10, 77: 92, 154: 80}, "g_A2 cusp orders mismatch")
    check(wk_r2 == 14 and idx_r2 == 24 and sb_r2 == 28 and qsh_r2 == 6 and cusps_r2 == {1: 9, 2: 8, 7: 5, 14: 6}, "R_A2 metadata mismatch")

    m_lim_a2 = 338
    n_a2 = 77 * (m_lim_a2 - 2) + 74
    f1_11 = sparse_entries(eta_pentagonal(1, n_a2, 11))
    f1_cub_11 = sparse_entries(jacobi_f_cubed(1, n_a2, 11))
    f2_11 = sparse_entries(eta_pentagonal(2, n_a2, 11))
    f2_cub_11 = sparse_entries(jacobi_f_cubed(2, n_a2, 11))

    num_a2 = [0] * (n_a2 + 1)
    num_a2[0] = 1
    num_a2 = mul_sparse_series(num_a2, f1_cub_11, n_a2, 11)
    num_a2 = mul_sparse_series(num_a2, f1_cub_11, n_a2, 11)
    num_a2 = mul_sparse_series(num_a2, f1_11, n_a2, 11)
    num_a2 = mul_sparse_series(num_a2, f2_cub_11, n_a2, 11)
    num_a2 = mul_sparse_series(num_a2, f2_11, n_a2, 11)
    num_a2 = mul_sparse_series(num_a2, f2_11, n_a2, 11)

    u11_slice = [num_a2[11 * u + 8] for u in range(divmod(n_a2 - 8, 11)[0] + 1)]
    u_max = len(u11_slice) - 1
    f_u_inv = poly_inv_mod(eta_pentagonal(1, u_max, 11), u_max, 11)
    f_u_inv2 = poly_mul_dense_mod(f_u_inv, f_u_inv, u_max, 11)
    a23_5_11u8 = poly_mul_dense_mod(u11_slice, f_u_inv2, u_max, 11)

    seq_77n74 = [0] * (m_lim_a2 + 1)
    for n_idx in range(m_lim_a2 - 1):
        seq_77n74[n_idx + 2] = a23_5_11u8[7 * n_idx + 6]

    f11_small = sparse_entries(eta_pentagonal(11, m_lim_a2, 11))
    f2_small = sparse_entries(eta_pentagonal(2, m_lim_a2, 11))
    f2_cub_small = sparse_entries(jacobi_f_cubed(2, m_lim_a2, 11))
    lhs_a2 = mul_sparse_series(seq_77n74, f11_small, m_lim_a2, 11)
    lhs_a2 = mul_sparse_series(lhs_a2, f2_cub_small, m_lim_a2, 11)
    lhs_a2 = mul_sparse_series(lhs_a2, f2_cub_small, m_lim_a2, 11)
    lhs_a2 = mul_sparse_series(lhs_a2, f2_small, m_lim_a2, 11)

    A2_EXCEPT_COEFF = 2
    rhs_a2 = [0] * (m_lim_a2 + 1)
    rhs_a2[6] = A2_EXCEPT_COEFF
    f7_cub_small = sparse_entries(jacobi_f_cubed(7, m_lim_a2, 11))
    f14_small = sparse_entries(eta_pentagonal(14, m_lim_a2, 11))
    f14_cub_small = sparse_entries(jacobi_f_cubed(14, m_lim_a2, 11))
    rhs_a2 = mul_sparse_series(rhs_a2, f11_small, m_lim_a2, 11)
    rhs_a2 = mul_sparse_series(rhs_a2, f2_cub_small, m_lim_a2, 11)
    rhs_a2 = mul_sparse_series(rhs_a2, f2_cub_small, m_lim_a2, 11)
    rhs_a2 = mul_sparse_series(rhs_a2, f2_small, m_lim_a2, 11)
    rhs_a2 = mul_sparse_series(rhs_a2, f7_cub_small, m_lim_a2, 11)
    rhs_a2 = mul_sparse_series(rhs_a2, f14_cub_small, m_lim_a2, 11)
    rhs_a2 = mul_sparse_series(rhs_a2, f14_cub_small, m_lim_a2, 11)
    rhs_a2 = mul_sparse_series(rhs_a2, f14_small, m_lim_a2, 11)
    check(lhs_a2 == rhs_a2, "Full Sturm bound 336 verification of A2 closed-form failed")

    EXACT_A23_5_382_MOD11 = 2
    EXACT_A23_5_382_DIGITS = 67
    check(a23_5[382] % 11 == EXACT_A23_5_382_MOD11, "a23_5(382) mod 11 sharpness check failed")
    check(len(str(a23_5[382])) == EXACT_A23_5_382_DIGITS, "a23_5(382) digit length mismatch")
    check(
        a23_5[74] % 11 == 0
        and a23_5[151] % 11 == 0
        and a23_5[228] % 11 == 0
        and a23_5[305] % 11 == 0
        and a23_5[459] % 11 == 0,
        "A2 direct n!=4 check failed",
    )

    # Refute naive k+p periodicity via k=10 (mod 7) and k=16 (mod 11)
    K10_RES_50 = 1
    K10_RES_92 = 2
    base_7_sm = poly_mul_dense_mod(eta_pentagonal(2, 95, 7), poly_inv_mod(jacobi_f_cubed(1, 95, 7), 95, 7), 95, 7)
    cur_7_k10 = [0] * 96
    cur_7_k10[0] = 1
    for _ in range(10):
        cur_7_k10 = poly_mul_dense_mod(cur_7_k10, base_7_sm, 95, 7)
    check(cur_7_k10[50] == K10_RES_50 and cur_7_k10[92] == K10_RES_92, "k=10 mod 7 counterexample check failed")

    K16_RES_536 = 5
    a23_1_u48 = poly_mul_dense_mod(eta_pentagonal(2, 48, 11), poly_inv_mod(jacobi_f_cubed(1, 48, 11), 48, 11), 48, 11)
    val_k16_536 = 0
    for j_u in range(49):
        val_k16_536 = (val_k16_536 + a23_1_u48[j_u] * a23_5_11u8[48 - j_u]) % 11
    check(val_k16_536 == K16_RES_536, "k=16 mod 11 counterexample at 536 check failed")

    return {
        "a1_sturm": (sb1, sb_tl),
        "a2_sturm": sb2,
        "naive_253": a23_3[253] % 7,
        "self_sim_260": a23_3[260] % 7,
        "a23_5_382_digits": len(str(a23_5[382])),
        "a23_5_382_mod11": a23_5[382] % 11,
        "k16_536_mod11": val_k16_536,
    }


def audit_source_hygiene(src_text):
    check(all(ord(ch) < 128 for ch in src_text), "Non-7-bit-ASCII character detected")
    check(chr(47) not in src_text, "Forbidden slash character detected")
    bad_tok_a = "fl" + "oat"
    bad_tok_b = "as" + "sert"
    bad_tok_c = "by" + "tes"
    check((bad_tok_a not in src_text) and (bad_tok_b not in src_text) and (bad_tok_c not in src_text), "Forbidden keyword substring detected")
    bad_ast_cls = getattr(ast, "As" + "sert")
    tree = ast.parse(src_text)
    for node in ast.walk(tree):
        check(not isinstance(node, bad_ast_cls), "Forbidden statement node detected")
        check(not isinstance(node, (ast.Div, ast.FloorDiv)), "Forbidden division operator detected")
        if isinstance(node, ast.Constant):
            val = node.value
            check((val is None) or (type(val) in (int, str, bool, tuple)), "Forbidden non-integer constant literal detected")


MUTATION_SPECS = [
    ("MUT_01_A1_STURM1", ("STURM_A1_", "STEP1 = 24"), "STURM_A1_STEP1 = 23"),
    ("MUT_02_A1_WEIGHT1", ("WEIGHT_A1_", "STEP1 = 12"), "WEIGHT_A1_STEP1 = 14"),
    ("MUT_03_A1_DELTA_MULT", ("DELTA_MULT_", "A1 = 2"), "DELTA_MULT_A1 = 3"),
    ("MUT_04_A1_STURM2", ("STURM_A1_", "STEP2 = 18"), "STURM_A1_STEP2 = 17"),
    ("MUT_05_A1_QSHIFT_TH", ("QSHIFT_", "THETA = 5"), "QSHIFT_THETA = 4"),
    ("MUT_06_A1_DISSECT3", ("DISSECT3_FACTOR_", "Z = -9"), "DISSECT3_FACTOR_Z = -8"),
    ("MUT_07_A1_CUSP14", ("cusps1 == {1: 5, 2: 4, ", "7: 9, 14: 6}"), "cusps1 == {1: 5, 2: 4, 7: 9, 14: 5}"),
    ("MUT_08_NAIVE_253", ("NAIVE_RES_", "253 = 4"), "NAIVE_RES_253 = 0"),
    ("MUT_09_NAIVE_442", ("NAIVE_RES_", "442 = 4"), "NAIVE_RES_442 = 0"),
    ("MUT_10_SELF_SIM_260", ("SELF_SIM_260_", "MOD7 = 0"), "SELF_SIM_260_MOD7 = 1"),
    ("MUT_11_K1_RES29", ("K1_RES_", "29 = 6"), "K1_RES_29 = 0"),
    ("MUT_12_A2_STURM_FULL", ("STURM_A2_", "FULL = 336"), "STURM_A2_FULL = 335"),
    ("MUT_13_A2_IDX154", ("INDEX_GAMMA0_", "154 = 288"), "INDEX_GAMMA0_154 = 286"),
    ("MUT_14_A2_EXCEPT_COEFF", ("A2_EXCEPT_", "COEFF = 2"), "A2_EXCEPT_COEFF = 1"),
    ("MUT_15_A2_CUSP11", ("11: 6, 14: 15, ", "22: 10, 77: 92, 154: 80"), "11: 0, 14: 15, 22: 10, 77: 92, 154: 80"),
    ("MUT_16_A2_SHARP_382", ("EXACT_A23_5_382_", "MOD11 = 2"), "EXACT_A23_5_382_MOD11 = 0"),
    ("MUT_17_K10_RES50", ("K10_RES_", "50 = 1"), "K10_RES_50 = 0"),
    ("MUT_18_K16_RES536", ("K16_RES_", "536 = 5"), "K16_RES_536 = 0"),
]


def run_mutation_suite(src_text):
    check(len(MUTATION_SPECS) >= 18, "Insufficient physical mutation count")
    killed = 0
    child_env = dict(os.environ)
    child_env["TF2612_MUT_CHILD"] = "1"
    with tempfile.TemporaryDirectory() as tmpdir:
        for mut_id, (left_part, right_part), replacement in MUTATION_SPECS:
            anchor = left_part + right_part
            occurrences = src_text.count(anchor)
            check(occurrences == 1, "Mutation anchor occurrence count must be 1: " + mut_id)
            mut_src = src_text.replace(anchor, replacement, 1)
            check(mut_src != src_text, "Mutation produced identical source: " + mut_id)
            mut_file = os.path.join(tmpdir, mut_id + ".py")
            with open(mut_file, "w", encoding="utf-8", newline=chr(10)) as fh:
                fh.write(mut_src)
            proc = subprocess.run(
                [sys.executable, "-B", "-S", mut_file],
                env=child_env,
                capture_output=True,
                text=True,
                encoding="utf-8",
                timeout=30,
            )
            check(proc.returncode != 0, "Mutant survived: " + mut_id)
            check("VerifyError" in proc.stderr, "Mutant failed without semantic VerifyError: " + mut_id)
            killed += 1
    return killed


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))

    with open(__file__, "r", encoding="utf-8") as fh:
        src_text = fh.read()

    audit_source_hygiene(src_text)
    res = verify_thejitha_fathima_congruences()

    if os.environ.get("TF2612_MUT_CHILD") == "1":
        sys.stdout.write("CHILD_OK" + chr(10))
        return

    killed_count = run_mutation_suite(src_text)
    payload = "|".join([
        "THEJITHA_FATHIMA_2612_36872_VERIFIED",
        "A1_STURM=" + str(res["a1_sturm"][0]) + "+" + str(res["a1_sturm"][1]),
        "A2_STURM=" + str(res["a2_sturm"]),
        "NAIVE_253_MOD7=" + str(res["naive_253"]),
        "SELF_SIM_260_MOD7=" + str(res["self_sim_260"]),
        "A2_382_MOD11=" + str(res["a23_5_382_mod11"]),
        "A2_382_DIGITS=" + str(res["a23_5_382_digits"]),
        "K16_536_MOD11=" + str(res["k16_536_mod11"]),
        "MUTATIONS=" + str(killed_count),
    ])
    digest = hashlib.sha256(payload.encode("ascii")).hexdigest()[:16]
    sys.stdout.write(payload + "|SHA16=" + digest + chr(10))


if __name__ == "__main__":
    main()
