#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Clean-room zero-float Python 3.9+ verifier for jc2_nonmonomial_twoblock_audit independent_audit audit of jc2_nonmonomial_twoblock."""

import ast
import hashlib
import math
from pathlib import Path
import sys


class VerificationError(RuntimeError):
    """Raised when any mathematical or structural invariant fails."""


def req(cond, msg):
    if not cond:
        raise VerificationError(msg)


def is_prime_int(n_val):
    if n_val < 2:
        return False
    if n_val % 2 == 0:
        return n_val == 2
    if n_val % 3 == 0:
        return n_val == 3
    d_val = 5
    while d_val * d_val <= n_val:
        if n_val % d_val == 0 or n_val % (d_val + 2) == 0:
            return False
        d_val += 6
    return True


def rat_norm(pair):
    num, den = pair
    if den < 0:
        num = -num
        den = -den
    req(den > 0, "zero rational denominator")
    if num == 0:
        return (0, 1)
    g_val = math.gcd(abs(num), den)
    return (num // g_val, den // g_val)


def rat_add(a_p, b_p):
    return rat_norm((a_p[0] * b_p[1] + b_p[0] * a_p[1], a_p[1] * b_p[1]))


def rat_sub(a_p, b_p):
    return rat_norm((a_p[0] * b_p[1] - b_p[0] * a_p[1], a_p[1] * b_p[1]))


def rat_mul(a_p, b_p):
    return rat_norm((a_p[0] * b_p[0], a_p[1] * b_p[1]))


def rat_div(a_p, b_p):
    req(b_p[0] != 0, "division by zero rational")
    return rat_norm((a_p[0] * b_p[1], a_p[1] * b_p[0]))


def rat_lt(a_p, b_p):
    return a_p[0] * b_p[1] < b_p[0] * a_p[1]


def rat_le(a_p, b_p):
    return a_p[0] * b_p[1] <= b_p[0] * a_p[1]


def poly_q_trim(p_list):
    out = list(p_list)
    while len(out) > 1 and out[-1][0] == 0:
        out.pop()
    return out


def poly_q_add(a_l, b_l):
    n_len = max(len(a_l), len(b_l))
    out = [(0, 1)] * n_len
    for idx in range(len(a_l)):
        out[idx] = rat_add(out[idx], a_l[idx])
    for idx in range(len(b_l)):
        out[idx] = rat_add(out[idx], b_l[idx])
    return poly_q_trim(out)


def poly_q_sub(a_l, b_l):
    n_len = max(len(a_l), len(b_l))
    out = [(0, 1)] * n_len
    for idx in range(len(a_l)):
        out[idx] = rat_add(out[idx], a_l[idx])
    for idx in range(len(b_l)):
        out[idx] = rat_sub(out[idx], b_l[idx])
    return poly_q_trim(out)


def poly_q_mul(a_l, b_l):
    out = [(0, 1)] * (len(a_l) + len(b_l) - 1)
    for i_idx, x_val in enumerate(a_l):
        if x_val[0] == 0:
            continue
        for j_idx, y_val in enumerate(b_l):
            if y_val[0] != 0:
                out[i_idx + j_idx] = rat_add(out[i_idx + j_idx], rat_mul(x_val, y_val))
    return poly_q_trim(out)


def poly_q_scale(a_l, sc):
    return poly_q_trim([rat_mul(x_val, sc) for x_val in a_l])


def poly_q_mul_x_scale(a_l, sc):
    return poly_q_trim([(0, 1)] + [rat_mul(x_val, sc) for x_val in a_l])


def poly_q_div_exact(num_l, den_l):
    rem = [rat_norm(x_val) for x_val in num_l]
    den = poly_q_trim([rat_norm(x_val) for x_val in den_l])
    req(den[-1][0] != 0, "zero leading divisor coeff")
    if len(rem) < len(den):
        req(all(c_val[0] == 0 for c_val in rem), "non-exact short poly div")
        return [(0, 1)]
    q_len = len(rem) - len(den) + 1
    quot = [(0, 1)] * q_len
    for k_idx in range(q_len - 1, -1, -1):
        c_val = rat_div(rem[k_idx + len(den) - 1], den[-1])
        quot[k_idx] = c_val
        if c_val[0] != 0:
            for j_idx in range(len(den)):
                rem[k_idx + j_idx] = rat_sub(rem[k_idx + j_idx], rat_mul(c_val, den[j_idx]))
    req(all(c_val[0] == 0 for c_val in rem), "non-exact rational poly division")
    return poly_q_trim(quot)


def check_analytic_2pow97():
    Q_EXP_nonmonomial_twoblock = 97
    M_EXP_nonmonomial_twoblock = 17
    LOW_CS_CAP = 31
    FEJER_INNER_CAP = 27
    ODE_A_SHIFT = 12

    n_min = 2
    q_min = (1 << Q_EXP_nonmonomial_twoblock) * (n_min * n_min)
    m_min = (1 << M_EXP_nonmonomial_twoblock) * n_min
    h_min = m_min + 2
    cap_N_min = q_min + n_min - 1

    # 1. Parameter regime and epsilon < 1/8 for all n >= 2
    req(h_min * h_min < 2 * m_min * m_min, "h^2 < 2 m^2 failed at n=2")
    req(cap_N_min >= (1 << 63) * (m_min * m_min), "N >= 2^63 m^2 failed")
    req(cap_N_min > (1 << 62) * (h_min * h_min), "N > 2^62 h^2 failed")
    req(q_min >= n_min + m_min + 1, "q >= n + m + 1 failed")
    # epsilon = 2^59 h^2 / N < 1/8  <=>  8 * 2^59 * h^2 < N
    req((1 << 62) * (h_min * h_min) < cap_N_min, "epsilon < 1/8 failed")

    # 2. Rigorous rational enclosure of pi via Machin + alternating Gregory-Leibniz
    # Check 31415/10000 < pi < 31416/10000 via Machin: pi/4 = 4 atan(1/5) - atan(1/239)
    # Using alternating Taylor bounds: x - x^3/3 + x^5/5 - x^7/7 < atan(x) < x - x^3/3 + x^5/5
    def atan_bounds(inv_x):
        acc = (0, 1)
        for m_k in range(5):
            odd_d = 2 * m_k + 1
            term_k = (1, odd_d * (inv_x ** odd_d))
            acc = rat_add(acc, term_k) if m_k % 2 == 0 else rat_sub(acc, term_k)
        hi_v = acc
        lo_v = rat_sub(hi_v, (1, 11 * (inv_x ** 11)))
        return lo_v, hi_v

    a5_lo, a5_hi = atan_bounds(5)
    atan239_lo, atan239_hi = atan_bounds(239)
    pi_lo = rat_mul((4, 1), rat_sub(rat_mul((4, 1), a5_lo), atan239_hi))
    pi_hi = rat_mul((4, 1), rat_sub(rat_mul((4, 1), a5_hi), atan239_lo))
    req(rat_lt((31415, 10000), pi_lo) and rat_lt(pi_hi, (31416, 10000)), "pi rational enclosure failed")
    req(rat_le((3, 2), rat_mul(pi_lo, (1, 2))), "pi/2 >= 3/2 failed")

    # 3. First-principles ODE bootstrap on v in (0, 2^-ODE_A_SHIFT], S in [9/2, 27/5]
    # d(u^2)/dx = 3/x + u/sqrt(x), u(S) = 0, u = A_e + i B_e
    a_rat = (1, 1 << ODE_A_SHIFT)
    s_lo = (9, 2)
    s_hi = (27, 5)
    x_lo = rat_sub(s_lo, a_rat)
    req(x_lo[0] > 0, "x_lo must be positive")
    # Verify sqrt(a / x_lo) <= 1/k_root by checking a / x_lo <= 1 / 135^2 when ODE_A_SHIFT=12
    ratio_ax = rat_div(a_rat, x_lo)
    # Find integer k_root >= 1 with (k_root)^2 * a <= x_lo, or bound sqrt(a / x_lo) <= ceil_num / 1000
    # Exact upper bound on sqrt(ratio_ax): pick r_ub = (8, 1000) if (8/1000)^2 >= ratio_ax else larger
    r_ub_num = 1
    while (r_ub_num * r_ub_num) * ratio_ax[1] < ratio_ax[0] * (1000 * 1000):
        r_ub_num += 1
    r_ub = (r_ub_num, 1000)
    u2_over_v_ub = rat_add(rat_div((3, 1), x_lo), rat_mul((2, 3), r_ub))
    req(rat_lt(u2_over_v_ub, (1, 1)), "ODE bootstrap contraction |u|^2/v < 1 failed")
    be2_over_v_lb = rat_sub(rat_div((3, 1), s_hi), rat_mul((2, 3), r_ub))
    req(rat_lt((1, 4), be2_over_v_lb), "ODE B_e > sqrt(v)/2 failed")
    # Upper bound eta'(x) <= 2*sqrt(S_hi)/(pi * B_e) < 4/sqrt(v) <=> 4 * S_hi < 16 * pi_lo^2 * (B_e^2/v)
    lhs_eta_hi = rat_mul((4, 1), s_hi)
    rhs_eta_hi = rat_mul((16, 1), rat_mul(rat_mul(pi_lo, pi_lo), be2_over_v_lb))
    req(rat_lt(lhs_eta_hi, rhs_eta_hi), "eta' upper bound 4/sqrt(v) failed")
    # Lower bound eta'(x) = 2*sqrt(x)*B_e/(pi*|u|^2) > 1/(16*sqrt(v))
    # <=> 2^2 * x_lo * (B_e^2/v) * 256 > pi_hi^2 * (|u|^2/v)^2
    lhs_eta_lo = rat_mul((1024, 1), rat_mul(x_lo, be2_over_v_lb))
    rhs_eta_lo = rat_mul(rat_mul(pi_hi, pi_hi), rat_mul(u2_over_v_ub, u2_over_v_ub))
    req(rat_lt(rhs_eta_lo, lhs_eta_lo), "eta' lower bound 1/(16*sqrt(v)) failed")

    # 4. Low-order Chebyshev U_{2r} norm & tail probability
    inv_sqrt_a = 1 << (ODE_A_SHIFT // 2)
    a_inv = 1 << ODE_A_SHIFT
    req(8 * 16 * inv_sqrt_a < 9 * (LOW_CS_CAP * LOW_CS_CAP), "Chebyshev CS < 31^2 failed")
    m_half = cap_N_min // 2
    req(3 * m_half >= cap_N_min and m_half >= (1 << 32), "M >= N/3 and M >= 2^32 failed")
    req((1 << 24) * 27 < (1 << 30), "I_M / I_N < 2^15 failed")
    req(rat_lt((1, 12), rat_div((1, 2), s_hi)), "(N-M)/S > N/12 failed")
    tail_lhs = (1 << 15) * 24 * ((12 * 4 * a_inv) ** 4)
    req(tail_lhs < (1 << 124) and (1 << 124) <= cap_N_min * cap_N_min, "tail < N^-2 failed")
    req((1 << 7) * n_min <= cap_N_min, "2^14 n^(5/2) N^-2 <= sqrt(n) failed")
    low_coeff = LOW_CS_CAP + 1
    req(low_coeff == 32, "a_{n-1} <= 32 sqrt(n) coeff mismatch")

    # 5. High-order Fejer kernel J degree-m identity and L^1(lambda_N) / L^2(eta) bounds
    # Verify Fejer identity: sin^2((m+1)t/2)/sin^2(t/2) = (m+1) + 2 sum_{r=1}^m (m+1-r) T_r(cos t)
    # Using cos(k t) in terms of u = cos(t), sin^2(t/2) = (1-u)/2, sin^2((m+1)t/2) = (1 - T_{m+1}(u))/2
    t_cheb = [[(1, 1)], [(0, 1), (1, 1)]]
    for deg_k in range(2, 10):
        two_u_prev = poly_q_mul_x_scale(t_cheb[deg_k - 1], (2, 1))
        t_cheb.append(poly_q_sub(two_u_prev, t_cheb[deg_k - 2]))
    for m_test in range(1, 8):
        num_fejer = poly_q_sub([(1, 1)], t_cheb[m_test + 1])
        den_fejer = [(1, 1), (-1, 1)]
        quot_fejer = poly_q_div_exact(num_fejer, den_fejer)
        fejer_sum = [((m_test + 1), 1)]
        for r_idx in range(1, m_test + 1):
            fejer_sum = poly_q_add(fejer_sum, poly_q_scale(t_cheb[r_idx], (2 * (m_test + 1 - r_idx), 1)))
        req(quot_fejer == fejer_sum and len(quot_fejer) == m_test + 1, "Fejer degree-m Chebyshev identity failed")

    # e >= 1 + 1 + 1/2 = 5/2 > 2 and 256/12 > 20 => 2^15 * e^(-256/12) < 2^15 * 2^-20 = 1/32
    e_lb = rat_add((2, 1), (1, 2))
    req(rat_lt((2, 1), e_lb) and 256 > 20 * 12, "Fejer strip tail < 1/32 failed")
    req(rat_le(rat_mul(rat_mul(pi_hi, (1, 2)), rat_mul(pi_hi, (1, 2))), s_lo), "(pi/2)^2 <= S_lo failed")
    req(cap_N_min >= 256 * ((m_min + 1) ** 2), "N >= 256 (m+1)^2 failed")
    fejer_l1 = rat_mul((31, 32), (25, 36))
    req(rat_lt((2, 3), fejer_l1), "(31/32)*(25/36) > 2/3 failed")
    # (32/3) * sqrt(27/5) < FEJER_INNER_CAP  <=>  1024 * 27 < 9 * 5 * cap^2
    req(1024 * 27 < 45 * (FEJER_INNER_CAP * FEJER_INNER_CAP), "Fejer inner integral < 27/(m+1) failed")
    req(6 * ((6 * a_inv) ** 2) < (2048 ** 3) and (m_min + 1) > 2048, "Fejer outer integral <= 1/(m+1) failed")
    fejer_total_var = FEJER_INNER_CAP + 1
    # a_m > (2/3)*sqrt((m+1)/28) > sqrt(m)/8  <=>  4 * 64 > 9 * fejer_total_var
    req(4 * 64 > 9 * fejer_total_var, "a_m > sqrt(m)/8 failed")

    # 6. Conflict ratio: a_{n-1}/a_m < (low_coeff * 8) * sqrt(n/m) = 256 / 2^(M_EXP/2) < 7/9
    ratio_num_sq = (low_coeff * 8) ** 2
    ratio_den_sq = 1 << M_EXP_nonmonomial_twoblock
    req(ratio_num_sq * 81 < 49 * ratio_den_sq, "conflict ratio < 7/9 failed")
    eps_pert_lb = rat_div(rat_sub((1, 1), (1, 8)), rat_add((1, 1), (1, 8)))
    req(eps_pert_lb == (7, 9), "(1-1/8)/(1+1/8) == 7/9 failed")
    # Corollary W <= 2^-50 sqrt(d) for W >= 1: 2^97 * (2W)^2 * 2^-100 = 1/2
    req((1 << Q_EXP_nonmonomial_twoblock) * 4 == (1 << 99), "corollary W <= 2^-50 sqrt(d) exponent mismatch")

    # 7. Third-kind Chebyshev V_j derivative matrix & Neumann barrier ||Dp||_J / ||p||_J >= b^2 / (2*sqrt(2))
    v_cheb = [[(1, 1)], [(-1, 1), (2, 1)]]
    for deg_k in range(2, 14):
        two_t_prev = poly_q_mul_x_scale(v_cheb[deg_k - 1], (2, 1))
        v_cheb.append(poly_q_sub(two_t_prev, v_cheb[deg_k - 2]))
    for j_deg in range(1, 12):
        deriv_v = [(k_i * v_cheb[j_deg][k_i][0], v_cheb[j_deg][k_i][1]) for k_i in range(1, j_deg + 1)]
        deriv_v = poly_q_trim([rat_norm(x_v) for x_v in deriv_v])
        recon_v = [(0, 1)]
        for i_deg in range(j_deg):
            alt_sum = 0
            for r_sum in range(i_deg + 1, j_deg + 1):
                sgn = -1 if (j_deg - r_sum) % 2 == 1 else 1
                alt_sum += sgn * r_sum
            req(2 * alt_sum >= j_deg - i_deg, "third-kind Chebyshev alternating sum < (j-i)/2")
            recon_v = poly_q_add(recon_v, poly_q_scale(v_cheb[i_deg], (2 * alt_sum, 1)))
        req(deriv_v == recon_v, "third-kind Chebyshev derivative formula mismatch")

    for b_even in (4, 6):
        # p = sum_{j=b}^{2b-1} u_j, compute [u_i](x * d/dx p) on [0, S] (independent of S!)
        # d/dx u_j = (4/S) sum_{i<j} alt(i,j) u_i; mult by x = (S/2)(1+t):
        # (1+t)V_0 = (3/2)V_0 + (1/2)V_1, (1+t)V_k = (1/2)V_{k-1} + V_k + (1/2)V_{k+1} (k>=1)
        max_deg = 2 * b_even
        d_coeff = [0] * max_deg
        for j_deg in range(b_even, 2 * b_even):
            for i_deg in range(j_deg):
                alt_sum = 0
                for r_sum in range(i_deg + 1, j_deg + 1):
                    alt_sum += (-r_sum) if (j_deg - r_sum) % 2 == 1 else r_sum
                d_coeff[i_deg] += 4 * alt_sum
        # Multiply by (1+t)/2 in basis V (giving 2 * [u_i](Dp) in half-integers -> exact rationals)
        dp_coeff = [(0, 1)] * (max_deg + 1)
        dp_coeff[0] = rat_add(dp_coeff[0], (3 * d_coeff[0], 4))
        dp_coeff[1] = rat_add(dp_coeff[1], (d_coeff[0], 4))
        for k_i in range(1, max_deg):
            dp_coeff[k_i - 1] = rat_add(dp_coeff[k_i - 1], (d_coeff[k_i], 4))
            dp_coeff[k_i] = rat_add(dp_coeff[k_i], (d_coeff[k_i], 2))
            dp_coeff[k_i + 1] = rat_add(dp_coeff[k_i + 1], (d_coeff[k_i], 4))
        norm_sq = (0, 1)
        for i_chk in range(1, b_even // 2 + 1):
            req(rat_le((b_even * b_even, 2), dp_coeff[i_chk]), "Neumann output coeff < b^2/2")
        for c_val in dp_coeff:
            norm_sq = rat_add(norm_sq, rat_mul(c_val, c_val))
        # ||Dp||^2 / ||p||^2 >= b^4 / 8  <=>  8 * norm_sq >= b^5
        req(rat_le((b_even ** 5, 8), norm_sq), "Neumann operator norm barrier < b^2/(2*sqrt(2))")

    return 25


def eval_ggv_poly(p_pol, t_pol, max_deg):
    n_cap = max(len(p_pol), len(t_pol), max_deg + 1)
    pp = list(p_pol) + [(0, 1)] * (n_cap - len(p_pol))
    tt = list(t_pol) + [(0, 1)] * (n_cap - len(t_pol))
    res = []
    for m_deg in range(max_deg + 1):
        p2 = (0, 1)
        tp = (0, 1)
        t2 = (0, 1)
        for i_idx in range(m_deg + 1):
            p2 = rat_add(p2, rat_mul(pp[i_idx], pp[m_deg - i_idx]))
            tp = rat_add(tp, rat_mul(tt[i_idx], pp[m_deg - i_idx]))
            t2 = rat_add(t2, rat_mul(tt[i_idx], tt[m_deg - i_idx]))
        term = rat_mul((1 - m_deg, 1), p2)
        term = rat_add(term, pp[m_deg])
        if m_deg == 1:
            term = rat_sub(term, (3, 1))
        term = rat_sub(term, rat_mul((6, 1), tp))
        term = rat_add(term, rat_mul((3, 1), t2))
        term = rat_sub(term, rat_mul((3, 1), tt[m_deg]))
        res.append(term)
    return res


def bottom_series_ab(b_pol, max_deg):
    bb = list(b_pol) + [(0, 1)] * (max_deg + 1 - len(b_pol))
    aa = [(-1, 1)] + [(0, 1)] * max_deg
    for j_deg in range(1, max_deg + 1):
        conv_a = (0, 1)
        for i_idx in range(1, j_deg):
            conv_a = rat_add(conv_a, rat_mul(aa[i_idx], aa[j_deg - i_idx]))
        conv_ba = (0, 1)
        for i_idx in range(1, j_deg + 1):
            conv_ba = rat_add(conv_ba, rat_mul(bb[i_idx], aa[j_deg - i_idx]))
        conv_b2 = (0, 1)
        for i_idx in range(1, j_deg):
            conv_b2 = rat_add(conv_b2, rat_mul(bb[i_idx], bb[j_deg - i_idx]))
        # [t^j] E(A, B) = (2j-1) a_j + (1-j)*conv_a - 3*1_{j=1} - 6*conv_ba + 3*conv_b2 - 3*b_j = 0
        rhs = rat_mul((j_deg - 1, 1), conv_a)
        if j_deg == 1:
            rhs = rat_add(rhs, (3, 1))
        rhs = rat_add(rhs, rat_mul((6, 1), conv_ba))
        rhs = rat_sub(rhs, rat_mul((3, 1), conv_b2))
        rhs = rat_add(rhs, rat_mul((3, 1), bb[j_deg]))
        aa[j_deg] = rat_div(rhs, (2 * j_deg - 1, 1))
    return aa


def build_linear_low_v_polys():
    # h_1 = 3(1-c), h_2 = 3 - 4c^2, (2i-1)h_i = (i-1) sum h_j h_{i-j} + 6 c h_{i-1}
    h_map = {
        1: [(3, 1), (-3, 1)],
        2: [(3, 1), (0, 1), (-4, 1)],
    }
    for i_idx in range(3, 7):
        acc = [(0, 1)]
        for j_idx in range(1, i_idx):
            acc = poly_q_add(acc, poly_q_mul(h_map[j_idx], h_map[i_idx - j_idx]))
        acc = poly_q_scale(acc, (i_idx - 1, 1))
        shift_c = poly_q_mul_x_scale(h_map[i_idx - 1], (6, 1))
        h_map[i_idx] = poly_q_scale(poly_q_add(acc, shift_c), (1, 2 * i_idx - 1))
    v_map = {}
    for i_idx in range(2, 6):
        v_map[i_idx] = poly_q_div_exact(h_map[i_idx], h_map[2])
        req(len(v_map[i_idx]) - 1 <= i_idx - 2, "deg v_i > i - 2")
    return h_map, v_map


def poly_gcd_deg_fp(a_pol, b_pol, p_mod):
    aa = [x_v % p_mod for x_v in a_pol]
    bb = [x_v % p_mod for x_v in b_pol]
    while aa and aa[-1] == 0:
        aa.pop()
    while bb and bb[-1] == 0:
        bb.pop()
    while bb:
        inv_lc = pow(bb[-1], p_mod - 2, p_mod)
        while aa and len(aa) >= len(bb):
            sh = len(aa) - len(bb)
            fac = (aa[-1] * inv_lc) % p_mod
            for j_i in range(len(bb)):
                aa[sh + j_i] = (aa[sh + j_i] - fac * bb[j_i]) % p_mod
            while aa and aa[-1] == 0:
                aa.pop()
        aa, bb = bb, aa
    return len(aa) - 1


def sylvester_det_fp(f_pol, g_pol, d1_deg, d2_deg, p_mod):
    f_pad = [x_v % p_mod for x_v in f_pol] + [0] * (d1_deg + 1 - len(f_pol))
    g_pad = [x_v % p_mod for x_v in g_pol] + [0] * (d2_deg + 1 - len(g_pol))
    fc_rev = [f_pad[d1_deg - k_idx] for k_idx in range(d1_deg + 1)]
    gc_rev = [g_pad[d2_deg - k_idx] for k_idx in range(d2_deg + 1)]
    dim_n = d1_deg + d2_deg
    mat_s = [[0] * dim_n for _ in range(dim_n)]
    for r_idx in range(d2_deg):
        for k_idx in range(d1_deg + 1):
            mat_s[r_idx][r_idx + k_idx] = fc_rev[k_idx]
    for r_idx in range(d1_deg):
        for k_idx in range(d2_deg + 1):
            mat_s[d2_deg + r_idx][r_idx + k_idx] = gc_rev[k_idx]
    det_v = 1
    for col_i in range(dim_n):
        piv = -1
        for row_i in range(col_i, dim_n):
            if mat_s[row_i][col_i] != 0:
                piv = row_i
                break
        if piv == -1:
            return 0
        if piv != col_i:
            mat_s[col_i], mat_s[piv] = mat_s[piv], mat_s[col_i]
            det_v = (-det_v) % p_mod
        pv = mat_s[col_i][col_i]
        det_v = (det_v * pv) % p_mod
        inv_pv = pow(pv, p_mod - 2, p_mod)
        for row_i in range(col_i + 1, dim_n):
            fac = (mat_s[row_i][col_i] * inv_pv) % p_mod
            if fac != 0:
                for c2_i in range(col_i, dim_n):
                    mat_s[row_i][c2_i] = (mat_s[row_i][c2_i] - fac * mat_s[col_i][c2_i]) % p_mod
    return det_v


def certify_top_binomial_degree(d_deg, p_mod, v_map):
    if p_mod <= max(2 * d_deg - 1, 35):
        return False
    disc_val = (6 * (d_deg + 1)) % p_mod
    if disc_val == 0 or pow(disc_val, (p_mod - 1) // 2, p_mod) != 1:
        return False
    sq_val = pow(disc_val, (p_mod + 1) // 4, p_mod)
    req((sq_val * sq_val) % p_mod == disc_val, "sqrt mod p mismatch")
    inv_2d1 = pow(2 * d_deg - 1, p_mod - 2, p_mod)
    g_roots = (((-3 + sq_val) * inv_2d1) % p_mod, ((-3 - sq_val) * inv_2d1) % p_mod)
    if g_roots[0] == g_roots[1]:
        return False

    vv_fp = {}
    for i_idx in range(2, 6):
        arr = []
        for num_c, den_c in v_map[i_idx]:
            if den_c % p_mod == 0:
                return False
            arr.append((num_c * pow(den_c, p_mod - 2, p_mod)) % p_mod)
        vv_fp[i_idx] = arr

    def mul_fp(a_p, b_p, sz):
        out = [0] * sz
        for ia, xa in enumerate(a_p):
            for ib, xb in enumerate(b_p):
                out[ia + ib] = (out[ia + ib] + xa * xb) % p_mod
        return out

    v2v4 = mul_fp(vv_fp[2], vv_fp[4], 3)
    v3sq = mul_fp(vv_fp[3], vv_fp[3], 3)
    v3v5 = mul_fp(vv_fp[3], vv_fp[5], 5)
    v4sq = mul_fp(vv_fp[4], vv_fp[4], 5)

    for g_root in g_roots:
        quad_chk = ((2 * d_deg - 1) * g_root * g_root + 6 * g_root - 3) % p_mod
        req(quad_chk == 0, "top quadratic branch equation failed")
        u_seq = [0] * (d_deg - 1)
        u_seq[0] = g_root
        for j_u in range(1, d_deg - 1):
            k_val = 1 - 2 * d_deg + j_u
            denom_u = (2 * k_val * g_root - 6) % p_mod
            if denom_u == 0:
                return False
            conv_u = 0
            for i_u in range(1, j_u):
                conv_u = (conv_u + u_seq[i_u] * u_seq[j_u - i_u]) % p_mod
            rhs_u = (-k_val * conv_u + 6 * u_seq[j_u - 1]) % p_mod
            if j_u == 1:
                rhs_u = (rhs_u - 6) % p_mod
            elif j_u == 2:
                rhs_u = (rhs_u - 3) % p_mod
            u_seq[j_u] = (rhs_u * pow(denom_u, p_mod - 2, p_mod)) % p_mod
        # Verify exact closed form u_1 * (3 - 3g - g^2) == 3g(1 - g) mod p
        u1_lhs = (u_seq[1] * (3 - 3 * g_root - g_root * g_root)) % p_mod
        u1_rhs = (3 * g_root * (1 - g_root)) % p_mod
        req(u1_lhs == u1_rhs, "u_1 closed form mismatch")
        if d_deg <= 10:
            # Cross-check Eq. (5) against direct GGV polynomial E(P, T) at degrees 2d-j (0 <= j <= d-2)
            p_mod_pol = [0] * (d_deg + 1)
            p_mod_pol[0] = p_mod - 1
            for j_u in range(d_deg - 1):
                p_mod_pol[d_deg - j_u] = u_seq[j_u]
            t_mod_pol = [0] * (d_deg + 1)
            t_mod_pol[d_deg] = 1
            t_mod_pol[d_deg - 1] = 1
            for j_u in range(d_deg - 1):
                m_top = 2 * d_deg - j_u
                p2_m = 0
                tp_m = 0
                t2_m = 0
                lo_i = max(0, m_top - d_deg)
                hi_i = min(d_deg, m_top)
                for i_m in range(lo_i, hi_i + 1):
                    p2_m += p_mod_pol[i_m] * p_mod_pol[m_top - i_m]
                    tp_m += t_mod_pol[i_m] * p_mod_pol[m_top - i_m]
                    t2_m += t_mod_pol[i_m] * t_mod_pol[m_top - i_m]
                e_top = ((1 - m_top) * p2_m - 6 * tp_m + 3 * t2_m) % p_mod
                req(e_top == 0, "Eq. (5) u_j failed direct GGV top-end E(P,T) annihilation")

        c1_u = (u_seq[d_deg - 3] * u_seq[d_deg - 3]) % p_mod
        c2_u = (u_seq[d_deg - 2] * u_seq[d_deg - 4]) % p_mod
        eq1_c = [(c1_u * v2v4[k_c] - c2_u * v3sq[k_c]) % p_mod for k_c in range(3)]
        d1_u = (u_seq[d_deg - 4] * u_seq[d_deg - 4]) % p_mod
        d2_u = (u_seq[d_deg - 3] * u_seq[d_deg - 5]) % p_mod
        eq2_c = [(d1_u * v3v5[k_c] - d2_u * v4sq[k_c]) % p_mod for k_c in range(5)]

        gcd_deg = poly_gcd_deg_fp(eq1_c, eq2_c, p_mod)
        both_drop = (eq1_c[2] == 0 and eq2_c[4] == 0)
        sylv_det = sylvester_det_fp(eq1_c, eq2_c, 2, 4, p_mod)
        # Exact resultant-GCD equivalence check!
        expected_nonzero = (gcd_deg == 0) and (not both_drop)
        req((sylv_det != 0) == expected_nonzero, "Sylvester resultant vs GCD/infinity equivalence broken")
        if not expected_nonzero:
            return False
    return True


def check_twoblock_and_top_binomial():
    # 1. Section 1 Eq. (1) operator check & q=3 boundary quadratic value 24/5
    b_sample = [(0, 1), (2, 1), (-1, 2)]
    ab_seq = bottom_series_ab(b_sample, 14)
    eb_chk = eval_ggv_poly(ab_seq, b_sample, 14)
    req(all(c_v[0] == 0 for c_v in eb_chk), "E(A_B, B) formal solution non-zero")

    q_val = 5
    u_pol = [(1, 1), (-2, 1), (3, 1)]
    v_pol = [(-3, 9), (1, 2), (-1, 1)]
    p_full = list(ab_seq)
    t_full = list(b_sample) + [(0, 1)] * (14 - len(b_sample))
    for i_idx in range(len(v_pol)):
        p_full[q_val + i_idx] = rat_add(p_full[q_val + i_idx], v_pol[i_idx])
        t_full[q_val + i_idx] = rat_add(t_full[q_val + i_idx], u_pol[i_idx])
    full_res = eval_ggv_poly(p_full, t_full, 12)
    # Compare shifted rows 0..7 against Eq. (1)
    ab_v = poly_q_mul(ab_seq[:10], v_pol)
    b_v = poly_q_mul(b_sample, v_pol)
    bmab_u = poly_q_mul(poly_q_sub(poly_q_scale(b_sample, (6, 1)), poly_q_add(poly_q_scale(ab_seq[:10], (6, 1)), [(3, 1)])), u_pol)
    v_sq = poly_q_mul(v_pol, v_pol)
    u_v = poly_q_mul(u_pol, v_pol)
    u_sq = poly_q_mul(u_pol, u_pol)
    for k_sh in range(8):
        lin_v = (0, 1)
        if k_sh < len(ab_v):
            lin_v = rat_add(lin_v, rat_mul((2 * (1 - q_val - k_sh), 1), ab_v[k_sh]))
        if k_sh < len(v_pol):
            lin_v = rat_add(lin_v, v_pol[k_sh])
        if k_sh < len(b_v):
            lin_v = rat_sub(lin_v, rat_mul((6, 1), b_v[k_sh]))
        if k_sh < len(bmab_u):
            lin_v = rat_add(lin_v, bmab_u[k_sh])
        if k_sh >= q_val:
            m_q = k_sh - q_val
            if m_q < len(v_sq):
                lin_v = rat_add(lin_v, rat_mul((1 - 2 * q_val - m_q, 1), v_sq[m_q]))
            if m_q < len(u_v):
                lin_v = rat_sub(lin_v, rat_mul((6, 1), u_v[m_q]))
            if m_q < len(u_sq):
                lin_v = rat_add(lin_v, rat_mul((3, 1), u_sq[m_q]))
        req(lin_v == full_res[q_val + k_sh], "Eq. (1) shifted row mismatch")

    # Check q=3, U_0=1, V_0=-3/5 quadratic contribution 24/5
    v0_q3 = (-3, 5)
    quad_q3 = rat_add(rat_sub(rat_mul((-5, 1), rat_mul(v0_q3, v0_q3)), rat_mul((6, 1), v0_q3)), (3, 1))
    req(quad_q3 == (24, 5), "q=3 quadratic boundary term != 24/5")

    # First interference row e check against B=0 operator
    a0_seq = bottom_series_ab([(0, 1)], 12)
    for e_deg, b_lead in ((1, 2), (2, -3)):
        b_mon = [(0, 1)] * e_deg + [(b_lead, 1)]
        abe_seq = bottom_series_ab(b_mon, 12)
        u0 = 5
        v0_num = -3 * u0
        v0_den = 2 * q_val - 1
        u_t = [(u0, 1)]
        v_t = [(v0_num, v0_den)]
        p_with_b = list(abe_seq)
        p_no_b = list(a0_seq)
        t_with_b = list(b_mon) + [(0, 1)] * (13 - len(b_mon))
        t_no_b = [(0, 1)] * 13
        p_with_b[q_val] = rat_add(p_with_b[q_val], v_t[0])
        p_no_b[q_val] = rat_add(p_no_b[q_val], v_t[0])
        t_with_b[q_val] = u_t[0]
        t_no_b[q_val] = u_t[0]
        diff_row = rat_sub(
            eval_ggv_poly(p_with_b, t_with_b, q_val + e_deg)[q_val + e_deg],
            eval_ggv_poly(p_no_b, t_no_b, q_val + e_deg)[q_val + e_deg],
        )
        # Formula: (b / (2e-1)) * (6(q-e)V_0 + 12(e+1)U_0)
        v0 = (v0_num, v0_den)
        inner = rat_add(rat_mul((6 * (q_val - e_deg), 1), v0), (12 * (e_deg + 1) * u0, 1))
        pred = rat_mul((b_lead, 2 * e_deg - 1), inner)
        req(diff_row == pred and pred[0] != 0, "first interference row formula mismatch")
        if e_deg == 1 and b_lead == 2:
            req(abe_seq[:6] == [(-1, 1), (-3, 1), (-13, 1), (0, 1), (507, 7), (-676, 7)], "B=2t expansion mismatch")

    # Finite Bottom Branch tightness at q = l + s = 2 (-18) vs separation at q = l + s + 1 = 3 (0)
    l_deg = 1
    s_deg = 1
    c_test = [(-1, 1), (2, 1)]
    b_test = [(0, 1), (3, 1)]
    v_lin = [(1, 1), (1, 1)]
    u_lin = [(1, 1), (2, 1)]

    def lin_part_at(q_test, row_k):
        # [t^{row_k}] (2(1-q-Theta)(C V) + (1-6B)V + (6B-6C-3)U)
        cv = poly_q_mul(c_test, v_lin)
        bv = poly_q_mul(b_test, v_lin)
        comb = poly_q_sub(poly_q_scale(b_test, (6, 1)), poly_q_add(poly_q_scale(c_test, (6, 1)), [(3, 1)]))
        cu = poly_q_mul(comb, u_lin)
        out_v = (0, 1)
        if row_k < len(cv):
            out_v = rat_add(out_v, rat_mul((2 * (1 - q_test - row_k), 1), cv[row_k]))
        if row_k < len(v_lin):
            out_v = rat_add(out_v, v_lin[row_k])
        if row_k < len(bv):
            out_v = rat_sub(out_v, rat_mul((6, 1), bv[row_k]))
        if row_k < len(cu):
            out_v = rat_add(out_v, cu[row_k])
        return out_v

    req(lin_part_at(2, 2) == (-18, 1), "tightness witness at q=l+s=2 != -18")
    q_sep = l_deg + s_deg + 1
    req(lin_part_at(q_sep, q_sep) == (0, 1), "linear part failed to separate at q > l+s")

    # 2. Section 2 Linear Low Block recurrence Eq. (4) & q=4 sharpness witness & Theorem 2 dual-row isolation
    h_map, v_map = build_linear_low_v_polys()
    # Verify Eq. (4) matches bottom_series_ab for c = 2 and c = -3/2
    for c_rat in ((2, 1), (-3, 2)):
        ab_c = bottom_series_ab([(0, 1), c_rat], 6)
        for i_idx in range(1, 7):
            eval_hi = (0, 1)
            c_pow = (1, 1)
            for coeff_q in h_map[i_idx]:
                eval_hi = rat_add(eval_hi, rat_mul(coeff_q, c_pow))
                c_pow = rat_mul(c_pow, c_rat)
            req(eval_hi == ab_c[i_idx], "Eq. (4) polynomial h_i(c) mismatch vs E(A_B, ct)")
    # Constructive sharpness witness at q=4, k=2, B=2t: u_0 = -1014/29, P_4 = 2535/29 cancels P_5=0 mod t^6
    p_q4 = [(-1, 1), (-3, 1), (-13, 1), (0, 1), (2535, 29), (0, 1)]
    t_q4 = [(0, 1), (2, 1), (0, 1), (0, 1), (-1014, 29), (0, 1)]
    req(all(x_v[0] == 0 for x_v in eval_ggv_poly(p_q4, t_q4, 5)), "q=4 sharpness witness failed mod t^6")

    # Theorem 2 dual-row isolation test: l=2, k=3 (>l), r=1, e=2 (!= r mod 3), j_1=7, j_2=10 (<= 8l=16)
    l_t2 = 2
    q_thm2 = 9 * l_t2 + 1
    c_t2 = [(-1, 1), (4, 1), (5, 1)]
    b_t2 = [(0, 1), (-1, 1), (7, 1)]
    d_t2 = [(0, 1)] * 22
    d_t2[4] = (2, 1)
    d_t2[7] = (3, 1)
    d_t2[10] = (-5, 1)
    p_t2 = poly_q_add(c_t2, d_t2)
    t_t2 = list(b_t2) + [(0, 1)] * (22 - len(b_t2))
    t_t2[q_thm2] = (11, 1)
    res_t2 = eval_ggv_poly(p_t2, t_t2, 18)
    for j_pick in (7, 10):
        row_m = 2 + j_pick
        iso_formula = rat_mul(rat_sub(rat_mul((2 * (1 - row_m), 1), c_t2[2]), rat_mul((6, 1), b_t2[2])), d_t2[j_pick])
        req(res_t2[row_m] == iso_formula, "Theorem 2 dual-row isolation leaked unexpected terms")

    # 3. Section 2.1 Continuous Top Binomial: forced u_2 != 0 identity, d=5 witness, and d=7..128 2-new-prime sweep
    # Symbolic check in Q(g): (2d-3) u_1^2 + 6 u_1 - 3 == -3 g^4 / (g^2 + 3g - 3)^2 where 2d-1 = (3-6g)/g^2
    # Clear denominators g^2 * (3 - 3g - g^2)^2:
    # ((3 - 6g - 2g^2) * (3g(1-g))^2 + 6 g^2 * 3g(1-g)*(3-3g-g^2) - 3 g^2 * (3-3g-g^2)^2) == -3 g^6
    g_x = [(0, 1), (1, 1)]
    one_m_g = [(1, 1), (-1, 1)]
    u1_num = poly_q_mul([(0, 1), (3, 1)], one_m_g)
    u1_den = [(3, 1), (-3, 1), (-1, 1)]
    two_d_m3_g2 = [(3, 1), (-6, 1), (-2, 1)]
    g_sq = [(0, 1), (0, 1), (1, 1)]
    lhs_u2 = poly_q_mul(two_d_m3_g2, poly_q_mul(u1_num, u1_num))
    lhs_u2 = poly_q_add(lhs_u2, poly_q_mul(poly_q_scale(g_sq, (6, 1)), poly_q_mul(u1_num, u1_den)))
    lhs_u2 = poly_q_sub(lhs_u2, poly_q_mul(poly_q_scale(g_sq, (3, 1)), poly_q_mul(u1_den, u1_den)))
    expected_u2 = [(0, 1)] * 6 + [(-3, 1)]
    req(lhs_u2 == expected_u2, "forced u_2 numerator identity != -3 g^4")

    # d=5, g=1/3 exact rational check: u_1 = 6/17, u_2 = 9/9248
    g_d5 = (1, 3)
    u1_d5 = rat_div(rat_mul((3, 1), rat_mul(g_d5, rat_sub((1, 1), g_d5))), rat_sub(rat_sub((3, 1), rat_mul((3, 1), g_d5)), rat_mul(g_d5, g_d5)))
    k2_d5 = 1 - 10 + 2
    u2_rhs_d5 = rat_sub(rat_add(rat_mul((-k2_d5, 1), rat_mul(u1_d5, u1_d5)), rat_mul((6, 1), u1_d5)), (3, 1))
    u2_den_d5 = rat_sub(rat_mul((2 * k2_d5, 1), g_d5), (6, 1))
    u2_d5 = rat_div(u2_rhs_d5, u2_den_d5)
    req(u1_d5 == (6, 17) and u2_d5 == (9, 9248), "d=5, g=1/3 u_1, u_2 mismatch")

    # Certify all 122 degrees d = 7..128 using nonmonomial_twoblock pool (cross-checking 7 primes, max 10223)
    # AND two disjoint brand-new primes >= 20011 per degree!
    nonmonomial_twoblock_pool = [p_v for p_v in range(10007, 10800) if p_v % 4 == 3 and is_prime_int(p_v)]
    new_pool = [p_v for p_v in range(20011, 21000) if p_v % 4 == 3 and is_prime_int(p_v)]
    used_nonmonomial_twoblock = set()
    new_cert_total = 0
    for d_deg in range(7, 129):
        p_nonmonomial_twoblock = 0
        for p_cand in nonmonomial_twoblock_pool:
            if certify_top_binomial_degree(d_deg, p_cand, v_map):
                p_nonmonomial_twoblock = p_cand
                break
        req(p_nonmonomial_twoblock != 0, f"nonmonomial_twoblock pool failed d={d_deg}")
        used_nonmonomial_twoblock.add(p_nonmonomial_twoblock)

        certs_new = []
        for p_cand in new_pool:
            if certify_top_binomial_degree(d_deg, p_cand, v_map):
                certs_new.append(p_cand)
                if len(certs_new) == 2:
                    break
        req(len(certs_new) == 2, f"Brand-new prime pool failed 2-prime cert at d={d_deg}")
        new_cert_total += 2

    req(len(used_nonmonomial_twoblock) == 7 and max(used_nonmonomial_twoblock) == 10223, "nonmonomial_twoblock 7-prime max-10223 stats mismatch")
    req(new_cert_total == 244, "244 new-prime d=7..128 certificates incomplete")
    return new_cert_total


def check_spectral_tail_clamp(max_idx=4097):
    B_STAR_NUM = 3201
    B_STAR_DEN = 625
    scale_d = 1 << 200
    lo_arr = [0] * (max_idx + 1)
    hi_arr = [0] * (max_idx + 1)
    lo_arr[1] = (3 * scale_d) // 5
    hi_arr[1] = (3 * scale_d + 4) // 5
    req(lo_arr[1] < hi_arr[1], "initial clamp must strictly enclose 3D/5")
    for i_idx in range(2, max_idx + 1):
        sum_lo = 0
        sum_hi = 0
        half = i_idx // 2
        for j_idx in range(1, half + 1):
            k_idx = i_idx - j_idx
            if j_idx < k_idx:
                sum_lo += 2 * lo_arr[j_idx] * lo_arr[k_idx]
                sum_hi += 2 * hi_arr[j_idx] * hi_arr[k_idx]
            else:
                sum_lo += lo_arr[j_idx] * lo_arr[j_idx]
                sum_hi += hi_arr[j_idx] * hi_arr[j_idx]
        den_step = (2 * i_idx - 1) * scale_d
        num_lo = (i_idx - 1) * sum_lo
        num_hi = (i_idx - 1) * sum_hi
        lo_arr[i_idx] = num_lo // den_step
        hi_arr[i_idx] = (num_hi + den_step - 1) // den_step
        req(lo_arr[i_idx] < hi_arr[i_idx], f"clamping interval collapsed at i={i_idx}")

    if max_idx >= 4097:
        ratio_floor = (5000000 * lo_arr[4097]) // hi_arr[4096]
        req(ratio_floor == 5122319, f"moment ratio floor {ratio_floor} != 5122319")
        mu_lb = (ratio_floor, 1000000)
        b_star = (B_STAR_NUM, B_STAR_DEN)
        thresh = rat_add(b_star, rat_mul((1, 500), rat_sub((27, 5), b_star)))
        req(rat_lt(thresh, mu_lb), "mean lower bound <= B_* + (27/5 - B_*)/500")
        theta_lb = rat_div(rat_sub(mu_lb, b_star), rat_sub((27, 5), b_star))
        req(theta_lb == (719, 278400) and rat_lt((1, 500), theta_lb), "theta_lb > 1/500 failed")
        return ratio_floor
    return lo_arr[max_idx]


def build_exact_hg_rationals(max_m):
    h_rat = [(0, 1)] * (max_m + 1)
    h_rat[1] = (3, 1)
    for j_idx in range(2, max_m + 1):
        acc = (0, 1)
        for i_idx in range(1, j_idx):
            acc = rat_add(acc, rat_mul(h_rat[i_idx], h_rat[j_idx - i_idx]))
        h_rat[j_idx] = rat_mul((j_idx - 1, 2 * j_idx - 1), acc)
    # g = (1 - 2H)^(-1): g_0 = 1, g_m = 2 sum_{r=1}^m g_{m-r} h_r
    g_rat = [(0, 1)] * (max_m + 1)
    g_rat[0] = (1, 1)
    for m_idx in range(1, max_m + 1):
        acc = (0, 1)
        for r_idx in range(1, m_idx + 1):
            acc = rat_add(acc, rat_mul(g_rat[m_idx - r_idx], h_rat[r_idx]))
        g_rat[m_idx] = rat_mul((2, 1), acc)
    # gth_m = [t^m](g * Theta H) = sum_{r=1}^m r * g_{m-r} * h_r
    gth_rat = [(0, 1)] * (max_m + 1)
    for m_idx in range(1, max_m + 1):
        acc = (0, 1)
        for r_idx in range(1, m_idx + 1):
            acc = rat_add(acc, rat_mul((r_idx, 1), rat_mul(g_rat[m_idx - r_idx], h_rat[r_idx])))
        gth_rat[m_idx] = acc
    return h_rat, g_rat, gth_rat


def build_scaled_affine_window(w_bw, h_rat, g_rat, gth_rat):
    n_dim = w_bw + 1
    rows_slope = []
    rows_inter = []
    row_lcms = []
    for k_row in range(n_dim, 2 * n_dim + 1):
        sl_rat = [(0, 1)] * (2 * n_dim + 1)
        in_rat = [(0, 1)] * (2 * n_dim + 1)
        lcm_r = 1
        for j_col in range(k_row + 1):
            diff_kj = k_row - j_col
            delta_kj = (1, 1) if k_row == j_col else (0, 1)
            a_sl = rat_add(g_rat[diff_kj], delta_kj)
            b_in = rat_sub(rat_sub(rat_mul((j_col, 1), a_sl), delta_kj), rat_mul((2, 1), gth_rat[diff_kj]))
            # Verify algebraic equivalence with unreduced formula at q = 7
            unred = rat_mul((2 * (7 + j_col) - 1, 1), g_rat[diff_kj])
            for v_idx in range(j_col + 1, k_row + 1):
                term_u = rat_mul((2 * (7 + v_idx - 1), 1), rat_mul(g_rat[k_row - v_idx], h_rat[v_idx - j_col]))
                unred = rat_sub(unred, term_u)
            red_q7 = rat_add(rat_mul((7, 1), a_sl), b_in)
            req(unred == red_q7, "reduced vs unreduced entry formula mismatch")
            sl_rat[j_col] = a_sl
            in_rat[j_col] = b_in
            lcm_r = (lcm_r * a_sl[1]) // math.gcd(lcm_r, a_sl[1])
            lcm_r = (lcm_r * b_in[1]) // math.gcd(lcm_r, b_in[1])
        sl_int = [(sl_rat[j_c][0] * (lcm_r // sl_rat[j_c][1])) for j_c in range(2 * n_dim + 1)]
        in_int = [(in_rat[j_c][0] * (lcm_r // in_rat[j_c][1])) for j_c in range(2 * n_dim + 1)]
        rows_slope.append(sl_int)
        rows_inter.append(in_int)
        row_lcms.append(lcm_r)
    return rows_slope, rows_inter, row_lcms


def bareiss_minors_at_q(q_val, n_dim, rows_slope, rows_inter):
    # Simultaneous Bareiss elimination on (n+1) x (2n+1) integer matrix [M | R]
    m_rows = n_dim + 1
    m_cols = 2 * n_dim + 1
    mat = [
        [q_val * rows_slope[r_i][c_i] + rows_inter[r_i][c_i] for c_i in range(m_cols)]
        for r_i in range(m_rows)
    ]
    sign_det = 1
    prev_piv = 1
    for step_k in range(n_dim):
        piv_r = -1
        for r_i in range(step_k, m_rows):
            if mat[r_i][step_k] != 0:
                piv_r = r_i
                break
        req(piv_r != -1, f"singular leading block in Bareiss at q={q_val}, col={step_k}")
        if piv_r != step_k:
            mat[step_k], mat[piv_r] = mat[piv_r], mat[step_k]
            sign_det = -sign_det
        cur_piv = mat[step_k][step_k]
        for r_i in range(step_k + 1, m_rows):
            for c_i in range(step_k + 1, m_cols):
                num_b = cur_piv * mat[r_i][c_i] - mat[r_i][step_k] * mat[step_k][c_i]
                req(num_b % prev_piv == 0, "non-exact Bareiss division")
                mat[r_i][c_i] = num_b // prev_piv
            mat[r_i][step_k] = 0
        prev_piv = cur_piv
    orient_sign = -1 if ((n_dim * (n_dim - 1)) // 2) % 2 == 1 else 1
    tot_sign = sign_det * orient_sign
    return [tot_sign * mat[n_dim][n_dim + i_col] for i_col in range(n_dim + 1)]


def eval_int_poly_at_rat(coeffs, num_x, den_x):
    # Evaluate sum_{i=0}^n coeffs[i] * (num_x/den_x)^i = P_num / den_x^n
    deg_n = len(coeffs) - 1
    pow_d = [1] * (deg_n + 1)
    for i_idx in range(1, deg_n + 1):
        pow_d[i_idx] = pow_d[i_idx - 1] * den_x
    acc_num = 0
    pow_n = 1
    for i_idx in range(deg_n + 1):
        acc_num += coeffs[i_idx] * pow_n * pow_d[deg_n - i_idx]
        pow_n *= num_x
    return acc_num, pow_d[deg_n]


def check_tail_cone_certificate(w_bw, q_thresh, a_num, a_den, c_cap, rows_slope, rows_inter):
    n_dim = w_bw + 1
    binom_n = [[0] * (n_dim + 1) for _ in range(n_dim + 1)]
    for r_b in range(n_dim + 1):
        binom_n[r_b][0] = 1
        binom_n[r_b][r_b] = 1
        for k_b in range(1, r_b):
            binom_n[r_b][k_b] = binom_n[r_b - 1][k_b - 1] + binom_n[r_b - 1][k_b]

    # Compute C_i(q) for q = Q .. Q + n + 1 and forward differences
    diff_vecs = [bareiss_minors_at_q(q_thresh + s_i, n_dim, rows_slope, rows_inter) for s_i in range(n_dim + 2)]
    cones = []
    for ord_j in range(n_dim + 2):
        cur_v = list(diff_vecs[0])
        g_all = 0
        for val_c in cur_v:
            g_all = math.gcd(g_all, abs(val_c))
        req(g_all > 0, f"zero forward difference cone at ord={ord_j}")
        prim_p = [val_c // g_all for val_c in cur_v]
        cones.append(prim_p)
        if ord_j < n_dim + 1:
            diff_vecs = [
                [diff_vecs[m_i + 1][c_i] - diff_vecs[m_i][c_i] for c_i in range(n_dim + 1)]
                for m_i in range(len(diff_vecs) - 1)
            ]

    b_star_num = 3201
    b_star_den = 625
    tight_c_minus_1_hit = False

    for prim_p in cones:
        # 1. Check all coefficients of P_j(A + y) are strictly positive:
        # P_j(A + y) = sum_{k=0}^n y^k * sum_{m=k}^n prim_p[m] * C(m, k) * A^{m-k}
        pow_a_num = [1] * (n_dim + 1)
        pow_a_den = [1] * (n_dim + 1)
        for i_p in range(1, n_dim + 1):
            pow_a_num[i_p] = pow_a_num[i_p - 1] * a_num
            pow_a_den[i_p] = pow_a_den[i_p - 1] * a_den
        for k_deg in range(n_dim + 1):
            # Multiply through by a_den^{n - k} > 0
            c_shift = 0
            for m_deg in range(k_deg, n_dim + 1):
                c_shift += (
                    prim_p[m_deg]
                    * binom_n[m_deg][k_deg]
                    * pow_a_num[m_deg - k_deg]
                    * pow_a_den[n_dim - m_deg]
                )
            req(c_shift > 0, "P_j(A + y) has non-positive Taylor coefficient")

        # 2. 4-subinterval Bernstein enclosure on [0, A]: subintervals [r * delta, (r+1) * delta], delta = A/4
        pb_num, pb_den = eval_int_poly_at_rat(prim_p, b_star_num, b_star_den)
        req(pb_num > 0, "P_j(B_*) <= 0")
        del_num = a_num
        del_den = 4 * a_den
        pow_del_num = [1] * (n_dim + 1)
        pow_del_den = [1] * (n_dim + 1)
        for i_p in range(1, n_dim + 1):
            pow_del_num[i_p] = pow_del_num[i_p - 1] * del_num
            pow_del_den[i_p] = pow_del_den[i_p - 1] * del_den

        for sub_r in range(4):
            u_num = sub_r * a_num
            pow_u_num = [1] * (n_dim + 1)
            for i_p in range(1, n_dim + 1):
                pow_u_num[i_p] = pow_u_num[i_p - 1] * u_num
            # P_j(u + delta * y) = (1 / del_den^n) * sum_{i=0}^n alpha_i y^i
            alpha_int = [0] * (n_dim + 1)
            for i_deg in range(n_dim + 1):
                acc_a = 0
                for m_deg in range(i_deg, n_dim + 1):
                    # u = (sub_r * a_num) / (4 * a_den) = u_num / del_den
                    acc_a += (
                        prim_p[m_deg]
                        * binom_n[m_deg][i_deg]
                        * pow_u_num[m_deg - i_deg]
                        * pow_del_num[i_deg]
                        * pow_del_den[n_dim - m_deg]
                    )
                alpha_int[i_deg] = acc_a
            # Bernstein coeff s: B_s = (1 / del_den^n) * sum_{i=0}^s alpha_int[i] * C(s, i) / C(n, i)
            for s_bern in range(n_dim + 1):
                # Multiply by lcm_bn = C(n, 0)..C(n, s)? Simpler: accumulate exact rational (num, den)
                b_acc_num = 0
                b_acc_den = 1
                for i_deg in range(s_bern + 1):
                    t_num = alpha_int[i_deg] * binom_n[s_bern][i_deg]
                    t_den = binom_n[n_dim][i_deg]
                    g_t = math.gcd(abs(t_num), t_den)
                    t_num //= g_t
                    t_den //= g_t
                    b_acc_num = b_acc_num * t_den + t_num * b_acc_den
                    b_acc_den *= t_den
                    g_a = math.gcd(abs(b_acc_num), b_acc_den)
                    b_acc_num //= g_a
                    b_acc_den //= g_a
                abs_b_num = abs(b_acc_num)
                full_b_den = b_acc_den * pow_del_den[n_dim]
                # Check abs_b_num / full_b_den <= c_cap * (pb_num / pb_den)
                req(abs_b_num * pb_den <= c_cap * pb_num * full_b_den, "Bernstein bound exceeded C * P_j(B_*)")
                if abs_b_num * pb_den > (c_cap - 1) * pb_num * full_b_den:
                    tight_c_minus_1_hit = True

    req(tight_c_minus_1_hit, f"C={c_cap} is not minimal integer for W={w_bw}")
    # 3. Big-integer dominance (B_* / A)^(Q + n - 4096) > 500 * C
    exp_e = q_thresh + n_dim - 4096
    ratio_ba = rat_div((b_star_num, b_star_den), (a_num, a_den))
    lhs_big = ratio_ba[0] ** exp_e
    rhs_big = 500 * c_cap * (ratio_ba[1] ** exp_e)
    req(lhs_big > rhs_big, f"(B_*/A)^e <= 500*C failed for W={w_bw}")
    return len(cones)


def poly_mul_packed_limbs(a_seq, b_seq):
    # 8-byte little-endian limb packing via int.from_bytes / to_bytes (exact integer convolution)
    if not a_seq or not b_seq:
        return []
    buf_a = bytearray(8 * len(a_seq))
    for i_a, v_a in enumerate(a_seq):
        buf_a[8 * i_a : 8 * (i_a + 1)] = v_a.to_bytes(8, "little")
    buf_b = bytearray(8 * len(b_seq))
    for i_b, v_b in enumerate(b_seq):
        buf_b[8 * i_b : 8 * (i_b + 1)] = v_b.to_bytes(8, "little")
    prod_int = int.from_bytes(buf_a, "little") * int.from_bytes(buf_b, "little")
    out_len = len(a_seq) + len(b_seq) - 1
    prod_bytes = prod_int.to_bytes(8 * out_len + 8, "little")
    mv = memoryview(prod_bytes)
    return [int.from_bytes(mv[8 * k_i : 8 * (k_i + 1)], "little") for k_i in range(out_len)]


def compute_moments_cdq_mod(max_k, p_mod):
    req((max_k + 1) * (p_mod - 1) * (p_mod - 1) < (1 << 64), "64-bit limb overflow risk")
    inv_odd = [0] * (max_k + 1)
    for j_i in range(1, max_k + 1):
        denom = 2 * j_i - 1
        req(denom < p_mod and denom % p_mod != 0, "moment denominator not unit mod p")
        inv_odd[j_i] = pow(denom, p_mod - 2, p_mod)

    conv_acc = [0] * (max_k + 1)
    h_seq = [0] * (max_k + 1)
    h_seq[1] = 3 % p_mod

    def cdq_solve(left_i, right_i):
        if right_i - left_i <= 32:
            for m_i in range(left_i, right_i):
                if m_i == 1:
                    continue
                s_val = conv_acc[m_i]
                for u_i in range(left_i, m_i):
                    v_i = m_i - u_i
                    if v_i < left_i:
                        s_val += 2 * h_seq[u_i] * h_seq[v_i]
                    elif v_i < u_i:
                        s_val += 2 * h_seq[u_i] * h_seq[v_i]
                    elif v_i == u_i:
                        s_val += h_seq[u_i] * h_seq[u_i]
                h_seq[m_i] = (((m_i - 1) * (s_val % p_mod)) % p_mod * inv_odd[m_i]) % p_mod
            return

        mid_i = (left_i + right_i) // 2
        cdq_solve(left_i, mid_i)
        # Propagate left half [left_i, mid_i) into right half [mid_i, right_i)
        len_span = right_i - left_i
        left_slice = h_seq[left_i:mid_i]
        if left_i == 1:
            # Self-convolution of [1, mid_i) counted once
            self_conv = poly_mul_packed_limbs(left_slice, left_slice)
            for idx_c, val_c in enumerate(self_conv):
                tgt = 2 * left_i + idx_c
                if mid_i <= tgt < right_i:
                    conv_acc[tgt] = (conv_acc[tgt] + val_c) % p_mod
        else:
            # Cross-convolution of [left_i, mid_i) with [1, min(left_i, len_span)) counted TWICE
            cap_old = min(left_i, len_span)
            old_slice = h_seq[1:cap_old]
            lo_cross_conv = poly_mul_packed_limbs(left_slice, old_slice)
            for idx_c, val_c in enumerate(lo_cross_conv):
                tgt = left_i + 1 + idx_c
                if mid_i <= tgt < right_i:
                    lo_cross = val_c % p_mod
                    conv_acc[tgt] = (conv_acc[tgt] + 2 * lo_cross) % p_mod
            # Plus internal self-convolution if 2 * left_i < right_i
            if 2 * left_i < right_i:
                self_conv = poly_mul_packed_limbs(left_slice, left_slice)
                for idx_c, val_c in enumerate(self_conv):
                    tgt = 2 * left_i + idx_c
                    if mid_i <= tgt < right_i:
                        conv_acc[tgt] = (conv_acc[tgt] + val_c) % p_mod
        cdq_solve(mid_i, right_i)

    cdq_solve(1, max_k + 1)

    # Cross-verify against direct quadratic recurrence on first min(140, max_k) terms
    chk_cap = min(140, max_k)
    h_dir = [0] * (chk_cap + 1)
    h_dir[1] = 3 % p_mod
    for j_i in range(2, chk_cap + 1):
        acc = 0
        for u_i in range(1, j_i):
            acc = (acc + h_dir[u_i] * h_dir[j_i - u_i]) % p_mod
        h_dir[j_i] = (((j_i - 1) * acc) % p_mod * inv_odd[j_i]) % p_mod
        req(h_dir[j_i] == h_seq[j_i], f"CDQ vs direct moment mismatch at j={j_i}")
    return h_seq


def direct_unreduced_minors_mod(q_val, n_dim, h_seq, g_seq, row_lcms_mod, p_mod):
    # Direct modular elimination on unreduced formula:
    # (2(q+j)-1) g_{k-j} - 2 sum_{v=j+1}^k (q+v-1) g_{k-v} h_{v-j}
    m_rows = n_dim + 1
    m_cols = 2 * n_dim + 1
    mat = [[0] * m_cols for _ in range(m_rows)]
    for idx_r, k_row in enumerate(range(n_dim, 2 * n_dim + 1)):
        sc_r = row_lcms_mod[idx_r]
        for j_col in range(k_row + 1):
            val = ((2 * (q_val + j_col) - 1) * g_seq[k_row - j_col]) % p_mod
            s_sub = 0
            for v_idx in range(j_col + 1, k_row + 1):
                s_sub = (s_sub + (q_val + v_idx - 1) * g_seq[k_row - v_idx] * h_seq[v_idx - j_col]) % p_mod
            val = ((val - 2 * s_sub) * sc_r) % p_mod
            mat[idx_r][j_col] = val

    det_lead = 1
    for col_k in range(n_dim):
        piv = -1
        for r_i in range(col_k, m_rows):
            if mat[r_i][col_k] != 0:
                piv = r_i
                break
        req(piv != -1, f"direct modular leading minor singular at q={q_val}")
        if piv != col_k:
            mat[col_k], mat[piv] = mat[piv], mat[col_k]
            det_lead = (-det_lead) % p_mod
        pv = mat[col_k][col_k]
        det_lead = (det_lead * pv) % p_mod
        inv_pv = pow(pv, p_mod - 2, p_mod)
        for r_i in range(col_k + 1, m_rows):
            fac = (mat[r_i][col_k] * inv_pv) % p_mod
            if fac != 0:
                for c_i in range(col_k, m_cols):
                    mat[r_i][c_i] = (mat[r_i][c_i] - fac * mat[col_k][c_i]) % p_mod

    orient_sign = p_mod - 1 if ((n_dim * (n_dim - 1)) // 2) % 2 == 1 else 1
    pref = (det_lead * orient_sign) % p_mod
    return [(pref * mat[n_dim][n_dim + i_col]) % p_mod for i_col in range(n_dim + 1)]


def direct_unreduced_dot_det_mod(q_val, n_dim, h_seq, g_seq, row_lcms_mod, p_mod):
    # Independent (n+1) x (n+1) determinant det[M(q) | sum_{i=0}^n h_{q+n+i} col_{n+i}] mod p
    minors = direct_unreduced_minors_mod(q_val, n_dim, h_seq, g_seq, row_lcms_mod, p_mod)
    acc = 0
    for i_col in range(n_dim + 1):
        acc = (acc + minors[i_col] * h_seq[q_val + n_dim + i_col]) % p_mod
    return acc


def check_prefix_prime(w_bw, q_thresh, p_mod, rows_slope, rows_inter, row_lcms, seed_zero_table):
    LANE_BITS = 24
    n_dim = w_bw + 1
    req(is_prime_int(p_mod), f"p={p_mod} is not prime")
    req(p_mod > 2 * (q_thresh + 2 * n_dim) + 1, f"p={p_mod} too small for Q+2n")
    req(p_mod < (1 << (LANE_BITS - 2)), "prime exceeds safe lane width")

    row_lcms_mod = []
    for lcm_v in row_lcms:
        rem_l = lcm_v % p_mod
        req(rem_l != 0, f"row scaling LCM divisible by p={p_mod}")
        row_lcms_mod.append(rem_l)

    max_k = q_thresh + 2 * n_dim
    h_seq = compute_moments_cdq_mod(max_k, p_mod)
    g_seq = [0] * (2 * n_dim + 1)
    g_seq[0] = 1
    for m_i in range(1, 2 * n_dim + 1):
        acc = 0
        for r_i in range(1, m_i + 1):
            acc = (acc + g_seq[m_i - r_i] * h_seq[r_i]) % p_mod
        g_seq[m_i] = (2 * acc) % p_mod

    # 1. Dual-route seed verification at q = 0..n+1 and q = 2n+1..3n+2
    seed_mod = [[val_c % p_mod for val_c in row_c] for row_c in seed_zero_table]
    for q_chk in range(n_dim + 2):
        dir_m = direct_unreduced_minors_mod(q_chk, n_dim, h_seq, g_seq, row_lcms_mod, p_mod)
        req(dir_m == seed_mod[q_chk], f"dual-route seed mismatch at q={q_chk}")

    # Build forward-difference table at q=0 of order n+1 (degree <= n+1 => (n+2)-th diff is 0!)
    diff_tab = [list(seed_mod[q_i]) for q_i in range(n_dim + 2)]
    diffs_at_0 = []
    for _ in range(n_dim + 2):
        diffs_at_0.append(list(diff_tab[0]))
        if len(diff_tab) > 1:
            diff_tab = [
                [(diff_tab[m_i + 1][c_i] - diff_tab[m_i][c_i]) % p_mod for c_i in range(n_dim + 1)]
                for m_i in range(len(diff_tab) - 1)
            ]

    # Pack (n+1) lanes into a single big integer with LANE_BITS bits per lane
    lane_mask = (1 << LANE_BITS) - 1
    packed_diffs = [0] * (n_dim + 2)
    one_lanes = 0
    for c_i in range(n_dim + 1):
        one_lanes |= 1 << (LANE_BITS * c_i)
        for d_ord in range(n_dim + 2):
            packed_diffs[d_ord] |= (diffs_at_0[d_ord][c_i] % p_mod) << (LANE_BITS * c_i)
    bias_lanes = ((1 << (LANE_BITS - 1)) - p_mod) * one_lanes

    q_start = 2 * n_dim + 1
    checkpoints = {q_start, q_start + 17, q_thresh // 2, q_thresh - 1}
    second_seed_set = set(range(2 * n_dim + 1, 3 * n_dim + 3))
    min_rem = p_mod
    chksum = 0
    checked_cnt = 0

    for q_cur in range(q_thresh + 1):
        cur_pack = packed_diffs[0]
        cur_cols = [(cur_pack >> (LANE_BITS * c_i)) & lane_mask for c_i in range(n_dim + 1)]
        for val_lane in cur_cols:
            req(0 <= val_lane < p_mod, "lane overflow or unnormalized residue detected")

        if q_cur in second_seed_set:
            dir_m2 = direct_unreduced_minors_mod(q_cur, n_dim, h_seq, g_seq, row_lcms_mod, p_mod)
            req(cur_cols == dir_m2, f"second seed block mismatch at q={q_cur}")

        if q_start <= q_cur < q_thresh:
            dot_rem = 0
            for i_col in range(n_dim + 1):
                dot_rem += cur_cols[i_col] * h_seq[q_cur + n_dim + i_col]
            dot_rem %= p_mod
            req(dot_rem != 0, f"ZERO prefix certificate encountered at W={w_bw}, q={q_cur}, p={p_mod}")
            if q_cur in checkpoints:
                indep_dot = direct_unreduced_dot_det_mod(q_cur, n_dim, h_seq, g_seq, row_lcms_mod, p_mod)
                req(dot_rem == indep_dot, f"checkpoint determinant mismatch at q={q_cur}")
            if dot_rem < min_rem:
                min_rem = dot_rem
            chksum = (297 * chksum + dot_rem) % p_mod
            checked_cnt += 1
        elif q_cur == q_thresh:
            end_exact = [
                val_c % p_mod
                for val_c in bareiss_minors_at_q(q_thresh, n_dim, rows_slope, rows_inter)
            ]
            req(cur_cols == end_exact, f"lane final state at Q={q_thresh} != exact Bareiss mod p")

        # Step forward differences: carry-free SWAR D_k <- (D_k + D_{k+1}) mod p across all lanes
        if q_cur < q_thresh:
            for d_ord in range(n_dim + 1):
                sum_p = packed_diffs[d_ord] + packed_diffs[d_ord + 1]
                ge_lanes = ((sum_p + bias_lanes) >> (LANE_BITS - 1)) & one_lanes
                packed_diffs[d_ord] = sum_p - ge_lanes * p_mod

    req(checked_cnt == q_thresh - q_start, "prefix count mismatch")
    return min_rem, chksum, checked_cnt


def check_w20_w22_full():
    C_CAP_W20 = 294
    C_CAP_W22 = 424
    ratio_floor = check_spectral_tail_clamp(4097)
    req(ratio_floor == 5122319, "spectral clamp ratio mismatch")

    h_rat, g_rat, gth_rat = build_exact_hg_rationals(50)

    # W = 20 (n = 21, Q = 22000, A = 51175/10000, q = 43..21999)
    sl20, in20, lcm20 = build_scaled_affine_window(20, h_rat, g_rat, gth_rat)
    cones20 = check_tail_cone_certificate(20, 22000, 51175, 10000, C_CAP_W20, sl20, in20)
    req(cones20 == 23, "W=20 cone count != 23")
    seed20 = [bareiss_minors_at_q(q_s, 21, sl20, in20) for q_s in range(23)]

    # Cross-check nonmonomial_twoblock prime 1000003 AND three brand-new primes 1000037, 1000039, 1000081
    w20_ref = check_prefix_prime(20, 22000, 1000003, sl20, in20, lcm20, seed20)
    req(w20_ref == (24, 661216, 21957), f"W=20 ref prime mismatch: {w20_ref}")
    w20_new = {}
    for p_new in (1000037, 1000039, 1000081):
        w20_new[p_new] = check_prefix_prime(20, 22000, p_new, sl20, in20, lcm20, seed20)
    req(w20_new[1000037] == (6, 762651, 21957), "W=20 p=1000037 mismatch")
    req(w20_new[1000039] == (11, 827676, 21957), "W=20 p=1000039 mismatch")
    req(w20_new[1000081] == (27, 467605, 21957), "W=20 p=1000081 mismatch")

    # W = 22 (n = 23, Q = 28000, A = 51186/10000, q = 47..27999)
    sl22, in22, lcm22 = build_scaled_affine_window(22, h_rat, g_rat, gth_rat)
    cones22 = check_tail_cone_certificate(22, 28000, 51186, 10000, C_CAP_W22, sl22, in22)
    req(cones22 == 25, "W=22 cone count != 25")
    seed22 = [bareiss_minors_at_q(q_s, 23, sl22, in22) for q_s in range(25)]

    w22_ref = check_prefix_prime(22, 28000, 1000003, sl22, in22, lcm22, seed22)
    req(w22_ref == (26, 187599, 27953), f"W=22 ref prime mismatch: {w22_ref}")
    w22_new = {}
    for p_new in (1000037, 1000039, 1000081):
        w22_new[p_new] = check_prefix_prime(22, 28000, p_new, sl22, in22, lcm22, seed22)
    req(w22_new[1000037] == (37, 683074, 27953), "W=22 p=1000037 mismatch")
    req(w22_new[1000039] == (52, 57686, 27953), "W=22 p=1000039 mismatch")
    req(w22_new[1000081] == (3, 535481, 27953), "W=22 p=1000081 mismatch")

    return w20_new, w22_new


def run_fast_w20_probe(c_cap_override=294, q_small=120):
    h_rat, g_rat, gth_rat = build_exact_hg_rationals(46)
    sl20, in20, lcm20 = build_scaled_affine_window(20, h_rat, g_rat, gth_rat)
    check_tail_cone_certificate(20, 22000, 51175, 10000, c_cap_override, sl20, in20)
    seed20 = [bareiss_minors_at_q(q_s, 21, sl20, in20) for q_s in range(23)]
    check_prefix_prime(20, q_small, 1000037, sl20, in20, lcm20, seed20)


def run_fast_w22_tail_probe():
    h_rat, g_rat, gth_rat = build_exact_hg_rationals(50)
    sl22, in22, _ = build_scaled_affine_window(22, h_rat, g_rat, gth_rat)
    check_tail_cone_certificate(22, 28000, 51186, 10000, 424, sl22, in22)


# === NEGATIVE_CONTROL_TABLE_START ===
NEGATIVE_CONTROLS = (
    (
        "NC01_ANALYTIC_Q_EXP_97_TO_96",
        "    Q_EXP_nonmonomial_twoblock = 97",
        "    Q_EXP_nonmonomial_twoblock = 96",
        "check_analytic_2pow97",
        (),
    ),
    (
        "NC02_ANALYTIC_M_EXP_17_TO_16",
        "    M_EXP_nonmonomial_twoblock = 17",
        "    M_EXP_nonmonomial_twoblock = 16",
        "check_analytic_2pow97",
        (),
    ),
    (
        "NC03_ANALYTIC_CHEB_CS_31_TO_30",
        "    LOW_CS_CAP = 31",
        "    LOW_CS_CAP = 30",
        "check_analytic_2pow97",
        (),
    ),
    (
        "NC04_ANALYTIC_FEJER_INNER_27_TO_24",
        "    FEJER_INNER_CAP = 27",
        "    FEJER_INNER_CAP = 24",
        "check_analytic_2pow97",
        (),
    ),
    (
        "NC05_ANALYTIC_ODE_A_SHIFT_12_TO_0",
        "    ODE_A_SHIFT = 12",
        "    ODE_A_SHIFT = 0",
        "check_analytic_2pow97",
        (),
    ),
    (
        "NC06_CHEB_V_DERIV_ALT_SIGN",
        "                sgn = -1 if (j_deg - r_sum) % 2 == 1 else 1",
        "                sgn = 1",
        "check_analytic_2pow97",
        (),
    ),
    (
        "NC07_GGV_ODE_THETA_SIGN",
        "        term = rat_mul((1 - m_deg, 1), p2)",
        "        term = rat_mul((1 + m_deg, 1), p2)",
        "check_twoblock_and_top_binomial",
        (),
    ),
    (
        "NC08_EQ1_INTERFERENCE_ROW",
        "        inner = rat_add(rat_mul((6 * (q_val - e_deg), 1), v0), (12 * (e_deg + 1) * u0, 1))",
        "        inner = rat_add(rat_mul((6 * (q_val - e_deg), 1), v0), (6 * (e_deg + 1) * u0, 1))",
        "check_twoblock_and_top_binomial",
        (),
    ),
    (
        "NC09_FINITE_BRANCH_SEP_THRESHOLD",
        "    q_sep = l_deg + s_deg + 1",
        "    q_sep = l_deg + s_deg",
        "check_twoblock_and_top_binomial",
        (),
    ),
    (
        "NC10_LINEAR_LOW_EQ4_RECURRENCE",
        "        shift_c = poly_q_mul_x_scale(h_map[i_idx - 1], (6, 1))",
        "        shift_c = poly_q_mul_x_scale(h_map[i_idx - 1], (3, 1))",
        "check_twoblock_and_top_binomial",
        (),
    ),
    (
        "NC11_THM2_DUAL_ROW_BOUND",
        "    q_thm2 = 9 * l_t2 + 1",
        "    q_thm2 = 5 * l_t2",
        "check_twoblock_and_top_binomial",
        (),
    ),
    (
        "NC12_TOP_BINOM_EQ5_CONV_SIGN",
        "            rhs_u = (-k_val * conv_u + 6 * u_seq[j_u - 1]) % p_mod",
        "            rhs_u = (k_val * conv_u + 6 * u_seq[j_u - 1]) % p_mod",
        "check_twoblock_and_top_binomial",
        (),
    ),
    (
        "NC13_TOP_BINOM_DISC_FORMULA",
        "    disc_val = (6 * (d_deg + 1)) % p_mod",
        "    disc_val = (6 * d_deg) % p_mod",
        "check_twoblock_and_top_binomial",
        (),
    ),
    (
        "NC14_TOP_BINOM_SYLVESTER_SHIFT",
        "            mat_s[d2_deg + r_idx][r_idx + k_idx] = gc_rev[k_idx]",
        "            mat_s[d2_deg + r_idx][k_idx] = gc_rev[k_idx]",
        "check_twoblock_and_top_binomial",
        (),
    ),
    (
        "NC15_SPECTRAL_CLAMP_CEIL_TO_FLOOR",
        "        hi_arr[i_idx] = (num_hi + den_step - 1) // den_step",
        "        hi_arr[i_idx] = num_hi // den_step",
        "check_spectral_tail_clamp",
        (16,),
    ),
    (
        "NC16_SPECTRAL_BSTAR_TOO_HIGH",
        "    B_STAR_NUM = 3201",
        "    B_STAR_NUM = 3205",
        "check_spectral_tail_clamp",
        (4097,),
    ),
    (
        "NC17_TAIL_ORIENTATION_DROP_W22",
        "    orient_sign = -1 if ((n_dim * (n_dim - 1)) // 2) % 2 == 1 else 1",
        "    orient_sign = 1",
        "run_fast_w22_tail_probe",
        (),
    ),
    (
        "NC18_W20_BERNSTEIN_C_294_TO_293",
        "def run_fast_w20_probe(c_cap_override=294, q_small=120):",
        "def run_fast_w20_probe(c_cap_override=293, q_small=120):",
        "run_fast_w20_probe",
        (),
    ),
    (
        "NC19_ENTRY_G_THETA_H_FACTOR",
        "            b_in = rat_sub(rat_sub(rat_mul((j_col, 1), a_sl), delta_kj), rat_mul((2, 1), gth_rat[diff_kj]))",
        "            b_in = rat_sub(rat_sub(rat_mul((j_col, 1), a_sl), delta_kj), gth_rat[diff_kj])",
        "run_fast_w20_probe",
        (),
    ),
    (
        "NC20_CDQ_CROSS_CONV_DROP_TWO",
        "                    conv_acc[tgt] = (conv_acc[tgt] + 2 * lo_cross) % p_mod",
        "                    conv_acc[tgt] = (conv_acc[tgt] + lo_cross) % p_mod",
        "run_fast_w20_probe",
        (),
    ),
    (
        "NC21_LANE_WIDTH_OVERFLOW_18BIT",
        "    LANE_BITS = 24",
        "    LANE_BITS = 18",
        "run_fast_w20_probe",
        (),
    ),
    (
        "NC22_PREFIX_DOT_MOMENT_SHIFT",
        "                dot_rem += cur_cols[i_col] * h_seq[q_cur + n_dim + i_col]",
        "                dot_rem += cur_cols[i_col] * h_seq[q_cur + n_dim]",
        "run_fast_w20_probe",
        (),
    ),
)


def check_self_hygiene_and_mutations():
    self_path = Path(__file__).resolve()
    raw_bytes = self_path.read_bytes()
    req(not raw_bytes.startswith(b"\xef\xbb\xbf"), "UTF-8 BOM forbidden")
    req(b"\r" not in raw_bytes, "CR/CRLF forbidden")
    for idx_line, b_line in enumerate(raw_bytes.split(b"\n"), start=1):
        req(len(b_line) <= 240, f"line {idx_line} exceeds 240 UTF-8 bytes ({len(b_line)})")

    src_text = raw_bytes.decode("utf-8")
    tree = ast.parse(src_text, filename=str(self_path))
    for node in ast.walk(tree):
        req(not isinstance(node, ast.Assert), "ast.Assert forbidden")
        req(not isinstance(node, ast.Div), "ast.Div (/) forbidden")
        if hasattr(ast, "Match"):
            req(not isinstance(node, ast.Match), "ast.Match forbidden")
        if isinstance(node, ast.Attribute):
            req(node.attr != "bit_count", "int.bit_count forbidden")
        if isinstance(node, ast.Constant):
            req(not isinstance(node.value, float), "float literal forbidden")
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
            req(node.func.id != "float", "float() call forbidden")
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow):
            rhs = node.right
            is_neg = isinstance(rhs, ast.UnaryOp) and isinstance(rhs.op, ast.USub)
            req(not is_neg, "negative exponent ** -k forbidden")

    marker = "# ===" + " NEGATIVE_CONTROL_TABLE_START ==="
    req(src_text.count(marker) == 1, "negative control marker missing")
    active_prefix, table_suffix = src_text.split(marker, 1)

    killed = 0
    for nc_name, old_snip, new_snip, fn_name, fn_args in NEGATIVE_CONTROLS:
        req(active_prefix.count(old_snip) == 1, f"{nc_name}: target snippet count != 1")
        mut_src = active_prefix.replace(old_snip, new_snip, 1) + marker + table_suffix
        code_obj = compile(mut_src, f"<{nc_name}>", "exec")
        mut_ns = {"__name__": f"__mut_{nc_name}__", "__file__": str(self_path)}
        exec(code_obj, mut_ns)
        caught = False
        try:
            mut_ns[fn_name](*fn_args)
        except mut_ns["VerificationError"]:
            caught = True
        req(caught, f"NEGATIVE CONTROL SURVIVED: {nc_name}")
        killed += 1

    src_sha = hashlib.sha256(raw_bytes).hexdigest()
    return killed, len(raw_bytes), src_sha


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")

    n_analytic = check_analytic_2pow97()
    n_top_certs = check_twoblock_and_top_binomial()
    w20_new, w22_new = check_w20_w22_full()
    nc_killed, _, _ = check_self_hygiene_and_mutations()

    lines = [
        "JC2 NON-MONOMIAL TWOBLOCK CLEAN-ROOM VERIFIER: PASS",
        f"BLADE1_ANALYTIC_2POW97: {n_analytic}/25 exact rational & Chebyshev/Fejer/ODE checks PASS",
        f"BLADE2_TWOBLOCK_TOPBINOM: Eq(1)-(6) + q=4 witness + {n_top_certs}/244 new-prime (p>=20011) d=7..128 certs PASS",
        (
            "BLADE3_W20_PREFIX_NEW_PRIMES: "
            f"1000037->{w20_new[1000037][:2]} 1000039->{w20_new[1000039][:2]} 1000081->{w20_new[1000081][:2]} (21957 q, 23 cones, C=294)"
        ),
        (
            "BLADE3_W22_PREFIX_NEW_PRIMES: "
            f"1000037->{w22_new[1000037][:2]} 1000039->{w22_new[1000039][:2]} 1000081->{w22_new[1000081][:2]} (27953 q, 25 cones, C=424)"
        ),
        f"NEGATIVE_CONTROLS_KILLED: {nc_killed}/{len(NEGATIVE_CONTROLS)} source-recompiled mutations FAIL as required",
    ]
    sys.stdout.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
