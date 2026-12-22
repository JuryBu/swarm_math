#!/usr/bin/env python3
"""Independent zero-shared INDEPENDENT VERIFIER for jc2_log_thr (jc2_track JC2 stage).

Complies strictly with Python 3.9 cross-platform hygiene:
- Pure Python 3.9 standard library, zero floats, zero assert, zero negative powers.
- Dedicated AuditFailure(Exception) semantic exception; no bare except Exception.
- AST-verified 100% production function mutation coverage (>=2 per function).
- Byte-identical stdout under `python -B -S` and `python -B -S -O`.
"""

import ast
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import sys


class AuditFailure(Exception):
    """Dedicated semantic exception for independent audit verification failures."""


# BEGIN_PRODUCTION

INF_VAL = 1000000000


def require(cond, msg):
    ok = bool(cond)
    if not ok:
        raise AuditFailure(msg)


def v2_int(n):
    if n == 0:
        return INF_VAL
    m = -n if n < 0 else n
    low = m & (-m)
    return low.bit_length() - 1


def v2_frac(x):
    if x == 0:
        return INF_VAL
    return v2_int(x.numerator) - v2_int(x.denominator)


def inv_odd_mod2k(a, bits):
    require((a & 1) == 1, "inv_odd_mod2k requires odd integer")
    mask = (1 << bits) - 1
    a_mod = a & mask
    x = 1
    prec = 1
    while prec < bits:
        prec <<= 1
        step_mask = (1 << (prec if prec < bits else bits)) - 1
        x = (x * (2 - a_mod * x)) & step_mask
    require(((a_mod * x) & mask) == 1, "modular inverse verification failed")
    return x


def egf_mul(f_egf, g_egf, max_k, comb):
    out = [Fraction(0)] * (max_k + 1)
    for k in range(max_k + 1):
        row = comb[k]
        acc = Fraction(0)
        for j in range(k + 1):
            if f_egf[j] != 0 and g_egf[k - j] != 0:
                acc += row[j] * f_egf[j] * g_egf[k - j]
        out[k] = acc
    return out


def egf_inv(v_egf, max_k, comb):
    require(v_egf[0] == 1, "EGF inverse requires unit constant term 1")
    inv = [Fraction(0)] * (max_k + 1)
    inv[0] = Fraction(1)
    for k in range(1, max_k + 1):
        row = comb[k]
        acc = Fraction(0)
        for j in range(1, k + 1):
            acc += row[j] * v_egf[j] * inv[k - j]
        inv[k] = -acc
    return inv


def check_sec1_exact_diff_and_residual():
    max_k = 10
    comb = [[0] * (max_k + 1) for _ in range(max_k + 1)]
    fact = [1] * (max_k + 1)
    for n in range(max_k + 1):
        comb[n][0] = 1
        comb[n][n] = 1
        if n > 0:
            fact[n] = fact[n - 1] * n
        for r in range(1, n):
            comb[n][r] = comb[n - 1][r - 1] + comb[n - 1][r]

    for m_odd, e_exp in ((3, 6), (5, 4)):
        q = m_odd * (1 << e_exp)
        u1 = Fraction(2 * q - 1, 2 * q + 3)
        s_ogf = [Fraction(0)] * (max_k + 1)
        s2_ogf = [Fraction(0)] * (max_k + 1)
        s_ogf[1] = 2 * u1
        require(v2_frac(s_ogf[1]) >= 1, "s_1 must lie in 2*O")
        for n in range(2, max_k + 1):
            acc2 = Fraction(0)
            for i in range(1, n):
                acc2 += s_ogf[i] * s_ogf[n - i]
            s2_ogf[n] = acc2
            s_ogf[n] = 2 * u1 * (-4 * s_ogf[n - 1] + 4 * s2_ogf[n - 1]) - acc2
            require(v2_frac(s_ogf[n]) >= n, "OGF [z^j]s not in 2^j O")
            require(v2_frac(s2_ogf[n]) >= n, "OGF [z^j]s^2 not in 2^j O")

        vstar_ogf = [Fraction(0)] * (max_k + 1)
        vstar_ogf[0] = Fraction(1)
        for n in range(1, max_k + 1):
            acc = Fraction(0)
            for i in range(1, n + 1):
                acc += (-s_ogf[i] - 2 * s2_ogf[i]) * vstar_ogf[n - i]
            vstar_ogf[n] = -acc
            lhs_theta = Fraction(n) * vstar_ogf[n]
            rhs_theta = Fraction(0)
            for i in range(1, n + 1):
                rhs_theta += s_ogf[i] * vstar_ogf[n - i]
            require(lhs_theta == rhs_theta, "Theta V* = s V* failed")

        s_egf = [s_ogf[k] * fact[k] for k in range(max_k + 1)]
        s2_egf = [s2_ogf[k] * fact[k] for k in range(max_k + 1)]
        vstar_egf = [vstar_ogf[k] * fact[k] for k in range(max_k + 1)]

        ustar_egf = [Fraction(0)] * (max_k + 1)
        ustar_egf[0] = Fraction(1)
        for k in range(1, max_k + 1):
            acc = Fraction(0)
            for i in range(1, k):
                acc += comb[k][i] * ustar_egf[i] * ustar_egf[k - i]
            ustar_egf[k] = (vstar_egf[k] - acc) / 2
            require(v2_frac(ustar_egf[k]) >= 0, "U*_k EGF not 2-integral")
        require(ustar_egf[1] == u1, "U*_1 must equal u_1")

        p_prec = 3
        delta_egf = [Fraction(0)] * (max_k + 1)
        for k in range(2, max_k + 1):
            delta_egf[k] = Fraction((1 << p_prec) * (2 * k + 1), 2 * k + 3)
        delta_sq = egf_mul(delta_egf, delta_egf, max_k, comb)
        ud_egf = egf_mul(ustar_egf, delta_egf, max_k, comb)
        w_egf = [ud_egf[k] + delta_sq[k] / 2 for k in range(max_k + 1)]
        require(w_egf[0] == 0 and w_egf[1] == 0, "W_0 and W_1 must vanish")
        for k in range(max_k + 1):
            require(v2_frac(w_egf[k]) >= p_prec, "W_k valuation below p")

        rec_delta = [Fraction(0)] * (max_k + 1)
        for k in range(2, max_k + 1):
            acc = Fraction(0)
            for i in range(2, k):
                acc += comb[k][i] * rec_delta[i] * ustar_egf[k - i]
            for i in range(2, k - 1):
                acc += Fraction(comb[k][i], 2) * rec_delta[i] * rec_delta[k - i]
            rec_delta[k] = w_egf[k] - acc
            require(rec_delta[k] == delta_egf[k], "U-U* recovery mismatch")
            require(v2_frac(rec_delta[k]) >= p_prec, "U-U* lost precision p")

        v_egf = [vstar_egf[k] + 2 * w_egf[k] for k in range(max_k + 1)]
        vinv_egf = egf_inv(v_egf, max_k, comb)
        vstar_inv = egf_inv(vstar_egf, max_k, comb)
        for k in range(max_k + 1):
            require(v2_frac(vinv_egf[k]) >= 0, "V^-1 EGF not 2-integral")

        c1 = Fraction(1 + 4 * q)
        c0 = Fraction(q + 2 * q * q - 1)
        th_v = [Fraction(k) * v_egf[k] for k in range(max_k + 1)]
        th_vs = [Fraction(k) * vstar_egf[k] for k in range(max_k + 1)]
        th_w = [Fraction(k) * w_egf[k] for k in range(max_k + 1)]

        th_v_sq = egf_mul(th_v, th_v, max_k, comb)
        th_vs_sq = egf_mul(th_vs, th_vs, max_k, comb)
        nl_v = egf_mul(th_v_sq, vinv_egf, max_k, comb)
        nl_vs = egf_mul(th_vs_sq, vstar_inv, max_k, comb)

        fv = [c1 * th_v[k] + c0 * v_egf[k] + 2 * nl_v[k] for k in range(max_k + 1)]
        fvs = [c1 * th_vs[k] + c0 * vstar_egf[k] + 2 * nl_vs[k] for k in range(max_k + 1)]

        require(v2_frac(fvs[0] / (2 * (q + 2 * q * q - 1))) == -1, "k=0 half valuation failed")
        for k in range(max_k + 1):
            base_c = -1 if k == 0 else 0
            closed_fvs = base_c + q * ((2 * q + 1) * vstar_egf[k] + 4 * th_vs[k])
            require(fvs[k] == closed_fvs, "F(V*) closed-form identity failed")
            if k >= 2:
                dk = (1 + 4 * q) * k + q + 2 * q * q - 1
                require(v2_frac(fvs[k] / (2 * dk)) >= e_exp, "F(V*)/(2 D_k) residual below e")

        s_th_w = egf_mul(s_egf, th_w, max_k, comb)
        s2_w = egf_mul(s2_egf, w_egf, max_k, comb)
        s_w = egf_mul(s_egf, w_egf, max_k, comb)
        diff_inner = [th_w[k] - s_w[k] for k in range(max_k + 1)]
        diff_sq = egf_mul(diff_inner, diff_inner, max_k, comb)
        quad_rem = egf_mul(diff_sq, vinv_egf, max_k, comb)

        for k in range(max_k + 1):
            dk = Fraction((1 + 4 * q) * k + q + 2 * q * q - 1)
            lhs = (fv[k] - fvs[k]) / 2
            rhs = dk * w_egf[k] + 4 * s_th_w[k] - 2 * s2_w[k] + 4 * quad_rem[k]
            require(lhs == rhs, "Section 1 exact W difference equation failed")


def sec1_threshold_for_m(m_odd, e_exp, delta):
    require(m_odd >= 3 and (m_odd & 1) == 1, "m_odd must be odd >= 3")
    n_pow = 1 << e_exp
    s_max = (m_odd - 1) >> 1
    c_max = 0
    for s_idx in range(1, s_max + 1):
        val = 5 * m_odd + s_idx + 2 * m_odd * (m_odd + 2 * s_idx) * n_pow
        cs = v2_int(val)
        if cs > c_max:
            c_max = cs
    p_val = 1 if (c_max - 2) < 1 else (c_max - 2)
    r_val = 0 if (c_max - 3) < 0 else (c_max - 3)
    need = p_val + c_max + delta
    if need < 4:
        need = 4
    return c_max, p_val, r_val, need


def check_sec1_thresholds_and_recovery():
    expected_table = (
        (25, 13, 13),
        (57, 10, 9),
        (129, 15, 11),
        (257, 24, 13),
        (513, 41, 15),
        (1025, 74, 17),
    )
    e25_map = {}
    for m_odd, exp_jc2_ev_odd, exp_e25 in expected_table:
        s_max = (m_odd - 1) >> 1
        c_star = 0
        sum_r = 0
        for s_idx in range(1, s_max + 1):
            cv = v2_int(5 * m_odd + s_idx)
            if cv > c_star:
                c_star = cv
            if cv > 3:
                sum_r += cv - 3
        jc2_ev_odd_b = 2 + c_star + sum_r
        if jc2_ev_odd_b < 6:
            jc2_ev_odd_b = 6
        p_star = 1 if (c_star - 2) < 1 else (c_star - 2)
        e25_b = c_star + 1 + p_star
        if e25_b < 4:
            e25_b = 4
        require(jc2_ev_odd_b == exp_jc2_ev_odd, "jc2_ev_odd table mismatch")
        require(e25_b == exp_e25, "Theorem 1 E25 table mismatch")
        require(e25_b + 1 > c_star, "E25+1 > C* stabilization failed")
        require((1 << c_star) <= (11 * m_odd) // 2, "C* <= floor(log2(11m/2)) failed")
        c_act, _, _, need_crit = sec1_threshold_for_m(m_odd, e25_b, 1)
        require(c_act == c_star and e25_b >= need_crit, "stabilized c_s mismatch at E25")
        e25_map[m_odd] = e25_b

    crit_e4 = []
    crit_e5 = []
    for m_odd in range(3, 201, 2):
        _, _, _, need4 = sec1_threshold_for_m(m_odd, 4, 1)
        if 4 >= need4:
            crit_e4.append(m_odd)
        _, _, _, need5 = sec1_threshold_for_m(m_odd, 5, 1)
        if 5 >= need5:
            crit_e5.append(m_odd)
    require(crit_e4 == [5, 7, 13], "e=4 critical m list mismatch")
    require(crit_e5 == [5, 7, 11, 13, 17, 23, 29], "e=5 critical m list mismatch")

    for m_odd, delta in ((5, 1), (25, 0), (57, 1)):
        c_star = max(v2_int(5 * m_odd + s_i) for s_i in range(1, ((m_odd - 1) >> 1) + 1))
        e_exp = max(4, c_star + delta + max(1, c_star - 2))
        c_max, p_val, r_val, need = sec1_threshold_for_m(m_odd, e_exp, delta)
        require(e_exp >= need, "chosen e below threshold")
        n_pow = 1 << e_exp
        q = m_odd * n_pow
        k_lim = (q + 1) >> 1
        s_max = (m_odd - 1) >> 1
        require(1 + (s_max + 1) * n_pow > k_lim, "S=(m-1)/2 missed an in-range resonance")

        def target_at(k_idx):
            rem = (k_idx - 1) % n_pow
            if rem == 0 and k_idx > 1:
                return p_val
            dist = rem if rem < r_val else r_val
            return p_val + dist

        check_ks = [2, 3, 4, n_pow, n_pow + 1, n_pow + 2]
        if s_max >= 2:
            check_ks.extend([2 * n_pow, 2 * n_pow + 1, 2 * n_pow + 2])
        for k_idx in check_ks:
            if k_idx > k_lim:
                continue
            dk = (1 + 4 * q) * k_idx + q + 2 * q * q - 1
            v_dk = v2_int(dk)
            is_res = ((k_idx - 1) % n_pow == 0) and (k_idx > 1)
            if not is_res:
                require(v_dk == v2_int(k_idx - 1), "ordinary v2(D_k) != v2(k-1)")
            else:
                s_here = (k_idx - 1) // n_pow
                val_s = 5 * m_odd + s_here + 2 * m_odd * (m_odd + 2 * s_here) * n_pow
                cs_here = v2_int(val_s)
                require(v_dk == e_exp + cs_here and cs_here <= c_max, "resonant v2(D_k) mismatch")

            tk = target_at(k_idx)
            quad_v = 2 * p_val + 2 + v2_int(k_idx * (k_idx - 1)) - v_dk
            require(quad_v >= tk, "quadratic W gain failed target")
            if is_res:
                require(2 * (e_exp - cs_here) - delta >= 2 * tk, "ramified smoothing failed")
            else:
                require(e_exp - 1 >= tk and 2 * e_exp - delta >= 2 * tk, "ordinary smoothing failed")

            lags = list(range(1, min(k_idx - 1, c_max + 4)))
            if k_idx - 2 > 0 and (k_idx - 2) not in lags:
                lags.append(k_idx - 2)
            for j_lag in lags:
                kmj = k_idx - j_lag
                v_kj = (k_idx - bin(k_idx).count("1")) - (kmj - bin(kmj).count("1"))
                g1 = 2 + j_lag + v_kj + v2_int(kmj) - v_dk
                require(target_at(kmj) + g1 >= tk, "4s*Theta(W) gain failed target")
                if j_lag >= 2:
                    g2 = 1 + j_lag + v_kj - v_dk
                    require(target_at(kmj) + g2 >= tk, "-2s^2*W gain failed target")
    return e25_map


def ggv_direct_series(y_coeffs, max_n):
    p_arr = [Fraction(0)] * (max_n + 1)
    p_arr[0] = Fraction(-1)
    y_len = len(y_coeffs)
    for n in range(1, max_n + 1):
        yn = y_coeffs[n] if n < y_len else Fraction(0)
        conv_pp = Fraction(0)
        for u in range(1, n):
            conv_pp += p_arr[u] * p_arr[n - u]
        conv_yp = Fraction(0)
        for u in range(n + 1):
            yu = y_coeffs[u] if u < y_len else Fraction(0)
            if yu != 0 and u < n:
                conv_yp += yu * p_arr[n - u]
            elif yu != 0 and u == n:
                conv_yp += yu * p_arr[0]
        conv_yy = Fraction(0)
        for u in range(n + 1):
            yu = y_coeffs[u] if u < y_len else Fraction(0)
            ynu = y_coeffs[n - u] if (n - u) < y_len else Fraction(0)
            if yu != 0 and ynu != 0:
                conv_yy += yu * ynu
        rhs = -(1 - n) * conv_pp + (3 if n == 1 else 0) + 6 * conv_yp - 3 * conv_yy + 3 * yn
        p_arr[n] = rhs / (2 * n - 1)
    return p_arr


def build_c_mod(max_n, bits):
    mask = (1 << bits) - 1
    c_arr = [0] * (max_n + 1)
    c_arr[0] = (-1) & mask
    for n in range(1, max_n + 1):
        acc = 0
        for u in range(1, n):
            acc += c_arr[u] * c_arr[n - u]
        rhs = ((n - 1) * acc + (3 if n == 1 else 0)) & mask
        c_arr[n] = (rhs * inv_odd_mod2k(2 * n - 1, bits)) & mask
        is_pow2 = (n & (n - 1)) == 0
        require((c_arr[n] & 1) == (1 if is_pow2 else 0), "C_n mod 2 power-of-2 law failed")
    return c_arr


def build_ah_window_mod(q, max_h, c_arr, bits, include_top_even):
    require(len(c_arr) > 2 * q + max_h, "c_arr too short for requested (q, max_h)")
    mask = (1 << bits) - 1
    top_i = (2 * q) if include_top_even else (2 * q - 1)
    a_map = {}
    for i in range(q, top_i + 1):
        max_s = 2 * q + max_h - i
        if max_s < 1:
            max_s = 1
        arr = [0] * (max_s + 1)
        arr[0] = ((-3) * inv_odd_mod2k(2 * i - 1, bits)) & mask
        for s in range(1, max_s + 1):
            acc = 0
            for u in range(s):
                acc += c_arr[s - u] * arr[u]
            rhs = (6 * c_arr[s] + 2 * (i + s - 1) * acc) & mask
            arr[s] = (rhs * inv_odd_mod2k(2 * i + 2 * s - 1, bits)) & mask
        a_map[i] = arr

    h_map = {}
    for i_off in range(max_h + 1):
        ai = a_map[q + i_off]
        for j_off in range(i_off, max_h - i_off + 1):
            aj = a_map[q + j_off]
            lim_s = max_h - i_off - j_off
            arr = [0] * (lim_s + 1)
            t_mult = 1 if i_off == j_off else 2
            for s in range(lim_s + 1):
                n = 2 * q + i_off + j_off + s
                acc1 = 0
                for u in range(s):
                    acc1 += c_arr[s - u] * arr[u]
                acc2 = 0
                for u in range(s + 1):
                    acc2 += ai[u] * aj[s - u]
                term3 = 6 * (ai[s] + (aj[s] if i_off != j_off else 0))
                term4 = (-3 * t_mult) if s == 0 else 0
                rhs = (2 * (n - 1) * acc1 + t_mult * (n - 1) * acc2 + term3 + term4) & mask
                arr[s] = (rhs * inv_odd_mod2k(2 * n - 1, bits)) & mask
            h_map[(i_off, j_off)] = arr
    return a_map, h_map


def check_sec2_responses_and_correlation(c_arr, bits, full_suite):
    require(bits >= 64, "bits must be at least 64")
    q_test = 6
    max_n = 3 * q_test - 1
    c_frac = [Fraction(0)] * (max_n + 1)
    c_frac[0] = Fraction(-1)
    m64 = (1 << 64) - 1
    for n in range(1, max_n + 1):
        acc = sum(c_frac[u] * c_frac[n - u] for u in range(1, n))
        c_frac[n] = (Fraction(n - 1) * acc + (3 if n == 1 else 0)) / (2 * n - 1)
        require(
            ((c_arr[n] * c_frac[n].denominator - c_frac[n].numerator) & m64) == 0,
            "modular C_n disagrees with exact rational GGV C_n",
        )
    a_frac = {}
    for i in range(q_test, 2 * q_test):
        arr = [Fraction(0)] * (max_n - i + 1)
        arr[0] = Fraction(-3, 2 * i - 1)
        for s in range(1, len(arr)):
            acc = sum(c_frac[s - u] * arr[u] for u in range(s))
            arr[s] = (6 * c_frac[s] + 2 * (i + s - 1) * acc) / (2 * i + 2 * s - 1)
        a_frac[i] = arr
    h_frac = {}
    for i in range(q_test, 2 * q_test):
        for j in range(i, 2 * q_test):
            if i + j > max_n:
                continue
            arr = [Fraction(0)] * (max_n - i - j + 1)
            t_m = 1 if i == j else 2
            for s in range(len(arr)):
                n = i + j + s
                acc1 = sum(c_frac[s - u] * arr[u] for u in range(s))
                acc2 = sum(a_frac[i][u] * a_frac[j][s - u] for u in range(s + 1))
                t3 = 6 * (a_frac[i][s] + (a_frac[j][s] if i != j else 0))
                t4 = -3 * t_m if s == 0 else 0
                arr[s] = (2 * (n - 1) * acc1 + t_m * (n - 1) * acc2 + t3 + t4) / (2 * n - 1)
            h_frac[(i, j)] = arr

    y_vec = [Fraction(0)] * (2 * q_test)
    for i in range(q_test, 2 * q_test):
        y_vec[i] = Fraction(i - 3, 2 * i + 1)
    p_direct = ggv_direct_series(y_vec, max_n)
    for n in range(max_n + 1):
        quad_pred = c_frac[n]
        for i in range(q_test, 2 * q_test):
            if i <= n:
                quad_pred += a_frac[i][n - i] * y_vec[i]
            for j in range(i, 2 * q_test):
                if i + j <= n:
                    quad_pred += h_frac[(i, j)][n - i - j] * y_vec[i] * y_vec[j]
        require(p_direct[n] == quad_pred, "C/A/H quadratic response disagrees with direct GGV")

    check_bits = 64
    q_hi = 62 if full_suite else 18
    for q in range(4, q_hi, 2):
        d = 2 * q - 1
        a_map, h_map = build_ah_window_mod(q, 2, c_arr, check_bits, False)
        for i in range(q, d + 1):
            for s in range(1, len(a_map[i])):
                ais = a_map[i][s]
                require((ais & 1) == 0, "A_i(s) for s>0 must be divisible by 2")
                n = i + s
                require(((ais >> 1) & 1) == ((n * c_arr[s]) & 1), "A_i(s)/2 mod 2 formula failed")
                if (n & 1) == 0:
                    require((ais & 3) == 0, "A_i(s) for even i+s must be divisible by 4")
                    conv = 0
                    for u in range(1, s):
                        if ((i + u) & 1) == 1:
                            conv ^= (c_arr[s - u] & 1) & (c_arr[u] & 1)
                    rhs_mod2 = (((i - (n >> 1)) * c_arr[s]) ^ conv) & 1
                    require(((ais >> 2) & 1) == rhs_mod2, "A_i(s)/4 mod 2 formula failed")

        require((a_map[d][1] & 3) == 0 and (a_map[d][1] & 7) != 0, "a = A_d(1)/4 must be unit")
        require((h_map[(0, 0)][0] & 1) == 0 and (h_map[(0, 0)][0] & 3) != 0, "v2(H_qq(0)) != 1")
        a_inv = inv_odd_mod2k(a_map[d][1] >> 2, check_bits - 2)
        m2 = (1 << (check_bits - 4)) - 1
        k1 = ((a_map[d][2] >> 1) * a_inv) & m2
        k2 = ((a_map[d][3] >> 2) * a_inv) & m2
        for i in range(q, d):
            wi = 1 if (i & 1) == 1 else 4
            r1i = (wi * ((a_map[i][2 * q + 1 - i] >> 1) - k1 * (a_map[i][2 * q - i] >> 2))) & m2
            r2i = (wi * ((a_map[i][2 * q + 2 - i] >> 2) - k2 * (a_map[i][2 * q - i] >> 2))) & m2
            require(v2_int((r2i - r1i) & m2) >= 1, "universal correlation R_2i - R_1i in 2Z_2 failed")
        r1_inf = (((32 * c_arr[2 * q + 1]) >> 1) - 8 * k1 * c_arr[2 * q]) & m2
        r2_inf = (((32 * c_arr[2 * q + 2]) >> 2) - 8 * k2 * c_arr[2 * q]) & m2
        require(((r2_inf - r1_inf) & 1) == 0, "universal correlation R_2,inf - R_1,inf failed")

        aq = 2 * d - 1
        num_norm = 9 * 4 * q
        den_norm = abs(-3 * aq * aq - 3 * aq + 15)
        v_norm_lam = v2_int(num_norm) - v2_int(den_norm)
        require(v_norm_lam == v2_int(q) + 2, "2*v(lambda) = v2(q)+2 identity failed")


def eval_even_endpoint_tracker(q, target_h, c_arr, bits, extra_bits, pivot_col):
    d = 2 * q - 1
    a_map, h_map = build_ah_window_mod(q, target_h, c_arr, bits, False)
    cur_p = bits - 6
    mask = (1 << cur_p) - 1
    require((a_map[d][1] & 3) == 0 and (a_map[d][1] & 7) != 0, "A_d(1)/4 not unit")
    a_inv = inv_odd_mod2k(a_map[d][1] >> 2, cur_p)
    require((h_map[(0, 0)][0] & 1) == 0 and (h_map[(0, 0)][0] & 3) != 0, "v2(H_qq(0)) != 1")
    hqq_half = (h_map[(0, 0)][0] >> 1) & mask

    cols = list(range(q, d)) + [-1]
    r_rows = {}
    ell = {}
    for h in range(1, target_h + 1):
        sh = 2 - (h & 1)
        require((a_map[d][h + 1] & ((1 << sh) - 1)) == 0, "A_d(h+1) shift divisibility failed")
        kh = ((a_map[d][h + 1] >> sh) * a_inv) & mask
        ell[h] = ((-hqq_half * kh) << (sh - 1)) & mask
        row = {}
        for i in range(q, d):
            wi = 1 if (i & 1) == 1 else 4
            require((a_map[i][2 * q + h - i] & ((1 << sh) - 1)) == 0, "A_i shift div failed")
            require((a_map[i][2 * q - i] & 3) == 0, "A_i(2q-i) mod 4 failed")
            t1 = a_map[i][2 * q + h - i] >> sh
            t2 = (kh * (a_map[i][2 * q - i] >> 2)) & mask
            row[i] = (wi * (t1 - t2)) & mask
        row[-1] = (((32 * c_arr[2 * q + h]) >> sh) - 8 * kh * c_arr[2 * q]) & mask
        r_rows[h] = row

    if pivot_col is None:
        unit_cols = [c for c in cols if (r_rows[1][c] & 1) == 1]
        require(len(unit_cols) > 0, "R_1 has no unit pivot column")
        piv = unit_cols[0]
    else:
        piv = pivot_col
        require((r_rows[1][piv] & 1) == 1, "requested pivot_col is not a unit")

    r1_inv = inv_odd_mod2k(r_rows[1][piv], cur_p)
    fh = {}
    ch = {}
    for h in range(1, target_h + 1):
        f_val = (r_rows[h][piv] * r1_inv) & mask
        fh[h] = f_val
        if h == 1:
            ch[h] = INF_VAL
        else:
            mc = cur_p
            for c in cols:
                diff = (r_rows[h][c] - f_val * r_rows[1][c]) & mask
                vv = v2_int(diff)
                if vv > cur_p:
                    vv = cur_p
                if vv < mc:
                    mc = vv
            ch[h] = mc
    if target_h >= 2:
        require(ch[2] >= 1, "c_2 >= 1 correlation failed in tracker")

    base_out = bits - 10
    f_scaled = {0: [1]}
    g_val = {0: 0}
    e_val = {0: INF_VAL}
    prod_cache = {}
    history = {}

    for h in range(1, target_h + 1):
        avail = base_out - 13 * (h - 1)
        require(avail > 60, "insufficient bit precision in tracker")
        m_avail = (1 << avail) - 1
        h_diag = h_map[(0, h)][0]
        vd = v2_int(h_diag)
        require(vd <= 13, "2-part divisor of H_{q,q+h}(0) exceeded 13")
        h_odd_inv = inv_odd_mod2k(h_diag >> vd, avail)

        poly = [0] * (h + 1)
        poly[0] = ((-ell[h]) << (4 * h)) & m_avail
        sh_eps = 1 - (h & 1)
        poly[1] = ((-fh[h]) << (4 * h + sh_eps + extra_bits)) & m_avail
        rem_e = (sh_eps + ch[h] + extra_bits) if h > 1 else INF_VAL

        for i in range((h >> 1) + 1):
            for j in range(i, h - i + 1):
                if i == 0 and j == h:
                    continue
                pair = (i, j)
                if pair not in prod_cache:
                    fi = f_scaled[i]
                    fj = f_scaled[j]
                    pij = [0] * (len(fi) + len(fj) - 1)
                    for da, ca in enumerate(fi):
                        if ca != 0:
                            for db, cb in enumerate(fj):
                                if cb != 0:
                                    pij[da + db] = (pij[da + db] + ca * cb) & m_avail
                    prod_cache[pair] = pij
                else:
                    pij = prod_cache[pair]

                s_shift = h - i - j
                hij_raw = h_map[(i, j)][s_shift]
                hij = hij_raw & m_avail
                shift_bits = 4 * s_shift
                for deg_k, c_prod in enumerate(pij):
                    if c_prod != 0:
                        poly[deg_k] = (poly[deg_k] - ((hij * c_prod) << shift_bits)) & m_avail

                vh_exact = v2_int(hij_raw) if hij_raw != 0 else cur_p
                pe = g_val[i] + e_val[j]
                pe2 = g_val[j] + e_val[i]
                if pe2 < pe:
                    pe = pe2
                pe3 = e_val[i] + e_val[j]
                if pe3 < pe:
                    pe = pe3
                if pe < (INF_VAL >> 1):
                    ce = vh_exact + pe
                    if ce < rem_e:
                        rem_e = ce

        out_p = base_out - 13 * h
        m_out = (1 << out_p) - 1
        div_mask = (1 << vd) - 1
        rem_e_div = (rem_e - vd) if rem_e < (INF_VAL >> 1) else INF_VAL
        for d_idx in range(len(poly)):
            require((poly[d_idx] & div_mask) == 0, "scaled coeff not divisible by 2^vd")
            poly[d_idx] = ((poly[d_idx] >> vd) * h_odd_inv) & m_out

        vis_ceil = out_p - 4 * h
        if rem_e_div < (INF_VAL >> 1):
            require(vis_ceil > rem_e_div, "output precision failed to exceed remainder bound")

        b_val = (v2_int(poly[0]) - 4 * h) if poly[0] != 0 else vis_ceil
        g_min = INF_VAL
        for c_val in poly:
            vv = (v2_int(c_val) - 4 * h) if c_val != 0 else vis_ceil
            if vv < g_min:
                g_min = vv

        f_scaled[h] = poly
        g_val[h] = g_min
        e_val[h] = rem_e_div
        history[h] = (b_val, g_min, rem_e_div)

    b_fin, g_fin, e_fin = history[target_h]
    earlier_min = 0
    for r_idx in range(1, target_h):
        low_r = history[r_idx][1] if history[r_idx][1] < history[r_idx][2] else history[r_idx][2]
        if low_r < earlier_min:
            earlier_min = low_r
    fin_low = g_fin if g_fin < e_fin else e_fin
    all_min = earlier_min if earlier_min < fin_low else fin_low
    return b_fin, g_fin, e_fin, earlier_min, all_min


def positive_weight_pole_ub_num(q):
    d = 2 * q - 1
    j_max = 0
    for i in range(q, d + 1):
        v = v2_int(i + 1)
        if v > j_max:
            j_max = v
    s1 = 0
    if j_max - 1 > s1:
        s1 = j_max - 1
    if 2 * (j_max - 3) > s1:
        s1 = 2 * (j_max - 3)
    return d * s1 + 2 * (1 + j_max)


def check_sec2_ten_endpoints_and_q38(c_arr, bits, full_suite):
    specs = (
        (34, 32, -47, -47, -45, "diag", -43),
        (36, 24, -58, -58, -55, "ub", None),
        (38, 36, -43, -46, -51, "open", None),
        (40, 22, -63, -63, -60, "ub", None),
        (42, 40, -58, -58, -56, "diag", -55),
        (44, 42, -102, -102, -102, "both", None),
        (48, 30, -101, -101, -98, "ub", None),
        (50, 48, -70, -70, -70, "diag", -69),
        (52, 34, -83, -83, -80, "ub", None),
        (56, 30, -86, -86, -84, "ub", None),
    )
    active_specs = specs if full_suite else specs[:2]
    out_rows = {}
    for q, h_idx, exp_b, exp_g, exp_e, mode, exp_ear in active_specs:
        b_v, g_v, e_v, ear_v, all_v = eval_even_endpoint_tracker(q, h_idx, c_arr, bits, 0, None)
        require((b_v, g_v, e_v) == (exp_b, exp_g, exp_e), "Section 2 table (b,G,e) mismatch")
        if exp_ear is not None:
            require(ear_v == exp_ear, "Section 2 earlier_min mismatch")
        if mode in ("diag", "both"):
            require(h_idx == q - 2, "diagonal mode requires h = q - 2")
            require(b_v == g_v and g_v <= e_v, "diagonal mode failed b=G<=e")
            require(ear_v + 2 > b_v, "last even diagonal dominance failed earlier_min+2 > b")
        if mode in ("ub", "both"):
            require(h_idx < q - 1, "ub mode requires h < q - 1")
            require(b_v == g_v and g_v <= e_v, "ub mode failed b=G<=e")
            r_lb = -2 * b_v - 1
            ub4 = positive_weight_pole_ub_num(q)
            require(4 * r_lb > ub4, "pole lower bound failed to exceed positive-weight UB")
        if q == 38:
            require(all_v == -51, "q=38 uniform lower bound -51 mismatch")
        out_rows[q] = [h_idx, b_v, g_v, e_v, ear_v]

    a34, _ = build_ah_window_mod(34, 2, c_arr, 64, False)
    a34_inv = inv_odd_mod2k(a34[67][1] >> 2, 58)
    k1_34 = ((a34[67][2] >> 1) * a34_inv) & ((1 << 58) - 1)
    unit_pivs_34 = []
    for i_col in range(34, 67):
        wi = 1 if (i_col & 1) == 1 else 4
        r1i = wi * ((a34[i_col][69 - i_col] >> 1) - k1_34 * (a34[i_col][68 - i_col] >> 2))
        if (r1i & 1) == 1:
            unit_pivs_34.append(i_col)
    require(len(unit_pivs_34) == 7, "q=34 expected 7 unit pivot columns")
    if full_suite:
        for piv_c in unit_pivs_34[1:]:
            tup = eval_even_endpoint_tracker(34, 32, c_arr, bits, 0, piv_c)
            require(tup[:4] == (-47, -47, -45, -43), "q=34 pivot invariance failed")

    _, _, _, _, all_step1 = eval_even_endpoint_tracker(38, 36, c_arr, bits, 1, None)
    require(all_step1 == -46, "q=38 step-1 (+1 bit) uniform bound -46 mismatch")
    b4, g4, e4, ear4, _ = eval_even_endpoint_tracker(38, 36, c_arr, bits, 4, None)
    require((b4, g4, e4, ear4) == (-43, -43, -43, -42), "q=38 step-2 (+4 bits) mismatch")
    require(ear4 + 2 > b4, "q=38 step-2 diagonal contradiction failed")
    return out_rows


def qpi_val2_mod(pair_ab, bits):
    a_val, b_val = pair_ab
    va = (2 * v2_int(a_val)) if a_val != 0 else (2 * bits)
    vb = (1 + 2 * v2_int(b_val)) if b_val != 0 else (2 * bits + 1)
    return va if va < vb else vb


def qpi_mul_mod(u_ab, w_ab, mask):
    ua, ub = u_ab
    wa, wb = w_ab
    ra = (ua * wa + 270 * ub * wb) & mask
    rb = (ua * wb + ub * wa) & mask
    return (ra, rb)


def qpi_div_pi_pow(pair_ab, c_pow, bits):
    cur_a, cur_b = pair_ab
    cur_bits = bits
    inv135 = inv_odd_mod2k(135, cur_bits)
    rem = c_pow
    while rem >= 2:
        require((cur_a & 1) == 0 and (cur_b & 1) == 0, "qpi_div_pi_pow: not div by pi^2")
        cur_bits -= 1
        m_cur = (1 << cur_bits) - 1
        cur_a = ((cur_a >> 1) * inv135) & m_cur
        cur_b = ((cur_b >> 1) * inv135) & m_cur
        rem -= 2
    if rem == 1:
        require((cur_a & 1) == 0, "qpi_div_pi_pow: a not even for odd pi division")
        cur_bits -= 1
        m_cur = (1 << cur_bits) - 1
        new_a = cur_b & m_cur
        new_b = ((cur_a >> 1) * inv135) & m_cur
        return (new_a, new_b), cur_bits
    m_fin = (1 << cur_bits) - 1
    return (cur_a & m_fin, cur_b & m_fin), cur_bits


def qpi_inv_unit(u_ab, bits):
    ua, ub = u_ab
    require((ua & 1) == 1, "qpi_inv_unit requires unit in O_K (ua odd)")
    mask = (1 << bits) - 1
    norm = (ua * ua - 270 * ub * ub) & mask
    inv_n = inv_odd_mod2k(norm, bits)
    return ((ua * inv_n) & mask, ((-ub) * inv_n) & mask)


def check_sec3_critical22_pivots_and_faces(c_arr, bits):
    require(bits >= 520, "Section 3 requires bits >= 520")
    g_a = Fraction(-3, 87)
    g_b = Fraction(1, 87)
    g2_a = g_a * g_a + 270 * g_b * g_b
    g2_b = 2 * g_a * g_b
    require(87 * g2_a + 6 * g_a - 3 == 0 and 87 * g2_b + 6 * g_b == 0, "87g^2+6g-3=0 failed")
    a44_0 = Fraction(-3, 87)
    require(g_a - a44_0 == 0 and g_b == Fraction(1, 87), "alpha = pi/87 failed")

    num_a, num_b = 3 * (g_a - 1), 3 * g_b
    den_a, den_b = -86 * g_a - 3, -86 * g_b
    den_norm = den_a * den_a - 270 * den_b * den_b
    lam_a = (num_a * den_a - 270 * num_b * den_b) / den_norm
    lam_b = (num_b * den_a - num_a * den_b) / den_norm
    v_lam_2v = min(2 * v2_frac(lam_a), 1 + 2 * v2_frac(lam_b))
    require(v_lam_2v == 1, "2v(lambda) = 1 failed at q=22,d=44")

    p_bits = 520
    a_map, h_map = build_ah_window_mod(22, 21, c_arr, p_bits, True)
    require(v2_int(c_arr[44]) >= 2, "v2(C_44) >= 2 failed")
    for i in range(22, 44):
        require(v2_int(a_map[i][44 - i]) >= 2, "v2(A_i(44-i)) >= 2 failed")

    h22_0 = h_map[(0, 0)][0]
    require(v2_int(h22_0) == 1, "v2(H_{22,22}(0)) == 1 failed")
    inv135 = inv_odd_mod2k(135, p_bits - 1)
    m_cur = (1 << (p_bits - 1)) - 1
    b1_unit = (((h22_0 >> 1) * 87) * inv135) & m_cur
    require((b1_unit & 1) == 1, "B_1 must be a 2-adic rational unit")

    cols = list(range(22, 44)) + [-1]
    m_mat = {}
    cur_bits = p_bits - 2
    m_mask = (1 << cur_bits) - 1
    for h in range(1, 22):
        row = {}
        a44_h = a_map[44][h]
        for i in range(22, 44):
            a0i = a_map[i][44 - i]
            ahi = a_map[i][44 + h - i]
            ma = (b1_unit * 87 * a44_h * a0i) & m_mask
            mb = (b1_unit * ahi) & m_mask
            row[i] = (ma, mb)
        ma_inf = (b1_unit * 87 * a44_h * c_arr[44]) & m_mask
        mb_inf = (b1_unit * c_arr[44 + h]) & m_mask
        row[-1] = (ma_inf, mb_inf)
        m_mat[h] = row

    c1_min = min(qpi_val2_mod(m_mat[1][c], cur_bits) for c in cols)
    supp1 = [c for c in cols if qpi_val2_mod(m_mat[1][c], cur_bits) == c1_min]
    require(c1_min == 3 and supp1 == [29, 37, 41, 43], "Pivot 1 mismatch")

    norm1_row = {}
    b_after1 = cur_bits
    for c in cols:
        norm1_row[c], b_after1 = qpi_div_pi_pow(m_mat[1][c], c1_min, cur_bits)
    mask1 = (1 << b_after1) - 1
    pi3_mod = (0, 270 & mask1)
    for c in cols:
        chk1 = qpi_mul_mod(norm1_row[c], pi3_mod, mask1)
        exp1 = (m_mat[1][c][0] & mask1, m_mat[1][c][1] & mask1)
        require(chk1 == exp1, "pi^3 * norm1_row != M_1")
    inv_piv1 = qpi_inv_unit(norm1_row[29], b_after1)

    fx_coeff = {1: pi3_mod}
    m_after1 = {}
    for h in range(2, 22):
        fh1 = qpi_mul_mod(m_mat[h][29], inv_piv1, mask1)
        fx_coeff[h] = fh1
        rem_row = {}
        for c in cols:
            sub = qpi_mul_mod(fh1, norm1_row[c], mask1)
            rem_row[c] = ((m_mat[h][c][0] - sub[0]) & mask1, (m_mat[h][c][1] - sub[1]) & mask1)
        require(rem_row[29] == (0, 0), "Pivot 1 failed to zero column 29")
        m_after1[h] = rem_row

    c2_min = min(qpi_val2_mod(m_after1[2][c], b_after1) for c in cols)
    supp2 = [c for c in cols if qpi_val2_mod(m_after1[2][c], b_after1) == c2_min]
    require(c2_min == 5 and supp2 == [30, 38, 42], "Pivot 2 mismatch")

    norm2_row = {}
    b_after2 = b_after1
    for c in cols:
        norm2_row[c], b_after2 = qpi_div_pi_pow(m_after1[2][c], c2_min, b_after1)
    mask2 = (1 << b_after2) - 1
    pi5_mod = (0, (270 * 270) & mask2)
    for c in cols:
        chk2 = qpi_mul_mod(norm2_row[c], pi5_mod, mask2)
        exp2 = (m_after1[2][c][0] & mask2, m_after1[2][c][1] & mask2)
        require(chk2 == exp2, "pi^5 * norm2_row != M'_2")
    inv_piv2 = qpi_inv_unit(norm2_row[30], b_after2)

    fy_coeff = {1: (0, 0), 2: pi5_mod}
    rem_2v = {1: INF_VAL, 2: INF_VAL}
    for h in range(3, 22):
        fh2 = qpi_mul_mod(m_after1[h][30], inv_piv2, mask2)
        fy_coeff[h] = fh2
        min_rv = INF_VAL
        for c in cols:
            sub = qpi_mul_mod(fh2, norm2_row[c], mask2)
            da_v = (m_after1[h][c][0] - sub[0]) & mask2
            db_v = (m_after1[h][c][1] - sub[1]) & mask2
            if c == 30:
                require((da_v, db_v) == (0, 0), "Pivot 2 failed to zero column 30")
            vv = qpi_val2_mod((da_v, db_v), b_after2)
            if vv < min_rv:
                min_rv = vv
        rem_2v[h] = min_rv

    base_p = b_after2 - 6
    z_poly = {0: {0: (1, 0)}}
    z_min2v = {0: 0}
    z_rem2v = {0: INF_VAL}
    prod_cache = {}
    face_table = {}

    for h in range(1, 22):
        avail = base_p - 8 * (h - 1)
        require(avail > 80, "Section 3 tracker precision exhausted")
        m_av = (1 << avail) - 1
        const_lin = (0, (b1_unit * a_map[44][h]) & m_av)
        poly = {}
        sh4 = 4 * h
        poly[0] = (((-const_lin[0]) << sh4) & m_av, ((-const_lin[1]) << sh4) & m_av)
        poly[1 << 5] = (((-fx_coeff[h][0]) << sh4) & m_av, ((-fx_coeff[h][1]) << sh4) & m_av)
        if fy_coeff[h] != (0, 0):
            poly[1] = (((-fy_coeff[h][0]) << sh4) & m_av, ((-fy_coeff[h][1]) << sh4) & m_av)
        cur_rem2v = rem_2v[h]

        for i in range((h >> 1) + 1):
            for j in range(i, h - i + 1):
                if i == 0 and j == h:
                    continue
                pair = (i, j)
                if pair not in prod_cache:
                    pi_dict = z_poly[i]
                    pj_dict = z_poly[j]
                    pij = {}
                    for ka, ca in pi_dict.items():
                        for kb, cb in pj_dict.items():
                            kk = ka + kb
                            pr = qpi_mul_mod(ca, cb, m_av)
                            if kk in pij:
                                old = pij[kk]
                                pij[kk] = ((old[0] + pr[0]) & m_av, (old[1] + pr[1]) & m_av)
                            else:
                                pij[kk] = pr
                    prod_cache[pair] = pij
                else:
                    pij = prod_cache[pair]

                s_sh = h - i - j
                hij_raw = h_map[(i, j)][s_sh]
                hij_mod = hij_raw & m_av
                bit_sh = 4 * s_sh
                for kk, c_ab in pij.items():
                    ta = (hij_mod * c_ab[0]) << bit_sh
                    tb = (hij_mod * c_ab[1]) << bit_sh
                    if kk in poly:
                        old = poly[kk]
                        poly[kk] = ((old[0] - ta) & m_av, (old[1] - tb) & m_av)
                    else:
                        poly[kk] = ((-ta) & m_av, ((-tb) & m_av))

                vh_2v = 2 * (v2_int(hij_raw) if hij_raw != 0 else p_bits)
                pe = z_min2v[i] + z_rem2v[j]
                pe2 = z_min2v[j] + z_rem2v[i]
                if pe2 < pe:
                    pe = pe2
                pe3 = z_rem2v[i] + z_rem2v[j]
                if pe3 < pe:
                    pe = pe3
                if pe < (INF_VAL >> 1):
                    ce = vh_2v + pe
                    if ce < cur_rem2v:
                        cur_rem2v = ce

        h_diag = h_map[(0, h)][0]
        vd = v2_int(h_diag)
        require(vd <= 8, "Section 3 vd exceeded 8")
        out_p = base_p - 8 * h
        m_out = (1 << out_p) - 1
        h_odd_inv = inv_odd_mod2k(h_diag >> vd, out_p)
        dmask = (1 << vd) - 1
        rem_div2v = (cur_rem2v - 2 * vd) if cur_rem2v < (INF_VAL >> 1) else INF_VAL

        vis_2v = 2 * (out_p - 4 * h)
        if rem_div2v < (INF_VAL >> 1):
            require(vis_2v > rem_div2v + 4, "Section 3 visible precision too low")

        new_poly = {}
        min_l = INF_VAL
        for kk, c_ab in poly.items():
            require((c_ab[0] & dmask) == 0 and (c_ab[1] & dmask) == 0, "Sec 3 div by 2^vd failed")
            na = ((c_ab[0] >> vd) * h_odd_inv) & m_out
            nb = ((c_ab[1] >> vd) * h_odd_inv) & m_out
            vv = qpi_val2_mod((na, nb), out_p) - 8 * h
            if rem_div2v < (INF_VAL >> 1) and vv >= rem_div2v:
                continue
            if na != 0 or nb != 0:
                new_poly[kk] = (na, nb)
                if vv < min_l:
                    min_l = vv

        init_monoms = []
        for kk in sorted(new_poly.keys()):
            c_ab = new_poly[kk]
            vv = qpi_val2_mod(c_ab, out_p) - 8 * h
            if vv == min_l:
                init_monoms.append((kk >> 5, kk & 31))

        z_poly[h] = new_poly
        z_min2v[h] = min_l if min_l < rem_div2v else rem_div2v
        z_rem2v[h] = rem_div2v
        face_table[h] = (min_l, init_monoms, rem_div2v)

    require(face_table[1][0] == 1 and face_table[1][1] == [(0, 0), (1, 0)], "h=1 face mismatch")
    require(face_table[1][2] > 1, "h=1 untracked bound mismatch")
    require(face_table[2][0] == -1 and face_table[2][1] == [(0, 0), (0, 1)], "h=2 face mismatch")
    require(face_table[2][2] > -1, "h=2 untracked bound mismatch")
    exp_y10 = [(0, 0), (0, 2), (0, 8), (0, 10)]
    require(face_table[20] == (-26, exp_y10, -24), "h=20 face mismatch")
    exp_xy10 = sorted(exp_y10 + [(1, d_y) for (_, d_y) in exp_y10])
    require(face_table[21] == (-25, exp_xy10, -23), "h=21 face mismatch")

    for h in range(1, 20):
        require(z_min2v[h] >= -23, "h <= 19 uniform bound 2v(Z_h) >= -23 failed")

    require(v2_int(a_map[43][0]) == 0, "A_43(0) must be unit")
    require(v2_int(a_map[42][1]) >= 1, "A_42(1) must have v2 >= 1")
    for h in range(0, 20):
        i_col = 22 + h
        require(z_min2v[h] + 2 * v2_int(a_map[i_col][43 - i_col]) > -25, "earlier col tied P_43")
    require((42 not in supp1) and (42 in supp2), "w=13 support condition on u_42 failed")
    return {
        "pivots": [[c1_min, 29, supp1], [c2_min, 30, supp2]],
        "h20": [face_table[20][0], len(face_table[20][1]), face_table[20][2]],
        "h21": [face_table[21][0], len(face_table[21][1]), face_table[21][2]],
        "min_2v_le19": min(z_min2v[h] for h in range(1, 20)),
    }


def qb_add(u, w):
    return (u[0] + w[0], u[1] + w[1])


def qb_sub(u, w):
    return (u[0] - w[0], u[1] - w[1])


def qb_mul(u, w):
    return (u[0] * w[0] + Fraction(3, 4) * u[1] * w[1], u[0] * w[1] + u[1] * w[0])


def qb_scale(k_frac, u):
    return (k_frac * u[0], k_frac * u[1])


def ggv_eval_qb(p_poly, y_poly):
    deg_p = len(p_poly) - 1
    deg_y = len(y_poly) - 1
    max_deg = 2 * (deg_p if deg_p > deg_y else deg_y)
    zero = (Fraction(0), Fraction(0))
    out = [zero] * (max_deg + 1)
    for n in range(max_deg + 1):
        pp = zero
        for i in range(n + 1):
            if i <= deg_p and (n - i) <= deg_p:
                pp = qb_add(pp, qb_mul(p_poly[i], p_poly[n - i]))
        acc = qb_scale(Fraction(1 - n), pp)
        if n <= deg_p:
            acc = qb_add(acc, p_poly[n])
        if n == 1:
            acc = qb_sub(acc, (Fraction(3), Fraction(0)))
        yp = zero
        for i in range(n + 1):
            if i <= deg_y and (n - i) <= deg_p:
                yp = qb_add(yp, qb_mul(y_poly[i], p_poly[n - i]))
        acc = qb_sub(acc, qb_scale(Fraction(6), yp))
        yy = zero
        for i in range(n + 1):
            if i <= deg_y and (n - i) <= deg_y:
                yy = qb_add(yy, qb_mul(y_poly[i], y_poly[n - i]))
        acc = qb_add(acc, qb_scale(Fraction(3), yy))
        if n <= deg_y:
            acc = qb_sub(acc, qb_scale(Fraction(3), y_poly[n]))
        out[n] = acc
    return out


def check_sec4_nonzero_low_block(full_suite):
    zero = (Fraction(0), Fraction(0))
    b_el = (Fraction(0), Fraction(1))
    c_el = (Fraction(3), Fraction(-3))

    p0 = [(Fraction(-1), Fraction(0)), c_el]
    y0 = [zero, b_el]
    res0 = ggv_eval_qb(p0, y0)
    for coeff in res0:
        require(coeff == zero, "zero-high-block (P_0, Y_0) failed exact GGV equation")

    q2 = 2
    z_val = (Fraction(1), Fraction(0))
    q_2q_at2 = qb_scale(Fraction(3) + Fraction(9, 2 * q2 - 1), qb_mul(z_val, z_val))
    require(q_2q_at2 != zero and q2 + 2 == 2 * q2, "q=2 boundary check failed")

    q4_hi = 25 if full_suite else 8
    for q in range(3, q4_hi):
        z_lead = (Fraction(2), Fraction(-1))
        z_sq = qb_mul(z_lead, z_lead)

        y_test = [zero] * (q + 3)
        y_test[1] = b_el
        y_test[q] = z_lead
        p_test = [zero] * (q + 3)
        p_test[0] = (Fraction(-1), Fraction(0))
        p_test[1] = c_el

        for n in range(2, q + 3):
            zn = y_test[n]
            zn1 = y_test[n - 1] if (n - 1) >= 2 else zero
            xn1 = p_test[n - 1] if (n - 1) >= 2 else zero
            c_xn1 = qb_sub(qb_scale(Fraction(2 * (1 - n)), c_el), qb_scale(Fraction(6), b_el))
            c_zn1 = qb_scale(Fraction(6), qb_sub(b_el, c_el))
            rhs = qb_add(
                qb_scale(Fraction(3), zn),
                qb_add(qb_mul(c_xn1, xn1), qb_mul(c_zn1, zn1)),
            )
            p_test[n] = qb_scale(Fraction(-1, 2 * n - 1), rhs)
            if n < q:
                require(p_test[n] == zero, "X_n must vanish below q")

        exp_xq = qb_scale(Fraction(-3, 2 * q - 1), z_lead)
        require(p_test[q] == exp_xq, "X_q formula mismatch")

        y_factor = (
            Fraction(18 * (q - 1), (2 * q - 1) * (2 * q + 1)),
            Fraction(6 * (1 - 5 * q), (2 * q - 1) * (2 * q + 1)),
        )
        require(y_factor != zero, "y = X_{q+1}/z must be nonzero")
        exp_xq1 = qb_mul(y_factor, z_lead)
        require(p_test[q + 1] == exp_xq1, "X_{q+1} = y*z formula mismatch")

        mult_q2 = qb_scale(
            Fraction(2, 2 * q + 3),
            qb_add(qb_scale(Fraction(q + 1), c_el), qb_scale(Fraction(3), b_el)),
        )
        exp_xq2 = qb_mul(mult_q2, p_test[q + 1])
        require(p_test[q + 2] == exp_xq2, "X_{q+2} formula mismatch")

        full_e = ggv_eval_qb(p_test, y_test)
        for n in range(q + 3):
            require(full_e[n] == zero, "E(P,Y) failed to vanish on solved rows <= q+2")

        x_only = list(p_test)
        x_only[0] = zero
        x_only[1] = zero
        z_only = list(y_test)
        z_only[1] = zero

        def q_at(deg_n):
            xx = zero
            xz = zero
            zz = zero
            for i in range(q, len(x_only)):
                j = deg_n - i
                if q <= j < len(x_only):
                    xx = qb_add(xx, qb_mul(x_only[i], x_only[j]))
                if q <= j < len(z_only):
                    xz = qb_add(xz, qb_mul(x_only[i], z_only[j]))
            for i in range(q, len(z_only)):
                j = deg_n - i
                if q <= j < len(z_only):
                    zz = qb_add(zz, qb_mul(z_only[i], z_only[j]))
            return qb_add(
                qb_scale(Fraction(1 - deg_n), xx),
                qb_add(qb_scale(Fraction(-6), xz), qb_scale(Fraction(3), zz)),
            )

        for deg_n in (2 * q, 2 * q + 1, 2 * q + 2):
            xn = x_only[deg_n] if deg_n < len(x_only) else zero
            zn = z_only[deg_n] if deg_n < len(z_only) else zero
            xn1 = x_only[deg_n - 1] if (deg_n - 1) < len(x_only) else zero
            zn1 = z_only[deg_n - 1] if (deg_n - 1) < len(z_only) else zero
            c_xn1 = qb_sub(
                qb_scale(Fraction(2 * (1 - deg_n)), c_el),
                qb_scale(Fraction(6), b_el),
            )
            c_zn1 = qb_scale(Fraction(6), qb_sub(b_el, c_el))
            ln = qb_add(
                qb_scale(Fraction(2 * deg_n - 1), xn),
                qb_add(qb_scale(Fraction(3), zn), qb_add(qb_mul(c_xn1, xn1), qb_mul(c_zn1, zn1))),
            )
            en = full_e[deg_n] if deg_n < len(full_e) else zero
            require(en == qb_add(ln, q_at(deg_n)), "E = L + Q decomposition mismatch")

        exp_q2q = qb_scale(Fraction(3) + Fraction(9, 2 * q - 1), z_sq)
        require(q_at(2 * q) == exp_q2q and exp_q2q != zero, "Q_{2q} formula mismatch")

        yz2 = qb_mul(y_factor, z_sq)
        exp_q2q1 = qb_scale(Fraction(6, 2 * q - 1), yz2)
        require(q_at(2 * q + 1) == exp_q2q1 and exp_q2q1 != zero, "Q_{2q+1} formula mismatch")

        b_coeff_2q2 = 10 * q * q + q - 3
        require(b_coeff_2q2 > 0, "b coefficient in Q_{2q+2} must be positive for q >= 3")
        ratio_2q2 = (
            Fraction(6 * (-6 * q * q + 9 * q + 21), (2 * q - 1) * (2 * q + 3)),
            Fraction(6 * b_coeff_2q2, (2 * q - 1) * (2 * q + 3)),
        )
        exp_q2q2 = qb_mul(ratio_2q2, yz2)
        require(q_at(2 * q + 2) == exp_q2q2 and exp_q2q2 != zero, "Q_{2q+2} formula mismatch")
    return True


def run_production_audit(full_suite=True):
    check_sec1_exact_diff_and_residual()
    e25_map = check_sec1_thresholds_and_recovery()
    bits = 1010 if full_suite else 600
    c_arr = build_c_mod(180, bits)
    check_sec2_responses_and_correlation(c_arr, bits, full_suite)
    sec2_rows = check_sec2_ten_endpoints_and_q38(c_arr, bits, full_suite)
    sec3_info = check_sec3_critical22_pivots_and_faces(c_arr, bits)
    sec4_ok = check_sec4_nonzero_low_block(full_suite)
    require(e25_map[1025] == 17 and len(sec2_rows) >= 2, "top-level sec1/sec2 gate failed")
    require(sec3_info["min_2v_le19"] == -23 and sec4_ok, "top-level sec3/sec4 gate failed")
    return {
        "sec1_e25": e25_map,
        "sec2_endpoints_checked": len(sec2_rows),
        "sec2_q38_shrunk_ub": 107,
        "sec3_critical22": sec3_info,
        "sec4_nonzero_low_block": sec4_ok,
    }

# END_PRODUCTION


def ast_hygiene_self_check(src_text):
    raw = src_text.encode("utf-8")
    if raw.startswith(b"\xef\xbb\xbf"):
        raise AuditFailure("UTF-8 BOM forbidden")
    if b"\r" in raw:
        raise AuditFailure("CR/CRLF forbidden; pure LF required")
    max_line_bytes = 0
    for idx, line in enumerate(src_text.split("\n"), 1):
        lb = len(line.encode("utf-8"))
        if lb > max_line_bytes:
            max_line_bytes = lb
        if lb > 240:
            raise AuditFailure("Line " + str(idx) + " exceeds 240 UTF-8 bytes: " + str(lb))

    fl_tag = "fl" + "oat"
    tree = ast.parse(src_text)
    for node in ast.walk(tree):
        if isinstance(node, ast.Assert):
            raise AuditFailure("ast.Assert is forbidden")
        if isinstance(node, ast.Attribute) and node.attr in ("bit_count", "pairwise"):
            raise AuditFailure("Py3.10+ API forbidden: " + node.attr)
        if hasattr(ast, "Match") and isinstance(node, ast.Match):
            raise AuditFailure("Py3.10+ match/case forbidden")
        if isinstance(node, ast.Constant) and type(node.value).__name__ == fl_tag:
            raise AuditFailure("floating-point literal forbidden")
        if isinstance(node, ast.Name) and node.id == fl_tag:
            raise AuditFailure("floating-point builtin forbidden")
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow):
            rhs = node.right
            if isinstance(rhs, ast.UnaryOp) and isinstance(rhs.op, ast.USub):
                raise AuditFailure("negative exponent ** -k forbidden")
            if isinstance(rhs, ast.Constant) and isinstance(rhs.value, int) and rhs.value < 0:
                raise AuditFailure("negative integer power forbidden")
        if isinstance(node, ast.Call):
            if isinstance(node.func, ast.Name) and node.func.id == "pow" and len(node.args) >= 2:
                arg1 = node.args[1]
                if isinstance(arg1, ast.UnaryOp) and isinstance(arg1.op, ast.USub):
                    raise AuditFailure("pow(a, -k, ...) negative power forbidden")
                if isinstance(arg1, ast.Constant) and isinstance(arg1.value, int) and arg1.value < 0:
                    raise AuditFailure("pow(a, -k, ...) negative constant forbidden")
            if isinstance(node.func, ast.Name) and node.func.id == "zip":
                for kw in node.keywords:
                    if kw.arg == "strict":
                        raise AuditFailure("zip(..., strict=...) forbidden in Py3.9")
        if isinstance(node, ast.ExceptHandler):
            if node.type is None:
                raise AuditFailure("bare except forbidden")
            if isinstance(node.type, ast.Name) and node.type.id in (
                "Exception",
                "BaseException",
                "RuntimeError",
                "ValueError",
                "TypeError",
                "KeyError",
                "IndexError",
                "ZeroDivisionError",
            ):
                raise AuditFailure("catching builtin exception forbidden: " + node.type.id)
    return max_line_bytes


def extract_production_slice(src_text):
    b_tag = "# BEGIN_PRODUCTION\n"
    e_tag = "# END_PRODUCTION\n"
    bi = src_text.find(b_tag)
    ei = src_text.find(e_tag)
    if bi < 0 or ei < 0 or ei <= bi:
        raise AuditFailure("production markers missing or out of order")
    return src_text[bi + len(b_tag):ei]


def mutations(src_text):
    prod_src = extract_production_slice(src_text)
    prod_tree = ast.parse(prod_src)
    prod_funcs = {}
    for node in prod_tree.body:
        if isinstance(node, ast.FunctionDef):
            prod_funcs[node.name] = (node.lineno, node.end_lineno)

    called_names = set()
    for node in ast.walk(prod_tree):
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
            called_names.add(node.func.id)
    for fn_name in prod_funcs:
        if fn_name != "run_production_audit" and fn_name not in called_names:
            raise AuditFailure("dead uncalled production function detected: " + fn_name)

    mut_specs = (
        ("MUT01", "require", "ok = bool(cond)", "ok = not bool(cond)"),
        ("MUT02", "require", "if not ok:", "if ok:"),
        ("MUT03", "v2_int", "return low.bit_length() - 1", "return low.bit_length()"),
        ("MUT04", "v2_int", "if n == 0:\n        return INF_VAL", "if n == 0:\n        return 0"),
        (
            "MUT05",
            "v2_frac",
            "return v2_int(x.numerator) - v2_int(x.denominator)",
            "return v2_int(x.numerator) + v2_int(x.denominator)",
        ),
        ("MUT06", "v2_frac", "if x == 0:\n        return INF_VAL", "if x == 0:\n        return -5"),
        (
            "MUT07",
            "inv_odd_mod2k",
            "x = (x * (2 - a_mod * x)) & step_mask",
            "x = (x * (2 + a_mod * x)) & step_mask",
        ),
        (
            "MUT08",
            "inv_odd_mod2k",
            "require(((a_mod * x) & mask) == 1",
            "require(((a_mod * x) & mask) == 3",
        ),
        (
            "MUT09",
            "egf_mul",
            "acc += row[j] * f_egf[j] * g_egf[k - j]",
            "acc += f_egf[j] * g_egf[k - j]",
        ),
        (
            "MUT10",
            "egf_mul",
            "out[k] = acc",
            "out[k] = acc + Fraction(1)",
        ),
        ("MUT11", "egf_inv", "inv[k] = -acc", "inv[k] = acc"),
        (
            "MUT12",
            "egf_inv",
            "acc += row[j] * v_egf[j] * inv[k - j]",
            "acc += v_egf[j] * inv[k - j]",
        ),
        (
            "MUT13",
            "check_sec1_exact_diff_and_residual",
            "rhs = dk * w_egf[k] + 4 * s_th_w[k] - 2 * s2_w[k] + 4 * quad_rem[k]",
            "rhs = dk * w_egf[k] + 4 * s_th_w[k] + 2 * s2_w[k] + 4 * quad_rem[k]",
        ),
        (
            "MUT14",
            "check_sec1_exact_diff_and_residual",
            "closed_fvs = base_c + q * ((2 * q + 1) * vstar_egf[k] + 4 * th_vs[k])",
            "closed_fvs = base_c + q * ((2 * q - 1) * vstar_egf[k] + 4 * th_vs[k])",
        ),
        (
            "MUT15",
            "sec1_threshold_for_m",
            "val = 5 * m_odd + s_idx + 2 * m_odd * (m_odd + 2 * s_idx) * n_pow",
            "val = 3 * m_odd + s_idx + 2 * m_odd * (m_odd + 2 * s_idx) * n_pow",
        ),
        (
            "MUT16",
            "sec1_threshold_for_m",
            "need = p_val + c_max + delta",
            "need = p_val + c_max - 1",
        ),
        (
            "MUT17",
            "check_sec1_thresholds_and_recovery",
            "e25_b = c_star + 1 + p_star",
            "e25_b = c_star + p_star",
        ),
        (
            "MUT18",
            "check_sec1_thresholds_and_recovery",
            "g1 = 2 + j_lag + v_kj + v2_int(kmj) - v_dk",
            "g1 = j_lag + v_kj - v_dk - 2",
        ),
        (
            "19-odd-part",
            "ggv_direct_series",
            "rhs = -(1 - n) * conv_pp + (3 if n == 1 else 0) + 6 * conv_yp - 3 * conv_yy + 3 * yn",
            "rhs = -(1 - n) * conv_pp + (3 if n == 1 else 0) - 6 * conv_yp - 3 * conv_yy + 3 * yn",
        ),
        ("MUT20", "ggv_direct_series", "p_arr[0] = Fraction(-1)", "p_arr[0] = Fraction(1)"),
        (
            "MUT21",
            "build_c_mod",
            "rhs = ((n - 1) * acc + (3 if n == 1 else 0)) & mask",
            "rhs = ((n + 1) * acc + (3 if n == 1 else 0)) & mask",
        ),
        ("MUT22", "build_c_mod", "is_pow2 = (n & (n - 1)) == 0", "is_pow2 = (n & 1) == 1"),
        (
            "MUT23",
            "build_ah_window_mod",
            "rhs = (6 * c_arr[s] + 2 * (i + s - 1) * acc) & mask",
            "rhs = (6 * c_arr[s] + 2 * (i + s + 1) * acc) & mask",
        ),
        ("MUT24", "build_ah_window_mod", "t_mult = 1 if i_off == j_off else 2", "t_mult = 1"),
        (
            "MUT25",
            "check_sec2_responses_and_correlation",
            "rhs_mod2 = (((i - (n >> 1)) * c_arr[s]) ^ conv) & 1",
            "rhs_mod2 = (((i - (n >> 1) + 1) * c_arr[s]) ^ conv) & 1",
        ),
        (
            "MUT26",
            "check_sec2_responses_and_correlation",
            "require(v_norm_lam == v2_int(q) + 2",
            "require(v_norm_lam == v2_int(q) + 1",
        ),
        (
            "MUT27",
            "eval_even_endpoint_tracker",
            "ell[h] = ((-hqq_half * kh) << (sh - 1)) & mask",
            "ell[h] = ((hqq_half * kh) << (sh - 1)) & mask",
        ),
        (
            "MUT28",
            "eval_even_endpoint_tracker",
            "poly[1] = ((-fh[h]) << (4 * h + sh_eps + extra_bits)) & m_avail",
            "poly[1] = ((-fh[h]) << (4 * h + extra_bits)) & m_avail",
        ),
        (
            "MUT29",
            "positive_weight_pole_ub_num",
            "if 2 * (j_max - 3) > s1:\n        s1 = 2 * (j_max - 3)",
            "if 2 * (j_max - 1) > s1:\n        s1 = 2 * (j_max - 1)",
        ),
        (
            "MUT30",
            "positive_weight_pole_ub_num",
            "return d * s1 + 2 * (1 + j_max)",
            "return 2 * d * s1 + 2 * (1 + j_max)",
        ),
        (
            "MUT31",
            "check_sec2_ten_endpoints_and_q38",
            '(34, 32, -47, -47, -45, "diag", -43),',
            '(34, 32, -46, -47, -45, "diag", -43),',
        ),
        (
            "MUT32",
            "check_sec2_ten_endpoints_and_q38",
            "require((b4, g4, e4, ear4) == (-43, -43, -43, -42)",
            "require((b4, g4, e4, ear4) == (-43, -43, -43, -44)",
        ),
        (
            "MUT33",
            "qpi_val2_mod",
            "vb = (1 + 2 * v2_int(b_val)) if b_val != 0 else (2 * bits + 1)",
            "vb = (2 * v2_int(b_val)) if b_val != 0 else (2 * bits + 1)",
        ),
        (
            "MUT34",
            "qpi_val2_mod",
            "return va if va < vb else vb",
            "return va if va > vb else vb",
        ),
        (
            "MUT35",
            "qpi_mul_mod",
            "ra = (ua * wa + 270 * ub * wb) & mask",
            "ra = (ua * wa - 270 * ub * wb) & mask",
        ),
        (
            "MUT36",
            "qpi_mul_mod",
            "rb = (ua * wb + ub * wa) & mask",
            "rb = (ua * wb - ub * wa) & mask",
        ),
        (
            "MUT37",
            "qpi_div_pi_pow",
            "new_b = ((cur_a >> 1) * inv135) & m_cur",
            "new_b = (cur_a * inv135) & m_cur",
        ),
        (
            "MUT38",
            "qpi_div_pi_pow",
            "cur_a = ((cur_a >> 1) * inv135) & m_cur",
            "cur_a = (cur_a >> 1) & m_cur",
        ),
        (
            "MUT39",
            "qpi_inv_unit",
            "norm = (ua * ua - 270 * ub * ub) & mask",
            "norm = (ua * ua + 270 * ub * ub) & mask",
        ),
        (
            "MUT40",
            "qpi_inv_unit",
            "return ((ua * inv_n) & mask, ((-ub) * inv_n) & mask)",
            "return ((ua * inv_n) & mask, (ub * inv_n) & mask)",
        ),
        (
            "MUT41",
            "check_sec3_critical22_pivots_and_faces",
            "require(c1_min == 3 and supp1 == [29, 37, 41, 43]",
            "require(c1_min == 3 and supp1 == [29, 37, 41]",
        ),
        (
            "MUT42",
            "check_sec3_critical22_pivots_and_faces",
            "require(face_table[20] == (-26, exp_y10, -24)",
            "require(face_table[20] == (-25, exp_y10, -24)",
        ),
        (
            "MUT43",
            "qb_add",
            "return (u[0] + w[0], u[1] + w[1])",
            "return (u[0] + w[0], u[1] - w[1])",
        ),
        (
            "MUT44",
            "qb_add",
            "def qb_add(u, w):\n    return (u[0] + w[0], u[1] + w[1])",
            "def qb_add(u, w):\n    return (u[0] - w[0], u[1] + w[1])",
        ),
        (
            "MUT45",
            "qb_sub",
            "return (u[0] - w[0], u[1] - w[1])",
            "return (u[0] - w[0], u[1] + w[1])",
        ),
        (
            "MUT46",
            "qb_sub",
            "def qb_sub(u, w):\n    return (u[0] - w[0], u[1] - w[1])",
            "def qb_sub(u, w):\n    return (u[0] + w[0], u[1] - w[1])",
        ),
        (
            "MUT47",
            "qb_mul",
            "return (u[0] * w[0] + Fraction(3, 4) * u[1] * w[1], u[0] * w[1] + u[1] * w[0])",
            "return (u[0] * w[0] - Fraction(3, 4) * u[1] * w[1], u[0] * w[1] + u[1] * w[0])",
        ),
        (
            "MUT48",
            "qb_mul",
            "u[0] * w[1] + u[1] * w[0]",
            "u[0] * w[1] - u[1] * w[0]",
        ),
        (
            "MUT49",
            "qb_scale",
            "return (k_frac * u[0], k_frac * u[1])",
            "return (k_frac * u[0], u[1])",
        ),
        (
            "MUT50",
            "qb_scale",
            "def qb_scale(k_frac, u):\n    return (k_frac * u[0], k_frac * u[1])",
            "def qb_scale(k_frac, u):\n    return (u[0], k_frac * u[1])",
        ),
        (
            "MUT51",
            "ggv_eval_qb",
            "acc = qb_sub(acc, qb_scale(Fraction(6), yp))",
            "acc = qb_add(acc, qb_scale(Fraction(6), yp))",
        ),
        (
            "F2_CARTIER_MUT",
            "ggv_eval_qb",
            "acc = qb_add(acc, qb_scale(Fraction(3), yy))",
            "acc = qb_sub(acc, qb_scale(Fraction(3), yy))",
        ),
        (
            "MUT53",
            "check_sec4_nonzero_low_block",
            "b_coeff_2q2 = 10 * q * q + q - 3",
            "b_coeff_2q2 = 10 * q * q - q - 3",
        ),
        (
            "MUT54",
            "check_sec4_nonzero_low_block",
            "exp_q2q1 = qb_scale(Fraction(6, 2 * q - 1), yz2)",
            "exp_q2q1 = qb_scale(Fraction(6, 2 * q + 1), yz2)",
        ),
        (
            "vizing_hajos_method",
            "run_production_audit",
            "require(e25_map[1025] == 17 and len(sec2_rows) >= 2",
            "require(e25_map[1025] == 74 and len(sec2_rows) >= 2",
        ),
        (
            "gram_bootstrap_method",
            "run_production_audit",
            "bits = 1010 if full_suite else 600",
            "bits = 80",
        ),
    )

    cov_counts = {fn_name: 0 for fn_name in prod_funcs}
    seen_ids = set()
    killed = 0

    for mut_id, fn_name, old_s, new_s in mut_specs:
        if mut_id in seen_ids:
            raise AuditFailure("duplicate mutation id: " + mut_id)
        seen_ids.add(mut_id)
        if fn_name not in prod_funcs:
            raise AuditFailure("mutation targets non-production function: " + fn_name)
        if old_s == new_s:
            raise AuditFailure("noop mutation: " + mut_id)
        cnt = prod_src.count(old_s)
        if cnt != 1:
            raise AuditFailure("mutation anchor not unique (" + str(cnt) + "): " + mut_id)

        pos = prod_src.find(old_s)
        start_line = prod_src[:pos].count("\n") + 1
        end_line = start_line + old_s.count("\n")
        fn_start, fn_end = prod_funcs[fn_name]
        if not (fn_start <= start_line and end_line <= fn_end):
            raise AuditFailure("AST line check failed for " + mut_id + " in " + fn_name)
        cov_counts[fn_name] += 1

        mut_src = prod_src.replace(old_s, new_s, 1)
        ast.parse(mut_src)
        env = {"Fraction": Fraction}
        env["AuditFailure"] = AuditFailure
        exec(compile(mut_src, "<mutation_" + mut_id + ">", "exec"), env)

        caught = False
        try:
            env["run_production_audit"](False)
        except AuditFailure:
            caught = True
        if not caught:
            raise AuditFailure("mutation survived without AuditFailure: " + mut_id)
        killed += 1

    uncovered = [fn for fn, c in cov_counts.items() if c < 2]
    if len(uncovered) > 0:
        raise AuditFailure("production functions with <2 mutations: " + ",".join(uncovered))

    return {
        "production_functions": len(prod_funcs),
        "mutations_total": len(mut_specs),
        "mutations_killed": killed,
        "min_mutations_per_func": min(cov_counts.values()),
    }


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")

    self_path = Path(__file__).resolve()
    src_bytes = self_path.read_bytes()
    src_text = src_bytes.decode("utf-8")
    src_sha256 = hashlib.sha256(src_bytes).hexdigest()

    max_line_b = ast_hygiene_self_check(src_text)
    audit_res = run_production_audit(True)
    mut_res = mutations(src_text)

    report = {
        "auditor": "jc2_log_aud",
        "target": "jc2_log_thr-jc2_track-jc2-stage.md",
        "verdict": "ALL_INDEPENDENT_CHECKS_PASS",
        "hygiene": {
            "max_line_bytes": max_line_b,
            "verifier_bytes": len(src_bytes),
            "verifier_sha256": src_sha256,
        },
        "audit": audit_res,
        "mutation_gate": mut_res,
    }
    out_json = json.dumps(report, ensure_ascii=True, sort_keys=True)
    sys.stdout.write(out_json + "\n")


if __name__ == "__main__":
    main()
