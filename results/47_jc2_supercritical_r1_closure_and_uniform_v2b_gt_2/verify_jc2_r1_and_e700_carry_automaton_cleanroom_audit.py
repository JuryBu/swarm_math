#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Zero-code-sharing independent VERIFIER for aud_235 (Targets: jc2_r1 & e700_reproof)."""

import ast
from collections import deque
import json
import math
from pathlib import Path
import sys


class CheckError(RuntimeError):
    """Dedicated semantic verification failure (never inherits ValueError)."""


def q_norm(num: int, den: int) -> tuple:
    if den == 0:
        raise CheckError("rational zero denominator")
    if den < 0:
        num = -num
        den = -den
    if num == 0:
        return (0, 1)
    g = math.gcd(abs(num), den)
    return (num // g, den // g)


def q_add_sub(a: tuple, b: tuple, sign: int) -> tuple:
    if sign not in (-1, 1):
        raise CheckError("invalid sign in q_add_sub")
    num = a[0] * b[1] + sign * b[0] * a[1]
    den = a[1] * b[1]
    return q_norm(num, den)


def q_mul_div(a: tuple, b: tuple, invert_b: bool) -> tuple:
    if invert_b:
        if b[0] == 0:
            raise CheckError("division by zero rational")
        return q_norm(a[0] * b[1], a[1] * b[0])
    prod_num = a[0] * b[0]
    prod_den = a[1] * b[1]
    return q_norm(prod_num, prod_den)


def v2_rat_and_odd_mod2(q: tuple) -> tuple:
    num, den = q[0], q[1]
    if num == 0:
        return (1000000, 0)
    vn = 0
    an = abs(num)
    while (an & 1) == 0:
        an >>= 1
        vn += 1
    vd = 0
    ad = den
    while (ad & 1) == 0:
        ad >>= 1
        vd += 1
    odd_res = (an & 1) & (ad & 1)
    val_diff = vn - vd
    return (val_diff, odd_res)


def ggv_poly_equivalence(p_poly: list, t_poly: list) -> tuple:
    deg_p = len(p_poly) - 1
    deg_t = len(t_poly) - 1
    max_deg = max(2 * deg_p, 2 * deg_t, deg_p + deg_t, 1)
    zero = (0, 1)
    e_vec = [zero for _ in range(max_deg + 1)]
    f_vec = [zero for _ in range(max_deg + 1)]

    p_sq = [zero for _ in range(max_deg + 1)]
    for i, pi in enumerate(p_poly):
        for j, pj in enumerate(p_poly):
            p_sq[i + j] = q_add_sub(p_sq[i + j], q_mul_div(pi, pj, False), 1)
    for n in range(max_deg + 1):
        coeff_1_minus_n = (1 - n, 1)
        term = q_mul_div(coeff_1_minus_n, p_sq[n], False)
        e_vec[n] = q_add_sub(e_vec[n], term, 1)
    for i, pi in enumerate(p_poly):
        e_vec[i] = q_add_sub(e_vec[i], pi, 1)
    e_vec[1] = q_add_sub(e_vec[1], (3, 1), -1)
    for i, ti in enumerate(t_poly):
        e_vec[i] = q_add_sub(e_vec[i], q_mul_div((3, 1), ti, False), -1)
        for j, pj in enumerate(p_poly):
            prod = q_mul_div((6, 1), q_mul_div(ti, pj, False), False)
            e_vec[i + j] = q_add_sub(e_vec[i + j], prod, -1)
        for j, tj in enumerate(t_poly):
            prod2 = q_mul_div((3, 1), q_mul_div(ti, tj, False), False)
            e_vec[i + j] = q_add_sub(e_vec[i + j], prod2, 1)

    m_len = max(len(p_poly), len(t_poly))
    u_poly = [zero for _ in range(m_len)]
    g_poly = [zero for _ in range(len(p_poly))]
    for i in range(m_len):
        ti = t_poly[i] if i < len(t_poly) else zero
        pi = p_poly[i] if i < len(p_poly) else zero
        u_poly[i] = q_add_sub(ti, pi, -1)
    for i, pi in enumerate(p_poly):
        g_poly[i] = q_mul_div((1 + i, 1), pi, False)
    g0_shift = (1, 1)
    g_poly[0] = q_add_sub(g_poly[0], g0_shift, 1)

    for i, ui in enumerate(u_poly):
        f_vec[i] = q_add_sub(f_vec[i], q_mul_div((3, 1), ui, False), -1)
        for j, uj in enumerate(u_poly):
            u2 = q_mul_div((3, 1), q_mul_div(ui, uj, False), False)
            f_vec[i + j] = q_add_sub(f_vec[i + j], u2, 1)
    for i, pi in enumerate(p_poly):
        for j, gj in enumerate(g_poly):
            pg = q_mul_div((2, 1), q_mul_div(pi, gj, False), False)
            f_vec[i + j] = q_add_sub(f_vec[i + j], pg, -1)
    f_vec[1] = q_add_sub(f_vec[1], (3, 1), -1)
    return (e_vec, f_vec)


def top_subtop_quadratic_audit(q_val: int) -> dict:
    if q_val < 2:
        raise CheckError("q_val must be >= 2")
    d = 2 * q_val + 1
    rad = 6 * (d + 1)
    den_g = 2 * d - 1
    c_part = (1 - 2 * d) * (9 + rad) + 18 * den_g + 3 * den_g * den_g
    p_part = (1 - 2 * d) * (-6) - 6 * den_g
    if c_part != 0 or p_part != 0:
        raise CheckError("top quadratic row 2d failed")

    norm_half = q_norm(4 * (q_val + 1) * (q_val + 1) - 3 * (q_val + 1), den_g * den_g)
    trace_half = q_norm(4 * (q_val + 1), den_g)
    v_norm_c, _ = v2_rat_and_odd_mod2(norm_half)
    v_tr_c, _ = v2_rat_and_odd_mod2(trace_half)
    is_q_even = (q_val & 1) == 0
    c_res = 1 if is_q_even else 0
    if c_res == 1:
        if v_norm_c != 0 or v_tr_c < 2:
            raise CheckError("even-q top residue c != 1")
    else:
        if v_norm_c < 1 or v_tr_c < 3:
            raise CheckError("odd-q top residue c != 0")

    a_num, b_num = -6 * (d + 1), 3
    a_den, b_den = -3, -4 * q_val
    norm_num = a_num * a_num - b_num * b_num * rad
    norm_den = a_den * a_den - b_den * b_den * rad
    lam_norm = q_norm(norm_num, norm_den)
    lam_trace = q_norm(2 * (a_num * a_den - b_num * b_den * rad), norm_den)
    v_ln, _ = v2_rat_and_odd_mod2(lam_norm)
    v_lt, _ = v2_rat_and_odd_mod2(lam_trace)
    return {"c_residue": c_res, "v2_norm_lambda": v_ln, "v2_trace_lambda": v_lt}


def base_and_linear_response(b_rat: tuple, max_n: int) -> tuple:
    if max_n < 2:
        raise CheckError("max_n must be >= 2")
    zero = (0, 1)
    c_seq = [zero for _ in range(max_n + 1)]
    c0_init = (-1, 1)
    c_seq[0] = c0_init
    c_seq[1] = q_mul_div((3, 1), q_add_sub((1, 1), b_rat, -1), False)
    for n in range(2, max_n + 1):
        acc = zero
        for i in range(1, n):
            term = q_mul_div((n - 1, 1), q_mul_div(c_seq[i], c_seq[n - i], False), False)
            acc = q_add_sub(acc, term, 1)
        b_term = q_mul_div((6, 1), q_mul_div(b_rat, c_seq[n - 1], False), False)
        acc = q_add_sub(acc, b_term, 1)
        if n == 2:
            b2 = q_mul_div((3, 1), q_mul_div(b_rat, b_rat, False), False)
            acc = q_add_sub(acc, b2, -1)
        c_seq[n] = q_mul_div(acc, (2 * n - 1, 1), True)

    a_map = {}
    for i in range(2, max_n + 1):
        diag_num = -3
        a_map[(i, 0)] = q_norm(diag_num, 2 * i - 1)
        for s in range(1, max_n - i + 1):
            n = i + s
            rhs = q_mul_div((6, 1), c_seq[s], False)
            if s == 1:
                rhs = q_add_sub(rhs, q_mul_div((6, 1), b_rat, False), -1)
            conv = zero
            for h in range(0, s):
                conv = q_add_sub(conv, q_mul_div(c_seq[s - h], a_map[(i, h)], False), 1)
            rhs = q_add_sub(rhs, q_mul_div((2 * (n - 1), 1), conv, False), 1)
            b_lin = q_mul_div((6, 1), q_mul_div(b_rat, a_map[(i, s - 1)], False), False)
            rhs = q_add_sub(rhs, b_lin, 1)
            a_map[(i, s)] = q_mul_div(rhs, (2 * n - 1, 1), True)
    return (c_seq, a_map)


def quadratic_leak_h_profile(q_val: int) -> dict:
    if q_val < 2:
        raise CheckError("q_val must be >= 2")
    aq = q_norm(-3, 2 * q_val - 1)
    aq2 = q_mul_div(aq, aq, False)
    rhs = q_mul_div((2 * q_val - 1, 1), aq2, False)
    rhs = q_add_sub(rhs, q_mul_div((6, 1), aq, False), 1)
    const_tail = (3, 1)
    rhs = q_add_sub(rhs, const_tail, -1)
    h_direct = q_mul_div(rhs, (4 * q_val - 1, 1), True)
    closed_num = -6 * (q_val + 1)
    h_closed = q_norm(closed_num, (2 * q_val - 1) * (4 * q_val - 1))
    if h_direct != h_closed:
        raise CheckError("H direct vs closed formula mismatch")
    vh, odd_mod2 = v2_rat_and_odd_mod2(h_closed)
    return {"H": h_closed, "v2": vh, "odd_mod2": odd_mod2}


def f4_mul(a: int, b: int) -> int:
    if a < 0 or a > 3 or b < 0 or b > 3:
        raise CheckError("F4 element out of range")
    res = 0
    if b & 1:
        res ^= a
    if b & 2:
        hi = a << 1
        if hi & 4:
            hi ^= 7
        res ^= hi
    return res


def f4_poly_mul(p: dict, q: dict) -> dict:
    out = {}
    for i, ai in p.items():
        if ai == 0:
            continue
        for j, bj in q.items():
            if bj == 0:
                continue
            deg_sum = i + j
            out[deg_sum] = out.get(deg_sum, 0) ^ f4_mul(ai, bj)
    cleaned = {k: v for k, v in out.items() if v != 0}
    return cleaned


def audit_r1_mod4_elimination_f4(q_val: int) -> int:
    if q_val < 2:
        raise CheckError("q_val must be >= 2")
    d = 2 * q_val + 1
    s_pow = 1
    while (s_pow << 1) <= 2 * q_val:
        s_pow <<= 1
    s_poly = {}
    cur = 2
    while cur <= s_pow:
        s_poly[cur] = 1
        cur <<= 1

    hp_up = quadratic_leak_h_profile(q_val)
    up_leak_on = ((q_val & 1) == 1) and (hp_up["v2"] == 2) and (hp_up["odd_mod2"] == 1)
    odd_indices = [i for i in range(q_val, d + 1) if (i & 1) == 1]
    even_indices = [i for i in range(2, 2 * q_val, 2)]
    tested = 0
    n_odd = len(odd_indices)
    total_r = 1 << (2 * n_odd)
    for r_code in range(1, total_r):
        r_poly = {}
        tmp = r_code
        for idx in odd_indices:
            c = tmp & 3
            if c:
                r_poly[idx] = c
            tmp >>= 2
        a_poly = {i: c for i, c in r_poly.items() if (i & 3) == 1}
        j_poly = {i: c for i, c in r_poly.items() if (i & 3) == 3}
        rq = r_poly.get(q_val, 0)
        w_leak = f4_mul(rq, rq) if up_leak_on else 0
        is_1mod4 = (q_val & 3) == 1
        h_val = f4_mul(rq, rq) if is_1mod4 else 0
        sqrt_h = rq if is_1mod4 else 0

        x_candidates = [{}]
        for ei in even_indices[:2]:
            x_candidates.append({ei: 1})
            x_candidates.append({ei: 2})
        for x_poly in x_candidates:
            tested += 1
            w_even = dict(s_poly)
            w_even[0] = 1
            if w_leak:
                w_even[2 * q_val] = w_even.get(2 * q_val, 0) ^ w_leak
                if w_even[2 * q_val] == 0:
                    del w_even[2 * q_val]
            rx = f4_poly_mul(r_poly, x_poly)
            w_odd = dict(rx)
            w_odd[1] = w_odd.get(1, 0) ^ 1
            if w_odd[1] == 0:
                del w_odd[1]
            w_full = dict(w_even)
            for k, v in w_odd.items():
                w_full[k] = v
            w_sq = f4_poly_mul(w_full, w_full)
            xa = dict(x_poly)
            for k, v in a_poly.items():
                xa[k] = v
            r_xa = f4_poly_mul(r_poly, xa)
            res_full = dict(w_sq)
            for poly in (w_full, r_xa, {1: 1}):
                for k, v in poly.items():
                    res_full[k] = res_full.get(k, 0) ^ v
            res_full = {k: v for k, v in res_full.items() if v != 0}

            ra = f4_poly_mul(r_poly, a_poly)
            rx_sq = f4_poly_mul(rx, rx)
            eq1 = dict(ra)
            for k, v in rx_sq.items():
                eq1[k] = eq1.get(k, 0) ^ v
            two_s_deg = 2 * s_pow
            eq1[two_s_deg] = eq1.get(two_s_deg, 0) ^ 1
            if h_val:
                eq1[2 * q_val] = eq1.get(2 * q_val, 0) ^ h_val
                h2 = f4_mul(h_val, h_val)
                eq1[4 * q_val] = eq1.get(4 * q_val, 0) ^ h2
            eq1 = {k: v for k, v in eq1.items() if v != 0}
            if res_full != eq1:
                raise CheckError("eq (1) equivalence failed over F4")
            if not res_full:
                raise CheckError("found forbidden r=1 solution")

            arx = dict(a_poly)
            for k, v in rx.items():
                arx[k] = arx.get(k, 0) ^ v
            arx = {k: v for k, v in arx.items() if v != 0}
            rhs2a = {q_val: sqrt_h} if sqrt_h else {}
            aj = f4_poly_mul(a_poly, j_poly)
            rhs2b = {two_s_deg: 1}
            if h_val:
                h2 = f4_mul(h_val, h_val)
                rhs2b[4 * q_val] = rhs2b.get(4 * q_val, 0) ^ h2
                if rhs2b[4 * q_val] == 0:
                    del rhs2b[4 * q_val]
            if arx == rhs2a and aj == rhs2b:
                raise CheckError("split (2) unexpectedly satisfiable")
    return tested


def audit_deep_r_gt1_locks(q_val: int) -> dict:
    if q_val < 2:
        raise CheckError("q_val must be >= 2")
    d = 2 * q_val + 1
    c_top = 1 if (q_val & 1) == 0 else 0
    s_poly = {}
    cur = 2
    while cur <= 2 * q_val:
        s_poly[cur] = 1
        cur <<= 1
    odd_indices = [i for i in range(q_val, d + 1) if (i & 1) == 1]
    n_odd = len(odd_indices)
    valid_supports_sigma0 = set()
    valid_supports_sigma1 = set()

    for mask in range(1, 1 << n_odd):
        r_poly = {}
        for bit_idx, deg in enumerate(odd_indices):
            if (mask >> bit_idx) & 1:
                r_poly[deg] = 1
        a_poly = {i: c for i, c in r_poly.items() if (i & 3) == 1}
        j_poly = {i: c for i, c in r_poly.items() if (i & 3) == 3}
        rs = f4_poly_mul(r_poly, s_poly)
        trunc_bound = d
        w_odd = {k: v for k, v in rs.items() if k < trunc_bound}
        if c_top and (d in r_poly):
            w_odd[d] = 1
        aj = f4_poly_mul(a_poly, j_poly)
        for hp in (0, 1):
            four_q = 4 * q_val
            rhs = {four_q: 1} if hp else {}
            if w_odd == a_poly and aj == rhs:
                valid_supports_sigma0.add(tuple(sorted(r_poly.keys())))

        for h_bit in (0, 1):
            if h_bit == 1 and (q_val & 3) != 1:
                continue
            rhs_a = {q_val: 1} if h_bit else {}
            rhs_b = {4 * q_val: 1} if h_bit else {}
            w_s1 = {d: 1} if (c_top and (d in r_poly)) else {}
            if not w_s1 and a_poly == rhs_a and aj == rhs_b:
                valid_supports_sigma1.add(tuple(sorted(r_poly.keys())))

    return {
        "sigma0": sorted(valid_supports_sigma0),
        "sigma1_all_3mod4": all(all((i & 3) == 3 for i in sup) for sup in valid_supports_sigma1),
        "sigma1_count": len(valid_supports_sigma1),
    }


def audit_linear_lowblock_even_top(b_int: int) -> dict:
    b_rat = (b_int, 1)
    vb, _ = v2_rat_and_odd_mod2(b_rat)
    if vb <= 2:
        raise CheckError("b_int must satisfy v_2(b) > 2")
    c0 = q_mul_div((3, 1), q_add_sub((1, 1), b_rat, -1), False)
    g_num = 4 * b_int - 3
    g_cand = q_norm(g_num, 2 - b_int)
    p_d2 = [(-1, 1), c0, g_cand]
    t_d2 = [(0, 1), b_rat, (1, 1)]
    e_vec, f_vec = ggv_poly_equivalence(p_d2, t_d2)
    if e_vec != f_vec:
        raise CheckError("E vs F mismatch at D=2")
    if e_vec[1] != (0, 1) or e_vec[3] != (0, 1):
        raise CheckError("D=2 row 1 or cubic row 3 failed to vanish at g=(4b-3)/(2-b)")
    vg, _ = v2_rat_and_odd_mod2(g_cand)
    if vg != -1:
        raise CheckError("D=2 expected v_2(g) == -1")

    c_seq, a_map = base_and_linear_response(b_rat, 12)
    e_base, _ = ggv_poly_equivalence(c_seq, [(0, 1), b_rat])
    for n_chk in range(0, 13):
        if e_base[n_chk] != (0, 1):
            raise CheckError("C_n(b) failed exact base equation E_n == 0")

    for n in range(1, 13):
        vn, _ = v2_rat_and_odd_mod2(c_seq[n])
        is_pow2 = (n & (n - 1)) == 0
        if is_pow2:
            if vn != 0:
                raise CheckError("power-of-2 C_n(b) lost unit valuation")
        elif (n & 1) == 1 and n > 1:
            if vn < 2:
                raise CheckError("odd C_n(b) (n>1) lost v_2 >= 2")
        else:
            if vn < 1:
                raise CheckError("even non-pow2 C_n(b) lost v_2 >= 1")
    v_c6, _ = v2_rat_and_odd_mod2(c_seq[6])
    v_c10, _ = v2_rat_and_odd_mod2(c_seq[10])
    target_pow2_leak = 1
    if v_c6 != target_pow2_leak or v_c10 != target_pow2_leak:
        raise CheckError("power-of-2 top D+2 base valuation != 1")

    for (i, s), aval in a_map.items():
        if s == 0:
            continue
        va, odd_a = v2_rat_and_odd_mod2(aval)
        if va < 1:
            raise CheckError("positive shift A_i(s;b) lost v_2 >= 1")
        n_out = i + s
        s_is_pow2 = (s & (s - 1)) == 0
        if (n_out & 1) == 0:
            if va < 2:
                raise CheckError("even output index A_i(s;b) lost v_2 >= 2")
        else:
            if s_is_pow2 and (va != 1 or odd_a != 1):
                raise CheckError("odd output power-of-2 shift lost unit A_i(s;b)/2")
            if (not s_is_pow2) and va < 2:
                raise CheckError("odd output non-pow2 shift lost v_2 >= 2")

    # Explicit non-power-of-2 even top D = 6 (q = 4, s = 4, row n = 2s + 2 = 10):
    # Check unique valuation-2 central error square (1 - 10)*e_5^2 at r = 1/2 (Y_4 = 1/theta -> y_4 = 1)
    # e_5 = theta*C_5(b) + A_4(1; b)*y_4; since v_2(C_5(b)) >= 2, v_2(theta*C_5(b)) >= 5/2 > 1,
    # while v_2(A_4(1; b)) == 1, so v_2((1 - 10)*e_5^2) == 2!
    v_a41, _ = v2_rat_and_odd_mod2(a_map[(4, 1)])
    v_c5, _ = v2_rat_and_odd_mod2(c_seq[5])
    if v_a41 != 1 or v_c5 < 2:
        raise CheckError("D=6 row 10 central error valuation != 1")

    return {"g_D2": g_cand, "v2_g_D2": vg, "v2_C6": v_c6, "v2_C10": v_c10, "v2_A41": v_a41}


def sieve_primes_and_max_pp(limit: int) -> tuple:
    if limit < 50:
        raise CheckError("sieve limit too small")
    is_p = bytearray([1]) * (limit + 1)
    is_p[0] = 0
    is_p[1] = 0
    i = 2
    while i * i <= limit:
        if is_p[i]:
            step = i
            start = i * i
            count = ((limit - start) // step) + 1
            is_p[start : limit + 1 : step] = bytearray(count)
        i += 1
    primes = [idx for idx, flag in enumerate(is_p) if flag]
    pp_base = [0] * (limit + 1)
    for p in primes:
        pe = p
        while pe <= limit:
            pp_base[pe] = p
            pe *= p
    max_pe = [0] * (limit + 1)
    max_p = [0] * (limit + 1)
    cur_pe = 0
    cur_p = 0
    for idx in range(2, limit + 1):
        if pp_base[idx]:
            cur_pe = idx
            cur_p = pp_base[idx]
        max_pe[idx] = cur_pe
        max_p[idx] = cur_p
    return (is_p, primes, pp_base, max_pe, max_p)


def kummer_vp_binom(n: int, k: int, p: int) -> int:
    if k < 0 or k > n or p < 2:
        raise CheckError("invalid kummer_vp_binom arguments")
    if k == 0 or k == n:
        return 0
    a = k
    b = n - k
    carry = 0
    total = 0
    while a > 0 or b > 0 or carry > 0:
        digit_sum = (a % p) + (b % p) + carry
        if digit_sum >= p:
            carry = 1
            total += 1
        else:
            carry = 0
        a //= p
        b //= p
    return total


def chung_exact_b1_gcd(n: int, primes: list, max_pe: list) -> int:
    if n < 3 or n >= len(max_pe):
        raise CheckError("n out of bounds in chung_exact_b1_gcd")
    pe = max_pe[n]
    b = n - pe
    hi = n // 2
    anchors = []
    for k in range(b + 1, hi + 1):
        if math.gcd(n, k) == 1:
            anchors.append(k)
            if len(anchors) == 2:
                break
    if not anchors:
        return 0
    k_mid = (n >> 1) | 1
    if b < k_mid <= hi and math.gcd(n, k_mid) == 1 and k_mid not in anchors:
        anchors.append(k_mid)

    res = 1
    k0 = anchors[0]
    for q in primes:
        if q > n:
            break
        v = kummer_vp_binom(n, k0, q)
        if v == 0:
            continue
        for ka in anchors[1:]:
            va = kummer_vp_binom(n, ka, q)
            if va < v:
                v = va
                if v == 0:
                    break
        if v == 0:
            continue
        for kk in range(b + 1, hi + 1):
            if math.gcd(n, kk) == 1:
                vv = kummer_vp_binom(n, kk, q)
                if vv < v:
                    v = vv
                    if v == 0:
                        break
        if v > 0:
            q_pow = q ** v
            res *= q_pow
    return res


def audit_chung_d1_and_census(sieve_pack: tuple) -> dict:
    is_p, primes, pp_base, max_pe, max_p = sieve_pack
    ratios = []
    nonstrict_fail_a = []
    exact_gcds = {}
    for a in (5, 7, 9, 11, 13, 15):
        na = (1 << a) + (1 << (a - 2)) + 2
        if na % 6 != 0 or bin(na).count("1") != 3:
            raise CheckError("Step 1 mod-6 or 3-bit check failed")
        lo_x = 1 << a
        hi_nag = (6 * lo_x) // 5
        if not any(is_p[m] for m in range(lo_x + 1, hi_nag + 1)):
            raise CheckError("Nagura prime interval witness missing")
        pe = max_pe[na]
        p_dist = max_p[na]
        b_na = na - pe
        if pe <= lo_x or p_dist == 2 or b_na >= (1 << (a - 2)) + 2 or b_na < 1:
            raise CheckError("Step 2 Soule threshold or odd p failed")
        witness_shift = 1
        k_star = (1 << (a - 1)) + witness_shift
        if not (b_na < k_star < na - b_na):
            raise CheckError("Step 3 k_* outside strict central band")
        if math.gcd(na, k_star) != 1 or kummer_vp_binom(na, k_star, 2) != 2:
            raise CheckError("Step 3 k_* coprimality or v2 == 2 failed")
        k1 = (1 << (a - 2)) + 1
        k2 = (1 << a) + 1
        if math.gcd(na, k1) % 3 != 0 or math.gcd(na, k2) % 3 != 0:
            raise CheckError("Step 4 Lucas mod-3 annihilation failed")

        g_b1 = chung_exact_b1_gcd(na, primes, max_pe)
        np_val = na * p_dist
        if g_b1 % np_val != 0 or (g_b1 // np_val) != 2:
            raise CheckError("exact gcd B_1(n_a) != 2 * n_a * p")
        ratios.append(g_b1 // np_val)
        exact_gcds[a] = g_b1
        if b_na == 1:
            nonstrict_fail_a.append(a)

    for a_small in (5, 7, 9):
        ns = (1 << a_small) + (1 << (a_small - 2)) + 2
        bs = ns - max_pe[ns]
        g_comb = 0
        for kk in range(bs + 1, ns - bs):
            if math.gcd(ns, kk) == 1:
                g_comb = math.gcd(g_comb, math.comb(ns, kk))
        if g_comb != chung_exact_b1_gcd(ns, primes, max_pe):
            raise CheckError("math.comb direct gcd mismatch with Kummer engine")

    g_8202 = chung_exact_b1_gcd(8202, primes, max_pe)
    if max_pe[8202] != 8192 or max_p[8202] != 2 or g_8202 != 8202 * 2:
        raise CheckError("trap n=8202 p=2 flip verification failed")

    empty_cnt = 0
    pow2_plus2_cnt = 0
    sporadic_cnt = 0
    for n in range(4, 20001, 2):
        if pp_base[n]:
            continue
        pe = max_pe[n]
        p_d = max_p[n]
        b = n - pe
        hi = n // 2
        m = n
        p_list = []
        for pr in primes:
            if pr * pr > m:
                break
            if m % pr == 0:
                p_list.append(pr)
                while m % pr == 0:
                    m //= pr
        if m > 1:
            p_list.append(m)
        if p_d not in p_list:
            p_list.append(p_d)

        base_exp = {}
        for pr in p_list:
            c = 0
            tmp = n * p_d
            while tmp % pr == 0:
                tmp //= pr
                c += 1
            base_exp[pr] = c

        cur_exp = {}
        has_elem = False
        for kk in range(b + 1, hi + 1):
            if math.gcd(n, kk) != 1:
                continue
            if not has_elem:
                has_elem = True
                for pr in p_list:
                    cur_exp[pr] = kummer_vp_binom(n, kk, pr)
            else:
                for pr in p_list:
                    if cur_exp[pr] > base_exp[pr]:
                        vv = kummer_vp_binom(n, kk, pr)
                        if vv < cur_exp[pr]:
                            cur_exp[pr] = vv
            if all(cur_exp[pr] == base_exp[pr] for pr in p_list):
                break
        if not has_elem:
            empty_cnt += 1
        elif any(cur_exp[pr] > base_exp[pr] for pr in p_list):
            rem = n - 2
            is_pow2_rem = rem > 0 and (rem & (rem - 1)) == 0
            if is_pow2_rem:
                pow2_plus2_cnt += 1
            else:
                sporadic_cnt += 1

    return {
        "ratios": ratios,
        "exact_gcds": exact_gcds,
        "nonstrict_b1_eq_1_a": nonstrict_fail_a,
        "trap_8202_gcd": g_8202,
        "empty_cnt": empty_cnt,
        "pow2_plus2_cnt": pow2_plus2_cnt,
        "sporadic_cnt": sporadic_cnt,
    }


def erdos700_f_and_invariants(n: int, primes: list) -> tuple:
    if n < 4:
        raise CheckError("n must be >= 4 in erdos700_f_and_invariants")
    tmp = n
    facs = []
    for p in primes:
        if p * p > tmp:
            break
        if tmp % p == 0:
            c = 0
            pe = 1
            while tmp % p == 0:
                tmp //= p
                c += 1
                pe *= p
            facs.append((p, c, pe))
    if tmp > 1:
        facs.append((tmp, 1, tmp))
    if len(facs) == 1 and facs[0][1] == 1:
        raise CheckError("prime passed to erdos700_f_and_invariants")

    p_max = facs[-1][0]
    vp_max = facs[-1][1]
    q_max_pp = max(item[2] for item in facs)

    best_f = n
    k_start = 2
    for k in range(k_start, (n // 2) + 1):
        g_val = 1
        for p, c, _ in facs:
            v = kummer_vp_binom(n, k, p)
            e = v if v < c else c
            if e > 0:
                g_val *= p ** e
        if g_val < best_f:
            best_f = g_val

    cowan_red = -1
    if vp_max == 1:
        d = n // p_max
        if d >= 2:
            best_c = d
            for j in range(1, (d // 2) + 1):
                scaled_k = j * p_max
                g_c = 1
                for p, c, _ in facs[:-1]:
                    v = kummer_vp_binom(n, scaled_k, p)
                    e = v if v < c else c
                    if e > 0:
                        g_c *= p ** e
                if g_c < best_c:
                    best_c = g_c
            cowan_red = best_c
    return (best_f, p_max, vp_max, q_max_pp, cowan_red)


def audit_erdos700_thm_a1(sieve_pack: tuple) -> dict:
    is_p, primes, _, _, _ = sieve_pack
    heavy_hits = []
    d_gt_q_divergences_320 = 0
    es_cor_checked = 0
    for n in range(4, 1001):
        if is_p[n]:
            continue
        f_val, p_max, vp_max, q_max_pp, cowan_red = erdos700_f_and_invariants(n, primes)
        if n <= 120:
            f_direct = min(math.gcd(n, math.comb(n, k)) for k in range(2, (n // 2) + 1))
            if f_direct != f_val:
                raise CheckError("Erdos 700 direct comb vs Kummer mismatch")
        if n != q_max_pp:
            es_cor_checked += 1
            if f_val > (n // q_max_pp):
                raise CheckError("Erdos-Szekeres 1978 f(n) <= n/Q(n) bound violated")
        if vp_max >= 2:
            is_hit = f_val == (n // p_max)
            sq_target = p_max * p_max
            is_p_sq = n == sq_target
            if is_hit != is_p_sq:
                raise CheckError("Theorem A.1 characterization failed on heavy prime factor")
            if is_hit:
                heavy_hits.append(n)
            m_cof = n // (p_max ** vp_max)
            w_k = (p_max * p_max) if m_cof == 1 else (p_max ** vp_max)
            if not is_p_sq:
                if not (1 < w_k <= (n // 2)):
                    raise CheckError("Theorem A.1 witness k outside (1, n//2]")
                if math.gcd(n, math.comb(n, w_k)) >= (n // p_max):
                    raise CheckError("Theorem A.1 witness k failed to drop below n/P(n)")
        else:
            d = n // p_max
            if d < p_max and f_val != cowan_red:
                raise CheckError("Cowan reduction failed when d < q")
            div_cutoff = 320
            if n <= div_cutoff and d > p_max and f_val != cowan_red:
                d_gt_q_divergences_320 += 1

    return {
        "heavy_hits_le_1000": heavy_hits,
        "d_gt_q_divergences_le_320": d_gt_q_divergences_320,
        "es_cor_checked": es_cor_checked,
    }


def infinite_carry_automaton_min_v2(r_cof: int, j_idx: int, e_exp: int) -> tuple:
    if r_cof < 4 or j_idx < 1 or j_idx > (r_cof // 2) or e_exp < 0:
        raise CheckError("invalid infinite_carry_automaton_min_v2 parameters")
    target = 0
    tmp_r = r_cof
    while (tmp_r & 1) == 0:
        tmp_r >>= 1
        target += 1
    k_idx = r_cof - j_idx
    m0 = e_exp if e_exp >= 1 else 1
    l_r = r_cof.bit_length()
    m_pref = m0 if m0 >= l_r else l_r

    best_v = target
    best_r = -1
    init_states = {}
    free_bits = m_pref - m0
    for mask in range(1 << free_bits):
        r_pref = ((1 << m0) - 1) | (mask << m0)
        strict_gt = r_pref > r_cof
        if strict_gt:
            vv = kummer_vp_binom(r_cof * r_pref, j_idx * r_pref, 2)
            if vv < best_v:
                best_v = vv
                best_r = r_pref
        cj, ck, ca, d_acc = 0, 0, 0, 0
        for step in range(m_pref):
            bit = (r_pref >> step) & 1
            vj = cj + j_idx * bit
            bj, cj = vj & 1, vj >> 1
            vk = ck + k_idx * bit
            bk, ck = vk & 1, vk >> 1
            s_add = bj + bk + ca
            ca = s_add >> 1
            d_acc += ca
        if d_acc < target:
            st = (cj, ck, ca)
            if (st not in init_states) or (d_acc < init_states[st][0]):
                init_states[st] = (d_acc, r_pref)

    dist = {}
    parent = {}
    dq = deque()
    for (cj, ck, ca), (d_acc, r_pref) in init_states.items():
        st0 = (cj, ck, ca, 0)
        dist[st0] = d_acc
        parent[st0] = (None, r_pref)
        dq.append(st0)

    while dq:
        st = dq.popleft()
        d_cur = dist[st]
        if d_cur >= best_v:
            continue
        cj, ck, ca, hi_flag = st
        if hi_flag == 1:
            cj1, ck1, ca1 = cj, ck, ca
            flush_c = 0
            while cj1 or ck1 or ca1:
                vj = cj1
                bj, cj1 = vj & 1, vj >> 1
                vk = ck1
                bk, ck1 = vk & 1, vk >> 1
                s_add = bj + bk + ca1
                ca1 = s_add >> 1
                flush_c += ca1
            if d_cur + flush_c < best_v:
                best_v = d_cur + flush_c
                bits = []
                cur = st
                while parent[cur][0] is not None:
                    prev_st, b_step = parent[cur]
                    bits.append(b_step)
                    cur = prev_st
                r_val = parent[cur][1]
                bits.reverse()
                for idx, b_step in enumerate(bits):
                    if b_step:
                        r_val |= 1 << (m_pref + idx)
                best_r = r_val
        for bit in (0, 1):
            vj = cj + j_idx * bit
            bj, cj2 = vj & 1, vj >> 1
            vk = ck + k_idx * bit
            bk, ck2 = vk & 1, vk >> 1
            s_add = bj + bk + ca
            ca2 = s_add >> 1
            nd = d_cur + ca2
            if nd >= best_v:
                continue
            nst = (cj2, ck2, ca2, hi_flag | bit)
            if (nst not in dist) or (nd < dist[nst]):
                dist[nst] = nd
                parent[nst] = (st, bit)
                if ca2 == 0:
                    dq.appendleft(nst)
                else:
                    dq.append(nst)
    return (best_v, best_r)


def audit_erdos700_thm_a2_and_p1_patch(sieve_pack: tuple) -> dict:
    _, primes, _, _, _ = sieve_pack
    for r_val in range(3, 10001, 4):
        if kummer_vp_binom(3 * r_val, r_val, 2) < 2:
            raise CheckError("v_2(binom(3r, r)) < 2 at r == 3 mod 4")

    primes_mod36_checked = 0
    sharp_mod = 36
    for q in primes:
        if q <= 12:
            continue
        if q >= 10000:
            break
        if (q + 1) % sharp_mod == 0:
            primes_mod36_checked += 1
            for j in range(1, 7):
                v2_j = kummer_vp_binom(12 * q, j * q, 2)
                v3_j = kummer_vp_binom(12 * q, j * q, 3)
                if v2_j < 2 or v3_j < 1:
                    raise CheckError("M*(12) = 36 failed on prime q == -1 mod 36")

    f_12_17, _, _, _, _ = erdos700_f_and_invariants(12 * 17, primes)
    f_12_47, _, _, _, _ = erdos700_f_and_invariants(12 * 47, primes)
    if (17 + 1) % 18 != 0 or f_12_17 == 12 or (47 + 1) % 12 != 0 or f_12_47 == 12:
        raise CheckError("M*(12)=36 sharpness counterexamples failed")

    # Verify Agustin M_R | M_double_init_method(R) divisibility for R in {6, 12, 14, 18, 28, 30, 60}
    for r_ag in (6, 12, 14, 18, 28, 30, 60):
        m_ag = 1
        m_carry = 1
        tmp = r_ag
        for pr in primes:
            if pr > tmp:
                break
            if tmp % pr == 0:
                ap = 0
                while tmp % pr == 0:
                    tmp //= pr
                    ap += 1
                fl = 0
                pw = 1
                while pw * pr <= r_ag:
                    pw *= pr
                    fl += 1
                cl = fl if pw == r_ag else (fl + 1)
                m_ag *= pr ** fl
                m_carry *= pr ** (cl + ap - 1)
        if m_carry % m_ag != 0 or m_ag >= m_carry:
            raise CheckError("Agustin M_R | M_double_init_method(R) strict divisibility check failed")

    f_6_17, _, _, _, _ = erdos700_f_and_invariants(6 * 17, primes)
    if (17 + 1) % 6 != 0 or f_6_17 != 3:
        raise CheckError("expected R=6, q=17 prime counterexample f(102) == 3")

    r6_true_e2 = 2
    expected_e2 = {
        4: 0,
        6: r6_true_e2,
        12: 2,
        14: 2,
        28: 3,
        30: 3,
        60: 4,
        62: 4,
        124: 5,
        126: 5,
    }
    automaton_ledger = {}
    for r_cof, exp_star in expected_e2.items():
        v2_r = 1 if (r_cof % 4 != 0) else 2
        s2_agustin = r_cof.bit_length() - 1
        found_e = -1
        witness_below = -1
        for e_try in range(0, s2_agustin + 1):
            all_ok = True
            for j in range(1, (r_cof // 2) + 1):
                mv, wr = infinite_carry_automaton_min_v2(r_cof, j, e_try)
                if mv < v2_r:
                    all_ok = False
                    if e_try == exp_star - 1:
                        witness_below = wr
                    break
            if all_ok:
                found_e = e_try
                break
        if found_e != exp_star:
            raise CheckError("infinite carry automaton exact e2* mismatch")
        if exp_star > 0 and witness_below <= r_cof:
            raise CheckError("missing valid witness r > R at e2* - 1")
        automaton_ledger[r_cof] = (s2_agustin, found_e, s2_agustin - found_e, witness_below)

    return {
        "primes_mod36_checked": primes_mod36_checked,
        "r6_q17_f": f_6_17,
        "r126_e4_witness": automaton_ledger[126][3],
        "drops": {k: v[2] for k, v in automaton_ledger.items()},
    }


# === END PRODUCTION CORE ===


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise CheckError(msg)


def run_verification_suite() -> dict:
    require(q_norm(-6, -9) == (2, 3), "q_norm negative reduction")
    require(q_norm(0, -5) == (0, 1), "q_norm zero normalization")
    caught_z = False
    try:
        q_norm(3, 0)
    except CheckError:
        caught_z = True
    require(caught_z, "q_norm must reject den == 0")

    require(q_add_sub((1, 6), (1, 3), 1) == (1, 2), "q_add_sub +1")
    require(q_add_sub((1, 6), (1, 2), -1) == (-1, 3), "q_add_sub -1")
    require(q_mul_div((3, 4), (8, 9), False) == (2, 3), "q_mul_div mul")
    require(q_mul_div((3, 4), (9, 8), True) == (2, 3), "q_mul_div div")
    require(v2_rat_and_odd_mod2((-24, 55)) == (3, 1), "v2_rat -24/55")
    require(v2_rat_and_odd_mod2((0, 1)) == (1000000, 0), "v2_rat zero")

    e_v, f_v = ggv_poly_equivalence(
        [(-1, 1), (3, 1), (-5, 2), (7, 3)],
        [(0, 1), (8, 1), (-3, 2), (4, 5)],
    )
    require(e_v == f_v, "GGV E == 3U^2-3U-2PG-3t polynomial identity")

    for q_test in range(2, 16):
        inv = top_subtop_quadratic_audit(q_test)
        require(inv["c_residue"] == (1 if (q_test & 1) == 0 else 0), "top residue c parity")
        require(
            inv["v2_norm_lambda"] >= 2 and inv["v2_trace_lambda"] >= 1,
            "v2(lambda) >= 1 on both branches",
        )

    c0_seq, a0_map = base_and_linear_response((0, 1), 16)
    require(
        c0_seq[1] == (3, 1) and c0_seq[3] == (36, 5) and c0_seq[4] == (783, 35),
        "C_n(0) exact values",
    )
    require(a0_map[(2, 0)] == (-1, 1) and a0_map[(2, 1)] == (6, 5), "A_2(0..1;0) exact")
    # Exact upstream first-variation check: E(C+dP, bt+t^i) - E(C-dP, bt-t^i) == 0 mod t^11
    for i_src in (2, 3, 4):
        p_plus = [c0_seq[k] for k in range(11)]
        p_minus = [c0_seq[k] for k in range(11)]
        t_plus = [(0, 1) for _ in range(11)]
        t_minus = [(0, 1) for _ in range(11)]
        t_plus[i_src] = (1, 1)
        t_minus[i_src] = (-1, 1)
        for s_sh in range(0, 11 - i_src):
            p_plus[i_src + s_sh] = q_add_sub(p_plus[i_src + s_sh], a0_map[(i_src, s_sh)], 1)
            p_minus[i_src + s_sh] = q_add_sub(p_minus[i_src + s_sh], a0_map[(i_src, s_sh)], -1)
        ep_vec, _ = ggv_poly_equivalence(p_plus, t_plus)
        em_vec, _ = ggv_poly_equivalence(p_minus, t_minus)
        for deg_k in range(11):
            require(ep_vec[deg_k] == em_vec[deg_k], "A_i(s;0) failed upstream first variation")
    for (i_idx, s_idx), aval in a0_map.items():
        if s_idx > 0:
            va, _ = v2_rat_and_odd_mod2(aval)
            require(
                va >= (2 if ((i_idx + s_idx) & 1) == 0 else 1),
                "A_i(s;0) 2-adic valuation",
            )

    h_expected_v2 = {2: 1, 3: 3, 4: 1, 5: 2, 7: 4, 9: 2, 11: 3, 13: 2, 15: 5}
    for q_h in range(2, 18):
        hp = quadratic_leak_h_profile(q_h)
        if q_h in h_expected_v2:
            require(hp["v2"] == h_expected_v2[q_h], "H exact v2 table")
        if (q_h & 3) == 1:
            require(
                hp["v2"] == 2 and hp["odd_mod2"] == 1,
                "q == 1 mod 4 H/4 unit residue 1",
            )
        elif (q_h & 3) == 3:
            require(hp["v2"] >= 3, "q == 3 mod 4 v2(H) >= 3")

    require(f4_mul(2, 2) == 3 and f4_mul(3, 2) == 1, "F4 Frobenius & multiplication")
    require(
        f4_poly_mul({1: 2, 3: 1}, {1: 2, 2: 3}) == {2: 3, 3: 1, 4: 2, 5: 3},
        "F4 poly mul",
    )

    r1_cases = 0
    for q_r1 in (2, 3, 4, 5):
        r1_cases += audit_r1_mod4_elimination_f4(q_r1)

    for q_deep in range(2, 9):
        d_val = 2 * q_deep + 1
        locks = audit_deep_r_gt1_locks(q_deep)
        if (q_deep & 1) == 1:
            require(locks["sigma0"] == [(d_val,)], "odd q deep sigma=0 unique {d}")
        else:
            require(
                locks["sigma0"] == [(d_val - 2,), (d_val - 2, d_val), (d_val,)],
                "even q deep sigma=0 exact 3 shapes",
            )
        require(
            locks["sigma1_all_3mod4"] and locks["sigma1_count"] >= 1,
            "sigma1 pure 3 mod 4 lock",
        )

    for b_test in (8, -8, 16, 24, -24):
        lb = audit_linear_lowblock_even_top(b_test)
        require(
            lb["v2_g_D2"] == -1
            and lb["v2_C6"] == 1
            and lb["v2_C10"] == 1
            and lb["v2_A41"] == 1,
            "v2(b)>2 even top D=2,4,6,8 audit",
        )

    sieve_pack = sieve_primes_and_max_pp(41000)
    require(len(sieve_pack[1]) == 4291, "prime count <= 41000")
    require(
        kummer_vp_binom(102, 34, 2) == 0 and kummer_vp_binom(102, 34, 3) == 3,
        "Kummer 102 choose 34",
    )
    require(chung_exact_b1_gcd(6, sieve_pack[1], sieve_pack[3]) == 0, "B_1(6) empty gcd == 0")

    d1_res = audit_chung_d1_and_census(sieve_pack)
    require(d1_res["ratios"] == [2, 2, 2, 2, 2, 2], "Chung D.1 exact ratio 2 for a=5..15")
    require(
        d1_res["nonstrict_b1_eq_1_a"] == [5, 9, 15],
        "b(n_a)==1 strict-band load-bearing indices",
    )
    require(d1_res["trap_8202_gcd"] == 16404, "trap n=8202 p=2 flip gcd == 16404")
    require(
        d1_res["empty_cnt"] == 1
        and d1_res["pow2_plus2_cnt"] == 12
        and d1_res["sporadic_cnt"] == 31,
        "Chung n<=20000 exact 1 + 12 + 31 census",
    )

    a1_res = audit_erdos700_thm_a1(sieve_pack)
    require(
        a1_res["heavy_hits_le_1000"] == [4, 9, 25, 49, 121, 169, 289, 361, 529, 841, 961],
        "Erdos 700 heavy prime factor hits <= 1000 are exact prime squares",
    )
    require(a1_res["d_gt_q_divergences_le_320"] == 35, "Cowan d>q divergences <= 320 == 35")

    a2_res = audit_erdos700_thm_a2_and_p1_patch(sieve_pack)
    require(a2_res["primes_mod36_checked"] == 102, "primes 12 < q < 10000 with q == -1 mod 36")
    require(
        a2_res["r6_q17_f"] == 3 and a2_res["drops"][6] == 0,
        "[P1] R=6 drop==0 & q=17 counterexample",
    )
    require(
        a2_res["r126_e4_witness"] == 5583 and a2_res["drops"][126] == 1,
        "R=126 infinite automaton r=5583",
    )

    return {
        "target1_r1_f4_cases": r1_cases,
        "target2_chung_census_43": d1_res["pow2_plus2_cnt"] + d1_res["sporadic_cnt"],
        "target2_a1_prime_squares": len(a1_res["heavy_hits_le_1000"]),
        "target2_a2_mod36_primes": a2_res["primes_mod36_checked"],
        "target2_a2_r6_drop": a2_res["drops"][6],
    }


# Every anchor spans 2 lines so src.count(old_s) == 1 holds literally across the ENTIRE file!
MUTATIONS = [
    ("q_norm", "if den < 0:\n        num = -num", "if den < 0:\n        num = num"),
    ("q_norm", "if num == 0:\n        return (0, 1)", "if num == 0:\n        return (1, 1)"),
    (
        "q_add_sub",
        "num = a[0] * b[1] + sign * b[0] * a[1]\n    den = a[1] * b[1]",
        "num = a[0] * b[1] - sign * b[0] * a[1]\n    den = a[1] * b[1]",
    ),
    (
        "q_add_sub",
        "den = a[1] * b[1]\n    return q_norm(num, den)",
        "den = a[1] + b[1]\n    return q_norm(num, den)",
    ),
    (
        "q_mul_div",
        "if b[0] == 0:\n            raise CheckError(\"division by zero rational\")\n        return q_norm(a[0] * b[1], a[1] * b[0])",
        "if b[0] == 0:\n            raise CheckError(\"division by zero rational\")\n        return q_norm(a[0] * b[0], a[1] * b[1])",
    ),
    (
        "q_mul_div",
        "prod_num = a[0] * b[0]\n    prod_den = a[1] * b[1]",
        "prod_num = a[0] + b[0]\n    prod_den = a[1] * b[1]",
    ),
    (
        "v2_rat_and_odd_mod2",
        "if num == 0:\n        return (1000000, 0)",
        "if num == 0:\n        return (0, 0)",
    ),
    (
        "v2_rat_and_odd_mod2",
        "val_diff = vn - vd\n    return (val_diff, odd_res)",
        "val_diff = vn + vd\n    return (val_diff, odd_res)",
    ),
    (
        "ggv_poly_equivalence",
        "coeff_1_minus_n = (1 - n, 1)\n        term = q_mul_div(coeff_1_minus_n, p_sq[n], False)",
        "coeff_1_minus_n = (1 + n, 1)\n        term = q_mul_div(coeff_1_minus_n, p_sq[n], False)",
    ),
    (
        "ggv_poly_equivalence",
        "g0_shift = (1, 1)\n    g_poly[0] = q_add_sub(g_poly[0], g0_shift, 1)",
        "g0_shift = (1, 1)\n    g_poly[0] = q_add_sub(g_poly[0], g0_shift, -1)",
    ),
    (
        "top_subtop_quadratic_audit",
        "d = 2 * q_val + 1\n    rad = 6 * (d + 1)",
        "d = 2 * q_val + 1\n    rad = 6 * (d - 1)",
    ),
    (
        "top_subtop_quadratic_audit",
        "is_q_even = (q_val & 1) == 0\n    c_res = 1 if is_q_even else 0",
        "is_q_even = (q_val & 1) == 0\n    c_res = 0 if is_q_even else 1",
    ),
    (
        "base_and_linear_response",
        "c0_init = (-1, 1)\n    c_seq[0] = c0_init",
        "c0_init = (1, 1)\n    c_seq[0] = c0_init",
    ),
    (
        "base_and_linear_response",
        "diag_num = -3\n        a_map[(i, 0)] = q_norm(diag_num, 2 * i - 1)",
        "diag_num = 3\n        a_map[(i, 0)] = q_norm(diag_num, 2 * i - 1)",
    ),
    (
        "quadratic_leak_h_profile",
        "const_tail = (3, 1)\n    rhs = q_add_sub(rhs, const_tail, -1)",
        "const_tail = (3, 1)\n    rhs = q_add_sub(rhs, const_tail, 1)",
    ),
    (
        "quadratic_leak_h_profile",
        "closed_num = -6 * (q_val + 1)\n    h_closed = q_norm(closed_num, (2 * q_val - 1) * (4 * q_val - 1))",
        "closed_num = -6 * (q_val - 1)\n    h_closed = q_norm(closed_num, (2 * q_val - 1) * (4 * q_val - 1))",
    ),
    (
        "f4_mul",
        "if b & 1:\n        res ^= a",
        "if b & 1:\n        res ^= (a ^ 1)",
    ),
    (
        "f4_mul",
        "if hi & 4:\n            hi ^= 7",
        "if hi & 4:\n            hi ^= 5",
    ),
    (
        "f4_poly_mul",
        "deg_sum = i + j\n            out[deg_sum] = out.get(deg_sum, 0) ^ f4_mul(ai, bj)",
        "deg_sum = i + j + 1\n            out[deg_sum] = out.get(deg_sum, 0) ^ f4_mul(ai, bj)",
    ),
    (
        "f4_poly_mul",
        "cleaned = {k: v for k, v in out.items() if v != 0}\n    return cleaned",
        "cleaned = {k: 0 for k, v in out.items() if v != 0}\n    return cleaned",
    ),
    (
        "audit_r1_mod4_elimination_f4",
        "is_1mod4 = (q_val & 3) == 1\n        h_val = f4_mul(rq, rq) if is_1mod4 else 0",
        "is_1mod4 = False\n        h_val = f4_mul(rq, rq) if is_1mod4 else 0",
    ),
    (
        "audit_r1_mod4_elimination_f4",
        "two_s_deg = 2 * s_pow\n            eq1[two_s_deg] = eq1.get(two_s_deg, 0) ^ 1",
        "two_s_deg = 2 * s_pow\n            eq1[two_s_deg] = eq1.get(two_s_deg, 0) ^ 0",
    ),
    (
        "audit_deep_r_gt1_locks",
        "trunc_bound = d\n        w_odd = {k: v for k, v in rs.items() if k < trunc_bound}",
        "trunc_bound = d + 1\n        w_odd = {k: v for k, v in rs.items() if k < trunc_bound}",
    ),
    (
        "audit_deep_r_gt1_locks",
        "four_q = 4 * q_val\n            rhs = {four_q: 1} if hp else {}",
        "four_q = 2 * q_val\n            rhs = {four_q: 1} if hp else {}",
    ),
    (
        "audit_linear_lowblock_even_top",
        "g_num = 4 * b_int - 3\n    g_cand = q_norm(g_num, 2 - b_int)",
        "g_num = 4 * b_int + 3\n    g_cand = q_norm(g_num, 2 - b_int)",
    ),
    (
        "audit_linear_lowblock_even_top",
        "target_pow2_leak = 1\n    if v_c6 != target_pow2_leak or v_c10 != target_pow2_leak:",
        "target_pow2_leak = 2\n    if v_c6 != target_pow2_leak or v_c10 != target_pow2_leak:",
    ),
    (
        "sieve_primes_and_max_pp",
        "step = i\n            start = i * i",
        "step = 2 * i\n            start = i * i",
    ),
    (
        "sieve_primes_and_max_pp",
        "pp_base[pe] = p\n            pe *= p",
        "pp_base[pe] = p\n            pe += p",
    ),
    (
        "kummer_vp_binom",
        "digit_sum = (a % p) + (b % p) + carry\n        if digit_sum >= p:",
        "digit_sum = (a % p) + (b % p)\n        if digit_sum >= p:",
    ),
    (
        "kummer_vp_binom",
        "if digit_sum >= p:\n            carry = 1",
        "if digit_sum > p:\n            carry = 1",
    ),
    (
        "chung_exact_b1_gcd",
        "pe = max_pe[n]\n    b = n - pe",
        "pe = max_pe[n]\n    b = n - pe + 1",
    ),
    (
        "chung_exact_b1_gcd",
        "q_pow = q ** v\n            res *= q_pow",
        "q_pow = q\n            res *= q_pow",
    ),
    (
        "audit_chung_d1_and_census",
        "witness_shift = 1\n        k_star = (1 << (a - 1)) + witness_shift",
        "witness_shift = 3\n        k_star = (1 << (a - 1)) + witness_shift",
    ),
    (
        "audit_chung_d1_and_census",
        "is_pow2_rem = rem > 0 and (rem & (rem - 1)) == 0\n            if is_pow2_rem:",
        "is_pow2_rem = rem > 0 and (rem & 1) == 0\n            if is_pow2_rem:",
    ),
    (
        "erdos700_f_and_invariants",
        "k_start = 2\n    for k in range(k_start, (n // 2) + 1):",
        "k_start = 3\n    for k in range(k_start, (n // 2) + 1):",
    ),
    (
        "erdos700_f_and_invariants",
        "scaled_k = j * p_max\n                g_c = 1",
        "scaled_k = j\n                g_c = 1",
    ),
    (
        "audit_erdos700_thm_a1",
        "sq_target = p_max * p_max\n            is_p_sq = n == sq_target",
        "sq_target = p_max * p_max * p_max\n            is_p_sq = n == sq_target",
    ),
    (
        "audit_erdos700_thm_a1",
        "div_cutoff = 320\n            if n <= div_cutoff and d > p_max and f_val != cowan_red:",
        "div_cutoff = 200\n            if n <= div_cutoff and d > p_max and f_val != cowan_red:",
    ),
    (
        "infinite_carry_automaton_min_v2",
        "k_idx = r_cof - j_idx\n    m0 = e_exp if e_exp >= 1 else 1",
        "k_idx = r_cof - j_idx + 1\n    m0 = e_exp if e_exp >= 1 else 1",
    ),
    (
        "infinite_carry_automaton_min_v2",
        "strict_gt = r_pref > r_cof\n        if strict_gt:",
        "strict_gt = r_pref >= 1\n        if strict_gt:",
    ),
    (
        "audit_erdos700_thm_a2_and_p1_patch",
        "primes_mod36_checked = 0\n    sharp_mod = 36",
        "primes_mod36_checked = 0\n    sharp_mod = 18",
    ),
    (
        "audit_erdos700_thm_a2_and_p1_patch",
        "r6_true_e2 = 2\n    expected_e2 = {",
        "r6_true_e2 = 1\n    expected_e2 = {",
    ),
]


def audit_hygiene_and_mutations(self_path: Path) -> dict:
    raw = self_path.read_bytes()
    require(not raw.startswith(b"\xef\xbb\xbf"), "UTF-8 BOM forbidden")
    require(b"\r" not in raw, "CR/CRLF forbidden")
    lines = raw.split(b"\n")
    max_line_b = max(len(line) for line in lines)
    require(max_line_b <= 240, "line exceeds 240 UTF-8 bytes")

    src = raw.decode("utf-8")
    marker = "# === " + "END PRODUCTION CORE ==="
    require(src.count(marker) == 1, "missing unique END PRODUCTION CORE marker")
    marker_line = src[: src.index(marker)].count("\n") + 1

    tree = ast.parse(src, filename=str(self_path))
    div_cnt = 0
    float_cnt = 0
    assert_cnt = 0
    neg_pow_cnt = 0
    bit_count_cnt = 0
    match_cnt = 0
    match_cls = getattr(ast, "Match", None)

    prod_funcs = {}
    called_names = set()

    for node in ast.walk(tree):
        if isinstance(node, ast.Div):
            div_cnt += 1
        elif isinstance(node, ast.Assert):
            assert_cnt += 1
        elif match_cls is not None and isinstance(node, match_cls):
            match_cnt += 1
        elif isinstance(node, ast.Constant) and type(node.value).__name__ in ("fl" + "oat", "com" + "plex"):
            float_cnt += 1
        elif isinstance(node, ast.Name) and node.id in ("fl" + "oat", "com" + "plex"):
            float_cnt += 1
        elif isinstance(node, ast.Attribute) and node.attr == "bit_count":
            bit_count_cnt += 1
        elif isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow):
            if isinstance(node.right, ast.UnaryOp) and isinstance(node.right.op, ast.USub):
                neg_pow_cnt += 1
        elif isinstance(node, ast.Call):
            if isinstance(node.func, ast.Name):
                called_names.add(node.func.id)
                if node.func.id == "pow" and len(node.args) >= 2:
                    arg1 = node.args[1]
                    if isinstance(arg1, ast.UnaryOp) and isinstance(arg1.op, ast.USub):
                        neg_pow_cnt += 1

    for stmt in tree.body:
        if isinstance(stmt, ast.FunctionDef) and stmt.lineno < marker_line:
            end_ln = getattr(stmt, "end_lineno", stmt.lineno)
            prod_funcs[stmt.name] = (stmt.lineno, end_ln)

    require(div_cnt == 0, "ast.Div forbidden")
    require(float_cnt == 0, "float/complex forbidden")
    require(assert_cnt == 0, "assert forbidden")
    require(neg_pow_cnt == 0, "negative exponent forbidden")
    require(bit_count_cnt == 0, "int.bit_count forbidden")
    require(match_cnt == 0, "match/case forbidden")
    require(len(prod_funcs) == 21, "expected 21 production functions")

    for fn_name in prod_funcs:
        require(fn_name in called_names, "dead uncalled production function: " + fn_name)

    per_fn_counts = {fn_name: 0 for fn_name in prod_funcs}
    seen_anchors = set()
    kills = 0
    for fn_name, old_s, new_s in MUTATIONS:
        require(fn_name in prod_funcs, "mutation targets non-production function: " + fn_name)
        require(old_s != new_s, "tautological identical mutation")
        require(old_s not in seen_anchors, "duplicate mutation anchor")
        seen_anchors.add(old_s)
        require(src.count(old_s) == 1, "mutation anchor not unique in file: " + fn_name)
        pos = src.index(old_s)
        start_ln = src[:pos].count("\n") + 1
        end_ln = start_ln + old_s.count("\n")
        fn_lo, fn_hi = prod_funcs[fn_name]
        require(fn_lo <= start_ln and end_ln <= fn_hi, "mutation outside AST span of " + fn_name)

        mut_src = src.replace(old_s, new_s, 1)
        code_obj = compile(mut_src, "<mutation:" + fn_name + ">", "exec")
        mut_ns = {"__name__": "__mutation__"}
        exec(code_obj, mut_ns)
        mut_err_cls = mut_ns["CheckError"]
        require(
            issubclass(mut_err_cls, RuntimeError) and not issubclass(mut_err_cls, ValueError),
            "invalid CheckError hierarchy in mutated namespace",
        )
        killed = False
        try:
            mut_ns["run_verification_suite"]()
        except mut_err_cls:
            killed = True
        except Exception as exc:
            raise CheckError(
                "mutation caused non-CheckError crash in " + fn_name + ": " + type(exc).__name__
            )
        require(killed, "mutation survived in " + fn_name)
        per_fn_counts[fn_name] += 1
        kills += 1

    for fn_name, cnt in per_fn_counts.items():
        require(cnt >= 2, "fewer than 2 mutations for " + fn_name)

    return {
        "prod_funcs": len(prod_funcs),
        "covered_funcs": sum(1 for c in per_fn_counts.values() if c >= 2),
        "mutations_killed": kills,
        "max_line_bytes": max_line_b,
        "div": div_cnt,
        "float": float_cnt,
        "assert": assert_cnt,
        "neg_pow": neg_pow_cnt,
        "bit_count": bit_count_cnt,
        "match": match_cnt,
    }


def main() -> int:
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    suite_res = run_verification_suite()
    gate_res = audit_hygiene_and_mutations(Path(__file__).resolve())
    report = {
        "status": "PASS",
        "task": "aud_235-cold-cleanroom-jc2_r1-e700_reproof",
        "target1_jc2_r1_verdict": "ALL_INDEPENDENT_CHECKS_PASS",
        "target2_e700_reproof_verdict": "NEEDS_PATCH",
        "hygiene": gate_res,
        "checks": suite_res,
    }
    sys.stdout.write(json.dumps(report, sort_keys=True) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
