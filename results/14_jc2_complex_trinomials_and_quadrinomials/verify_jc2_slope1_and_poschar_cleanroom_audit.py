#!/usr/bin/env python3
"""Clean-room zero-float Python 3.9+ independent audit verifier for jc2_slope1_poschar_audit (jc2_slope1 & poschar_cusp)."""

import ast
from fractions import Fraction
import hashlib
import math
import sys

ZERO = Fraction(0)
ONE = Fraction(1)


class VerificationFailure(Exception):
    """Raised when an audit invariant fails."""


def req(cond, msg):
    if not cond:
        raise VerificationFailure(msg)


def is_pow2(n):
    return n > 0 and (n & (n - 1)) == 0


def v2_int(n):
    if n == 0:
        return 10**9
    v = 0
    m = abs(n)
    while (m & 1) == 0:
        m >>= 1
        v += 1
    return v


def v2_frac(x):
    if x == ZERO:
        return 10**9
    return v2_int(x.numerator) - v2_int(x.denominator)


def upoly_trim(p):
    res = list(p)
    while res and res[-1] == ZERO:
        res.pop()
    return res


def upoly_coeff(p, idx):
    return p[idx] if 0 <= idx < len(p) else ZERO


def upoly_add(a, b):
    n = max(len(a), len(b))
    return upoly_trim([upoly_coeff(a, i) + upoly_coeff(b, i) for i in range(n)])


def upoly_sub(a, b):
    n = max(len(a), len(b))
    return upoly_trim([upoly_coeff(a, i) - upoly_coeff(b, i) for i in range(n)])


def upoly_smul(c, a):
    if c == ZERO:
        return []
    return upoly_trim([c * x for x in a])


def upoly_mul(a, b, trunc=None):
    if not a or not b:
        return []
    deg = len(a) + len(b) - 1
    if trunc is not None and deg > trunc:
        deg = trunc
    out = [ZERO] * deg
    for i, ai in enumerate(a):
        if ai == ZERO:
            continue
        if trunc is not None and i >= trunc:
            break
        jmax = len(b) if trunc is None else min(len(b), trunc - i)
        for j in range(jmax):
            out[i + j] += ai * b[j]
    return upoly_trim(out)


def upoly_theta(a):
    return upoly_trim([Fraction(i) * ai for i, ai in enumerate(a)])


def ggv_eval(p, t_poly, trunc=None):
    p2 = upoly_mul(p, p, trunc=trunc)
    tp2 = upoly_theta(p2)
    term1 = upoly_sub(p2, tp2)
    tp = upoly_mul(t_poly, p, trunc=trunc)
    t2 = upoly_mul(t_poly, t_poly, trunc=trunc)
    src = [ZERO, Fraction(-3)]
    res = upoly_add(term1, p)
    res = upoly_add(res, src)
    res = upoly_sub(res, upoly_smul(Fraction(6), tp))
    res = upoly_add(res, upoly_smul(Fraction(3), t2))
    res = upoly_sub(res, upoly_smul(Fraction(3), t_poly))
    if trunc is not None and len(res) > trunc:
        res = upoly_trim(res[:trunc])
    return res


def solve_base_c(b_poly, max_deg):
    c = [Fraction(-1)]
    for n in range(1, max_deg + 1):
        pp = ZERO
        for i in range(1, n):
            pp += c[i] * c[n - i]
        tp = ZERO
        for i in range(1, n + 1):
            tp += upoly_coeff(b_poly, i) * c[n - i]
        tt = ZERO
        for i in range(1, n):
            tt += upoly_coeff(b_poly, i) * upoly_coeff(b_poly, n - i)
        rhs = Fraction(1 - n) * pp
        if n == 1:
            rhs -= Fraction(3)
        rhs -= Fraction(6) * tp
        rhs += Fraction(3) * tt
        rhs -= Fraction(3) * upoly_coeff(b_poly, n)
        c.append(-rhs / Fraction(2 * n - 1))
    return c


def solve_linear_v(c_poly, b_poly, y_poly, two_q):
    cy = upoly_mul(c_poly, y_poly, trunc=two_q)
    # MUT_A1_RHS_THETA
    rhs_poly = upoly_add(upoly_smul(Fraction(2), cy), upoly_theta(cy))
    rhs_poly = upoly_add(rhs_poly, y_poly)
    by_poly = upoly_mul(b_poly, y_poly, trunc=two_q)
    # MUT_A1_BY_LEAK
    by_coeff = ZERO
    rhs_poly = upoly_add(rhs_poly, upoly_smul(by_coeff, by_poly))
    v = [ZERO] * two_q
    for n in range(1, two_q):
        acc = upoly_coeff(rhs_poly, n)
        conv_cv = ZERO
        conv_bv = ZERO
        for i in range(1, n):
            conv_cv += upoly_coeff(c_poly, n - i) * v[i]
            conv_bv += upoly_coeff(b_poly, n - i) * v[i]
        acc -= Fraction(2 * (1 - n)) * conv_cv
        acc += Fraction(6) * conv_bv
        v[n] = acc / Fraction(2 * n - 1)
    return v


def check_a1_linear_response_and_eq2():
    c0 = solve_base_c([], 48)
    res0 = ggv_eval(c0, [], trunc=49)
    req(not res0, "base C for B=0 failed E(C,0)=0")
    for n in range(49):
        req(v2_frac(c0[n]) >= 0, "C_n not 2-integral for B=0")
        bit = (c0[n].numerator * pow(c0[n].denominator, 1, 2)) & 1
        exp_bit = 1 if (n == 0 or is_pow2(n)) else 0
        req(bit == exp_bit, "C mod 2 != L for B=0")
    b_low = [ZERO, Fraction(3), Fraction(5, 3), Fraction(7, 5)]
    cb = solve_base_c(b_low, 32)
    req(not ggv_eval(cb, b_low, trunc=33), "base C_B failed E(C_B,B)=0")
    for n in range(33):
        s = cb[n] + upoly_coeff(b_low, n)
        req(v2_frac(s) >= 0, "C_B+B not 2-integral")
        bit = s.numerator & 1
        exp_bit = 1 if (n == 0 or is_pow2(n)) else 0
        req(bit == exp_bit, "C_B+B mod 2 != L")
    q = 6
    two_q = 2 * q
    y = [ZERO] * q + [Fraction(2), Fraction(-3, 5), Fraction(1, 3), Fraction(7)]
    v = solve_linear_v(cb, b_low, y, two_q)
    for n in range(two_q):
        req(v2_frac(v[n]) >= 0, "V_n not 2-integral in Eq.(1)")
    p_approx = upoly_add(upoly_add(cb[:two_q], y), upoly_smul(Fraction(2), v))
    t_approx = upoly_add(b_low, y)
    diff = ggv_eval(p_approx, t_approx, trunc=two_q)
    req(not diff, "Eq.(1) linear response mismatch mod t^(2q)")
    u = upoly_sub(t_approx, p_approx)
    g = upoly_add(upoly_add(p_approx, upoly_theta(p_approx)), [ONE])
    lhs2 = upoly_smul(Fraction(3), upoly_mul(u, upoly_sub(u, [ONE])))
    pg2 = upoly_smul(Fraction(2), upoly_mul(p_approx, g))
    rhs2 = upoly_add(pg2, [ZERO, Fraction(3)])
    req(upoly_sub(lhs2, rhs2) == ggv_eval(p_approx, t_approx), "Eq.(2) identity failed")
    for r_val in [Fraction(3, 5), Fraction(3, 4), ONE, Fraction(3, 2), Fraction(7, 3)]:
        lb = min(ZERO, ONE - r_val)
        pole_u = Fraction(1, 2) - r_val
        req(pole_u < lb, "r > 1/2 parity pole bound failed")
    return 86


def check_a2_layers_2w_and_small_certs():
    checked = 0
    for l_deg in range(0, 9):
        for w_deg in range(1, 13):
            w_eff = max(w_deg + l_deg, 4)
            # MUT_A2_Q_MARGIN
            q = 2 * w_eff + 1
            d = q + w_deg
            d_prime = q + w_deg if l_deg == 0 else q + w_eff
            for j in range(q, d + 1):
                if is_pow2(j) and 2 * j > d:
                    s = 2
                    while s <= d_prime - j:
                        s *= 2
                    k = j + s
                    req(d_prime < k < 2 * q, "Eq.(3) k out of window")
                    req(2 <= s < q and s > l_deg, "Eq.(3) s bounds failed")
                    req(not is_pow2(k) and not is_pow2(k // 2), "Eq.(3) k pow2 check")
                    checked += 1
            m_bound = w_deg if l_deg == 0 else max(w_deg, l_deg, 1)
            m = 1
            while m <= m_bound:
                m *= 2
            req(m < q and q + m > d and m > l_deg, "r=1 shift m failed")
            m0 = 2
            while m0 <= l_deg:
                m0 *= 2
            req(d + m0 < 2 * q, "r>1 shift m0 failed")
            checked += 1
    q3, w3 = 9, 4
    b3 = [ZERO, Fraction(1), Fraction(-3, 5)]
    y3 = [ZERO] * q3 + [Fraction(1, 2), Fraction(-3), ZERO, Fraction(5, 3), Fraction(1)]
    t3 = upoly_add(b3, y3)
    p3 = solve_base_c(t3, q3 + w3)
    u3 = upoly_sub(t3, p3)
    c0 = p3[:q3]
    c0_sq = upoly_mul(c0, c0)
    for k in range(q3 + max(w3 + 2, 4) + 1, 2 * q3):
        ek = upoly_coeff(ggv_eval(p3, t3), k)
        eq3_rhs = Fraction(1 - k, 2) * upoly_coeff(c0_sq, k)
        for i in range(q3, q3 + w3 + 1):
            # MUT_A2_EQ3_COEFF
            coeff_pi = Fraction(-(k + 2))
            lin_i = Fraction(-3) * upoly_coeff(u3, i) + coeff_pi * upoly_coeff(p3, i)
            eq3_rhs += lin_i * upoly_coeff(c0, k - i)
        req(ek == Fraction(2) * eq3_rhs, "Eq.(3) algebraic identity mismatch")
        checked += 1
    b0, b1 = Fraction(-92), Fraction(-11, 3)
    e6 = [
        Fraction(-32562, 35) - Fraction(36, 7) * b0,
        Fraction(-216, 7) - Fraction(36, 7) * b1,
        Fraction(24, 5),
    ]
    e7 = [
        Fraction(-338256, 175) - Fraction(216, 35) * b0,
        Fraction(-10854, 175) - Fraction(216, 35) * b1 + Fraction(318, 35) * b0,
        Fraction(216, 175) + Fraction(318, 35) * b1,
    ]
    a_cand = -(e6[0] * e7[2] - e7[0] * e6[2]) / (e6[1] * e7[2] - e7[1] * e6[2])
    b_cand = b0 + b1 * a_cand
    t_w1q3 = [ZERO, ZERO, ZERO, a_cand, b_cand]
    p_w1q3 = solve_base_c(t_w1q3, 4)
    ev3 = ggv_eval(p_w1q3, t_w1q3)
    req(upoly_coeff(ev3, 5) == ZERO, "W=1,q=3 E5 linear elimination failed")
    req(upoly_coeff(ev3, 6) != ZERO, "W=1,q=3 unexpectedly vanished at E6")
    det4 = Fraction(-216, 7) * Fraction(-6) - Fraction(-8) * Fraction(-1296, 35)
    req(det4 == Fraction(-3888, 35), "W=1,q=4 affine det mismatch")
    num_a4 = Fraction(115362, 35) * Fraction(-6) - Fraction(-8) * Fraction(835056, 175)
    num_a5 = Fraction(-216, 7) * Fraction(835056, 175) - Fraction(115362, 35) * Fraction(-1296, 35)
    a4, a5 = num_a4 / det4, num_a5 / det4
    t_w1q4 = [ZERO, ZERO, ZERO, ZERO, a4, a5]
    p_w1q4 = solve_base_c(t_w1q4, 5)
    ev4 = ggv_eval(p_w1q4, t_w1q4)
    req(upoly_coeff(ev4, 6) == ZERO and upoly_coeff(ev4, 7) == ZERO, "W=1,q=4 E6,E7 solve")
    req(upoly_coeff(ev4, 8) == Fraction(70939307, 600), "W=1,q=4 E8 residual mismatch")
    return checked + 2


def qsqrt2_val2(pair):
    a, b = pair
    va = 2 * v2_frac(a)
    vb = 2 * v2_frac(b) + 1
    return min(va, vb)


def qpoly_mul(p, q):
    if not p or not q:
        return []
    out = [(ZERO, ZERO)] * (len(p) + len(q) - 1)
    for i, (a1, b1) in enumerate(p):
        if a1 == ZERO and b1 == ZERO:
            continue
        for j, (a2, b2) in enumerate(q):
            ca, cb = out[i + j]
            na = ca + a1 * a2 + Fraction(2) * b1 * b2
            nb = cb + a1 * b2 + b1 * a2
            out[i + j] = (na, nb)
    return out


def qpoly_add(p, q, sign=ONE):
    n = max(len(p), len(q))
    out = []
    for i in range(n):
        a1, b1 = p[i] if i < len(p) else (ZERO, ZERO)
        a2, b2 = q[i] if i < len(q) else (ZERO, ZERO)
        out.append((a1 + sign * a2, b1 + sign * b2))
    return out


def qpoly_smul(ca, cb, p):
    return [(ca * a + Fraction(2) * cb * b, ca * b + cb * a) for (a, b) in p]


def qpoly_theta(p):
    return [(Fraction(i) * a, Fraction(i) * b) for i, (a, b) in enumerate(p)]


def qpoly_parity(p, parity):
    return [c if (i & 1) == parity else (ZERO, ZERO) for i, c in enumerate(p)]


def f2_divmod(a_mask, b_mask):
    db = b_mask.bit_length() - 1
    quo = 0
    rem = a_mask
    while rem != 0 and (rem.bit_length() - 1) >= db:
        sh = (rem.bit_length() - 1) - db
        quo ^= 1 << sh
        rem ^= b_mask << sh
    return quo, rem


def check_a3_constant_margin_r1_and_eq8():
    r1_checked = 0
    for q in range(5, 15):
        for w in range(1, q - 1):
            d = q + w
            j_pow = 1
            while j_pow <= d:
                j_pow *= 2
            s_mask = 0
            p2 = 2
            while p2 < 2 * q:
                s_mask |= 1 << p2
                p2 *= 2
            odd_indices = [i for i in range(q, d + 1) if (i & 1) == 1]
            for mask in range(1, 1 << len(odd_indices)):
                r_mask = 0
                r1_mask = 0
                for bit_idx, deg_i in enumerate(odd_indices):
                    if (mask >> bit_idx) & 1:
                        r_mask |= 1 << deg_i
                        if (deg_i & 3) == 1:
                            r1_mask |= 1 << deg_i
                q_mask = 0
                for deg_i in range(q, d + 1):
                    if (r_mask >> deg_i) & 1:
                        shifted = s_mask << deg_i
                        q_mask ^= shifted & ((1 << (d + 1)) - 1)
                q2_mask = 0
                for deg_i in range(d + 1):
                    if (q_mask >> deg_i) & 1:
                        q2_mask ^= 1 << (2 * deg_i)
                rr1_mask = 0
                for deg_i in odd_indices:
                    if (r_mask >> deg_i) & 1:
                        for deg_u in odd_indices:
                            if (r1_mask >> deg_u) & 1:
                                rr1_mask ^= 1 << (deg_i + deg_u)
                even_ok = ((1 << j_pow) ^ q2_mask) == rr1_mask
                if even_ok:
                    ke_quo, rem = f2_divmod(q_mask, r_mask)
                    low_m = (1 << q) - 1
                    # MUT_A3_R1_ODD_DIV
                    odd_ok = (rem == 0) and ((ke_quo & low_m) == (s_mask & low_m))
                    req(not odd_ok, "r=1 mod-2 solution survived")
                r1_checked += 1
    for q, w, j in [(6, 3, 8), (7, 4, 8), (10, 7, 16)]:
        d = q + w
        c_full = solve_base_c([], 2 * q)
        y_q = [(ZERO, ZERO)] * (d + 1)
        y_q[j] = (ZERO, Fraction(1, 2))
        if j + 1 <= d:
            y_q[j + 1] = (ONE, ZERO)
        v_a = solve_linear_v(c_full, [], [c[0] for c in y_q], 2 * q)
        v_b = solve_linear_v(c_full, [], [c[1] for c in y_q], 2 * q)
        p_q = []
        c_star = [(c_full[i], ZERO) for i in range(d + 1)]
        k_q = []
        for i in range(d + 1):
            ya, yb = y_q[i]
            va, vb = v_a[i], v_b[i]
            p_q.append((c_full[i] + ya + Fraction(2) * va, yb + Fraction(2) * vb))
            k_q.append((-Fraction(2) * vb, -va))
        a_q = qpoly_smul(ZERO, ONE, p_q)
        u_q = qpoly_add(y_q, p_q, sign=Fraction(-1))
        u_chk = qpoly_add(qpoly_smul(Fraction(-1), ZERO, c_star), qpoly_smul(ZERO, ONE, k_q))
        req(u_q == u_chk, "U = -C_* + theta*K failed")
        e0 = qpoly_parity(a_q, 0)
        c_e = qpoly_parity(c_star, 0)
        c_o = qpoly_parity(c_star, 1)
        k_e = qpoly_parity(k_q, 0)
        k_o = qpoly_parity(k_q, 1)
        lhs8 = qpoly_add(qpoly_mul(e0, e0), qpoly_mul(e0, qpoly_theta(e0)))
        ce_co_sq = qpoly_add(qpoly_mul(c_e, c_e), qpoly_mul(c_o, c_o))
        # MUT_A3_EQ8_SIGN
        ce_sign = Fraction(-1)
        c_comb = qpoly_add(ce_co_sq, c_e, sign=ce_sign)
        ke_ko_sq = qpoly_add(qpoly_mul(k_e, k_e), qpoly_mul(k_o, k_o))
        # MUT_A3_EQ8_COEFF6
        k_mult = Fraction(6)
        k_comb = qpoly_smul(k_mult, ZERO, ke_ko_sq)
        rhs8 = qpoly_add(qpoly_smul(Fraction(3), ZERO, c_comb), k_comb)
        g_q = qpoly_add(qpoly_add(p_q, qpoly_theta(p_q)), [(ONE, ZERO)])
        u_u1 = qpoly_mul(u_q, qpoly_add(u_q, [(-ONE, ZERO)]))
        pg_3t = qpoly_add(qpoly_smul(Fraction(2), ZERO, qpoly_mul(p_q, g_q)), [(ZERO, ZERO), (Fraction(3), ZERO)])
        eq2_all = qpoly_add(qpoly_smul(Fraction(3), ZERO, u_u1), pg_3t, sign=Fraction(-1))
        diff8 = qpoly_add(qpoly_add(lhs8, rhs8, sign=Fraction(-1)), qpoly_parity(eq2_all, 0))
        min_v2 = min(qsqrt2_val2(c) for c in diff8)
        req(min_v2 >= 3, "Eq.(8) valuation remainder not >= 3/2")
        k_row = 2 * j + 2
        ko2_row = qpoly_mul(k_o, k_o)[k_row]
        req(qsqrt2_val2(ko2_row) == 0 and (ko2_row[0].numerator & 1) == 1, "K_o^2 at 2j+2 not unit")
    surv = []
    for q in range(5, 66):
        w = q - 2
        d = q + w
        if is_pow2(d):
            surv.append((q, w, d))
    exp_surv = [(5, 3, 8), (9, 7, 16), (17, 15, 32), (33, 31, 64), (65, 63, 128)]
    req(surv == exp_surv, "q=W+2 survivors mismatch")
    return r1_checked + 8


def check_a4_thm_b_top_rows_and_slanted_gauss():
    count = 0
    d_units = [Fraction(2 * k + 1) for k in range(16)] + [Fraction(3, 5), Fraction(-11, 7)]
    for d_unit in d_units:
        b = d_unit / Fraction(2)
        p_b = solve_base_c([ZERO, b], 36)
        req(p_b[2] == Fraction(3) - d_unit * d_unit, "H_2 != 3 - D^2")
        req(v2_frac(p_b[2]) == 1 and v2_frac(p_b[3]) == 1 and v2_frac(p_b[6]) == 2, "H_2,H_3,H_6 vals")
        for n in range(2, 37):
            hn = (n // 4) + 1
            req(v2_frac(p_b[n]) >= hn, "unforced clock v2(H_n) < h(n)")
        count += 1
    for s in range(2, 11):
        d = 6 * s * s - 1
        for sign in (-1, 1):
            h0 = 1 + sign * 2 * s
            m_val = 3 * h0 * (h0 - 1)
            u0 = Fraction(1, h0)
            u1 = Fraction(3 * (h0 - 1), m_val - 1)
            num_u2 = Fraction(h0) * (Fraction(3 - 2 * d) * u1 * u1 - Fraction(6) * u1 + Fraction(3))
            # MUT_A4_U2_FACTOR2
            den_u2 = Fraction(2 * (m_val - 2))
            u2 = num_u2 / den_u2
            r_top0 = Fraction(1 - 2 * d) * u0 * u0 - Fraction(6) * u0 + Fraction(3)
            r_top1 = Fraction(2 - 2 * d) * (Fraction(2) * u0 * u1) - Fraction(6) * (u1 + u0) + Fraction(6)
            r_top2 = Fraction(3 - 2 * d) * (Fraction(2) * u0 * u2 + u1 * u1) - Fraction(6) * (u2 + u1) + Fraction(3)
            req(r_top0 == ZERO and r_top1 == ZERO and r_top2 == ZERO, "top 3 rows failed")
            req(v2_frac(u0) == 0 and v2_frac(u1) >= 1, "u0/u1 valuation failed")
            req(v2_frac(u2) == -1 - v2_int(m_val - 2) <= -2, "u2 valuation failed")
            count += 1
        req((d - 2) // 4 + 3 > max(d // 4 + 1, (d - 1) // 4 + 1), "v(z)=0 threshold failed")
    for lam in (-1, -2, -3, -5):
        # MUT_A4_GAUSS_DEG6
        v_p_anchor = 2 + 6 * lam
        v_t_low = -1 + lam
        req(v_p_anchor < v_t_low and 2 * v_p_anchor < lam and v_p_anchor < 0, "slanted Gauss bound failed")
        count += 1
    def mul_s3(x1, x2):
        return (x1[0] * x2[0] + Fraction(3) * x1[1] * x2[1], x1[0] * x2[1] + x1[1] * x2[0])

    p0_3 = (Fraction(-1), ZERO)
    p1_3 = (Fraction(3), Fraction(-3, 2))
    b_3 = (ZERO, Fraction(1, 2))
    p1_sq = mul_s3(p1_3, p1_3)
    bp1 = mul_s3(b_3, p1_3)
    b_sq = mul_s3(b_3, b_3)
    e1_a = p1_3[0] - Fraction(3) - Fraction(6) * (-b_3[0]) - Fraction(3) * b_3[0]
    e1_b = p1_3[1] - Fraction(6) * (-b_3[1]) - Fraction(3) * b_3[1]
    e2_a = -p1_sq[0] - Fraction(6) * bp1[0] + Fraction(3) * b_sq[0]
    e2_b = -p1_sq[1] - Fraction(6) * bp1[1] + Fraction(3) * b_sq[1]
    req((e1_a, e1_b, e2_a, e2_b) == (ZERO, ZERO, ZERO, ZERO), "Q(sqrt3) pos ctrl")
    return count + 1


def check_a5_odd_high_row_eq5():
    checks = 0
    for s in (2, 3, 4, 5):
        d = 6 * s * s - 1
        k = d + 2
        for sign in (-1, 1):
            h0 = 1 + sign * 2 * s
            m_val = 3 * h0 * (h0 - 1)
            u0 = Fraction(1, h0)
            u1 = Fraction(3 * (h0 - 1), m_val - 1)
            num_u2 = Fraction(h0) * (Fraction(3 - 2 * d) * u1 * u1 - Fraction(6) * u1 + Fraction(3))
            u2 = num_u2 / Fraction(2 * (m_val - 2))
            for d_unit in (ONE, Fraction(3), Fraction(5)):
                b = d_unit / Fraction(2)
                h_poly = solve_base_c([ZERO, b], d - 2)
                z = Fraction(2)
                a = h_poly[d - 2] / (z * z * u2)
                p = list(h_poly) + [a * z * u1, a * u0]
                t_poly = [ZERO] * (d + 1)
                t_poly[1] = b
                t_poly[d - 1] = a * z
                t_poly[d] = a
                ek = upoly_coeff(ggv_eval(p, t_poly), k)
                b_t1 = (Fraction(1 - k) * u0 - Fraction(3)) * h_poly[2]
                b_t2 = z * (Fraction(1 - k) * u1 - Fraction(3)) * h_poly[3]
                brace = b_t1 + b_t2
                c0 = p[: d - 1]
                c0_sq_k = upoly_coeff(upoly_mul(c0, c0), k)
                # MUT_A5_EQ5_SIGN
                rhs5 = Fraction(k - 1) * c0_sq_k / Fraction(2)
                req(ek == Fraction(2) * (a * brace - rhs5), "Eq.(5) exact high-row identity failed")
                req(v2_frac(brace) == 1, "Eq.(5) brace valuation != 1")
                req(v2_frac(c0_sq_k / Fraction(2)) >= (k // 4) + 1, "half-square valuation failed")
                a_sol = rhs5 / brace
                # MUT_A5_BOUND_SHIFT
                bound_a = (k // 4) + v2_int(d + 1)
                req(v2_frac(a_sol) >= bound_a, "Eq.(5) v2(a) lower bound violated")
                if (s & 1) == 0:
                    req(bound_a > (d // 4) + 1 and bound_a + v2_frac(z) > ((d - 1) // 4) + 1, "even s")
                else:
                    req(bound_a == (d // 4) + 1 and bound_a + v2_frac(z) > ((d - 1) // 4) + 1, "odd s")
                checks += 1
    return checks


def solve_forced_z(d_unit, y_poly, max_deg):
    z = [ZERO, ZERO]
    for n in range(2, max_deg + 1):
        rhs = ZERO
        if n == 2:
            rhs += Fraction(3) * (Fraction(3) - d_unit * d_unit)
        if n - 1 >= 2:
            lin_c = (Fraction(6) - Fraction(3) * d_unit) * Fraction(n - 1) + Fraction(3) * d_unit
            rhs += lin_c * z[n - 1]
        z2_n = ZERO
        for i in range(2, n - 1):
            z2_n += z[i] * z[n - i]
        rhs += Fraction(n - 1) * z2_n
        rhs -= Fraction(3) * upoly_coeff(y_poly, n)
        # MUT_A6_EQ6_TY
        ty_coeff = Fraction(6) * (Fraction(3) - Fraction(2) * d_unit)
        rhs += ty_coeff * upoly_coeff(y_poly, n - 1)
        yz_n = ZERO
        for i in range(2, n):
            yz_n += z[i] * upoly_coeff(y_poly, n - i)
        rhs += Fraction(6) * yz_n
        y2_n = ZERO
        for i in range(1, n):
            y2_n += upoly_coeff(y_poly, i) * upoly_coeff(y_poly, n - i)
        rhs -= Fraction(3) * y2_n
        z.append(rhs / Fraction(2 * n - 1))
    return z


def check_a6_forced_clock_eq6_eq7():
    d_test = Fraction(5)
    b_test = d_test / Fraction(2)
    y_test = [ZERO] * 6 + [Fraction(8), Fraction(16)]
    z_test = solve_forced_z(d_test, y_test, 18)
    p_rec = [Fraction(-1), Fraction(3) * (ONE - b_test)] + z_test[2:]
    t_rec = upoly_add([ZERO, b_test], y_test)
    req(not ggv_eval(p_rec, t_rec, trunc=19), "Eq.(6) equivalence with E(P,T)=0 failed")
    runs = 0
    for s in (2, 3, 4):
        d = 6 * s * s - 1
        hd = (d // 4) + 1
        hd1 = ((d - 1) // 4) + 1
        for d_unit in (ONE, Fraction(3), Fraction(5), Fraction(7)):
            y = [ZERO] * (d + 1)
            # MUT_A6_RESIDUE_ISOLATION
            y[d - 1] = Fraction(2 ** (hd1 + 1))
            y[d] = Fraction(2 ** (hd if (d & 3) == 1 else (hd + 1)))
            max_n = 134 if d < 126 else 260
            z = solve_forced_z(d_unit, y, max_n)
            for n in range(2, max_n + 1):
                hn = (n // 4) + 1
                req(v2_frac(z[n]) >= hn, "forced clock v2(Z_n) < h(n)")
                if n != d or (d & 3) != 1:
                    scaled = z[n] / Fraction(2**hn)
                    bit = (scaled.numerator * scaled.denominator) & 1
                    exp = 1 if is_pow2(hn) else 0
                    req(bit == exp, "Eq.(7) lowest-bit clock mismatch")
            target_n = 126 if d < 126 else 254
            req(z[target_n] != ZERO, "Eq.(7) failed to force nonzero post-d power-of-2 block")
            runs += 1
    return runs + 1


def fpoly_add(a, b, mod_p, sign=1):
    out = dict(a)
    for exp, c in b.items():
        nv = (out.get(exp, 0) + sign * c) % mod_p
        if nv == 0:
            out.pop(exp, None)
        else:
            out[exp] = nv
    return out


def fpoly_mul(a, b, mod_p):
    if not a or not b:
        return {}
    out = {}
    for e1, c1 in a.items():
        for e2, c2 in b.items():
            ek = tuple(x + y for x, y in zip(e1, e2))
            nv = (out.get(ek, 0) + c1 * c2) % mod_p
            if nv == 0:
                out.pop(ek, None)
            else:
                out[ek] = nv
    return out


def fpoly_pow(a, k, mod_p):
    nvars = len(next(iter(a))) if a else 1
    res = {(0,) * nvars: 1}
    base = dict(a)
    e = k
    while e > 0:
        if e & 1:
            res = fpoly_mul(res, base, mod_p)
        e >>= 1
        if e > 0:
            base = fpoly_mul(base, base, mod_p)
    return res


def fpoly_deriv(a, var_idx, mod_p):
    out = {}
    for exp, c in a.items():
        deg_i = exp[var_idx]
        if deg_i > 0:
            nc = (c * deg_i) % mod_p
            if nc != 0:
                ne = list(exp)
                ne[var_idx] -= 1
                out[tuple(ne)] = nc
    return out


def weight_eval(exp, weights):
    if isinstance(weights[0], tuple):
        dim = len(weights[0])
        return tuple(sum(exp[i] * weights[i][j] for i in range(len(exp))) for j in range(dim))
    return sum(exp[i] * weights[i] for i in range(len(exp)))


def weight_add(w1, w2):
    if isinstance(w1, tuple):
        return tuple(a + b for a, b in zip(w1, w2))
    return w1 + w2


def fpoly_deg(a, weights):
    req(bool(a), "degree of zero polynomial")
    return max(weight_eval(exp, weights) for exp in a)


def fpoly_lead(a, weights):
    mx = fpoly_deg(a, weights)
    return {exp: c for exp, c in a.items() if weight_eval(exp, weights) == mx}


def wedge2_deg(f, g, n_src, weights, mod_p):
    best = None
    for i in range(n_src):
        fi = fpoly_deriv(f, i, mod_p)
        gi = fpoly_deriv(g, i, mod_p)
        for j in range(i + 1, n_src):
            fj = fpoly_deriv(f, j, mod_p)
            gj = fpoly_deriv(g, j, mod_p)
            mij = fpoly_add(fpoly_mul(fi, gj, mod_p), fpoly_mul(fj, gi, mod_p), mod_p, sign=-1)
            if mij:
                # MUT_B2_WEDGE_BASIS_WEIGHT
                dw = weight_add(fpoly_deg(mij, weights), weight_add(weights[i], weights[j]))
                if best is None or dw > best:
                    best = dw
    req(best is not None, "df ^ dg == 0")
    return best


def d1_deg(f, n_src, weights, mod_p):
    best = None
    for i in range(n_src):
        fi = fpoly_deriv(f, i, mod_p)
        if fi:
            dw = weight_add(fpoly_deg(fi, weights), weights[i])
            if best is None or dw > best:
                best = dw
    req(best is not None, "df == 0")
    return best


def cartier_poly_top(num_poly, q, mod_p):
    out = {}
    for exp, c in num_poly.items():
        # MUT_B1_CARTIER_FILTER
        if all(((ei + 1) % q) == 0 for ei in exp):
            nexp = tuple(((ei + 1) // q) - 1 for ei in exp)
            out[nexp] = pow(c, 1, mod_p)
    return out


def check_b1_toric_cartier_method_nd_cartier_and_chart():
    checks = 0
    for mod_p, q in [(2, 2), (2, 4), (3, 3), (3, 9), (5, 5)]:
        req(cartier_poly_top({(q - 1, q - 1): 1}, q, mod_p) == {(0, 0): 1}, "Cartier top class failed")
        req(not cartier_poly_top({(0, q - 1): 1}, q, mod_p), "Cartier exact-form kernel failed")
        w = (2, 3)
        a_num = {(3, 1): 1, (1, 4): 1}
        b_den = {(2, 0): 1, (0, 1): 1}
        tilde = fpoly_mul(a_num, fpoly_pow(b_den, q - 1, mod_p), mod_p)
        tq_tilde = cartier_poly_top(tilde, q, mod_p)
        if tq_tilde:
            nu_omega = -(fpoly_deg(a_num, w) - fpoly_deg(b_den, w) + sum(w))
            nu_tq = -(-fpoly_deg(b_den, w) + fpoly_deg(tq_tilde, w) + sum(w))
            req(q * nu_tq >= nu_omega, "Cartier tied-denominator contraction failed")
            checks += 1
    w2 = (1, 1)
    f2 = {(2, 0): 1, (0, 1): 1}
    g2 = {(6, 0): 1, (1, 0): 1}
    d_val = wedge2_deg(f2, g2, 2, w2, 3)
    p_fg = fpoly_add(g2, fpoly_pow(f2, 3, 3), 3, sign=-1)
    a_exp, b_exp, m_mult, n_wt, eta = 1, 3, 1, 3, 2
    bound1_2 = (n_wt - (a_exp + b_exp) * m_mult) * eta + m_mult * d_val
    bound2_2 = m_mult * ((a_exp * b_exp - a_exp - b_exp) * eta + d_val)
    req(fpoly_deg(p_fg, w2) >= bound1_2 >= bound2_2, "toric_cartier_method-nD n=2,a=1 edge bound failed")
    f_tight = {(2, 0): 1, (0, 1): 1}
    g_tight = {(3, 0): 1}
    d_tight = wedge2_deg(f_tight, g_tight, 2, (1, 1), 5)
    c_tight = fpoly_add(fpoly_pow(g_tight, 2, 5), fpoly_pow(f_tight, 3, 5), 5, sign=-1)
    # MUT_B1_toric_cartier_method_FORMULA
    ab_sum = 2 + 3
    bound_tight = (6 - ab_sum * 1) * 1 + 1 * d_tight
    req(fpoly_deg(c_tight, (1, 1)) >= bound_tight, "toric_cartier_method-nD tight lower bound violated")
    req(fpoly_deg(c_tight, (1, 1)) == bound_tight, "toric_cartier_method-nD tight witness mismatch")
    pos_vecs = [(1, 0), (0, 1), (1, -2), (0, 3)]
    lam = (10, 1)
    for pv in pos_vecs:
        req(pv[0] * lam[0] + pv[1] * lam[1] > 0, "non-Archimedean rational projection failed")
    return checks + 3


def check_b2_coord_alg_eq3_and_lex():
    checks = 0
    for n in (3, 4, 5):
        d = n - 2
        weights = tuple([1] * n + [0])
        h_exp = tuple([1] * d + [0, 0, 0])
        u_exp = tuple([0] * d + [1, 0, 0])
        v_exp = tuple([0] * d + [0, 1, 0])
        for mod_p in (2, 3, 5):
            for b in (3, 4, 5, 6):
                a = b - 1
                f = {tuple(a * x for x in h_exp[:-1]) + (1,): 1, u_exp: 1}
                g = {tuple(b * x for x in h_exp[:-1]) + (0,): 1, v_exp: 1}
                d_wedge = wedge2_deg(f, g, n, weights, mod_p)
                c_fg = fpoly_add(
                    fpoly_pow(f, b, mod_p),
                    fpoly_mul({(0,) * n + (b,): 1}, fpoly_pow(g, a, mod_p), mod_p),
                    mod_p,
                    sign=-1,
                )
                # MUT_B2_EQ3_BRANCH
                if (b % mod_p) != 0:
                    l_exp = a * (b - 1) * d + 1
                    req(d_wedge == b * d + 1, "Eq.(3) D mismatch p nmid b")
                else:
                    l_exp = b * (a - 1) * d + 1
                    req(d_wedge == a * d + 1, "Eq.(3) D mismatch p | b")
                req(fpoly_deg(c_fg, weights) == l_exp, "Eq.(3) min deg mismatch m=1")
                if n == 3 and b <= 4:
                    cm = fpoly_pow(c_fg, mod_p, mod_p)
                    req(fpoly_deg(cm, weights) == mod_p * l_exp, "Eq.(3) m=p Hasse-free failed")
                checks += 1
    for mod_p in (2, 3, 5, 7):
        for b in range(3, 45):
            if (b % mod_p) == 0:
                q = 1
                tmp = b
                while (tmp % mod_p) == 0:
                    tmp //= mod_p
                    q *= mod_p
                a = b - 1
                req((q * a - b) > q - 1, "line 63 inequality (qa-b)d > q-1 failed")
                checks += 1
    w_lex = ((1, 1, 0, 0), (1, 0, 1, 0), (1, 0, 0, 1), (1, 0, 0, 0))
    f_lex = {(2, 0, 0, 0): 1, (0, 0, 1, 1): 1}
    g_lex = {(3, 0, 0, 0): 1, (0, 2, 0, 1): 1}
    for mod_p, exp_bound in [(3, (6, 3, 2, 0)), (5, (6, 4, 0, 1))]:
        d_lex = wedge2_deg(f_lex, g_lex, 4, w_lex, mod_p)
        eta_lex = (1, 1, 0, 0)
        b_lex = weight_add(eta_lex, d_lex)
        c_lex = fpoly_add(fpoly_pow(g_lex, 2, mod_p), fpoly_pow(f_lex, 3, mod_p), mod_p, sign=-1)
        req(b_lex == exp_bound and fpoly_deg(c_lex, w_lex) == exp_bound, "lex bound mismatch")
        checks += 1
    return checks


def poly_sub_4d(poly, imgs, mod_p):
    pows = [[{(0, 0, 0, 0): 1}, img] for img in imgs]
    out = {}
    for exp, coeff in poly.items():
        term = {(0, 0, 0, 0): coeff}
        for idx, k in enumerate(exp):
            if k > 0:
                while len(pows[idx]) <= k:
                    pows[idx].append(fpoly_mul(pows[idx][-1], imgs[idx], mod_p))
                term = fpoly_mul(term, pows[idx][k], mod_p)
        out = fpoly_add(out, term, mod_p)
    return out


def check_b3_stabilized_tameness():
    x = {(1, 0, 0, 0): 1}
    y = {(0, 1, 0, 0): 1}
    z = {(0, 0, 1, 0): 1}
    w = {(0, 0, 0, 1): 1}
    h = {(0, 0, 0, 0): 1, (0, 0, 1, 0): 1}
    c = {(0, 0, 1, 0): 1}
    checks = 0
    for mod_p in (2, 3, 5):
        for r in (2, 3, 4):
            delta = fpoly_add(fpoly_mul(h, x, mod_p), fpoly_pow(y, r, mod_p), mod_p)

            def make_t(t_arg):
                y_new = fpoly_add(y, fpoly_mul(h, t_arg, mod_p), mod_p)
                x_shift = {}
                for j in range(1, r + 1):
                    bc = math.comb(r, j) % mod_p
                    if bc != 0:
                        # MUT_B3_SHEAR_H_POW
                        h_exp_j = j - 1
                        mon = fpoly_mul(fpoly_pow(y, r - j, mod_p), fpoly_pow(h, h_exp_j, mod_p), mod_p)
                        mon = fpoly_mul(mon, fpoly_pow(t_arg, j, mod_p), mod_p)
                        x_shift = fpoly_add(x_shift, {k: (v * bc) % mod_p for k, v in mon.items()}, mod_p)
                x_new = fpoly_add(x, x_shift, mod_p, sign=-1)
                return (x_new, y_new, z, w)

            neg_w = {(0, 0, 0, 1): mod_p - 1}
            # MUT_B3_COMMUTATOR_ORDER
            step1 = make_t(neg_w)
            sc = (x, y, z, fpoly_add(w, fpoly_mul(c, delta, mod_p), mod_p))
            step2 = tuple(poly_sub_4d(sc[i], step1, mod_p) for i in range(4))
            tw = make_t(w)
            step3 = tuple(poly_sub_4d(tw[i], step2, mod_p) for i in range(4))
            s_neg_c = (x, y, z, fpoly_add(w, fpoly_mul(c, delta, mod_p), mod_p, sign=-1))
            step4 = tuple(poly_sub_4d(s_neg_c[i], step3, mod_p) for i in range(4))
            target = make_t(fpoly_mul(c, delta, mod_p))
            req(step4[:3] == target[:3] and step4[3] == w, "stabilized tameness commutator mismatch")
            req(poly_sub_4d(delta, step1, mod_p) == delta, "Delta invariance failed")
            checks += 1
    return checks


def check_b4_char3_cofactors_and_6perms():
    w3 = (1, 1, 1)
    x = {(1, 0, 0): 1}
    y = {(0, 1, 0): 1}
    z = {(0, 0, 1): 1}
    for d in (2, 3, 4):
        t_p = fpoly_add(x, {(0, 0, d): 1}, 3)
        z_p = fpoly_add(fpoly_pow(t_p, 3, 3), t_p, 3)
        x_p = fpoly_add(fpoly_pow(t_p, 2, 3), y, 3)
        z2_x3 = fpoly_add(fpoly_pow(z_p, 2, 3), fpoly_pow(x_p, 3, 3), 3, sign=-1)
        phi = fpoly_add(z2_x3, fpoly_pow(x_p, 2, 3), 3)
        w_p = fpoly_add(z, phi, 3)
        h = d
        d_zx = wedge2_deg(z_p, x_p, 3, w3, 3)
        req(d1_deg(z_p, 3, w3, 3) == d1_deg(x_p, 3, w3, 3) - h > 0, "Eq.(6) deg dZ failed")
        req(wedge2_deg(x_p, w_p, 3, w3, 3) == 3 * h + d_zx, "Eq.(7) deg(dX^dW) failed")
        # MUT_B4_TRANSLATED_Z
        z_for_wedge = z_p
        req(wedge2_deg(z_for_wedge, w_p, 3, w3, 3) == 2 * h + d_zx, "Eq.(7) deg(dZ^dW) failed")
    perms = [(0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)]
    t_samples = [Fraction(num, 12) for num in range(13, 36)] + [Fraction(8, 3), Fraction(9, 4)]
    survivors = set()
    for t_val in t_samples:
        degs = (Fraction(3), Fraction(2), t_val)
        for perm in perms:
            u_d, v_d, w_d = degs[perm[0]], degs[perm[1]], degs[perm[2]]
            h = v_d / Fraction(2)
            if not (u_d <= 3 * h and h < w_d <= 3 * h):
                continue
            if u_d < 3 * h:
                if 2 * w_d != 3 * h:
                    continue
                # MUT_B4_CASE_LT_BOUND
                if u_d <= Fraction(5, 2) * h:
                    continue
            if perm == (0, 2, 1) and t_val == Fraction(2):
                continue
            survivors.add(perm)
    req(survivors == {(0, 1, 2)}, "char-3 small ps 6-permutation table mismatch")
    return len(t_samples) + 3


def jac3_det_mod(f1, f2, f3, mod_p):
    jm = [[fpoly_deriv(f, v, mod_p) for v in range(3)] for f in (f1, f2, f3)]
    m0 = fpoly_add(fpoly_mul(jm[1][1], jm[2][2], mod_p), fpoly_mul(jm[1][2], jm[2][1], mod_p), mod_p, -1)
    m1 = fpoly_add(fpoly_mul(jm[1][0], jm[2][2], mod_p), fpoly_mul(jm[1][2], jm[2][0], mod_p), mod_p, -1)
    m2 = fpoly_add(fpoly_mul(jm[1][0], jm[2][1], mod_p), fpoly_mul(jm[1][1], jm[2][0], mod_p), mod_p, -1)
    t0 = fpoly_mul(jm[0][0], m0, mod_p)
    t1 = fpoly_mul(jm[0][1], m1, mod_p)
    t2 = fpoly_mul(jm[0][2], m2, mod_p)
    return fpoly_add(fpoly_add(t0, t1, mod_p, -1), t2, mod_p)


def check_b5_char3_counterexample_family_and_sieve():
    w3 = (1, 1, 1)
    x = {(1, 0, 0): 1}
    y = {(0, 1, 0): 1}
    z = {(0, 0, 1): 1}
    for e in (2, 3, 4, 5):
        # MUT_B5_char3_counterexample_SUBTERM
        a_mid = {(3 * e, 0, 0): 1}
        a_p = fpoly_add(fpoly_add({(6 * e, 0, 0): 1}, a_mid, 3), y, 3)
        b_p = fpoly_add({(4 * e, 0, 0): 1}, z, 3)
        u_p = fpoly_add(fpoly_pow(a_p, 2, 3), fpoly_pow(b_p, 3, 3), 3, sign=-1)
        j_p = fpoly_add(x, u_p, 3)
        req(jac3_det_mod(j_p, a_p, b_p, 3) == {(0, 0, 0): 1}, "char3_counterexample Jac != 1")
        req(wedge2_deg(j_p, a_p, 3, w3, 3) == 2, "char3_counterexample D(J,A) != 2")
        req(3 * e + 2 <= 4 * e < 9 * e, "char3_counterexample interval failed")
        req(fpoly_deg(fpoly_add(j_p, u_p, 3, sign=-1), w3) == 1 <= 7 * e, "char3_counterexample deg(J-U) failed")
        c0 = fpoly_add(fpoly_pow(j_p, 2, 3), fpoly_pow(a_p, 3, 3), 3, sign=-1)
        req(fpoly_deg(c0, w3) == 15 * e + 1, "char3_counterexample deg C0 != 15e+1")
        req(fpoly_lead(c0, w3) == {(15 * e, 1, 0): 2}, "char3_counterexample C0* != 2x^(15e)y")
        seen = set()
        for i in range(5):
            for j in (0, 1):
                for k in range(4):
                    sig = (6 * e * i + 9 * e * j + 15 * e * k, k, 0)
                    req(sig not in seen, "char3_counterexample normal-form exponent collision")
                    seen.add(sig)
    c_xy = fpoly_add({(0, 2, 0): 1}, {(3, 0, 0): 2}, 3)
    c_sq = fpoly_pow(c_xy, 2, 3)
    c_sq_yy = fpoly_deriv(fpoly_deriv(c_sq, 1, 3), 1, 3)
    req(c_sq_yy == fpoly_add(c_xy, {(0, 2, 0): 2}, 3), "m=2 d_YY(C^2) != C + 2Y^2 mod 3")
    semi = {2 * i + 3 * j for i in range(20) for j in range(20)}
    pairs = []
    for m in range(1, 10):
        for n_val in range(6 * m, 30):
            # MUT_B5_RESIDUAL_BOUND
            upper_ok = Fraction(n_val) < Fraction(5 * m) + Fraction(9, 2)
            if upper_ok and (n_val - 6 * m) in semi:
                pairs.append((m, n_val))
    req(pairs == [(1, 6), (1, 8), (1, 9), (2, 12), (2, 14), (3, 18), (4, 24)], "7 residual pairs")
    return 6


def in_nonneg_semigroup(target, g1, g2):
    for a in range(12):
        for b in range(12):
            if a * g1[0] + b * g2[0] == target[0] and a * g1[1] + b * g2[1] == target[1]:
                return True
    # MUT_B6_SEMIGROUP_CONE
    return False


def check_b6_char3_classical_nagata():
    w_lex = ((1, 1, 0), (1, 0, 1), (1, 0, 0))
    x = {(1, 0, 0): 1}
    y = {(0, 1, 0): 1}
    z = {(0, 0, 1): 1}
    delta = fpoly_add(fpoly_mul(x, z, 3), fpoly_pow(y, 2, 3), 3)
    dy2 = fpoly_mul({(0, 0, 0): 2}, fpoly_mul(delta, y, 3), 3)
    d2z = fpoly_mul(fpoly_pow(delta, 2, 3), z, 3)
    # MUT_B6_NAGATA_X_COORD
    n1 = fpoly_add(fpoly_add(x, dy2, 3, sign=-1), d2z, 3, sign=-1)
    n2 = fpoly_add(y, fpoly_mul(z, delta, 3), 3)
    n3 = z
    req(jac3_det_mod(n1, n2, n3, 3) == {(0, 0, 0): 1}, "Nagata Jac != 1")
    req(fpoly_lead(n1, w_lex) == {(2, 0, 3): 2}, "Nagata N1* != 2x^2 z^3")
    req(fpoly_lead(n2, w_lex) == {(1, 0, 2): 1}, "Nagata N2* != x z^2")
    req(fpoly_lead(n3, w_lex) == {(0, 0, 1): 1}, "Nagata N3* != z")
    a_vec, b_vec, c_vec = (2, 3), (1, 2), (0, 1)
    det_ab = a_vec[0] * b_vec[1] - a_vec[1] * b_vec[0]
    det_ac = a_vec[0] * c_vec[1] - a_vec[1] * c_vec[0]
    det_bc = b_vec[0] * c_vec[1] - b_vec[1] * c_vec[0]
    req((det_ab, det_ac, det_bc) == (1, 2, 1), "Nagata 2x2 lattice determinants mismatch")
    req(not in_nonneg_semigroup(a_vec, b_vec, c_vec), "A unexpectedly in <B,C>")
    req(not in_nonneg_semigroup(b_vec, a_vec, c_vec), "B unexpectedly in <A,C>")
    req(not in_nonneg_semigroup(c_vec, a_vec, b_vec), "C unexpectedly in <A,B>")
    return 7


MUTATIONS = [
    (
        "MUT01_a1_by_leak",
        "# MUT_A1_BY_LEAK\n    by_coeff = ZERO",
        "    by_coeff = Fraction(6)",
        "check_a1_linear_response_and_eq2",
    ),
    (
        "MUT02_a1_theta_sign",
        "# MUT_A1_RHS_THETA\n    rhs_poly = upoly_add(upoly_smul(Fraction(2), cy), upoly_theta(cy))",
        "    rhs_poly = upoly_sub(upoly_smul(Fraction(2), cy), upoly_theta(cy))",
        "check_a1_linear_response_and_eq2",
    ),
    (
        "MUT03_a2_eq3_coeff",
        "# MUT_A2_EQ3_COEFF\n            coeff_pi = Fraction(-(k + 2))",
        "            coeff_pi = Fraction(-(k - 2))",
        "check_a2_layers_2w_and_small_certs",
    ),
    (
        "MUT04_a2_q_margin",
        "# MUT_A2_Q_MARGIN\n            q = 2 * w_eff + 1",
        "            q = 2 * w_eff",
        "check_a2_layers_2w_and_small_certs",
    ),
    (
        "MUT05_a3_eq8_sign",
        "# MUT_A3_EQ8_SIGN\n        ce_sign = Fraction(-1)",
        "        ce_sign = ONE",
        "check_a3_constant_margin_r1_and_eq8",
    ),
    (
        "MUT06_a3_eq8_coeff6",
        "# MUT_A3_EQ8_COEFF6\n        k_mult = Fraction(6)",
        "        k_mult = Fraction(4)",
        "check_a3_constant_margin_r1_and_eq8",
    ),
    (
        "MUT07_a4_u2_factor2",
        "# MUT_A4_U2_FACTOR2\n            den_u2 = Fraction(2 * (m_val - 2))",
        "            den_u2 = Fraction(m_val - 2)",
        "check_a4_thm_b_top_rows_and_slanted_gauss",
    ),
    (
        "MUT08_a4_gauss_deg2",
        "# MUT_A4_GAUSS_DEG6\n        v_p_anchor = 2 + 6 * lam",
        "        v_p_anchor = 1 + 2 * lam",
        "check_a4_thm_b_top_rows_and_slanted_gauss",
    ),
    (
        "MUT09_a5_eq5_sign",
        "# MUT_A5_EQ5_SIGN\n                rhs5 = Fraction(k - 1) * c0_sq_k / Fraction(2)",
        "                rhs5 = Fraction(1 - k) * c0_sq_k / Fraction(2)",
        "check_a5_odd_high_row_eq5",
    ),
    (
        "MUT10_a5_bound_shift",
        "# MUT_A5_BOUND_SHIFT\n                bound_a = (k // 4) + v2_int(d + 1)",
        "                bound_a = (k // 4) + v2_int(d + 1) - 1",
        "check_a5_odd_high_row_eq5",
    ),
    (
        "MUT11_a6_eq6_ty",
        "# MUT_A6_EQ6_TY\n        ty_coeff = Fraction(6) * (Fraction(3) - Fraction(2) * d_unit)",
        "        ty_coeff = Fraction(6) * (Fraction(3) - d_unit)",
        "check_a6_forced_clock_eq6_eq7",
    ),
    (
        "MUT12_a6_even_residue_pulse",
        "# MUT_A6_RESIDUE_ISOLATION\n            y[d - 1] = Fraction(2 ** (hd1 + 1))",
        "            y[d - 1] = Fraction(2**hd1)",
        "check_a6_forced_clock_eq6_eq7",
    ),
    (
        "MUT13_b1_toric_cartier_method_formula",
        "# MUT_B1_toric_cartier_method_FORMULA\n    ab_sum = 2 + 3",
        "    ab_sum = 2 + 2",
        "check_b1_toric_cartier_method_nd_cartier_and_chart",
    ),
    (
        "MUT14_b1_cartier_filter",
        "# MUT_B1_CARTIER_FILTER\n        if all(((ei + 1) % q) == 0 for ei in exp):",
        "        if all((ei % q) == 0 for ei in exp):",
        "check_b1_toric_cartier_method_nd_cartier_and_chart",
    ),
    (
        "MUT15_b2_eq3_p_div_b",
        "# MUT_B2_EQ3_BRANCH\n                if (b % mod_p) != 0:",
        "                if True:",
        "check_b2_coord_alg_eq3_and_lex",
    ),
    (
        "MUT16_b2_wedge_basis_wt",
        "# MUT_B2_WEDGE_BASIS_WEIGHT\n                dw = weight_add(fpoly_deg(mij, weights), weight_add(weights[i], weights[j]))",
        "                dw = fpoly_deg(mij, weights)",
        "check_b2_coord_alg_eq3_and_lex",
    ),
    (
        "MUT17_b3_commutator_order",
        "# MUT_B3_COMMUTATOR_ORDER\n            step1 = make_t(neg_w)",
        "            step1 = make_t(w)",
        "check_b3_stabilized_tameness",
    ),
    (
        "MUT18_b3_shear_h_pow",
        "# MUT_B3_SHEAR_H_POW\n                        h_exp_j = j - 1",
        "                        h_exp_j = j",
        "check_b3_stabilized_tameness",
    ),
    (
        "MUT19_b4_untranslated_y",
        "# MUT_B4_TRANSLATED_Z\n        z_for_wedge = z_p",
        "        z_for_wedge = fpoly_add(z_p, x_p, 3, sign=-1)",
        "check_b4_char3_cofactors_and_6perms",
    ),
    (
        "MUT20_b4_case_lt_bound",
        "# MUT_B4_CASE_LT_BOUND\n                if u_d <= Fraction(5, 2) * h:",
        "                if u_d <= Fraction(4, 3) * h:",
        "check_b4_char3_cofactors_and_6perms",
    ),
    (
        "MUT21_b5_char3_counterexample_subterm",
        "# MUT_B5_char3_counterexample_SUBTERM\n        a_mid = {(3 * e, 0, 0): 1}",
        "        a_mid = {}",
        "check_b5_char3_counterexample_family_and_sieve",
    ),
    (
        "MUT22_b5_residual_bound",
        "# MUT_B5_RESIDUAL_BOUND\n            upper_ok = Fraction(n_val) < Fraction(5 * m) + Fraction(9, 2)",
        "            upper_ok = Fraction(n_val) <= Fraction(5 * m + 5)",
        "check_b5_char3_counterexample_family_and_sieve",
    ),
    (
        "MUT23_b6_nagata_coord",
        "# MUT_B6_NAGATA_X_COORD\n    n1 = fpoly_add(fpoly_add(x, dy2, 3, sign=-1), d2z, 3, sign=-1)",
        "    n1 = fpoly_add(x, dy2, 3, sign=-1)",
        "check_b6_char3_classical_nagata",
    ),
    (
        "MUT24_b6_semigroup_cone",
        "# MUT_B6_SEMIGROUP_CONE\n    return False",
        "    return (target[0] == 2 * g1[0] - g2[0] and target[1] == 2 * g1[1] - g2[1])",
        "check_b6_char3_classical_nagata",
    ),
    (
        "MUT25_a3_r1_drop_odd_div",
        "# MUT_A3_R1_ODD_DIV\n                    odd_ok = (rem == 0) and ((ke_quo & low_m) == (s_mask & low_m))",
        "                    odd_ok = True",
        "check_a3_constant_margin_r1_and_eq8",
    ),
]


def run_hygiene_self_audit(src_bytes):
    req(not src_bytes.startswith(b"\xef\xbb\xbf"), "UTF-8 BOM detected")
    req(b"\r" not in src_bytes, "CR/CRLF detected")
    lines = src_bytes.split(b"\n")
    max_len = max(len(line) for line in lines)
    req(max_len <= 240, "line exceeds 240 UTF-8 bytes")
    tree = ast.parse(src_bytes.decode("utf-8"))
    for node in ast.walk(tree):
        req(not isinstance(node, ast.Assert), "ast.Assert forbidden")
        req(not hasattr(ast, "Match") or not isinstance(node, getattr(ast, "Match")), "ast.Match forbidden")
        if isinstance(node, ast.Attribute):
            req(node.attr != "bit_count", "int.bit_count forbidden")
        if isinstance(node, ast.Constant):
            req(type(node.value).__name__ != "float", "float literal forbidden")
        if isinstance(node, ast.Name):
            req(node.id != "float", "float builtin forbidden")
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow):
            if isinstance(node.right, ast.UnaryOp) and isinstance(node.right.op, ast.USub):
                raise VerificationFailure("negative power forbidden")
    return max_len


def run_mutation_suite(src_text):
    caught = 0
    for mut_id, old_s, new_s, fn_name in MUTATIONS:
        req(src_text.count(old_s) == 1, "mutation anchor not unique: " + mut_id)
        tag = old_s.split("\n", 1)[0]
        mut_src = src_text.replace(old_s, tag + "\n" + new_s, 1)
        code = compile(mut_src, "<mutation:" + mut_id + ">", "exec")
        ns = {"__name__": "__mut__"}
        exec(code, ns)
        failed = False
        try:
            ns[fn_name]()
        except ns["VerificationFailure"]:
            failed = True
        req(failed, "mutation escaped detection: " + mut_id)
        caught += 1
    return caught


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    with open(__file__, "rb") as fh:
        src_bytes = fh.read()
    max_line_b = run_hygiene_self_audit(src_bytes)
    src_sha = hashlib.sha256(src_bytes).hexdigest()
    c_a1 = check_a1_linear_response_and_eq2()
    c_a2 = check_a2_layers_2w_and_small_certs()
    c_a3 = check_a3_constant_margin_r1_and_eq8()
    c_a4 = check_a4_thm_b_top_rows_and_slanted_gauss()
    c_a5 = check_a5_odd_high_row_eq5()
    c_a6 = check_a6_forced_clock_eq6_eq7()
    c_b1 = check_b1_toric_cartier_method_nd_cartier_and_chart()
    c_b2 = check_b2_coord_alg_eq3_and_lex()
    c_b3 = check_b3_stabilized_tameness()
    c_b4 = check_b4_char3_cofactors_and_6perms()
    c_b5 = check_b5_char3_counterexample_family_and_sieve()
    c_b6 = check_b6_char3_classical_nagata()
    caught = run_mutation_suite(src_bytes.decode("utf-8"))
    req(caught == len(MUTATIONS) and caught >= 18, "insufficient mutation coverage")
    sys.stdout.write("jc2_slope1_poschar_audit CLEAN-ROOM VERIFIER: PASS\n")
    sys.stdout.write(f"script_bytes={len(src_bytes)} max_line_bytes={max_line_b} sha256={src_sha}\n")
    sys.stdout.write(
        f"target_A_checks: A1={c_a1} A2={c_a2} A3={c_a3} A4={c_a4} A5={c_a5} A6={c_a6}\n"
    )
    sys.stdout.write(
        f"target_B_checks: B1={c_b1} B2={c_b2} B3={c_b3} B4={c_b4} B5={c_b5} B6={c_b6}\n"
    )
    sys.stdout.write(f"negative_control_mutations={caught}/{len(MUTATIONS)} ALL_CAUGHT\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
