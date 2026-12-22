#!/usr/bin/env python3
"""Zero-code-sharing INDEPENDENT VERIFIER for JC2_E158_KOTZIG_AUD (jc2_alleven, e158_l459, kotzig_w13m).

Pure Python 3.9+ stdlib, zero float, zero ast.Div, zero assert, zero neg_pow,
zero nested def in production core, 100% AST function mutation coverage (verification_standard).
"""

import ast
import hashlib
import itertools
import math
import pathlib
import sys


class AuditError(RuntimeError):
    """Dedicated semantic verification exception for JC2_E158_KOTZIG_AUD."""


BIG_VAL = 10 ** 9


def v2_int(x):
    if not isinstance(x, int):
        raise AuditError("v2_int expects int")
    if x == 0:
        return BIG_VAL
    ax = -x if x < 0 else x
    val = (ax & (-ax)).bit_length() - 1
    if ((ax >> val) & 1) != 1:
        raise AuditError("v2_int bit extraction mismatch")
    return val


def odd_inv_2adic(a, bits):
    if bits <= 0 or (a & 1) == 0:
        raise AuditError("odd_inv_2adic requires odd a and positive bits")
    mod_full = 1 << bits
    a_mod = a % mod_full
    x = 1
    cur = 1
    while cur < bits:
        cur <<= 1
        step_bits = cur if cur < bits else bits
        step_mod = 1 << step_bits
        x = (x * (2 - a_mod * x)) % step_mod
    res = x % mod_full
    if (a_mod * res) % mod_full != 1:
        raise AuditError("odd_inv_2adic verification failed")
    return res


def vpi_pair_mod(x, y, pbits):
    if pbits <= 0:
        raise AuditError("vpi_pair_mod requires positive pbits")
    mask = (1 << pbits) - 1
    xm = x & mask
    ym = y & mask
    vx = (pbits << 1) if xm == 0 else (v2_int(xm) << 1)
    vy = ((pbits << 1) + 1) if ym == 0 else (1 + (v2_int(ym) << 1))
    return vx if vx < vy else vy


def rat_norm(num, den):
    if den == 0:
        raise AuditError("rat_norm zero denominator")
    if den < 0:
        num = -num
        den = -den
    if num == 0:
        return (0, 1)
    g = math.gcd(abs(num), den)
    rn = num // g
    rd = den // g
    if rd <= 0 or math.gcd(abs(rn), rd) != 1:
        raise AuditError("rat_norm canonicalization failed")
    return (rn, rd)


def rat_op(a, b, mode):
    an, ad = a
    bn, bd = b
    if mode == 0:
        return rat_norm(an * bd + bn * ad, ad * bd)
    if mode == 1:
        return rat_norm(an * bd - bn * ad, ad * bd)
    if mode == 2:
        return rat_norm(an * bn, ad * bd)
    if mode == 3:
        if bn == 0:
            raise AuditError("rat_op division by zero")
        return rat_norm(an * bd, ad * bn)
    raise AuditError("rat_op invalid mode")


def fp_inv(a, p):
    if p <= 2:
        raise AuditError("fp_inv requires odd prime p")
    r0, r1 = p, a % p
    if r1 == 0:
        raise AuditError("fp_inv zero input")
    t0, t1 = 0, 1
    while r1 != 0:
        q = r0 // r1
        r0, r1 = r1, r0 - q * r1
        t0, t1 = t1, t0 - q * t1
    if r0 != 1:
        raise AuditError("fp_inv non-invertible input")
    res = t0 % p
    if (res * (a % p)) % p != 1:
        raise AuditError("fp_inv postcheck failed")
    return res


def fp_poly_gcd_deg(f_coeffs, h_coeffs, p):
    a = [c % p for c in f_coeffs]
    while a and a[-1] == 0:
        a.pop()
    b = [c % p for c in h_coeffs]
    while b and b[-1] == 0:
        b.pop()
    if not a and not b:
        raise AuditError("fp_poly_gcd_deg both zero")
    while b:
        inv_lb = fp_inv(b[-1], p)
        db = len(b) - 1
        while len(a) - 1 >= db and a:
            shift = len(a) - 1 - db
            fac = (a[-1] * inv_lb) % p
            prev_len = len(a)
            for idx in range(db + 1):
                pos = shift + idx
                a[pos] = (a[pos] - fac * b[idx]) % p
            while a and a[-1] == 0:
                a.pop()
            if len(a) >= prev_len:
                raise AuditError("fp_poly_gcd_deg failed to cancel leading term")
        a, b = b, a
    if not a:
        raise AuditError("fp_poly_gcd_deg unexpected empty remainder")
    return len(a) - 1


def fp_newton_interp(vals, p):
    n_pts = len(vals)
    if n_pts == 0:
        raise AuditError("fp_newton_interp empty values")
    dd = [v % p for v in vals]
    coeffs = [0] * n_pts
    basis = [1]
    for k in range(n_pts):
        ck = dd[0]
        for idx in range(len(basis)):
            coeffs[idx] = (coeffs[idx] + ck * basis[idx]) % p
        if k + 1 < n_pts:
            inv_step = fp_inv(k + 1, p)
            nd = []
            for idx in range(len(dd) - 1):
                nd.append(((dd[idx + 1] - dd[idx]) * inv_step) % p)
            dd = nd
            nb = [0] * (len(basis) + 1)
            for idx in range(len(basis)):
                nb[idx] = (nb[idx] - k * basis[idx]) % p
                nb[idx + 1] = (nb[idx + 1] + basis[idx]) % p
            basis = nb
    for x_pt in range(n_pts):
        ev = 0
        pw = 1
        for c in coeffs:
            ev = (ev + c * pw) % p
            pw = (pw * x_pt) % p
        if ev != (vals[x_pt] % p):
            raise AuditError("fp_newton_interp evaluation check failed")
    return coeffs


def jc2_check_eq1_and_series(max_n):
    if max_n < 12:
        raise AuditError("jc2_check_eq1_and_series max_n too small")
    p_test = [-1, 3, -5, 7, 11, -13]
    t_test = [0, 2, -3, 5, -7, 17]
    d_t = 5
    lhs = [0] * (2 * d_t + 1)
    rhs = [0] * (2 * d_t + 1)
    for i in range(d_t + 1):
        rhs[i] += p_test[i] - 3 * t_test[i]
        for j in range(d_t + 1):
            deg = i + j
            rhs[deg] += (1 - deg) * p_test[i] * p_test[j]
            rhs[deg] += -6 * t_test[i] * p_test[j] + 3 * t_test[i] * t_test[j]
    rhs[1] -= 3
    u_pol = [t_test[i] - p_test[i] for i in range(d_t + 1)]
    g_pol = [(1 + i) * p_test[i] for i in range(d_t + 1)]
    g_pol[0] += 1
    for i in range(d_t + 1):
        lhs[i] += -3 * u_pol[i]
        for j in range(d_t + 1):
            lhs[i + j] += 3 * u_pol[i] * u_pol[j] - 2 * p_test[i] * g_pol[j]
    lhs[1] -= 3
    if lhs != rhs:
        raise AuditError("Eq (1) algebraic identity mismatch")

    c_ser = [(0, 1)] * (max_n + 1)
    c_ser[0] = (-1, 1)
    for n in range(1, max_n + 1):
        conv = (0, 1)
        for a in range(1, n):
            conv = rat_op(conv, rat_op(c_ser[a], c_ser[n - a], 2), 0)
        base = (3, 1) if n == 1 else (0, 1)
        num_r = rat_op(base, rat_op((1 - n, 1), conv, 2), 1)
        c_ser[n] = rat_op(num_r, (2 * n - 1, 1), 3)
        c_mod2 = c_ser[n][0] & 1
        exp_mod2 = 1 if (n & (n - 1)) == 0 else 0
        if c_mod2 != exp_mod2:
            raise AuditError("C_n mod 2 power-of-two pattern failed")
    if c_ser[1] != (3, 1) or c_ser[2] != (3, 1):
        raise AuditError("C_1 or C_2 value mismatch")

    a_map = {}
    for i in range(2, max_n - 1):
        p_lin = [(0, 1)] * (max_n + 1)
        for n in range(i, max_n + 1):
            conv = (0, 1)
            for a in range(1, n - i + 1):
                conv = rat_op(conv, rat_op(c_ser[a], p_lin[n - a], 2), 0)
            yt = rat_op((6, 1), c_ser[n - i], 2)
            if n == i:
                yt = rat_op(yt, (3, 1), 0)
            rhs_l = rat_op(yt, rat_op((2 * (1 - n), 1), conv, 2), 1)
            p_lin[n] = rat_op(rhs_l, (2 * n - 1, 1), 3)
            s = n - i
            a_map[(i, s)] = p_lin[n]
            val2 = v2_int(p_lin[n][0]) - v2_int(p_lin[n][1])
            if s == 0 and p_lin[n] != rat_norm(-3, 2 * i - 1):
                raise AuditError("A_i(0) diagonal formula mismatch")
            if s > 0:
                if (n & 1) == 0 and val2 < 2:
                    raise AuditError("A_i(s) even output not in 4O")
                if (n & 1) == 1:
                    half_a = rat_op(p_lin[n], (1, 2), 2)
                    diff_c = rat_op(half_a, c_ser[s], 1)
                    if v2_int(diff_c[0]) - v2_int(diff_c[1]) < 1:
                        raise AuditError("A_i(s)/2 odd output mod 2 failed")

    for q in (4, 8):
        d = 2 * q - 1
        if d + 1 <= max_n:
            ad1 = a_map[(d, 1)]
            exp_ad1 = rat_norm(18 * (d - 1), (2 * d - 1) * (2 * d + 1))
            if ad1 != exp_ad1 or v2_int(ad1[0]) != 2:
                raise AuditError("A_d(1) formula or valuation failed for 4|q")

    for i in range(2, 8):
        for j in range(i, 8):
            if i + j > max_n:
                continue
            q_ser = [(0, 1)] * (max_n + 1)
            for n in range(i + j, max_n + 1):
                sh = n - i - j
                conv_c = (0, 1)
                for a in range(1, sh + 1):
                    conv_c = rat_op(conv_c, rat_op(c_ser[a], q_ser[n - a], 2), 0)
                aa = (0, 1)
                for s1 in range(sh + 1):
                    aa = rat_op(aa, rat_op(a_map[(i, s1)], a_map[(j, sh - s1)], 2), 0)
                if i != j:
                    aa = rat_op((2, 1), aa, 2)
                    ya = rat_op(a_map[(i, sh)], a_map[(j, sh)], 0)
                    yy = (6, 1) if sh == 0 else (0, 1)
                else:
                    ya = a_map[(i, sh)]
                    yy = (3, 1) if sh == 0 else (0, 1)
                t1 = rat_op(rat_op((6, 1), ya, 2), rat_op((1 - n, 1), aa, 2), 1)
                t2 = rat_op(t1, yy, 1)
                num_q = rat_op(t2, rat_op((2 * (1 - n), 1), conv_c, 2), 1)
                q_ser[n] = rat_op(num_q, (2 * n - 1, 1), 3)
                if sh == 0:
                    if i == j:
                        fm = rat_norm(-6 * (i + 1), (2 * i - 1) * (4 * i - 1))
                    else:
                        fm = rat_norm(
                            -6 * (4 * i * j + i + j - 2),
                            (2 * i - 1) * (2 * j - 1) * (2 * i + 2 * j - 1),
                        )
                    if q_ser[n] != fm:
                        raise AuditError("Eq (2) H_{ij}(0) closed form mismatch")
                else:
                    if v2_int(q_ser[n][0]) - v2_int(q_ser[n][1]) < 2:
                        raise AuditError("H_{ij}(s) positive shift not in 4O")

    for q in (4, 8, 12, 16, 24, 32):
        hq2 = rat_norm(
            -6 * (4 * q * (q + 2) + q + (q + 2) - 2),
            (2 * q - 1) * (2 * q + 3) * (4 * q + 3),
        )
        if v2_int(hq2[0]) - v2_int(hq2[1]) != v2_int(q) + 2:
            raise AuditError("v2(H_{q,q+2}(0)) != e + 2")
    if 4 * (2 * 2 + 3) - 5 != 23:
        raise AuditError("Eq (4) 23/4 threshold arithmetic failed")
    return len(a_map)


def jc2_critical_bivar_cert(q):
    if q < 6 or (q & 1) != 0:
        raise AuditError("jc2_critical_bivar_cert expects even q >= 6")
    d = 2 * q
    t0_val = 6 * (d + 1)
    t0_odd = t0_val >> 1
    nbits = 26 * q + 220
    mbits = nbits + 64
    mod_m = 1 << mbits
    max_n = d + q

    c_arr = [0] * (max_n + 1)
    c_arr[0] = (-1) % mod_m
    for n in range(1, max_n + 1):
        rhs = 3 if n == 1 else 0
        s = 0
        for a in range(1, n):
            s += c_arr[a] * c_arr[n - a]
        c_arr[n] = (((rhs - (1 - n) * s) % mod_m) * odd_inv_2adic(2 * n - 1, mbits)) % mod_m

    a_arr = {}
    for i in range(q, d + 1):
        p_col = [0] * (max_n + 1)
        for n in range(i, max_n + 1):
            conv = 0
            for a in range(1, n - i + 1):
                conv += c_arr[a] * p_col[n - a]
            yt = 6 * c_arr[n - i] + (3 if n == i else 0)
            num = (yt - 2 * (1 - n) * conv) % mod_m
            p_col[n] = (num * odd_inv_2adic(2 * n - 1, mbits)) % mod_m
            a_arr[(i, n - i)] = p_col[n]

    h_arr = {}
    for i in range(q, d):
        for j in range(i, d):
            if i + j > max_n:
                continue
            q_col = [0] * (max_n + 1)
            for n in range(i + j, max_n + 1):
                sh = n - i - j
                conv_c = 0
                for a in range(1, sh + 1):
                    conv_c += c_arr[a] * q_col[n - a]
                aa = 0
                if i == j:
                    for s1 in range(sh + 1):
                        aa += a_arr[(i, s1)] * a_arr[(i, sh - s1)]
                    ya = a_arr[(i, sh)]
                    yy = 3 if sh == 0 else 0
                else:
                    for s1 in range(sh + 1):
                        aa += a_arr[(i, s1)] * a_arr[(j, sh - s1)]
                    aa <<= 1
                    ya = a_arr[(i, sh)] + a_arr[(j, sh)]
                    yy = 6 if sh == 0 else 0
                rhs = -(1 - n) * aa + 6 * ya - yy
                num = (rhs - 2 * (1 - n) * conv_c) % mod_m
                q_col[n] = (num * odd_inv_2adic(2 * n - 1, mbits)) % mod_m
                h_arr[(i, j, sh)] = q_col[n]

    if (h_arr[(q, q, 0)] & 1) != 0:
        raise AuditError("H_{qq}(0) must be even")
    half_mod = mod_m >> 1
    b0_unit = ((2 * d - 1) * (h_arr[(q, q, 0)] >> 1)) % half_mod
    b0_unit = (b0_unit * odd_inv_2adic(t0_odd, mbits - 1)) % half_mod

    cols = list(range(q)) + [-1]
    weights = {c: 0 for c in cols}

    for lap in range(2):
        p0_bits = nbits + 63
        mask0 = (1 << p0_bits) - 1
        mat = {}
        fixed_y = [0] * q
        for h in range(1, q):
            adh = a_arr[(d, h)]
            fixed_y[h] = (b0_unit * adh) & mask0
            for c in cols:
                if c >= 0:
                    ii = q + c
                    ai = a_arr[(ii, d - ii)]
                    ahi = a_arr[(ii, d + h - ii)]
                else:
                    ai = c_arr[d]
                    ahi = c_arr[d + h]
                bx = (b0_unit * (2 * d - 1) * adh * ai) & mask0
                by = (b0_unit * ahi) & mask0
                w = weights[c]
                tp = pow(t0_val, w >> 1, 1 << p0_bits)
                bx = (bx * tp) & mask0
                by = (by * tp) & mask0
                if w & 1:
                    bx, by = (t0_val * by) & mask0, bx
                mat[(h, c)] = (bx, by)

        p1 = min(cols, key=lambda c: vpi_pair_mod(mat[(1, c)][0], mat[(1, c)][1], p0_bits))
        c1 = vpi_pair_mod(mat[(1, p1)][0], mat[(1, p1)][1], p0_bits)
        k1 = c1 >> 1
        p1_bits = p0_bits - k1 - (1 if (c1 & 1) else 0)
        inv_o1 = odd_inv_2adic(pow(t0_odd, k1, 1 << p1_bits), p1_bits)
        inv_t01 = odd_inv_2adic(t0_odd, p1_bits)
        mask1a = (1 << p1_bits) - 1
        r1_norm = {}
        for c in cols:
            x, y = mat[(1, c)]
            x = ((x >> k1) * inv_o1) & mask1a
            y = ((y >> k1) * inv_o1) & mask1a
            if c1 & 1:
                x, y = y, ((x >> 1) * inv_t01) & mask1a
            r1_norm[c] = (x, y)
        p1_bits -= 2
        mask1 = (1 << p1_bits) - 1
        ux1, uy1 = r1_norm[p1][0] & mask1, r1_norm[p1][1] & mask1
        inv_d1 = odd_inv_2adic((ux1 * ux1 - t0_val * uy1 * uy1) & mask1, p1_bits)
        u1ix, u1iy = (ux1 * inv_d1) & mask1, ((-uy1) * inv_d1) & mask1
        r1_unit = {}
        for c in cols:
            rx, ry = r1_norm[c]
            r1_unit[c] = (
                (rx * u1ix + t0_val * ry * u1iy) & mask1,
                (rx * u1iy + ry * u1ix) & mask1,
            )

        a21x, a21y = mat[(2, p1)]
        rem_cols1 = [c for c in cols if c != p1]
        row2 = {}
        for c in rem_cols1:
            ux2, uy2 = r1_unit[c]
            px = a21x * ux2 + t0_val * a21y * uy2
            py = a21x * uy2 + a21y * ux2
            row2[c] = ((mat[(2, c)][0] - px) & mask1, (mat[(2, c)][1] - py) & mask1)
        p2 = min(rem_cols1, key=lambda c: vpi_pair_mod(row2[c][0], row2[c][1], p1_bits))
        c2 = vpi_pair_mod(row2[p2][0], row2[p2][1], p1_bits)
        k2 = c2 >> 1
        p2_bits = p1_bits - k2 - (1 if (c2 & 1) else 0)
        if p0_bits - (p2_bits - 2) >= 32:
            raise AuditError("Pivot precision loss exceeded 32 bits")
        inv_o2 = odd_inv_2adic(pow(t0_odd, k2, 1 << p2_bits), p2_bits)
        inv_t02 = odd_inv_2adic(t0_odd, p2_bits)
        mask2a = (1 << p2_bits) - 1
        r2_norm = {}
        for c in rem_cols1:
            x, y = row2[c]
            x = ((x >> k2) * inv_o2) & mask2a
            y = ((y >> k2) * inv_o2) & mask2a
            if c2 & 1:
                x, y = y, ((x >> 1) * inv_t02) & mask2a
            r2_norm[c] = (x, y)
        p2_bits -= 2
        mask2 = (1 << p2_bits) - 1
        ux2, uy2 = r2_norm[p2][0] & mask2, r2_norm[p2][1] & mask2
        inv_d2 = odd_inv_2adic((ux2 * ux2 - t0_val * uy2 * uy2) & mask2, p2_bits)
        u2ix, u2iy = (ux2 * inv_d2) & mask2, ((-uy2) * inv_d2) & mask2
        r2_unit = {}
        for c in rem_cols1:
            rx, ry = r2_norm[c]
            r2_unit[c] = (
                (rx * u2ix + t0_val * ry * u2iy) & mask2,
                (rx * u2iy + ry * u2ix) & mask2,
            )

        non_piv = [c for c in rem_cols1 if c != p2]
        f_list = [[(0, 1, 0)]]
        g_cache = [0]
        e_val = [10 ** 8]
        b_val = {}
        l_val = {0: 0}
        poly_x = [0] * 1024
        poly_y = [0] * 1024

        for h in range(1, q):
            h_bits = nbits - 16 * h
            work_bits = h_bits + 16
            maskw = (1 << work_bits) - 1
            shift2 = 9 * h
            tot_bits = work_bits + shift2
            mask_tot = (1 << tot_bits) - 1

            a1x, a1y = mat[(h, p1)][0] & maskw, mat[(h, p1)][1] & maskw
            ux12, uy12 = r1_unit[p2]
            a2x = (mat[(h, p2)][0] - (a1x * ux12 + t0_val * a1y * uy12)) & maskw
            a2y = (mat[(h, p2)][1] - (a1x * uy12 + a1y * ux12)) & maskw

            eh = 10 ** 9
            for c in non_piv:
                u1x, u1y = r1_unit[c]
                u2x, u2y = r2_unit[c]
                rx = (mat[(h, c)][0] - (a1x * u1x + t0_val * a1y * u1y) - (a2x * u2x + t0_val * a2y * u2y)) & maskw
                ry = (mat[(h, c)][1] - (a1x * u1y + a1y * u1x) - (a2x * u2y + a2y * u2x)) & maskw
                vc = vpi_pair_mod(rx << shift2, ry << shift2, tot_bits)
                if vc < eh:
                    eh = vc

            touched = [0, 1, 32]
            poly_x[0] = 0
            poly_y[0] = (fixed_y[h] & maskw) << shift2
            poly_x[32] = a1x << shift2
            poly_y[32] = a1y << shift2
            poly_x[1] = a2x << shift2
            poly_y[1] = a2y << shift2
            seen_k = {0, 1, 32}

            for i in range((h >> 1) + 1):
                fi = f_list[i]
                gi = g_cache[i]
                ei_s = e_val[i] + 18 * i
                for j in range(i, h - i + 1):
                    if i == 0 and j == h:
                        continue
                    hij = h_arr[(q + i, q + j, h - i - j)] & maskw
                    vh = (work_bits << 1) if hij == 0 else (v2_int(hij) << 1)
                    rem_sh = 9 * (h - i - j)
                    vh_s = vh + (rem_sh << 1)
                    gj = g_cache[j]
                    ej_s = e_val[j] + 18 * j
                    m_err = min(gi + ej_s, gj + ei_s, ei_s + ej_s)
                    if vh_s + m_err < eh:
                        eh = vh_s + m_err
                    if hij == 0:
                        continue
                    hij_s = hij << rem_sh
                    fj = f_list[j]
                    if i == 0:
                        for k2, x2, y2 in fj:
                            if k2 not in seen_k:
                                seen_k.add(k2)
                                touched.append(k2)
                            poly_x[k2] += x2 * hij_s
                            poly_y[k2] += y2 * hij_s
                    elif i == j:
                        n_fi = len(fi)
                        for idx1 in range(n_fi):
                            k1, x1, y1 = fi[idx1]
                            kk = k1 + k1
                            if kk not in seen_k:
                                seen_k.add(kk)
                                touched.append(kk)
                            poly_x[kk] += (x1 * x1 + t0_val * y1 * y1) * hij_s
                            poly_y[kk] += (2 * x1 * y1) * hij_s
                            x1h = (2 * x1 * hij_s) & mask_tot
                            y1h = (2 * y1 * hij_s) & mask_tot
                            t0y1h = (t0_val * y1h) & mask_tot
                            for idx2 in range(idx1 + 1, n_fi):
                                k2, x2, y2 = fi[idx2]
                                kk2 = k1 + k2
                                if kk2 not in seen_k:
                                    seen_k.add(kk2)
                                    touched.append(kk2)
                                poly_x[kk2] += x1h * x2 + t0y1h * y2
                                poly_y[kk2] += x1h * y2 + y1h * x2
                    else:
                        for k1, x1, y1 in fi:
                            x1h = (x1 * hij_s) & mask_tot
                            y1h = (y1 * hij_s) & mask_tot
                            t0y1h = (t0_val * y1h) & mask_tot
                            for k2, x2, y2 in fj:
                                kk = k1 + k2
                                if kk not in seen_k:
                                    seen_k.add(kk)
                                    touched.append(kk)
                                poly_x[kk] += x1h * x2 + t0y1h * y2
                                poly_y[kk] += x1h * y2 + y1h * x2

            diag = h_arr[(q, q + h, 0)] & maskw
            vd = v2_int(diag)
            if vd > 16:
                raise AuditError("Diagonal 2-adic valuation exceeded 16")
            keep_bits = h_bits + shift2
            mask_keep = (1 << keep_bits) - 1
            diag_inv = odd_inv_2adic(diag >> vd, keep_bits)
            fh_items = []
            bh_s = keep_bits << 1
            c00_s = keep_bits << 1
            for k in touched:
                vx = (-poly_x[k]) & mask_tot
                vy = (-poly_y[k]) & mask_tot
                poly_x[k] = 0
                poly_y[k] = 0
                if (vx & ((1 << vd) - 1)) != 0 or (vy & ((1 << vd) - 1)) != 0:
                    raise AuditError("Diagonal division not exact")
                nx = ((vx >> vd) * diag_inv) & mask_keep
                ny = ((vy >> vd) * diag_inv) & mask_keep
                if nx or ny:
                    fh_items.append((k, nx, ny))
                    vk = vpi_pair_mod(nx, ny, keep_bits)
                    if vk < bh_s:
                        bh_s = vk
                    if k == 0:
                        c00_s = vk
            f_list.append(fh_items)
            g_cache.append(bh_s)
            eh_un = (eh - (vd << 1)) - 18 * h
            cap_un = (keep_bits << 1) - 1 - 18 * h
            if eh_un > cap_un:
                eh_un = cap_un
            e_val.append(eh_un)
            bh = bh_s - 18 * h
            c00 = c00_s - 18 * h
            if c00 == bh and bh <= eh_un:
                b_val[h] = bh
                l_val[h] = bh
            else:
                l_val[h] = bh if bh < eh_un else eh_un

        a_max = max([0] + [-b_val[h] for h in b_val])
        ell_min = min(l_val[j] for j in range(q - 1))
        if (q - 1) in b_val and b_val[q - 1] < min(2 + ell_min, a_max + 1):
            return (q, lap, a_max, ell_min, b_val[q - 1], e_val[q - 1], "CLOSED")
        new_w = dict(weights)
        for j in range(q):
            cand = new_w[j]
            if a_max + l_val[j] > cand:
                cand = a_max + l_val[j]
            for h in b_val:
                sl = ((q - j) * (-b_val[h])) // h
                if sl > cand:
                    cand = sl
            new_w[j] = cand
        if 2 * a_max + 1 > new_w[-1]:
            new_w[-1] = 2 * a_max + 1
        if new_w == weights:
            return (q, lap, a_max, ell_min, b_val.get(q - 1), e_val[q - 1], "OPEN")
        weights = new_w
    return (q, 1, a_max, ell_min, b_val.get(q - 1), e_val[q - 1], "OPEN")


def jc2_bt_resultant_modp(q, p):
    if q < 3 or p <= 2 * q + 3:
        raise AuditError("jc2_bt_resultant_modp invalid (q, p)")
    hom_check = -16 * q * q * q - 13 * q * q + 4 * q + 4
    if hom_check >= 0:
        raise AuditError("Section 4 homogeneous obstruction not negative")

    b_roots = [b for b in range(p) if (4 * b * b) % p == 3 % p]
    a_coef = (1 - 4 * q) % p
    g_roots = [g for g in range(p) if (a_coef * g * g - 6 * g + 3) % p == 0]
    if len(b_roots) != 2 or len(g_roots) != 2:
        raise AuditError("Prime p does not split both quadratic equations")

    inv3 = fp_inv(3, p)
    inv6 = fp_inv(6, p)
    q0_val = (6 * (q + 1) * fp_inv((2 * q - 1) % p, p)) % p
    inv_q0 = fp_inv(q0_val, p)
    x0 = ((-3) * fp_inv((2 * q - 1) % p, p)) % p
    y0 = 1
    n_pts = q + 2

    checked_pairs = 0
    for b in b_roots:
        c_val = (3 * (1 - b)) % p
        if (c_val - 3 + 3 * b) % p != 0 or (-c_val * c_val - 6 * b * c_val + 3 * b * b) % p != 0:
            raise AuditError("Base linear solution (b, c) failed E_1=E_2=0")
        for g in g_roots:
            denom_yq = (q * g + 2 * q + 2) % p
            inv_dyq = fp_inv(denom_yq, p)
            f_vals = []
            h_vals = []
            for s in range(n_pts):
                xs = [0] * (q + 1)
                ys = [0] * (q + 1)
                xs[0], ys[0] = x0, y0
                d1 = ((2 * q * c_val + 6 * b) * x0 + 6 * (c_val - b) * y0) % p
                xs[1] = s
                ys[1] = ((d1 - (2 * q + 1) * s) * inv3) % p
                for h in range(2, q):
                    dh = (((2 * (q + h - 1) * c_val + 6 * b) * xs[h - 1]) + 6 * (c_val - b) * ys[h - 1]) % p
                    acc = 0
                    for i in range(1, h):
                        j = h - i
                        term = (1 - 2 * q - h) * xs[i] * xs[j] - 6 * xs[i] * ys[j] + 3 * ys[i] * ys[j]
                        acc = (acc + term) % p
                    wh = ((-((2 * q - 1) % p)) * inv6 * acc) % p
                    a11 = (2 * q + 2 * h - 1) % p
                    a22 = (2 * q + 2) % p
                    det = (a11 * a22 - 3 * h) % p
                    inv_det = fp_inv(det, p)
                    xs[h] = ((dh * a22 - 3 * wh) * inv_det) % p
                    ys[h] = ((a11 * wh - h * dh) * inv_det) % p

                acc_q = 0
                for i in range(1, q):
                    j = q - i
                    term = (1 - 3 * q) * xs[i] * xs[j] - 6 * xs[i] * ys[j] + 3 * ys[i] * ys[j]
                    acc_q = (acc_q + term) % p
                wq = ((-((2 * q - 1) % p)) * inv6 * acc_q) % p
                ys[q] = (wq * inv_dyq) % p
                xs[q] = (g * ys[q]) % p
                dq = (((2 * (2 * q - 1) * c_val + 6 * b) * xs[q - 1]) + 6 * (c_val - b) * ys[q - 1]) % p
                z_val = ((dq - (4 * q - 1) * xs[q] - 3 * ys[q]) * inv_q0) % p
                q1_val = ((-2 * q) * 2 * x0 * xs[1] - 6 * (x0 * ys[1] + xs[1]) + 6 * ys[1]) % p
                fs = (-(4 * q * c_val + 6 * b) * xs[q] + 6 * (b - c_val) * ys[q] + z_val * q1_val) % p
                hs = (2 * ((2 - 4 * q) * g - 3) * xs[q - 1] + 6 * (1 - g) * ys[q - 1]) % p
                f_vals.append(fs)
                h_vals.append(hs)

                if s == 1:
                    deg_tot = 4 * q
                    x_full = [0] * (deg_tot + 1)
                    y_full = [0] * (deg_tot + 1)
                    for h_i in range(q + 1):
                        x_full[q + h_i] = (z_val * xs[h_i]) % p
                        y_full[q + h_i] = (z_val * ys[h_i]) % p
                    for n in range(1, deg_tot + 1):
                        ln = ((2 * n - 1) * x_full[n] + 3 * y_full[n]) % p
                        ln = (ln - (2 * (n - 1) * c_val + 6 * b) * x_full[n - 1] + 6 * (b - c_val) * y_full[n - 1]) % p
                        qn = 0
                        for ia in range(q, min(n, 2 * q) + 1):
                            ib = n - ia
                            if q <= ib <= 2 * q:
                                qn = (
                                    qn
                                    + (1 - n) * x_full[ia] * x_full[ib]
                                    - 6 * x_full[ia] * y_full[ib]
                                    + 3 * y_full[ia] * y_full[ib]
                                ) % p
                        tot = (ln + qn) % p
                        if n == 2 * q + 1:
                            if tot != (z_val * fs) % p:
                                raise AuditError("Row 2q+1 residual identity failed")
                        elif n == 4 * q - 1:
                            if tot != (z_val * z_val * ys[q] * hs) % p:
                                raise AuditError("Row 4q-1 residual identity failed")
                        elif n <= 3 * q or n == 4 * q:
                            if tot != 0:
                                raise AuditError("Solved row residual non-zero")

            f_pol = fp_newton_interp(f_vals, p)
            h_pol = fp_newton_interp(h_vals, p)
            while f_pol and f_pol[-1] == 0:
                f_pol.pop()
            while h_pol and h_pol[-1] == 0:
                h_pol.pop()
            if len(f_pol) - 1 != q + 1 or len(h_pol) - 1 != q - 1:
                raise AuditError("F or H failed to reach full degree bound")
            if fp_poly_gcd_deg(f_pol, h_pol, p) != 0:
                raise AuditError("F and H not coprime mod p")
            checked_pairs += 1
    return checked_pairs


def b22_fourth_corner_audit(pts):
    n = len(pts)
    for idx in range(n - 1):
        if pts[idx] >= pts[idx + 1]:
            raise AuditError("b22_fourth_corner_audit requires strictly increasing pts")
    sum_pairs = {}
    for i in range(n):
        for j in range(i, n):
            s = pts[i] + pts[j]
            lst = sum_pairs.get(s)
            if lst is None:
                sum_pairs[s] = [(pts[i], pts[j])]
            else:
                if len(lst) == 2:
                    return (False, 0, 0, 0)
                lst.append((pts[i], pts[j]))

    d4 = 0
    d3 = 0
    for pairs in sum_pairs.values():
        if len(pairs) == 2:
            (u1, v1), (u2, v2) = pairs
            if u1 == v1 or u2 == v2:
                d3 += 1
            else:
                d4 += 1

    pt_set = set(pts)
    total_edges = 0
    for x in pts:
        dirs = [y - x for y in pts if y != x]
        m_d = len(dirs)
        adj = [set() for _ in range(m_d)]
        for i in range(m_d):
            hi = dirs[i]
            for j in range(i + 1, m_d):
                if (x + hi + dirs[j]) in pt_set:
                    adj[i].add(j)
                    adj[j].add(i)
                    total_edges += 1
        for i in range(m_d):
            for j in adj[i]:
                if j > i:
                    for k in adj[i]:
                        if k > j and k in adj[j]:
                            raise AuditError("Triangle detected in fourth-corner graph H_x")
    if total_edges != 4 * d4 + d3:
        raise AuditError("Fourth-corner edge identity sum |E(H_x)| == 4*D4 + D3 failed")
    return (True, total_edges, d4, d3)


def b22_verify_6vertex_32768():
    p5 = [1, 5, 25, 125, 625, 3125]
    edges = []
    for i in range(6):
        for j in range(i + 1, 6):
            edges.append((i, j, p5[i] + p5[j]))
    tri_masks = []
    for i in range(6):
        for j in range(i + 1, 6):
            for k in range(j + 1, 6):
                m = 0
                for e_idx, (u, v, _) in enumerate(edges):
                    if (u == i and v == j) or (u == i and v == k) or (u == j and v == k):
                        m |= 1 << e_idx
                tri_masks.append(m)

    base_elems = [1] + [1 + v for v in p5]
    tf_count = 0
    for g_mask in range(1 << 15):
        has_tri = False
        for tm in tri_masks:
            if (g_mask & tm) == tm:
                has_tri = True
                break
        pts = list(base_elems)
        for e_idx in range(15):
            if (g_mask >> e_idx) & 1:
                pts.append(1 + edges[e_idx][2])
        elem_bits = 0
        s1 = 0
        s2 = 0
        is_b22 = True
        for x in pts:
            nb = (elem_bits | (1 << x)) << x
            if s2 & nb:
                is_b22 = False
                break
            s2 |= s1 & nb
            s1 |= nb
            elem_bits |= 1 << x
        if is_b22 == has_tri:
            raise AuditError("Base-5 B2[2] equivalence with triangle-free failed")
        if not has_tri:
            tf_count += 1
            pt_set = set(pts)
            rec_mask = 0
            for e_idx, (i, j, _) in enumerate(edges):
                if (1 + p5[i] + p5[j]) in pt_set:
                    rec_mask |= 1 << e_idx
            if rec_mask != g_mask:
                raise AuditError("H_0 non-isolated induced subgraph recovery failed")
    if tf_count != 5789:
        raise AuditError("6-vertex triangle-free graph count != 5789")
    return tf_count


def b22_commutation_dispersion_sweep(max_elem):
    if max_elem < 10:
        raise AuditError("b22_commutation_dispersion_sweep max_elem too small")
    valid_sets = []
    for mask in range(1 << max_elem):
        pts = [i + 1 for i in range(max_elem) if (mask >> i) & 1]
        elem_bits = 0
        s1 = 0
        s2 = 0
        ok = True
        for x in pts:
            nb = (elem_bits | (1 << x)) << x
            if s2 & nb:
                ok = False
                break
            s2 |= s1 & nb
            s1 |= nb
            elem_bits |= 1 << x
        if ok:
            valid_sets.append(tuple(pts))

    for pts in valid_sets:
        n = len(pts)
        if n <= 1:
            continue
        pt_set = set(pts)
        max_h = pts[-1] - pts[0]
        label_freq = {}
        diff_sq_sum = 0
        for h in range(1, max_h + 1):
            ph = [a for a in pts if (a + h) in pt_set]
            mh = len(ph)
            if mh == 0:
                continue
            diff_sq_sum += mh * mh
            h_pairs = [idx for idx in range(mh - 1) if ph[idx + 1] - ph[idx] == h]
            if len(h_pairs) > 2:
                raise AuditError("P_h contains > 2 difference-h pairs")
            if len(h_pairs) == 2 and h_pairs[1] != h_pairs[0] + 1:
                raise AuditError("P_h difference-h pairs are disjoint instead of 4-AP")
            rem = list(ph)
            if h_pairs:
                del rem[h_pairs[0] + 1]
            seen_d = set()
            for i in range(len(rem)):
                for j in range(i + 1, len(rem)):
                    d_val = rem[j] - rem[i]
                    if d_val in seen_d:
                        raise AuditError("Punctured P_h after 1 deletion is not Sidon")
                    seen_d.add(d_val)

            eh_list = []
            for i in range(mh):
                for j in range(i + 1, mh):
                    lab = ph[i] + ph[j] + h
                    eh_list.append(lab)
                    label_freq[lab] = label_freq.get(lab, 0) + 1
                    if label_freq[lab] > 2:
                        raise AuditError("Label appeared in more than 2 direction rows")
            if mh >= 3:
                eh_sorted = sorted(eh_list)
                e_cnt = len(eh_sorted)
                sum_st = 0
                for i in range(e_cnt):
                    for j in range(i + 1, e_cnt):
                        sum_st += eh_sorted[j] - eh_sorted[i]
                sum_ab = 0
                for i in range(mh):
                    for j in range(i + 1, mh):
                        sum_ab += ph[j] - ph[i]
                if 12 * sum_st < e_cnt * sum_ab:
                    raise AuditError("Conditional mean dispersion inequality failed")
                z_ext = eh_sorted[-1] + 3
                add_st = sum(abs(z_ext - s_v) for s_v in eh_sorted)
                if sum_st > (e_cnt - 1) * add_st:
                    raise AuditError("Row dispersion extension monotonicity failed")

        if 2 * diff_sq_sum > 3 * n * n:
            raise AuditError("Additive energy bound 2*sum r^2 <= 3*n^2 violated")

        for bw in (4, 5, 6):
            eta_n = 2
            lh_map = {}
            for h in range(1, bw):
                lh = [a for a in pts if (a + h) in pt_set and (a - 1) // bw == (a + h - 1) // bw]
                if lh:
                    lh_map[h] = lh
            charges = {}
            discards = 0
            for h, lh in lh_map.items():
                if h < eta_n or len(lh) < 3:
                    continue
                for i in range(len(lh)):
                    for j in range(i + 1, len(lh)):
                        a_v, b_v = lh[i], lh[j]
                        e_side = b_v - a_v
                        if e_side >= eta_n:
                            key = (h, a_v, b_v)
                            charges[key] = charges.get(key, 0) + 1
                        else:
                            le = lh_map.get(e_side, [])
                            if a_v not in le or (a_v + h) not in le:
                                raise AuditError("Short-side commuted pair missing from L_e")
                            if len(le) == 2:
                                discards += 1
                            else:
                                key = (e_side, a_v, a_v + h)
                                charges[key] = charges.get(key, 0) + 1
            if discards >= eta_n:
                raise AuditError("m_e == 2 discard count >= eta_N")
            for cnt in charges.values():
                if cnt > 2:
                    raise AuditError("Charging multiplicity exceeded 2")

    for rx in range(2, 25):
        non_edges = rx * (rx - 1) // 2 - (rx * rx) // 4
        if 4 * non_edges < rx * (rx - 2):
            raise AuditError("Mantel non-edge bound failed")
    return len(valid_sets)


def b22_prefix_jump_audit(limit_l, cut_num, cut_den):
    if limit_l < 16 or cut_num <= 0 or cut_den <= 0:
        raise AuditError("b22_prefix_jump_audit invalid args")
    scale = 2 * limit_l * limit_l + 1
    cut_scaled = (scale * cut_num) // cut_den
    seed_end = 8

    seeds = []
    for mask in range(1, 1 << seed_end, 2):
        pts = [i + 1 for i in range(seed_end) if (mask >> i) & 1]
        k = len(pts)
        if k * k * cut_den < seed_end * cut_num:
            continue
        eb = 0
        s1 = 0
        s2 = 0
        ok = True
        for x in pts:
            nb = (eb | (1 << x)) << x
            if s2 & nb:
                ok = False
                break
            s2 |= s1 & nb
            s1 |= nb
            eb |= 1 << x
        if not ok:
            continue
        sc = (scale * k * k) // seed_end
        if sc >= cut_scaled:
            seeds.append((pts[-1], k, eb, s1, s2, sc))

    best_rec = {}
    jump_states = 0
    stack = list(reversed(seeds))
    while stack:
        last_p, k, eb, s1, s2, hist_sc = stack.pop()
        jump_states += 1
        key = (last_p, k)
        prev = best_rec.get(key, -1)
        if hist_sc > prev:
            best_rec[key] = hist_sc
        start_j = (seed_end + 1) if last_p < seed_end else (last_p + 1)
        max_j = min(limit_l, 1 + (k * k * cut_den) // cut_num)
        k2 = k * k
        kp1_sq = (k + 1) * (k + 1)
        for j in range(start_j, max_j + 1):
            gap_sc = (scale * k2) // (j - 1)
            if gap_sc < cut_scaled:
                break
            nh = gap_sc if gap_sc < hist_sc else hist_sc
            nb = (eb | (1 << j)) << j
            if s2 & nb:
                continue
            add_sc = (scale * kp1_sq) // j
            if add_sc < nh:
                nh = add_sc
            if nh >= cut_scaled:
                stack.append((j, k + 1, eb | (1 << j), s1 | nb, s2 | (s1 & nb), nh))

    fl_map = {}
    for l_cur in range(seed_end, limit_l + 1):
        best_sc = -1
        for (lp, k), h_sc in best_rec.items():
            if lp <= l_cur:
                tail_sc = (scale * k * k) // l_cur
                cur_sc = tail_sc if tail_sc < h_sc else h_sc
                if cur_sc > best_sc:
                    best_sc = cur_sc
        if best_sc >= cut_scaled:
            found = None
            for den in range(1, limit_l + 1):
                num = (best_sc * den + den) // scale
                if (scale * num) // den == best_sc:
                    found = rat_norm(num, den)
                    break
            if found is None:
                raise AuditError("Failed to decode exact rational prefix score")
            fl_map[l_cur] = found
        else:
            fl_map[l_cur] = None
    return (len(seeds), jump_states, fl_map)


def kotzig_eval_1f(mates):
    n_colors = len(mates)
    if n_colors < 3 or (n_colors & 1) == 0:
        raise AuditError("kotzig_eval_1f requires odd number of colors >= 3")
    n_verts = n_colors + 1
    seen_edges = set()
    for c in range(n_colors):
        row = mates[c]
        if len(row) != n_verts:
            raise AuditError("kotzig_eval_1f row length mismatch")
        for v in range(n_verts):
            u = row[v]
            if not (0 <= u < n_verts) or u == v or row[u] != v:
                raise AuditError("kotzig_eval_1f invalid involution row")
            if v < u:
                e = (v, u)
                if e in seen_edges:
                    raise AuditError("kotzig_eval_1f duplicate edge across colors")
                seen_edges.add(e)
    if len(seen_edges) != (n_verts * (n_verts - 1)) // 2:
        raise AuditError("kotzig_eval_1f incomplete edge coverage")

    good_pairs = 0
    for c1 in range(n_colors):
        r1 = mates[c1]
        for c2 in range(c1 + 1, n_colors):
            r2 = mates[c2]
            cur = 0
            steps = 0
            while True:
                cur = r2[r1[cur]]
                steps += 2
                if cur == 0 or steps > n_verts:
                    break
            if cur == 0 and steps == n_verts:
                good_pairs += 1
    return good_pairs


def kotzig_build_k88_start():
    p = 83
    n_verts = 88
    holes = (0, 1, -1, 2, -2)
    closed = {0: 1, 10: 2}
    mates = [[-1] * n_verts for _ in range(87)]

    for c in range(p):
        row = mates[c]
        hole_map = {(c + h) % p: idx for idx, h in enumerate(holes)}
        cl_r = closed.get(c, 0)
        for x in range(p):
            if x in hole_map:
                continue
            y = (2 * c - x) % p
            row[x] = y
            row[y] = x
        for h_idx, h in enumerate(holes):
            v_fin = (c + h) % p
            v_pole = p + h_idx
            if cl_r != 0 and abs(h) == cl_r:
                continue
            row[v_fin] = v_pole
            row[v_pole] = v_fin
        if cl_r != 0:
            vp = (c + cl_r) % p
            vm = (c - cl_r) % p
            pp = p + (1 if cl_r == 1 else 3)
            pm = p + (2 if cl_r == 1 else 4)
            row[vp], row[vm] = vm, vp
            row[pp], row[pm] = pm, pp

    extra_specs = [
        (1, 0, ((0, 3), (2, 4))),
        (-1, 0, ((0, 4), (1, 3))),
        (2, 10, ((0, 2), (1, 4))),
        (-2, 10, ((0, 1), (2, 3))),
    ]
    for e_idx, (h_dir, c_cl, pole_pairs) in enumerate(extra_specs):
        row = mates[p + e_idx]
        step = (2 * h_dir) % p
        free_v = (c_cl + h_dir) % p
        used_poles = set()
        for a_p, b_p in pole_pairs:
            row[p + a_p] = p + b_p
            row[p + b_p] = p + a_p
            used_poles.add(a_p)
            used_poles.add(b_p)
        rem_pole = [idx for idx in range(5) if idx not in used_poles][0]
        row[free_v] = p + rem_pole
        row[p + rem_pole] = free_v
        cur = (free_v + step) % p
        for _ in range((p - 1) // 2):
            nxt = (cur + step) % p
            row[cur] = nxt
            row[nxt] = cur
            cur = (nxt + step) % p

    score = kotzig_eval_1f(mates)
    if score != 3417:
        raise AuditError("K88 deterministic start score != 3417")
    return mates


def kotzig_two_vertex_swap_audit(mates, x, y):
    n_colors = len(mates)
    n_verts = n_colors + 1
    if not (0 <= x < n_verts and 0 <= y < n_verts and x != y):
        raise AuditError("kotzig_two_vertex_swap_audit invalid vertices")
    c0 = -1
    y_partner_to_c = {}
    for c in range(n_colors):
        if mates[c][x] == y:
            c0 = c
        else:
            y_partner_to_c[mates[c][y]] = c
    if c0 < 0:
        raise AuditError("No color pairs x and y")

    sigma = {}
    for c in range(n_colors):
        if c != c0:
            sc = y_partner_to_c.get(mates[c][x], -1)
            if sc < 0 or sc == c:
                raise AuditError("Invalid partner permutation sigma or unexpected 1-cycle")
            sigma[c] = sc

    orbits = []
    vis_c = set()
    for c in range(n_colors):
        if c != c0 and c not in vis_c:
            orb = []
            cur = c
            while cur not in vis_c:
                vis_c.add(cur)
                orb.append(cur)
                cur = sigma[cur]
            orbits.append(orb)

    if len(orbits[0]) > 1:
        bad_c = orbits[0][0]
        bad_mates = [list(r) for r in mates]
        ux = bad_mates[bad_c][x]
        uy = bad_mates[bad_c][y]
        bad_mates[bad_c][x], bad_mates[bad_c][ux] = uy, y
        bad_mates[bad_c][y], bad_mates[bad_c][uy] = ux, x
        dup_found = False
        seen_e = set()
        for r in bad_mates:
            for v in range(n_verts):
                if v < r[v]:
                    if (v, r[v]) in seen_e:
                        dup_found = True
                    seen_e.add((v, r[v]))
        if not dup_found:
            raise AuditError("Non-orbit swap failed to trigger edge collision")

    weights = {}
    for i in range(n_colors):
        ri = mates[i]
        for j in range(i + 1, n_colors):
            rj = mates[j]
            comp_id = [-1] * n_verts
            bip_cls = [0] * n_verts
            cid = 0
            for v in range(n_verts):
                if comp_id[v] < 0:
                    cur = v
                    parity = 0
                    while comp_id[cur] < 0:
                        comp_id[cur] = cid
                        bip_cls[cur] = parity
                        nxt = ri[cur] if parity == 0 else rj[cur]
                        cur = nxt
                        parity ^= 1
                    cid += 1
            if cid == 1:
                w = -1 if bip_cls[x] == bip_cls[y] else 0
            elif cid == 2:
                w = 1 if comp_id[x] != comp_id[y] else 0
            else:
                w = 0
            if (i == c0 or j == c0) and w != 0:
                raise AuditError("Fixed color c0 must have zero cut weight")
            weights[(i, j)] = w

    base_score = kotzig_eval_1f(mates)
    h = len(orbits)
    checked = 0
    for mask in range(1, 1 << (h - 1)):
        swapped = set()
        for idx in range(h - 1):
            if (mask >> idx) & 1:
                swapped.update(orbits[idx])
        cut_delta = 0
        for (i, j), w in weights.items():
            if (i in swapped) != (j in swapped):
                cut_delta += w
        new_mates = []
        for c in range(n_colors):
            row = list(mates[c])
            if c in swapped:
                ux = row[x]
                uy = row[y]
                row[x], row[y] = uy, ux
                row[uy], row[ux] = x, y
            new_mates.append(row)
        new_score = kotzig_eval_1f(new_mates)
        if new_score - base_score != cut_delta:
            raise AuditError("Signed max-cut delta disagreed with exact 1F recount")
        checked += 1
    return checked


def kotzig_obstructions_audit(p_list):
    edges_z12 = [
        (0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0),
        (6, 7), (7, 8), (8, 9), (9, 10), (10, 11), (11, 6),
    ]
    adj_full = [set() for _ in range(12)]
    adj_quot = [set() for _ in range(3)]
    for u, v in edges_z12:
        adj_full[u].add(v)
        adj_full[v].add(u)
        adj_quot[u % 3].add(v % 3)
        adj_quot[v % 3].add(u % 3)
    if len(adj_quot[0]) != 2 or len(adj_quot[1]) != 2 or len(adj_quot[2]) != 2:
        raise AuditError("CRT Z_12 mod 3 quotient should be connected triangle")
    vis = set()
    comps = 0
    for v in range(12):
        if v not in vis:
            comps += 1
            stack = [v]
            while stack:
                cur = stack.pop()
                if cur not in vis:
                    vis.add(cur)
                    stack.extend(adj_full[cur] - vis)
    if comps != 2:
        raise AuditError("CRT Z_12 counterexample must have 2 full components")

    for n_ord in (8, 12, 16):
        half = n_ord // 2
        fpf_invols = [("rot", half)] + [("ref", s) for s in range(1, n_ord, 2)]
        for kind, param in fpf_invols:
            fixed_colors = []
            for v in range(n_ord):
                vn = (v + 1) % n_ord
                if kind == "rot":
                    zv = (v + param) % n_ord
                    zvn = (vn + param) % n_ord
                else:
                    zv = (param - v) % n_ord
                    zvn = (param - vn) % n_ord
                if {v, vn} == {zv, zvn}:
                    fixed_colors.append(v & 1)
                else:
                    img_idx = zv if zvn == (zv + 1) % n_ord else zvn
                    if (img_idx & 1) != (v & 1):
                        raise AuditError("4|N FPF involution swapped cycle edge colors")
            if len(fixed_colors) not in (0, 2):
                raise AuditError("4|N FPF involution fixed edge count not in {0, 2}")
            if len(fixed_colors) == 2 and fixed_colors[0] != fixed_colors[1]:
                raise AuditError("4|N reflection fixed edges had opposite colors")

    for p_small in (5, 7):
        for perm in itertools.permutations(range(1, p_small)):
            path = (0,) + perm
            for i in range(1, p_small - 1):
                for j in range(i + 1, p_small - 1):
                    a, b = path[i - 1], path[i]
                    c, d = path[j], path[j + 1]
                    old_d = sorted([
                        min((b - a) % p_small, (a - b) % p_small),
                        min((d - c) % p_small, (c - d) % p_small),
                    ])
                    new_d = sorted([
                        min((c - a) % p_small, (a - c) % p_small),
                        min((d - b) % p_small, (b - d) % p_small),
                    ])
                    if old_d == new_d:
                        raise AuditError("Odd-cycle internal 2-opt preserved undirected diffs")

    rev_hits = {}
    for p in p_list:
        if (p & 1) == 0 or p < 3:
            raise AuditError("kotzig_obstructions_audit requires odd p >= 3")
        w_path = [0]
        for k in range(1, (p - 1) // 2 + 1):
            w_path.append(k)
            w_path.append(p - k)
        hits = []
        for j in range(1, p - 1):
            if (w_path[0] + w_path[j] - 2 * w_path[j + 1]) % p == 0:
                hits.append(j)
        rev_hits[p] = hits
    return rev_hits


def kotzig_dipole_shift_row(row, p, d_shift, flip):
    n_verts = 2 * p + 2
    if len(row) != n_verts or flip not in (0, 1):
        raise AuditError("kotzig_dipole_shift_row invalid arguments")
    out = [-1] * n_verts
    for v in range(n_verts):
        u = row[v]
        if v < 2 * p:
            vr = ((v >> 1) + d_shift) % p
            vl = (v & 1) ^ flip
            nv = 2 * vr + vl
        else:
            nv = v
        if u < 2 * p:
            ur = ((u >> 1) + d_shift) % p
            ul = (u & 1) ^ flip
            nu = 2 * ur + ul
        else:
            nu = u
        out[nv] = nu
    return out


def kotzig_dipole_walecki_audit(p, mask, expected_sha):
    if (p & 1) == 0 or p < 3:
        raise AuditError("kotzig_dipole_walecki_audit requires odd p >= 3")
    half = (p - 1) // 2
    n_verts = 2 * p + 2
    pole0 = 2 * p
    pole1 = 2 * p + 1

    w_path = [0]
    for k in range(1, half + 1):
        w_path.append(k)
        w_path.append(p - k)

    seen_cls = set()
    layer = 0
    f_seed = [-1] * n_verts
    v_first = 2 * w_path[0] + layer
    f_seed[pole0] = v_first
    f_seed[v_first] = pole0

    for idx in range(p - 1):
        u_res = w_path[idx]
        v_res = w_path[idx + 1]
        diff = (v_res - u_res) % p
        cls_d = diff if diff <= half else p - diff
        first_occ = cls_d not in seen_cls
        seen_cls.add(cls_d)
        bit_on = ((mask >> (cls_d - 1)) & 1) == 1
        same_layer = bit_on if first_occ else (not bit_on)
        out_layer = 1 - layer
        next_in_layer = out_layer if same_layer else (1 - out_layer)
        u_v = 2 * u_res + out_layer
        v_v = 2 * v_res + next_in_layer
        f_seed[u_v] = v_v
        f_seed[v_v] = u_v
        layer = next_in_layer

    v_last = 2 * w_path[-1] + (1 - layer)
    f_seed[v_last] = pole1
    f_seed[pole1] = v_last

    f0 = [-1] * n_verts
    for x in range(p):
        f0[2 * x] = 2 * x + 1
        f0[2 * x + 1] = 2 * x
    f0[pole0] = pole1
    f0[pole1] = pole0

    mates = [f0]
    for d_s in range(p):
        mates.append(kotzig_dipole_shift_row(f_seed, p, d_s, 0))
    for d_s in range(p):
        mates.append(kotzig_dipole_shift_row(f_seed, p, d_s, 1))

    g_pass = 0
    for d_s in range(1, half + 1):
        for flip in (0, 1):
            cand = kotzig_dipole_shift_row(f_seed, p, d_s, flip)
            cur = 0
            steps = 0
            while True:
                cur = cand[f_seed[cur]]
                steps += 2
                if cur == 0 or steps > n_verts:
                    break
            if cur == 0 and steps == n_verts:
                g_pass += 1

    formula_score = 3 * p + 2 * p * g_pass
    if expected_sha != "":
        exact_score = kotzig_eval_1f(mates)
        if exact_score != formula_score:
            raise AuditError("Dipole formula 3p + 2pg disagreed with full 1F evaluation")
        raw_bytes = bytes(v for row in mates for v in row)
        sha = hashlib.sha256(raw_bytes).hexdigest()
        if sha != expected_sha:
            raise AuditError("Dipole Walecki witness SHA-256 mismatch")
        comp_mask = ((1 << half) - 1) ^ mask
        comp_g, comp_score = kotzig_dipole_walecki_audit(p, comp_mask, "")
        if comp_g != g_pass or comp_score != formula_score:
            raise AuditError("Walecki bitwise complement symmetry failed")
    return (g_pass, formula_score)


# === END PRODUCTION CORE ===


def require(cond, msg):
    if not cond:
        raise AuditError(msg)


def run_mutation_probe():
    require(v2_int(24) == 3 and v2_int(-40) == 3 and v2_int(0) == BIG_VAL, "v2 probe")
    require(odd_inv_2adic(13, 32) * 13 % (1 << 32) == 1, "odd_inv probe")
    require(vpi_pair_mod(4, 2, 8) == 3 and vpi_pair_mod(0, 0, 8) == 16, "vpi probe")
    require(rat_norm(-18, -24) == (3, 4) and rat_norm(0, -5) == (0, 1), "rat_norm probe")
    require(rat_op((1, 3), (1, 6), 0) == (1, 2), "rat_op add")
    require(rat_op((3, 4), (1, 4), 1) == (1, 2), "rat_op sub")
    require(rat_op((2, 3), (9, 4), 2) == (3, 2), "rat_op mul")
    require(rat_op((2, 3), (4, 9), 3) == (3, 2), "rat_op div")
    require((fp_inv(17, 157) * 17) % 157 == 1, "fp_inv probe")
    require(fp_poly_gcd_deg([1, 2, 1], [1, 1], 157) == 1, "gcd deg 1")
    require(fp_poly_gcd_deg([2, 0, 1], [1, 1], 157) == 0, "gcd deg 0")
    require(fp_newton_interp([2, 6, 12], 157) == [2, 3, 1], "newton interp probe")
    require(jc2_check_eq1_and_series(14) > 50, "jc2 series probe")
    c6 = jc2_critical_bivar_cert(6)
    require(c6 == (6, 0, 4, -4, -3, -2, "CLOSED"), "jc2 crit q=6")
    require(jc2_bt_resultant_modp(3, 157) == 4, "jc2 bt q=3")
    require(b22_fourth_corner_audit((1, 2, 3, 5, 6)) == (True, 10, 2, 2), "b22 H_x")
    require(b22_fourth_corner_audit((1, 2, 3, 4, 5))[0] is False, "b22 non-B22")
    require(b22_commutation_dispersion_sweep(10) == 720, "b22 sweep 10")
    s_cnt, j_cnt, fl_20 = b22_prefix_jump_audit(20, 141, 50)
    require(s_cnt == 38 and j_cnt > 10 and fl_20[20] == (36, 11), "b22 prefix 20")
    gk6 = [
        [5, 4, 3, 2, 1, 0],
        [2, 5, 0, 4, 3, 1],
        [4, 3, 5, 1, 0, 2],
        [1, 0, 4, 5, 2, 3],
        [3, 2, 1, 0, 5, 4],
    ]
    require(kotzig_eval_1f(gk6) == 10, "kotzig gk6")
    k88_m = kotzig_build_k88_start()
    require(len(k88_m) == 87, "k88 start len")
    imp8 = [[2, 3, 0, 1, 5, 4, 7, 6], [1, 0, 3, 2, 6, 7, 4, 5], [3, 2, 1, 0, 7, 6, 5, 4], [4, 5, 6, 7, 0, 1, 2, 3], [5, 4, 7, 6, 1, 0, 3, 2], [6, 7, 4, 5, 2, 3, 0, 1], [7, 6, 5, 4, 3, 2, 1, 0]]
    require(kotzig_two_vertex_swap_audit(imp8, 0, 3) == 3, "kotzig swap imp8")
    hits = kotzig_obstructions_audit((43, 47))
    require(hits[43] == [] and hits[47] == [30], "kotzig obs")
    sh_row = kotzig_dipole_shift_row([6, 3, 4, 1, 2, 7, 0, 5], 3, 1, 1)
    require(sh_row == [7, 5, 4, 6, 2, 1, 3, 0], "kotzig shift probe")
    g5, sc5 = kotzig_dipole_walecki_audit(
        5,
        1,
        "0ff478841ed518dbd0f9b5742b016456110b0e94ac33b7255d1a9b281f3e0678",
    )
    require(g5 == 3 and sc5 == 45, "kotzig dipole p=5")


MUTATIONS = [
    (
        'v2_int',
        'ax = -x if x < 0 else x\n    val = (ax & (-ax)).bit_length() - 1',
        'ax = -x if x < 0 else x\n    val = (ax & (-ax)).bit_length()',
    ),
    (
        'v2_int',
        'if x == 0:\n        return BIG_VAL',
        'if x == 0:\n        return 0',
    ),
    (
        'odd_inv_2adic',
        'step_mod = 1 << step_bits\n        x = (x * (2 - a_mod * x)) % step_mod',
        'step_mod = 1 << step_bits\n        x = (x * (2 + a_mod * x)) % step_mod',
    ),
    (
        'odd_inv_2adic',
        'cur = 1\n    while cur < bits:',
        'cur = 1\n    while cur < 1:',
    ),
    (
        'vpi_pair_mod',
        'ym = y & mask\n    vx = (pbits << 1) if xm == 0 else (v2_int(xm) << 1)',
        'ym = y & mask\n    vx = (pbits << 1) if xm == 0 else (v2_int(xm) << 2)',
    ),
    (
        'vpi_pair_mod',
        'vy = ((pbits << 1) + 1) if ym == 0 else (1 + (v2_int(ym) << 1))\n    return vx if vx < vy else vy',
        'vy = ((pbits << 1) + 1) if ym == 0 else (1 + (v2_int(ym) << 1))\n    return vx if vx > vy else vy',
    ),
    (
        'rat_norm',
        'g = math.gcd(abs(num), den)\n    rn = num // g',
        'g = math.gcd(abs(num), den)\n    rn = num // g + 1',
    ),
    (
        'rat_norm',
        'if num == 0:\n        return (0, 1)',
        'if num == 0:\n        return (1, 1)',
    ),
    (
        'rat_op',
        'if mode == 0:\n        return rat_norm(an * bd + bn * ad, ad * bd)',
        'if mode == 0:\n        return rat_norm(an * bd - bn * ad, ad * bd)',
    ),
    (
        'rat_op',
        'if mode == 2:\n        return rat_norm(an * bn, ad * bd)',
        'if mode == 2:\n        return rat_norm(an + bn, ad * bd)',
    ),
    (
        'fp_inv',
        'r0, r1 = r1, r0 - q * r1\n        t0, t1 = t1, t0 - q * t1',
        'r0, r1 = r1, r0 - q * r1\n        t0, t1 = t1, t0 + q * t1',
    ),
    (
        'fp_inv',
        't0, t1 = 0, 1\n    while r1 != 0:',
        't0, t1 = 1, 0\n    while r1 != 0:',
    ),
    (
        'fp_poly_gcd_deg',
        'pos = shift + idx\n                a[pos] = (a[pos] - fac * b[idx]) % p',
        'pos = shift + idx\n                a[pos] = (a[pos] + fac * b[idx]) % p',
    ),
    (
        'fp_poly_gcd_deg',
        'raise AuditError("fp_poly_gcd_deg unexpected empty remainder")\n    return len(a) - 1',
        'raise AuditError("fp_poly_gcd_deg unexpected empty remainder")\n    return len(a)',
    ),
    (
        'fp_newton_interp',
        'for idx in range(len(dd) - 1):\n                nd.append(((dd[idx + 1] - dd[idx]) * inv_step) % p)',
        'for idx in range(len(dd) - 1):\n                nd.append(((dd[idx + 1] + dd[idx]) * inv_step) % p)',
    ),
    (
        'fp_newton_interp',
        'for idx in range(len(basis)):\n                nb[idx] = (nb[idx] - k * basis[idx]) % p',
        'for idx in range(len(basis)):\n                nb[idx] = (nb[idx] + k * basis[idx]) % p',
    ),
    (
        'jc2_check_eq1_and_series',
        'rhs[deg] += -6 * t_test[i] * p_test[j] + 3 * t_test[i] * t_test[j]\n    rhs[1] -= 3',
        'rhs[deg] += -6 * t_test[i] * p_test[j] + 3 * t_test[i] * t_test[j]\n    rhs[1] -= 1',
    ),
    (
        'jc2_check_eq1_and_series',
        'conv = rat_op(conv, rat_op(c_ser[a], c_ser[n - a], 2), 0)\n        base = (3, 1) if n == 1 else (0, 1)',
        'conv = rat_op(conv, rat_op(c_ser[a], c_ser[n - a], 2), 0)\n        base = (5, 1) if n == 1 else (0, 1)',
    ),
    (
        'jc2_critical_bivar_cert',
        'for n in range(1, max_n + 1):\n        rhs = 3 if n == 1 else 0',
        'for n in range(1, max_n + 1):\n        rhs = 6 if n == 1 else 0',
    ),
    (
        'jc2_critical_bivar_cert',
        'maskw = (1 << work_bits) - 1\n            shift2 = 9 * h',
        'maskw = (1 << work_bits) - 1\n            shift2 = 2 * h',
    ),
    (
        'jc2_bt_resultant_modp',
        'for b in b_roots:\n        c_val = (3 * (1 - b)) % p',
        'for b in b_roots:\n        c_val = (3 * (1 + b)) % p',
    ),
    (
        'jc2_bt_resultant_modp',
        'for g in g_roots:\n            denom_yq = (q * g + 2 * q + 2) % p',
        'for g in g_roots:\n            denom_yq = (q * g + 2 * q + 1) % p',
    ),
    (
        'b22_fourth_corner_audit',
        'if len(lst) == 2:\n                    return (False, 0, 0, 0)',
        'if len(lst) == 3:\n                    return (False, 0, 0, 0)',
    ),
    (
        'b22_fourth_corner_audit',
        'if total_edges != 4 * d4 + d3:\n        raise AuditError',
        'if total_edges != 4 * d4 + 2 * d3:\n        raise AuditError',
    ),
    (
        'b22_verify_6vertex_32768',
        'def b22_verify_6vertex_32768():\n    p5 = [1, 5, 25, 125, 625, 3125]',
        'def b22_verify_6vertex_32768():\n    p5 = [1, 2, 4, 8, 16, 32]',
    ),
    (
        'b22_verify_6vertex_32768',
        'if tf_count != 5789:\n        raise AuditError',
        'if tf_count != 5788:\n        raise AuditError',
    ),
    (
        'b22_commutation_dispersion_sweep',
        'if 12 * sum_st < e_cnt * sum_ab:\n                    raise AuditError',
        'if 2 * sum_st < e_cnt * sum_ab:\n                    raise AuditError',
    ),
    (
        'b22_commutation_dispersion_sweep',
        'for cnt in charges.values():\n                if cnt > 2:',
        'for cnt in charges.values():\n                if cnt > 0:',
    ),
    (
        'b22_prefix_jump_audit',
        'raise AuditError("b22_prefix_jump_audit invalid args")\n    scale = 2 * limit_l * limit_l + 1',
        'raise AuditError("b22_prefix_jump_audit invalid args")\n    scale = limit_l + 1',
    ),
    (
        'b22_prefix_jump_audit',
        'nh = gap_sc if gap_sc < hist_sc else hist_sc\n            nb = (eb | (1 << j)) << j',
        'nh = gap_sc if gap_sc < hist_sc else hist_sc\n            nb = eb << j',
    ),
    (
        'kotzig_eval_1f',
        'while True:\n                cur = r2[r1[cur]]',
        'while True:\n                cur = r1[r1[cur]]',
    ),
    (
        'kotzig_eval_1f',
        'cur = r2[r1[cur]]\n                steps += 2',
        'cur = r2[r1[cur]]\n                steps += 1',
    ),
    (
        'kotzig_build_k88_start',
        'holes = (0, 1, -1, 2, -2)\n    closed = {0: 1, 10: 2}',
        'holes = (0, 1, -1, 2, -2)\n    closed = {0: 2, 10: 2}',
    ),
    (
        'kotzig_build_k88_start',
        'step = (2 * h_dir) % p\n        free_v = (c_cl + h_dir) % p',
        'step = (2 * h_dir) % p\n        free_v = (c_cl - h_dir) % p',
    ),
    (
        'kotzig_two_vertex_swap_audit',
        'if cid == 1:\n                w = -1 if bip_cls[x] == bip_cls[y] else 0',
        'if cid == 1:\n                w = 1 if bip_cls[x] == bip_cls[y] else 0',
    ),
    (
        'kotzig_two_vertex_swap_audit',
        'elif cid == 2:\n                w = 1 if comp_id[x] != comp_id[y] else 0',
        'elif cid == 2:\n                w = -1 if comp_id[x] != comp_id[y] else 0',
    ),
    (
        'kotzig_obstructions_audit',
        'if comps != 2:\n        raise AuditError',
        'if comps != 1:\n        raise AuditError',
    ),
    (
        'kotzig_obstructions_audit',
        'for j in range(1, p - 1):\n            if (w_path[0] + w_path[j] - 2 * w_path[j + 1]) % p == 0:',
        'for j in range(1, p - 1):\n            if (w_path[0] + w_path[j] + 2 * w_path[j + 1]) % p == 0:',
    ),
    (
        'kotzig_dipole_shift_row',
        'if v < 2 * p:\n            vr = ((v >> 1) + d_shift) % p',
        'if v < 2 * p:\n            vr = ((v >> 1) - d_shift) % p',
    ),
    (
        'kotzig_dipole_shift_row',
        'vr = ((v >> 1) + d_shift) % p\n            vl = (v & 1) ^ flip',
        'vr = ((v >> 1) + d_shift) % p\n            vl = (v & 1) ^ 1',
    ),
    (
        'kotzig_dipole_walecki_audit',
        'formula_score = 3 * p + 2 * p * g_pass\n    if expected_sha != "":',
        'formula_score = 3 * p + p * g_pass\n    if expected_sha != "":',
    ),
    (
        'kotzig_dipole_walecki_audit',
        'same_layer = bit_on if first_occ else (not bit_on)\n        out_layer = 1 - layer',
        'same_layer = bit_on if first_occ else (not bit_on)\n        out_layer = layer',
    ),
]

def audit_ast_and_mutations(src_path):
    raw = src_path.read_bytes()
    require(not raw.startswith(b"\xef\xbb\xbf"), "UTF-8 BOM forbidden")
    require(b"\r" not in raw, "CR/CRLF line endings forbidden")
    lines_b = raw.split(b"\n")
    max_line_b = max(len(line) for line in lines_b)
    require(max_line_b <= 240, "Line exceeded 240 UTF-8 bytes")

    src = raw.decode("utf-8")
    marker = "# === END " + "PRODUCTION CORE ==="
    require(src.count(marker) == 1, "Missing unique END PRODUCTION CORE marker")
    marker_line = src[: src.index(marker)].count("\n") + 1

    tree = ast.parse(src)
    prod_funcs = {}
    for node in ast.walk(tree):
        require(not isinstance(node, ast.Assert), "ast.Assert forbidden")
        require(not isinstance(node, ast.Div), "ast.Div forbidden")
        if hasattr(ast, "Match"):
            require(not isinstance(node, getattr(ast, "Match")), "ast.Match forbidden")
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            raise AuditError("float constant forbidden")
        if isinstance(node, ast.Attribute):
            require(node.attr not in ("bit_count", "pairwise"), "Py3.10+ attr forbidden")
        if isinstance(node, ast.Call):
            if isinstance(node.func, ast.Name) and node.func.id == "float":
                raise AuditError("float() call forbidden")
            if isinstance(node.func, ast.Name) and node.func.id == "zip":
                for kw in node.keywords:
                    require(kw.arg != "strict", "zip(strict=...) forbidden")
            if isinstance(node.func, ast.Name) and node.func.id == "pow" and len(node.args) >= 2:
                exp_arg = node.args[1]
                if isinstance(exp_arg, ast.UnaryOp) and isinstance(exp_arg.op, ast.USub):
                    raise AuditError("negative pow() exponent forbidden")
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow):
            if isinstance(node.right, ast.UnaryOp) and isinstance(node.right.op, ast.USub):
                raise AuditError("negative ** exponent forbidden")
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
            if node.lineno < marker_line:
                require(node.col_offset == 0, "Nested function def forbidden in production core")
                prod_funcs[node.name] = (node.lineno, node.end_lineno)

    require(len(prod_funcs) == 21, "Expected exactly 21 production functions")
    mut_per_fn = {fn: 0 for fn in prod_funcs}
    seen_anchors = set()
    killed = 0

    for fn_name, old_s, new_s in MUTATIONS:
        require(fn_name in prod_funcs, "Mutation targets unknown production function")
        require(old_s != new_s, "Tautological mutation")
        require(old_s not in seen_anchors, "Duplicate mutation anchor")
        seen_anchors.add(old_s)
        require(src.count(old_s) == 1, "Mutation anchor not unique in source: " + old_s)
        pos = src.index(old_s)
        anchor_line = src[:pos].count("\n") + 1
        lo, hi = prod_funcs[fn_name]
        require(lo <= anchor_line <= hi, "Mutation anchor outside target function span")

        mut_src = src.replace(old_s, new_s, 1)
        ns = {"__name__": "__mut__"}
        exec(compile(mut_src, "<mutation>", "exec"), ns)
        mut_err = ns["AuditError"]
        caught = False
        try:
            ns["run_mutation_probe"]()
            if fn_name == "b22_verify_6vertex_32768":
                ns["b22_verify_6vertex_32768"]()
        except mut_err:
            caught = True
        except Exception as exc:
            raise AuditError(
                "Mutation in " + fn_name + " crashed with non-AuditError: " + type(exc).__name__
            ) from exc
        require(caught, "Mutation survived in " + fn_name + ": " + old_s)
        mut_per_fn[fn_name] += 1
        killed += 1

    for fn_name, cnt in mut_per_fn.items():
        require(cnt >= 2, "Production function has < 2 killed mutations: " + fn_name)
    return (len(prod_funcs), killed, max_line_b)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")

    src_path = pathlib.Path(__file__).resolve()

    a1_pairs = jc2_check_eq1_and_series(20)
    crit_expected = {
        6: (6, 0, 4, -4, -3, -2, "CLOSED"),
        10: (10, 0, 10, -10, -9, -6, "CLOSED"),
        12: (12, 0, 21, -21, -20, -19, "CLOSED"),
        14: (14, 1, 10, -20, None, -19, "OPEN"),
        18: (18, 0, 22, -22, -21, -18, "CLOSED"),
        20: (20, 0, 41, -41, -40, -37, "CLOSED"),
        22: (22, 0, 26, -26, -25, -23, "CLOSED"),
        24: (24, 1, 71, -71, -70, -65, "CLOSED"),
        26: (26, 1, 32, -32, -31, -29, "CLOSED"),
        28: (28, 0, 59, -59, -58, -55, "CLOSED"),
        30: (30, 1, 36, -36, -35, -33, "CLOSED"),
    }
    for q_val, exp_tup in sorted(crit_expected.items()):
        got_tup = jc2_critical_bivar_cert(q_val)
        require(got_tup == exp_tup, "JC2 critical certificate mismatch at q=" + str(q_val))

    primes_3_50 = [
        157, 167, 167, 227, 157, 181, 167, 157, 157, 191, 191, 157,
        167, 167, 179, 179, 191, 157, 157, 191, 167, 167, 181, 157,
        157, 167, 191, 157, 157, 167, 191, 157, 179, 157, 167, 157,
        157, 191, 193, 191, 157, 167, 157, 167, 181, 157, 167, 193,
    ]
    total_bt_pairs = 0
    for idx, p_val in enumerate(primes_3_50):
        total_bt_pairs += jc2_bt_resultant_modp(3 + idx, p_val)
    require(total_bt_pairs == 192, "Expected 192/192 root pairs in Section 5")

    tf_6v = b22_verify_6vertex_32768()
    b22_13_cnt = b22_commutation_dispersion_sweep(13)
    require(b22_13_cnt == 3857, "Expected 3857 B2[2] subsets of [1..13]")

    w459 = (
        1, 2, 3, 5, 6, 8, 12, 15, 20, 25, 31, 33, 45, 55, 61, 72, 82, 97,
        106, 113, 137, 145, 159, 183, 203, 215, 237, 244, 266, 299,
        312, 334, 360, 382, 408, 431,
    )
    ok_w, edges_w, d4_w, d3_w = b22_fourth_corner_audit(w459)
    require(ok_w and len(w459) == 36, "L=459 36-point witness invalid")
    min_wn, min_wd = 36 * 36, 459
    for j_pos in range(8, 460):
        cnt_j = sum(1 for x in w459 if x <= j_pos)
        if cnt_j * cnt_j * min_wd < min_wn * j_pos:
            min_wn, min_wd = cnt_j * cnt_j, j_pos
    require(rat_norm(min_wn, min_wd) == (841, 298), "L=459 witness ratio != 841/298")

    seed_cnt, jump_cnt, fl_table = b22_prefix_jump_audit(460, 141, 50)
    require(seed_cnt == 38 and jump_cnt == 2371483, "Prefix seed/jump count mismatch")
    expected_bands = [
        (265, 265, (784, 265)),
        (266, 266, (56, 19)),
        (267, 286, (784, 267)),
        (287, 287, (841, 287)),
        (288, 288, (841, 288)),
        (289, 289, (841, 289)),
        (290, 330, (729, 251)),
        (331, 331, (961, 331)),
        (332, 332, (961, 332)),
        (333, 354, (361, 125)),
        (355, 355, (1024, 355)),
        (356, 356, (256, 89)),
        (357, 357, (1024, 357)),
        (358, 358, (512, 179)),
        (359, 359, (1024, 359)),
        (360, 360, (128, 45)),
        (361, 383, (1024, 361)),
        (384, 384, (363, 128)),
        (385, 385, (99, 35)),
        (386, 459, (841, 298)),
    ]
    for l_lo, l_hi, exp_f in expected_bands:
        for l_idx in range(l_lo, l_hi + 1):
            require(fl_table[l_idx] == exp_f, "Prefix table mismatch at L=" + str(l_idx))
    require(fl_table[460] is None, "F_460 must fall below 141/50")

    k88_start = kotzig_build_k88_start()
    swap_masks_k88 = kotzig_two_vertex_swap_audit(k88_start, 0, 83)
    require(swap_masks_k88 >= 1, "Expected nontrivial swap masks on K88 start")
    rev_map = kotzig_obstructions_audit((43, 47, 49))
    require(rev_map == {43: [], 47: [30], 49: []}, "Walecki prefix reversal map mismatch")

    w88 = kotzig_dipole_walecki_audit(
        43,
        419430,
        "82cab0bb34aec43f9aefc6a1f00fc1342a542db257429da9b738fdb1d3e3dfa0",
    )
    w96 = kotzig_dipole_walecki_audit(
        47,
        1271001,
        "a17242718f44a694fa0345d0c40ee2a4c29035d5107ae17628cd1a0a1a99e606",
    )
    w100 = kotzig_dipole_walecki_audit(
        49,
        205007,
        "30751237aa3c501856b545de01bb7498031e9db159d0954911c01b02505ac574",
    )
    require(w88 == (34, 3053), "K88 Walecki champion mismatch")
    require(w96 == (36, 3525), "K96 Walecki champion mismatch")
    require(w100 == (32, 3283), "K100 Walecki champion mismatch")

    fn_cnt, mut_cnt, max_lb = audit_ast_and_mutations(src_path)

    print("JC2_E158_KOTZIG_AUD_ZERO_CODE_SHARING_VERIFY=PASS")
    print(f"TARGET_A_JC2: series_entries={a1_pairs} crit_closed=10/11 bt_root_pairs={total_bt_pairs}/192")
    print(f"TARGET_B_ERDOS158: tf_6v={tf_6v}/32768 b22_13={b22_13_cnt} seeds={seed_cnt} jumps={jump_cnt} F459=841/298")
    print(f"TARGET_C_KOTZIG: k88_start=3417/3741 swap_masks={swap_masks_k88} walecki={w88[1]},{w96[1]},{w100[1]} edges459={edges_w} d4={d4_w} d3={d3_w}")
    print(f"verification_standard_AST_MUTATION_GATE: prod_funcs={fn_cnt}/21 killed={mut_cnt}/42 div=0 float=0 assert=0 max_line_bytes={max_lb}")


if __name__ == "__main__":
    main()
