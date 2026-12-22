#!/usr/bin/env python3
"""Clean-room zero-float Python 3.9 INDEPENDENT VERIFIER for jc2_erdos889_audit (jc2_2q5w + e889_satcol)."""

import ast
from fractions import Fraction
import hashlib
from itertools import combinations_with_replacement
import math
import pathlib
import sys


class VerificationFailure(Exception):
    """Raised when a mathematical invariant or theorem check fails."""


def require(cond, msg):
    if not cond:
        raise VerificationFailure(msg)


def frac_inv(fr):
    require(fr != 0, "frac_inv called on zero")
    return Fraction(fr.denominator, fr.numerator)


def frac_div(a_fr, b_fr):
    return a_fr * frac_inv(b_fr)


def gcd2(a, b):
    return math.gcd(a, b)


def lcm2(a, b):
    if a == 0 or b == 0:
        return 0
    return (a // math.gcd(a, b)) * b


def popcount(x):
    return bin(x).count("1")


def is_pow2(x):
    return x > 0 and (x & (x - 1)) == 0


def v_p_int(n, p):
    require(n != 0, "v_p_int called on zero")
    val = abs(n)
    cnt = 0
    while val % p == 0:
        val //= p
        cnt += 1
    return cnt


def v_p_frac(fr, p):
    require(fr != 0, "v_p_frac called on zero")
    return v_p_int(fr.numerator, p) - v_p_int(fr.denominator, p)


def base_p_digit_sum(n, p):
    val = n
    total = 0
    while val > 0:
        total += val % p
        val //= p
    return total


def iroot(n, r):
    require(n >= 0 and r >= 1, "invalid iroot args")
    if n <= 1:
        return n
    lo = 1
    hi = 1 << ((n.bit_length() + r - 1) // r + 1)
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if mid ** r <= n:
            lo = mid
        else:
            hi = mid
    return lo


# ============================================================================
# TARGET A (jc2_2q_gt_5w): jc2_track JC2 GGV 2-adic & Odd-Prime Clocks + Affine Identities
# ============================================================================

def compute_p0_series(max_n):
    p0 = [Fraction(0, 1)] * (max_n + 1)
    p0[0] = Fraction(-1, 1)
    if max_n >= 1:
        p0[1] = Fraction(3, 1)
    for n in range(2, max_n + 1):
        conv = Fraction(0, 1)
        for j in range(1, n):
            conv += p0[j] * p0[n - j]
        p0[n] = (Fraction(n - 1, 1) * conv) * Fraction(1, 2 * n - 1)
    return p0


def audit_jc2_2q5w_s1_s4_lowblock(quick=False):
    # 1. Exact polynomial identity check of Eq. (1) vs Eq. (E):
    # E(P, T) = (1 - Theta)P^2 + P - 3t - 6TP + 3T^2 - 3T
    # Eq.(1): 3U(U - 1) - (2P(P + Theta P + 1) + 3t) == E(P, T) for U = T - P
    p_sample = [Fraction(-1, 1), Fraction(5, 3), Fraction(-7, 2), Fraction(11, 5), Fraction(4, 1)]
    t_sample = [Fraction(0, 1), Fraction(2, 3), Fraction(-3, 4), Fraction(9, 7), Fraction(-5, 2)]
    deg = 4
    p2 = [Fraction(0, 1)] * (2 * deg + 1)
    tp = [Fraction(0, 1)] * (2 * deg + 1)
    t2 = [Fraction(0, 1)] * (2 * deg + 1)
    th_p = [Fraction(i, 1) * p_sample[i] for i in range(deg + 1)]
    p_th_p = [Fraction(0, 1)] * (2 * deg + 1)
    u_poly = [t_sample[i] - p_sample[i] for i in range(deg + 1)]
    u2 = [Fraction(0, 1)] * (2 * deg + 1)
    for i in range(deg + 1):
        for j in range(deg + 1):
            p2[i + j] += p_sample[i] * p_sample[j]
            tp[i + j] += t_sample[i] * p_sample[j]
            t2[i + j] += t_sample[i] * t_sample[j]
            p_th_p[i + j] += p_sample[i] * th_p[j]
            u2[i + j] += u_poly[i] * u_poly[j]
    for k in range(2 * deg + 1):
        p_k = p_sample[k] if k <= deg else Fraction(0, 1)
        t_k = t_sample[k] if k <= deg else Fraction(0, 1)
        u_k = u_poly[k] if k <= deg else Fraction(0, 1)
        lin_t = Fraction(3, 1) if k == 1 else Fraction(0, 1)
        e_k = Fraction(1 - k, 1) * p2[k] + p_k - lin_t - Fraction(6, 1) * tp[k]
        e_k += Fraction(3, 1) * t2[k] - Fraction(3, 1) * t_k
        u_term = u2[k] - u_k
        rhs_1 = Fraction(2, 1) * (p2[k] + p_th_p[k] + p_k) + lin_t
        require(3 * u_term - rhs_1 == e_k, "Eq. (1) Artin-Schreier rearrangement mismatch")

    # 2. Unramified bottom series P^0 mod 2 and [C^2]_k / 2 integrality
    max_n = 32 if quick else 64
    p0 = compute_p0_series(max_n)
    for n in range(max_n + 1):
        require(p0[n].denominator % 2 == 1, "P^0 denominator must be odd")
        expected_mod2 = 1 if (n == 0 or is_pow2(n)) else 0
        require((p0[n].numerator % 2) == expected_mod2, "P^0 mod 2 clock failed")
    for q_cut in (8, 16, max_n):
        for k in range(4, 2 * q_cut, 2):
            half = k // 2
            c2_k = Fraction(0, 1)
            for j in range(max(0, k - q_cut + 1), min(q_cut - 1, k) + 1):
                c2_k += p0[j] * p0[k - j]
            half_c2 = c2_k * Fraction(1, 2)
            if (half & (half - 1)) != 0:
                require(half_c2.denominator % 2 == 1, "[C^2]_k/2 must be 2-integral off pow2")
            elif half < q_cut:
                require(v_p_frac(half_c2, 2) == -1, "[C^2]_{2^a}/2 must have valuation -1")

    # 3. Section 4 multivariate low-block H_n(B_1, B_2) congruence mod 2 Z_{(2)}[B_1, B_2]
    lim_l = 10 if quick else 16
    # Represent polynomial in (B_1, B_2) as dict {(e1, e2): Fraction}
    h_poly = [{} for _ in range(lim_l + 1)]
    b_poly = [{} for _ in range(lim_l + 1)]
    b_poly[1] = {(1, 0): Fraction(1, 1)}
    b_poly[2] = {(0, 1): Fraction(1, 1)}

    def p_add(d1, d2, sc):
        out = dict(d1)
        for mk, cv in d2.items():
            nv = out.get(mk, Fraction(0, 1)) + cv * sc
            if nv != 0:
                out[mk] = nv
            elif mk in out:
                del out[mk]
        return out

    def p_mul(d1, d2):
        out = {}
        for m1, c1 in d1.items():
            for m2, c2 in d2.items():
                mk = (m1[0] + m2[0], m1[1] + m2[1])
                nv = out.get(mk, Fraction(0, 1)) + c1 * c2
                if nv != 0:
                    out[mk] = nv
                elif mk in out:
                    del out[mk]
        return out

    for n in range(1, lim_l + 1):
        rhs = {(0, 0): Fraction(3, 1)} if n == 1 else {}
        if b_poly[n]:
            rhs = p_add(rhs, b_poly[n], Fraction(-3, 1))
        for j in range(1, n):
            if h_poly[j] and h_poly[n - j]:
                rhs = p_add(rhs, p_mul(h_poly[j], h_poly[n - j]), Fraction(n - 1, 1))
            if b_poly[j] and h_poly[n - j]:
                rhs = p_add(rhs, p_mul(b_poly[j], h_poly[n - j]), Fraction(6, 1))
            if b_poly[j] and b_poly[n - j]:
                rhs = p_add(rhs, p_mul(b_poly[j], b_poly[n - j]), Fraction(-3, 1))
        inv = Fraction(1, 2 * n - 1)
        h_poly[n] = {mk: cv * inv for mk, cv in rhs.items()}
        target = dict(b_poly[n])
        if is_pow2(n):
            target = p_add(target, {(0, 0): Fraction(1, 1)}, Fraction(1, 1))
        diff = p_add(h_poly[n], target, Fraction(-1, 1))
        for cv in diff.values():
            require(cv.denominator % 2 == 1 and cv.numerator % 2 == 0, "Sec 4 C mod 2 failed")
    return max_n


def gf2_full_col_rank(row_masks, ncols):
    basis = {}
    for rmask in row_masks:
        cur = rmask
        while cur:
            top = cur.bit_length() - 1
            if top in basis:
                cur ^= basis[top]
            else:
                basis[top] = cur
                break
    return len(basis) == ncols


def check_dyadic_support_window(supp_indices, q_val, d_val):
    even_shifts = []
    s_val = 2
    while s_val < q_val:
        even_shifts.append(s_val)
        s_val <<= 1
    for parity in (0, 1):
        cols = [idx for idx in supp_indices if (idx & 1) == parity]
        if not cols:
            continue
        col_pos = {idx: pos for pos, idx in enumerate(cols)}
        rows = []
        for k in range(d_val + 1, 2 * q_val):
            if (k & 1) != parity:
                continue
            if parity == 0 and (k & (k - 1)) == 0:
                continue
            mask = 0
            for s_sh in even_shifts:
                src = k - s_sh
                if src in col_pos:
                    mask |= (1 << col_pos[src])
            if mask:
                rows.append(mask)
        if not gf2_full_col_rank(rows, len(cols)):
            return False
    # Critical r = 1/2 check: first power of 2 >= q_val
    j_pow = 1
    while j_pow < q_val:
        j_pow <<= 1
    if j_pow in supp_indices:
        killed = False
        for s_sh in even_shifts:
            if d_val < j_pow + s_sh < 2 * q_val:
                killed = True
                break
        if not killed:
            return False
    return True


def audit_jc2_2q5w_s2_s3_dyadic_windows(quick=False):
    max_w = 18 if quick else 48
    max_q = 64 if quick else 150
    checked_pairs = 0
    for w in range(1, max_w + 1):
        for q in range(1, max_q + 1):
            if 2 * q <= 5 * w:
                continue
            if w <= 3 and q <= 15:
                continue
            d = q + w
            supp = list(range(q, d + 1))
            require(
                check_dyadic_support_window(supp, q, d),
                f"Single-band dyadic failure at (q={q}, W={w})",
            )
            checked_pairs += 1

    # Verify the sharp 2q = 5W hard wall at W = 2^e >= 8 with R = t^{3W}
    for e_exp in (3, 4, 5, 6):
        w = 1 << e_exp
        q = (5 * w) // 2
        d = q + w
        require(2 * q == 5 * w and d == (7 * w) // 2, "2q=5W setup mismatch")
        # Check R = t^{3W} against all non-power-of-2 even rows in (d, 2q)
        i_wall = 3 * w
        hit_non_pow2 = 0
        hit_pow2 = 0
        for k in range(d + 1, 2 * q):
            if (k & 1) != 0:
                continue
            s_diff = k - i_wall
            if s_diff >= 2 and s_diff < q and is_pow2(s_diff):
                if is_pow2(k):
                    hit_pow2 += 1
                else:
                    hit_non_pow2 += 1
        require(hit_non_pow2 == 0 and hit_pow2 == 1, "2q=5W hard wall t^{3W} check failed")

    # Section 3 separated two-band theorem: [q, q+u] U [2m-v, 2m]
    two_band_cnt = 0
    m_list = (32, 64) if quick else (32, 64, 128, 256)
    for m_val in m_list:
        c_val = 8
        while c_val <= m_val // 4:
            q = m_val + c_val
            d = 2 * m_val
            for k in range(d + 1, 2 * q):
                require(not is_pow2(k), "Power of 2 unexpectedly inside two-band window")
            u_max = c_val - 1
            v_max = c_val // 2 - 1
            for u_w, v_w in ((u_max, v_max), (u_max // 2, v_max // 2)):
                supp = sorted(set(range(q, q + u_w + 1)) | set(range(2 * m_val - v_w, 2 * m_val + 1)))
                require(
                    check_dyadic_support_window(supp, q, d),
                    f"Two-band dyadic failure at m={m_val}, c={c_val}, u={u_w}, v={v_w}",
                )
                two_band_cnt += 1
            c_val <<= 1
    return checked_pairs, two_band_cnt


def compute_hb_series(b_frac, max_n):
    h_arr = [Fraction(0, 1)] * (max_n + 1)
    h_arr[1] = Fraction(3, 1) * (Fraction(1, 1) - b_frac)
    if max_n >= 2:
        h_arr[2] = Fraction(3, 1) - Fraction(4, 1) * b_frac * b_frac
    for n in range(3, max_n + 1):
        lin = (Fraction(6 * (n - 1), 1) - Fraction(6 * (n - 2), 1) * b_frac) * h_arr[n - 1]
        conv = Fraction(0, 1)
        for idx in range(2, n - 1):
            conv += h_arr[idx] * h_arr[n - idx]
        h_arr[n] = (lin + Fraction(n - 1, 1) * conv) * Fraction(1, 2 * n - 1)
    return h_arr


def audit_jc2_2q5w_s5_top_and_clocks(quick=False):
    # 1. Top recurrence Eq. (3) and valuation Eq. (4) across s = 2..9, both branches
    for s_val in range(2, 10):
        d_deg = 6 * s_val * s_val - 1
        for sign in (-1, 1):
            h_val = 1 + sign * 2 * s_val
            m_top = 3 * h_val * (h_val - 1)
            u_arr = [Fraction(0, 1)] * 6
            u_arr[0] = Fraction(1, h_val)
            # Check top quadratic (1 - 2d)u_0^2 - 6 u_0 + 3 == 0
            top_q = Fraction(1 - 2 * d_deg, 1) * u_arr[0] * u_arr[0]
            top_q += Fraction(-6, 1) * u_arr[0] + Fraction(3, 1)
            require(top_q == 0, "Top degree u_0 quadratic failed")
            for idx in range(1, 6):
                require(m_top != idx, "Zero denominator in top recurrence Eq. (3)")
                conv = Fraction(0, 1)
                for j in range(1, idx):
                    conv += u_arr[j] * u_arr[idx - j]
                rhs = Fraction(1 - 2 * d_deg + idx, 1) * conv - Fraction(6, 1) * u_arr[idx - 1]
                if idx == 1:
                    rhs += Fraction(6, 1)
                elif idx == 2:
                    rhs += Fraction(3, 1)
                u_arr[idx] = rhs * Fraction(h_val, 2 * (m_top - idx))
            # First-principles check against GGV Eq. (E) at t^{2d - idx} for idx = 0..5 (a=1, z=1)
            t_top = (Fraction(1, 1), Fraction(1, 1), Fraction(0, 1), Fraction(0, 1), Fraction(0, 1), Fraction(0, 1))
            for idx in range(0, 6):
                p2_c = Fraction(0, 1)
                tp_c = Fraction(0, 1)
                t2_c = Fraction(0, 1)
                for j in range(0, idx + 1):
                    p2_c += u_arr[j] * u_arr[idx - j]
                    tp_c += t_top[j] * u_arr[idx - j]
                    t2_c += t_top[j] * t_top[idx - j]
                e_top = Fraction(1 - 2 * d_deg + idx, 1) * p2_c - Fraction(6, 1) * tp_c + Fraction(3, 1) * t2_c
                require(e_top == 0, f"Top recurrence Eq. (3) failed original GGV Eq. (E) at idx={idx}")
            require(u_arr[1] == Fraction(3 * (h_val - 1), m_top - 1), "u_1 formula mismatch")
            require(v_p_frac(u_arr[1], 2) >= 1, "u_1 must be 2-adically even")
            a2 = -1 - v_p_int(m_top - 2, 2)
            require(a2 <= -2, "a_2 <= -2 failed")
            require(v_p_frac(u_arr[2], 2) == a2, "v_2(u_2) mismatch")
            require(v_p_frac(u_arr[3], 2) == a2, "v_2(u_3) mismatch")
            v_u4 = 2 * a2 - 1 - v_p_int(m_top - 4, 2)
            require(v_p_frac(u_arr[4], 2) == v_u4, "v_2(u_4) mismatch")
            ratio_v = v_p_frac(frac_div(u_arr[2] * u_arr[4], u_arr[3] * u_arr[3]), 2)
            require(ratio_v == a2 - 1 - v_p_int(m_top - 4, 2) and ratio_v < 0, "Eq. (4) ratio failed")

    # 2. v_2(b) <= -2 normalized unit theorem K_n = e^n H_n
    max_unit_n = 28 if quick else 64
    for b_deep in (Fraction(1, 4), Fraction(3, 8), Fraction(-5, 16)):
        e_val = frac_inv(Fraction(2, 1) * b_deep)
        require(v_p_frac(e_val, 2) >= 1, "e must be in 2 Z_(2)")
        h_deep = compute_hb_series(b_deep, max_unit_n)
        e_pow = e_val
        for n in range(2, max_unit_n + 1):
            e_pow *= e_val
            k_n = e_pow * h_deep[n]
            require(v_p_frac(k_n, 2) == 0, f"K_{n} failed 2-adic unit property")

    # 3. v_2(b) = -1 four-coefficient 2-adic clock Eq. (6)
    max_clk_n = 48 if quick else 128
    d_units = (Fraction(1, 1), Fraction(3, 1), Fraction(9, 5)) if quick else (
        Fraction(1, 1),
        Fraction(3, 1),
        Fraction(5, 1),
        Fraction(7, 1),
        Fraction(-3, 1),
        Fraction(9, 5),
    )
    for d_unit in d_units:
        b_half = d_unit * Fraction(1, 2)
        h_half = compute_hb_series(b_half, max_clk_n)
        for n in range(2, max_clk_n + 1):
            k_blk = n // 4
            floor_v = k_blk + 1
            scaled = h_half[n] * Fraction(1, 1 << floor_v)
            require(scaled.denominator % 2 == 1, f"Eq. (6) valuation floor failed at n={n}")
            rem_mod2 = scaled.numerator % 2
            want_mod2 = 1 if is_pow2(k_blk + 1) else 0
            require(rem_mod2 == want_mod2, f"Eq. (6) 4-step residue failed at n={n}")
    return max_clk_n


def poly_pack_mod(coeffs, lane_bits=64):
    buf = bytearray(8 * len(coeffs))
    for idx, cv in enumerate(coeffs):
        buf[8 * idx : 8 * idx + 8] = cv.to_bytes(8, "little")
    return int.from_bytes(buf, "little")


def poly_unpack_lanes(big_val, count, mod_p):
    if count <= 0 or big_val == 0:
        return [0] * max(0, count)
    nbytes = max(8 * count, (big_val.bit_length() + 7) // 8)
    raw = big_val.to_bytes(nbytes, "little")
    out = [0] * count
    for idx in range(count):
        lane = int.from_bytes(raw[8 * idx : 8 * idx + 8], "little")
        out[idx] = lane % mod_p
    return out


def poly_mul_mod_packed(a_poly, b_poly, mod_p, lane_bits=64):
    if not a_poly or not b_poly:
        return []
    prod = poly_pack_mod(a_poly, lane_bits) * poly_pack_mod(b_poly, lane_bits)
    out_len = len(a_poly) + len(b_poly) - 1
    out = poly_unpack_lanes(prod, out_len, mod_p)
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def poly_deg_mod(a_poly):
    idx = len(a_poly) - 1
    while idx >= 0 and a_poly[idx] == 0:
        idx -= 1
    return idx


def poly_gcd_deg_mod(a_in, b_in, mod_p):
    a_p = list(a_in)
    b_p = list(b_in)
    while len(a_p) > 0 and a_p[-1] == 0:
        a_p.pop()
    while len(b_p) > 0 and b_p[-1] == 0:
        b_p.pop()
    while b_p:
        inv_lead = pow(b_p[-1], mod_p - 2, mod_p)
        db = len(b_p) - 1
        while len(a_p) - 1 >= db and a_p:
            da = len(a_p) - 1
            fac = (a_p[-1] * inv_lead) % mod_p
            shift = da - db
            if fac:
                for j in range(db + 1):
                    a_p[shift + j] = (a_p[shift + j] - fac * b_p[j]) % mod_p
            while a_p and a_p[-1] == 0:
                a_p.pop()
        a_p, b_p = b_p, a_p
    require(len(a_p) >= 1, "GCD unexpectedly zero polynomial")
    return len(a_p) - 1


def compute_f2_f3_branch_mod(s_val, sign, mod_p):
    d_deg = 6 * s_val * s_val - 1
    h_val = 1 + sign * 2 * s_val
    m_cap = 3 * h_val * (h_val - 1)
    u_mod = [0] * 6
    u_mod[0] = pow(h_val % mod_p, mod_p - 2, mod_p)
    for idx in range(1, 6):
        conv = 0
        for j in range(1, idx):
            conv = (conv + u_mod[j] * u_mod[idx - j]) % mod_p
        rhs = ((1 - 2 * d_deg + idx) * conv - 6 * u_mod[idx - 1]) % mod_p
        if idx == 1:
            rhs = (rhs + 6) % mod_p
        elif idx == 2:
            rhs = (rhs + 3) % mod_p
        den = (2 * (m_cap - idx)) % mod_p
        require(den != 0, "Zero denominator mod p in top recurrence")
        u_mod[idx] = (rhs * (h_val % mod_p) * pow(den, mod_p - 2, mod_p)) % mod_p

    # J_n(b) = H_n(b) / H_2(b) for n = 2 .. d-2, using packed integer lanes
    max_n = d_deg - 2
    lane_bits = 64
    mask = (1 << lane_bits) - 1
    j_packed = [0] * (max_n + 1)
    j_len = [0] * (max_n + 1)
    j_packed[2] = 1
    j_len[2] = 1
    h2_poly = [3 % mod_p, 0, (mod_p - 4) % mod_p]

    for n in range(3, max_n + 1):
        # Unpack J_{n-1}
        prev_len = j_len[n - 1]
        prev_arr = poly_unpack_lanes(j_packed[n - 1], prev_len, mod_p)
        # Linear part: (6(n-1) - 6(n-2) b) J_{n-1}
        c0 = (6 * (n - 1)) % mod_p
        c1 = (mod_p - (6 * (n - 2)) % mod_p) % mod_p
        cur_len = prev_len + 1
        cur_arr = [0] * cur_len
        for k in range(prev_len):
            cur_arr[k] = (cur_arr[k] + c0 * prev_arr[k]) % mod_p
            cur_arr[k + 1] = (cur_arr[k + 1] + c1 * prev_arr[k]) % mod_p

        # Convolution sum_{i=2}^{n-2} J_i J_{n-i} accumulated in big int without lane overflow
        conv_acc = 0
        conv_max_len = 0
        half = n // 2
        for idx in range(2, half + 1):
            other = n - idx
            if other < 2:
                continue
            prod = j_packed[idx] * j_packed[other]
            plen = j_len[idx] + j_len[other] - 1
            if plen > conv_max_len:
                conv_max_len = plen
            if idx < other:
                conv_acc += prod << 1
            else:
                conv_acc += prod

        if conv_max_len > 0:
            conv_arr = poly_unpack_lanes(conv_acc, conv_max_len, mod_p)
            # Multiply by (n - 1) * H_2(b)
            nm1 = (n - 1) % mod_p
            need_len = max(cur_len, conv_max_len + 2)
            if need_len > cur_len:
                cur_arr.extend([0] * (need_len - cur_len))
                cur_len = need_len
            for k in range(conv_max_len):
                term = (nm1 * conv_arr[k]) % mod_p
                if term:
                    cur_arr[k] = (cur_arr[k] + term * h2_poly[0]) % mod_p
                    cur_arr[k + 2] = (cur_arr[k + 2] + term * h2_poly[2]) % mod_p

        inv_piv = pow((2 * n - 1) % mod_p, mod_p - 2, mod_p)
        for k in range(cur_len):
            cur_arr[k] = (cur_arr[k] * inv_piv) % mod_p
        while cur_len > 1 and cur_arr[cur_len - 1] == 0:
            cur_arr.pop()
            cur_len -= 1
        j_packed[n] = poly_pack_mod(cur_arr, lane_bits)
        j_len[n] = cur_len

    def unpack_j(n_idx):
        return poly_unpack_lanes(j_packed[n_idx], j_len[n_idx], mod_p)

    f_polys = []
    for idx_i in (2, 3):
        u_i = u_mod[idx_i]
        u_ip1 = u_mod[idx_i + 1]
        u_ip2 = u_mod[idx_i + 2]
        c_left = (u_ip1 * u_ip1) % mod_p
        c_right = (- (u_i * u_ip2)) % mod_p
        p_left = poly_mul_mod_packed(unpack_j(d_deg - idx_i), unpack_j(d_deg - idx_i - 2), mod_p)
        j_mid = unpack_j(d_deg - idx_i - 1)
        p_right = poly_mul_mod_packed(j_mid, j_mid, mod_p)
        flen = max(len(p_left), len(p_right))
        f_arr = [0] * flen
        for k in range(len(p_left)):
            f_arr[k] = (f_arr[k] + c_left * p_left[k]) % mod_p
        for k in range(len(p_right)):
            f_arr[k] = (f_arr[k] + c_right * p_right[k]) % mod_p
        while len(f_arr) > 1 and f_arr[-1] == 0:
            f_arr.pop()
        want_deg = 2 * d_deg - 2 * idx_i - 6
        require(poly_deg_mod(f_arr) == want_deg, f"F_{idx_i} failed full degree {want_deg}")
        f_polys.append(f_arr)
    gcd_deg = poly_gcd_deg_mod(f_polys[0], f_polys[1], mod_p)
    require(gcd_deg == 0, f"Non-coprime F_2, F_3 at s={s_val}, sign={sign}, p={mod_p}")
    return f_polys, u_mod


def audit_jc2_2q5w_s5_resultants(quick=False):
    s_range = (2, 3) if quick else tuple(range(2, 10))
    primes_to_check = (65521,) if quick else (65521, 1000003)
    branches_checked = 0
    for mod_p in primes_to_check:
        for s_val in s_range:
            for sign in (-1, 1):
                f_polys, u_mod = compute_f2_f3_branch_mod(s_val, sign, mod_p)
                if mod_p == 65521:
                    branches_checked += 1
                # Direct rational H_n(b) cross-evaluation at 3 rational b points for s=2
                if s_val == 2 and mod_p == 65521:
                    d_deg = 23
                    for b_num, b_den in ((1, 3), (-2, 5), (4, 7)):
                        b_fr = Fraction(b_num, b_den)
                        h_fr = compute_hb_series(b_fr, d_deg - 2)
                        h2_fr = h_fr[2]
                        b_mod = (b_num * pow(b_den, mod_p - 2, mod_p)) % mod_p
                        for offset_i, idx_i in enumerate((2, 3)):
                            # Evaluate F_i(b_mod)
                            val_f = 0
                            for coeff in reversed(f_polys[offset_i]):
                                val_f = (val_f * b_mod + coeff) % mod_p
                            # Direct unfactored cross-ratio divided by H_2^2
                            # Compare mod p with H_n / H_2
                            j_a = frac_div(h_fr[d_deg - idx_i], h2_fr)
                            j_b = frac_div(h_fr[d_deg - idx_i - 2], h2_fr)
                            j_m = frac_div(h_fr[d_deg - idx_i - 1], h2_fr)
                            ja_m = (j_a.numerator * pow(j_a.denominator, mod_p - 2, mod_p)) % mod_p
                            jb_m = (j_b.numerator * pow(j_b.denominator, mod_p - 2, mod_p)) % mod_p
                            jm_m = (j_m.numerator * pow(j_m.denominator, mod_p - 2, mod_p)) % mod_p
                            direct = (
                                u_mod[idx_i + 1] ** 2 * ja_m * jb_m
                                - u_mod[idx_i] * u_mod[idx_i + 2] * jm_m * jm_m
                            ) % mod_p
                            require(val_f == direct, "Direct H_n cross-ratio evaluation mismatch")
    return branches_checked


def pack_mon_6bit(exps):
    code = sum(exps)
    for e_val in exps:
        code = (code << 6) | e_val
    return code


def verify_Packed_slot_sum(code, nvars):
    total_stored = code >> (6 * nvars)
    acc = 0
    tmp = code
    for _ in range(nvars):
        acc += tmp & 63
        tmp >>= 6
    require(acc == total_stored, "6-bit packed monomial slot overflow detected")


def build_ggv_affine_system(q_val, w_val):
    d_val = q_val + w_val
    nvars = w_val + 1
    shift_w = 6 * nvars

    def add_f(d1, d2, sc):
        res = dict(d1)
        for mk, cv in d2.items():
            nv = res.get(mk, Fraction(0, 1)) + cv * sc
            if nv != 0:
                res[mk] = nv
            elif mk in res:
                del res[mk]
        return res

    def mul_f(d1, d2):
        if not d1 or not d2:
            return {}
        res = {}
        for m1, c1 in d1.items():
            for m2, c2 in d2.items():
                mk = m1 + m2
                nv = res.get(mk, Fraction(0, 1)) + c1 * c2
                if nv != 0:
                    res[mk] = nv
                elif mk in res:
                    del res[mk]
        return res

    t_arr = [{} for _ in range(d_val + 1)]
    for idx, deg_i in enumerate(range(q_val, d_val + 1)):
        exps = [0] * nvars
        exps[idx] = 1
        t_arr[deg_i] = {pack_mon_6bit(exps): Fraction(1, 1)}

    h_arr = [{} for _ in range(d_val + 1)]
    for deg_i in range(1, d_val + 1):
        rhs = {0: Fraction(3, 1)} if deg_i == 1 else {}
        if t_arr[deg_i]:
            rhs = add_f(rhs, t_arr[deg_i], Fraction(-3, 1))
        for j in range(1, deg_i):
            if h_arr[j] and h_arr[deg_i - j]:
                rhs = add_f(rhs, mul_f(h_arr[j], h_arr[deg_i - j]), Fraction(deg_i - 1, 1))
            if t_arr[j] and h_arr[deg_i - j]:
                rhs = add_f(rhs, mul_f(t_arr[j], h_arr[deg_i - j]), Fraction(6, 1))
            if t_arr[j] and t_arr[deg_i - j]:
                rhs = add_f(rhs, mul_f(t_arr[j], t_arr[deg_i - j]), Fraction(-3, 1))
        inv = Fraction(1, 2 * deg_i - 1)
        h_arr[deg_i] = {mk: cv * inv for mk, cv in rhs.items()}

    eqs = []
    for k in range(d_val + 1, 2 * d_val + 1):
        rhs = {}
        for j in range(max(1, k - d_val), min(d_val, k - 1) + 1):
            if h_arr[j] and h_arr[k - j]:
                rhs = add_f(rhs, mul_f(h_arr[j], h_arr[k - j]), Fraction(k - 1, 1))
        for j in range(max(q_val, k - d_val), min(d_val, k - 1) + 1):
            if t_arr[j] and h_arr[k - j]:
                rhs = add_f(rhs, mul_f(t_arr[j], h_arr[k - j]), Fraction(6, 1))
        for j in range(max(q_val, k - d_val), min(d_val, k - q_val) + 1):
            if t_arr[j] and t_arr[k - j]:
                rhs = add_f(rhs, mul_f(t_arr[j], t_arr[k - j]), Fraction(-3, 1))
        lcm_den = 1
        for cv in rhs.values():
            lcm_den = lcm2(lcm_den, cv.denominator)
        int_p = {}
        g_all = 0
        for mk, cv in rhs.items():
            verify_Packed_slot_sum(mk, nvars)
            iv = int(cv * lcm_den)
            int_p[mk] = iv
            g_all = gcd2(g_all, abs(iv))
        if g_all > 1:
            int_p = {mk: iv // g_all for mk, iv in int_p.items()}
        eqs.append(int_p)
    return nvars, shift_w, eqs


def prove_affine_unit_char0(q_val, w_val, target_d):
    mod_p = (1 << 61) - 1
    nvars, shift_w, eqs = build_ggv_affine_system(q_val, w_val)
    mons_by_deg = {0: [0]}
    for deg in range(1, target_d + 1):
        ms = []
        for comb in combinations_with_replacement(range(nvars), deg):
            exps = [0] * nvars
            for idx in comb:
                exps[idx] += 1
            ms.append(pack_mon_6bit(exps))
        mons_by_deg[deg] = ms

    pivots = {}
    piv_comb = {}
    raw_rows = []
    found = False
    for eq in eqs:
        deg_eq = max(mk >> shift_w for mk in eq)
        if deg_eq > target_d:
            continue
        for mdeg in range(0, target_d - deg_eq + 1):
            for mult_m in mons_by_deg[mdeg]:
                row = {}
                int_row = {}
                for mk, cv in eq.items():
                    nm = mk + mult_m
                    verify_Packed_slot_sum(nm, nvars)
                    int_row[nm] = cv
                    v_mod = cv % mod_p
                    if v_mod:
                        row[nm] = v_mod
                rid = len(raw_rows)
                raw_rows.append(int_row)
                comb = {rid: 1}
                while row:
                    lead = max(row)
                    if lead in pivots:
                        fac = row[lead]
                        for pm, pc in pivots[lead].items():
                            nv = (row.get(pm, 0) - fac * pc) % mod_p
                            if nv:
                                row[pm] = nv
                            elif pm in row:
                                del row[pm]
                        for prid, pcc in piv_comb[lead].items():
                            nc = (comb.get(prid, 0) - fac * pcc) % mod_p
                            if nc:
                                comb[prid] = nc
                            elif prid in comb:
                                del comb[prid]
                    else:
                        inv = pow(row[lead], mod_p - 2, mod_p)
                        pivots[lead] = {pm: (pc * inv) % mod_p for pm, pc in row.items()}
                        piv_comb[lead] = {prid: (pcc * inv) % mod_p for prid, pcc in comb.items()}
                        if lead == 0:
                            found = True
                        break
                if found:
                    break
            if found:
                break
        if found:
            break
    require(found, f"Macaulay mod-p stage did not reach 1 for ({q_val},{w_val})")

    # Exact characteristic-zero primitive integer elimination over Z!
    active_rids = sorted(piv_comb[0].keys())
    act_rows = [dict(raw_rows[rid]) for rid in active_rids]
    act_rows.sort(key=len)
    z_pivs = {}
    for zrow in act_rows:
        steps = 0
        while zrow:
            lead = max(zrow)
            if lead in z_pivs:
                plead, prow = z_pivs[lead]
                rlead = zrow[lead]
                g_c = gcd2(abs(rlead), plead)
                mr = plead // g_c
                mp = rlead // g_c
                if mr != 1:
                    for km in list(zrow.keys()):
                        zrow[km] *= mr
                for pm, pc in prow.items():
                    nv = zrow.get(pm, 0) - mp * pc
                    if nv:
                        zrow[pm] = nv
                    elif pm in zrow:
                        del zrow[pm]
                steps += 1
                if (steps & 3) == 0 and zrow:
                    rg = 0
                    for iv in zrow.values():
                        rg = gcd2(rg, abs(iv))
                        if rg == 1:
                            break
                    if rg > 1:
                        for km in zrow:
                            zrow[km] //= rg
            else:
                rg = 0
                for iv in zrow.values():
                    rg = gcd2(rg, abs(iv))
                    if rg == 1:
                        break
                if rg > 1:
                    for km in zrow:
                        zrow[km] //= rg
                if zrow[lead] < 0:
                    for km in zrow:
                        zrow[km] = -zrow[km]
                z_pivs[lead] = (zrow[lead], zrow)
                break
    require(0 in z_pivs and z_pivs[0][1] == {0: 1}, f"Exact Z unit proof failed at ({q_val},{w_val})")
    return len(active_rids)


def audit_jc2_2q5w_s6_s7_oddclocks_affine(quick=False):
    # 1. Section 6 odd-prime clocks: p=3 unscaled and p>=5 ramified scaling
    max_deg = 64 if quick else 140
    p0 = compute_p0_series(max_deg)

    # Verify inverse ODE X'(y) = 1 - 3 y X(y) -> Eq. (7) coefficients against F(X(y)) = y
    dfact = 1
    for n_idx in range(1, 16):
        dfact *= 2 * n_idx + 1
        # p=3 valuation: v_3((2n+1)!!) <= n, strictly < n for n >= 2
        v3_df = v_p_int(dfact, 3)
        if n_idx == 1:
            require(v3_df == 1, "v_3(3!!) must be 1")
        else:
            require(v3_df < n_idx, f"v_3((2*{n_idx}+1)!!) < {n_idx} failed")

    # p = 3 unscaled clock: (P^0(t) + 1) / 3 == sum_{a>=0} t^{(3^a + 1)/2} mod 3
    p3_hits = set()
    p3_pow = 1
    while (p3_pow + 1) // 2 <= max_deg:
        p3_hits.add((p3_pow + 1) // 2)
        p3_pow *= 3
    for m_idx in range(1, max_deg + 1):
        val = p0[m_idx] * Fraction(1, 3)
        require(val.denominator % 3 != 0, f"(P^0+1)/3 not 3-integral at m={m_idx}")
        mod3 = (val.numerator * pow(val.denominator, 1, 3)) % 3
        want3 = 1 if m_idx in p3_hits else 0
        require(mod3 == want3, f"p=3 unscaled clock mismatch at m={m_idx}")

    # p >= 5 Legendre inequality & ramified scaled clock
    odd_primes = (5, 7, 11) if quick else (5, 7, 11, 13, 17, 19, 23)
    expected_gammas = {5: 3, 7: 1, 11: 1, 13: 5, 17: 13, 19: 18, 23: 1}
    for p_val in odd_primes:
        # Check Legendre scaled valuation formula (p-1) v_p = n - 1 + s_p(2n+1) - s_p(n) >= 0
        df = 1
        for n_idx in range(0, 2 * p_val + 2):
            if n_idx > 0:
                df *= 2 * n_idx + 1
            sp_2n1 = base_p_digit_sum(2 * n_idx + 1, p_val)
            sp_n = base_p_digit_sum(n_idx, p_val)
            lhs_val = (p_val - 1) * (-v_p_int(df, p_val)) + 2 * n_idx
            rhs_val = n_idx - 1 + sp_2n1 - sp_n
            require(lhs_val == rhs_val, "Legendre valuation identity mismatch")
            scaled_v = n_idx - 1 + sp_2n1 - sp_n
            if n_idx in (0, (p_val - 1) // 2):
                require(scaled_v == 0, f"Scaled valuation equality failed at p={p_val}, n={n_idx}")
            else:
                require(scaled_v > 0, f"Scaled valuation positivity failed at p={p_val}, n={n_idx}")

        # Compute gamma = (-3)^{(p-1)/2} / (p-2)!! mod p
        df_pm2 = 1
        for odd_k in range(1, p_val - 1, 2):
            df_pm2 = (df_pm2 * odd_k) % p_val
        num_g = pow(p_val - 3, (p_val - 1) // 2, p_val)
        gamma = (num_g * pow(df_pm2, p_val - 2, p_val)) % p_val
        require(gamma == expected_gammas[p_val], f"gamma mismatch at p={p_val}")
        neg_gamma = (p_val - gamma) % p_val

        # Check ramified clock on P^0(alpha^2 t) / (3 alpha^2):
        # Term m has factor alpha^{2m - 2}, where v_p(alpha) = 1 / (p - 1).
        ladder = {}
        pa = 1
        a_exp = 0
        while (pa + 1) // 2 <= max_deg:
            ladder[(pa + 1) // 2] = pow(neg_gamma, a_exp, p_val)
            pa *= p_val
            a_exp += 1
        for m_idx in range(1, max_deg + 1):
            coeff = p0[m_idx] * Fraction(1, 3)
            # Total p-valuation after multiplying by alpha^{2m - 2} is v_p(coeff) + (2m-2)/(p-1)
            vp_c = v_p_frac(coeff, p_val) if coeff != 0 else 10 ** 9
            tot_num = (p_val - 1) * vp_c + (2 * m_idx - 2)
            require(tot_num >= 0, f"Negative ramified valuation at p={p_val}, m={m_idx}")
            if m_idx in ladder:
                require(tot_num == 0, f"Expected unit valuation on ladder p={p_val}, m={m_idx}")
                # Extract p-adic unit residue: coeff * p^{-vp_c} mod p
                if vp_c < 0:
                    pos_e = -vp_c
                    shifted = coeff * Fraction(p_val ** pos_e, 1)
                elif vp_c > 0:
                    shifted = coeff * Fraction(1, p_val ** vp_c)
                else:
                    shifted = coeff
                res_mod_p = (
                    (shifted.numerator % p_val) * pow(shifted.denominator % p_val, p_val - 2, p_val)
                ) % p_val
                require(res_mod_p == ladder[m_idx], f"Ramified clock residue mismatch at p={p_val}")
            else:
                require(tot_num > 0, f"Non-ladder term failed to vanish mod m at p={p_val}, m={m_idx}")

    # 2. Section 7 boundary check at q=1, W=0: T = b t with 4 b^2 = 3 solves (E)!
    _, _, eqs_q1 = build_ggv_affine_system(1, 0)
    require(len(eqs_q1) == 1, "q=1, W=0 should yield 1 affine equation")
    # eqs_q1[0] must be proportional to 4 T_1^2 - 3!
    m_t1_sq = pack_mon_6bit([2])
    require(
        set(eqs_q1[0].keys()) == {0, m_t1_sq} and eqs_q1[0][0] * 4 + eqs_q1[0][m_t1_sq] * 3 == 0,
        "q=1 boundary equation 4 b^2 - 3 = 0 corrupted",
    )

    # 3. Section 7 all 17 finite affine unit identities in Q[T_q..T_d]
    if quick:
        cases = [(3, 3, 5), (4, 3, 3), (6, 3, 2)]
    else:
        cases = [
            (q_i, 3, 8 if q_i == 2 else (5 if q_i == 3 else (3 if q_i in (4, 5) else 2)))
            for q_i in range(2, 16)
        ] + [(3, 4, 7), (4, 5, 6), (5, 5, 5)]
    total_active = 0
    for q_i, w_i, d_mac in cases:
        total_active += prove_affine_unit_char0(q_i, w_i, d_mac)
    return len(cases), total_active


# ============================================================================
# TARGET B (erdos889_saturated_col): open_problems_track Erdos-Selfridge #889 stage
# ============================================================================

_SMALL_PRIMES = tuple(
    p for p in range(2, 3700) if all(p % d != 0 for d in range(2, iroot(p, 2) + 1))
)


def distinct_prime_factors(n_val):
    out = []
    tmp = n_val
    for p_sm in _SMALL_PRIMES:
        if p_sm * p_sm > tmp:
            break
        if tmp % p_sm == 0:
            out.append(p_sm)
            while tmp % p_sm == 0:
                tmp //= p_sm
    if tmp > 1:
        if tmp < 3700 * 3700:
            out.append(tmp)
        else:
            d = 3701
            while d * d <= tmp:
                if tmp % d == 0:
                    out.append(d)
                    while tmp % d == 0:
                        tmp //= d
                d += 2
            if tmp > 1:
                out.append(tmp)
    return out


def mult_order_mod(x_val, p_mod):
    require(gcd2(x_val, p_mod) == 1, "mult_order_mod requires coprime inputs")
    phi = p_mod - 1
    divs = distinct_prime_factors(phi)
    ord_cur = phi
    for q_div in divs:
        while ord_cur % q_div == 0 and pow(x_val, ord_cur // q_div, p_mod) == 1:
            ord_cur //= q_div
    return ord_cur


def v_nk_exact(n_val, k_off):
    cnt = 0
    for p_div in distinct_prime_factors(n_val + k_off):
        if p_div > k_off:
            cnt += 1
    return cnt


def v0_at_least_r(n_val, r_target):
    max_k = iroot(n_val, r_target)
    for k_off in range(0, max_k + 1):
        if v_nk_exact(n_val, k_off) >= r_target:
            return True
    return False


def audit_e889_satcol_s1_power_core(quick=False):
    # 1. Cyclotomic factorization x^{3^r} + 1 = (x + 1) prod_{i=1}^r (u_i^2 - u_i + 1)
    # and exact multiplicative order 2 * 3^i for every prime p_i > 3 dividing f(u_i)
    x_max = 6 if quick else 11
    order_checks = 0
    for r_val in range(1, 5):
        q_exp = 3 ** r_val
        for x_val in range(2, x_max + 1):
            prod = x_val + 1
            for i_lvl in range(1, r_val + 1):
                u_val = x_val ** (3 ** (i_lvl - 1))
                f_val = u_val * u_val - u_val + 1
                prod *= f_val
                if r_val <= 2 or (r_val == 3 and x_val <= 5):
                    for p_div in distinct_prime_factors(f_val):
                        if p_div > 3:
                            require(
                                mult_order_mod(x_val, p_div) == 2 * (3 ** i_lvl),
                                f"Order != 2*3^i at x={x_val}, i={i_lvl}, p={p_div}",
                            )
                            order_checks += 1
            require(prod == (x_val ** q_exp) + 1, "Cyclotomic product identity failed")

    # 2. Mordell curve transformation Y^2 = X^3 + A, A = -48 d^2
    for u_val in range(1, 30):
        f_mord = u_val * u_val - u_val + 1
        # Test arbitrary decomposition f_mord = d_val * z_val^3 (including z_val=1 and cube divisors)
        for z_val in (1, 2, 3):
            z3 = z_val ** 3
            if f_mord % z3 == 0:
                d_val = f_mord // z3
                x_mord = 4 * d_val * z_val
                y_mord = 4 * d_val * (2 * u_val - 1)
                a_mord = - 48 * d_val * d_val
                require(y_mord * y_mord == x_mord ** 3 + a_mord, "Mordell substitution failed")
                require(abs(y_mord) > u_val, "|Y| > u failed")

    # 3. Pure-integer verification of explicit Mordell bound inequality at K >= 3:
    # Check log(B) + 4 C (log C)^2 < 5 C^3 using integer bounds:
    # Since 2^{k-1} <= N < 2^k => log(N) < k * log(2) < k, it suffices that k_B + 4 C * k_C^2 <= 5 C^3!
    k_min = 3
    k_fact = 6
    b_min = 48 * (k_fact ** 4)
    c_min = (1 << 8) * (3 ** 5) * b_min
    kb_upper = b_min.bit_length()
    kc_upper = c_min.bit_length()
    require(kb_upper + 4 * c_min * kc_upper * kc_upper < 5 * (c_min ** 3), "5 C^3 bound failed")

    # 4. Short-window lengths D_* - 1 = 5, 29, 209 for r = 3, 4, 5
    first_primes = (2, 3, 5, 7, 11)
    expected_w = {3: 5, 4: 29, 5: 209}
    for r_val in (3, 4, 5):
        d_star = 1
        for idx in range(r_val - 1):
            d_star *= first_primes[idx]
        require(d_star - 1 == expected_w[r_val], "Short-window D_* - 1 mismatch")
    return order_checks


def build_monoid_bfs(primes, m_mod):
    seen = {1 % m_mod}
    queue = [1 % m_mod]
    while queue:
        cur = queue.pop()
        for p_val in primes:
            nxt = (cur * p_val) % m_mod
            if nxt not in seen:
                seen.add(nxt)
                queue.append(nxt)
    return seen


def build_monoid_subgroup(primes, m_mod):
    # Independent characterization: t = g * v mod M is reachable iff gcd(t, M) = g
    # and v mod (M/g) lies in the multiplicative subgroup generated by {p | g} mod (M/g).
    # Enumerate by divisors g of M:
    divisors = [1]
    for p_val in primes:
        divisors = divisors + [d * p_val for d in divisors]
    reachable = set()
    for g_div in divisors:
        q_mod = m_mod // g_div
        gens = [p_val % q_mod for p_val in primes if g_div % p_val == 0]
        sub = {1 % q_mod}
        queue = [1 % q_mod]
        while queue:
            cur = queue.pop()
            for gen in gens:
                nxt = (cur * gen) % q_mod
                if nxt not in sub:
                    sub.add(nxt)
                    queue.append(nxt)
        for v_unit in sub:
            reachable.add((g_div * v_unit) % m_mod)
    return reachable


def classify_residues(primes, r_target, monoid_set):
    m_mod = 1
    for p_val in primes:
        m_mod *= p_val
    y_max = max(primes)
    counts = {"D": 0, "M": 0, "P": 0, "S": 0, "N": 0}
    labels = [""] * m_mod
    sat_cols_by_b = [[] for _ in range(m_mod)]
    p_classes = []

    for b_res in range(m_mod):
        votes = [0] * y_max
        for p_val in primes:
            col = (-b_res) % p_val
            votes[col] += 1
        has_d = False
        sat_cols = []
        for col in range(y_max):
            if votes[col] >= r_target:
                has_d = True
                break
            if votes[col] == r_target - 1:
                sat_cols.append(col)
        if has_d:
            lbl = "D"
        else:
            bad_m = False
            for col in sat_cols:
                end_mod = (b_res + col) % m_mod
                if end_mod not in monoid_set:
                    bad_m = True
                    break
            if bad_m:
                lbl = "M"
            elif len(sat_cols) >= 2:
                lbl = "P"
                p_classes.append(b_res)
            elif len(sat_cols) == 1:
                lbl = "S"
            else:
                lbl = "N"
        counts[lbl] += 1
        labels[b_res] = lbl
        sat_cols_by_b[b_res] = sat_cols
    return counts, labels, sat_cols_by_b, p_classes


def audit_e889_satcol_s2_monoid_classes(quick=False):
    p5 = (2, 3, 5, 7, 11)
    p6 = (2, 3, 5, 7, 11, 13)
    h2310 = build_monoid_bfs(p5, 2310)
    h2310_alt = build_monoid_subgroup(p5, 2310)
    require(h2310 == h2310_alt and len(h2310) == 753, "|H_2310| != 753 or dual mismatch")

    h30030 = build_monoid_bfs(p6, 30030)
    if not quick:
        h30030_alt = build_monoid_subgroup(p6, 30030)
        require(h30030 == h30030_alt, "H_30030 dual reconstruction mismatch")
    require(len(h30030) == 5807, "|H_30030| != 5807")

    expected_table = {
        (2310, 3): (478, 588, 165, 743, 336),
        (2310, 4): (50, 0, 0, 428, 1832),
        (2310, 5): (2, 0, 0, 48, 2260),
        (30030, 3): (8086, 12821, 1345, 5090, 2688),
        (30030, 4): (1078, 860, 43, 6105, 21944),
        (30030, 5): (74, 0, 0, 1004, 28952),
    }
    expected_p43 = [
        2079, 2925, 2999, 3000, 3430, 4091, 4092, 5771, 5772, 6000,
        8293, 8294, 8645, 11009, 11010, 11933, 11934, 12375, 12737, 12738,
        14009, 14010, 16588, 16729, 16730, 17706, 18095, 19019, 21383, 21384,
        21735, 22019, 22020, 22659, 23867, 23868, 24178, 25019, 25020, 25476,
        27103, 27104, 29315,
    ]

    cache = {}
    for primes, m_mod, h_set in ((p5, 2310, h2310), (p6, 30030, h30030)):
        for r_val in (3, 4, 5):
            if quick and m_mod == 30030 and r_val == 5:
                continue
            cnts, lbls, scols, p_cls = classify_residues(primes, r_val, h_set)
            tup = (cnts["D"], cnts["M"], cnts["P"], cnts["S"], cnts["N"])
            require(tup == expected_table[(m_mod, r_val)], f"D/M/P/S/N mismatch at {(m_mod, r_val)}")
            cache[(m_mod, r_val)] = (lbls, scols, p_cls)
            if (m_mod, r_val) == (30030, 4):
                require(p_cls == expected_p43, "43 P-classes list mismatch at (30030, 4)")
                require(lbls[713] == "M" and lbls[714] == "M", "713/714 must be class M")
                require(lbls[29] == "S" and lbls[30] == "S", "29/30 must be class S")
    return h2310, h30030, cache


def generate_smooth_numbers(primes, limit):
    arr = [1]
    for p_val in primes:
        nxt = []
        for x_val in arr:
            cur = x_val
            while cur <= limit:
                nxt.append(cur)
                cur *= p_val
        arr = nxt
    arr.sort()
    return arr


_SUNIT_CACHE = None


def get_sunit_triples():
    global _SUNIT_CACHE
    if _SUNIT_CACHE is not None:
        return _SUNIT_CACHE
    limit = 2000000
    s13 = generate_smooth_numbers((2, 3, 5, 7, 11, 13), limit)
    s13_set = set(s13)
    s11_set = set(generate_smooth_numbers((2, 3, 5, 7, 11), limit))
    triples13 = []
    triples11 = []
    for c_val in s13:
        half = c_val >> 1
        for a_val in s13:
            if a_val > half:
                break
            b_val = c_val - a_val
            if b_val in s13_set and gcd2(a_val, b_val) == 1:
                triples13.append((a_val, b_val, c_val))
                if a_val in s11_set and b_val in s11_set and c_val in s11_set:
                    triples11.append((a_val, b_val, c_val))
    _SUNIT_CACHE = (s13_set, triples11, triples13)
    return _SUNIT_CACHE


def candidates_from_pair(d_diff, triples):
    out = set()
    for tr_a, tr_b, _ in triples:
        for h_diff, t_other in ((tr_a, tr_b), (tr_b, tr_a)):
            if d_diff % h_diff == 0:
                out.add((d_diff // h_diff) * t_other)
    return out


def audit_e889_satcol_s2_s3_sunit_exceptions(class_cache, quick=False):
    s13_set, triples11, triples13 = get_sunit_triples()
    require(len(triples11) == 190, f"11-smooth S-unit count {len(triples11)} != 190")
    require(len(triples13) == 545, f"13-smooth S-unit count {len(triples13)} != 545")
    require(max(tr[2] for tr in triples11) == 18225, "11-smooth max c != 18225")
    require(max(tr[2] for tr in triples13) == 1771561, "13-smooth max c != 1771561")

    specs = [
        (2310, 3, triples11, 55, 54, 13122, None),
        (30030, 3, triples13, 125, 118, 13122, None),
        (30030, 4, triples13, 5, 5, 6000, [2079, 2999, 3000, 3430, 6000]),
    ]
    if quick:
        specs = [specs[0], specs[2]]

    for m_mod, r_val, tr_list, want_nonempty, want_exc, want_max, want_list in specs:
        _, scols, p_cls = class_cache[(m_mod, r_val)]
        by_diff = {}
        nonempty_cls = 0
        excs = []
        for b_res in p_cls:
            k1 = scols[b_res][0]
            k2 = scols[b_res][1]
            d_diff = k2 - k1
            if d_diff not in by_diff:
                by_diff[d_diff] = candidates_from_pair(d_diff, tr_list)
            cls_cands = []
            for x_end in by_diff[d_diff]:
                n_cand = x_end - k1
                if n_cand > 0 and (n_cand % m_mod) == b_res:
                    cls_cands.append(n_cand)
            if cls_cands:
                nonempty_cls += 1
                for n_cand in cls_cands:
                    if not v0_at_least_r(n_cand, r_val):
                        excs.append(n_cand)
        excs.sort()
        require(nonempty_cls == want_nonempty, f"Nonempty P-class count mismatch at {(m_mod, r_val)}")
        require(len(excs) == want_exc, f"Exception count mismatch at {(m_mod, r_val)}")
        require(excs[-1] == want_max, f"Max exception mismatch at {(m_mod, r_val)}")
        if want_list is not None:
            require(excs == want_list, f"Exact exception set mismatch at {(m_mod, r_val)}")
    return s13_set, triples13


def is_13_smooth(val):
    if val <= 0:
        return False
    tmp = val
    for p_val in (2, 3, 5, 7, 11, 13):
        while tmp % p_val == 0:
            tmp //= p_val
    return tmp == 1


def window_is_all_low(n_start, w_len, r_target):
    # Exact criterion from e889_satcol Section 3 L080:
    # Let b_end = n_start + w_len - 1. Window has some start with v_0 >= r_target
    # iff there exists endpoint m in [n_start, b_end + floor(b_end^{1/r_target})]
    # having at least r_target distinct prime factors > max(0, m - b_end).
    b_end = n_start + w_len - 1
    m_hi = b_end + iroot(b_end, r_target)
    for m_ep in range(n_start, m_hi + 1):
        min_k = 0 if m_ep <= b_end else (m_ep - b_end)
        cnt = 0
        for p_div in distinct_prime_factors(m_ep):
            if p_div > min_k:
                cnt += 1
                if cnt >= r_target:
                    return False
    return True


def build_low_mask_sieve(n_hi, r_target):
    # Exact endpoint-covering sieve on 1..n_hi:
    # Start s in [1, n_hi] has v_0(s) >= r_target iff some m >= s has >= r_target primes > m - s.
    m_max = n_hi + iroot(n_hi, r_target) + 2
    spf = list(range(m_max + 1))
    for i in range(2, iroot(m_max, 2) + 1):
        if spf[i] == i:
            for j in range(i * i, m_max + 1, i):
                if spf[j] == j:
                    spf[j] = i
    good = bytearray(n_hi + 1)
    for m_ep in range(2, m_max + 1):
        primes = []
        tmp = m_ep
        while tmp > 1:
            p_cur = spf[tmp]
            primes.append(p_cur)
            while tmp % p_cur == 0:
                tmp //= p_cur
        if len(primes) >= r_target:
            # r_target-th largest distinct prime factor covers k < p_r => s >= m_ep - p_r + 1
            p_r = primes[len(primes) - r_target]
            lo_s = m_ep - p_r + 1
            if lo_s < 1:
                lo_s = 1
            hi_s = m_ep if m_ep <= n_hi else n_hi
            for s_idx in range(lo_s, hi_s + 1):
                good[s_idx] = 1
    return good


def audit_e889_satcol_s3_windows_and_6z2(h30030, triples13, quick=False):
    p6 = (2, 3, 5, 7, 11, 13)
    win_specs = [
        (3, 8, [1, 6931], 242, 37, 211),
        (3, 9, [], 243, 32, 92),
        (4, 40, [1, 8191], 1799, 310, 1051),
        (4, 41, [], 1800, 302, 728),
    ]
    if not quick:
        win_specs.extend([
            (5, 328, [1], 18523, 3103, 8251),
            (5, 329, [], 18524, 3096, 8250),
        ])

    cls_by_r = {}
    diff_cache = {}
    for r_val, w_len, want_unc, want_cands, want_low, want_last in win_specs:
        if r_val not in cls_by_r:
            _, lbls, scols, _ = classify_residues(p6, r_val, h30030)
            cls_by_r[r_val] = (lbls, scols)
        lbls, scols = cls_by_r[r_val]

        uncovered = []
        all_cands = []
        def find_cert_for_class(b_cls, w_lim, r_lbls, r_scols):
            endpoints = []
            seen_ep = set()
            for i_off in range(w_lim):
                s_res = (b_cls + i_off) % 30030
                if r_lbls[s_res] in ("D", "M"):
                    return "DM", None
                for k_col in r_scols[s_res]:
                    t_ep = i_off + k_col
                    if t_ep not in seen_ep:
                        for u_ep in endpoints:
                            if u_ep != t_ep:
                                diff_ep = abs(t_ep - u_ep)
                                if is_13_smooth(diff_ep):
                                    return "CERT", (min(u_ep, t_ep), max(u_ep, t_ep))
                        seen_ep.add(t_ep)
                        endpoints.append(t_ep)
            return "NONE", None

        if r_val == 4 and w_len == 41:
            # Verify r=5 non-13-smooth difference guard on b_start=5083:
            # (65, 167) has diff 102 = 2*3*17 (must be skipped!), selecting (65, 197) diff 132 = 4*3*11
            if 5 not in cls_by_r:
                _, lbl5, scol5, _ = classify_residues(p6, 5, h30030)
                cls_by_r[5] = (lbl5, scol5)
            st5, cp5 = find_cert_for_class(5083, 210, cls_by_r[5][0], cls_by_r[5][1])
            require(st5 == "CERT" and cp5 == (65, 197), "Non-13-smooth diff 102 guard failed on b=5083")

        for b_start in range(30030):
            st_kind, cert_pair = find_cert_for_class(b_start, w_len, lbls, scols)
            if st_kind == "DM":
                continue
            if cert_pair is None:
                uncovered.append(b_start)
            else:
                lo_ep, hi_ep = cert_pair
                d_ep = hi_ep - lo_ep
                if d_ep not in diff_cache:
                    diff_cache[d_ep] = candidates_from_pair(d_ep, triples13)
                for x_sm in diff_cache[d_ep]:
                    n_cand = x_sm - lo_ep
                    if n_cand > 0 and (n_cand % 30030) == b_start:
                        all_cands.append(n_cand)

        require(uncovered == want_unc, f"Uncovered classes mismatch at ({r_val},{w_len}): {uncovered}")
        require(len(all_cands) == want_cands, f"Candidate count {len(all_cands)} != {want_cands}")
        low_wins = [n_c for n_c in all_cands if window_is_all_low(n_c, w_len, r_val)]
        require(len(low_wins) == want_low, f"All-low count {len(low_wins)} != {want_low}")
        require(max(low_wins) == want_last, f"Last bad start {max(low_wins)} != {want_last}")

    # Verify 8-point m = n + 5 = 6 z^2 quadratic residue deduction & --hunt 1..80 box!
    primes_97 = [p for p in range(2, 98) if all(p % d != 0 for d in range(2, iroot(p, 2) + 1))]
    res_phase = 0
    fixed_3 = 0
    exact_ok = 0
    exact_bad = 0
    unknown_cnt = 0
    for alpha in range(1, 81):
        for beta in range(1, 81):
            m_val = (1 << alpha) * (3 ** beta)
            n_val = m_val - 5
            if n_val > 0 and (n_val % 30030) in (1, 6931):
                res_phase += 1
                require((m_val % 5) == 1 and (m_val % 7) == 6 and (m_val % 11) == 6, "m mod 5,7,11 failed")
                require((alpha & 1) == 1 and (beta & 1) == 1, "m = 6 z^2 odd-exponent law failed")
                if not quick:
                    has_f3 = False
                    for i_off in range(8):
                        s_pt = n_val + i_off
                        for k_off in range(31):
                            ep = s_pt + k_off
                            cnt = 0
                            for p_sm in primes_97:
                                if p_sm > k_off and ep % p_sm == 0:
                                    cnt += 1
                                    if cnt >= 3:
                                        has_f3 = True
                                        break
                            if has_f3:
                                break
                        if has_f3:
                            break
                    if has_f3:
                        fixed_3 += 1
                    elif n_val <= 10 ** 12:
                        if window_is_all_low(n_val, 8, 3):
                            exact_bad += 1
                        else:
                            exact_ok += 1
                    else:
                        unknown_cnt += 1
    require(res_phase == 20, f"Hunt residue phase count {res_phase} != 20")
    if not quick:
        require(
            (fixed_3, exact_ok, exact_bad, unknown_cnt) == (12, 1, 1, 6),
            "Hunt 1..80 box summary mismatch",
        )

    # Independent prefix sieve cross-check on 1..60,000 for exact shorter-window lower bounds
    sieve_hi = 10000 if quick else 60000
    for r_val, checks in (
        (3, ((9, 92), (8, 211), (5, 4372))),
        (4, ((41, 728), (29, 8612))),
        (5, ((329, 8250), (209, 50840))),
    ):
        if quick and r_val == 5:
            continue
        good_mask = build_low_mask_sieve(sieve_hi, r_val)
        for w_len, want_last_bad in checks:
            if want_last_bad + w_len > sieve_hi:
                continue
            last_bad = 0
            run_low = 0
            for idx in range(1, sieve_hi + 1):
                if good_mask[idx] == 0:
                    run_low += 1
                    if run_low >= w_len:
                        last_bad = idx - w_len + 1
                else:
                    run_low = 0
            require(last_bad == want_last_bad, f"Prefix sieve ({r_val},{w_len}) last={last_bad} != {want_last_bad}")
    return len(win_specs)


def audit_e889_satcol_s4_trough_bounds(quick=False):
    # 1. Short-interval y-smooth divisor covering: #(S_y cap [a, a+L-1]) <= (y + 2) * Psi(L, y)
    a_hi = 120 if quick else 300
    for l_len, y_lim in ((12, 2), (16, 3), (25, 3), (40, 5)):
        max_v = a_hi + l_len + 2
        primes_y = [p for p in (2, 3, 5) if p <= y_lim]
        smooth_set = set(generate_smooth_numbers(primes_y, max_v))
        psi_val = sum(1 for v in smooth_set if 1 <= v <= l_len)
        for a_start in range(1, a_hi + 1):
            in_iv = sum(1 for v in range(a_start, a_start + l_len) if v in smooth_set)
            require(in_iv <= (y_lim + 2) * psi_val, "Short-interval smooth divisor bound violated")

    # 2. Exact rational/integer CRT negative-correlation inequality:
    # P(cap_{j=0}^{h-1} A_j) <= prod_{j=0}^{h-1} P(A_j) over Z / M_h Z
    for primes_h, h_cols, t_votes in (((5, 7), 3, 1), ((5, 7, 11), 4, 2)):
        m_mod = 1
        for p_val in primes_h:
            m_mod *= p_val
        joint_low = 0
        col0_low = 0
        for b_res in range(m_mod):
            all_low = True
            for j_col in range(h_cols):
                votes = 0
                for p_val in primes_h:
                    if (b_res + j_col) % p_val == 0:
                        votes += 1
                if j_col == 0 and votes < t_votes:
                    col0_low += 1
                if votes >= t_votes:
                    all_low = False
            if all_low:
                joint_low += 1
        lhs_num = joint_low
        rhs_single = col0_low
        require(
            lhs_num * (m_mod ** (h_cols - 1)) <= (rhs_single ** h_cols),
            "CRT negative-correlation product inequality failed",
        )
    return a_hi


def run_core_audit(quick=False):
    max_p0 = audit_jc2_2q5w_s1_s4_lowblock(quick=quick)
    dyadic_pairs, two_band_cnt = audit_jc2_2q5w_s2_s3_dyadic_windows(quick=quick)
    clk_n = audit_jc2_2q5w_s5_top_and_clocks(quick=quick)
    res_branches = audit_jc2_2q5w_s5_resultants(quick=quick)
    aff_cnt, aff_active = audit_jc2_2q5w_s6_s7_oddclocks_affine(quick=quick)

    ord_checks = audit_e889_satcol_s1_power_core(quick=quick)
    h2310, h30030, cls_cache = audit_e889_satcol_s2_monoid_classes(quick=quick)
    _, triples13 = audit_e889_satcol_s2_s3_sunit_exceptions(cls_cache, quick=quick)
    win_cnt = audit_e889_satcol_s3_windows_and_6z2(h30030, triples13, quick=quick)
    iv_cnt = audit_e889_satcol_s4_trough_bounds(quick=quick)
    return {
        "jc2_2q5w_p0": max_p0,
        "jc2_2q5w_dyadic": dyadic_pairs,
        "jc2_2q5w_twoband": two_band_cnt,
        "jc2_2q5w_clock_n": clk_n,
        "jc2_2q5w_branches": res_branches,
        "jc2_2q5w_affine": aff_cnt,
        "jc2_2q5w_active_rows": aff_active,
        "e889_satcol_orders": ord_checks,
        "e889_satcol_h2310": len(h2310),
        "e889_satcol_h30030": len(h30030),
        "e889_satcol_sunit13": len(triples13),
        "e889_satcol_windows": win_cnt,
        "e889_satcol_intervals": iv_cnt,
    }


# ============================================================================
# SELF-HYGIENE AST SCAN & 24 GENUINE SOURCE-MUTATION NEGATIVE CONTROLS
# ============================================================================

# END_CORE_MARKER

MUTATION_SPECS = (
    # Target A (12 mutations across all 5 modules)
    ("MUT01_jc2_2q5w_eq1_coeff", "3 * u_term - rhs_1 == e_k", "5 * u_term - rhs_1 == e_k"),
    ("MUT02_jc2_2q5w_c2_pow2", "if (half & (half - 1)) != 0:", "if half >= 2:"),
    ("MUT03_jc2_2q5w_slope_5_2", "if 2 * q <= 5 * w:", "if 2 * q < 5 * w:"),
    ("MUT04_jc2_2q5w_del_2rows", "if parity == 0 and (k & (k - 1)) == 0:", "if parity == 0 and (k % 4) == 0:"),
    ("MUT05_jc2_2q5w_twoband_gap", "v_max = c_val // 2 - 1", "v_max = m_val - c_val"),
    ("MUT06_jc2_2q5w_top_M", "m_top = 3 * h_val * (h_val - 1)", "m_top = 3 * h_val * (h_val + 1)"),
    ("MUT07_jc2_2q5w_clock_v2", "floor_v = k_blk + 1", "floor_v = k_blk + 2"),
    ("MUT08_jc2_2q5w_cross_sign", "c_right = (- (u_i * u_ip2)) % mod_p", "c_right = (u_i * u_ip2) % mod_p"),
    ("MUT09_jc2_2q5w_f_deg", "want_deg = 2 * d_deg - 2 * idx_i - 6", "want_deg = 2 * d_deg - 2 * idx_i - 4"),
    ("MUT10_jc2_2q5w_odd_gamma", "neg_gamma = (p_val - gamma) % p_val", "neg_gamma = gamma % p_val"),
    ("MUT11_jc2_2q5w_legendre", "scaled_v = n_idx - 1 + sp_2n1 - sp_n", "scaled_v = n_idx - 2 + sp_2n1 - sp_n"),
    ("MUT12_jc2_2q5w_affine_T", "rhs = add_f(rhs, t_arr[deg_i], Fraction(-3, 1))", "rhs = add_f(rhs, t_arr[deg_i], Fraction(3, 1))"),
    # Target B (12 mutations across all 5 modules)
    ("MUT13_e889_satcol_cyclotomic", "f_val = u_val * u_val - u_val + 1", "f_val = u_val * u_val + u_val + 1"),
    ("MUT14_e889_satcol_mordell_A", "a_mord = - 48 * d_val * d_val", "a_mord = - 16 * d_val * d_val"),
    ("MUT15_e889_satcol_vote_col", "col = (-b_res) % p_val", "col = b_res % p_val"),
    ("MUT16_e889_satcol_monoid_M", "if end_mod not in monoid_set:", "if end_mod in monoid_set:"),
    ("MUT17_e889_satcol_sunit_diff1", "if d_diff % h_diff == 0:", "if h_diff == 1 and d_diff == 1:"),
    ("MUT18_e889_satcol_v_strict", "if p_div > k_off:", "if p_div >= k_off:"),
    ("MUT19_e889_satcol_same_ep", "if u_ep != t_ep:", "if u_ep <= t_ep:"),
    ("MUT20_e889_satcol_smooth_diff", "if is_13_smooth(diff_ep):", "if diff_ep >= 1:"),
    ("MUT21_e889_satcol_win_no_tail", "m_hi = b_end + iroot(b_end, r_target)", "m_hi = b_end"),
    ("MUT22_e889_satcol_div_cover", "require(in_iv <= (y_lim + 2) * psi_val,", "require(in_iv <= psi_val - 1,"),
    ("MUT23_e889_satcol_crt_corr", "lhs_num * (m_mod ** (h_cols - 1)) <= (rhs_single ** h_cols)", "lhs_num * (m_mod ** (h_cols - 1)) > (rhs_single ** h_cols)"),
    ("MUT24_e889_satcol_6z2_parity", "require((alpha & 1) == 1 and (beta & 1) == 1,", "require((alpha & 1) == 0 and (beta & 1) == 1,"),
)



def audit_py39_hygiene(self_path):
    raw = self_path.read_bytes()
    require(not raw.startswith(b"\xef\xbb\xbf"), "UTF-8 BOM forbidden")
    require(b"\r" not in raw, "CR / CRLF line endings forbidden")
    max_line_bytes = 0
    for idx, line in enumerate(raw.split(b"\n"), 1):
        lb = len(line)
        if lb > max_line_bytes:
            max_line_bytes = lb
        require(lb <= 240, f"Line {idx} exceeds 240 UTF-8 bytes ({lb} B)")

    src = raw.decode("utf-8")
    tree = ast.parse(src, filename=str(self_path), feature_version=(3, 9))
    match_nodes = [n for n in ast.walk(tree) if type(n).__name__ == "Match"]
    require(len(match_nodes) == 0, "Python 3.10+ match/case forbidden")
    for node in ast.walk(tree):
        require(not isinstance(node, ast.Assert), "assert statement forbidden")
        require(not isinstance(node, ast.Div), "true division / forbidden")
        if isinstance(node, ast.Constant):
            require(not isinstance(node.value, float), "float literal forbidden")
        if isinstance(node, ast.Attribute):
            require(node.attr != "bit_count", "int.bit_count() forbidden in Python 3.9")
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
            require(node.func.id != "float", "float() call forbidden")
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow):
            if isinstance(node.right, ast.UnaryOp) and isinstance(node.right.op, ast.USub):
                raise VerificationFailure("Negative power syntax x ** (-k) forbidden")
    return max_line_bytes


def run_negative_control_mutations(self_path):
    full_src = self_path.read_text(encoding="utf-8")
    marker = "# END_CORE_MARKER"
    split_pos = full_src.find(marker)
    require(split_pos > 0, "Core marker missing")
    core_src = full_src[:split_pos]
    # Pre-warm S-unit cache once so compiled mutations reuse pure read-only S-unit triples
    sunit_cached = get_sunit_triples()

    killed = 0
    for mut_name, old_snip, new_snip in MUTATION_SPECS:
        occ = core_src.count(old_snip)
        require(occ == 1, f"Mutation {mut_name} target count {occ} != 1")
        mut_core = core_src.replace(old_snip, new_snip, 1)
        code_obj = compile(mut_core, f"<{mut_name}>", "exec")
        mut_ns = {"__name__": f"mut_{mut_name}"}
        exec(code_obj, mut_ns)
        # Share read-only S-unit list except when testing S-unit generator/direction itself
        if mut_name != "MUT17_e889_satcol_sunit_dir":
            mut_ns["_SUNIT_CACHE"] = sunit_cached
        caught_semantic = False
        try:
            mut_ns["run_core_audit"](quick=True)
        except Exception as exc:
            # Must be the mutated namespace's own VerificationFailure, never Syntax/Name/Type/ZeroDiv!
            if type(exc).__name__ == "VerificationFailure":
                caught_semantic = True
            else:
                raise VerificationFailure(
                    f"Mutation {mut_name} crashed with non-semantic {type(exc).__name__}: {exc}"
                )
        require(caught_semantic, f"Mutation {mut_name} SURVIVED undetected!")
        killed += 1
    return killed


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    self_path = pathlib.Path(__file__).resolve()
    max_lb = audit_py39_hygiene(self_path)
    stats = run_core_audit(quick=False)
    killed = run_negative_control_mutations(self_path)
    digest_payload = (
        f"p0={stats['jc2_2q5w_p0']}|dyadic={stats['jc2_2q5w_dyadic']}|twoband={stats['jc2_2q5w_twoband']}|"
        f"clk={stats['jc2_2q5w_clock_n']}|br={stats['jc2_2q5w_branches']}|aff={stats['jc2_2q5w_affine']}|"
        f"act={stats['jc2_2q5w_active_rows']}|ord={stats['e889_satcol_orders']}|"
        f"h={stats['e889_satcol_h2310']},{stats['e889_satcol_h30030']}|s13={stats['e889_satcol_sunit13']}|"
        f"win={stats['e889_satcol_windows']}|iv={stats['e889_satcol_intervals']}|mut={killed}"
    ).encode("utf-8")
    cert_sha = hashlib.sha256(digest_payload).hexdigest()

    sys.stdout.write(
        f"jc2_erdos889_audit Py3.9 hygiene: PASS (max_line_bytes={max_lb}, 0 float/assert/div/bit_count)\n"
    )
    sys.stdout.write(
        f"jc2_2q5w dyadic & 2-band: single_band_pairs={stats['jc2_2q5w_dyadic']} "
        f"two_band_instances={stats['jc2_2q5w_twoband']} hard_wall_2q_5W=VERIFIED\n"
    )
    sys.stdout.write(
        f"jc2_2q5w clocks & resultants: 2adic_clock_deg={stats['jc2_2q5w_clock_n']} "
        f"coprime_branches={stats['jc2_2q5w_branches']} odd_primes_checked=8\n"
    )
    sys.stdout.write(
        f"jc2_2q5w char-0 affine unit identities: {stats['jc2_2q5w_affine']}/17 "
        f"(active_Z_rows={stats['jc2_2q5w_active_rows']}, q1_boundary=4b^2-3)\n"
    )
    sys.stdout.write(
        f"e889_satcol power-core & monoids: order_checks={stats['e889_satcol_orders']} "
        f"|H_2310|={stats['e889_satcol_h2310']} |H_30030|={stats['e889_satcol_h30030']} classes=6/6\n"
    )
    sys.stdout.write(
        f"e889_satcol S-unit & windows: sunit_11_13=190/{stats['e889_satcol_sunit13']} "
        f"window_rows={stats['e889_satcol_windows']}/6 hunt_80=20/12/1/1/6\n"
    )
    sys.stdout.write(
        f"jc2_erdos889_audit genuine semantic source mutations killed: {killed}/24\n"
    )
    sys.stdout.write(f"jc2_erdos889_audit verification digest SHA256: {cert_sha}\n")
    sys.stdout.write("PASS jc2_erdos889_audit (jc2_2q5w + e889_satcol clean-room INDEPENDENT VERIFIER)\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
