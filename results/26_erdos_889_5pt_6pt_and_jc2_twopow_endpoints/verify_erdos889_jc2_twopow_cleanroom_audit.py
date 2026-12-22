#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Clean-room zero-code-sharing INDEPENDENT VERIFIER for e889_jc2_2pow_aud (Targets A: e889_56st, B: jc2_2pow).

Strict Python 3.9 stdlib only; zero float, complex, assert, Div, neg_pow, Match, bit_count.
"""

import ast
import hashlib
import os
import sys


class AuditError(Exception):
    """Raised when an independent mathematical verification check fails."""


def require(cond, msg):
    if not cond:
        raise AuditError(msg)


# ==============================================================================
# 1. Exact Integer & Rational Arithmetic Primitives (Zero Float, Zero Div)
# ==============================================================================

def igcd(a, b):
    x = a if a >= 0 else -a
    y = b if b >= 0 else -b
    while y != 0:
        x, y = y, x % y
    return x


def bit_len(n):
    if n <= 0:
        raise AuditError("bit_len requires positive integer")
    return n.bit_length()


def popcount_int(x):
    return bin(x).count("1")


def v2_int(n):
    if n == 0:
        return 1000000000
    x = n if n >= 0 else -n
    c = 0
    while (x & 1) == 0:
        x >>= 1
        c += 1
    return c


def v2_fact(k):
    return k - popcount_int(k)


class Frac(object):
    __slots__ = ("num", "den")

    def __init__(self, num, den=1):
        if den == 0:
            raise AuditError("Zero denominator in Frac")
        if den < 0:
            num = -num
            den = -den
        if num == 0:
            self.num = 0
            self.den = 1
        else:
            g = igcd(num, den)
            self.num = num // g
            self.den = den // g

    def __eq__(self, other):
        return self.num == other.num and self.den == other.den

    def __ne__(self, other):
        return self.num != other.num or self.den != other.den

    def __lt__(self, other):
        return self.num * other.den < other.num * self.den

    def __le__(self, other):
        return self.num * other.den <= other.num * self.den

    def __gt__(self, other):
        return self.num * other.den > other.num * self.den

    def __ge__(self, other):
        return self.num * other.den >= other.num * self.den

    def __repr__(self):
        if self.den == 1:
            return str(self.num)
        return str(self.num) + ":" + str(self.den)


FZERO = Frac(0, 1)
FONE = Frac(1, 1)


def fadd(a, b):
    return Frac(a.num * b.den + b.num * a.den, a.den * b.den)


def fsub(a, b):
    return Frac(a.num * b.den - b.num * a.den, a.den * b.den)


def fmul(a, b):
    return Frac(a.num * b.num, a.den * b.den)


def fdiv(a, b):
    if b.num == 0:
        raise AuditError("Division by zero Frac")
    return Frac(a.num * b.den, a.den * b.num)


def v2_frac(q_val):
    if q_val.num == 0:
        return 1000000000
    return v2_int(q_val.num) - v2_int(q_val.den)


def sieve_primes(limit):
    is_p = [True] * (limit + 1)
    if limit >= 0:
        is_p[0] = False
    if limit >= 1:
        is_p[1] = False
    i = 2
    while i * i <= limit:
        if is_p[i]:
            j = i * i
            while j <= limit:
                is_p[j] = False
                j += i
        i += 1
    return [idx for idx, flag in enumerate(is_p) if flag]


PRIMES_27K = sieve_primes(27000)
PRIMES_2K = [p for p in PRIMES_27K if p <= 2000]
PRIMES_400 = [p for p in PRIMES_27K if p <= 400]


# ==============================================================================
# 2. Target A (e889_56st) Core Mathematical Production Functions
# ==============================================================================

def is_smooth_upto(val, max_p):
    x = val if val >= 0 else -val
    if x == 0:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23):
        if p > max_p:
            break
        while x % p == 0:
            x //= p
    return x == 1


def distinct_votes_above_k(n_val, k, primes_pool):
    v = n_val
    cnt = 0
    for p in primes_pool:
        if p * p > v:
            break
        if v % p == 0:
            if p > k:
                cnt += 1
            while v % p == 0:
                v //= p
    if v > 1 and v > k:
        cnt += 1
    return cnt


def e889_56st_window_all_k_min_k(b_start, w, primes_pool):
    hi = b_start + w - 1
    k = 0
    while (k + 1) * (k + 1) * (k + 1) <= hi + k:
        for j in range(w):
            if distinct_votes_above_k(b_start + j + k, k, primes_pool) >= 3:
                return k
        k += 1
    return -1


def e889_56st_scan_all_k_low(w, max_n, primes_pool):
    good_b = [False] * (max_n + w + 2)
    for b in range(1, max_n + w + 1):
        k = 0
        while (k + 1) * (k + 1) * (k + 1) <= b + k:
            if distinct_votes_above_k(b + k, k, primes_pool) >= 3:
                good_b[b] = True
                break
            k += 1
    lows = []
    for n in range(1, max_n + 1):
        ok = False
        for j in range(w):
            if good_b[n + j]:
                ok = True
                break
        if not ok:
            lows.append(n)
    return lows


def e889_56st_layer1_sieve(w):
    m1 = 30030
    compat = set()
    for a in range(1, 61):
        p2 = pow(2, a, m1)
        for b in range(1, 61):
            compat.add((p2 * pow(3, b, m1)) % m1)
    p6 = (2, 3, 5, 7, 11, 13)
    raw_cnt = 0
    surv = []
    max_abs_d = 0
    for r in range(m1):
        c = (6 - (r % 6)) % 6
        u = w - 1 - c
        elim = False
        for j in range(w + 12):
            d = j - c
            k = (d - u) if (d - u) > 0 else 0
            val = r + j
            votes = 0
            for p in p6:
                if p > k and (val % p == 0):
                    votes += 1
            if votes >= 3:
                elim = True
                break
            if votes == 2 and d != 0 and is_smooth_upto(d, 13):
                ad = d if d >= 0 else -d
                if ad > max_abs_d:
                    max_abs_d = ad
                elim = True
                break
        if not elim:
            raw_cnt += 1
            if ((r + c) % m1) in compat:
                surv.append(r)
    return raw_cnt, surv, max_abs_d


def e889_56st_layer2_class_entry_cells(w, r0, compat_l2_set):
    m1 = 30030
    m2 = 223092870
    l2 = 37182145
    p9 = (2, 3, 5, 7, 11, 13, 17, 19, 23)
    c = (6 - (r0 % 6)) % 6
    u = w - 1 - c
    compat_lifts = 0
    step = 0
    while r0 + step * m1 < m2:
        n_mod = r0 + step * m1
        m_mod = (n_mod + c) % m2
        elim = False
        for d in range(-c, u + 23):
            k = (d - u) if (d - u) > 0 else 0
            val = n_mod + c + d
            votes = 0
            for p in p9:
                if p > k and (val % p == 0):
                    votes += 1
            if votes >= 3:
                elim = True
                break
            if votes == 2 and d != 0 and is_smooth_upto(d, 23):
                elim = True
                break
        if not elim and ((m_mod // 6) % l2) in compat_l2_set:
            compat_lifts += 1
        step += 1
    return compat_lifts * 660


def e889_56st_min_k_patch_window(m_val, rems, mod_ps, c, w):
    u = w - 1 - c
    np_len = len(mod_ps)
    for k in range(5):
        for d in range(-c, u + k + 1):
            if d == 0:
                continue
            votes = 0
            if (d % 2 == 0) and 2 > k:
                votes += 1
            if (d % 3 == 0) and 3 > k:
                votes += 1
            hit_ps = []
            for idx in range(np_len):
                p = mod_ps[idx]
                if p <= k:
                    continue
                if (rems[idx] + d) % p == 0:
                    votes += 1
                    hit_ps.append(p)
                    if votes >= 3:
                        return k
            if votes == 2:
                val = m_val + d
                if d % 2 == 0:
                    while val % 2 == 0:
                        val //= 2
                if d % 3 == 0:
                    while val % 3 == 0:
                        val //= 3
                for hp in hit_ps:
                    while val % hp == 0:
                        val //= hp
                if val > 1:
                    return k
        for d in range(-c, u + k + 1):
            if d == 0:
                continue
            val = m_val + d
            found = 0
            for p_big in PRIMES_27K:
                if val % p_big == 0:
                    if p_big > k:
                        found += 1
                        if found >= 3:
                            return k
                    while val % p_big == 0:
                        val //= p_big
                    if val == 1:
                        break
            if val > 1 and found >= 2:
                return k
    return -1


def e889_56st_finite_patch_sweep(l1_6_set, l1_5_set):
    lim60 = (10 ** 60) + 5
    n_max = 10 ** 60
    b52c = 52 * 6313843404
    maxi = 205
    maxj = 130
    p2_big = [1] * (maxi + 1)
    for i in range(1, maxi + 1):
        p2_big[i] = p2_big[i - 1] * 2
    p3_big = [1] * (maxj + 1)
    for j in range(1, maxj + 1):
        p3_big[j] = p3_big[j - 1] * 3
    mod_ps = [p for p in PRIMES_2K if p >= 5]
    m6_mod = [
        (p, [pow(2, i, p) for i in range(maxi + 1)], [pow(3, j, p) for j in range(maxj + 1)])
        for p in mod_ps
    ]
    h6_lo = {}
    h6_hi = {}
    h5 = {}
    tot_m = 0
    for i in range(maxi + 1):
        v2 = 6 * p2_big[i]
        if v2 > lim60:
            break
        for j in range(maxj + 1):
            m_val = v2 * p3_big[j]
            if m_val > lim60:
                break
            tot_m += 1
            r30 = m_val % 30030
            rems = [(6 * r2[i] * r3[j]) % p for (p, r2, r3) in m6_mod]
            for c in range(6):
                n_val = m_val - c
                r_n = (r30 - c) % 30030
                if 214 <= n_val <= n_max:
                    if n_val <= b52c:
                        kv = e889_56st_min_k_patch_window(m_val, rems, mod_ps, c, 6)
                        require(kv >= 0, "Unresolved w=6 <=52C patch candidate")
                        h6_lo[kv] = h6_lo.get(kv, 0) + 1
                    elif r_n in l1_6_set:
                        kv = e889_56st_min_k_patch_window(m_val, rems, mod_ps, c, 6)
                        require(kv >= 0, "Unresolved w=6 >52C patch candidate")
                        h6_hi[kv] = h6_hi.get(kv, 0) + 1
                if 4373 <= n_val <= n_max:
                    if n_val <= b52c or (r_n in l1_5_set):
                        kv = e889_56st_min_k_patch_window(m_val, rems, mod_ps, c, 5)
                        require(kv >= 0, "Unresolved w=5 patch candidate")
                        h5[kv] = h5.get(kv, 0) + 1
    return tot_m, h6_lo, h6_hi, h5


def legendre_bit(a_val, p):
    rem = a_val % p
    if rem == 0:
        return 0
    r = pow(rem, (p - 1) // 2, p)
    if r == p - 1:
        return 1
    return 0


def f2_in_span(target, vecs):
    basis = []
    for vec in vecs:
        v = vec
        for b_vec in basis:
            lead = b_vec & (~b_vec + 1)
            if v & lead:
                v ^= b_vec
        if v != 0:
            basis.append(v)
    cur = target
    for b_vec in basis:
        lead = b_vec & (~b_vec + 1)
        if cur & lead:
            cur ^= b_vec
    return cur == 0


def poly_eval_int(coeffs, z_val):
    acc = 0
    for idx in range(len(coeffs) - 1, -1, -1):
        acc = acc * z_val + coeffs[idx]
    return acc


def poly_eval_mod(coeffs, z_val, mod_p):
    acc = 0
    for idx in range(len(coeffs) - 1, -1, -1):
        acc = (acc * z_val + coeffs[idx]) % mod_p
    return acc


def poly_shift_plus_2(coeffs):
    deg = len(coeffs) - 1
    out = [0] * (deg + 1)
    binom = [[0] * (deg + 1) for _ in range(deg + 1)]
    for n_i in range(deg + 1):
        binom[n_i][0] = 1
        for k_i in range(1, n_i + 1):
            binom[n_i][k_i] = binom[n_i - 1][k_i - 1] + binom[n_i - 1][k_i]
    for m_i in range(deg + 1):
        cm = coeffs[m_i]
        for r_i in range(m_i + 1):
            out[r_i] += cm * binom[m_i][r_i] * (1 << (m_i - r_i))
    return out


def e889_56st_verify_cat_row(row):
    i_exp, j_exp, d_off, s_mul, slots = row
    require(1 <= i_exp <= 12 and 1 <= j_exp <= 12, "Invalid (i,j) in CAT row")
    require(d_off != 0 and is_smooth_upto(d_off, 3), "D must be nonzero 2,3-smooth")
    require(s_mul >= 1 and is_smooth_upto(s_mul, 3), "s must be positive 2,3-smooth")
    deg_sum = 0
    max_b_bound = 0
    c_sunit = 6313843404
    h_val = (1 << i_exp) * (3 ** j_exp)
    for coeffs in slots:
        deg = len(coeffs) - 1
        require(deg >= 1 and coeffs[-1] > 0, "Invalid slot degree/lead")
        deg_sum += deg
        shifted = poly_shift_plus_2(coeffs)
        require(shifted[0] > 1, "Shifted slot constant <= 1 at Z+2")
        for sc in shifted:
            require(sc >= 0, "Negative coefficient in f_t(Z+2)")
        nz = [idx for idx, val in enumerate(coeffs) if val != 0]
        if len(nz) == 2 and nz[0] == 0:
            l_deg = nz[1]
            a_c = coeffs[l_deg]
            b_c = coeffs[0] if coeffs[0] >= 0 else -coeffs[0]
            if is_smooth_upto(a_c, 23) and is_smooth_upto(b_c, 23) and (12 % l_deg == 0):
                bnd = h_val * ((b_c * c_sunit) ** (12 // l_deg))
                if bnd > max_b_bound:
                    max_b_bound = bnd
    require(deg_sum == 12, "Slot degrees do not sum to 12")
    for z_test in range(13):
        lhs = s_mul
        for coeffs in slots:
            lhs *= poly_eval_int(coeffs, z_test)
        rhs = h_val * (z_test ** 12) + d_off
        require(lhs == rhs, "Polynomial identity mismatch in CAT row")
    return max_b_bound


class A363PeriodCtx(object):
    def __init__(self, h_per):
        self.h_per = h_per
        self.e12 = h_per // 12
        self.e3 = h_per // 3
        self.ph = []
        self.pe12 = []
        self.pe3 = []
        for p in PRIMES_27K:
            if p <= 3:
                continue
            if pow(2, h_per, p) == 1 and pow(3, h_per, p) == 1:
                if len(self.ph) < 62:
                    self.ph.append(p)
            if pow(2, self.e12, p) == 1 and pow(3, self.e12, p) == 1:
                if len(self.pe12) < 62:
                    self.pe12.append(p)
            if pow(2, self.e3, p) == 1 and pow(3, self.e3, p) == 1:
                if len(self.pe3) < 62:
                    self.pe3.append(p)
        self.chi_small_ph = {}
        self.chi_small_pe12 = {}
        self.sub_e12 = {}
        for sp in PRIMES_400:
            m_ph = 0
            for idx, q in enumerate(self.ph):
                if legendre_bit(sp, q):
                    m_ph |= (1 << idx)
            self.chi_small_ph[sp] = m_ph
            m_p12 = 0
            for idx, q in enumerate(self.pe12):
                if legendre_bit(sp, q):
                    m_p12 |= (1 << idx)
            self.chi_small_pe12[sp] = m_p12
            if sp >= 5:
                g2 = pow(2, self.e12, sp)
                g3 = pow(3, self.e12, sp)
                vis = set([1])
                queue = [1]
                qh = 0
                while qh < len(queue):
                    cur = queue[qh]
                    qh += 1
                    for nxt in ((cur * g2) % sp, (cur * g3) % sp):
                        if nxt not in vis:
                            vis.add(nxt)
                            queue.append(nxt)
                self.sub_e12[sp] = tuple(sorted(vis))
        self.chi_ph_on_ph = []
        for p in self.ph:
            msk = 0
            for idx, q in enumerate(self.ph):
                if legendre_bit(p, q):
                    msk |= (1 << idx)
            self.chi_ph_on_ph.append(msk)
        self.chi_pe12_on_pe12 = []
        for p in self.pe12:
            msk = 0
            for idx, q in enumerate(self.pe12):
                if legendre_bit(p, q):
                    msk |= (1 << idx)
            self.chi_pe12_on_pe12.append(msk)


def e889_56st_slot_votes(ctx, coeffs, k, z0_pe12, z0_small):
    kn_indices = []
    valid_q = 0
    chi_f = 0
    for idx, p in enumerate(ctx.pe12):
        val = poly_eval_mod(coeffs, z0_pe12[idx], p)
        if val == 0:
            if p > k:
                kn_indices.append(idx)
        else:
            valid_q |= (1 << idx)
            if legendre_bit(val, p):
                chi_f |= (1 << idx)
    known_primes = [ctx.pe12[idx] for idx in kn_indices]
    vecs = [ctx.chi_pe12_on_pe12[idx] & valid_q for idx in kn_indices]
    max_s_prime = max(known_primes) if known_primes else 0
    allowed_small = []
    for sp in (2, 3):
        has_r = False
        for x_mod in range(sp):
            if poly_eval_mod(coeffs, x_mod, sp) == 0:
                has_r = True
                break
        if has_r:
            allowed_small.append(sp)
            if sp > max_s_prime:
                max_s_prime = sp
            vecs.append(ctx.chi_small_pe12[sp] & valid_q)
    lim = k if k > 3 else 3
    for sp in PRIMES_400:
        if sp < 5:
            continue
        if sp > lim:
            break
        z0 = z0_small[sp]
        has_r = False
        for sub_el in ctx.sub_e12[sp]:
            zeta = (z0 * sub_el) % sp
            if poly_eval_mod(coeffs, zeta, sp) == 0:
                has_r = True
                break
        if has_r:
            allowed_small.append(sp)
            if sp > max_s_prime:
                max_s_prime = sp
            vecs.append(ctx.chi_small_pe12[sp] & valid_q)
    nz = [idx for idx, val in enumerate(coeffs) if val != 0]
    ps_binom23 = False
    if len(nz) == 2 and nz[0] == 0 and (12 % nz[1] == 0):
        b_abs = coeffs[0] if coeffs[0] >= 0 else -coeffs[0]
        if is_smooth_upto(coeffs[nz[1]], 23) and is_smooth_upto(b_abs, 23):
            ps_binom23 = True
    extra = 0
    if len(vecs) == 0:
        extra = 1
    elif not f2_in_span(chi_f & valid_q, vecs):
        extra = 1
    elif ps_binom23 and max_s_prime <= 23:
        extra = 1
    return len(kn_indices) + extra, known_primes, allowed_small


def e889_56st_certify_tail_cell(ctx, w, c, a_exp, b_exp, cat_rows):
    u = w - 1 - c
    max_k = 384 if w == 6 else 385
    m_mod_ph = [(pow(2, a_exp, p) * pow(3, b_exp, p)) % p for p in ctx.ph]
    ph_map = {}
    for idx, p in enumerate(ctx.ph):
        if p <= 400:
            ph_map[p] = idx
    for d in range(-c, 350):
        k = (d - u) if (d - u) > 0 else 0
        if k > max_k:
            continue
        kn_small = []
        kn_ph = []
        if (d % 2 == 0) and 2 > k:
            kn_small.append(2)
        if (d % 3 == 0) and 3 > k:
            kn_small.append(3)
        for idx, p in enumerate(ctx.ph):
            if len(kn_small) + len(kn_ph) >= 3:
                break
            if (m_mod_ph[idx] + d) % p == 0 and p > k:
                kn_ph.append(idx)
        tot_kn = len(kn_small) + len(kn_ph)
        if tot_kn >= 3:
            return ("ORD", d, k)
        if tot_kn == 2:
            valid_q = 0
            chi_g = 0
            for idx, p in enumerate(ctx.ph):
                g_val = (m_mod_ph[idx] + d) % p
                if g_val != 0:
                    valid_q |= (1 << idx)
                    if legendre_bit(g_val, p):
                        chi_g |= (1 << idx)
            vecs = []
            for sp in kn_small:
                vecs.append(ctx.chi_small_ph[sp] & valid_q)
            for idx in kn_ph:
                vecs.append(ctx.chi_ph_on_ph[idx] & valid_q)
            if 2 <= k and (d % 2 == 0):
                vecs.append(ctx.chi_small_ph[2] & valid_q)
            if 3 <= k and (d % 3 == 0):
                vecs.append(ctx.chi_small_ph[3] & valid_q)
            for sp in PRIMES_400:
                if sp < 5:
                    continue
                if sp > k:
                    break
                p_idx = ph_map.get(sp, -1)
                if p_idx != -1 and ((m_mod_ph[p_idx] + d) % sp != 0):
                    continue
                vecs.append(ctx.chi_small_ph[sp] & valid_q)
            if not f2_in_span(chi_g & valid_q, vecs):
                return ("ORD_ESC", d, k)
    if (a_exp & 1) == 1 and (b_exp & 1) == 1:
        k6 = (6 - u) if (6 - u) > 0 else 0
        if k6 <= max_k:
            g_odd = igcd(igcd(a_exp - 1, b_exp - 1), ctx.h_per)
            while (g_odd & 1) == 0:
                g_odd >>= 1
            zv = (1 if 2 > k6 else 0) + (1 if 3 > k6 else 0)
            e_div = 1
            while e_div <= g_odd:
                if g_odd % e_div == 0 and (4 * e_div + 1 > k6):
                    zv += 1
                e_div += 2
            if zv >= 3:
                return ("ZSIG", 6, k6)
    i_exp = 1 + ((a_exp - 1) % 12)
    j_exp = 1 + ((b_exp - 1) % 12)
    u0 = (a_exp - i_exp) // 12
    v0 = (b_exp - j_exp) // 12
    z0_pe12 = [(pow(2, u0, p) * pow(3, v0, p)) % p for p in ctx.pe12]
    z0_small = {}
    for sp in PRIMES_400:
        if sp >= 5:
            z0_small[sp] = (pow(2, u0, sp) * pow(3, v0, sp)) % sp
    for row in cat_rows:
        ri, rj, d_off, s_mul, slots = row
        if ri != i_exp or rj != j_exp:
            continue
        if d_off < -c:
            continue
        k = (d_off - u) if (d_off - u) > 0 else 0
        if k > max_k:
            continue
        tot = 0
        if (s_mul % 2 == 0) and 2 > k:
            tot += 1
        if (s_mul % 3 == 0) and 3 > k:
            tot += 1
        for coeffs in slots:
            if tot >= 3:
                break
            sv, _, _ = e889_56st_slot_votes(ctx, coeffs, k, z0_pe12, z0_small)
            tot += sv
        if tot >= 3:
            return ("CAT", d_off, k)
    return ("OPEN", 0, -1)


def e889_56st_40pt_mod12_phases():
    m40 = 223092870
    l40 = m40 // 30
    g2 = pow(2, 12, l40)
    g3 = pow(3, 12, l40)
    g5 = pow(5, 12, l40)
    h12 = set([1])
    queue = [1]
    qh = 0
    while qh < len(queue):
        cur = queue[qh]
        qh += 1
        for g in (g2, g3, g5):
            nxt = (cur * g) % l40
            if nxt not in h12:
                h12.add(nxt)
                queue.append(nxt)
    all_cls = (1, 9699691, 38798761, 58198141, 93933841, 103633531, 152131981)
    cls_cosets = {}
    for r in all_cls:
        base = ((r + 29) // 30) % l40
        cls_cosets[r] = set((base * h) % l40 for h in h12)
    phase_map = {}
    for r in all_cls:
        phase_map[r] = []
    for i0 in range(1, 13):
        for j0 in range(1, 13):
            for l0 in range(1, 13):
                val = ((1 << i0) * (3 ** j0) * (5 ** l0))
                if val % 30 != 0:
                    continue
                v30 = (val // 30) % l40
                for r in all_cls:
                    if v30 in cls_cosets[r]:
                        phase_map[r].append((i0, j0, l0))
    return len(h12), phase_map


def e889_56st_40pt_sweep(max_exp10):
    lim40 = (10 ** max_exp10) + 29
    m40 = 223092870
    all_cls = (1, 9699691, 38798761, 58198141, 93933841, 103633531, 152131981)
    cls_idx = {r: idx for idx, r in enumerate(all_cls)}
    maxa = (max_exp10 * 10 + 2) // 3 + 5
    maxb = (max_exp10 * 21) // 10 + 5
    maxc = (max_exp10 * 3) // 2 + 5
    p2_big = [1] * (maxa + 1)
    for i in range(1, maxa + 1):
        p2_big[i] = p2_big[i - 1] * 2
    p3_big = [1] * (maxb + 1)
    for i in range(1, maxb + 1):
        p3_big[i] = p3_big[i - 1] * 3
    p5_big = [1] * (maxc + 1)
    for i in range(1, maxc + 1):
        p5_big[i] = p5_big[i - 1] * 5
    mod_ps = [p for p in PRIMES_400 if p >= 7]
    np_len = len(mod_ps)
    p2_mod = [[pow(2, i, p) for i in range(maxa + 1)] for p in mod_ps]
    p3_mod = [[pow(3, i, p) for i in range(maxb + 1)] for p in mod_ps]
    p5_mod = [[pow(5, i, p) for i in range(maxc + 1)] for p in mod_ps]
    p2_m = [pow(2, i, m40) for i in range(maxa + 1)]
    p3_m = [pow(3, i, m40) for i in range(maxb + 1)]
    p5_m = [pow(5, i, m40) for i in range(maxc + 1)]
    base_cnt = [0] * 40
    for j in range(40):
        d = j - 29
        if d != 0:
            base_cnt[j] = (
                (1 if d % 2 == 0 else 0)
                + (1 if d % 3 == 0 else 0)
                + (1 if d % 5 == 0 else 0)
            )
    hit_j = []
    for p in mod_ps:
        tbl = []
        for rem in range(p):
            first_j = (29 - rem) % p
            tbl.append(tuple(j for j in range(first_j, 40, p) if j != 29))
        hit_j.append(tbl)
    counts = [0] * 7
    for i0, j0, l0 in ((1, 1, 1), (7, 7, 7), (5, 9, 5), (11, 3, 11)):
        for a in range(i0, maxa + 1, 12):
            va = p2_big[a]
            if va > lim40:
                break
            for b in range(j0, maxb + 1, 12):
                vab = va * p3_big[b]
                if vab > lim40:
                    break
                if l0 > maxc or vab * p5_big[l0] > lim40:
                    continue
                lo = 0
                hi = (maxc - l0) // 12
                while lo < hi:
                    mid = (lo + hi + 1) // 2
                    if vab * p5_big[l0 + 12 * mid] <= lim40:
                        lo = mid
                    else:
                        hi = mid - 1
                c_hi = l0 + 12 * lo
                p23_m = (p2_m[a] * p3_m[b]) % m40
                p23_ps = [(p2_mod[k][a] * p3_mod[k][b]) % mod_ps[k] for k in range(np_len)]
                for c in range(l0, c_hi + 1, 12):
                    if a + b + c < 15 and vab * p5_big[c] < 1081:
                        continue
                    r_n = (p23_m * p5_m[c] - 29) % m40
                    cidx = cls_idx.get(r_n, -1)
                    if cidx == -1:
                        continue
                    counts[cidx] += 1
                    cnt = base_cnt[:]
                    ok = False
                    for k in range(np_len):
                        p = mod_ps[k]
                        rem = (p23_ps[k] * p5_mod[k][c]) % p
                        for j in hit_j[k][rem]:
                            nj = cnt[j] + 1
                            if nj >= 4:
                                ok = True
                                break
                            cnt[j] = nj
                        if ok:
                            break
                    if not ok:
                        m_val = vab * p5_big[c]
                        for j in range(40):
                            if cnt[j] == 3:
                                val = m_val + j - 29
                                for bp in (2, 3, 5):
                                    if (j - 29) % bp == 0:
                                        while val % bp == 0:
                                            val //= bp
                                for k in range(np_len):
                                    p = mod_ps[k]
                                    if ((p23_ps[k] * p5_mod[k][c]) + j - 29) % p == 0:
                                        while val % p == 0:
                                            val //= p
                                if val > 1:
                                    ok = True
                                    break
                    require(ok, "40-pt center failed 4-vote check")
    return counts


def e889_56st_matveev_tk(k_max):
    period = 4620
    wheel = [j for j in range(period) if (j & 3) == 1 and igcd(j, 1155) == 1]
    full_q = (k_max + 1) // period
    rem = (k_max + 1) % period
    cnt = full_q * len(wheel)
    for w_r in wheel:
        if w_r < rem:
            cnt += 1
    if 1 <= k_max:
        cnt -= 1
    return 3 + cnt


def e889_56st_matveev_bounds(i0, j0, l0):
    h_val = (1 << i0) * (3 ** j0) * (5 ** l0)
    s_fac = 2 if i0 >= 6 else 1
    d_val = (64 * h_val) // (s_fac ** 12)
    k_max = d_val - 10
    tk = e889_56st_matveev_tk(k_max)
    e_val = 1 + 5 * (tk + 3) + 5 * bit_len(tk) + tk * bit_len(bit_len(k_max))
    j_val = e_val + bit_len(16 * (e_val + 8))
    old_lb = 2 * (k_max + 10) * (bit_len(60 * k_max) - 1)
    ratio = old_lb // j_val
    require(693 * (1 << (j_val - e_val)) > 8000 * (e_val + 8), "Matveev U_0 inequality failed")
    return k_max, tk, e_val, j_val, old_lb, ratio


def e889_56st_collision_free_n(y_lim, x_mul, t_val):
    p_board = [p for p in PRIMES_400 if p <= y_lim]
    primorial = 1
    for p in p_board:
        primorial *= p
    x_val = primorial * x_mul
    n_val = 1 + 2 * (x_val ** (3 ** t_val))
    factors = [x_val + 1]
    for idx in range(t_val):
        yi = x_val ** (3 ** idx)
        factors.append(yi * yi - yi + 1)
    prod_f = 1
    for f_i in factors:
        require(f_i > 1, "Collision-free slot <= 1")
        for p in p_board:
            require(f_i % p == 1, "Slot not == 1 mod board prime")
        prod_f *= f_i
    require(2 * prod_f == n_val + 1, "Algebraic tower factorization mismatch")
    for i_a in range(len(factors)):
        for i_b in range(i_a + 1, len(factors)):
            require(igcd(factors[i_a], factors[i_b]) == 1, "Tower slots share factor")
    votes_k1 = distinct_votes_above_k(n_val + 1, 1, PRIMES_27K)
    return n_val, votes_k1


# ==============================================================================
# 3. Target B (jc2_2pow) Core Mathematical Production Functions
# ==============================================================================

def jc2_2pow_base_series_c(max_k):
    c_arr = [FZERO] * (max_k + 1)
    c_arr[0] = Frac(-1, 1)
    for k in range(1, max_k + 1):
        s = Frac(3, 1) if k == 1 else FZERO
        conv = FZERO
        for i in range(1, k):
            conv = fadd(conv, fmul(c_arr[i], c_arr[k - i]))
        s = fadd(s, fmul(Frac(k - 1, 1), conv))
        c_arr[k] = fdiv(s, Frac(2 * k - 1, 1))
    return c_arr


def jc2_2pow_shallow_half_sq_v2(q):
    d = 2 * q - 1
    c_arr = jc2_2pow_base_series_c(d + 2)
    j = 1
    while (j << 1) <= 2 * q - 1:
        j <<= 1
    target_k = 2 * j + 2
    lo = target_k - d
    acc = FZERO
    for i in range(lo, d + 1):
        acc = fadd(acc, fmul(c_arr[i], c_arr[target_k - i]))
    return v2_frac(acc)


def jc2_2pow_even_mixed_ratio(q, k, a):
    b = k - a
    d_big = q + k - 1 + 2 * q * (q + 2 * k)
    num_dev = d_big + 8 * a * b
    f1 = Frac(num_dev, d_big)
    f2 = Frac((2 * q - 1) * (2 * q + 4 * k - 1), (2 * q + 4 * a - 1) * (2 * q + 4 * b - 1))
    return fmul(f1, f2), d_big


def jc2_2pow_clock_binomial_sum_v2(q, k):
    full_sum = FONE
    b_cur = 1
    for a in range(1, (k + 1) // 2):
        b_cur = (b_cur * (k - a + 1)) // a
        rat, _ = jc2_2pow_even_mixed_ratio(q, k, a)
        full_sum = fadd(full_sum, fmul(Frac(b_cur, 1), rat))
    if (k & 1) == 0:
        hk = k // 2
        b_mid = (b_cur * (k - hk + 1)) // hk
        # Diagonal h_{q+2a, q+2a} / h_{q, q+2k} with 2*a = k => i = q + k:
        i_mid = q + k
        h_diag = Frac(-6 * (i_mid + 1), (2 * i_mid - 1) * (4 * i_mid - 1))
        j_hi = q + 2 * k
        h_target = Frac(
            -6 * (4 * q * j_hi + q + j_hi - 2),
            (2 * q - 1) * (2 * j_hi - 1) * (2 * q + 2 * j_hi - 1),
        )
        # In P^2 expansion, off-diagonal Y_{q+2a}Y_{q+2b} had h_{ij}, diagonal Y_{q+k}^2 has h_{ii},
        # divided by h_{q, q+2k} / k! * (1 / (hk! hk!)) = binom(k, hk) * h_diag / h_target!
        diag_term = fmul(Frac(b_mid, 1), fdiv(h_diag, h_target))
        full_sum = fadd(full_sum, diag_term)
    return v2_frac(full_sum)


def jc2_2pow_clock_prices(q, x_seed, z_seed):
    e = v2_int(q)
    lim_k = 1 << e
    out = []
    for h in range(q):
        k = h // 2
        delta = h & 1
        if k > lim_k:
            break
        val = fadd(
            fsub(fmul(Frac(k, 1), x_seed), Frac(v2_fact(k), 1)),
            fmul(Frac(delta, 1), z_seed),
        )
        out.append(val)
    return out


def jc2_2pow_clock_lower_bound_L(q):
    e = v2_int(q)
    k_half = (q - 1) // 2
    k_cap = 1 << e
    k_use = k_half if k_half <= k_cap else k_cap
    return 5 + 2 * k_use * (e + 2) + 2 * v2_fact(k_use)


def jc2_2pow_slanted_s0_and_j(q):
    d = 2 * q - 1
    j_max = 0
    for i in range(q, d + 1):
        vi = v2_int(i + 1)
        if vi > j_max:
            j_max = vi
    s0 = FZERO
    for i in range(q, d):
        vi = v2_int(i + 1)
        c1 = Frac(vi - 3, 2)
        if c1 > s0:
            s0 = c1
        if i <= d - 2:
            c2 = Frac(vi - 1, 4)
            if c2 > s0:
                s0 = c2
    return s0, j_max


def jc2_2pow_old_u_bound(q):
    d = 2 * q - 1
    j_max = 0
    for i in range(q, d + 1):
        vi = v2_int(i + 1)
        if vi > j_max:
            j_max = vi
    s_old = FZERO
    c1 = Frac(j_max - 3, 2)
    c2 = Frac(j_max - 1, 4)
    if c1 > s_old:
        s_old = c1
    if c2 > s_old:
        s_old = c2
    return fadd(fmul(Frac(d, 1), s_old), Frac(1 + j_max, 2))


def jc2_2pow_pole_collision_bounds(q):
    d = 2 * q - 1
    l_val = Frac(jc2_2pow_clock_lower_bound_L(q), 1)
    s0, j_max = jc2_2pow_slanted_s0_and_j(q)
    u_bound = fadd(fmul(Frac(d, 1), s0), Frac(1 + j_max, 2))
    u_old = jc2_2pow_old_u_bound(q)
    return l_val, s0, j_max, u_bound, u_old


def jc2_2pow_d2q_top_v2_g_minus_1_sq(q):
    rhs_coeff = 2 * (2 * q + 1)
    ratio = Frac(rhs_coeff, 3)
    return v2_frac(ratio)


def jc2_2pow_d2q_mixed_2qp2_formula(q):
    q2 = q * q
    q3 = q2 * q
    q4 = q2 * q2
    poly_num = -36 * (16 * q4 + 56 * q3 + 80 * q2 + 16 * q - 3)
    poly_den = (2 * q - 1) * (2 * q + 1) * (2 * q + 3) * (4 * q + 1) * (4 * q + 3)
    return Frac(poly_num, poly_den)


def jc2_2pow_d2q_mixed_2qp2_operator(q):
    mk = 2 * q + 2
    c_arr = jc2_2pow_base_series_c(mk)

    def inv_l_op(rhs):
        z_out = [FZERO] * (mk + 1)
        for k in range(1, mk + 1):
            conv = FZERO
            for i in range(1, k):
                conv = fadd(conv, fmul(c_arr[i], z_out[k - i]))
            num = fsub(rhs[k], fmul(Frac(2 * (1 - k), 1), conv))
            z_out[k] = fdiv(num, Frac(2 * k - 1, 1))
        return z_out

    def solve_v(deg_y):
        rhs = [FZERO] * (mk + 1)
        for k in range(deg_y, mk + 1):
            term = fmul(Frac(2 + k, 1), c_arr[k - deg_y])
            if k == deg_y:
                term = fadd(term, FONE)
            rhs[k] = term
        return inv_l_op(rhs)

    vu = solve_v(q)
    vv = solve_v(q + 1)
    rhs_uv = [FZERO] * (mk + 1)
    for k in range(2 * q, mk + 1):
        val = FZERO
        if k == 2 * q + 1:
            val = fadd(val, Frac(2 * (2 + k), 1))
        v_sum = vv[k - q]
        if k >= q + 1:
            v_sum = fadd(v_sum, vu[k - q - 1])
        val = fadd(val, fmul(Frac(4 * (2 + k), 1), v_sum))
        conv_vv = FZERO
        for i in range(1, k):
            conv_vv = fadd(conv_vv, fmul(vu[i], vv[k - i]))
        val = fsub(val, fmul(Frac(8 * (1 - k), 1), conv_vv))
        rhs_uv[k] = val
    h_uv = inv_l_op(rhs_uv)
    return h_uv[mk]


def jc2_2pow_d2q_deep_prices(q):
    e = v2_int(q)
    x_seed = fsub(Frac(1, 2), Frac(e, 1))
    z_seed = Frac(1, 2)
    return jc2_2pow_clock_prices(q, x_seed, z_seed)


def jc2_2pow_critical_defect_dq(q, x_q):
    return fmul(Frac(2 * (q + 1) * (1 - 2 * q), 3), fmul(x_q, x_q))


def jc2_2pow_low_block_eq7_diff(q, b_poly, y_poly):
    max_k = 2 * q
    t_poly = [FZERO] * (max_k + 1)
    for k in range(len(b_poly)):
        if k <= max_k:
            t_poly[k] = fadd(t_poly[k], b_poly[k])
    for k in range(len(y_poly)):
        if k <= max_k:
            t_poly[k] = fadd(t_poly[k], y_poly[k])

    def solve_jc2_series(t_in):
        p_out = [FZERO] * (max_k + 1)
        p_out[0] = Frac(-1, 1)
        for k in range(1, max_k + 1):
            s2 = Frac(3, 1) if k == 1 else FZERO
            s2 = fsub(s2, fmul(Frac(3, 1), t_in[k]))
            for i in range(1, k):
                s2 = fadd(s2, fmul(Frac(k - 1, 1), fmul(p_out[i], p_out[k - i])))
                s2 = fadd(s2, fmul(Frac(6, 1), fmul(t_in[i], p_out[k - i])))
                s2 = fsub(s2, fmul(Frac(3, 1), fmul(t_in[i], t_in[k - i])))
            p_out[k] = fdiv(s2, Frac(2 * k - 1, 1))
        return p_out

    b_pad = [b_poly[k] if k < len(b_poly) else FZERO for k in range(max_k + 1)]
    c_ser = solve_jc2_series(b_pad)
    p_ser = solve_jc2_series(t_poly)
    w_ser = [fsub(b_pad[k], c_ser[k]) for k in range(max_k + 1)]
    u_ser = [fsub(t_poly[k], p_ser[k]) for k in range(max_k + 1)]
    x_ser = [fsub(p_ser[k], c_ser[k]) for k in range(max_k + 1)]
    z_ser = [fsub(u_ser[k], w_ser[k]) for k in range(max_k + 1)]
    gc_ser = [FZERO] * (max_k + 1)
    gc_ser[0] = fadd(FONE, c_ser[0])
    for k in range(1, max_k + 1):
        gc_ser[k] = fmul(Frac(1 + k, 1), c_ser[k])

    def poly_mul_trunc(a_p, b_p):
        res = [FZERO] * (max_k + 1)
        for i in range(max_k + 1):
            if a_p[i].num == 0:
                continue
            for j in range(max_k + 1 - i):
                if b_p[j].num != 0:
                    res[i + j] = fadd(res[i + j], fmul(a_p[i], b_p[j]))
        return res

    two_w_m1 = [fmul(Frac(2, 1), w_ser[k]) for k in range(max_k + 1)]
    two_w_m1[0] = fsub(two_w_m1[0], FONE)
    lhs = [fmul(Frac(3, 1), v) for v in poly_mul_trunc(two_w_m1, z_ser)]
    op_x = [fmul(Frac(1 + k, 1), x_ser[k]) for k in range(max_k + 1)]
    c_op_x = poly_mul_trunc(c_ser, op_x)
    gc_x = poly_mul_trunc(gc_ser, x_ser)
    x_op_x = poly_mul_trunc(x_ser, op_x)
    z_sq = poly_mul_trunc(z_ser, z_ser)
    rhs_lin = [fmul(Frac(2, 1), fadd(c_op_x[k], gc_x[k])) for k in range(max_k + 1)]
    rhs_full = [
        fsub(fadd(rhs_lin[k], fmul(Frac(2, 1), x_op_x[k])), fmul(Frac(3, 1), z_sq[k]))
        for k in range(max_k + 1)
    ]
    for k in range(max_k + 1):
        require(lhs[k] == rhs_full[k], "Low-block eq (7) failed at degree " + str(k))
    defect_2q = fsub(lhs[max_k], rhs_lin[max_k])
    return defect_2q, x_ser[q]


def jc2_2pow_extinction_recurrence(u_val, d_low, max_n):
    h_arr = [FZERO] * (max_n + 1)
    h_arr[0] = FZERO
    h_arr[1] = fsub(fmul(Frac(3, 1), u_val), Frac(3, 2))
    d2 = d_low[2] if len(d_low) > 2 else FZERO
    h_arr[2] = fsub(fsub(fmul(Frac(3, 1), fmul(u_val, u_val)), FONE), d2)
    c_dm1 = fsub(fmul(Frac(18, 1), u_val), Frac(12, 1))
    for n in range(3, max_n + 1):
        dn_m1 = d_low[n - 1] if (n - 1) < len(d_low) else FZERO
        dn = d_low[n] if n < len(d_low) else FZERO
        c_hm1 = fsub(
            fmul(Frac(6 * (n - 1), 1), u_val),
            Frac(3 * (n - 2), 1),
        )
        rhs = fadd(fmul(c_hm1, h_arr[n - 1]), fmul(c_dm1, dn_m1))
        rhs = fsub(rhs, fmul(Frac(3, 1), dn))
        sum_dh = FZERO
        sum_dd = FZERO
        sum_hh = FZERO
        for i in range(2, n - 1):
            di = d_low[i] if i < len(d_low) else FZERO
            d_ni = d_low[n - i] if (n - i) < len(d_low) else FZERO
            if di.num != 0:
                sum_dh = fadd(sum_dh, fmul(di, h_arr[n - i]))
                if d_ni.num != 0:
                    sum_dd = fadd(sum_dd, fmul(di, d_ni))
            sum_hh = fadd(sum_hh, fmul(h_arr[i], h_arr[n - i]))
        rhs = fadd(rhs, fmul(Frac(6, 1), sum_dh))
        rhs = fsub(rhs, fmul(Frac(3, 1), sum_dd))
        rhs = fadd(rhs, fmul(Frac(n - 1, 1), sum_hh))
        h_arr[n] = fdiv(rhs, Frac(2 * n - 1, 1))
    return h_arr


def jc2_2pow_extinction_tiers(a1_frac, l_deg, num_tiers):
    l1 = l_deg if l_deg >= 3 else 3
    tiers = [(a1_frac, l1)]
    a_cur = a1_frac
    l_cur = l1
    for _ in range(1, num_tiers):
        cand1 = fadd(a_cur, FONE)
        cand2 = fmul(Frac(2, 1), a_cur)
        a_next = cand1 if cand1 <= cand2 else cand2
        l_next = 2 * l_cur + 1
        tiers.append((a_next, l_next))
        a_cur = a_next
        l_cur = l_next
    return tiers


def jc2_2pow_build_gen_mod_p(q, p, g_root):
    d = 2 * q - 1
    inv = [0] * p
    for x in range(1, p):
        inv[x] = pow(x, p - 2, p)
    c_arr = [0] * (d + 1)
    c_arr[0] = p - 1
    for k in range(1, d + 1):
        s = 3 if k == 1 else 0
        acc = 0
        for i in range(1, k):
            acc += c_arr[i] * c_arr[k - i]
        c_arr[k] = ((s + (k - 1) * acc) % p) * inv[(2 * k - 1) % p] % p
    a_mat = [[0] * (d + 1) for _ in range(d + 1)]
    for j in range(q, d + 1):
        for k in range(j, d + 1):
            s = (p - 3) if k == j else (6 * c_arr[k - j]) % p
            acc = 0
            for i in range(j, k):
                acc += a_mat[i][j] * c_arr[k - i]
            a_mat[k][j] = ((s + 2 * (k - 1) * acc) % p) * inv[(2 * k - 1) % p] % p
    n_vars = d - q
    top1 = ((1 - 2 * d) * g_root * g_root - 6 * g_root + 3) % p
    require(top1 == 0, "g_root is not a root of top degree-2d equation")
    piv2 = ((2 - 2 * d) * g_root - 3) % p
    require(piv2 != 0, "Second top equation pivot is zero")
    c_ydm1 = (piv2 * a_mat[d - 1][d - 1] + 3 - 3 * g_root) % p
    require(c_ydm1 != 0, "Y_{d-1} elimination pivot is zero")
    inv_c1 = inv[c_ydm1]
    ydm1 = [0] * n_vars
    ydm1[0] = ((p - piv2) * c_arr[d - 1] % p) * inv_c1 % p
    for idx in range(1, n_vars):
        ydm1[idx] = ((p - piv2) * a_mat[d - 1][q + idx - 1] % p) * inv_c1 % p
    c_yd = (a_mat[d][d] - g_root) % p
    require(c_yd != 0, "Y_d elimination pivot is zero")
    inv_c2 = inv[c_yd]
    yd = [0] * n_vars
    yd[0] = (p - (c_arr[d] + a_mat[d][d - 1] * ydm1[0]) % p) * inv_c2 % p
    for idx in range(1, n_vars):
        j_col = q + idx - 1
        yd[idx] = (p - (a_mat[d][j_col] + a_mat[d][d - 1] * ydm1[idx]) % p) * inv_c2 % p
    t_vec = [[0] * n_vars for _ in range(d + 1)]
    for idx in range(1, n_vars):
        t_vec[q + idx - 1][idx] = 1
    t_vec[d - 1] = ydm1
    t_vec[d] = yd
    p_vec = [[0] * n_vars for _ in range(d + 1)]
    for k in range(d + 1):
        p_vec[k][0] = c_arr[k]
        hi_j = k if k < d else d
        for j in range(q, hi_j + 1):
            aj = a_mat[k][j]
            if aj != 0:
                tv = t_vec[j]
                for v_i in range(n_vars):
                    p_vec[k][v_i] = (p_vec[k][v_i] + aj * tv[v_i]) % p
    mons2 = [(a, b) for b in range(n_vars) for a in range(b + 1)]
    m2_idx = {m: idx for idx, m in enumerate(mons2)}
    m2_len = len(mons2)
    rows = []
    for k in range(2 * q, 2 * d + 1):
        row = [0] * m2_len
        c_pp = (1 - k) % p
        i_lo = (k - d) if (k - d) > 0 else 0
        i_hi = d if d < k else k
        for i in range(i_lo, i_hi + 1):
            pi = p_vec[i]
            pk = p_vec[k - i]
            ti = t_vec[i]
            tk = t_vec[k - i]
            for u_i in range(n_vars):
                pu = pi[u_i]
                tu = ti[u_i]
                if pu == 0 and tu == 0:
                    continue
                for v_i in range(n_vars):
                    val = (c_pp * pu * pk[v_i] - 6 * tu * pk[v_i] + 3 * tu * tk[v_i]) % p
                    if val != 0:
                        key = (u_i, v_i) if u_i <= v_i else (v_i, u_i)
                        mi = m2_idx[key]
                        row[mi] = (row[mi] + val) % p
        if k >= 2 * d - 1:
            for entry in row:
                require(entry == 0, "Eliminated top two rows did not vanish identically")
        else:
            rows.append(row)
    return n_vars, mons2, rows, inv, piv2, c_ydm1, c_yd


def jc2_2pow_macaulay_inc_zero_pack(q, p, g_root, max_deg):
    n_vars, mons2, rows2, inv, piv2, _, _ = jc2_2pow_build_gen_mod_p(q, p, g_root)
    m2_len = len(mons2)
    piv_row = {}
    for r_in in rows2:
        v = r_in[:]
        for col in sorted(piv_row.keys()):
            vc = v[col] % p
            v[col] = vc
            if vc != 0:
                prow = piv_row[col]
                for j in range(col, m2_len):
                    v[j] -= vc * prow[j]
        pcol = -1
        for j in range(m2_len):
            v[j] %= p
            if pcol == -1 and v[j] != 0:
                pcol = j
        if pcol != -1:
            iv = inv[v[pcol]]
            for j in range(pcol, m2_len):
                v[j] = (v[j] * iv) % p
            for ocol in list(piv_row.keys()):
                orow = piv_row[ocol]
                oc = orow[pcol]
                if oc != 0:
                    for j in range(pcol, m2_len):
                        orow[j] = (orow[j] - oc * v[j]) % p
            piv_row[pcol] = v
    std_cols = [j for j in range(m2_len) if j not in piv_row]
    std_pos = {j: idx for idx, j in enumerate(std_cols)}
    s_len = len(std_cols)
    rep = [None] * m2_len
    for j in range(m2_len):
        if j in std_pos:
            rep[j] = ((std_pos[j], 1),)
        else:
            pr = piv_row[j]
            rep[j] = tuple((std_pos[c], (p - pr[c]) % p) for c in std_cols if pr[c] != 0)
    stats = [(2, m2_len, m2_len, s_len)]
    cur_mons = mons2
    for deg in range(3, max_deg + 1):
        next_mons = [m + (b,) for b in range(n_vars) for m in cur_mons if m[-1] <= b]
        m_deg = len(next_mons)
        prev_idx = {m: idx for idx, m in enumerate(cur_mons)}
        next_idx = {m: idx for idx, m in enumerate(next_mons)}
        mult_std = [[0] * n_vars for _ in range(s_len)]
        for si, col in enumerate(std_cols):
            sm = cur_mons[col]
            for v_var in range(n_vars):
                lst = list(sm)
                pos = 0
                while pos < deg - 1 and lst[pos] <= v_var:
                    pos += 1
                lst.insert(pos, v_var)
                mult_std[si][v_var] = next_idx[tuple(lst)]
        is_prev_std = [False] * len(cur_mons)
        for c in std_cols:
            is_prev_std[c] = True
        cand_cols = []
        cand_pos = [-1] * m_deg
        for idx, m in enumerate(next_mons):
            ok = True
            last_v = -1
            for pos in range(deg):
                v_var = m[pos]
                if v_var == last_v:
                    continue
                last_v = v_var
                if not is_prev_std[prev_idx[m[:pos] + m[pos + 1:]]]:
                    ok = False
                    break
            if ok:
                cand_pos[idx] = len(cand_cols)
                cand_cols.append(idx)
        c_len = len(cand_cols)
        temp_rep = [None] * m_deg
        for ci, col_idx in enumerate(cand_cols):
            temp_rep[col_idx] = ((ci, 1),)
        rel_piv = {}
        full_rank = False
        for idx in range(m_deg - 1, -1, -1):
            if cand_pos[idx] != -1:
                continue
            m = next_mons[idx]
            first_vec = None
            last_v = -1
            for pos in range(deg):
                v_var = m[pos]
                if v_var == last_v:
                    continue
                last_v = v_var
                pm_i = prev_idx[m[:pos] + m[pos + 1:]]
                if is_prev_std[pm_i]:
                    continue
                acc = [0] * c_len
                for si, coeff in rep[pm_i]:
                    t_rep = temp_rep[mult_std[si][v_var]]
                    require(t_rep is not None, "Monomial order invariant violated in parent lift")
                    for ci, tc in t_rep:
                        acc[ci] += coeff * tc
                for ci in range(c_len):
                    acc[ci] %= p
                if first_vec is None:
                    first_vec = acc
                    temp_rep[idx] = tuple((ci, val) for ci, val in enumerate(acc) if val != 0)
                elif not full_rank and c_len > 0:
                    row = [(acc[ci] - first_vec[ci]) % p for ci in range(c_len)]
                    pcol = -1
                    for j in range(c_len):
                        rj = row[j] % p
                        row[j] = rj
                        if rj != 0:
                            pr = rel_piv.get(j)
                            if pr is not None:
                                for k in range(j, c_len):
                                    row[k] -= rj * pr[k]
                            else:
                                pcol = j
                                for k in range(j, c_len):
                                    row[k] %= p
                                break
                    if pcol != -1:
                        iv = inv[row[pcol]]
                        for k in range(pcol, c_len):
                            row[k] = (row[k] * iv) % p
                        rel_piv[pcol] = row
                        if len(rel_piv) == c_len:
                            full_rank = True
        stats.append((deg, m_deg, c_len, c_len - len(rel_piv)))
        if deg < max_deg:
            for pcol in sorted(rel_piv.keys(), reverse=True):
                pr = rel_piv[pcol]
                for ocol in list(rel_piv.keys()):
                    if ocol < pcol and rel_piv[ocol][pcol] != 0:
                        oc = rel_piv[ocol][pcol]
                        orow = rel_piv[ocol]
                        for k in range(pcol, c_len):
                            orow[k] = (orow[k] - oc * pr[k]) % p
            new_std = [ci for ci in range(c_len) if ci not in rel_piv]
            new_pos = {ci: nsi for nsi, ci in enumerate(new_std)}
            cand_to_new = [None] * c_len
            for ci in range(c_len):
                if ci in new_pos:
                    cand_to_new[ci] = ((new_pos[ci], 1),)
                else:
                    pr = rel_piv[ci]
                    cand_to_new[ci] = tuple(
                        (new_pos[k], (p - pr[k]) % p) for k in new_std if pr[k] != 0
                    )
            new_rep = [None] * m_deg
            ns_len = len(new_std)
            for idx in range(m_deg):
                acc = [0] * ns_len
                for ci, tc in temp_rep[idx]:
                    for nsi, nc in cand_to_new[ci]:
                        acc[nsi] += tc * nc
                new_rep[idx] = tuple((nsi, val % p) for nsi, val in enumerate(acc) if (val % p) != 0)
            rep = new_rep
            std_cols = [cand_cols[ci] for ci in new_std]
            s_len = len(std_cols)
            cur_mons = next_mons
    return stats, piv2


def jc2_2pow_macaulay_uncompressed_deg3_dim(q, p, g_root):
    n_vars, mons2, rows2, inv, _, _, _ = jc2_2pow_build_gen_mod_p(q, p, g_root)
    mons3 = [m + (b,) for b in range(n_vars) for m in mons2 if m[-1] <= b]
    m3_idx = {m: idx for idx, m in enumerate(mons3)}
    m3_len = len(mons3)
    mult_2_to_3 = [[0] * n_vars for _ in range(len(mons2))]
    for mi, sm in enumerate(mons2):
        for v_var in range(n_vars):
            lst = [sm[0], sm[1], v_var]
            lst.sort()
            mult_2_to_3[mi][v_var] = m3_idx[(lst[0], lst[1], lst[2])]
    piv_row = {}
    for r2 in rows2:
        nz2 = [(mi, val) for mi, val in enumerate(r2) if val != 0]
        for v_var in range(n_vars):
            row = [0] * m3_len
            for mi, val in nz2:
                ti = mult_2_to_3[mi][v_var]
                row[ti] = (row[ti] + val) % p
            pcol = -1
            for j in range(m3_len):
                rj = row[j] % p
                row[j] = rj
                if rj != 0:
                    pr = piv_row.get(j)
                    if pr is not None:
                        for k in range(j, m3_len):
                            row[k] -= rj * pr[k]
                    else:
                        pcol = j
                        for k in range(j, m3_len):
                            row[k] %= p
                        break
            if pcol != -1:
                iv = inv[row[pcol]]
                for k in range(pcol, m3_len):
                    row[k] = (row[k] * iv) % p
                piv_row[pcol] = row
    return m3_len - len(piv_row)


# === END CORE PRODUCTION ===


# ==============================================================================
# 4. Clean-Room Mathematical Audit Suites (Targets A and B)
# ==============================================================================

EXPECTED_W6_L1 = (
    1, 2, 3, 2731, 4291, 4621, 6931, 6932, 6933, 7021, 7351,
    9661, 9751, 11221, 13951, 16591, 16681, 20881, 23101, 23102, 23611, 25831,
)

EXPECTED_W5_L1 = (
    1, 2, 3, 4, 92, 211, 862, 2213, 2731, 2732, 2822, 4291, 4292, 4501,
    4621, 4622, 6931, 6932, 6933, 6934, 7021, 7022, 7351, 7352, 9451, 9661, 9662, 9751,
    9752, 11221, 11222, 11453, 11663, 13951, 13952, 16381, 16591, 16592, 16681, 16682, 18593, 20671,
    20881, 20882, 21001, 22881, 23101, 23102, 23103, 23311, 23611, 23612, 23962, 25313, 25831, 25832,
    27392, 27501, 27601, 27833, 29513,
)

CORE_CAT_ROWS = (
    # (i, j, D, s, (poly_slots...)) with coeffs ascending from constant to high degree
    (11, 11, 36, 36, ((1, 0, 0, 0, 216), (1, 0, 0, 0, -216, 0, 0, 0, 46656))),
    (11, 11, 288, 288, ((1, 0, -18, 0, 108), (1, 0, 0, 0, 108), (1, 0, 18, 0, 108))),
    (3, 11, 72, 72, ((1, 0, -9, 0, 27), (1, 0, 0, 0, 27), (1, 0, 9, 0, 27))),
    (9, 5, 72, 72, ((1, 0, -6, 0, 12), (1, 0, 0, 0, 12), (1, 0, 6, 0, 12))),
    (6, 8, -4, 4, ((-1, 0, 0, 18), (1, 0, 0, 18), (1, 0, 0, 0, 0, 0, 324))),
    (1, 1, 384, 6, ((2, -2, 1), (2, 2, 1), (4, -4, 2, -2, 1), (4, 4, 2, 2, 1))),
)


def audit_target_a_endpoints():
    lows6 = e889_56st_scan_all_k_low(6, 5000, PRIMES_2K)
    lows5 = e889_56st_scan_all_k_low(5, 5000, PRIMES_2K)
    require(len(lows6) == 52 and lows6[-1] == 213, "w=6 k=0 all-low endpoint != 213")
    require(len(lows5) == 64 and lows5[-1] == 4372, "w=5 k=0 all-low endpoint != 4372")
    require(e889_56st_window_all_k_min_k(213, 6, PRIMES_2K) == -1, "213 is not globally all-low for w=6")
    require(e889_56st_window_all_k_min_k(4372, 5, PRIMES_2K) == -1, "4372 is not globally all-low for w=5")
    for n_chk in range(214, 245):
        kv = e889_56st_window_all_k_min_k(n_chk, 6, PRIMES_2K)
        require(0 <= kv <= 384, "w=6 failed above 213")
    for n_chk in range(4373, 4405):
        kv = e889_56st_window_all_k_min_k(n_chk, 5, PRIMES_2K)
        require(0 <= kv <= 385, "w=5 failed above 4372")
    return len(lows6), lows6[-1], len(lows5), lows5[-1]


def audit_target_a_layers_and_sunit():
    a_su = 1446484375
    b_su = 4867359029
    c_su = 6313843404
    require(a_su + b_su == c_su, "S-unit endpoint sum mismatch")
    require(igcd(a_su, b_su) == 1, "S-unit endpoint not coprime")
    require(
        is_smooth_upto(a_su, 23) and is_smooth_upto(b_su, 23) and is_smooth_upto(c_su, 23),
        "S-unit endpoint not 23-smooth",
    )
    raw6, surv6, maxd6 = e889_56st_layer1_sieve(6)
    raw5, surv5, maxd5 = e889_56st_layer1_sieve(5)
    require(raw6 == 46 and tuple(surv6) == EXPECTED_W6_L1, "w=6 Layer 1 classes mismatch")
    require(raw5 == 163 and tuple(surv5) == EXPECTED_W5_L1, "w=5 Layer 1 classes mismatch")
    require(maxd6 == 8 and maxd5 == 10 and maxd5 <= 52, "Layer 1 max |d| mismatch")
    for p in (5, 7, 11, 13, 17, 19, 23):
        require(pow(2, 7920, p) == 1 and pow(3, 7920, p) == 1, "7920 not universal period on M/6")
    l2 = 37182145
    sub_l2 = set([1])
    q_bfs = [1]
    qh = 0
    while qh < len(q_bfs):
        cur = q_bfs[qh]
        qh += 1
        for mul_p in (2, 3):
            nxt = (cur * mul_p) % l2
            if nxt not in sub_l2:
                sub_l2.add(nxt)
                q_bfs.append(nxt)
    require(len(sub_l2) == 95040, "Subgroup <2,3> mod 37182145 order != 95040")
    require((7920 * 7920) // len(sub_l2) == 660, "Pairs per compatible lift != 660")
    require(e889_56st_layer2_class_entry_cells(6, 20881, sub_l2) == 0, "Class 20881 entry != 0")
    require(e889_56st_layer2_class_entry_cells(6, 4621, sub_l2) == 7260, "Class 4621 entry != 7260")
    require(e889_56st_layer2_class_entry_cells(6, 7351, sub_l2) == 3300, "Class 7351 entry != 3300")
    return surv6, surv5


def audit_target_a_finite_patch(surv6, surv5):
    tot_m, h6_lo, h6_hi, h5 = e889_56st_finite_patch_sweep(set(surv6), set(surv5))
    require(tot_m == 12370, "Total m<=10^60+5 count != 12370")
    require(h6_lo == {0: 2490, 1: 6, 2: 2, 3: 1}, "w=6 <=52C patch histogram mismatch")
    require(h6_hi == {0: 363, 1: 1}, "w=6 >52C patch histogram mismatch")
    require(h5 == {0: 3367, 1: 6, 2: 2, 3: 1}, "w=5 patch histogram mismatch")
    return tot_m


def audit_target_a_tail_and_final_layer():
    expected_b = 667306318405848342869481699226833440587137024
    max_b = 0
    for row in CORE_CAT_ROWS:
        rb = e889_56st_verify_cat_row(row)
        if rb > max_b:
            max_b = rb
    require(max_b == expected_b and max_b < (10 ** 60), "Binomial S-unit bound mismatch")

    ctx_7920 = A363PeriodCtx(7920)
    ctx_237k = A363PeriodCtx(237600)
    ctx_475k = A363PeriodCtx(475200)

    w6_parents = ((9563, 135947), (68963, 17147), (68963, 135947), (128363, 17147))
    w6_closed = 0
    for pa, pb in w6_parents:
        tag_p, _, _ = e889_56st_certify_tail_cell(ctx_237k, 6, 5, pa, pb, CORE_CAT_ROWS)
        require(tag_p == "OPEN", "w=6 parent unexpectedly closed at 237600")
        for ia in range(2):
            for ib in range(2):
                ca = pa + ia * 237600
                cb = pb + ib * 237600
                tag_c, d_c, k_c = e889_56st_certify_tail_cell(ctx_475k, 6, 5, ca, cb, CORE_CAT_ROWS)
                require(tag_c == "CAT" and d_c == 288 and k_c == 288, "w=6 final child mismatch")
                w6_closed += 1
    require(w6_closed == 16, "w=6 final children count != 16")

    w5_parents = []
    for pa, pb in w6_parents:
        w5_parents.append((4621, 5, pa, pb))
        w5_parents.append((4622, 4, pa, pb))
    for pa in (17159, 135959, 195359, 76559):
        for pb in (66251, 125651):
            w5_parents.append((21001, 5, pa, pb))
    cnt_288 = 0
    cnt_36 = 0
    for _, c_off, pa, pb in w5_parents:
        tag_p, _, _ = e889_56st_certify_tail_cell(ctx_237k, 5, c_off, pa, pb, CORE_CAT_ROWS)
        require(tag_p == "OPEN", "w=5 parent unexpectedly closed at 237600")
        for ia in range(2):
            for ib in range(2):
                ca = pa + ia * 237600
                cb = pb + ib * 237600
                tag_c, d_c, k_c = e889_56st_certify_tail_cell(ctx_475k, 5, c_off, ca, cb, CORE_CAT_ROWS)
                require(tag_c == "CAT" and k_c <= 385, "w=5 final child failed")
                if d_c == 288:
                    cnt_288 += 1
                elif d_c == 36:
                    cnt_36 += 1
    require(cnt_288 == 48 and cnt_36 == 16, "w=5 final 48/16 witness split mismatch")

    # Verify hand-worked cell w=5, n=21001 mod 30030, c=5, H=475200, (a,b)=(17159, 125651):
    u0 = (17159 - 11) // 12
    v0 = (125651 - 11) // 12
    z0_pe12 = [(pow(2, u0, p) * pow(3, v0, p)) % p for p in ctx_475k.pe12]
    z0_sm = {sp: (pow(2, u0, sp) * pow(3, v0, sp)) % sp for sp in PRIMES_400 if sp >= 5}
    sv1, kn1, al1 = e889_56st_slot_votes(ctx_475k, (1, 0, 0, 0, 216), 37, z0_pe12, z0_sm)
    sv2, kn2, al2 = e889_56st_slot_votes(ctx_475k, (1, 0, 0, 0, -216, 0, 0, 0, 46656), 37, z0_pe12, z0_sm)
    require(sv1 == 1 and kn1 == [] and al1 == [29], "Hand-worked slot F mismatch")
    require(sv2 == 2 and kn2 == [97] and al2 == [7], "Hand-worked slot G mismatch")
    idx_5 = ctx_475k.pe12.index(5)
    idx_3301 = ctx_475k.pe12.index(3301)
    require(poly_eval_mod((1, 0, 0, 0, 216), z0_pe12[idx_5], 5) == 2, "F mod 5 != 2")
    require(
        poly_eval_mod((1, 0, 0, 0, -216, 0, 0, 0, 46656), z0_pe12[idx_3301], 3301) == 2368,
        "G mod 3301 != 2368",
    )

    z_384_p12 = [(pow(2, 1, p) * pow(3, 5, p)) % p for p in ctx_7920.pe12]
    z_384_sm = {sp: (pow(2, 1, sp) * pow(3, 5, sp)) % sp for sp in PRIMES_400 if sp >= 5}
    for k_lim in (384, 385):
        tot_384 = 0
        for sl in CORE_CAT_ROWS[-1][4]:
            v_sl, _, _ = e889_56st_slot_votes(ctx_7920, sl, k_lim, z_384_p12, z_384_sm)
            tot_384 += v_sl
        require(tot_384 >= 3, "D=384 four-factor splitting failed at k=" + str(k_lim))

    z_one_p12 = [1 for _ in ctx_475k.pe12]
    z_one_sm = {sp: 1 for sp in PRIMES_400 if sp >= 5}
    sv_bin, kn_bin, _ = e889_56st_slot_votes(ctx_475k, (-1, 0, 0, 18), 1, z_one_p12, z_one_sm)
    require(sv_bin == 2 and 17 in kn_bin, "23-smooth binomial slot did not yield extra S-unit vote")
    return w6_closed, cnt_288, cnt_36


def audit_target_a_40pt_and_sec6():
    h12_ord, pmap = e889_56st_40pt_mod12_phases()
    require(h12_ord == 660, "|H_12| != 660")
    for r in (1, 9699691, 38798761, 58198141):
        require(pmap[r] == [(1, 1, 1), (7, 7, 7)], "A-class mod-12 phases mismatch")
    for r in (93933841, 103633531, 152131981):
        require(pmap[r] == [(5, 9, 5), (11, 3, 11)], "D-class mod-12 phases mismatch")

    counts_1200 = e889_56st_40pt_sweep(1200)
    require(
        counts_1200 == [5076, 5066, 5074, 5061, 5001, 5000, 5015] and sum(counts_1200) == 35293,
        "40-pt 10^1200 center counts mismatch",
    )

    exp_mat = (
        ((1, 1, 1), (1910, 200, 1856, 1871, 61440, 32)),
        ((7, 7, 7), (341718740, 35503249, 355032636, 355032669, 23236875000, 65)),
        ((5, 9, 5), (125971199990, 13087916883, 143967085899, 143967085941, 10581580800000, 73)),
        ((11, 3, 11), (42187499990, 4383116883, 48214285894, 48214285934, 3459375000000, 71)),
    )
    for (i0, j0, l0), expected_row in exp_mat:
        got_row = e889_56st_matveev_bounds(i0, j0, l0)
        require(got_row == expected_row, "Matveev table mismatch for phase " + str((i0, j0, l0)))

    n1, v1 = e889_56st_collision_free_n(5, 1, 1)
    require(n1 == 54001 and v1 == 4, "Sec 6 witness Y=5,X=30,t=1 mismatch")
    _, v2 = e889_56st_collision_free_n(5, 1, 2)
    require(v2 >= 4, "Sec 6 t=2 failed v(n;1) >= t+2")
    return sum(counts_1200)


def audit_target_b_sec1_and_sec2():
    c_arr = jc2_2pow_base_series_c(48)
    require(
        c_arr[0] == Frac(-1, 1) and c_arr[1] == Frac(3, 1) and c_arr[2] == Frac(3, 1)
        and c_arr[3] == Frac(36, 5) and c_arr[4] == Frac(783, 35),
        "Base series C_0..C_4 mismatch",
    )
    for k in range(49):
        require(v2_frac(c_arr[k]) >= 0, "C_k not 2-integral")
        is_pow2_or_0 = (k == 0) or ((k & (k - 1)) == 0)
        if is_pow2_or_0:
            require(v2_frac(c_arr[k]) == 0, "C_{2^m} not a 2-adic unit")
        else:
            require(v2_frac(c_arr[k]) >= 1, "Non-power-of-2 C_k not even")
    for q in range(4, 25, 2):
        require(jc2_2pow_shallow_half_sq_v2(q) == 2, "Shallow r=1/2 v2([C]_{<=d}^2) != 2")

    for e in (3, 4, 5):
        q = 1 << e
        for k in range(2, q + 1):
            _, d_big = jc2_2pow_even_mixed_ratio(q, k, 1)
            require(v2_int(d_big) == v2_int(k - 1), "v2(D) != v2(k-1)")
            require(jc2_2pow_clock_binomial_sum_v2(q, k) >= 1, "Even-even binomial clock sum != 0 mod 2")

    exp_poles = (
        (8, Frac(37, 1), Frac(25, 4), Frac(55, 4), True),
        (12, Frac(43, 1), Frac(79, 4), Frac(79, 4), True),
        (16, Frac(97, 1), Frac(37, 2), Frac(34, 1), True),
        (20, Frac(43, 1), Frac(42, 1), Frac(42, 1), True),
        (24, Frac(99, 1), Frac(50, 1), Frac(50, 1), True),
        (28, Frac(43, 1), Frac(58, 1), Frac(58, 1), False),
        (32, Frac(237, 1), Frac(203, 4), Frac(98, 1), True),
        (48, Frac(227, 1), Frac(146, 1), Frac(146, 1), True),
        (64, Frac(553, 1), Frac(131, 1), Frac(258, 1), True),
        (96, Frac(515, 1), Frac(386, 1), Frac(386, 1), True),
    )
    for q, exp_l, exp_unew, exp_uold, must_collide in exp_poles:
        l_v, _, _, u_new, u_old = jc2_2pow_pole_collision_bounds(q)
        require(l_v == exp_l and u_new == exp_unew and u_old == exp_uold, "Pole table mismatch at q=" + str(q))
        require((l_v > u_new) == must_collide, "Pole collision verdict mismatch at q=" + str(q))
    for e in range(3, 12):
        q = 1 << e
        l_v, _, _, u_new, u_old = jc2_2pow_pole_collision_bounds(q)
        analytic_cap = fadd(Frac(q * (e - 1), 1), Frac(3, 2))
        require(u_new <= u_old and u_old <= analytic_cap and l_v > analytic_cap, "Power-of-2 general bound gap")
    return len(exp_poles)


def audit_target_b_sec3_and_sec4():
    for q in range(4, 34, 2):
        require(jc2_2pow_d2q_top_v2_g_minus_1_sq(q) == 1, "d=2q top v2((g-1)^2) != 1")
    for q in (4, 6, 8, 10, 12, 16):
        f_closed = jc2_2pow_d2q_mixed_2qp2_formula(q)
        f_oper = jc2_2pow_d2q_mixed_2qp2_operator(q)
        require(f_closed == f_oper and v2_frac(f_closed) == 2, "2q+2 mixed coefficient mismatch")
    for e in (3, 4, 5):
        q = 1 << e
        prices = jc2_2pow_d2q_deep_prices(q)
        require(prices[5] == fsub(Frac(1, 2), Frac(2 * e, 1)), "Deep price h=5 mismatch")
        require(prices[6] == fsub(Frac(1, 2), Frac(3 * e, 1)), "Deep price h=6 mismatch")
        require(prices[7] == fsub(FONE, Frac(3 * e, 1)), "Deep price h=7 mismatch")
        if q > 8:
            require(prices[8] == fsub(Frac(-1, 1), Frac(4 * e, 1)), "Deep price h=8 mismatch")
        require(fsub(prices[q - 1], prices[q - 2]) == Frac(1, 2), "Deep f_{q-1} - f_{q-2} != 1/2")
        for h in range(q - 1):
            require(fadd(prices[h], FONE) > prices[q - 1], "Off-diagonal overwrote deep f_{q-1} unit diagonal")

    for q in (4, 6, 8):
        b_test = [FZERO, Frac(1, 1), Frac(2, 1), Frac(-3, 1)]
        y_test = [FZERO] * (2 * q + 1)
        y_test[q] = Frac(5, 1)
        y_test[q + 1] = Frac(-2, 1)
        defect_2q, x_q = jc2_2pow_low_block_eq7_diff(q, b_test, y_test)
        require(defect_2q == jc2_2pow_critical_defect_dq(q, x_q), "Critical t^{2q} defect D_q mismatch")

    # Extinction-ball recurrence verification against upstream JC2 equation (1-Theta)P_B^2 + P_B - 3t = 0:
    u_val = Frac(3, 1)  # u - 1 = 2 => v2(u - 1) = 1
    d_low = [FZERO, Frac(1, 2), Frac(2, 1), Frac(3, 1), Frac(4, 1)]  # l = 4, v2(D_2)=1, v2(D_4)=2 => a_1 = 1
    max_n = 36
    h_rec = jc2_2pow_extinction_recurrence(u_val, d_low, max_n)
    # Cross-check directly against P_B(u x) + 1 solved from JC2 in variable x (t = u x, B(u x) = x/2 + sum_{i>=2} D_i x^i):
    t_x = [d_low[i] if i < len(d_low) else FZERO for i in range(max_n + 1)]
    pb_x = [FZERO] * (max_n + 1)
    pb_x[0] = Frac(-1, 1)
    for k in range(1, max_n + 1):
        s = fmul(Frac(3, 1), u_val) if k == 1 else FZERO
        s = fsub(s, fmul(Frac(3, 1), t_x[k]))
        for i in range(1, k):
            s = fadd(s, fmul(Frac(k - 1, 1), fmul(pb_x[i], pb_x[k - i])))
            s = fadd(s, fmul(Frac(6, 1), fmul(t_x[i], pb_x[k - i])))
            s = fsub(s, fmul(Frac(3, 1), fmul(t_x[i], t_x[k - i])))
        pb_x[k] = fdiv(s, Frac(2 * k - 1, 1))
        require(pb_x[k] == h_rec[k], "Extinction recurrence diverged from upstream JC2 equation")
    tiers = jc2_2pow_extinction_tiers(FONE, 4, 4)
    require(
        tiers == [(FONE, 4), (Frac(2, 1), 9), (Frac(3, 1), 19), (Frac(4, 1), 39)],
        "Extinction (a_j, L_j) tiers mismatch",
    )
    for a_j, l_j in tiers:
        for n_idx in range(l_j + 1, max_n + 1):
            require(Frac(v2_frac(h_rec[n_idx]), 1) >= a_j, "Extinction valuation bound violated")
    return max_n


def audit_target_b_sec5_macaulay():
    # 1. Characteristic-zero Q(sqrt(6)) verification & 73-integrality audit for q=18, d=35:
    # Top eq: (1 - 70) g^2 - 6 g + 3 = -3 (23 g^2 + 2 g - 1) = 0 => g = (-1 +- 2 sqrt(6)) / 23.
    # Mod 73: 15^2 = 225 = 3*73 + 6 == 6 mod 73, 58^2 == 6 mod 73.
    require((15 * 15) % 73 == 6 and (58 * 58) % 73 == 6, "6 does not split mod 73")
    inv23_73 = pow(23, 71, 73)
    g_plus = ((-1 + 2 * 15) * inv23_73) % 73
    g_minus = ((-1 + 2 * 58) * inv23_73) % 73
    require(sorted([g_plus, g_minus]) == [5, 33], "Q(sqrt(6)) roots mod 73 != {5, 33}")
    c35 = jc2_2pow_base_series_c(35)
    for ck in c35:
        require(ck.den % 73 != 0, "73 divides denominator of C_k")

    # 2. Anchors q=6 (deg 2..3 -> 0) and q=10 (deg 2..4 -> 0, exercising deg<max_deg back-substitution):
    for g_6 in (5, 21):
        st6, _ = jc2_2pow_macaulay_inc_zero_pack(6, 23, g_6, 3)
        uc6 = jc2_2pow_macaulay_uncompressed_deg3_dim(6, 23, g_6)
        require(st6 == [(2, 15, 15, 6), (3, 35, 7, 0)] and uc6 == 0, "q=6 Macaulay anchor mismatch")
    for g_10 in (17, 50):
        st10, _ = jc2_2pow_macaulay_inc_zero_pack(10, 71, g_10, 4)
        uc10 = jc2_2pow_macaulay_uncompressed_deg3_dim(10, 71, g_10)
        require(
            st10 == [(2, 45, 45, 28), (3, 165, 62, 12), (4, 495, 12, 0)] and uc10 == 12,
            "q=10 deg 2..4 Macaulay anchor mismatch",
        )

    # 3. Target q=18, d=35, p=73 on BOTH branches g=5 and g=33 (zero slot-packing + uncompressed deg-3 match):
    st18_5, piv2_5 = jc2_2pow_macaulay_inc_zero_pack(18, 73, 5, 3)
    st18_33, piv2_33 = jc2_2pow_macaulay_inc_zero_pack(18, 73, 33, 3)
    require(piv2_5 == 22 and piv2_33 == 16, "q=18 second pivots != (22, 16)")
    require(
        st18_5 == [(2, 153, 153, 120), (3, 969, 555, 408)]
        and st18_33 == [(2, 153, 153, 120), (3, 969, 555, 408)],
        "q=18 deg 2..3 zero-packing Macaulay dimensions mismatch",
    )
    uc18_5 = jc2_2pow_macaulay_uncompressed_deg3_dim(18, 73, 5)
    uc18_33 = jc2_2pow_macaulay_uncompressed_deg3_dim(18, 73, 33)
    require(uc18_5 == 408 and uc18_33 == 408, "q=18 uncompressed deg-3 Macaulay cross-check mismatch")

    # 4. Boundary exploration check q=22, d=43, p=97, g=18:
    st22, _ = jc2_2pow_macaulay_inc_zero_pack(22, 97, 18, 2)
    require(st22 == [(2, 231, 231, 190)], "q=22 boundary deg-2 check mismatch")
    return st18_5[-1][-1], st18_33[-1][-1]


# ==============================================================================
# 5. Unified small-prime loop patch check for odd-prime lift & 32 Production Mutations
# ==============================================================================

MUTATIONS = (
    # --- Target A (16 mutations, 100% in core production functions) ---
    (
        "MUT01_vote_strict_gt_k",
        "distinct_votes_above_k",
        "            if p > k:\n                cnt += 1",
        "            if p >= k:\n                cnt += 1",
        "A_ENDPOINTS",
    ),
    (
        "MUT02_window_right_edge",
        "e889_56st_window_all_k_min_k",
        "    hi = b_start + w - 1\n    k = 0\n    while (k + 1) * (k + 1) * (k + 1) <= hi + k:\n        for j in range(w):",
        "    hi = b_start + w\n    k = 0\n    while (k + 1) * (k + 1) * (k + 1) <= hi + k:\n        for j in range(w + 1):",
        "A_ENDPOINTS",
    ),
    (
        "MUT03_layer1_smooth_13_bound",
        "e889_56st_layer1_sieve",
        "            if votes == 2 and d != 0 and is_smooth_upto(d, 13):\n                ad = d if d >= 0 else -d",
        "            if votes == 2 and d != 0 and is_smooth_upto(d, 3):\n                ad = d if d >= 0 else -d",
        "A_LAYERS",
    ),
    (
        "MUT04_layer1_center_alignment",
        "e889_56st_layer1_sieve",
        "    for r in range(m1):\n        c = (6 - (r % 6)) % 6",
        "    for r in range(m1):\n        c = r % 6",
        "A_LAYERS",
    ),
    (
        "MUT05_layer2_offset_horizon",
        "e889_56st_layer2_class_entry_cells",
        "        elim = False\n        for d in range(-c, u + 23):",
        "        elim = False\n        for d in range(-c, u + 13):",
        "A_LAYERS",
    ),
    (
        "MUT06_patch_prime2_eligibility",
        "e889_56st_min_k_patch_window",
        "            if (d % 2 == 0) and 2 > k:\n                votes += 1",
        "            if (d % 2 == 0) and 2 >= k:\n                votes += 1",
        "A_PATCH_FAST",
    ),
    (
        "MUT07_patch_c5_external_center",
        "e889_56st_finite_patch_sweep",
        "            for c in range(6):\n                n_val = m_val - c",
        "            for c in range(5):\n                n_val = m_val - c",
        "A_PATCH_FULL",
    ),
    (
        "MUT08_legendre_nqr_bit",
        "legendre_bit",
        "    if r == p - 1:\n        return 1",
        "    if r == 1:\n        return 1",
        "A_TAIL",
    ),
    (
        "MUT09_f2_span_pivot_xor",
        "f2_in_span",
        "        for b_vec in basis:\n            lead = b_vec & (~b_vec + 1)\n            if v & lead:\n                v ^= b_vec",
        "        for b_vec in basis:\n            lead = b_vec & (~b_vec + 1)\n            if (v & lead) == 0:\n                v ^= b_vec",
        "A_TAIL",
    ),
    (
        "MUT10_cat_shifted_positivity",
        "e889_56st_verify_cat_row",
        "            if is_smooth_upto(a_c, 23) and is_smooth_upto(b_c, 23) and (12 % l_deg == 0):\n                bnd = h_val * ((b_c * c_sunit) ** (12 // l_deg))",
        "            if is_smooth_upto(a_c, 23) and is_smooth_upto(b_c, 23) and (12 % l_deg == 0):\n                bnd = h_val * ((b_c * c_sunit) ** (6 // l_deg))",
        "A_TAIL",
    ),
    (
        "MUT11_slot_coset_multiplier_z0",
        "e889_56st_slot_votes",
        "        for sub_el in ctx.sub_e12[sp]:\n            zeta = (z0 * sub_el) % sp",
        "        for sub_el in ctx.sub_e12[sp]:\n            zeta = sub_el % sp",
        "A_TAIL",
    ),
    (
        "MUT12_slot_binom23_escape_cap",
        "e889_56st_slot_votes",
        "    elif ps_binom23 and max_s_prime <= 23:\n        extra = 1",
        "    elif ps_binom23 and max_s_prime <= 13:\n        extra = 1",
        "A_TAIL",
    ),
    (
        "MUT13_40pt_center_shift_29",
        "e889_56st_40pt_sweep",
        "                    r_n = (p23_m * p5_m[c] - 29) % m40\n                    cidx = cls_idx.get(r_n, -1)",
        "                    r_n = (p23_m * p5_m[c] + 29) % m40\n                    cidx = cls_idx.get(r_n, -1)",
        "A_40PT_FAST",
    ),
    (
        "MUT14_matveev_1mod4_wheel",
        "e889_56st_matveev_tk",
        "    period = 4620\n    wheel = [j for j in range(period) if (j & 3) == 1 and igcd(j, 1155) == 1]",
        "    period = 4620\n    wheel = [j for j in range(period) if (j & 1) == 1 and igcd(j, 1155) == 1]",
        "A_MATVEEV",
    ),
    (
        "MUT15_matveev_denom_support_3",
        "e889_56st_matveev_bounds",
        "    tk = e889_56st_matveev_tk(k_max)\n    e_val = 1 + 5 * (tk + 3) + 5 * bit_len(tk) + tk * bit_len(bit_len(k_max))",
        "    tk = e889_56st_matveev_tk(k_max)\n    e_val = 1 + 5 * tk + 5 * bit_len(tk) + tk * bit_len(bit_len(k_max))",
        "A_MATVEEV",
    ),
    (
        "MUT16_sec6_power_of_3_tower",
        "e889_56st_collision_free_n",
        "    x_val = primorial * x_mul\n    n_val = 1 + 2 * (x_val ** (3 ** t_val))",
        "    x_val = primorial * x_mul\n    n_val = 1 + 2 * (x_val ** (2 ** t_val))",
        "A_SEC6",
    ),
    # --- Target B (16 mutations, 100% in core production functions) ---
    (
        "MUT17_base_series_2km1_denom",
        "jc2_2pow_base_series_c",
        "        s = fadd(s, fmul(Frac(k - 1, 1), conv))\n        c_arr[k] = fdiv(s, Frac(2 * k - 1, 1))",
        "        s = fadd(s, fmul(Frac(k - 1, 1), conv))\n        c_arr[k] = fdiv(s, Frac(2 * k + 1, 1))",
        "B_SEC12",
    ),
    (
        "MUT18_shallow_half_trunc_boundary",
        "jc2_2pow_shallow_half_sq_v2",
        "    target_k = 2 * j + 2\n    lo = target_k - d",
        "    target_k = 2 * j + 2\n    lo = 1",
        "B_SEC12",
    ),
    (
        "MUT19_clock_8ab_deviation",
        "jc2_2pow_even_mixed_ratio",
        "    num_dev = d_big + 8 * a * b\n    f1 = Frac(num_dev, d_big)",
        "    num_dev = d_big + a * b\n    f1 = Frac(num_dev, d_big)",
        "B_SEC12",
    ),
    (
        "MUT20_clock_D_km1_valuation",
        "jc2_2pow_even_mixed_ratio",
        "    b = k - a\n    d_big = q + k - 1 + 2 * q * (q + 2 * k)",
        "    b = k - a\n    d_big = q + k + 1 + 2 * q * (q + 2 * k)",
        "B_SEC12",
    ),
    (
        "MUT21_slanted_s0_drop_top_d",
        "jc2_2pow_slanted_s0_and_j",
        "    for i in range(q, d):\n        vi = v2_int(i + 1)",
        "    for i in range(q, d + 1):\n        vi = v2_int(i + 1)",
        "B_SEC12",
    ),
    (
        "MUT22_gauss_bound_1_plus_J",
        "jc2_2pow_pole_collision_bounds",
        "    s0, j_max = jc2_2pow_slanted_s0_and_j(q)\n    u_bound = fadd(fmul(Frac(d, 1), s0), Frac(1 + j_max, 2))",
        "    s0, j_max = jc2_2pow_slanted_s0_and_j(q)\n    u_bound = fadd(fmul(Frac(d, 1), s0), Frac(j_max, 2))",
        "B_SEC12",
    ),
    (
        "MUT23_d2q_mixed_2qp2_quartic",
        "jc2_2pow_d2q_mixed_2qp2_formula",
        "    q4 = q2 * q2\n    poly_num = -36 * (16 * q4 + 56 * q3 + 80 * q2 + 16 * q - 3)",
        "    q4 = q2 * q2\n    poly_num = -36 * (16 * q4 + 56 * q3 + 80 * q2 + 16 * q + 3)",
        "B_SEC34",
    ),
    (
        "MUT24_d2q_deep_seed_half",
        "jc2_2pow_d2q_deep_prices",
        "    x_seed = fsub(Frac(1, 2), Frac(e, 1))\n    z_seed = Frac(1, 2)",
        "    x_seed = fsub(Frac(1, 2), Frac(e, 1))\n    z_seed = Frac(3, 2)",
        "B_SEC34",
    ),
    (
        "MUT25_d2q_top_half_valuation",
        "jc2_2pow_d2q_top_v2_g_minus_1_sq",
        "    rhs_coeff = 2 * (2 * q + 1)\n    ratio = Frac(rhs_coeff, 3)",
        "    rhs_coeff = 4 * (2 * q + 1)\n    ratio = Frac(rhs_coeff, 3)",
        "B_SEC34",
    ),
    (
        "MUT26_critical_defect_dq_sign",
        "jc2_2pow_critical_defect_dq",
        "def jc2_2pow_critical_defect_dq(q, x_q):\n    return fmul(Frac(2 * (q + 1) * (1 - 2 * q), 3), fmul(x_q, x_q))",
        "def jc2_2pow_critical_defect_dq(q, x_q):\n    return fmul(Frac(2 * (q + 1) * (2 * q - 1), 3), fmul(x_q, x_q))",
        "B_SEC34",
    ),
    (
        "MUT27_extinction_18u_minus_12",
        "jc2_2pow_extinction_recurrence",
        "    h_arr[2] = fsub(fsub(fmul(Frac(3, 1), fmul(u_val, u_val)), FONE), d2)\n    c_dm1 = fsub(fmul(Frac(18, 1), u_val), Frac(12, 1))",
        "    h_arr[2] = fsub(fsub(fmul(Frac(3, 1), fmul(u_val, u_val)), FONE), d2)\n    c_dm1 = fsub(fmul(Frac(18, 1), u_val), Frac(6, 1))",
        "B_SEC34",
    ),
    (
        "MUT28_extinction_tier_2L_plus_1",
        "jc2_2pow_extinction_tiers",
        "        a_next = cand1 if cand1 <= cand2 else cand2\n        l_next = 2 * l_cur + 1",
        "        a_next = cand1 if cand1 <= cand2 else cand2\n        l_next = 2 * l_cur - 1",
        "B_SEC34",
    ),
    (
        "MUT29_macaulay_second_top_pivot",
        "jc2_2pow_build_gen_mod_p",
        "    require(top1 == 0, \"g_root is not a root of top degree-2d equation\")\n    piv2 = ((2 - 2 * d) * g_root - 3) % p",
        "    require(top1 == 0, \"g_root is not a root of top degree-2d equation\")\n    piv2 = ((2 - 2 * d) * g_root + 3) % p",
        "B_MAC_FAST",
    ),
    (
        "MUT30_macaulay_Ek_1_minus_k",
        "jc2_2pow_build_gen_mod_p",
        "        row = [0] * m2_len\n        c_pp = (1 - k) % p",
        "        row = [0] * m2_len\n        c_pp = (k - 1) % p",
        "B_MAC_FAST",
    ),
    (
        "MUT31_macaulay_cand_parent_horizon",
        "jc2_2pow_macaulay_inc_zero_pack",
        "        for idx, m in enumerate(next_mons):\n            ok = True\n            last_v = -1\n            for pos in range(deg):",
        "        for idx, m in enumerate(next_mons):\n            ok = True\n            last_v = -1\n            for pos in range(deg - 1):",
        "B_MAC_FAST",
    ),
    (
        "MUT32_macaulay_pivot_first_nonzero_order",
        "jc2_2pow_macaulay_inc_zero_pack",
        "        for j in range(m2_len):\n            v[j] %= p\n            if pcol == -1 and v[j] != 0:\n                pcol = j",
        "        for j in range(m2_len):\n            v[j] %= p\n            if v[j] != 0:\n                pcol = j",
        "B_MAC_MED",
    ),
    (
        "MUT33_uncompressed_macaulay_var_multipliers",
        "jc2_2pow_macaulay_uncompressed_deg3_dim",
        "    for r2 in rows2:\n        nz2 = [(mi, val) for mi, val in enumerate(r2) if val != 0]\n        for v_var in range(n_vars):",
        "    for r2 in rows2:\n        nz2 = [(mi, val) for mi, val in enumerate(r2) if val != 0]\n        for v_var in range(n_vars - 1):",
        "B_MAC_UNCOMP",
    ),
)


def run_mutation_probe(ns, probe_key):
    if probe_key == "A_ENDPOINTS":
        ns["audit_target_a_endpoints"]()
    elif probe_key == "A_LAYERS":
        ns["audit_target_a_layers_and_sunit"]()
    elif probe_key == "A_PATCH_FAST":
        s6 = set(EXPECTED_W6_L1)
        s5 = set(EXPECTED_W5_L1)
        _, h6_lo, h6_hi, h5 = ns["e889_56st_finite_patch_sweep"](s6, s5)
        ns["require"](h6_lo == {0: 2490, 1: 6, 2: 2, 3: 1}, "h6_lo mismatch")
        ns["require"](h6_hi == {0: 363, 1: 1}, "h6_hi mismatch")
        ns["require"](h5 == {0: 3367, 1: 6, 2: 2, 3: 1}, "h5 mismatch")
    elif probe_key == "A_PATCH_FULL":
        ns["audit_target_a_finite_patch"](EXPECTED_W6_L1, EXPECTED_W5_L1)
    elif probe_key == "A_TAIL":
        ns["audit_target_a_tail_and_final_layer"]()
    elif probe_key == "A_40PT_FAST":
        c30 = ns["e889_56st_40pt_sweep"](60)
        ns["require"](c30 == [1, 1, 1, 0, 1, 0, 0], "40-pt 10^30 fast slice mismatch")
    elif probe_key == "A_MATVEEV":
        for (i0, j0, l0), exp_r in (
            ((1, 1, 1), (1910, 200, 1856, 1871, 61440, 32)),
            ((5, 9, 5), (125971199990, 13087916883, 143967085899, 143967085941, 10581580800000, 73)),
        ):
            ns["require"](ns["e889_56st_matveev_bounds"](i0, j0, l0) == exp_r, "Matveev mismatch")
    elif probe_key == "A_SEC6":
        n1, v1 = ns["e889_56st_collision_free_n"](5, 1, 1)
        ns["require"](n1 == 54001 and v1 == 4, "Sec6 mismatch")
    elif probe_key == "B_SEC12":
        ns["audit_target_b_sec1_and_sec2"]()
    elif probe_key == "B_SEC34":
        ns["audit_target_b_sec3_and_sec4"]()
    elif probe_key == "B_MAC_FAST":
        for g_6 in (5, 21):
            st6, _ = ns["jc2_2pow_macaulay_inc_zero_pack"](6, 23, g_6, 3)
            ns["require"](st6 == [(2, 15, 15, 6), (3, 35, 7, 0)], "q=6 anchor mismatch")
    elif probe_key == "B_MAC_MED":
        st10, _ = ns["jc2_2pow_macaulay_inc_zero_pack"](10, 71, 17, 4)
        ns["require"](
            st10 == [(2, 45, 45, 28), (3, 165, 62, 12), (4, 495, 12, 0)],
            "q=10 deg 2..4 mismatch",
        )
    elif probe_key == "B_MAC_UNCOMP":
        uc6 = ns["jc2_2pow_macaulay_uncompressed_deg3_dim"](6, 23, 5)
        uc18 = ns["jc2_2pow_macaulay_uncompressed_deg3_dim"](18, 73, 5)
        ns["require"](uc6 == 0 and uc18 == 408, "Uncompressed deg-3 mismatch")
    else:
        raise AuditError("Unknown probe_key: " + str(probe_key))


def audit_self_hygiene_and_mutations():
    self_path = os.path.abspath(__file__)
    with open(self_path, "rb") as fb:
        raw = fb.read()
    require(not raw.startswith(b"\xef\xbb\xbf"), "UTF-8 BOM detected")
    require(b"\r" not in raw, "CR / CRLF detected; pure LF required")
    lines_b = raw.split(b"\n")
    max_line_b = 0
    for idx, lb in enumerate(lines_b):
        if len(lb) > max_line_b:
            max_line_b = len(lb)
        require(len(lb) <= 240, "Line " + str(idx + 1) + " exceeds 240 UTF-8 bytes")

    src = raw.decode("utf-8")
    tree = ast.parse(src, filename=self_path)
    end_core_marker = "# === END CORE " + "PRODUCTION ==="
    require(src.count(end_core_marker) == 1, "Missing unique END CORE marker")
    end_core_line = src[:src.index(end_core_marker)].count("\n") + 1

    core_fn_spans = {}
    for node in ast.walk(tree):
        cls_name = node.__class__.__name__
        require(cls_name != "Assert", "Forbidden ast.Assert found")
        require(cls_name != "Match", "Forbidden Python 3.10+ ast.Match found")
        require(cls_name != "Div", "Forbidden floating division ast.Div found")
        if cls_name == "Attribute":
            require(node.attr != "bit_count", "Forbidden Python 3.10+ bit_count found")
        if cls_name == "Constant":
            val_cls = node.value.__class__.__name__
            require(val_cls not in ("float", "complex"), "Forbidden float/complex literal")
        if cls_name == "Name":
            require(node.id not in ("float", "complex"), "Forbidden float/complex name")
        if cls_name == "BinOp" and node.op.__class__.__name__ == "Pow":
            rhs = node.right
            if rhs.__class__.__name__ == "UnaryOp" and rhs.op.__class__.__name__ == "USub":
                raise AuditError("Forbidden negative exponent Pow found")
            if rhs.__class__.__name__ == "Constant" and isinstance(rhs.value, int) and rhs.value < 0:
                raise AuditError("Forbidden negative integer exponent found")
        if cls_name == "ExceptHandler":
            require(node.type is not None, "Forbidden bare except found")
            if node.type.__class__.__name__ == "Name":
                require(node.type.id != "Exception", "Forbidden bare except Exception found")
        if cls_name == "FunctionDef" and node.lineno < end_core_line:
            for bad_pref in ("audit_", "test_", "check_", "run_mutation", "main"):
                require(not node.name.startswith(bad_pref), "Non-core function above END CORE")
            core_fn_spans[node.name] = (node.lineno, node.end_lineno)

    # Confirm baseline fast probe for A_40PT_FAST matches clean code before mutating:
    base_c30 = e889_56st_40pt_sweep(60)
    require(base_c30 == [1, 1, 1, 0, 1, 0, 0], "Baseline 40-pt 10^30 slice mismatch")

    require(len(MUTATIONS) >= 28, "Fewer than 28 mutations defined")
    killed = 0
    for mut_id, fn_name, old_s, new_s, probe_key in MUTATIONS:
        require(old_s != new_s, "No-op mutation: " + mut_id)
        require(src.count(old_s) == 1, "Non-unique mutation anchor: " + mut_id)
        require(fn_name in core_fn_spans, "Mutation target not in core production: " + fn_name)
        pos = src.index(old_s)
        start_ln = src[:pos].count("\n") + 1
        end_ln = start_ln + old_s.count("\n")
        fn_lo, fn_hi = core_fn_spans[fn_name]
        require(
            fn_lo <= start_ln and end_ln <= fn_hi and end_ln < end_core_line,
            "Mutation falls outside declared core production function: " + mut_id,
        )
        mut_src = src.replace(old_s, new_s, 1)
        code_obj = compile(mut_src, "<mutation:" + mut_id + ">", "exec")
        mut_ns = {"__name__": "__mutation__", "__file__": self_path}
        exec(code_obj, mut_ns)
        mut_audit_err = mut_ns["AuditError"]
        survived = False
        try:
            run_mutation_probe(mut_ns, probe_key)
            survived = True
        except mut_audit_err:
            killed += 1
        if survived:
            raise AuditError("Semantic mutation SURVIVED: " + mut_id)

    src_sha = hashlib.sha256(raw).hexdigest()
    return len(raw), len(lines_b), max_line_b, src_sha, killed


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")

    n6_cnt, n6_max, n5_cnt, n5_max = audit_target_a_endpoints()
    print(
        "[A1] Endpoints verified: w=6 all-low="
        + str(n6_cnt) + " (max " + str(n6_max) + "), w=5 all-low="
        + str(n5_cnt) + " (max " + str(n5_max) + ")"
    )

    surv6, surv5 = audit_target_a_layers_and_sunit()
    print(
        "[A2] S-unit C=6313843404 & sieves verified: L1 w=6 46->"
        + str(len(surv6)) + ", w=5 163->" + str(len(surv5)) + ", L2 |<2,3>|=95040"
    )

    tot_m = audit_target_a_finite_patch(surv6, surv5)
    print(
        "[A3] 10^60 finite patch verified: centers="
        + str(tot_m) + ", w=6 (2499+364), w=5 (3376), 0 failures"
    )

    w6_fin, w5_288, w5_36 = audit_target_a_tail_and_final_layer()
    print(
        "[A4] H=475200 final layer & hand-worked cell verified: w=6 children="
        + str(w6_fin) + ", w=5 children=" + str(w5_288) + "+" + str(w5_36)
    )

    tot_40 = audit_target_a_40pt_and_sec6()
    print(
        "[A5] 40-pt 10^1200 bridge & Matveev & Sec6 verified: centers="
        + str(tot_40) + ", ratios=(32,65,73,71), n(5,30,1)=54001"
    )

    n_poles = audit_target_b_sec1_and_sec2()
    print(
        "[B1] JC2 shallow r=1/2, factorial clock mod-2 cancellation & "
        + str(n_poles) + "-row pole collision + q=2^e>=8 verified"
    )

    ext_n = audit_target_b_sec3_and_sec4()
    print(
        "[B2] Critical d=2q shallow/deep, 2q+2 operator, D_q defect & extinction n<="
        + str(ext_n) + " verified"
    )

    q18_5, q18_33 = audit_target_b_sec5_macaulay()
    print(
        "[B3] Zero-packing & uncompressed Macaulay verified: q=6->0, q=18 p=73 deg3=("
        + str(q18_5) + "," + str(q18_33) + "), q=22->190"
    )

    _, n_lines, max_lb, _, killed = audit_self_hygiene_and_mutations()
    print(
        "[HYGIENE+MUT] Py3.9 AST clean, lines="
        + str(n_lines) + ", max_line_bytes=" + str(max_lb)
        + ", core_mutations_killed=" + str(killed) + ":" + str(len(MUTATIONS))
    )
    print("PASS e889_jc2_2pow_aud")


if __name__ == "__main__":
    main()
