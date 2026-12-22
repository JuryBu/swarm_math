import ast
import hashlib
import struct
import sys
from fractions import Fraction
from itertools import combinations_with_replacement
from math import gcd
from pathlib import Path


def build_primes(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0] = 0
    sieve[1] = 0
    i = 2
    while i * i <= limit:
        if sieve[i]:
            sieve[i * i : limit + 1 : i] = b"\x00" * ((limit - i * i) // i + 1)
        i += 1
    return [idx for idx in range(2, limit + 1) if sieve[idx]]


ALL_PRIMES = build_primes(1000000)
PRIMES_27K = [p for p in ALL_PRIMES if p <= 27000]
PRIMES_383 = [p for p in ALL_PRIMES if p <= 383]
P6_LIST = [2, 3, 5, 7, 11, 13]
P9_LIST = [2, 3, 5, 7, 11, 13, 17, 19, 23]
M6_MOD = 30030
M9_MOD = 223092870
C_SUNIT = 6313843404
LIMIT_52C = 52 * C_SUNIT


def v2_frac(val):
    if val == 0:
        return 1000000
    num = abs(val.numerator)
    den = val.denominator
    cnt = 0
    while (num & 1) == 0:
        num >>= 1
        cnt += 1
    while (den & 1) == 0:
        den >>= 1
        cnt -= 1
    return cnt


def is_smooth_over(val, plist):
    rem = abs(val)
    if rem == 0:
        return False
    for p in plist:
        while rem % p == 0:
            rem //= p
    return rem == 1


def count_votes_exact(val, k_off, r_need):
    cnt = 0
    rem = val
    for p in ALL_PRIMES:
        if p * p > rem:
            break
        if rem % p == 0:
            if p > k_off:
                cnt += 1
            while rem % p == 0:
                rem //= p
            if cnt >= r_need:
                return cnt
            if cnt == r_need - 1 and rem > 1 and p >= k_off:
                return cnt + 1
    if rem > 1 and rem > k_off:
        cnt += 1
    return cnt


def gf2_in_span(target, vecs):
    if target == 0:
        return True
    basis = []
    for v in vecs:
        cur = v
        for b in basis:
            if (cur ^ b) < cur:
                cur ^= b
        if cur:
            basis.append(cur)
    cur = target
    for b in basis:
        if (cur ^ b) < cur:
            cur ^= b
    return cur == 0


def sieve_mod30030(w_width):
    valid_m = set()
    for a0 in range(1, 61):
        pa = pow(2, a0, M6_MOD)
        for b0 in range(1, 61):
            valid_m.add((pa * pow(3, b0, M6_MOD)) % M6_MOD)
    raw_cnt = 0
    compat = []
    for r in range(M6_MOD):
        c_off = (-r) % 6
        elim = False
        for j in range(w_width + 12):
            k_off = j - w_width + 1 if j >= w_width else 0
            val = r + j
            votes = 0
            for p in P6_LIST:
                if p > k_off and val % p == 0:
                    votes += 1
            if votes >= 3:
                elim = True
                break
            d_disp = j - c_off
            if votes == 2 and d_disp != 0 and is_smooth_over(d_disp, P6_LIST):
                elim = True
                break
        if not elim:
            raw_cnt += 1
            if ((r + c_off) % M6_MOD) in valid_m:
                compat.append(r)
    return raw_cnt, compat


def verify_finite_patch_and_lows():
    cands_7 = []
    cands_6 = []
    p2 = 2
    while p2 * 3 <= LIMIT_52C + 5:
        m = p2 * 3
        while m <= LIMIT_52C + 5:
            for c_off in range(6):
                n = m - c_off
                if (-n) % 6 == c_off:
                    if 213 <= n <= LIMIT_52C:
                        cands_7.append(n)
                    if 214 <= n <= LIMIT_52C:
                        cands_6.append(n)
            m *= 3
        p2 *= 2
    cands_7.sort()
    cands_6.sort()

    def max_k_for_patch(cands, w_width):
        mk = 0
        for n in cands:
            ok = False
            for k_off in range(8):
                for i in range(w_width):
                    if count_votes_exact(n + i + k_off, k_off, 3) >= 3:
                        if k_off > mk:
                            mk = k_off
                        ok = True
                        break
                if ok:
                    break
            if not ok:
                return -1
        return mk

    mk7 = max_k_for_patch(cands_7, 7)
    mk6 = max_k_for_patch(cands_6, 6)

    def is_window_all_low(n_start, w_width, r_req):
        for i in range(w_width):
            b_val = n_start + i
            k_off = 0
            while (k_off + 1) ** r_req <= b_val + k_off:
                if count_votes_exact(b_val + k_off, k_off, r_req) >= r_req:
                    return False
                k_off += 1
        return True

    low_ok = (
        is_window_all_low(212, 7, 3)
        and is_window_all_low(213, 6, 3)
        and is_window_all_low(1051, 40, 4)
        and (not is_window_all_low(213, 7, 3))
    )
    return len(cands_7), mk7, len(cands_6), mk6, low_ok


class SevenPointCertifier:
    def __init__(self, period_t):
        self.period_t = period_t
        self.env = {}
        for e_sub in sorted({period_t, period_t // 3, period_t // 12}):
            pts = [
                p for p in PRIMES_27K
                if p > 3 and pow(2, e_sub, p) == 1 and pow(3, e_sub, p) == 1
            ]
            pow23 = []
            for p in pts:
                nr = bytearray(p)
                half = (p - 1) >> 1
                for r in range(1, p):
                    if pow(r, half, p) == p - 1:
                        nr[r] = 1
                p2 = [1] * (period_t + 1)
                p3 = [1] * (period_t + 1)
                for k in range(1, period_t + 1):
                    p2[k] = (p2[k - 1] * 2) % p
                    p3[k] = (p3[k - 1] * 3) % p
                pow23.append((p, nr, p2, p3))
            cvec = {}
            for l_p in PRIMES_27K:
                mask = 0
                for idx, (p, nr, _, _) in enumerate(pow23):
                    if l_p != p and nr[l_p % p]:
                        mask |= 1 << idx
                cvec[l_p] = mask
            self.env[e_sub] = (pts, pow23, cvec)

        e12 = period_t // 12
        self.subgrp12 = {}
        for p in PRIMES_383:
            if p > 3:
                g2 = pow(2, e12, p)
                g3 = pow(3, e12, p)
                sub_h = {1}
                fr = [1]
                while fr:
                    cur = fr.pop()
                    for g_mul in (g2, g3):
                        nxt = (cur * g_mul) % p
                        if nxt not in sub_h:
                            sub_h.add(nxt)
                            fr.append(nxt)
                self.subgrp12[p] = sub_h

    def qr_refute(self, e_sub, vals_mod, allowed_primes):
        _, pow23, cvec = self.env[e_sub]
        valid_mask = 0
        target = 0
        for idx, (_, nr, _, _) in enumerate(pow23):
            v = vals_mod[idx]
            if v != 0:
                bit = 1 << idx
                valid_mask |= bit
                if nr[v]:
                    target |= bit
        if target == 0:
            return False
        vecs = [cvec[l_p] & valid_mask for l_p in allowed_primes]
        return not gf2_in_span(target, vecs)

    def eval_aurif(self, fid, zv, mod_p):
        if fid == 0:
            return (zv * zv - 2 * zv + 2) % mod_p
        if fid == 1:
            return (zv * zv + 2 * zv + 2) % mod_p
        z2 = (zv * zv) % mod_p
        if fid == 2:
            return (z2 * z2 - 2 * zv * z2 + 2 * z2 - 4 * zv + 4) % mod_p
        return (z2 * z2 + 2 * zv * z2 + 2 * z2 + 4 * zv + 4) % mod_p

    def certify(self, a_exp, b_exp, c_off):
        t_cur = self.period_t
        u_lim = 6 - c_off
        pts_t, pow23_t, _ = self.env[t_cur]
        n_pts = len(pts_t)
        m_mod = [(p2[a_exp] * p3[b_exp]) % p for (p, _, p2, p3) in pow23_t]
        col_divs = [[] for _ in range(350 + c_off)]
        for idx, p in enumerate(pts_t):
            first_d = (-m_mod[idx]) % p
            while first_d - p >= -c_off:
                first_d -= p
            for d_val in range(first_d, min(350, u_lim + p), p):
                if d_val >= -c_off:
                    col_divs[d_val + c_off].append(p)
        pts_map = {p: idx for idx, p in enumerate(pts_t)}
        two_cols = []
        for d_val in range(-c_off, 350):
            divs = col_divs[d_val + c_off]
            extra = []
            k_col = d_val - u_lim if d_val > u_lim else 0
            if 2 > k_col and d_val % 2 == 0:
                extra.append(2)
            if 3 > k_col and d_val % 3 == 0:
                extra.append(3)
            tot = len(divs) + len(extra)
            if tot >= 3:
                return "ord_full"
            if tot == 2:
                two_cols.append((d_val, k_col, divs + extra))

        for d_val, k_col, known2 in two_cols:
            allowed = list(known2)
            for l_p in PRIMES_383:
                if l_p > k_col:
                    break
                if l_p in known2:
                    continue
                if l_p == 2 and d_val % 2 != 0:
                    continue
                if l_p == 3 and d_val % 3 != 0:
                    continue
                p_idx = pts_map.get(l_p)
                if p_idx is not None and (m_mod[p_idx] + d_val) % l_p != 0:
                    continue
                allowed.append(l_p)
            vals = [(m_mod[idx] + d_val) % pts_t[idx] for idx in range(n_pts)]
            if self.qr_refute(t_cur, vals, allowed):
                return "ord_qr"

        if a_exp % 6 == 1 and b_exp % 6 == 1:
            k6 = 6 - u_lim if 6 > u_lim else 0
            s_odd = gcd(gcd(a_exp - 1, b_exp - 1), t_cur)
            while (s_odd & 1) == 0:
                s_odd >>= 1
            cnt_e = 0
            e_div = 1
            while e_div * e_div <= s_odd:
                if s_odd % e_div == 0:
                    if 4 * e_div + 1 > k6:
                        cnt_e += 1
                    other = s_odd // e_div
                    if other != e_div and 4 * other + 1 > k6:
                        cnt_e += 1
                e_div += 1
            if cnt_e >= 3:
                return "zsig_ord"

            e3 = t_cur // 3
            pts_3, pow23_3, _ = self.env[e3]
            ea2 = (a_exp - 1) // 3
            eb2 = (b_exp - 1) // 3
            x2_mod = [(p2[ea2] * p3[eb2]) % p for (p, _, p2, p3) in pow23_3]
            f1_vals = [(v + 1) % pts_3[i] for i, v in enumerate(x2_mod)]
            f2_vals = [(v * v - v + 1) % pts_3[i] for i, v in enumerate(x2_mod)]
            f1_divs = [pts_3[i] for i, v in enumerate(f1_vals) if v == 0 and pts_3[i] > k6]
            f2_divs = [pts_3[i] for i, v in enumerate(f2_vals) if v == 0 and pts_3[i] > k6]
            v1 = len(f1_divs)
            if v1 == 0 and k6 < 5:
                v1 = 1
            elif v1 == 1:
                base1 = [2, 3, 5] if k6 >= 5 else [2, 3]
                if self.qr_refute(e3, f1_vals, base1 + f1_divs):
                    v1 = 2
            v2_cnt = len(f2_divs)
            if v2_cnt == 0:
                v2_cnt = 1
            elif v2_cnt == 1:
                if self.qr_refute(e3, f2_vals, [2, 3] + f2_divs):
                    v2_cnt = 2
            if v1 + v2_cnt >= 3:
                return "two_fac"

        if a_exp % 12 == 1 and b_exp % 12 == 1:
            k384 = 384 - u_lim
            e12 = t_cur // 12
            pts_12, pow23_12, _ = self.env[e12]
            za = (a_exp - 1) // 12
            zb = (b_exp - 1) // 12
            z_mod = [(p2[za] * p3[zb]) % p for (p, _, p2, p3) in pow23_12]
            good_f = 0
            for fid in range(4):
                f_vals = [self.eval_aurif(fid, z_mod[i], p) for i, p in enumerate(pts_12)]
                if any(f_vals[i] == 0 and pts_12[i] > k384 for i in range(len(pts_12))):
                    good_f += 1
                    continue
                allowed = [2, 3]
                for sp in PRIMES_383:
                    if sp <= 3 or sp > k384:
                        continue
                    z0 = (pow(2, za, sp) * pow(3, zb, sp)) % sp
                    for hmul in self.subgrp12[sp]:
                        if self.eval_aurif(fid, (z0 * hmul) % sp, sp) == 0:
                            allowed.append(sp)
                            break
                if self.qr_refute(e12, f_vals, allowed):
                    good_f += 1
            if good_f >= 3:
                return "four_fac"

        if a_exp % 12 == 7 and b_exp % 12 == 7:
            k6 = 6 - u_lim if 6 > u_lim else 0
            if k6 <= 5 and (pow(2, a_exp, 5) * pow(3, b_exp, 5) + 6) % 5 != 0:
                return "tri_m6"

        if a_exp % 12 == 9 and b_exp % 12 == 9:
            k8 = 8 - u_lim if 8 > u_lim else 0
            e12 = t_cur // 12
            pts_12, pow23_12, _ = self.env[e12]
            za = (a_exp - 9) // 12
            zb = (b_exp - 9) // 12
            z_mod = [(p2[za] * p3[zb]) % p for (p, _, p2, p3) in pow23_12]
            g_ok = 0
            for sgn in (-1, 0, 1):
                g_vals = [
                    (108 * pow(z_mod[i], 4, p) + 1 + sgn * 18 * pow(z_mod[i], 2, p)) % p
                    for i, p in enumerate(pts_12)
                ]
                poss_small = []
                for sp in (5, 7):
                    if sp <= k8:
                        z0 = (pow(2, za, sp) * pow(3, zb, sp)) % sp
                        for hmul in self.subgrp12[sp]:
                            zv = (z0 * hmul) % sp
                            if (108 * pow(zv, 4, sp) + 1 + sgn * 18 * pow(zv, 2, sp)) % sp == 0:
                                poss_small.append(sp)
                                break
                big_divs = [pts_12[i] for i, v in enumerate(g_vals) if v == 0 and pts_12[i] > k8]
                if not poss_small or big_divs or self.qr_refute(e12, g_vals, poss_small):
                    g_ok += 1
            if g_ok >= 3:
                return "tri_m8"
        return None


def verify_7pt_phase_tree(comp7):
    t0 = 7920
    ab60 = {}
    for a0 in range(1, 61):
        pa = pow(2, a0, M6_MOD)
        for b0 in range(1, 61):
            m6 = (pa * pow(3, b0, M6_MOD)) % M6_MOD
            for c_off in range(6):
                ab60.setdefault((m6 - c_off) % M6_MOD, []).append((a0, b0))
    p2_m9 = [1] * (t0 + 1)
    p3_m9 = [1] * (t0 + 1)
    for k in range(1, t0 + 1):
        p2_m9[k] = (p2_m9[k - 1] * 2) % M9_MOD
        p3_m9[k] = (p3_m9[k - 1] * 3) % M9_MOD

    phases = {}
    for r6 in comp7:
        c_off = (-r6) % 6
        valid_m9 = set()
        for idx_t in range(17 * 19 * 23):
            r9 = r6 + M6_MOD * idx_t
            elim = False
            for j in range(29):
                k_off = j - 6 if j > 6 else 0
                val = r9 + j
                votes = sum(1 for p in P9_LIST if p > k_off and val % p == 0)
                d_disp = j - c_off
                if votes >= 3 or (
                    votes == 2
                    and d_disp != 0
                    and abs(d_disp) <= 52
                    and is_smooth_over(d_disp, P9_LIST)
                ):
                    elim = True
                    break
            if not elim:
                valid_m9.add((r9 + c_off) % M9_MOD)
        phases[r6] = [
            (a_e, b_e)
            for a0, b0 in ab60[r6]
            for a_e in range(a0, t0 + 1, 60)
            for b_e in range(b0, t0 + 1, 60)
            if ((p2_m9[a_e] * p3_m9[b_e]) % M9_MOD) in valid_m9
        ]

    entry_counts = [len(phases[r6]) for r6 in comp7]
    layer_rems = []
    layer_stats = []
    for t_cur, mult in ((7920, 1), (15840, 2), (47520, 3)):
        if mult > 1:
            t_prev = t_cur // mult
            for r6 in comp7:
                phases[r6] = [
                    (a_e + ia * t_prev, b_e + ib * t_prev)
                    for a_e, b_e in phases[r6]
                    for ia in range(mult)
                    for ib in range(mult)
                ]
        cert = SevenPointCertifier(t_cur)
        stats = {}
        rem_row = []
        for r6 in comp7:
            c_off = (-r6) % 6
            rem = []
            for a_e, b_e in phases[r6]:
                tag = cert.certify(a_e, b_e, c_off)
                if tag is None:
                    rem.append((a_e, b_e))
                else:
                    stats[tag] = stats.get(tag, 0) + 1
            phases[r6] = rem
            rem_row.append(len(rem))
        layer_rems.append(rem_row)
        layer_stats.append(stats)
    return entry_counts, layer_rems, layer_stats


def verify_40pt_and_palette():
    l40 = M9_MOD // 30
    cls_list = [1, 9699691, 24272431, 38798761, 58198141, 93933841, 103633531, 152131981]
    cls_set = set(cls_list)
    g2 = pow(2, 12, l40)
    g3 = pow(3, 12, l40)
    g5 = pow(5, 12, l40)
    sub_h = {1}
    fr = [1]
    while fr:
        cur = fr.pop()
        for g_mul in (g2, g3, g5):
            nxt = (cur * g_mul) % l40
            if nxt not in sub_h:
                sub_h.add(nxt)
                fr.append(nxt)

    triples_map = {}
    for r_cls in cls_list:
        coset = {((r_cls + 29) * h_el) % l40 for h_el in sub_h}
        t_found = []
        for i in range(12):
            for j in range(12):
                for l_e in range(12):
                    if (pow(2, i, l40) * pow(3, j, l40) * pow(5, l_e, l40)) % l40 in coset:
                        t_found.append((i, j, l_e))
        triples_map[r_cls] = t_found

    bound_120 = 10 ** 120 + 29
    by_cls = {r_cls: [] for r_cls in cls_list}
    p2 = 30
    while p2 <= bound_120:
        p23 = p2
        while p23 <= bound_120:
            m = p23
            while m <= bound_120:
                n = m - 29
                if n >= 1052:
                    r_mod = n % M9_MOD
                    if r_mod in cls_set:
                        by_cls[r_mod].append(n)
                m *= 5
            p23 *= 3
        p2 *= 2

    counts_40 = [len(by_cls[r_cls]) for r_cls in cls_list]
    patch_40_ok = all(
        any(count_votes_exact(n + j, 0, 4) >= 4 for j in range(8))
        for r_cls in cls_list
        for n in by_cls[r_cls]
    )

    sq_cls = 24272431
    sq_ok = (
        (sq_cls + 29) % 30 == 0
        and gcd(sq_cls + 25, M9_MOD) == 26
        and triples_map[sq_cls] == [(2, 0, 8), (8, 6, 2)]
        and (2 * C_SUNIT) ** 2 - 29 < 10 ** 120
    )

    # Check 70th and 30th power smooth x <= isqrt(C_SUNIT) = 79459
    lim_x = 79459
    smooth_x = []
    a2 = 1
    while a2 <= lim_x:
        a23 = a2
        while a23 <= lim_x:
            x_val = a23
            while x_val <= lim_x:
                smooth_x.append(x_val)
                x_val *= 5
            a23 *= 3
        a2 *= 2
    hits_70 = [
        x_v for x_v in smooth_x
        if ((30 * pow(x_v, 70, M9_MOD) - 29) % M9_MOD) in cls_set
    ]
    hits_30 = [
        x_v for x_v in smooth_x
        if ((30 * pow(x_v, 30, M9_MOD) - 29) % M9_MOD) in cls_set
    ]
    p20_list = [2, 3, 5, 7, 11, 13, 17, 19]
    pow_sub_ok = (
        sorted(hits_70) == [1]
        and sorted(hits_30) == [1, 324, 4096]
        and (not is_smooth_over(324 * 324 + 1, p20_list))
        and (not is_smooth_over(4096 * 4096 + 1, p20_list))
        and all((r_a + 59) % 13 == 8 for r_a in (1, 9699691, 38798761, 58198141))
    )

    seeds = [
        (1, (0, 0, 0)),
        (9699691, (27, 9, 9)),
        (38798761, (6, 6, 6)),
        (58198141, (12, 24, 0)),
        (93933841, (22, 8, 4)),
        (103633531, (22, 2, 10)),
        (152131981, (7, 17, 1)),
    ]
    seeds_ok = True
    for target_r, (u_e, v_e, t_e) in seeds:
        x_mod = (pow(2, u_e + 7920, M9_MOD) * pow(3, v_e, M9_MOD) * pow(5, t_e, M9_MOD)) % M9_MOD
        if (30 * pow(x_mod, 70, M9_MOD) - 29) % M9_MOD != target_r:
            seeds_ok = False

    # Section 4 table & Section 5 Hanson bound + 7^216 + 1 witness
    sec4_rows = [
        ((1, 1, 1), 30, 1, 1920, 1910),
        ((7, 7, 7), 21870000000, 2, 341718750, 341718740),
        ((2, 0, 8), 1562500, 1, 100000000, 99999990),
        ((8, 6, 2), 4665600, 2, 72900, 72890),
        ((5, 9, 5), 1968300000, 1, 125971200000, 125971199990),
        ((11, 3, 11), 2700000000000, 2, 42187500000, 42187499990),
    ]
    sec4_ok = True
    for (i_e, j_e, l_e), h_v, s_v, d_v, k_v in sec4_rows:
        h_calc = (2 ** i_e) * (3 ** j_e) * (5 ** l_e)
        s_calc = 2 if i_e >= 6 else 1
        if h_calc != h_v or s_calc != s_v or 64 * h_v != d_v * (s_v ** 12) or k_v != d_v - 10:
            sec4_ok = False

    hanson_ok = True
    prod_p = 1
    for y_val in range(1, 61):
        if y_val in PRIMES_383:
            prod_p *= y_val
        if prod_p > (4 ** y_val):
            hanson_ok = False

    ez_primes = [2, 17, 433, 2161, 19009]
    ez_ok = (pow(7, 216, 30) == 1) and all(
        (p_w in PRIMES_27K) and ((pow(7, 216, p_w) + 1) % p_w == 0)
        for p_w in ez_primes
    )
    return (
        len(sub_h),
        counts_40,
        patch_40_ok and sq_ok and pow_sub_ok and seeds_ok and sec4_ok and hanson_ok and ez_ok,
    )


def gauss_upper_bound_u(q_val, d_val):
    j_max = 0
    for i_idx in range(q_val, d_val + 1):
        val = i_idx + 1
        v_cnt = 0
        while (val & 1) == 0:
            val >>= 1
            v_cnt += 1
        if v_cnt > j_max:
            j_max = v_cnt
    slope = max(Fraction(0), Fraction(j_max - 1, 4), Fraction(j_max - 3, 2))
    return d_val * slope + Fraction(1 + j_max, 2)


def verify_gauss_and_q16_clash():
    # Verify algebraic identity 3U(U-1) == 2PG + 3t + Eq(1) and Eq(2) on exact rational test
    q_t, d_t = 5, 9
    c_ser = [Fraction(0)] * (2 * d_t + 1)
    c_ser[0] = Fraction(-1)
    for k in range(1, 2 * d_t + 1):
        s = Fraction(3) if k == 1 else Fraction(0)
        for i in range(1, k):
            s += (k - 1) * c_ser[i] * c_ser[k - i]
        c_ser[k] = s / (2 * k - 1)
    gc_ser = [Fraction(1 if k == 0 else 0) + (k + 1) * c_ser[k] for k in range(d_t + 1)]
    gc_ok = (gc_ser[0] == 0 and v2_frac(gc_ser[1]) == 1 and all(v2_frac(x) >= 0 for x in c_ser))

    # Solve first window P up to d_t for non-trivial Y supported on [q_t, d_t]
    t_poly = [Fraction(0)] * (d_t + 1)
    for idx in range(q_t, d_t + 1):
        t_poly[idx] = Fraction(idx - 3, 4)
    p_poly = [Fraction(0)] * (d_t + 1)
    p_poly[0] = Fraction(-1)
    for k in range(1, d_t + 1):
        s = (Fraction(3) if k == 1 else Fraction(0)) - 3 * t_poly[k]
        for m in range(1, k):
            s += (k - 1) * p_poly[m] * p_poly[k - m]
        for m in range(q_t, k):
            s += 6 * t_poly[m] * p_poly[k - m]
        p_poly[k] = s / (2 * k - 1)
    u_poly = [t_poly[k] - p_poly[k] for k in range(d_t + 1)]
    g_poly = [Fraction(1 if k == 0 else 0) + (k + 1) * p_poly[k] for k in range(d_t + 1)]

    # Check 3(1+2C) V == C(G - G_C) + G_C(P - C) mod t^{d_t+1} where U = [-C - 2V]_{<=d_t}
    v_poly = [(-c_ser[k] - u_poly[k]) / 2 for k in range(d_t + 1)]
    eq2_ok = True
    for k in range(d_t + 1):
        lhs = Fraction(0)
        for i in range(k + 1):
            mult_i = (Fraction(1 if i == 0 else 0) + 2 * c_ser[i]) * 3
            lhs += mult_i * v_poly[k - i]
        rhs = Fraction(0)
        for i in range(k + 1):
            rhs += c_ser[i] * (g_poly[k - i] - gc_ser[k - i]) + gc_ser[i] * (p_poly[k - i] - c_ser[k - i])
        if lhs != rhs:
            eq2_ok = False

    # Check full-degree identity 3U(U-1) - (2PG + 3t) == Eq1(P, T) for arbitrary P, T
    id_ok = True
    for k in range(2 * d_t + 1):
        u_u1 = Fraction(0)
        pg_term = Fraction(0)
        eq1_k = Fraction(0)
        for i in range(k + 1):
            ui = u_poly[i] if i <= d_t else Fraction(0)
            uj = u_poly[k - i] if k - i <= d_t else Fraction(0)
            pi = p_poly[i] if i <= d_t else Fraction(0)
            pj = p_poly[k - i] if k - i <= d_t else Fraction(0)
            gj = g_poly[k - i] if k - i <= d_t else Fraction(0)
            ti = t_poly[i] if i <= d_t else Fraction(0)
            tj = t_poly[k - i] if k - i <= d_t else Fraction(0)
            u_u1 += 3 * ui * uj
            pg_term += 2 * pi * gj
            eq1_k += (1 - k) * pi * pj - 6 * ti * pj + 3 * ti * tj
        if k <= d_t:
            u_u1 -= 3 * u_poly[k]
            eq1_k += p_poly[k] - 3 * t_poly[k]
        if k == 1:
            pg_term += 3
            eq1_k -= 3
        if u_u1 - pg_term != eq1_k:
            id_ok = False

    u10 = gauss_upper_bound_u(10, 19)
    u14 = gauss_upper_bound_u(14, 27)
    u16 = gauss_upper_bound_u(16, 31)
    u18 = gauss_upper_bound_u(18, 35)

    # Verify q=16 lower bound r > 43 and h=5,6 quadratic valuations + Eq(4) + d=2q critical checks
    q16 = 16
    d16 = 31
    max_k = 39
    c16 = [Fraction(0)] * (max_k + 1)
    c16[0] = Fraction(-1)
    for k in range(1, max_k + 1):
        s = Fraction(3) if k == 1 else Fraction(0)
        for i in range(1, k):
            s += (k - 1) * c16[i] * c16[k - i]
        c16[k] = s / (2 * k - 1)
    a16 = {}
    for j in range(q16, d16 + 1):
        col = [Fraction(0)] * (max_k + 1)
        for k in range(j, max_k + 1):
            s = (Fraction(-3) if k == j else Fraction(0)) + (6 * c16[k - j] if j < k else Fraction(0))
            for m in range(j, k):
                s += 2 * (k - 1) * col[m] * c16[k - m]
            col[k] = s / (2 * k - 1)
        a16[j] = col
    q_quad = {}
    for a_i in range(q16, q16 + 7):
        for b_i in range(a_i, q16 + 7):
            qcol = [Fraction(0)] * (max_k + 1)
            for k in range(a_i + b_i, max_k + 1):
                s = Fraction(0)
                for m in range(a_i + b_i, k):
                    s += 2 * (k - 1) * c16[k - m] * qcol[m]
                qa = Fraction(0)
                for m in range(a_i, k - b_i + 1):
                    qa += a16[a_i][m] * a16[b_i][k - m]
                if a_i != b_i:
                    for m in range(b_i, k - a_i + 1):
                        qa += a16[b_i][m] * a16[a_i][k - m]
                s += (k - 1) * qa
                if a_i == b_i:
                    if k - a_i >= a_i:
                        s += 6 * a16[a_i][k - a_i]
                    if k == 2 * a_i:
                        s -= 3
                else:
                    if k - a_i >= b_i:
                        s += 6 * a16[b_i][k - a_i]
                    if k - b_i >= a_i:
                        s += 6 * a16[a_i][k - b_i]
                    if k == a_i + b_i:
                        s -= 6
                qcol[k] = s / (2 * k - 1)
            q_quad[(a_i, b_i)] = qcol

    eq4_ok = True
    for i_off in range(4):
        aa = q16 + i_off
        f_diag = Fraction(-6 * (aa + 1), (2 * aa - 1) * (4 * aa - 1))
        if q_quad[(aa, aa)][2 * aa] != f_diag:
            eq4_ok = False
    for i_off in range(7):
        for j_off in range(i_off + 1, 7 - i_off):
            aa, bb = q16 + i_off, q16 + j_off
            f_mix = Fraction(-6 * (4 * aa * bb + aa + bb - 2), (2 * aa - 1) * (2 * bb - 1) * (2 * aa + 2 * bb - 1))
            if q_quad[(aa, bb)][aa + bb] != f_mix:
                eq4_ok = False

    h56_ok = (
        v2_frac(q_quad[(16, 21)][37]) == 1
        and v2_frac(q_quad[(17, 20)][37]) == 1
        and v2_frac(q_quad[(16, 22)][38]) == 3
        and v2_frac(q_quad[(18, 20)][38]) == 3
        and v2_frac(q_quad[(17, 21)][38]) >= 2
        and v2_frac(q_quad[(19, 19)][38]) >= 3
        and v2_frac(a16[22][22]) == 0
    )
    e16 = 4
    lower_16 = 19 + 6 * e16  # 43 > 34 = u16
    bounds_ok = (
        u10 == Fraction(67, 4)
        and u14 == Fraction(91, 4)
        and u16 == Fraction(34, 1)
        and u18 == Fraction(38, 1)
        and lower_16 == 43
        and u16 < lower_16
    )
    return gc_ok and eq2_ok and id_ok and eq4_ok and h56_ok and bounds_ok, int(u16), lower_16


def verify_12_branch_ranks(max_q=14):
    specs = [
        (4, 37, (30, 35), 3),
        (6, 31, (2, 11), 3),
        (8, 43, (32, 36), 3),
        (10, 71, (17, 50), 4),
        (12, 47, (19, 31), 4),
        (14, 61, (27, 50), 4),
    ]
    summary = []
    for q_val, p_mod, gs, deg_n in specs:
        if q_val > max_q:
            continue
        d_val = 2 * q_val - 1
        c_arr = [0] * (2 * d_val + 1)
        c_arr[0] = p_mod - 1
        for k in range(1, 2 * d_val + 1):
            s = 3 if k == 1 else 0
            for i in range(1, k):
                s = (s + (k - 1) * c_arr[i] * c_arr[k - i]) % p_mod
            c_arr[k] = (s * pow(2 * k - 1, p_mod - 2, p_mod)) % p_mod
        a_mat = [[0] * (d_val + 1) for _ in range(2 * d_val + 1)]
        for j in range(q_val, d_val + 1):
            for k in range(j, 2 * d_val + 1):
                s = (-3 if k == j else 0) + (6 * c_arr[k - j] if j < k else 0)
                acc = 0
                for m in range(j, k):
                    acc += a_mat[m][j] * c_arr[k - m]
                s = (s + 2 * (k - 1) * acc) % p_mod
                a_mat[k][j] = (s * pow(2 * k - 1, p_mod - 2, p_mod)) % p_mod

        nvars = q_val - 1
        mons_n = list(combinations_with_replacement(range(nvars), deg_n))
        ncols = len(mons_n)
        mon_idx = {m_t: idx for idx, m_t in enumerate(mons_n)}
        mons_n2 = list(combinations_with_replacement(range(nvars), deg_n - 2))
        q_pairs = [(u_i, v_i) for u_i in range(nvars) for v_i in range(u_i, nvars)]
        lift_map = [[mon_idx[tuple(sorted(m_t + qp))] for qp in q_pairs] for m_t in mons_n2]

        fmt = f"<{ncols}H"
        nbytes = ncols * 2
        pack = struct.pack
        unpack = struct.unpack
        max_ops = 65535 // ((p_mod - 1) * (p_mod - 1) + p_mod)

        if gs[0] == gs[1] or p_mod <= 2 * d_val:
            return False, []
        for g_root in gs:
            if ((1 - 2 * d_val) * g_root * g_root - 6 * g_root + 3) % p_mod != 0:
                return False, []
            alpha = ((2 - 2 * d_val) * g_root - 3) % p_mod
            denom1 = (3 * (g_root - 1) - alpha * a_mat[d_val - 1][d_val - 1]) % p_mod
            denom2 = (g_root - a_mat[d_val][d_val]) % p_mod
            if denom1 == 0 or denom2 == 0:
                return False, []
            inv1 = pow(denom1, p_mod - 2, p_mod)
            inv2 = pow(denom2, p_mod - 2, p_mod)
            y_dm1 = [(alpha * c_arr[d_val - 1] * inv1) % p_mod] + [
                (alpha * a_mat[d_val - 1][j] * inv1) % p_mod for j in range(q_val, d_val - 1)
            ]
            y_d = [((c_arr[d_val] + a_mat[d_val][d_val - 1] * y_dm1[0]) * inv2) % p_mod] + [
                ((a_mat[d_val][j] + a_mat[d_val][d_val - 1] * y_dm1[idx]) * inv2) % p_mod
                for idx, j in enumerate(range(q_val, d_val - 1), 1)
            ]

            p_lin = [[0] * nvars for _ in range(d_val + 1)]
            t_lin = [[0] * nvars for _ in range(d_val + 1)]
            for i in range(d_val + 1):
                p_lin[i][0] = c_arr[i]
                for idx, j in enumerate(range(q_val, d_val - 1), 1):
                    if j <= i:
                        p_lin[i][idx] = a_mat[i][j]
                if d_val - 1 <= i:
                    c1 = a_mat[i][d_val - 1]
                    for u_i in range(nvars):
                        p_lin[i][u_i] = (p_lin[i][u_i] + c1 * y_dm1[u_i]) % p_mod
                if d_val <= i:
                    c2 = a_mat[i][d_val]
                    for u_i in range(nvars):
                        p_lin[i][u_i] = (p_lin[i][u_i] + c2 * y_d[u_i]) % p_mod
            for idx, j in enumerate(range(q_val, d_val - 1), 1):
                t_lin[j][idx] = 1
            t_lin[d_val - 1] = y_dm1[:]
            t_lin[d_val] = y_d[:]

            qvecs = []
            for k in range(d_val + 1, 2 * d_val - 1):
                qvec = [0] * len(q_pairs)
                ck = (1 - k) % p_mod
                for i in range(k - d_val, d_val + 1):
                    j = k - i
                    pi, pj = p_lin[i], p_lin[j]
                    ti, tj = t_lin[i], t_lin[j]
                    p_idx = 0
                    for u_i in range(nvars):
                        qvec[p_idx] = (
                            qvec[p_idx] + ck * pi[u_i] * pj[u_i] - 6 * ti[u_i] * pj[u_i] + 3 * ti[u_i] * tj[u_i]
                        ) % p_mod
                        p_idx += 1
                        for v_i in range(u_i + 1, nvars):
                            val = (
                                ck * (pi[u_i] * pj[v_i] + pi[v_i] * pj[u_i])
                                - 6 * (ti[u_i] * pj[v_i] + ti[v_i] * pj[u_i])
                                + 3 * (ti[u_i] * tj[v_i] + ti[v_i] * tj[u_i])
                            )
                            qvec[p_idx] = (qvec[p_idx] + val) % p_mod
                            p_idx += 1
                qvecs.append([(qi, qv) for qi, qv in enumerate(qvec) if qv != 0])

            pivots = [0] * ncols
            rank = 0
            for rmap in lift_map:
                for nz_q in qvecs:
                    arr = [0] * ncols
                    for qi, qv in nz_q:
                        col_c = rmap[qi]
                        arr[col_c] = (arr[col_c] + qv) % p_mod
                    x_row = int.from_bytes(pack(fmt, *arr), "little")
                    ops = 0
                    while x_row:
                        col_c = (x_row.bit_length() - 1) >> 4
                        lv = ((x_row >> (col_c << 4)) & 0xFFFF) % p_mod
                        if lv == 0:
                            x_row &= ~(0xFFFF << (col_c << 4))
                            continue
                        prow = pivots[col_c]
                        if prow:
                            x_row += (p_mod - lv) * prow
                            x_row &= ~(0xFFFF << (col_c << 4))
                            ops += 1
                            if ops >= max_ops:
                                arr2 = [v % p_mod for v in unpack(fmt, x_row.to_bytes(nbytes, "little"))]
                                x_row = int.from_bytes(pack(fmt, *arr2), "little")
                                ops = 0
                        else:
                            inv_lv = pow(lv, p_mod - 2, p_mod)
                            arr2 = [(v * inv_lv) % p_mod for v in unpack(fmt, x_row.to_bytes(nbytes, "little"))]
                            pivots[col_c] = int.from_bytes(pack(fmt, *arr2), "little")
                            rank += 1
                            break
                    if rank == ncols:
                        break
                if rank == ncols:
                    break
            if rank != ncols:
                return False, summary
            summary.append((q_val, g_root, rank, ncols))
    return True, summary


def verify_critical_trinomial_binomial():
    # 1. Section 3 critical line d = 2q (q=6, 8, 12, 16) extra divisibilities at k = d + 2
    crit_ok = True
    for q_v in (6, 8, 12, 16):
        d_v = 2 * q_v
        max_k = d_v + 4
        c_s = [Fraction(0)] * (max_k + 1)
        c_s[0] = Fraction(-1)
        for k in range(1, max_k + 1):
            s = Fraction(3) if k == 1 else Fraction(0)
            for i in range(1, k):
                s += (k - 1) * c_s[i] * c_s[k - i]
            c_s[k] = s / (2 * k - 1)

        def lin_a(deg_y):
            col = [Fraction(0)] * (max_k + 1)
            for k in range(deg_y, max_k + 1):
                rhs = (Fraction(-3) if k == deg_y else Fraction(0)) + (6 * c_s[k - deg_y] if deg_y < k else Fraction(0))
                for m in range(deg_y, k):
                    rhs += 2 * (k - 1) * col[m] * c_s[k - m]
                col[k] = rhs / (2 * k - 1)
            return col

        ad = lin_a(d_v)
        aq = lin_a(q_v)
        aq1 = lin_a(q_v + 1)
        hq = [Fraction(0)] * (max_k + 1)
        h01 = [Fraction(0)] * (max_k + 1)
        for k in range(2 * q_v, max_k + 1):
            rhs_q = Fraction(-3) if k == 2 * q_v else Fraction(0)
            if k - q_v >= q_v:
                rhs_q += 6 * aq[k - q_v]
            for m in range(q_v, k - q_v + 1):
                rhs_q += (k - 1) * aq[m] * aq[k - m]
            for m in range(2 * q_v, k):
                rhs_q += 2 * (k - 1) * c_s[k - m] * hq[m]
            hq[k] = rhs_q / (2 * k - 1)
        for k in range(2 * q_v + 1, max_k + 1):
            rhs_m = Fraction(-6) if k == 2 * q_v + 1 else Fraction(0)
            if k - q_v >= q_v + 1:
                rhs_m += 6 * aq1[k - q_v]
            if k - q_v - 1 >= q_v:
                rhs_m += 6 * aq[k - q_v - 1]
            for m in range(q_v, k - q_v):
                rhs_m += (k - 1) * aq[m] * aq1[k - m]
            for m in range(q_v + 1, k - q_v + 1):
                rhs_m += (k - 1) * aq1[m] * aq[k - m]
            for m in range(2 * q_v + 1, k):
                rhs_m += 2 * (k - 1) * c_s[k - m] * h01[m]
            h01[k] = rhs_m / (2 * k - 1)
        num_formula = -36 * (16 * (q_v ** 4) + 56 * (q_v ** 3) + 80 * (q_v ** 2) + 16 * q_v - 3)
        den_formula = (2 * q_v - 1) * (2 * q_v + 1) * (2 * q_v + 3) * (4 * q_v + 1) * (4 * q_v + 3)
        if v2_frac(ad[d_v + 2]) < 3 or v2_frac(hq[d_v + 2]) < 3 or h01[d_v + 2] != Fraction(num_formula, den_formula):
            crit_ok = False

    # 2. Section 4 odd trinomial d=95 top-8 model + Eq(10) d=1 vs d=3 mod 4 dichotomy
    d95 = 95
    h95 = Fraction(9)
    m95 = 3 * h95 * (h95 - 1)
    u1_95 = 3 * (h95 - 1) / (m95 - 1)
    c_star = h95 * ((3 - 2 * d95) * u1_95 * u1_95 - 6 * u1_95 + 3) / (4 * d95)
    delta95 = Fraction(5, 2)
    c95 = c_star + delta95 * (m95 - 2) / (-2 * d95)
    a_seq = [Fraction(1), Fraction(1), c95] + [Fraction(0)] * 6
    u_seq = [Fraction(1) / h95]
    for i in range(1, 8):
        rhs = Fraction(0)
        for j in range(1, i):
            rhs += (1 - 2 * d95 + i) * u_seq[j] * u_seq[i - j]
        for j in range(1, i + 1):
            rhs -= 6 * a_seq[j] * u_seq[i - j]
        for j in range(i + 1):
            rhs += 3 * a_seq[j] * a_seq[i - j]
        u_seq.append(rhs * h95 / (2 * (m95 - i)))
    vals_95 = [v2_frac(u_seq[i]) for i in range(2, 8)]
    # Substitute back into Eq(1) top 8 rows t^{190} .. t^{183}
    res_95_ok = True
    for i in range(8):
        k_deg = 2 * d95 - i
        row_val = Fraction(0)
        for j in range(i + 1):
            row_val += (1 - k_deg) * u_seq[j] * u_seq[i - j] - 6 * a_seq[j] * u_seq[i - j] + 3 * a_seq[j] * a_seq[i - j]
        if row_val != 0:
            res_95_ok = False
    # Also check d=53 (d == 1 mod 4), h=7: if t0 > -1 (e.g. delta = 1), v2(u3) == -1 and when g=-2, v2(u6) < -4
    d53 = 53
    h53 = Fraction(7)
    m53 = 3 * h53 * (h53 - 1)  # 126, v2(M-6)=v2(120)=3 > 1
    u1_53 = 3 * (h53 - 1) / (m53 - 1)
    cs_53 = h53 * ((3 - 2 * d53) * u1_53 * u1_53 - 6 * u1_53 + 3) / (4 * d53)
    del_53 = Fraction(1)
    c53 = cs_53 + del_53 * (m53 - 2) / (-2 * d53)
    u3_53 = ((1 - 2 * d53) * u1_53 * c53 + ((4 - 2 * d53) * u1_53 - 3) * del_53) * h53 / (m53 - 3)
    tri_ok = (
        vals_95 == [-2, -1, -2, -3, -3, -5]
        and res_95_ok
        and v2_frac(u3_53) == -1
        and v2_frac(m53 - 6) == 3
    )

    # 3. Section 5 binomial low-end recursion, F_4 binary tree Eq(11), and square-degree cross-ratio
    # Verify rational H_n recursion against original Eq(1) up to n=16
    e_val = Fraction(3, 5)
    d_low = {2: Fraction(1, 3), 3: Fraction(2, 7), 4: Fraction(4, 9)}
    b_ser = [Fraction(0)] * 17
    b_ser[1] = Fraction(1, 2)
    for k, dv in d_low.items():
        b_ser[k] = dv
    pb_ser = [Fraction(0)] * 17
    pb_ser[0] = Fraction(-1)
    for n in range(1, 17):
        s = (Fraction(3) * e_val if n == 1 else Fraction(0)) - 3 * b_ser[n]
        for i in range(1, n):
            s += (n - 1) * pb_ser[i] * pb_ser[n - i]
        for i in range(1, n):
            s += 6 * b_ser[i] * pb_ser[n - i]
        for i in range(1, n):
            s -= 3 * b_ser[i] * b_ser[n - i]
        pb_ser[n] = s / (2 * n - 1)
    h_rec = [Fraction(0)] * 17
    h_rec[1] = 3 * e_val - Fraction(3, 2)
    h_rec[2] = 3 * e_val * e_val - 1 - d_low.get(2, Fraction(0))
    for n in range(3, 17):
        dn = d_low.get(n, Fraction(0))
        dnm1 = d_low.get(n - 1, Fraction(0))
        rhs = (6 * e_val * (n - 1) - 3 * (n - 2)) * h_rec[n - 1] + (18 * e_val - 12) * dnm1 - 3 * dn
        for i in range(2, n - 1):
            di = d_low.get(i, Fraction(0))
            dni = d_low.get(n - i, Fraction(0))
            rhs += 6 * di * h_rec[n - i] - 3 * di * dni + (n - 1) * h_rec[i] * h_rec[n - i]
        h_rec[n] = rhs / (2 * n - 1)
    h_rec_ok = all(h_rec[n] == pb_ser[n] and (n < 2 or v2_frac(h_rec[n]) >= 0) for n in range(1, 17))

    # F_4 arithmetic: 0, 1, omega=2, omega^2=3 (x^2 + x + 1 = 0 over F_2)
    def f4_mul(x, y):
        res = 0
        for b_i in range(2):
            if (y >> b_i) & 1:
                res ^= x << b_i
        if res & 4:
            res ^= 7
        return res

    # Verify Eq(11) over F_4 against reduced H_n recursion for l=2, eps=0, d_2=omega=2
    eps_f4 = 0
    d_f4 = [0] * 33
    d_f4[2] = 2  # omega
    h_f4 = [0] * 33
    h_f4[2] = 1 ^ f4_mul(eps_f4, eps_f4) ^ d_f4[2]
    for n in range(3, 33):
        val = (h_f4[n - 1] if (n & 1) else 0) ^ d_f4[n]
        for i in range(2, n - 1):
            val ^= f4_mul(d_f4[i], d_f4[n - i])
            if not (n & 1):
                val ^= f4_mul(h_f4[i], h_f4[n - i])
        h_f4[n] = val
    w_f4 = [0] * 33
    w_f4[2] = 1 ^ f4_mul(eps_f4, eps_f4)
    w_f4[3] = w_f4[2] ^ d_f4[2]
    for m in range(2, 16):
        w_f4[2 * m] = f4_mul(w_f4[m], w_f4[m])
        w_f4[2 * m + 1] = f4_mul(w_f4[m], w_f4[m]) ^ d_f4[2 * m]
    tree_ok = all((h_f4[n] == (w_f4[n] ^ d_f4[n])) and (h_f4[n] != 0) for n in range(2, 32))

    # Verify binomial top (c=0) cross-ratio v2(u2*u4/u3^2) < -2 across s=2..6 both branches h = 1 +- 2s
    cr_ok = True
    for s_idx in range(2, 7):
        d_sq = 6 * s_idx * s_idx - 1
        for sgn in (-1, 1):
            h_b = Fraction(1 + sgn * 2 * s_idx)
            m_b = 3 * h_b * (h_b - 1)
            a_b = [Fraction(1), Fraction(1), Fraction(0), Fraction(0), Fraction(0)]
            u_b = [Fraction(1) / h_b]
            for i in range(1, 5):
                rhs = Fraction(0)
                for j in range(1, i):
                    rhs += (1 - 2 * d_sq + i) * u_b[j] * u_b[i - j]
                for j in range(1, i + 1):
                    rhs -= 6 * a_b[j] * u_b[i - j]
                for j in range(i + 1):
                    rhs += 3 * a_b[j] * a_b[i - j]
                u_b.append(rhs * h_b / (2 * (m_b - i)))
            if u_b[2] == 0 or u_b[3] == 0 or u_b[4] == 0:
                cr_ok = False
            elif v2_frac(u_b[2] * u_b[4] / (u_b[3] * u_b[3])) >= -2:
                cr_ok = False

    return crit_ok and tri_ok and h_rec_ok and tree_ok and cr_ok, vals_95


# END CORE


def check_ast_and_hygiene(src_bytes):
    if src_bytes.startswith(b"\xef\xbb\xbf"):
        return False, "BOM"
    if b"\r" in src_bytes:
        return False, "CR/CRLF"
    max_line = max(len(line) for line in src_bytes.split(b"\n"))
    if max_line > 240:
        return False, f"line_len={max_line}"
    src_text = src_bytes.decode("utf-8")
    tree = ast.parse(src_text)
    for node in ast.walk(tree):
        if isinstance(node, ast.Assert):
            return False, "Assert"
        if isinstance(node, ast.Attribute) and node.attr == "bit_count":
            return False, "bit_count"
        if hasattr(ast, "Match") and isinstance(node, getattr(ast, "Match")):
            return False, "Match"
        if isinstance(node, ast.Constant) and type(node.value).__name__ == "flo" + "at":
            return False, "flt_const"
        if isinstance(node, ast.Name) and node.id == "flo" + "at":
            return False, "flt_name"
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow):
            if isinstance(node.right, ast.UnaryOp) and isinstance(node.right.op, ast.USub):
                return False, "neg_pow"
    return True, f"max_line={max_line}B"


def run_mutations(src_text):
    mutations = [
        (
            ('if p > k_off:\n     ', '           cnt += 1'),
            'if p >= k_off:\n                cnt += 1',
            lambda ns: ns["verify_finite_patch_and_lows"]()[4] is True,
        ),
        (
            ('if cnt == r_need - 1 and', ' rem > 1 and p >= k_off:'),
            'if cnt == r_need - 2 and rem > 1 and p >= k_off:',
            lambda ns: ns["verify_finite_patch_and_lows"]()[4] is True,
        ),
        (
            ('while (num & 1) == 0:\n      ', '  num >>= 1\n        cnt += 1'),
            'while (num & 1) == 0:\n        num >>= 1\n        cnt += 2',
            lambda ns: ns["verify_gauss_and_q16_clash"]()[0] is True,
        ),
        (
            ('if (cur ^ b) < cur:\n  ', '              cur ^= b'),
            'if (cur ^ b) > cur:\n                cur ^= b',
            lambda ns: ns["gf2_in_span"](3, [1, 2]) is True,
        ),
        (
            ('k_off = j - w_width + 1', ' if j >= w_width else 0'),
            'k_off = j - w_width + 2 if j >= w_width else 0',
            lambda ns: ns["sieve_mod30030"](7) == (9, [1, 2, 6931, 6932, 23101]),
        ),
        (
            ('if votes == 2 and d_disp != 0 and', ' is_smooth_over(d_disp, P6_LIST):'),
            'if votes == 1 and d_disp != 0 and is_smooth_over(d_disp, P6_LIST):',
            lambda ns: len(ns["sieve_mod30030"](6)[1]) == 22,
        ),
        (
            ('if 213 <= n <= LIMIT_52C:\n       ', '                 cands_7.append(n)'),
            'if 212 <= n <= LIMIT_52C:\n                        cands_7.append(n)',
            lambda ns: ns["verify_finite_patch_and_lows"]()[0] == 2500,
        ),
        (
            ('while (k_off + 1) ** r', '_req <= b_val + k_off:'),
            'while (k_off + 10) ** r_req <= b_val + k_off:',
            lambda ns: ns["verify_finite_patch_and_lows"]()[4] is True,
        ),
        (
            ('if p > 3 and pow(2, e_sub, p) ', '== 1 and pow(3, e_sub, p) == 1'),
            'if p > 3 and pow(2, e_sub, p) == 1 and pow(3, e_sub, p) == 2',
            lambda ns: len(ns["SevenPointCertifier"](7920).env[7920][0]) == 28,
        ),
        (
            ('return (zv * zv - ', '2 * zv + 2) % mod_p'),
            'return (zv * zv - 2 * zv + 3) % mod_p',
            lambda ns: ns["SevenPointCertifier"](7920).eval_aurif(0, 5, 10007) == 17,
        ),
        (
            ('if cnt_e >= 3:\n         ', '       return "zsig_ord"'),
            'if cnt_e >= 100:\n                return "zsig_ord"',
            lambda ns: ns["SevenPointCertifier"](7920).certify(1, 1, 5) == "zsig_ord",
        ),
        (
            ('if v1 == 0 and k6 < 5:', '\n                v1 = 1'),
            'if v1 == 0 and k6 <= 5:\n                v1 = 1',
            lambda ns: ns["SevenPointCertifier"](7920).certify(1033, 97, 5) is None,
        ),
        (
            ('if k6 <= 5 and (pow(2, a_exp, 5) ', '* pow(3, b_exp, 5) + 6) % 5 != 0:'),
            'if k6 < 5 and (pow(2, a_exp, 5) * pow(3, b_exp, 5) + 6) % 5 != 0:',
            lambda ns: ns["SevenPointCertifier"](7920).certify(103, 1027, 5) == "tri_m6",
        ),
        (
            ('if g_ok >', '= 3:\n                return "tri_m8"'),
            'if g_ok >= 5:\n                return "tri_m8"',
            lambda ns: ns["SevenPointCertifier"](7920).certify(9, 7665, 5) == "tri_m8",
        ),
        (
            ('if good_f >= 3:\n        ', '        return "four_fac"'),
            'if good_f >= 5:\n                return "four_fac"',
            lambda ns: ns["SevenPointCertifier"](7920).certify(133, 457, 5) == "four_fac",
        ),
        (
            ('g5 = pow(5', ', 12, l40)'),
            'g5 = pow(5, 6, l40)',
            lambda ns: ns["verify_40pt_and_palette"]()[0] == 660,
        ),
        (
            ('coset = {((r_cls + 29) * h_', 'el) % l40 for h_el in sub_h}'),
            'coset = {((r_cls + 27) * h_el) % l40 for h_el in sub_h}',
            lambda ns: ns["verify_40pt_and_palette"]()[2] is True,
        ),
        (
            ('if n >', '= 1052:'),
            'if n >= 1:',
            lambda ns: ns["verify_40pt_and_palette"]()[1] == [6, 6, 4, 8, 3, 5, 2, 6],
        ),
        (
            ('64 * h_v != d_', 'v * (s_v ** 12)'),
            '32 * h_v != d_v * (s_v ** 12)',
            lambda ns: ns["verify_40pt_and_palette"]()[2] is True,
        ),
        (
            ('slope = max(Fraction(0), Fraction(j_', 'max - 1, 4), Fraction(j_max - 3, 2))'),
            'slope = max(Fraction(0), Fraction(j_max - 1, 2), Fraction(j_max - 3, 2))',
            lambda ns: ns["gauss_upper_bound_u"](10, 19) == Fraction(67, 4),
        ),
        (
            ('return d_val * slope +', ' Fraction(1 + j_max, 2)'),
            'return d_val * slope + Fraction(1 + j_max, 4)',
            lambda ns: ns["gauss_upper_bound_u"](16, 31) == Fraction(34, 1),
        ),
        (
            ('mult_i = (Fraction(1 if i == ', '0 else 0) + 2 * c_ser[i]) * 3'),
            'mult_i = (Fraction(1 if i == 0 else 0) + 4 * c_ser[i]) * 3',
            lambda ns: ns["verify_gauss_and_q16_clash"]()[0] is True,
        ),
        (
            ('f_diag = Fraction(-6 * (aa + 1', '), (2 * aa - 1) * (4 * aa - 1))'),
            'f_diag = Fraction(-6 * (aa + 2), (2 * aa - 1) * (4 * aa - 1))',
            lambda ns: ns["verify_gauss_and_q16_clash"]()[0] is True,
        ),
        (
            ('lower_16 = ', '19 + 6 * e16'),
            'lower_16 = 19 + 2 * e16',
            lambda ns: ns["verify_gauss_and_q16_clash"]()[0] is True,
        ),
        (
            ('if ((1 - 2 * d_val) * g_root * g_root - ', '6 * g_root + 3) % p_mod != 0:'),
            'if ((1 - 2 * d_val) * g_root * g_root + 6 * g_root + 3) % p_mod != 0:',
            lambda ns: ns["verify_12_branch_ranks"](4)[0] is True,
        ),
        (
            ('mons_n2 = list(combinations_with_replacement(range(nv', 'ars), deg_n - 2))'),
            'mons_n2 = [(0,)]',
            lambda ns: ns["verify_12_branch_ranks"](6)[0] is True,
        ),
        (
            ('for k in range(d_val + 1, ', '2 * d_val - 1):'),
            'for k in range(d_val + 1, d_val + 2):',
            lambda ns: ns["verify_12_branch_ranks"](4)[0] is True,
        ),
        (
            ('rank +', '= 1\n                            break'),
            'rank += 0\n                            break',
            lambda ns: ns["verify_12_branch_ranks"](4)[0] is True,
        ),
        (
            ('num_formula = -36 * (16 * (q_v ** 4) + 56 * ', '(q_v ** 3) + 80 * (q_v ** 2) + 16 * q_v - 3)'),
            'num_formula = -36 * (16 * (q_v ** 4) + 56 * (q_v ** 3) + 80 * (q_v ** 2) + 16 * q_v + 3)',
            lambda ns: ns["verify_critical_trinomial_binomial"]()[0] is True,
        ),
        (
            ('u_seq.append(rhs * h', '95 / (2 * (m95 - i)))'),
            'u_seq.append(rhs * h95 / (m95 - i))',
            lambda ns: ns["verify_critical_trinomial_binomial"]()[0] is True,
        ),
        (
            ('w_f4[3] = w_f4[2', '] ^ d_f4[2]'),
            'w_f4[3] = w_f4[2] ^ 1',
            lambda ns: ns["verify_critical_trinomial_binomial"]()[0] is True,
        ),
        (
            ('elif v2_frac(u_b[2] * u_b[4]', ' / (u_b[3] * u_b[3])) >= -2:'),
            'elif v2_frac(u_b[2] * u_b[4] / (u_b[3] * u_b[3])) <= -2:',
            lambda ns: ns["verify_critical_trinomial_binomial"]()[0] is True,
        ),
    ]
    core_part = src_text.split("# END" + " CORE")[0]
    killed = 0
    for idx, ((old_a, old_b), new_s, probe) in enumerate(mutations, 1):
        old_s = old_a + old_b
        if src_text.count(old_s) != 1 or core_part.count(old_s) != 1:
            return killed, len(mutations), f"anchor_fail_{idx}"
        mut_core = core_part.replace(old_s, new_s, 1)
        ns = {}
        try:
            exec(compile(mut_core, f"<mut_{idx}>", "exec"), ns)
            survived = bool(probe(ns))
        except Exception:
            return killed, len(mutations), f"mut_exception_{idx}"
        if survived:
            return killed, len(mutations), f"mut_survived_{idx}"
        killed += 1
    return killed, len(mutations), "ALL_KILLED"


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")

    self_path = Path(__file__).resolve()
    src_bytes = self_path.read_bytes()
    hyg_ok, hyg_msg = check_ast_and_hygiene(src_bytes)
    if not hyg_ok:
        sys.stderr.write(f"HYGIENE_FAIL: {hyg_msg}\n")
        sys.exit(1)

    raw6, comp6 = sieve_mod30030(6)
    raw7, comp7 = sieve_mod30030(7)
    exp_comp6 = [
        1, 2, 3, 2731, 4291, 4621, 6931, 6932, 6933, 7021, 7351,
        9661, 9751, 11221, 13951, 16591, 16681, 20881, 23101, 23102, 23611, 25831,
    ]
    if (raw6, comp6) != (46, exp_comp6) or (raw7, comp7) != (9, [1, 2, 6931, 6932, 23101]):
        sys.stderr.write("MOD30030_FAIL\n")
        sys.exit(1)

    n7, mk7, n6, mk6, low_ok = verify_finite_patch_and_lows()
    if (n7, mk7, n6, mk6, low_ok) != (2500, 2, 2499, 3, True):
        sys.stderr.write("FINITE_PATCH_FAIL\n")
        sys.exit(1)

    entries, rems, stats = verify_7pt_phase_tree(comp7)
    if (
        entries != [13200, 13200, 7260, 7260, 13860]
        or rems != [[70, 6, 0, 0, 0], [8, 0, 0, 0, 0], [0, 0, 0, 0, 0]]
    ):
        sys.stderr.write(f"PHASE_TREE_FAIL: {entries} {rems}\n")
        sys.exit(1)

    h_ord, c40, ok40 = verify_40pt_and_palette()
    if h_ord != 660 or c40 != [6, 6, 4, 8, 3, 5, 2, 6] or not ok40:
        sys.stderr.write("40PT_PALETTE_FAIL\n")
        sys.exit(1)

    g_ok, u16, l16 = verify_gauss_and_q16_clash()
    if not g_ok or (u16, l16) != (34, 43):
        sys.stderr.write("GAUSS_Q16_FAIL\n")
        sys.exit(1)

    rk_ok, rk_sum = verify_12_branch_ranks()
    if not rk_ok or len(rk_sum) != 12:
        sys.stderr.write("RANK12_FAIL\n")
        sys.exit(1)

    ctb_ok, vals95 = verify_critical_trinomial_binomial()
    if not ctb_ok or vals95 != [-2, -1, -2, -3, -3, -5]:
        sys.stderr.write("TRINOM_BINOM_FAIL\n")
        sys.exit(1)

    killed, total_m, mut_msg = run_mutations(src_bytes.decode("utf-8"))
    if killed != total_m or total_m < 25:
        sys.stderr.write(f"MUTATION_FAIL: {killed}/{total_m} {mut_msg}\n")
        sys.exit(1)

    src_sha = hashlib.sha256(src_bytes).hexdigest()
    print("e889_jc2_audit2 CLEAN-ROOM VERIFIER: ALL CHECKS PASSED")
    print(f"HYGIENE: {hyg_msg}, bytes={len(src_bytes)}, sha256={src_sha}")
    print(f"e889_7st_MOD30030: w6={raw6}->{len(comp6)}, w7={raw7}->{len(comp7)}")
    print(f"e889_7st_PATCH: cands7={n7} (max_k={mk7}), cands6={n6} (max_k={mk6}), lows_212_213_1051=OK")
    print(f"e889_7st_7PT_TREE: entry={sum(entries)} {entries} -> {rems[0]} -> {rems[1]} -> {rems[2]}")
    print(f"e889_7st_7PT_L1_STATS: {sorted(stats[0].items())}")
    print(f"e889_7st_40PT_PALETTE: |H|={h_ord}, cands={sum(c40)} {c40}, sq_24272431_pow70_30_EZ=OK")
    print(f"jc2_q16_ql_GAUSS_Q16: U(16,31)={u16} < L(16)={l16} (clash_verified=True)")
    print(f"jc2_q16_ql_RANK12: branches={len(rk_sum)}/12 full_col_rank_cols={[x[3] for x in rk_sum[::2]]}")
    print(f"jc2_q16_ql_TRINOM_BINOM: d95_vals={vals95}, crit_d2q=OK, F4_tree_and_sq_cr=OK")
    print(f"MUTATIONS: {killed}/{total_m} ({mut_msg})")


if __name__ == "__main__":
    main()
