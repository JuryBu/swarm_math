#!/usr/bin/env python3
"""clean-room independent verification suite for e889_158_aud (Targets A & B).

Target A: e889_4st-open_problems_track-erdos889-stage-4pt-40pt.md (Erdos #889 stage)
Target B: e158_b22-open_problems_track-erdos158-b22-stage.md (Erdos #158 stage)

Pure Python 3.9+ stdlib, zero float, zero assert, byte-identical under -B -S / -B -S -O.
"""

import ast
import bisect
from collections import deque
from fractions import Fraction
import hashlib
import math
import os
import sys


class CheckError(Exception):
    """Explicit verification failure raised on mathematical mismatch."""


def check(cond, msg):
    if not cond:
        raise CheckError(msg)


# BEGIN PRODUCTION CORE

def iroot_floor(x_val, deg):
    check(deg >= 1 and x_val >= 0, "invalid iroot_floor args")
    if x_val <= 1:
        return x_val
    root_lo = 1
    root_hi = 1 << ((x_val.bit_length() + deg - 1) // deg + 1)
    while root_lo + 1 < root_hi:
        mid = (root_lo + root_hi) // 2
        if mid ** deg <= x_val:
            root_lo = mid
        else:
            root_hi = mid
    check(root_lo ** deg <= x_val < (root_lo + 1) ** deg, "iroot_floor postcondition")
    return root_lo


def primes_upto(limit):
    if limit < 2:
        return []
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0] = 0
    sieve[1] = 0
    p = 2
    while p * p <= limit:
        if sieve[p]:
            start = p * p
            count = (limit - start) // p + 1
            sieve[start : limit + 1 : p] = b"\x00" * count
        p += 1
    return [idx for idx, flag in enumerate(sieve) if flag]


def poly_mul(poly_a, poly_b):
    out = [0] * (len(poly_a) + len(poly_b) - 1)
    for i, ca in enumerate(poly_a):
        for j, cb in enumerate(poly_b):
            out[i + j] += ca * cb
    return out


def hnf3_abs_det(vecs):
    rows = [[int(v[0]), int(v[1]), int(v[2])] for v in vecs if any(v)]
    piv_row = 0
    for col in range(3):
        while True:
            nz = [r for r in range(piv_row, len(rows)) if rows[r][col] != 0]
            if not nz:
                break
            best = min(nz, key=lambda r: abs(rows[r][col]))
            rows[piv_row], rows[best] = rows[best], rows[piv_row]
            if rows[piv_row][col] < 0:
                rows[piv_row] = [-x for x in rows[piv_row]]
            changed = False
            for r in range(piv_row + 1, len(rows)):
                if rows[r][col] != 0:
                    q = rows[r][col] // rows[piv_row][col]
                    for c2 in range(col, 3):
                        rows[r][c2] -= q * rows[piv_row][c2]
                    changed = True
            if not changed:
                break
        piv_row += 1
        if piv_row == len(rows):
            break
    if len(rows) < 3:
        return 0
    return abs(rows[0][0] * rows[1][1] * rows[2][2])


def four_start_crt_table(primes_seq):
    mod_cur = 30
    u_cnt = 1
    v_cnt = 0
    u_prod = 1
    inv_f_sum = Fraction(0, 1)
    out = {}
    for idx_i, p in enumerate(primes_seq, start=3):
        f_step = p - idx_i - 3
        u_next = f_step * u_cnt
        v_next = u_cnt + f_step * v_cnt
        u_cnt, v_cnt = u_next, v_next
        mod_cur *= p
        u_prod *= f_step
        inv_f_sum += Fraction(1, f_step)
        v_prod_frac = Fraction(u_prod, 1) * inv_f_sum
        check(u_cnt == u_prod and Fraction(v_cnt, 1) == v_prod_frac, "CRT prod mismatch")
        out[p] = (mod_cur, u_cnt, v_cnt)
    return out


def four_start_mod_census(primes_list):
    modulus = 1
    for p in primes_list:
        modulus *= p
    max_col = max(primes_list) + 2
    no_coll = 0
    one_pair = 0
    multi_pair = 0
    triple_cnt = 0
    for r in range(modulus):
        counts = [0] * (max_col + 1)
        for p in primes_list:
            j = (-r) % p
            col_lim = p + 2
            while j <= col_lim:
                counts[j] += 1
                j += p
        mx = max(counts)
        if mx >= 3:
            triple_cnt += 1
        elif mx <= 1:
            no_coll += 1
        else:
            pairs = sum(1 for c in counts if c == 2)
            if pairs == 1:
                one_pair += 1
            else:
                multi_pair += 1
    return (no_coll, one_pair, multi_pair, triple_cnt)


def four_start_collision_ledger(primes_list):
    states = [(0, 1, ())]
    mod_cur = 1
    ledger = {}
    prefix = []
    for p in primes_list:
        prefix.append(p)
        if p >= 7:
            for _, _, occ in states:
                check(max(occ) < p, "occupied slot >= p")
        next_mod = mod_cur * p
        next_states = []
        coll_lifts = 0
        max_cheap_r = 0
        for r_base, _, occ in states:
            occ_set = set(occ)
            for k_lift in range(p):
                cand = r_base + k_lift * mod_cur
                j0 = (-cand) % p
                new_cols = []
                jj = j0
                while jj <= p + 2:
                    new_cols.append(jj)
                    jj += p
                hits = [c for c in new_cols if c in occ_set]
                if hits:
                    coll_lifts += 1
                    best_rad = None
                    for col_j in hits:
                        rad_acc = 1
                        val = cand + col_j
                        for q in prefix:
                            if val % q == 0:
                                rad_acc *= q
                        if best_rad is None or rad_acc < best_rad:
                            best_rad = rad_acc
                    if best_rad > max_cheap_r:
                        max_cheap_r = best_rad
                else:
                    merged = tuple(sorted(occ_set.union(new_cols)))
                    next_states.append((cand, next_mod, merged))
        u_now = sum(1 for _, _, occ in next_states if 0 not in occ)
        v_now = len(next_states) - u_now
        ledger[p] = (coll_lifts, max_cheap_r, u_now, v_now)
        states = next_states
        mod_cur = next_mod
    return ledger


def four_start_sextic_matveev_bounds(rmax, y_val):
    f1 = [3, 0, 1]
    f2 = [3, -3, 1]
    f3 = [3, 3, 1]
    prod_poly = poly_mul(poly_mul(f1, f2), f3)
    check(prod_poly == [27, 0, 0, 0, 0, 0, 1], "z^6 + 27 identity failed")
    for z in range(8, 20):
        vals = (z * z + 3, z * z - 3 * z + 3, z * z + 3 * z + 3)
        for fv in vals:
            diff = abs(fv - z * z)
            check(0 < diff <= 4 * z, "sextic ratio bound > 4/z")
            check(1 < fv < 2 * z * z, "sextic magnitude bound failed")
            check(2 * diff < z * z, "sextic t=1 lower bound failed")
    h_val = rmax ** 5
    k_val = 27 * h_val + y_val - 1
    bk = k_val.bit_length()
    bbk = bk.bit_length()
    e_val = 1 + 5 * (k_val + 3) + 5 * bk + k_val * bbk
    j_sextic = e_val + (16 * (e_val + 8)).bit_length()
    scale_gap = (1 << (j_sextic - e_val)) * 693 - 8000 * (e_val + 8)
    check(scale_gap > 0, "monotonicity threshold W failed")
    return (h_val, k_val, e_val, j_sextic)


def scan_four_start_failures(limit_n):
    k_max = 0
    while (k_max + 2) ** 3 <= limit_n + 3 + (k_max + 1):
        k_max += 1
    x_max = limit_n + 3 + k_max
    ps = primes_upto(x_max)
    p1 = [0] * (x_max + 1)
    p2 = [0] * (x_max + 1)
    p3 = [0] * (x_max + 1)
    for p in ps:
        for mult in range(p, x_max + 1, p):
            p3[mult] = p2[mult]
            p2[mult] = p1[mult]
            p1[mult] = p
    min_left = x_max + 10
    failed = []
    for x in range(x_max, 0, -1):
        t_p = p3[x]
        if t_p > 0:
            cand_left = x - t_p - 2
            if cand_left < min_left:
                min_left = cand_left
        if x <= limit_n and min_left > x:
            failed.append(x)
    failed.reverse()
    return failed


def four_start_origin_witness(n_val):
    k_loc = 0
    while (k_loc + 2) ** 3 <= n_val + 3 + (k_loc + 1):
        k_loc += 1
    cols = []
    any_good = False
    for j in range(k_loc + 4):
        val = n_val + j
        pf = []
        d = 2
        while d * d <= val:
            if val % d == 0:
                pf.append(d)
                while val % d == 0:
                    val //= d
            d += 1
        if val > 1:
            pf.append(val)
        if len(pf) >= 3:
            third_p = pf[-3]
            cols.append((j, third_p))
            best_lag = j - 3 if j > 3 else 0
            if third_p > best_lag:
                any_good = True
    return (k_loc, cols, any_good)


def forty_primitive_bridge_audit():
    m_mod = 223092870
    l_mod = m_mod // 30
    a_cls = [1, 9699691, 38798761, 58198141]
    d_cls = [93933841, 103633531, 152131981]
    g2 = pow(2, 12, l_mod)
    g3 = pow(3, 12, l_mod)
    g5 = pow(5, 12, l_mod)
    g1_set = set()
    cur = 1
    for _ in range(660):
        g1_set.add(cur)
        cur = (cur * g5) % l_mod
    check(cur == 1 and len(g1_set) == 660, "ord_L(5^12) != 660")
    check(g2 in g1_set and g3 in g1_set, "2^12 or 3^12 outside <5^12>")

    for r in a_cls + d_cls:
        check(math.gcd(r + 29, m_mod) == 30, "gcd(r+29, M) != 30")
        check((r + 59) % 13 == 8, "r+59 mod 13 != 8")
        check((r + 59) % 17 == 9, "r+59 mod 17 != 9")

    coset_cache = {}
    p2_12 = [pow(2, e, l_mod) for e in range(12)]
    p3_12 = [pow(3, e, l_mod) for e in range(12)]
    p5_12 = [pow(5, e, l_mod) for e in range(12)]
    g1_list = sorted(g1_set)
    triples_by_r = {}
    for r in a_cls + d_cls:
        bridge_targ = ((r + 29) // 30) % l_mod
        valid = []
        for a in range(12):
            ea = (a - 1) % 12
            for b in range(12):
                eb = (b - 1) % 12
                for c in range(12):
                    ec = (c - 1) % 12
                    base = (p2_12[ea] * p3_12[eb] * p5_12[ec]) % l_mod
                    if base not in coset_cache:
                        coset_cache[base] = frozenset((base * g) % l_mod for g in g1_list)
                    if bridge_targ in coset_cache[base]:
                        valid.append((a, b, c))
        triples_by_r[r] = valid

    allowed = [(1, 1, 1), (7, 7, 7), (5, 9, 5), (11, 3, 11)]
    phase_gcds = [math.gcd(math.gcd(a - 1, b - 1), math.gcd(c - 1, 12)) for a, b, c in allowed]
    return (len(g1_set), triples_by_r, phase_gcds)


def forty_poly_eval_mod(idx, w_val, p_mod):
    if idx == 0:
        return ((w_val - 1) * (w_val - 1) + 1) % p_mod
    if idx == 1:
        return ((w_val + 1) * (w_val + 1) + 1) % p_mod
    if idx == 2:
        t1 = w_val * w_val - w_val
        return (t1 * t1 + (w_val - 2) * (w_val - 2)) % p_mod
    t2 = w_val * w_val + w_val
    return (t2 * t2 + (w_val + 2) * (w_val + 2)) % p_mod


def forty_matveev_ej(supp_primes):
    t_sz = len(supp_primes)
    rt = math.isqrt(t_sz)
    num = 7 * (30 ** (t_sz + 3)) * (t_sz ** 4) * (rt + 1)
    den = 5
    for p in supp_primes:
        bp = p.bit_length()
        if 7 * bp > 10:
            num *= 7 * bp
        else:
            num *= 10
        den *= 10
    e_forty = (num // den).bit_length()
    check((1 << e_forty) * den > num, "2^E not strictly greater")
    j_forty = e_forty + (16 * (e_forty + 8)).bit_length()
    return (t_sz, e_forty, j_forty)


def forty_upper_coset_census(s_val):
    m_mod = 223092870
    l_mod = m_mod // 30
    a_cls = [1, 9699691, 38798761, 58198141]
    gens = [pow(2, 12 * s_val, l_mod), pow(3, 12 * s_val, l_mod), pow(5, 12 * s_val, l_mod)]
    rep = {1: (0, 0, 0)}
    q_bfs = deque([1])
    while q_bfs:
        x = q_bfs.popleft()
        rx = rep[x]
        for idx, g_el in enumerate(gens):
            nxt = (x * g_el) % l_mod
            if nxt not in rep:
                nr = [rx[0], rx[1], rx[2]]
                nr[idx] += 1
                rep[nxt] = (nr[0], nr[1], nr[2])
                q_bfs.append(nxt)

    rels_set = set()
    rels_ordered = []
    for x, rx in rep.items():
        for idx, g_el in enumerate(gens):
            nxt = (x * g_el) % l_mod
            rn = rep[nxt]
            rel = (
                rx[0] + (1 if idx == 0 else 0) - rn[0],
                rx[1] + (1 if idx == 1 else 0) - rn[1],
                rx[2] + (1 if idx == 2 else 0) - rn[2],
            )
            if rel != (0, 0, 0) and rel not in rels_set:
                rels_set.add(rel)
                rels_ordered.append(rel)

    det_val = hnf3_abs_det(rels_ordered)
    check(det_val == len(rep), "kernel lattice HNF det != |G_s|")

    cand_primes = [p for p in primes_upto(1910) if p >= 7 and (p % 4) == 1]
    p_info = []
    for p in cand_primes:
        h_gens = []
        for r0, r1, r2 in rels_ordered:
            e0 = (s_val * r0) % (p - 1)
            e1 = (s_val * r1) % (p - 1)
            e2 = (s_val * r2) % (p - 1)
            val = (pow(2, e0, p) * pow(3, e1, p) * pow(5, e2, p)) % p
            if val != 1:
                h_gens.append(val)
        hp = {1}
        qp = deque([1])
        while qp:
            cur = qp.popleft()
            for hg in h_gens:
                nx = (cur * hg) % p
                if nx not in hp:
                    hp.add(nx)
                    qp.append(nx)
        coset_of = [0] * p
        cid = 0
        for z in range(1, p):
            if coset_of[z] == 0:
                cid += 1
                for h_el in hp:
                    coset_of[(z * h_el) % p] = cid
        allowed_cids = [set(), set(), set(), set()]
        for z in range(1, p):
            cz = coset_of[z]
            for fi in range(4):
                if forty_poly_eval_mod(fi, z, p) == 0:
                    allowed_cids[fi].add(cz)
        pow2_p = [pow(2, e, p) for e in range(p - 1)]
        pow3_p = [pow(3, e, p) for e in range(p - 1)]
        pow5_p = [pow(5, e, p) for e in range(p - 1)]
        p_info.append((p, coset_of, allowed_cids, pow2_p, pow3_p, pow5_p))

    p2_12s = [pow(2, 12 * e, l_mod) for e in range(s_val)]
    p3_12s = [pow(3, 12 * e, l_mod) for e in range(s_val)]
    p5_12s = [pow(5, 12 * e, l_mod) for e in range(s_val)]
    inv2_12s = [pow(x, 659, l_mod) for x in p2_12s]
    inv3_12s = [pow(x, 659, l_mod) for x in p3_12s]
    inv5_12s = [pow(x, 659, l_mod) for x in p5_12s]
    targs = [((r + 29) // 30) % l_mod for r in a_cls]

    ej_cache = {}
    compat = 0
    min_j = None
    max_j = None
    samples = {}

    for u0 in range(s_val):
        i2 = inv2_12s[u0]
        for v0 in range(s_val):
            i23 = (i2 * inv3_12s[v0]) % l_mod
            for t0 in range(s_val):
                inv12 = (i23 * inv5_12s[t0]) % l_mod
                for r_idx, r_val in enumerate(a_cls):
                    coset_target = (targs[r_idx] * inv12) % l_mod
                    if coset_target not in rep:
                        continue
                    compat += 1
                    rt0, rt1, rt2 = rep[coset_target]
                    ve0 = u0 + s_val * rt0
                    ve1 = v0 + s_val * rt1
                    ve2 = t0 + s_val * rt2
                    supps = [[2, 3, 5], [2, 3, 5], [2, 3, 5], [2, 3, 5]]
                    for p, coset_of, allowed_cids, pw2, pw3, pw5 in p_info:
                        pm1 = p - 1
                        iv = (pw2[ve0 % pm1] * pw3[ve1 % pm1] * pw5[ve2 % pm1]) % p
                        civ = coset_of[iv]
                        if civ in allowed_cids[0]:
                            supps[0].append(p)
                        if civ in allowed_cids[1]:
                            supps[1].append(p)
                        if civ in allowed_cids[2]:
                            supps[2].append(p)
                        if civ in allowed_cids[3]:
                            supps[3].append(p)
                    triples = []
                    worst_j = 0
                    for fi in range(4):
                        key = tuple(supps[fi])
                        res = ej_cache.get(key)
                        if res is None:
                            res = forty_matveev_ej(key)
                            ej_cache[key] = res
                        triples.append(res)
                        if res[2] > worst_j:
                            worst_j = res[2]
                    if min_j is None or worst_j < min_j:
                        min_j = worst_j
                    if max_j is None or worst_j > max_j:
                        max_j = worst_j
                    if (r_val, (u0, v0, t0)) in (
                        (1, (0, 0, 0)),
                        (58198141, (23, 5, 5)),
                        (58198141, (113, 17, 89)),
                    ):
                        samples[(r_val, (u0, v0, t0))] = tuple(triples)

    return (len(rep), len(rels_ordered), compat, min_j, max_j, samples)


def forty_low_strip(d_lo, d_hi):
    m_mod = 223092870
    l_mod = m_mod // 30
    a_res = [1, 9699691, 38798761, 58198141]
    lo_num = (10 ** d_lo) + 29
    hi_num = (10 ** d_hi) + 29
    w_min_12 = (lo_num + 1 + 29) // 30
    w_max_12 = hi_num // 30
    w_min = iroot_floor(w_min_12 - 1, 12) + 1 if w_min_12 > 1 else 1
    if w_min < 2:
        w_min = 2
    w_max = iroot_floor(w_max_12, 12)

    check(30 * (w_min ** 12) - 29 > (10 ** d_lo), "w_min lower bound broken")
    if w_min > 2:
        check(30 * ((w_min - 1) ** 12) - 29 <= (10 ** d_lo), "w_min not minimal")
    check(30 * (w_max ** 12) - 29 <= (10 ** d_hi), "w_max upper bound broken")
    check(30 * ((w_max + 1) ** 12) - 29 > (10 ** d_hi), "w_max not maximal")

    p2 = [1]
    while p2[-1] * 2 <= w_max:
        p2.append(p2[-1] * 2)
    p3 = [1]
    while p3[-1] * 3 <= w_max:
        p3.append(p3[-1] * 3)
    p5 = [1]
    while p5[-1] * 5 <= w_max:
        p5.append(p5[-1] * 5)

    g5 = pow(5, 12, l_mod)
    dlog5 = {}
    cur = 1
    for e in range(660):
        dlog5[cur] = e
        cur = (cur * g5) % l_mod
    check(cur == 1 and len(dlog5) == 660, "dlog5 table incomplete")

    inv_g2 = pow(pow(2, 12, l_mod), 659, l_mod)
    inv_g3 = pow(pow(3, 12, l_mod), 659, l_mod)
    targets = [((r + 29) // 30) % l_mod for r in a_res]

    p_small = primes_upto(97)
    p_odd7 = p_small[3:]
    p_ext = [p for p in primes_upto(10000) if p > 97]

    base_cnt = [0] * 40
    base_primes = [[] for _ in range(40)]
    for j in range(40):
        if j == 29:
            continue
        diff = j - 29
        for q in (2, 3, 5):
            if diff % q == 0:
                base_cnt[j] += 1
                base_primes[j].append(q)

    pow2_p = [[pow(pow(2, 12, p), u, p) for u in range(len(p2))] for p in p_odd7]
    pow3_p = [[pow(pow(3, 12, p), v, p) for v in range(len(p3))] for p in p_odd7]
    pow5_p = [[pow(pow(5, 12, p), t, p) for t in range(len(p5))] for p in p_odd7]

    j_hits = []
    for p in p_odd7:
        tab = []
        for rem in range(p):
            j_start = (29 - 30 * rem) % p
            hits = []
            jj = j_start
            while jj < 40:
                if jj != 29:
                    hits.append(jj)
                jj += p
            tab.append(tuple(hits))
        j_hits.append(tab)

    centers = [0, 0, 0, 0]
    direct4 = [0, 0, 0, 0]
    three_rem = [0, 0, 0, 0]
    ext_used = 0
    still_open = 0

    inv2_u = 1
    for u, val2 in enumerate(p2):
        inv3_uv = inv2_u
        for v, val3 in enumerate(p3):
            prod23 = val2 * val3
            if prod23 > w_max:
                break
            q_lo = (w_min + prod23 - 1) // prod23
            q_hi = w_max // prod23
            t_lo = bisect.bisect_left(p5, q_lo)
            t_hi = bisect.bisect_right(p5, q_hi)
            if t_lo < t_hi:
                uv_p = [(pow2_p[i][u] * pow3_p[i][v]) % p_odd7[i] for i in range(22)]
                for r_idx in range(4):
                    need = (targets[r_idx] * inv3_uv) % l_mod
                    t0 = dlog5[need]
                    if t0 < t_lo:
                        t_cur = t0 + ((t_lo - t0 + 659) // 660) * 660
                    else:
                        t_cur = t0
                    while t_cur < t_hi:
                        centers[r_idx] += 1
                        cnt = base_cnt[:]
                        found4 = False
                        for i in range(22):
                            rem = (uv_p[i] * pow5_p[i][t_cur]) % p_odd7[i]
                            for jj in j_hits[i][rem]:
                                col_votes = cnt[jj] + 1
                                cnt[jj] = col_votes
                                if col_votes >= 4:
                                    found4 = True
                        if found4:
                            direct4[r_idx] += 1
                        else:
                            w = prod23 * p5[t_cur]
                            m_center = 30 * (w ** 12)
                            done3 = False
                            cols3 = [jj for jj in range(40) if jj != 29 and cnt[jj] == 3]
                            if cols3:
                                col_ps = {jj: list(base_primes[jj]) for jj in cols3}
                                for i in range(22):
                                    rem = (uv_p[i] * pow5_p[i][t_cur]) % p_odd7[i]
                                    for jj in j_hits[i][rem]:
                                        if jj in col_ps:
                                            col_ps[jj].append(p_odd7[i])
                                for jj in cols3:
                                    val = m_center + (jj - 29)
                                    for q in col_ps[jj]:
                                        while val % q == 0:
                                            val //= q
                                    if val > 1:
                                        done3 = True
                                        break
                            if done3:
                                three_rem[r_idx] += 1
                            else:
                                col_all = [list(base_primes[jj]) for jj in range(40)]
                                for i in range(22):
                                    rem = (uv_p[i] * pow5_p[i][t_cur]) % p_odd7[i]
                                    for jj in j_hits[i][rem]:
                                        col_all[jj].append(p_odd7[i])
                                solved_ext = False
                                for p in p_ext:
                                    rem = pow(w % p, 12, p)
                                    jj = (29 - 30 * rem) % p
                                    while jj < 40:
                                        if jj != 29:
                                            col_all[jj].append(p)
                                            if len(col_all[jj]) >= 4:
                                                solved_ext = True
                                                break
                                        jj += p
                                    if solved_ext:
                                        break
                                if not solved_ext:
                                    for jj in range(40):
                                        if jj != 29 and len(col_all[jj]) == 3:
                                            val = m_center + (jj - 29)
                                            for q in col_all[jj]:
                                                while val % q == 0:
                                                    val //= q
                                            if val > 1:
                                                solved_ext = True
                                                break
                                if solved_ext:
                                    ext_used += 1
                                else:
                                    still_open += 1
                        t_cur += 660
            inv3_uv = (inv3_uv * inv_g3) % l_mod
        inv2_u = (inv2_u * inv_g2) % l_mod

    return (tuple(centers), tuple(direct4), tuple(three_rem), ext_used, still_open)


def b22_energy_and_reps(subset):
    arr = sorted(set(subset))
    k_sz = len(arr)
    f_set = set(arr)
    u_map = {}
    for i in range(k_sz):
        ai = arr[i]
        for j in range(i, k_sz):
            s_val = ai + arr[j]
            u_map[s_val] = u_map.get(s_val, 0) + 1
    d_map = {}
    for i in range(k_sz):
        for j in range(i + 1, k_sz):
            h = arr[j] - arr[i]
            d_map[h] = d_map.get(h, 0) + 1
    e_lhs = 0
    u_only_off = 0
    excess_sum = 0
    is_b22 = True
    for s_val, u_cnt in u_map.items():
        delta = 1 if (s_val % 2 == 0 and (s_val // 2) in f_set) else 0
        r_cnt = 2 * u_cnt - delta
        e_lhs += r_cnt * r_cnt
        if u_cnt == 1 and delta == 0:
            u_only_off += 1
        if u_cnt >= 3:
            is_b22 = False
            excess_sum += (u_cnt - 2) * (u_cnt - delta)
    e_rhs = k_sz * k_sz + 2 * sum(dv * dv for dv in d_map.values())
    e_exact = 4 * k_sz * k_sz - 3 * k_sz - 4 * u_only_off + 4 * excess_sum
    return (is_b22, e_lhs, e_rhs, e_exact, u_only_off, u_map)


def is_sidon_set(seq):
    arr = sorted(set(seq))
    seen = set()
    for i in range(len(arr)):
        for j in range(i, len(arr)):
            s_val = arr[i] + arr[j]
            if s_val in seen:
                return False
            seen.add(s_val)
    return True


def b22_fiber_sidon_after_one_del(subset, h_step):
    f_set = set(subset)
    fiber = sorted(a for a in f_set if (a + h_step) in f_set)
    if is_sidon_set(fiber):
        return (True, 0)
    diffs = {}
    for i in range(len(fiber)):
        for j in range(i + 1, len(fiber)):
            d = fiber[j] - fiber[i]
            diffs.setdefault(d, []).append((fiber[i], fiber[j]))
    rep = [(d, pairs) for d, pairs in diffs.items() if len(pairs) > 1]
    if len(rep) != 1:
        return (False, len(rep))
    d_val, pairs = rep[0]
    if d_val != h_step or len(pairs) != 2:
        return (False, 2)
    z0 = min(pairs[0][0], pairs[1][0])
    z1 = max(pairs[0][0], pairs[1][0])
    if z1 - z0 != h_step:
        return (False, 3)
    trimmed = [x for x in fiber if x != z1]
    return (is_sidon_set(trimmed), 1)


def four_adic_envelope_and_peeling(m_exp, c_frac, k_peel):
    n_blk = 4 ** m_exp
    sqrt_n = 2 ** m_exp
    c_q = Fraction(c_frac)
    v_vec = [c_q * sqrt_n]
    for j in range(1, m_exp + 1):
        width = (4 ** j) - (4 ** (j - 1))
        band_val = (c_q * sqrt_n) * Fraction(1, 3 * (2 ** (j - 1)))
        v_vec.extend([band_val] * width)
    check(len(v_vec) == n_blk, "v_vec length mismatch")
    for idx in range(n_blk - 1):
        check(v_vec[idx] >= v_vec[idx + 1], "v_vec not monotone decreasing")
    for j in range(m_exp + 1):
        pref = sum(v_vec[: 4 ** j], Fraction(0, 1))
        check(pref == c_q * sqrt_n * (2 ** j), "4-adic band prefix mismatch")
    norm_sq = sum((x * x for x in v_vec), Fraction(0, 1))
    target_norm = c_q * c_q * n_blk * (Fraction(1, 1) + Fraction(m_exp, 3))
    check(norm_sq == target_norm, "Lemma 2 norm mismatch")

    t_sidon = 2 * n_blk
    check((t_sidon + 1) * t_sidon // 2 > n_blk * n_blk - 1, "Thm A t<=2N failed")
    t_b22 = 3 * n_blk
    check(t_b22 * (t_b22 + 1) // 2 > 2 * (2 * n_blk * n_blk - 1), "Thm B t<=3N failed")
    r_fib = 2 * k_peel
    rem_upper = 2 * r_fib * r_fib * n_blk + r_fib * t_b22
    check(rem_upper == (2 * r_fib * r_fib + 3 * r_fib) * n_blk, "Thm B rem bound mismatch")
    return (norm_sq, rem_upper)


def sidon_product_grid_coloring(q_prime):
    r_sz = q_prime * q_prime
    lhs_obs = (q_prime - 1) * (1 + 2 * q_prime)
    rhs_obs = 2 * (q_prime * q_prime)
    check(lhs_obs < rhs_obs, "Thm C lower bound inequality failed")
    rows_by_col_color = [[[] for _ in range(r_sz)] for _ in range(q_prime)]
    total_cells = 0
    for r_id in range(r_sz):
        x = r_id // q_prime
        y = r_id % q_prime
        for c_id in range(r_sz):
            u = c_id // q_prime
            b = c_id % q_prime
            col_c = (y - u * x - b) % q_prime
            rows_by_col_color[col_c][c_id].append(r_id)
            total_cells += 1
    check(total_cells == r_sz * r_sz, "grid coverage incomplete")
    for col_c in range(q_prime):
        seen_row_pairs = set()
        for c_id in range(r_sz):
            r_list = rows_by_col_color[col_c][c_id]
            for i in range(len(r_list)):
                for j in range(i + 1, len(r_list)):
                    pair = (r_list[i], r_list[j])
                    check(pair not in seen_row_pairs, "C4 rectangle detected in color")
                    seen_row_pairs.add(pair)
    return (r_sz, total_cells, lhs_obs, rhs_obs)


def const1_block_step(prev_l, q_prime, p_odd):
    r_sz = q_prime * q_prime
    check(r_sz > 2 * prev_l and r_sz <= p_odd < 2 * r_sz and p_odd % 2 == 1, "bad const1 params")
    s_set = [2 * p_odd * i + ((i * i) % p_odd) for i in range(r_sz)]
    check(is_sidon_set(s_set), "Construction 1 S is not Sidon")
    for i in range(r_sz - 1):
        check(s_set[i + 1] - s_set[i] >= p_odd + 1, "S gap < p + 1")
    m_step = 2 * s_set[-1] + 1
    g_grid = sorted(a + m_step * b for a in s_set for b in s_set)
    is_b22, _, _, _, _, u_map = b22_energy_and_reps(g_grid)
    check(is_b22, "product grid G not B2[2]")
    single_cnt = sum(1 for v in u_map.values() if v == 1)
    double_cnt = sum(1 for v in u_map.values() if v == 2)
    check(single_cnt == r_sz ** 3, "grid single-rep count != r^3")
    c_r2 = r_sz * (r_sz - 1) // 2
    check(double_cnt == c_r2 * c_r2, "grid double-rep count != C(r,2)^2")
    d_max = g_grid[-1]
    check(d_max < 32 * (r_sz ** 4) + 8 * (r_sz ** 2), "D bound violated")
    min_g_gap = min(g_grid[i + 1] - g_grid[i] for i in range(len(g_grid) - 1))
    check(min_g_gap > p_odd and min_g_gap > prev_l, "G min gap <= L")
    t_shift = d_max + 2 * prev_l + 1
    check(2 * prev_l < t_shift and t_shift + d_max + prev_l < 2 * t_shift, "sum bands overlap")
    l_next = 2 * d_max + 2 * prev_l + 1
    check(64 * (r_sz ** 4) > l_next, "limsup 1/8 bound violated")
    return (len(g_grid), single_cnt, double_cnt, d_max, l_next)


def const2_guard_encode(x_val, y_val):
    check(x_val >= 0 and y_val >= 0, "negative input to const2")
    out = 0
    bit_pos = 0
    j_layer = 1
    rem_x = x_val
    rem_y = y_val
    while rem_x > 0 or rem_y > 0:
        mask = (1 << j_layer) - 1
        dx = rem_x & mask
        dy = rem_y & mask
        rem_x >>= j_layer
        rem_y >>= j_layer
        enc_width = j_layer + 1
        out |= dx << bit_pos
        bit_pos += enc_width
        out |= dy << bit_pos
        bit_pos += enc_width
        j_layer += 1
    return out


def const2_guard_decode_sum(enc_sum):
    sx = 0
    sy = 0
    in_shift = 0
    j_layer = 1
    rem = enc_sum
    while rem > 0:
        dec_width = j_layer + 1
        slot_mask = (1 << dec_width) - 1
        dx_sum = rem & slot_mask
        rem >>= dec_width
        dy_sum = rem & slot_mask
        rem >>= dec_width
        sx += dx_sum << in_shift
        sy += dy_sum << in_shift
        in_shift += j_layer
        j_layer += 1
    return (sx, sy)


def charging_exponent_poly(a_num, b_den):
    return a_num * a_num + 4 * a_num * b_den - 2 * b_den * b_den


def charging_model_exact_enum(m_mod, v_cnt, h_labels):
    check(m_mod % 2 == 1 and 3 <= v_cnt <= m_mod, "invalid charging M, V")
    u_cnt = 3 * m_mod
    slots = []
    seen_pairs = set()
    for i in range(m_mod):
        for j in range(v_cnt):
            triple_large = []
            triple_small = []
            for ell in range(3):
                lg_pt = (ell, (i + ell * j) % m_mod)
                sm_pt = (j + ell) % v_cnt
                pair = (lg_pt, sm_pt)
                check(pair not in seen_pairs, "duplicate large-small pair")
                seen_pairs.add(pair)
                triple_large.append(lg_pt)
                triple_small.append(sm_pt)
            check(len(set(triple_large)) == 3 and len(set(triple_small)) == 3, "slot collision")
            slots.append(tuple(pt[0] * m_mod + pt[1] for pt in triple_large))
    check(len(seen_pairs) == u_cnt * v_cnt, "pair bijection incomplete")

    for lg_id in range(u_cnt):
        partners = []
        inc = 0
        for s_trip in slots:
            if lg_id in s_trip:
                inc += 1
                for other in s_trip:
                    if other != lg_id:
                        partners.append(other)
        check(inc == v_cnt and len(set(partners)) == 2 * v_cnt, "partner collision")

    total_labelings = h_labels ** u_cnt
    surv_total = 0
    bad_slots_total = 0
    for code in range(total_labelings):
        tmp = code
        labels = [0] * u_cnt
        for idx in range(u_cnt):
            labels[idx] = tmp % h_labels
            tmp //= h_labels
        deleted = [False] * u_cnt
        for a0, a1, a2 in slots:
            if labels[a0] == labels[a1] == labels[a2]:
                bad_slots_total += 1
                deleted[a0] = True
                deleted[a1] = True
                deleted[a2] = True
        surv_total += sum(1 for d_flag in deleted if not d_flag)
    return (surv_total, bad_slots_total, total_labelings)


def exact_b22_maximin_bfs(n_limit, x_start, floor_num, floor_den, strict_gt):
    max_sum = 2 * n_limit
    states = [((), bytes(max_sum + 1))]
    for x in range(1, n_limit + 1):
        next_states = []
        for elems, counts_b in states:
            k_cur = len(elems)
            ok_rej = True
            if x >= x_start:
                lhs = floor_den * k_cur * k_cur
                rhs = floor_num * x
                ok_rej = (lhs > rhs) if strict_gt else (lhs >= rhs)
            if ok_rej:
                next_states.append((elems, counts_b))
            k_inc = k_cur + 1
            ok_inc = True
            if x >= x_start:
                lhs_i = floor_den * k_inc * k_inc
                rhs_i = floor_num * x
                ok_inc = (lhs_i > rhs_i) if strict_gt else (lhs_i >= rhs_i)
            if ok_inc and counts_b[2 * x] < 2:
                can_add = True
                for a in elems:
                    if counts_b[a + x] >= 2:
                        can_add = False
                        break
                if can_add:
                    arr_c = bytearray(counts_b)
                    arr_c[2 * x] += 1
                    for a in elems:
                        arr_c[a + x] += 1
                    next_states.append((elems + (x,), bytes(arr_c)))
        states = next_states
    return [elems for elems, _ in states]

# END PRODUCTION CORE


def verify_target_a_s2():
    crt = four_start_crt_table([7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47,
                                53, 59, 61, 67, 71, 73, 79, 83, 89, 97])
    check(crt[13] == (30030, 20, 29), "y=13 CRT mismatch")
    check(crt[23] == (223092870, 17280, 30576), "y=23 CRT mismatch")
    check(crt[47] == (614889782588491410, 2561246438400, 5215040184960), "y=47 CRT mismatch")
    m97, u97, v97 = crt[97]
    check(
        m97 == 2305567963945518424753102147331756070
        and u97 == 233086139260918636492800000000
        and v97 == 522538239268119472344576000000,
        "y=97 CRT mismatch",
    )
    check((u97 + v97) * (10 ** 8) < 33 * m97, "y=97 < 0.000033% failed")

    c30 = four_start_mod_census([2, 3, 5])
    check(c30[0] == 1, "mod 30 collision-free count != 1")
    c30030 = four_start_mod_census([2, 3, 5, 7, 11, 13])
    check(c30030 == (49, 1069, 12230, 16682), "mod 30030 4-way partition mismatch")

    led = four_start_collision_ledger([2, 3, 5, 7, 11, 13, 17, 19, 23])
    exp_led = {
        3: (5, 6, 1, 0),
        5: (4, 30, 1, 0),
        7: (5, 42, 1, 1),
        11: (13, 154, 4, 5),
        13: (68, 1430, 20, 29),
        17: (421, 3094, 160, 252),
        19: (3960, 33915, 1440, 2428),
        23: (41108, 48070, 17280, 30576),
    }
    for p_key, exp_val in exp_led.items():
        check(led[p_key] == exp_val, f"ledger mismatch at p={p_key}")

    h23, k23, e23, j23 = four_start_sextic_matveev_bounds(48070, 23)
    check(h23 == 256667340516484080700000, "H(y=23) mismatch")
    check(k23 == 6930018193945070178900022, "K(y=23) mismatch")
    check(e23 == 83160218327340842146800695, "E(y=23) mismatch")
    check(j23 == 83160218327340842146800786, "J(y=23) mismatch")


def verify_target_a_s3(scan_lim=2000000):
    bad = scan_four_start_failures(scan_lim)
    check(len(bad) == 113 and sum(bad) == 79484 and bad[-1] == 13951, "4-start low scan mismatch")
    k_loc, cols, any_good = four_start_origin_witness(13951)
    exp_cols = [
        (5, 2), (7, 2), (8, 3), (9, 2), (11, 3),
        (14, 5), (17, 2), (19, 5), (21, 2), (23, 3), (24, 5),
    ]
    check(k_loc == 23 and cols == exp_cols and not any_good, "13951 witness mismatch")
    _, _, good_next = four_start_origin_witness(13952)
    check(good_next, "13952 should succeed")


def verify_target_a_s4_s5(run_s120=True):
    g1_sz, triples_by_r, phase_gcds = forty_primitive_bridge_audit()
    check(g1_sz == 660, "|G_1| != 660")
    for r in (1, 9699691, 38798761, 58198141):
        check(triples_by_r[r] == [(1, 1, 1), (7, 7, 7)], "A mod-12 reduction mismatch")
    for r in (93933841, 103633531, 152131981):
        check(triples_by_r[r] == [(5, 9, 5), (11, 3, 11)], "D mod-12 reduction mismatch")
    check(phase_gcds == [12, 6, 4, 2], "E0 phase gcd parity mismatch")

    f1 = [2, -2, 1]
    f2 = [2, 2, 1]
    f3 = [4, -4, 2, -2, 1]
    f4 = [4, 4, 2, 2, 1]
    p12 = poly_mul(poly_mul(f1, f2), poly_mul(f3, f4))
    check(p12 == [64, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1], "w^12+64 factor mismatch")
    exp07_low = (
        Fraction(1, 1)
        + Fraction(7, 10)
        + Fraction(49, 200)
        + Fraction(343, 6000)
    )
    check(exp07_low > Fraction(2, 1), "log 2 < 7/10 check failed")

    c1 = forty_upper_coset_census(1)
    check(c1[:5] == (660, 15, 4, 989, 989), "s=1 census mismatch")
    c24 = forty_upper_coset_census(24)
    check(c24[:5] == (55, 8, 4608, 303, 456), "s=24 census mismatch")
    check(
        c24[5][(58198141, (23, 5, 5))]
        == ((33, 285, 298), (53, 443, 456), (17, 158, 170), (17, 159, 171)),
        "s=24 worst-state triples mismatch",
    )
    if run_s120:
        c120 = forty_upper_coset_census(120)
        check(c120[:5] == (11, 7, 115200, 234, 409), "s=120 census mismatch")
        check(
            c120[5][(58198141, (113, 17, 89))]
            == ((47, 396, 409), (27, 238, 250), (15, 142, 154), (14, 134, 146)),
            "s=120 worst-state triples mismatch",
        )


def verify_target_a_s6(full_strip=True):
    if full_strip:
        res = forty_low_strip(1200, 2400)
        check(
            res
            == (
                (17747, 17754, 17752, 17746),
                (6546, 6627, 6938, 7186),
                (11182, 11103, 10806, 10542),
                69,
                0,
            ),
            "(10^1200, 10^2400] census mismatch",
        )
    else:
        res = forty_low_strip(1200, 1260)
        check(res[0] == (429, 439, 442, 439) and res[4] == 0, "short strip check failed")
        check(res[1] == (169, 158, 176, 169), "short strip direct4 mismatch")
        check(sum(res[0]) == sum(res[1]) + sum(res[2]) + res[3], "strip conservation failed")


def verify_target_b_s1_s3():
    valid_b22_cnt = 0
    non_sidon_fibers = 0
    for mask in range(1024):
        sub = [i + 1 for i in range(10) if (mask >> i) & 1]
        is_b22, e_lhs, e_rhs, e_exact, _, _ = b22_energy_and_reps(sub)
        check(e_lhs == e_rhs and e_lhs == e_exact, "square energy identity failed")
        if is_b22:
            valid_b22_cnt += 1
            for h_step in range(1, 11):
                ok_fib, del_used = b22_fiber_sidon_after_one_del(sub, h_step)
                check(ok_fib, "P_h 1-deletion Sidon property failed")
                non_sidon_fibers += del_used
    check(valid_b22_cnt == 720, "valid B2[2] subsets of [1,10] != 720")
    check(non_sidon_fibers == 118, "4-AP non-Sidon fibers on [1,10] != 118")

    b_15, e_15, _, _, u_15, umap_15 = b22_energy_and_reps([1, 2, 3, 4, 5])
    check((not b_15) and e_15 == 85 and u_15 == 2 and umap_15[6] == 3, "[1,5] check failed")

    for h in range(1, 9):
        for d in range(1, 9):
            for e in range(1, 9):
                cube = {a + b + c for a in (0, h) for b in (0, d) for c in (0, e)}
                is_b22, _, _, _, _, _ = b22_energy_and_reps(cube)
                check(is_b22 == (h == d == e), "Lemma 1 cube check failed")

    for m_exp in range(1, 5):
        n_sq, rem_up = four_adic_envelope_and_peeling(m_exp, Fraction(3, 5), 2)
        check(n_sq == Fraction(9, 25) * (4 ** m_exp) * (1 + Fraction(m_exp, 3)), "Lemma 2 failed")
        check(rem_up == 44 * (4 ** m_exp), "Thm B peeling upper bound failed")


def verify_target_b_s4_s6():
    for q_p in (2, 3, 5):
        r_sz, cov, lhs_o, rhs_o = sidon_product_grid_coloring(q_p)
        check(r_sz == q_p * q_p and cov == r_sz * r_sz and lhs_o < rhs_o, "Thm C check failed")

    c1_q2 = const1_block_step(0, 2, 5)
    c1_q3 = const1_block_step(1, 3, 11)
    check(c1_q2[0] == 16 and c1_q3[0] == 81, "Construction 1 grid size mismatch")

    for k_lvl in (1, 2, 3):
        j_bits = k_lvl * (k_lvl + 1) // 2
        cap_out = 1 << (2 * j_bits + 2 * k_lvl)
        cap_in = 1 << j_bits
        check(const2_guard_encode(cap_in - 1, cap_in - 1) < cap_out, "Const 2 < bound failed")
        check(const2_guard_encode(cap_in, 0) >= cap_out, "Const 2 >= bound failed")
        check(const2_guard_encode(0, cap_in) >= cap_out, "Const 2 y >= bound failed")
    for pair_a, pair_b in (((5, 3), (6, 7)), ((19, 42), (31, 15)), ((0, 63), (63, 0))):
        ea = const2_guard_encode(pair_a[0], pair_a[1])
        eb = const2_guard_encode(pair_b[0], pair_b[1])
        dec = const2_guard_decode_sum(ea + eb)
        check(dec == (pair_a[0] + pair_b[0], pair_a[1] + pair_b[1]), "Const 2 sum decode failed")

    check(charging_exponent_poly(4, 9) == -2, "charging poly 4/9 != -2")
    check(charging_exponent_poly(9, 20) == 1, "charging poly 9/20 != +1")
    surv, bad_s, tot_l = charging_model_exact_enum(3, 3, 2)
    check(surv == 1944 and bad_s == 1152 and tot_l == 512, "M=V=3,H=2 charging mismatch")

    witness = [1, 2, 3, 5, 6, 8, 12, 15, 20, 23]
    ok_w, _, _, _, _, _ = b22_energy_and_reps(witness)
    check(ok_w, "[8,26] witness not B2[2]")
    min_rat = min(
        Fraction(sum(1 for a in witness if a <= x) ** 2, x) for x in range(8, 27)
    )
    check(min_rat == Fraction(36, 11), "witness min ratio != 36/11")
    strict_sols = exact_b22_maximin_bfs(26, 8, 36, 11, True)
    weak_sols = exact_b22_maximin_bfs(26, 8, 36, 11, False)
    check(len(strict_sols) == 0, "strict > 36/11 should be empty")
    check(len(weak_sols) == 3 and tuple(witness) in weak_sols, "weak >= 36/11 winners mismatch")


# Each anchor is stored as (old_lhs, old_rhs) so old_s = old_lhs + old_rhs appears
# strictly ONCE in the entire file (src_text.count(old_s) == 1).
MUTATIONS = [
    ("MUT01_iroot_return", "verify_target_a_s6_fast",
     ("return ", "root_lo"), "return 1 + root_lo"),
    ("MUT02_primes_sieve_start", "verify_target_a_s3_fast",
     ("start = ", "p * p"), "start = p + p * p"),
    ("MUT03_poly_mul_add", "verify_target_a_s2",
     ("out[i + j] ", "+= ca * cb"), "out[i + j] += ca + cb"),
    ("MUT04_hnf_det_diag", "verify_target_a_s4_s5_fast",
     ("return abs(rows[0][0] * rows[1][1] ", "* rows[2][2])"),
     "return abs(rows[0][0] * rows[1][1] + rows[2][2])"),
    ("MUT05_crt_f_step", "verify_target_a_s2",
     ("f_step = p - ", "idx_i - 3"), "f_step = p - idx_i - 2"),
    ("MUT06_crt_v_trans", "verify_target_a_s2",
     ("v_next = u_cnt ", "+ f_step * v_cnt"), "v_next = f_step * v_cnt"),
    ("MUT07_census_lim", "verify_target_a_s2",
     ("col_lim = ", "p + 2"), "col_lim = p + 1"),
    ("MUT08_ledger_rad", "verify_target_a_s2",
     ("rad_acc ", "*= q"), "rad_acc += q"),
    ("MUT09_sextic_k_val", "verify_target_a_s2",
     ("k_val = 27 * h_val ", "+ y_val - 1"), "k_val = 27 * h_val + y_val + 1"),
    ("MUT10_sextic_e_val", "verify_target_a_s2",
     ("e_val = 1 + 5 * (k_val + 3) ", "+ 5 * bk + k_val * bbk"),
     "e_val = 1 + 5 * (k_val + 2) + 5 * bk + k_val * bbk"),
    ("MUT11_sweep_left_offset", "verify_target_a_s3_fast",
     ("cand_left = x - ", "t_p - 2"), "cand_left = x - t_p - 3"),
    ("MUT12_sweep_fail_cmp", "verify_target_a_s3_fast",
     ("if x <= limit_n and ", "min_left > x:"), "if x <= limit_n and min_left >= x:"),
    ("MUT13_witness_lag", "verify_target_a_s3_fast",
     ("best_lag = j - 3 ", "if j > 3 else 0"), "best_lag = j - 2 if j > 2 else 0"),
    ("MUT14_bridge_mod13", "verify_target_a_s4_s5_fast",
     ("check((r + 59) % 13 ", "== 8, \"r+59 mod 13 != 8\")"),
     "check((r + 59) % 13 == 7, \"r+59 mod 13 != 8\")"),
    ("MUT15_bridge_targ", "verify_target_a_s4_s5_fast",
     ("bridge_targ = ((r + 29) ", "// 30) % l_mod"), "bridge_targ = ((r + 29) // 15) % l_mod"),
    ("MUT16_poly_f3_mod", "verify_target_a_s4_s5_fast",
     ("return (t1 * t1 + ", "(w_val - 2) * (w_val - 2)) % p_mod"),
     "return (t1 * t1 + (w_val - 1) * (w_val - 1)) % p_mod"),
    ("MUT17_matveev_num7", "verify_target_a_s4_s5_fast",
     ("num = 7 * (30 ** (t_sz + 3)) ", "* (t_sz ** 4) * (rt + 1)"),
     "num = 5 * (30 ** (t_sz + 3)) * (t_sz ** 4) * (rt + 1)"),
    ("MUT18_matveev_j_shift", "verify_target_a_s4_s5_fast",
     ("j_forty = e_forty + ", "(16 * (e_forty + 8)).bit_length()"),
     "j_forty = e_forty + (8 * (e_forty + 8)).bit_length()"),
    ("MUT19_coset_inv_exp", "verify_target_a_s4_s5_fast",
     ("inv2_12s = [pow(x, 659, ", "l_mod) for x in p2_12s]"),
     "inv2_12s = [pow(x, 658, l_mod) for x in p2_12s]"),
    ("MUT20_strip_j0_formula", "verify_target_a_s6_fast",
     ("j_start = (29 ", "- 30 * rem) % p"), "j_start = (29 + 30 * rem) % p"),
    ("MUT21_strip_direct4_thr", "verify_target_a_s6_fast",
     ("if col_votes ", ">= 4:"), "if col_votes >= 3:"),
    ("MUT22_energy_r_cnt", "verify_target_b_s1_s3",
     ("r_cnt = 2 * u_cnt ", "- delta"), "r_cnt = 2 * u_cnt + delta"),
    ("MUT23_energy_excess", "verify_target_b_s1_s3",
     ("excess_sum += (u_cnt - 2) ", "* (u_cnt - delta)"),
     "excess_sum += (u_cnt - 1) * (u_cnt - delta)"),
    ("MUT24_sidon_check_dup", "verify_target_b_s1_s3",
     ("if s_val ", "in seen:"), "if s_val == -1:"),
    ("MUT25_fiber_step_def", "verify_target_b_s1_s3",
     ("fiber = sorted(a for a in f_set ", "if (a + h_step) in f_set)"),
     "fiber = sorted(a for a in f_set if (a + 2 * h_step) in f_set)"),
    ("MUT26_lemma2_band_denom", "verify_target_b_s1_s3",
     ("band_val = (c_q * sqrt_n) ", "* Fraction(1, 3 * (2 ** (j - 1)))"),
     "band_val = (c_q * sqrt_n) * Fraction(1, 2 * (2 ** (j - 1)))"),
    ("MUT27_thmb_r_fib", "verify_target_b_s1_s3",
     ("r_fib = ", "2 * k_peel"), "r_fib = k_peel"),
    ("MUT28_thmb_rem_upper", "verify_target_b_s1_s3",
     ("rem_upper = 2 * r_fib * r_fib * n_blk ", "+ r_fib * t_b22"),
     "rem_upper = r_fib * r_fib * n_blk + r_fib * t_b22"),
    ("MUT29_grid_color_law", "verify_target_b_s4_s6",
     ("col_c = (y - u * x ", "- b) % q_prime"), "col_c = (y - u - x - b) % q_prime"),
    ("MUT30_const1_si_law", "verify_target_b_s4_s6",
     ("s_set = [2 * p_odd * i ", "+ ((i * i) % p_odd) for i in range(r_sz)]"),
     "s_set = [2 * p_odd * i + (i % p_odd) for i in range(r_sz)]"),
    ("MUT31_const2_enc_width", "verify_target_b_s4_s6",
     ("enc_width = ", "j_layer + 1"), "enc_width = j_layer"),
    ("MUT32_const2_dec_width", "verify_target_b_s4_s6",
     ("dec_width = ", "j_layer + 1"), "dec_width = j_layer + 2"),
    ("MUT33_charging_poly_sign", "verify_target_b_s4_s6",
     ("return a_num * a_num + 4 * a_num * b_den ", "- 2 * b_den * b_den"),
     "return a_num * a_num + 4 * a_num * b_den + 2 * b_den * b_den"),
    ("MUT34_charging_slot_slope", "verify_target_b_s4_s6",
     ("lg_pt = (ell, ", "(i + ell * j) % m_mod)"), "lg_pt = (ell, (i + j) % m_mod)"),
    ("MUT35_bfs_diag_record", "verify_target_b_s4_s6",
     ("arr_c[2 * x] ", "+= 1"), "arr_c[2 * x] += 0"),
    ("MUT36_bfs_offdiag_cap", "verify_target_b_s4_s6",
     ("if counts_b[a + x] ", ">= 2:"), "if counts_b[a + x] >= 3:"),
]


def verify_target_a_s3_fast():
    verify_target_a_s3(20000)


def verify_target_a_s4_s5_fast():
    verify_target_a_s4_s5(False)


def verify_target_a_s6_fast():
    verify_target_a_s6(False)


def audit_source_hygiene_and_mutations(src_bytes):
    check(not src_bytes.startswith(b"\xef\xbb\xbf"), "UTF-8 BOM prohibited")
    check(b"\r" not in src_bytes, "CR/CRLF line endings prohibited")
    max_line_b = max(len(line) for line in src_bytes.split(b"\n"))
    check(max_line_b <= 240, f"line exceeds 240 UTF-8 bytes: {max_line_b}")

    src_text = src_bytes.decode("utf-8")
    tree = ast.parse(src_text)
    has_match = hasattr(ast, "Match")
    banned_types = ("fl" + "oat", "comp" + "lex")
    for node in ast.walk(tree):
        check(not isinstance(node, ast.Assert), "ast.Assert prohibited")
        check(not isinstance(node, ast.Div), "true division / prohibited")
        if has_match:
            check(not isinstance(node, getattr(ast, "Match")), "ast.Match prohibited")
        if isinstance(node, ast.Attribute):
            check(node.attr != "bit_count", "int.bit_count() prohibited (Py3.10+)")
        if isinstance(node, ast.Constant):
            check(type(node.value).__name__ not in banned_types, "non-exact literal prohibited")
        if isinstance(node, ast.Name):
            check(node.id not in banned_types, "non-exact builtin prohibited")
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow):
            if isinstance(node.right, ast.UnaryOp) and isinstance(node.right.op, ast.USub):
                raise CheckError("negative power prohibited")

    begin_marker = "# BEGIN PRODUCTION CORE\n"
    end_marker = "# END PRODUCTION CORE\n"
    check(src_text.count(begin_marker) == 1 and src_text.count(end_marker) == 1, "bad markers")
    b_idx = src_text.index(begin_marker) + len(begin_marker)
    e_idx = src_text.index(end_marker)
    core_slice = src_text[b_idx:e_idx]

    b_line = src_text[:b_idx].count("\n") + 1
    e_line = src_text[:e_idx].count("\n")
    prod_funcs = []
    for node in tree.body:
        if isinstance(node, ast.FunctionDef) and b_line <= node.lineno <= e_line:
            check(
                not node.name.startswith(("verify_", "test_", "check")),
                f"non-production function inside core: {node.name}",
            )
            prod_funcs.append((node.name, node.lineno, node.end_lineno))

    check(len(MUTATIONS) >= 24, "fewer than 24 mutations")
    seen_ids = set()
    hit_funcs = set()
    killed = 0
    for mut_id, runner_name, old_pair, new_s in MUTATIONS:
        old_s = old_pair[0] + old_pair[1]
        check(mut_id not in seen_ids, f"duplicate mut_id {mut_id}")
        seen_ids.add(mut_id)
        check(old_s != new_s, f"no-op mutation {mut_id}")
        check(src_text.count(old_s) == 1, f"non-unique anchor in file for {mut_id}")
        check(core_slice.count(old_s) == 1, f"anchor outside production core for {mut_id}")
        anchor_pos = src_text.index(old_s)
        anchor_line = src_text[:anchor_pos].count("\n") + 1
        matched_fn = None
        for fn_name, lo, hi in prod_funcs:
            if lo <= anchor_line <= hi:
                matched_fn = fn_name
                break
        check(matched_fn is not None, f"mutation {mut_id} not inside a production FunctionDef")
        hit_funcs.add(matched_fn)

        mut_src = src_text.replace(old_s, new_s, 1)
        ns = {"__name__": "__mut_e889_158_aud__"}
        exec(compile(mut_src, f"<mutation:{mut_id}>", "exec"), ns)
        mut_check_err = ns["CheckError"]
        caught = False
        try:
            ns[runner_name]()
        except (mut_check_err, RuntimeError):
            caught = True
        check(caught, f"surviving mutation: {mut_id}")
        killed += 1

    check(len(hit_funcs) == len(prod_funcs), "unmutated production function blind spot")
    return (max_line_b, len(prod_funcs), killed)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")

    self_path = os.path.abspath(__file__)
    with open(self_path, "rb") as fh:
        src_bytes = fh.read()

    verify_target_a_s2()
    verify_target_a_s3(2000000)
    verify_target_a_s4_s5(True)
    verify_target_a_s6(True)
    verify_target_b_s1_s3()
    verify_target_b_s4_s6()
    max_lb, n_prod, killed = audit_source_hygiene_and_mutations(src_bytes)

    src_sha = hashlib.sha256(src_bytes).hexdigest()
    print("e889_158_aud clean-room independent audit VERIFICATION")
    print("target_a_crt_23=223092870:17280+30576=47856 rmax=48070")
    print("target_a_sextic_23=E:83160218327340842146800695 J:83160218327340842146800786")
    print("target_a_4pt_2m=113_failures sum=79484 last=13951")
    print("target_a_40pt_upper=s1:989 s24:456(4608_states) s120:409(115200_states)")
    print("target_a_40pt_low_1200_2400=70999_centers ext=69 open=0")
    print("target_b_1_10_subsets=1024 valid_b22=720 cubes=512/512")
    print("target_b_grids_const=q2_3_5_C4_free const1_const2_exact")
    print("target_b_charging_bfs=1944_surv_1152_bad maximin_8_26=36/11(3_opt)")
    print(f"hygiene=lf_only_no_bom max_line_bytes={max_lb} prod_funcs={n_prod}/100%_covered")
    print(f"mutations_killed={killed}/{len(MUTATIONS)} self_sha256={src_sha[:16]}")
    print("PASS e889_158_aud")


if __name__ == "__main__":
    main()
