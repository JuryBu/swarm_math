"""Zero-shared-code INDEPENDENT VERIFIER for e1094_k345 (#1094/#1093) and hajos_12cut (Hajos stage)."""
import ast
from fractions import Fraction
import hashlib
import itertools as it
import json
import math
from pathlib import Path
import sys


class CheckError(Exception):
    pass


KNOWN_1094 = (
    (7, 3), (13, 4), (14, 4), (23, 5), (44, 8), (46, 10), (47, 10),
    (47, 11), (62, 6), (74, 10), (94, 10), (95, 10), (241, 16), (284, 28),
)
FOREST_7 = ((6,), (5, 1), (4, 2), (3, 3), (4, 1, 1), (3, 2, 1), (2, 2, 2))
PATCH_S1 = (0, 1, 2, 5, 7, 8)
PATCH_S2 = (0, 1, 5, 6, 7, 11)
EMPTY_T4 = (
    (0, 1, 2, 3, 4, 5),
    (0, 1, 2, 3, 4, 6),
    (5, 7, 8, 9, 10, 11),
    (6, 7, 8, 9, 10, 11),
)
_CACHE = {}


def ensure(cond, msg):
    if not cond:
        raise CheckError(msg)


def egcd_inv(a, m):
    t0, t1 = 0, 1
    r0, r1 = m, a % m
    while r1 != 0:
        q = r0 // r1
        r0, r1 = r1, r0 - q * r1
        t0, t1 = t1, t0 - q * t1
    ensure(r0 == 1, "non-invertible modular element")
    return t0 % m


def canon_matching(pairs):
    return tuple(sorted((a, b) if a < b else (b, a) for a, b in pairs))


def enum_matchings(seq):
    if not seq:
        yield ()
        return
    first = seq[0]
    for idx in range(1, len(seq)):
        partner = seq[idx]
        pair = (first, partner) if first < partner else (partner, first)
        rest = seq[1:idx] + seq[idx + 1:]
        for tail in enum_matchings(rest):
            yield (pair,) + tail


# BEGIN_PROD
def prod_a1_kummer_anomalies(k_max):
    limit = max(400, 12 * k_max)
    sieve = bytearray([1]) * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    r = 2
    while r * r <= limit:
        if sieve[r]:
            sieve[r * r:limit + 1:r] = bytes((limit - r * r) // r + 1)
        r += 1
    plist = [idx for idx, flag in enumerate(sieve) if flag]

    def no_carry(n_val, k_val, p):
        while k_val > 0:
            if (n_val % p) < (k_val % p):
                return False
            n_val //= p
            k_val //= p
        return True

    anomalies = []
    raw_box_count = 0
    for k in range(1, k_max + 1):
        ps = [p for p in plist if p <= k]
        for i in range(1, k - 1):
            binom_val = math.comb(k - 1, i)
            raw_c = 1
            p_caps = []
            for p in ps:
                w, tmp_k = 0, k
                while tmp_k % p == 0:
                    tmp_k //= p
                    w += 1
                lim, tmp_b = 0, binom_val
                while tmp_b % p == 0:
                    tmp_b //= p
                    lim += 1
                e_pow = 0
                while e_pow < lim and (p ** (w + e_pow + 1)) <= k:
                    e_pow += 1
                raw_c *= (e_pow + 1)
                e_dig = 0
                while e_dig < e_pow:
                    place = p ** (w + e_dig)
                    if (i // place) % p < (k // place) % p:
                        break
                    e_dig += 1
                if e_dig > 0:
                    p_caps.append((p, e_dig))
            raw_box_count += (raw_c - 1)
            divs = [1]
            for p, cap in p_caps:
                snap = tuple(divs)
                pe = 1
                for _ in range(cap):
                    pe *= p
                    divs.extend(d * pe for d in snap)
            for a in divs:
                if a < 2:
                    continue
                n = k * a + i
                bound = max(k, a)
                if any(not no_carry(n, k, p) for p in ps):
                    continue
                ok = True
                for p in plist:
                    if p > bound:
                        break
                    if p > k and not no_carry(n, k, p):
                        ok = False
                        break
                if ok and bound > limit:
                    cand = limit + 1 + (limit % 2)
                    while cand <= bound:
                        if all(cand % q != 0 for q in plist if q * q <= cand):
                            if not no_carry(n, k, cand):
                                ok = False
                                break
                        cand += 2
                if ok:
                    anomalies.append((n, k))
    return sorted(anomalies), raw_box_count


def prod_a2_poly_quotient_elim(k_sample, x_sample):
    def p_add(p1, p2, scale=1):
        out = dict(p1)
        for mon, coeff in p2.items():
            nv = out.get(mon, 0) + scale * coeff
            if nv:
                out[mon] = nv
            elif mon in out:
                del out[mon]
        return out

    def p_mul(p1, p2):
        out = {}
        for m1, c1 in p1.items():
            for m2, c2 in p2.items():
                mon = (m1[0] + m2[0], m1[1] + m2[1], m1[2] + m2[2], m1[3] + m2[3])
                nv = out.get(mon, 0) + c1 * c2
                if nv:
                    out[mon] = nv
                elif mon in out:
                    del out[mon]
        return out

    def reduce_x2(poly, h_layer):
        cur = dict(poly)
        while True:
            hi = [mon for mon in cur if mon[0] >= 2]
            if not hi:
                return cur
            mon = hi[0]
            coeff = cur.pop(mon)
            base = (mon[0] - 2, mon[1], mon[2], mon[3])
            rep = {(base[0] + 1, base[1], base[2], base[3]): -coeff}
            if h_layer != 2:
                m_mon = (base[0], base[1] + 1, base[2], base[3])
                rep[m_mon] = rep.get(m_mon, 0) - (h_layer - 2) * coeff
            cur = p_add(cur, rep)

    layers = {}
    for h in (3, 4, 5, 6):
        acc = {(0, 0, 0, 0): 1}
        for u in range(1, h + 1):
            fac = {(1, 0, 0, 0): h - 1, (0, 0, 0, 0): -(h * h - 4 * h + 2 + u)}
            acc = p_mul(acc, fac)
        layers[h] = reduce_x2(acc, h)

    R, A, B5, B6 = layers[3], layers[4], layers[5], layers[6]
    L_var = {(0, 0, 1, 0): 1}
    S_var = {(0, 0, 0, 1): 1}

    S_poly = p_add(p_add(A, R, 162), L_var, 162)
    c_u = {(0, 1, 0, 0): 1152, (0, 0, 0, 0): -31176}
    r_plus_2l = p_add(R, L_var, 2)
    s_plus_s = p_add(S_poly, S_var, 1)
    U_poly = p_add({k: 3 * v for k, v in p_add(B5, p_mul(c_u, r_plus_2l)).items()}, s_plus_s, 1024)

    c_v1 = {(0, 0, 0, 0): 74450000 * 81, (0, 1, 0, 0): -750000 * 729}
    c_v2 = {(0, 1, 0, 0): 250000 * 9, (0, 0, 0, 0): -94475000}
    V_poly = p_add({k: 729 * v for k, v in B6.items()}, p_mul(c_v1, p_add(R, L_var, 3)))
    V_poly = p_add(V_poly, p_mul(c_v2, p_add(S_poly, S_var, 2)))

    W_poly = {
        (0, 0, 1, 0): -44823375,
        (0, 1, 0, 1): 180000,
        (0, 1, 0, 0): 548507016,
        (0, 0, 0, 1): 2000,
        (1, 0, 0, 0): 445045032,
        (0, 0, 0, 0): 69946452,
    }
    diff = p_add({k: 6912 * v for k, v in V_poly.items()}, W_poly, -25 * 6912)
    diff = p_add(diff, U_poly, 729 * 1750000)

    n_val = k_sample * (k_sample + x_sample + 4) + x_sample + 2
    p3_val = (2 * x_sample) * (2 * x_sample - 1) * (2 * x_sample - 2)
    mod_ok = ((p3_val + (n_val + 1) * (n_val + 2) * (n_val + 3)) % (k_sample + 3) == 0)
    return len(diff) == 0 and mod_ok, S_poly.get((1, 0, 0, 0), 0), U_poly.get((1, 0, 0, 0), 0)


def prod_a3_prime_power_rail(d_val, t_val, b_val, u_exp):
    p_val = 1
    for j in range(3):
        p_val *= (2 * t_val + d_val * (j - 2 * b_val))
    q_val = 1
    for j in range(4):
        q_val *= (6 * t_val + d_val * (j - 3 * b_val))
    c_val = 162 * t_val + 81 * d_val * (2 * b_val - 1)
    e_val = 360 * d_val * d_val * t_val * (2 * t_val + d_val * (1 - 2 * b_val))
    ident_ok = (q_val - c_val * p_val == e_val)

    hole_prod = 1
    for j in range(1, 6):
        hole_prod *= (2 * (j + 1))

    q_fam = 1 << (12 * u_exp + 1)
    k_fam = 3 * q_fam - 2
    t_max = math.isqrt(k_fam) // (100 * 3)
    right_end = (k_fam + 1) * q_fam * (t_max + 1) - 2
    comp_ok = ((k_fam + 1) % 5 == 0) and ((k_fam + 3) % 7 == 0)
    return ident_ok and comp_ok, hole_prod, k_fam, t_max, right_end


def prod_a4_short_smooth_band(k, n):
    def ceil_sqrt_div(num, den):
        if num <= 0:
            return 0
        return math.isqrt((num - 1) // den) + 1

    h = (63 * k) // 64
    h2 = h * h
    c = (n + h2 - 1) // h2
    a = ceil_sqrt_div(n, c)
    t = ceil_sqrt_div(c * a * a - n, c)
    x_num = c * (a - t) * (a + t)
    y_num = c * (a - t - 1) * (a + t + 1)
    ok = (1 <= c <= k) and (a - t - 1 >= 1) and (a + t + 1 <= k) and (n - k < y_num < x_num <= n)
    c_bound = Fraction(65536, 6 * 63001) + Fraction(1, 1024) < Fraction(3, 17)
    t_bound = (Fraction(17, 12) - Fraction(1, 1024)) ** 2 > 2
    return ok and c_bound and t_bound, (c, a, t, x_num, y_num)


def prod_a5_exp_sum_and_cap():
    f3_hi_sq = Fraction(15, 16) ** 2 < 1
    f3_lo_sq = Fraction(225, 4096 * 10) > Fraction(1, 1024)
    part_sum_ok = (8 + 64 + 256 <= 1024) and (6 + 32 + 1 <= 1024)

    results = []
    specs = (
        (6000, Fraction(1, 25), 4, Fraction(1, 200), 9, 4800, 6),
        (126000, Fraction(9, 200), 64, Fraction(1, 2000), 16, 100000, 128),
    )
    for scale, eps, n_fold, eta, w_pow, k_bits, win_mul in specs:
        h_exp = Fraction(2 * n_fold, n_fold - 1)
        e1 = -eta
        e2 = Fraction(-1, 4) + eta + (Fraction(9, 2) + Fraction(n_fold, n_fold - 1)) * eps
        e3 = Fraction(-1, 4) - Fraction(1, 2) * eta + Fraction(5, 2) * eps
        e_tail = -(n_fold - 1) * eta + (2 * n_fold - (n_fold - 1) * h_exp) * eps
        scaled = tuple(math.ceil(scale * z) for z in (e1, e2, e3, e_tail))

        p_num, p_den = 9 * (n_fold - 1) + 2 * n_fold, 2 * (n_fold - 1)
        c2_ok = (((32768 * 32768 * 864) ** (n_fold - 1)) * (5 ** p_num) < (1 << (68 * (n_fold - 1))))
        c3_ok = (65536 * 65536 * (5 ** 5) < (1 << 44))
        b1 = 1 + (k_bits * scaled[0]) // scale
        b2 = 34 + (k_bits * scaled[1]) // scale
        b3 = 22 + (k_bits * scaled[2]) // scale
        target_b = -2 * w_pow - 2
        def p2f(ex):
            return Fraction(1 << ex, 1) if ex >= 0 else Fraction(1, 1 << (-ex))
        sum_ok = (p2f(b1) + p2f(b2) + p2f(b3) < p2f(target_b))
        tail_b = 1 + n_fold * w_pow + (k_bits * scaled[3]) // scale
        tail_ok = (tail_b < -2)
        win_sq = Fraction(64 * win_mul, 1 << w_pow) < 1
        ensure(p_den > 0 and c2_ok and c3_ok and sum_ok and tail_ok and win_sq, "analytic cap failure")
        results.append(scaled)
    return f3_hi_sq and f3_lo_sq and part_sum_ok, tuple(results)


def prod_a6_smooth_anchor_lift(k, r, m, p, e_slots):
    q0 = 1
    tmp = m
    while tmp % p == 0:
        tmp //= p
        q0 *= p
    anchors = tuple(j for j in range(k) if math.gcd(r - j, m) >= k)
    min_digit = (k // q0) % p
    allowed = set(range(min_digit, p))
    for j in e_slots:
        g = math.gcd(r - j, m)
        if (r - j) % q0 == 0 and g * p >= k:
            allowed.discard((j // q0) % p)
    inv_m1 = egcd_inv(m // q0, p)
    r_digit = (r // q0) % p
    branches = sorted(r + m * (((d - r_digit) * inv_m1) % p) for d in allowed)
    return anchors, branches


def prod_b1_forest_partitions(h):
    def gen(rem, cap):
        if rem == 0:
            yield ()
            return
        for first in range(min(rem, cap), 0, -1):
            for rest in gen(rem - first, first):
                yield (first,) + rest

    parts = list(gen(h, h))
    by_p = {}
    for pt in parts:
        p_val = h - len(pt)
        by_p[p_val] = by_p.get(p_val, 0) + 1
    safe_ok = True
    for p_val in range(h):
        for q_val in range(h):
            if min(p_val, q_val) <= 3 and p_val + q_val <= h + 1:
                max_z = min(p_val, q_val) // 2
                if max_z >= 2 or (max_z == 1 and p_val + q_val >= h + 2):
                    safe_ok = False
    return parts, by_p, safe_ok


def prod_b2_bad_interface_census(p, q):
    labels = tuple(range(12))
    left_m = {(2 * idx, 2 * idx + 1) for idx in range(p)}
    weight = (1 << q) * math.factorial(q) * math.factorial(12 - 2 * q)
    hist = [0, 0, 0, 0, 0]

    for sub in it.combinations(labels, 2 * q):
        sub_set = set(sub)
        for right_m in enum_matchings(sub):
            if any(edge in left_m for edge in right_m):
                hist[0] += weight
                continue
            nbrs = [[] for _ in labels]
            for a, b in left_m:
                nbrs[a].append(b)
                nbrs[b].append(a)
            for a, b in right_m:
                nbrs[a].append(b)
                nbrs[b].append(a)
            seen = [False] * 12
            z_closed = 0
            has_mixed = False
            for start in labels:
                if seen[start]:
                    continue
                stack = [start]
                seen[start] = True
                comp = []
                while stack:
                    cur = stack.pop()
                    comp.append(cur)
                    for nxt in nbrs[cur]:
                        if not seen[nxt]:
                            seen[nxt] = True
                            stack.append(nxt)
                lack_l = sum(1 for v in comp if v >= 2 * p)
                lack_r = sum(1 for v in comp if v not in sub_set)
                if lack_l == 0 and lack_r == 0:
                    z_closed += 1
                if lack_l == 1 and lack_r == 1:
                    has_mixed = True
            b_cost = 1 if has_mixed else 2
            hist[z_closed + b_cost] += weight
    phys_bad = (hist[3] + hist[4]) // (1 << (p + q))
    return hist, phys_bad


def prod_b3_walecki_lifting_check(v, m_values):
    def edge_table(m):
        mod_n = 2 * m
        inf_v = 2 * m
        tbl = {}
        for c in range(m):
            cyc = [inf_v, c]
            for step in range(1, m):
                cyc.append((c - step) % mod_n)
                cyc.append((c + step) % mod_n)
            cyc.append((c - m) % mod_n)
            ln = len(cyc)
            for pos in range(ln):
                u = cyc[(pos - 1) % ln]
                w = cyc[pos]
                tbl[(u, w)] = (c, pos, 0)
                tbl[(w, u)] = (c, pos, 1)
        return tbl

    ref = edge_table(m_values[0])
    for m in m_values[1:]:
        cur = edge_table(m)
        for x in range(v):
            for y in range(x + 1, v):
                c0, p0, d0 = ref[(x, y)]
                c1, p1, d1 = cur[(x, y)]
                if (c0, p0, d0) != (c1, p1, d1) or c0 != (x + y + 1) // 2 or d0 + ref[(y, x)][2] != 1:
                    return False
    return True


def prod_b4_k7_ceiling():
    all_edges = list(it.combinations(range(7), 2))
    e_idx = {e: i for i, e in enumerate(all_edges)}
    cyc_map = {}
    for perm in it.permutations(range(1, 7)):
        if perm[0] < perm[-1]:
            cyc = (0,) + perm
            mask = 0
            for k in range(7):
                u, w = cyc[k - 1], cyc[k]
                mask |= 1 << e_idx[(u, w) if u < w else (w, u)]
            cyc_map[mask] = cyc

    univ = list(enum_matchings(tuple(range(12))))
    u_map = {p: i for i, p in enumerate(univ)}
    twins = ((1, 2), (3, 4), (5, 6), (7, 8), (9, 10))
    rep = list(range(len(univ)))
    for i in range(len(univ)):
        if rep[i] != i:
            continue
        orb = {i}
        for a, b in twins:
            for cur_i in tuple(orb):
                swapped = []
                for x, y in univ[cur_i]:
                    nx = b if x == a else (a if x == b else x)
                    ny = b if y == a else (a if y == b else y)
                    swapped.append((nx, ny))
                orb.add(u_map[canon_matching(swapped)])
        leader = min(orb)
        for k in orb:
            rep[k] = leader

    full_mask = (1 << 21) - 1
    masks = sorted(cyc_map)
    color_hist = [0, 0, 0, 0]
    best_colors = [0] * len(univ)
    ports = [0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6]
    for i, m1 in enumerate(masks):
        for j in range(i + 1, len(masks)):
            m2 = masks[j]
            if m1 & m2:
                continue
            m3 = full_mask ^ m1 ^ m2
            if m3 <= m2 or m3 not in cyc_map:
                continue
            edge_dir = {}
            for col, mk in enumerate((m1, m2, m3)):
                cyc = cyc_map[mk]
                for pos in range(7):
                    u, w = cyc[pos - 1], cyc[pos]
                    edge_dir[(u, w)] = (col, pos, 0)
                    edge_dir[(w, u)] = (col, pos, 1)
            by_col = {}
            for k in range(0, 12, 2):
                col, pos, rev = edge_dir[(ports[k], ports[k + 1])]
                by_col.setdefault(col, []).append((pos, k + rev, k + 1 - rev))
            pairs = []
            for items in by_col.values():
                items.sort()
                for idx, (_, enter_lbl, _) in enumerate(items):
                    pairs.append((items[idx - 1][2], enter_lbl))
            r_id = rep[u_map[canon_matching(pairs)]]
            n_col = len(by_col)
            if n_col > best_colors[r_id]:
                best_colors[r_id] = n_col
            color_hist[n_col] += 1
    cov = tuple(sum(1 for r_id in rep if best_colors[r_id] >= thr) for thr in (1, 2, 3))
    return len(cyc_map), sum(color_hist), color_hist, cov


def prod_b5_common_libraries(parts_to_run, max_v9):
    n_labels = 2 * sum(parts_to_run[0])
    univ = list(enum_matchings(tuple(range(n_labels))))
    u_idx = {p: i for i, p in enumerate(univ)}

    out_libs = []
    for part in parts_to_run:
        ports, twins, cur_v = [], [], 0
        for plen in part:
            for step in range(plen):
                if step > 0:
                    twins.append((len(ports) - 1, len(ports)))
                ports.append(cur_v + step)
                ports.append(cur_v + step + 1)
            cur_v += plen + 1
        v_cnt = cur_v
        rep = list(range(len(univ)))
        for i in range(len(univ)):
            if rep[i] != i:
                continue
            orb = {i}
            for a, b in twins:
                mp = list(range(n_labels))
                mp[a], mp[b] = b, a
                for cur_i in tuple(orb):
                    orb.add(u_idx[canon_matching((mp[x], mp[y]) for x, y in univ[cur_i])])
            for k in orb:
                rep[k] = i

        tot_perm = math.factorial(v_cnt)
        lim = tot_perm if v_cnt <= 8 else max_v9
        if lim >= tot_perm:
            embs = list(it.permutations(range(v_cnt)))
        else:
            embs = []
            for idx in range(lim):
                rk = (3803 * idx) % tot_perm
                rem_pool = list(range(v_cnt))
                p_list = []
                for f in range(v_cnt - 1, -1, -1):
                    q, rk = divmod(rk, math.factorial(f))
                    p_list.append(rem_pool.pop(q))
                embs.append(tuple(p_list))

        min_col = [n_labels] * len(univ)
        for m in range(v_cnt // 2, v_cnt + 1):
            mod_n = 2 * m
            dirs = {}
            for c in range(m):
                cyc = [mod_n, c]
                for step in range(1, m):
                    cyc.append((c - step) % mod_n)
                    cyc.append((c + step) % mod_n)
                cyc.append((c - m) % mod_n)
                for pos, w in enumerate(cyc):
                    u = cyc[pos - 1]
                    dirs[(u, w)] = (c, pos, 0)
                    dirs[(w, u)] = (c, pos, 1)
            best = [0] * len(univ)
            for emb in embs:
                by_c = {}
                for k in range(0, n_labels, 2):
                    c, pos, rev = dirs[(emb[ports[k]], emb[ports[k + 1]])]
                    by_c.setdefault(c, []).append((pos, k + rev, k + 1 - rev))
                pairs = []
                for cuts in by_c.values():
                    cuts.sort()
                    for idx, (_, ent, _) in enumerate(cuts):
                        pairs.append((cuts[idx - 1][2], ent))
                lid = rep[u_idx[canon_matching(pairs)]]
                nc = len(by_c)
                if nc > best[lid]:
                    best[lid] = nc
            min_col = [min(prev, best[r_id]) for prev, r_id in zip(min_col, rep)]
        out_libs.append(min_col)
    return univ, u_idx, out_libs


def prod_b6_gate_8_4(u_idx, libs):
    labels = tuple(range(12))
    sub_stats = [[] for _ in range(len(libs))]
    for sub8 in it.combinations(labels, 8):
        s_set = set(sub8)
        comp4 = tuple(x for x in labels if x not in s_set)
        p8 = list(enum_matchings(sub8))
        p4 = list(enum_matchings(comp4))
        grid = [[u_idx[tuple(sorted(a + b))] for b in p4] for a in p8]
        for lib_i, lib in enumerate(libs):
            u1 = u2 = u3 = 0
            for row in grid:
                hits = (lib[row[0]] >= 3) + (lib[row[1]] >= 3) + (lib[row[2]] >= 3)
                if hits >= 1:
                    u1 += 1
                if hits >= 2:
                    u2 += 1
                if hits >= 3:
                    u3 += 1
            sub_stats[lib_i].append((u1, u2, u3))
    margins = []
    for lib_i in range(1, len(libs)):
        best_m = -105
        for thr in range(3):
            asc = sorted(st[thr] for st in sub_stats[lib_i])
            desc = sorted((st[2 - thr] for st in sub_stats[0]), reverse=True)
            cand = max(a + b - 105 for a, b in zip(asc, desc))
            if cand > best_m:
                best_m = cand
        margins.append(best_m)
    return margins


def prod_b7_dual_patch_6_6(u_idx, lib_p7):
    pm6 = list(enum_matchings(tuple(range(6))))
    pm6_idx = {p: i for i, p in enumerate(pm6)}
    s6_act = [
        tuple(pm6_idx[canon_matching((perm[x], perm[y]) for x, y in p)] for p in pm6)
        for perm in it.permutations(range(6))
    ]
    labels = tuple(range(12))
    all_6 = list(it.combinations(labels, 6))
    t_index = {s: idx for idx, s in enumerate(all_6)}
    tables = []
    for s6 in all_6:
        s_set = set(s6)
        c6 = tuple(x for x in labels if x not in s_set)
        left_p = list(enum_matchings(s6))
        right_p = list(enum_matchings(c6))
        rows = []
        for lp in left_p:
            mask = 0
            for j, rp in enumerate(right_p):
                if lib_p7[u_idx[tuple(sorted(lp + rp))]] >= 3:
                    mask |= (1 << j)
            rows.append(mask)
        tables.append(tuple(rows))

    full_720 = (1 << len(s6_act)) - 1
    uncovered_sets = []
    ones_counts = []
    for src_set in (PATCH_S1, PATCH_S2):
        src_rows = tables[t_index[src_set]]
        ones_counts.append(sum(bin(r).count("1") for r in src_rows))
        trans = []
        for r_mask in src_rows:
            dest_masks = [0] * 15
            for p_id, act in enumerate(s6_act):
                for col_i in range(15):
                    if r_mask & (1 << col_i):
                        dest_masks[act[col_i]] |= (1 << p_id)
            trans.append(tuple(dest_masks))
        bad_targets = []
        for t_id, dst_rows in enumerate(tables):
            pair_ok = []
            for dm in trans:
                row_compat = []
                for d_mask in dst_rows:
                    acc = 0
                    for j in range(15):
                        if d_mask & (1 << j):
                            acc |= dm[j]
                    row_compat.append(acc)
                pair_ok.append(tuple(row_compat))
            miss = 0
            for act in s6_act:
                covered = 0
                for r_i, target_r in enumerate(act):
                    covered |= pair_ok[r_i][target_r]
                    if covered == full_720:
                        break
                miss += bin(full_720 ^ covered).count("1")
            ensure(miss in (0, 518400), "partial 6|6 target coverage detected")
            if miss == 518400:
                bad_targets.append(all_6[t_id])
        uncovered_sets.append(tuple(bad_targets))

    inter_sizes = sorted({len(set(a) & set(b)) for a in uncovered_sets[0] for b in uncovered_sets[1]})
    s_overlap = len(set(PATCH_S1) & set(PATCH_S2))
    disjoint_ok = (s_overlap not in inter_sizes)
    return tuple(ones_counts), uncovered_sets[0], uncovered_sets[1], tuple(inter_sizes), s_overlap, disjoint_ok


def prod_b8_sync_port_reduction(m_val, t_add):
    n_verts = 2 * m_val + 1
    mod_n = 2 * m_val
    inf_v = 2 * m_val
    cycles = []
    for c in range(m_val):
        cyc = [inf_v, c]
        for step in range(1, m_val):
            cyc.append((c - step) % mod_n)
            cyc.append((c + step) % mod_n)
        cyc.append((c - m_val) % mod_n)
        cycles.append(cyc)

    base_edges = {(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 6)}
    forbidden = set(range(7))
    touched_colors = set()
    for col, cyc in enumerate(cycles):
        for idx in range(n_verts):
            u, w = cyc[idx - 1], cyc[idx]
            e = (u, w) if u < w else (w, u)
            if e in base_edges:
                touched_colors.add(col)

    untouched = [c for c in range(m_val) if c not in touched_colors]
    ensure(len(untouched) >= t_add, "insufficient untouched colors")
    picked = []
    for j in range(t_add):
        cyc = cycles[untouched[j]]
        found = None
        for idx in range(n_verts):
            u, w = cyc[idx - 1], cyc[idx]
            if u not in forbidden and w not in forbidden:
                found = (u, w, idx)
                break
        ensure(found is not None, "no unforbidden rainbow edge")
        u, w, idx = found
        forbidden.add(u)
        forbidden.add(w)
        path_l = cyc[idx:] + cyc[:idx]
        picked.append((untouched[j], u, w, path_l))

    merged_ok = True
    for _, u, w, path_l in picked:
        path_r = [x + n_verts for x in reversed(path_l)]
        stitched = path_l + path_r
        if len(stitched) != 2 * n_verts or len(set(stitched)) != 2 * n_verts:
            merged_ok = False
        if stitched[0] != w or stitched[n_verts - 1] != u or stitched[n_verts] != u + n_verts:
            merged_ok = False
    return merged_ok, len(picked), len(forbidden)


def prod_b9_shared_endpoint_bags(bags, ext_edges, init_j):
    v_to_bag = {v: b_i for b_i, bg in enumerate(bags) for v in bg}

    def conn_comps(edge_set):
        adj = {}
        for a, b in edge_set:
            adj.setdefault(a, []).append(b)
            adj.setdefault(b, []).append(a)
        seen = set()
        comps = []
        for start in sorted(adj):
            if start in seen:
                continue
            stack = [start]
            seen.add(start)
            cur = set()
            while stack:
                u = stack.pop()
                cur.add(u)
                for w in adj[u]:
                    if w not in seen:
                        seen.add(w)
                        stack.append(w)
            comps.append(frozenset(cur))
        return comps

    deg = {v: 0 for v in v_to_bag}
    for a, b in ext_edges:
        deg[a] += 1
        deg[b] += 1
    h_comps = conn_comps(ext_edges)
    c0 = 0
    bip_edges = set()
    for idx, comp in enumerate(h_comps):
        odds = [v for v in comp if deg[v] % 2 == 1]
        if not odds:
            c0 += 1
        else:
            for v in odds:
                bip_edges.add((-(idx + 1), v_to_bag[v]))
    c_target = c0 + len(conn_comps(bip_edges))

    cur_j = [set(s) for s in init_j]
    switches = 0
    while True:
        f_edges = set(ext_edges)
        for s in cur_j:
            f_edges |= s
        f_comps = conn_comps(f_edges)
        comp_id = {v: idx for idx, comp in enumerate(f_comps) for v in comp}
        did_swap = False
        for b_i, m_set in enumerate(cur_j):
            m_list = sorted(m_set)
            for i in range(len(m_list)):
                for j in range(i + 1, len(m_list)):
                    a, b = m_list[i]
                    c, d = m_list[j]
                    if comp_id[a] != comp_id[c]:
                        e1 = (a, c) if a < c else (c, a)
                        e2 = (b, d) if b < d else (d, b)
                        ensure(e1 not in f_edges and e2 not in f_edges, "parallel edge on switch")
                        cur_j[b_i] = (m_set - {(a, b), (c, d)}) | {e1, e2}
                        switches += 1
                        did_swap = True
                        break
                if did_swap:
                    break
            if did_swap:
                break
        if not did_swap:
            break

    final_f = set(ext_edges)
    for s in cur_j:
        final_f |= s
    final_comps = conn_comps(final_f)
    v_pos = sum(1 for v, d in deg.items() if d > 0)
    odd_total = sum(1 for v, d in deg.items() if d % 2 == 1)
    r_rank = len(ext_edges) + (odd_total // 2) - v_pos

    rem = set(final_f)
    extracted = []
    while rem:
        adj = {}
        for a, b in rem:
            adj.setdefault(a, []).append(b)
            adj.setdefault(b, []).append(a)
        start = min(adj)
        prev, cur = start, min(adj[start])
        path = [start]
        pos_map = {start: 0}
        while cur not in pos_map:
            pos_map[cur] = len(path)
            path.append(cur)
            nxt_cands = [w for w in adj[cur] if w != prev]
            prev, cur = cur, min(nxt_cands)
        cyc = path[pos_map[cur]:]
        extracted.append(cyc)
        for k in range(len(cyc)):
            u, w = cyc[k - 1], cyc[k]
            rem.remove((u, w) if u < w else (w, u))
    return len(final_comps), c_target, r_rank, switches, len(extracted)


def prod_b10_nonclique_extensions(r_bip, n_odd):
    m_size = 2 * r_bip
    bip_edges = set()
    ham_cycles = []
    for k in range(r_bip):
        s_even, s_odd = 2 * k, 2 * k + 1
        cyc = []
        cur_a = 0
        for _ in range(m_size):
            b_node = m_size + ((cur_a + s_odd) % m_size)
            cyc.append(cur_a)
            cyc.append(b_node)
            nxt_a = ((b_node - m_size) - s_even) % m_size
            e1 = (cur_a, b_node)
            e2 = (nxt_a, b_node)
            bip_edges.add(e1)
            bip_edges.add(e2)
            cur_a = nxt_a
        ensure(cur_a == 0 and len(set(cyc)) == 2 * m_size, "non-Hamiltonian K_{2r,2r} pair")
        ham_cycles.append(cyc)
    bip_ok = (len(bip_edges) == m_size * m_size) and (len(ham_cycles) == r_bip)

    k5_rem = {e for e in it.combinations(range(5), 2) if e not in {(0, 1), (1, 2), (0, 2)}}
    c3 = {(0, 3), (3, 4), (0, 4)}
    c4 = {(1, 3), (2, 3), (2, 4), (1, 4)}
    k5_ok = (c3.isdisjoint(c4)) and ((c3 | c4) == k5_rem)

    bhp_lengths = [3, n_odd - 3] + [n_odd] * ((n_odd - 3) // 2)
    bhp_ok = (
        n_odd >= 7
        and (n_odd % 2 == 1)
        and all(3 <= ln <= n_odd for ln in bhp_lengths)
        and sum(bhp_lengths) == (n_odd * (n_odd - 1)) // 2
        and (len(bhp_lengths) - 1) == (n_odd - 1) // 2
    )
    return bip_ok and k5_ok and bhp_ok, len(ham_cycles), len(bhp_lengths) - 1
# END_PROD


MUTATIONS = {
    "prod_a1_kummer_anomalies": (
        ("696620286e5f76616c2025207029203c20286b5f76616c20252070293a",
         "696620286e5f76616c2025207029203c3d20286b5f76616c20252070293a"),
        ("69662061203c20323a",
         "69662061203c20333a"),
    ),
    "prod_a2_poly_quotient_elim": (
        ("535f706f6c79203d20705f61646428705f61646428412c20522c20313632292c204c5f7661722c2031363229",
         "535f706f6c79203d20705f61646428705f61646428412c20522c20313632292c204c5f7661722c2031363129"),
        ("28312c20302c20302c2030293a203434353034353033322c",
         "28312c20302c20302c2030293a203434353034353033332c"),
    ),
    "prod_a3_prime_power_rail": (
        ("635f76616c203d20313632202a20745f76616c202b203831202a20645f76616c202a202832202a20625f76616c202d203129",
         "635f76616c203d20313632202a20745f76616c202b203831202a20645f76616c202a202832202a20625f76616c202b203129"),
        ("686f6c655f70726f64202a3d202832202a20286a202b20312929",
         "686f6c655f70726f64202a3d202832202a206a29"),
    ),
    "prod_a4_short_smooth_band": (
        ("68203d20283633202a206b29202f2f203634",
         "68203d20283631202a206b29202f2f203634"),
        ("795f6e756d203d2063202a202861202d2074202d203129202a202861202b2074202b203129",
         "795f6e756d203d2063202a202861202d2074202d203229202a202861202b2074202b203129"),
    ),
    "prod_a5_exp_sum_and_cap": (
        ("6531203d202d657461",
         "6531203d20657461"),
        ("7461726765745f62203d202d32202a20775f706f77202d2032",
         "7461726765745f62203d202d32202a20775f706f77202d2036"),
    ),
    "prod_a6_smooth_anchor_lift": (
        ("6966206d6174682e6763642872202d206a2c206d29203e3d206b",
         "6966206d6174682e6763642872202b206a2c206d29203e3d206b"),
        ("6966202872202d206a292025207130203d3d203020616e642067202a2070203e3d206b3a",
         "6966202872202d206a292025207130203d3d203020616e642067202a2070203e2032202a206b3a"),
    ),
    "prod_b1_forest_partitions": (
        ("705f76616c203d2068202d206c656e28707429",
         "705f76616c203d2068202d206c656e28707429202d2031"),
        ("6966206d696e28705f76616c2c20715f76616c29203c3d203320616e6420705f76616c202b20715f76616c203c3d2068202b20313a",
         "6966206d696e28705f76616c2c20715f76616c29203c3d203420616e6420705f76616c202b20715f76616c203c3d2068202b20323a"),
    ),
    "prod_b2_bad_interface_census": (
        ("625f636f7374203d2031206966206861735f6d6978656420656c73652032",
         "625f636f7374203d2032206966206861735f6d6978656420656c73652031"),
        ("706879735f626164203d2028686973745b335d202b20686973745b345d29202f2f202831203c3c202870202b20712929",
         "706879735f626164203d20686973745b335d202f2f202831203c3c202870202b20712929"),
    ),
    "prod_b3_walecki_lifting_check": (
        ("74626c5b28772c2075295d203d2028632c20706f732c203129",
         "74626c5b28772c2075295d203d2028632c20706f732c203029"),
        ("633020213d202878202b2079202b203129202f2f2032",
         "633020213d202878202b207929202f2f2032"),
    ),
    "prod_b4_k7_ceiling": (
        ("6966206d33203c3d206d32206f72206d33206e6f7420696e206379635f6d61703a",
         "6966206d33203c2030206f72206d33206e6f7420696e206379635f6d61703a"),
        ("6966207065726d5b305d203c207065726d5b2d315d3a",
         "6966207065726d5b305d203c3d207065726d5b315d3a"),
    ),
    "prod_b5_common_libraries": (
        ("6966206e63203e20626573745b6c69645d3a",
         "6966206e63203c20626573745b6c69645d3a"),
        ("6d696e5f636f6c203d205b6d696e28707265762c20626573745b725f69645d2920666f7220707265762c20725f696420696e207a6970286d696e5f636f6c2c20726570295d",
         "6d696e5f636f6c203d205b6d617828707265762c20626573745b725f69645d2920666f7220707265762c20725f696420696e207a6970286d696e5f636f6c2c20726570295d"),
    ),
    "prod_b6_gate_8_4": (
        ("64657363203d20736f72746564282873745b32202d207468725d20666f7220737420696e207375625f73746174735b305d292c20726576657273653d5472756529",
         "64657363203d20736f72746564282873745b32202d207468725d20666f7220737420696e207375625f73746174735b305d292c20726576657273653d46616c736529"),
        ("63616e64203d206d61782861202b2062202d2031303520666f7220612c206220696e207a6970286173632c20646573632929",
         "63616e64203d206d696e2861202b2062202d2031303520666f7220612c206220696e207a6970286173632c20646573632929"),
    ),
    "prod_b7_dual_patch_6_6": (
        ("646573745f6d61736b735b6163745b636f6c5f695d5d207c3d202831203c3c20705f696429",
         "646573745f6d61736b735b6163745b636f6c5f695d5d203d202831203c3c20705f696429"),
        ("735f6f7665726c6170203d206c656e287365742850415443485f5331292026207365742850415443485f53322929",
         "735f6f7665726c6170203d206c656e287365742850415443485f533129207c207365742850415443485f53322929"),
    ),
    "prod_b8_sync_port_reduction": (
        ("69662075206e6f7420696e20666f7262696464656e20616e642077206e6f7420696e20666f7262696464656e3a",
         "6966207520696e20666f7262696464656e20616e642077206e6f7420696e20666f7262696464656e3a"),
        ("706174685f72203d205b78202b206e5f766572747320666f72207820696e20726576657273656428706174685f6c295d",
         "706174685f72203d205b78202b206e5f766572747320666f72207820696e20706174685f6c5d"),
    ),
    "prod_b9_shared_endpoint_bags": (
        ("635f746172676574203d206330202b206c656e28636f6e6e5f636f6d7073286269705f65646765732929",
         "635f746172676574203d206330202b2032202a206c656e28636f6e6e5f636f6d7073286269705f65646765732929"),
        ("725f72616e6b203d206c656e286578745f656467657329202b20286f64645f746f74616c202f2f203229202d20765f706f73",
         "725f72616e6b203d206c656e286578745f656467657329202b206f64645f746f74616c202d20765f706f73"),
    ),
    "prod_b10_nonclique_extensions": (
        ("735f6576656e2c20735f6f6464203d2032202a206b2c2032202a206b202b2031",
         "735f6576656e2c20735f6f6464203d2032202a206b2c2032202a206b"),
        ("616e6420286c656e286268705f6c656e6774687329202d203129203d3d20286e5f6f6464202d203129202f2f2032",
         "616e6420286c656e286268705f6c656e6774687329202d203129203d3d20286e5f6f6464202b203129202f2f2032"),
    ),
}

def probe_kernel(ns, fn_name):
    if fn_name == "prod_a1_kummer_anomalies":
        anom12, box12 = ns[fn_name](12)
        exp12 = sorted(t for t in KNOWN_1094 if t[1] <= 12)
        ensure(anom12 == exp12 and box12 == 325, "probe a1 failed")
    elif fn_name == "prod_a2_poly_quotient_elim":
        ok_p, s_x, u_x = ns[fn_name](220, 7)
        ensure(ok_p and s_x == 1224 and u_x == 296064, "probe a2 failed")
    elif fn_name == "prod_a3_prime_power_rail":
        ok_r0, hp0, kf0, tm0, re0 = ns[fn_name](3, 5, 0, 2)
        ok_r1, _, _, _, _ = ns[fn_name](3, 5, 1, 2)
        ensure(ok_r0 and ok_r1 and hp0 == 23040 and kf0 == 100663294 and tm0 == 33, "probe a3 failed")
        ensure(re0 == 114841789357096958, "probe a3 endpoint failed")
    elif fn_name == "prod_a4_short_smooth_band":
        k20 = 1 << 20
        n20 = math.isqrt(k20 ** 5) // 6
        ok_s1, _ = ns[fn_name](k20, n20)
        ok_s2, _ = ns[fn_name](33, 962)
        ensure(ok_s1 and not ok_s2, "probe a4 failed")
    elif fn_name == "prod_a5_exp_sum_and_cap":
        ok_e, sc = ns[fn_name]()
        ensure(ok_e and sc == ((-30, -70, -915, -90), (-63, -162, -17356, -3969)), "probe a5 failed")
    elif fn_name == "prod_a6_smooth_anchor_lift":
        for k_v, r_v, m_v, p_v, q_v, e_anc in ((8, 17, 72, 3, 9, (1, 5)), (8, 9, 24, 3, 3, (1,))):
            anc, br = ns[fn_name](k_v, r_v, m_v, p_v, (0, 2, 6))
            ref_br = [
                a for a in range(r_v, m_v * p_v, m_v)
                if (a // q_v) % p_v >= (k_v // q_v) % p_v
                and all((r_v - j) % q_v != 0 or (a - j) % (q_v * p_v) != 0 or math.gcd(r_v - j, m_v) * p_v < k_v
                        for j in (0, 2, 6))
            ]
            ensure(anc == e_anc and br == ref_br, "probe a6 failed")
    elif fn_name == "prod_b1_forest_partitions":
        pts6, by_p6, safe6 = ns[fn_name](6)
        ensure(len(pts6) == 11 and by_p6 == {0: 1, 1: 1, 2: 2, 3: 3, 4: 3, 5: 1} and safe6, "probe b1 failed")
    elif fn_name == "prod_b2_bad_interface_census":
        h55, pb55 = ns[fn_name](5, 5)
        ensure(h55 == [152417280, 176947200, 128286720, 20889600, 460800] and pb55 == 20850, "probe b2 failed")
    elif fn_name == "prod_b3_walecki_lifting_check":
        ensure(ns[fn_name](7, (7, 8, 12)), "probe b3 failed")
    elif fn_name == "prod_b4_k7_ceiling":
        c_cnt, d_cnt, chist, cov7 = ns[fn_name]()
        ensure((c_cnt, d_cnt, chist, cov7) == (360, 960, [0, 8, 248, 704], (6045, 6044, 5084)), "probe b4 failed")
    elif fn_name == "prod_b5_common_libraries":
        _, _, mini_libs = ns[fn_name](((2, 1),), 120)
        ensure(mini_libs[0] == [0, 2, 2, 0, 2, 2, 0, 0, 0, 1, 2, 2, 1, 2, 2], "probe b5 failed")
    elif fn_name == "prod_b6_gate_8_4":
        m_fast = ns[fn_name](_CACHE["idx12"], (_CACHE["lib_p7"], _CACHE["lib_51"]))
        ensure(m_fast == [27], "probe b6 failed")
    elif fn_name == "prod_b7_dual_patch_6_6":
        ones, b_s1, b_s2, inters, ov, disj = ns[fn_name](_CACHE["idx12"], _CACHE["lib_p7"])
        ensure(ones == (160, 153) and b_s1 == EMPTY_T4 and b_s2 == EMPTY_T4, "probe b7 targets failed")
        ensure(inters == (0, 1, 5, 6) and ov == 4 and disj, "probe b7 atoms failed")
    elif fn_name == "prod_b8_sync_port_reduction":
        ok_red, n_pk, n_fb = ns[fn_name](12, 2)
        ensure(ok_red and n_pk == 2 and n_fb == 11, "probe b8 failed")
    elif fn_name == "prod_b9_shared_endpoint_bags":
        bags = ((0, 1, 2, 3), (4, 5, 6, 7), (8, 9, 10, 11), (12, 13, 14))
        ext = {(0, 12), (4, 12), (1, 5), (2, 8), (3, 9)}
        loc = [{(0, 1), (2, 3)}, {(4, 5)}, {(8, 9)}, set()]
        fc1, ct1, rk1, sw1, ex1 = ns[fn_name](bags, ext, loc)
        fc2, ct2, rk2, sw2, ex2 = ns[fn_name](bags, {(0, 4), (4, 12), (0, 12), (1, 5), (5, 9), (1, 9)},
                                              [set(), set(), set(), set()])
        ensure((fc1, ct1, rk1, sw1, ex1) == (1, 1, 0, 1, 1) and (fc2, ct2, rk2, sw2, ex2) == (2, 2, 0, 0, 2),
               "probe b9 failed")
    elif fn_name == "prod_b10_nonclique_extensions":
        ok_ext, hc_cnt, bhp_cnt = ns[fn_name](3, 9)
        ensure(ok_ext and hc_cnt == 3 and bhp_cnt == 4, "probe b10 failed")
    else:
        raise CheckError("unknown probe target: " + fn_name)


def run_full_audit():
    anom35, _ = prod_a1_kummer_anomalies(35)
    ensure(tuple(anom35) == sorted(KNOWN_1094) or set(anom35) == set(KNOWN_1094), "full #1094 anomalies mismatch")
    ensure(len(anom35) == 14 and set(anom35) == set(KNOWN_1094), "exact 14 anomalies failed")

    for k in range(31, 70):
        for r in (1, 2, 3, 4):
            a = k + r
            i = (r - 2) % (k + 1)
            if 1 <= i <= k - 2:
                ensure(math.comb(k - 1, i) % a != 0, "small r<=4 escaped for k>=31")

    ok_p, _, _ = prod_a2_poly_quotient_elim(289, 19)
    ensure(ok_p, "6-layer polynomial identity failed")
    k_192 = 1 << 192
    x_top = 1 << 147
    u_bound = 620000 * x_top + (1437696 * (x_top ** 5)) // (k_192 ** 3)
    ensure(u_bound < k_192 + 5 and 30000000000 * x_top < k_192 + 6, "layer 5-6 asymptotic bounds failed")

    for d_v in range(1, 9):
        for t_v in range(1, 2 * d_v + 3):
            for b_v in (0, 1):
                ok_r, hp, _, _, _ = prod_a3_prime_power_rail(d_v, t_v, b_v, 1)
                ensure(ok_r and hp == 23040, "prime power rail failed")

    k20 = 1 << 20
    n20_max = math.isqrt(k20 ** 5) // 6
    for n_test in (2 * k20, k20 * k20, n20_max - 1, n20_max):
        ok_s, _ = prod_a4_short_smooth_band(k20, n_test)
        ensure(ok_s, "short smooth band boundary failed")

    ok_exp, scaled_ab = prod_a5_exp_sum_and_cap()
    ensure(ok_exp, "exponential sum / convolution cap check failed")
    for t_base, p_k, p_c, num_p, den_p in ((1 << 48, 100, 54, 127, 50), (1 << 500, 200, 109, 509, 200)):
        k_big = t_base ** p_k
        c_big = t_base ** p_c
        n_big = c_big * ((k_big // 2) ** 2)
        y_big = n_big - c_big
        ensure(n_big - k_big < y_big < n_big and (n_big ** den_p) <= (k_big ** num_p), "big smooth witness failed")

    for k_s, m_s, p_s in ((7, 56, 2), (8, 72, 3), (11, 132, 5)):
        e_set = tuple(j for j in range(k_s) if j % 3 != 1)
        for r_s in range(0, m_s, 7):
            anc, br = prod_a6_smooth_anchor_lift(k_s, r_s, m_s, p_s, e_set)
            ref_anc = tuple(j for j in range(k_s) if any(m_s % d == 0 and (r_s - j) % d == 0 for d in range(k_s, m_s + 1)))
            q0 = 1
            tm = m_s
            while tm % p_s == 0:
                tm //= p_s
                q0 *= p_s
            ref_br = [
                a for a in range(r_s, m_s * p_s, m_s)
                if (a // q0) % p_s >= (k_s // q0) % p_s
                and all((r_s - j) % q0 != 0 or (a - j) % (q0 * p_s) != 0 or math.gcd(r_s - j, m_s) * p_s < k_s for j in e_set)
            ]
            ensure(anc == ref_anc and br == ref_br, "smooth anchor lift mismatch")

    parts6, _, safe6 = prod_b1_forest_partitions(6)
    ensure(len(parts6) == 11 and safe6, "forest partitions check failed")
    census_expect = {
        (3, 5): ([99532800, 331776000, 47001600, 691200, 0], 2700, 6),
        (4, 4): ([105053184, 336199680, 37306368, 442368, 0], 1728, 9),
        (4, 5): ([127134720, 265420800, 81838080, 4608000, 0], 9000, 6),
        (5, 5): ([152417280, 176947200, 128286720, 20889600, 460800], 20850, 1),
    }
    total_bad_phys = 0
    for pq, (ehist, ephys, mult) in census_expect.items():
        ghist, gphys = prod_b2_bad_interface_census(pq[0], pq[1])
        ensure(ghist == ehist and gphys == ephys and sum(ghist) == 479001600, "bad interface census mismatch")
        total_bad_phys += mult * gphys
    ensure(total_bad_phys == 106602, "total physical bad interfaces != 106602")

    for v_w in (7, 8, 9):
        ensure(prod_b3_walecki_lifting_check(v_w, (v_w, v_w + 1, v_w + 4, 2 * v_w)), "Walecki lifting failed")

    c7, d7, h7, cov7 = prod_b4_k7_ceiling()
    ensure((c7, d7, h7, cov7) == (360, 960, [0, 8, 248, 704], (6045, 6044, 5084)), "K7 ceiling failed")
    ensure(cov7[2] * 2 < 10395, "K7 3-color sum unexpectedly >= 10395")

    u12, idx12, libs7 = prod_b5_common_libraries(FOREST_7, 30240)
    _CACHE["u12"] = u12
    _CACHE["idx12"] = idx12
    _CACHE["lib_p7"] = libs7[0]
    _CACHE["lib_51"] = libs7[1]
    lib_table = [tuple(sum(1 for x in lb if x >= c) for c in (2, 3, 4)) for lb in libs7]
    want_table = [
        (4558, 4116, 0), (8217, 7240, 2420), (8011, 6954, 2460),
        (7369, 6176, 2236), (6817, 5881, 1580), (6491, 5581, 1580), (6177, 5303, 1622),
    ]
    ensure(lib_table == want_table, "7 common libraries mismatch")

    margins = prod_b6_gate_8_4(idx12, libs7)
    ensure(margins == [27, 23, 10, 5, 7, 5] and min(t[1] for t in lib_table[1:4]) * 2 > 10395, "8|4 gate mismatch")

    ones, b1, b2, inters, ov, disj = prod_b7_dual_patch_6_6(idx12, libs7[0])
    ensure(ones == (160, 153) and b1 == EMPTY_T4 and b2 == EMPTY_T4 and inters == (0, 1, 5, 6) and ov == 4 and disj,
           "6|6 dual-patch mismatch")

    for t_add in (1, 2, 3):
        ok_sync, pk, _ = prod_b8_sync_port_reduction(2 * t_add + 10, t_add)
        ensure(ok_sync and pk == t_add, "synchronous port reduction failed")

    bags_2 = ((0, 1), (2, 3), (4, 5))
    cross_pairs = [
        (a, b) for i in range(3) for j in range(i + 1, 3) for a in bags_2[i] for b in bags_2[j]
    ]
    valid_2 = 0
    for mask in range(1 << len(cross_pairs)):
        ext = {cross_pairs[idx] for idx in range(len(cross_pairs)) if mask & (1 << idx)}
        deg = {v: 0 for v in range(6)}
        for a, b in ext:
            deg[a] += 1
            deg[b] += 1
        odds = [[v for v in bg if deg[v] % 2 == 1] for bg in bags_2]
        if any(len(o) % 2 == 1 for o in odds):
            continue
        valid_2 += 1
        init_j = [{tuple(o)} if len(o) == 2 else set() for o in odds]
        fc, ct, rk, _, ex_c = prod_b9_shared_endpoint_bags(bags_2, ext, init_j)
        ensure(fc == ct and ex_c <= ct + rk, "3x2-bag exhaustive shared-endpoint failure")
    ensure(valid_2 == 1024, "3x2-bag valid count != 1024")

    for r_b in (1, 2, 3, 4):
        for n_o in (7, 9, 11, 15):
            ok_nc, _, _ = prod_b10_nonclique_extensions(r_b, n_o)
            ensure(ok_nc, "non-clique extension check failed")

    return {
        "anomalies_k35": len(anom35),
        "bad_interfaces_12cut": total_bad_phys,
        "fourier_scales": [list(x) for x in scaled_ab],
        "k7_ceiling": cov7[2],
        "margins_8_4": margins,
        "patch_6_6_ones": list(ones),
        "shared_endpoint_3bag_valid": valid_2,
    }


def hygiene_and_mutations():
    raw = Path(__file__).read_bytes()
    ensure(not raw.startswith(b"\xef\xbb\xbf") and b"\r" not in raw and raw.endswith(b"\n"), "UTF-8/LF violation")
    ensure(max(len(line) for line in raw.splitlines()) <= 240, "line > 240 bytes")
    src = raw.decode("utf-8", errors="strict")
    tree = ast.parse(src)
    for node in ast.walk(tree):
        ensure(not isinstance(node, (ast.Assert, ast.Div)), "forbidden assert or float division")
        ensure(type(node).__name__ != "Match", "forbidden Python 3.10 match")
        if isinstance(node, ast.Constant):
            ensure(not isinstance(node.value, (float, complex)), "forbidden float/complex constant")
        if isinstance(node, ast.Attribute):
            ensure(node.attr not in ("bit_count", "pairwise"), "forbidden Python 3.10+ attribute")
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow):
            ensure(not (isinstance(node.right, ast.UnaryOp) and isinstance(node.right.op, ast.USub)), "negative power")
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == "zip":
            ensure(not any(kw.arg == "strict" for kw in node.keywords), "forbidden zip(strict=...)")

    prod_block = src.split("# BEGIN_PROD\n", 1)[1].split("# END_PROD\n", 1)[0]
    top_funcs = {n.name: ast.get_source_segment(src, n) for n in tree.body if isinstance(n, ast.FunctionDef)}
    prod_funcs = {n.name for n in ast.parse(prod_block).body if isinstance(n, ast.FunctionDef)}
    allowed_other = {
        "ensure", "egcd_inv", "canon_matching", "enum_matchings",
        "probe_kernel", "run_full_audit", "hygiene_and_mutations", "main",
    }
    ensure(all(fn.startswith("prod_") for fn in prod_funcs), "non-prod function in PROD block")
    ensure(set(top_funcs) == (prod_funcs | allowed_other), "unclassified top-level function")
    ensure(prod_funcs == set(MUTATIONS), "AST production functions != MUTATIONS keys")
    loaded_names = {n.id for n in ast.walk(tree) if isinstance(n, ast.Name) and isinstance(n.ctx, ast.Load)}
    ensure(all(fn in loaded_names for fn in prod_funcs), "dead production function detected")

    for fn_name in sorted(prod_funcs):
        probe_kernel(globals(), fn_name)

    killed = 0
    for fn_name in sorted(prod_funcs):
        fn_src = top_funcs[fn_name]
        muts = MUTATIONS[fn_name]
        decoded = tuple((bytes.fromhex(oh).decode("ascii"), bytes.fromhex(nh).decode("ascii")) for oh, nh in muts)
        ensure(len(decoded) >= 2 and len({o for o, _ in decoded}) == len(decoded), "insufficient anchors: " + fn_name)
        for old, new in decoded:
            ensure(old != new and src.count(old) == 1 and fn_src.count(old) == 1, "non-unique anchor: " + old)
            mut_src = src.replace(old, new, 1)
            env = {"__name__": "mutant_run", "__file__": __file__}
            exec(compile(mut_src, __file__, "exec"), env)
            env["CheckError"] = CheckError
            env["_CACHE"] = _CACHE
            try:
                env["probe_kernel"](env, fn_name)
            except CheckError:
                killed += 1
            else:
                raise CheckError("mutant survived: " + fn_name + " :: " + old)
    return len(prod_funcs), killed


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    summary = run_full_audit()
    n_prod, n_killed = hygiene_and_mutations()
    summary["mutants_killed"] = n_killed
    summary["prod_kernels"] = n_prod
    summary["verdict"] = "ALL_INDEPENDENT_CHECKS_PASS"
    out_line = json.dumps(summary, sort_keys=True, separators=(",", ":"))
    digest = hashlib.sha256(out_line.encode("utf-8")).hexdigest()[:16]
    print(out_line)
    print("VERIFY_e1094_h12_aud_PASS sha256_16=" + digest)


if __name__ == "__main__":
    main()
