"""clean-room independent verifier for jc2_e889_2m4_aud independent audit of e889_47328 & jc2_2mod4."""
import ast
import hashlib
import json
import sys
from itertools import product
from math import comb, gcd, isqrt, prod
from pathlib import Path


class CheckError(Exception):
    pass


def require(cond, msg="verification check failed"):
    if not cond:
        raise CheckError(msg)


# BEGIN PRODUCTION
def tz2(n):
    if n == 0:
        return 999999
    m = abs(n)
    return (m & -m).bit_length() - 1


def vp_decompose(n, p):
    require(n > 0 and p >= 2, "invalid vp input")
    e = 0
    rem = n
    while rem % p == 0:
        e += 1
        rem //= p
    return e, rem


def sieve_primes(limit):
    require(limit >= 2, "sieve limit < 2")
    flags = bytearray([1]) * (limit + 1)
    flags[0] = 0
    flags[1] = 0
    for p in range(2, isqrt(limit) + 1):
        if flags[p]:
            step_count = (limit - p * p) // p + 1
            flags[p * p : limit + 1 : p] = bytes(step_count)
    return [i for i, f in enumerate(flags) if f]


def board_palette(period, primes_pool):
    out = []
    exp = 12 * period
    for p in primes_pool:
        if p <= 23:
            out.append(p)
        elif pow(2, exp, p) == 1 and pow(3, exp, p) == 1 and pow(5, exp, p) == 1:
            out.append(p)
    return out


def audit_palettes_and_norm(primes_5000):
    qs = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31)
    p840 = set(board_palette(840, primes_5000))
    require(len(p840) == 32, "base P_840 size mismatch")
    deltas = {}
    union_set = set(p840)
    for q in qs:
        pq = set(board_palette(840 * q, primes_5000))
        dq = pq - p840
        require(not (dq & (union_set - p840)), "non-disjoint delta board")
        deltas[q] = sorted(dq)
        union_set |= pq
    require(len(union_set) == 150 and len(p840) + sum(len(v) for v in deltas.values()) == 150, "150-prime union size mismatch")
    require(all(p in union_set for p in primes_5000 if p <= 81), "missing small prime <= 81")
    full_s = 840 * prod(qs)
    p_max = set(board_palette(full_s, primes_5000))
    require(len(p_max) == 221, "221-prime maximal board mismatch")
    extra = sorted(p_max - union_set)
    require(len(extra) == 71, "extra mixed-order count mismatch")
    for p in extra:
        needed = [q for q in qs if not all(pow(b, 12 * (full_s // q), p) == 1 for b in (2, 3, 5))]
        require(len(needed) == 2, "extra prime factor count != 2")
    max_d_exp_sum = 0
    for d in range(-29, 92):
        if d == 0:
            continue
        ad = abs(d)
        e2, r1 = vp_decompose(ad, 2)
        e3, r2 = vp_decompose(r1, 3)
        e5, _ = vp_decompose(r2, 5)
        require(e2 < 7 and e3 < 7 and e5 < 7, "2/3/5 valuation >= 7")
        if e2 + e3 + e5 > max_d_exp_sum:
            max_d_exp_sum = e2 + e3 + e5
    require(max_d_exp_sum == 6 and 21 + max_d_exp_sum + 1 < 60, "norm margin violated")
    h_val = 30 ** 7
    pair_cnt = 0
    nontriv_cnt = 0
    uniq_keys = set()
    for d in range(-29, 92):
        if d == 0:
            continue
        thr = d - 10 if d > 10 else 0
        cand = sorted(union_set | {p for p in primes_5000 if p <= thr})
        for p in cand:
            e_ord = (p - 1) // gcd(12, p - 1)
            if p > 5 and pow(-d, e_ord, p) != pow(h_val, e_ord, p):
                continue
            pair_cnt += 1
            hp, rem = vp_decompose(abs(d), p)
            if p not in (2, 3, 5) and hp == 0:
                nontriv_cnt += 1
                bases = [2, 3, 5]
                for b in (2, 3, 5):
                    _, rem = vp_decompose(rem, b)
                if rem > 1:
                    bases.append(rem)
                uniq_keys.add((p, tuple(bases)))
    require((pair_cnt, nontriv_cnt, len(uniq_keys)) == (3309, 2949, 1223), "3309/2949/1223 mismatch")
    return len(p840), len(union_set), len(p_max), max_d_exp_sum, pair_cnt, nontriv_cnt, len(uniq_keys)


def det_bareiss(mat):
    n = len(mat)
    if n == 0:
        return 1
    a = [list(row) for row in mat]
    require(all(len(r) == n for r in a), "non-square matrix")
    sign = 1
    prev = 1
    for k in range(n - 1):
        if a[k][k] == 0:
            swap_idx = -1
            for r in range(k + 1, n):
                if a[r][k] != 0:
                    swap_idx = r
                    break
            if swap_idx < 0:
                return 0
            a[k], a[swap_idx] = a[swap_idx], a[k]
            sign = -sign
        piv = a[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                a[i][j] = (a[i][j] * piv - a[i][k] * a[k][j]) // prev
            a[i][k] = 0
        prev = piv
    return sign * a[n - 1][n - 1]


def verify_row_lattice(basis_rows, cong_vec, index_m, radius):
    dim = len(basis_rows)
    require(dim >= 1 and len(cong_vec) == dim and index_m > 1, "bad lattice shape")
    require(all(len(row) == dim for row in basis_rows), "bad row length")
    for row in basis_rows:
        dot = sum(c * x for c, x in zip(cong_vec, row))
        require(dot % index_m == 0, "congruence gate failed")
    require(abs(det_bareiss(basis_rows)) == index_m, "determinant index gate failed")
    gram = [[sum(x * y for x, y in zip(r1, r2)) for r2 in basis_rows] for r1 in basis_rows]
    prev_minor = 1
    r_sq = radius * radius
    for k in range(1, dim + 1):
        sub = [row[:k] for row in gram[:k]]
        cur_minor = det_bareiss(sub)
        require(cur_minor > r_sq * prev_minor, "Gram-Schmidt minor gate failed")
        prev_minor = cur_minor
    return prev_minor


def padic_lift_check():
    checked = 0
    for p in (3, 5, 7, 11, 13):
        for e in (1, 2, 3):
            p_e = p ** e
            p_e1 = p_e * p
            p_2e = p_e * p_e
            exp0 = (p - 1) * (p ** (e - 1))
            require(pow(1 + p_e, exp0, p_2e) != 1, "p-adic sharpness failed")
            for k in range(-3, 4):
                for sgn in (-1, 1):
                    u = (sgn + k * p_e1) % p_2e
                    require(pow(u, exp0, p_2e) == 1, "p-adic lift failed")
                    checked += 1
    return checked


def enum_low_box55(primes_5000):
    cap = 1 << 55
    mod_m = 223092870
    class_a = {1, 9699691, 38798761, 58198141}
    h_val = 30 ** 7
    roots = []
    p2 = 1
    while p2 < cap:
        p23 = p2
        while p23 < cap:
            w = p23
            while w < cap:
                n_mod = (h_val * pow(w, 12, mod_m) - 29) % mod_m
                if n_mod in class_a:
                    roots.append(w)
                w *= 5
            p23 *= 3
        p2 *= 2
    roots.sort()
    require(len(roots) == 57, "57 root count mismatch")
    checksum = sum(w % 1000003 for w in roots)
    require(checksum == 23212582, "57 root checksum mismatch")
    hist = {}
    for w in roots:
        base_n = h_val * (w ** 12) - 29
        hit_j = -1
        for j in range(121):
            if j == 29:
                continue
            thr = j - 39 if j > 39 else 0
            val = base_n + j
            found = 0
            for p in primes_5000:
                if val % p == 0:
                    while val % p == 0:
                        val //= p
                    if p > thr:
                        found += 1
                        if found >= 4 or (found == 3 and val > 1):
                            break
                if p * p > val:
                    break
            if val > 1 and val > thr:
                found += 1
            if found >= 4:
                hit_j = j
                break
        require(hit_j >= 0, "unclosed low root in B=55")
        hist[hit_j] = hist.get(hit_j, 0) + 1
    expected_hist = {0: 7, 1: 22, 2: 5, 3: 3, 5: 13, 6: 5, 9: 2}
    require(hist == expected_hist, "first-j histogram mismatch")
    return len(roots), checksum, sorted(hist.items())


def dp_projection_audit(layer_sigs, init_one):
    rem1 = [0] * (len(layer_sigs) + 1)
    rem2 = [0] * (len(layer_sigs) + 1)
    c1 = 0
    c2 = 0
    for idx in range(len(layer_sigs) - 1, -1, -1):
        u1 = 0
        u2 = 0
        for s1, s2, _ in layer_sigs[idx]:
            u1 |= s1
            u2 |= s2
        c2 |= (c1 & u1) | u2
        c1 |= u1
        rem1[idx] = c1
        rem2[idx] = c2
    states = {(init_one & rem2[0], 0): 1}
    for idx, sigs in enumerate(layer_sigs):
        f1 = rem1[idx + 1]
        f2 = rem2[idx + 1]
        nxt = {}
        for (a, b), weight in states.items():
            for x, y, mult in sigs:
                if (b & x) or (a & y):
                    continue
                n2 = (b | y | (a & x)) & f1
                n1 = ((a | x) & f2) | n2
                key = (n1, n2)
                nxt[key] = nxt.get(key, 0) + weight * mult
        states = nxt
    dp_total = sum(states.values())
    brute_total = 0
    for combo in product(*layer_sigs):
        a = init_one
        b = 0
        w = 1
        ok = True
        for x, y, mult in combo:
            if (b & x) or (a & y):
                ok = False
                break
            b = b | y | (a & x)
            a = a | x
            w *= mult
        if ok:
            brute_total += w
    require(dp_total == brute_total, "DP projection vs brute-force mismatch")
    pruned_layers = []
    for sigs in layer_sigs:
        kept = []
        ordered = sorted(sigs, key=lambda t: bin(t[0]).count("1") + bin(t[1]).count("1"))
        for x, y, mult in ordered:
            if not any((ux & ~x) == 0 and (uy & ~y) == 0 for ux, uy, _ in kept):
                kept.append((x, y, mult))
        pruned_layers.append(kept)
    dom_total = 0
    for combo in product(*pruned_layers):
        a = init_one
        b = 0
        w = 1
        ok = True
        for x, y, mult in combo:
            if (b & x) or (a & y):
                ok = False
                break
            b = b | y | (a & x)
            a = a | x
            w *= mult
        if ok:
            dom_total += w
    require((dom_total > 0) == (brute_total > 0) and dom_total <= brute_total, "dominance existence broken")
    return dp_total, dom_total


def audit_witness_and_closed4(primes_5000):
    qs = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31)
    h_val = 30 ** 7
    mod_m = 223092870
    u0, v0, t0 = 25365498170880, 160742384641680, 61803680069814
    require((u0 % 840, v0 % 840, t0 % 840) == (0, 240, 774), "witness parent mismatch")
    g_odd = gcd(gcd(2 * u0 + 1, 2 * v0 + 1), 2 * t0 + 1)
    require(g_odd == 1, "witness odd gcd != 1")
    n_mod = (h_val * pow(2, 12 * u0, mod_m) * pow(3, 12 * v0, mod_m) * pow(5, 12 * t0, mod_m) - 29) % mod_m
    require(n_mod == 1, "witness class mod M != 1")
    p150 = sorted(set().union(*(board_palette(840 * q, primes_5000) for q in qs)))
    p221 = board_palette(840 * prod(qs), primes_5000)
    dists = []
    for pal in (p150, p221):
        m_mod_p = {
            p: (h_val * pow(2, 12 * u0, p) * pow(3, 12 * v0, p) * pow(5, 12 * t0, p)) % p
            for p in pal
        }
        hist = {0: 0, 1: 0, 2: 0}
        for j in range(121):
            if j == 29:
                continue
            thr = j - 39 if j > 39 else 0
            votes = sum(1 for p in pal if p > thr and (m_mod_p[p] + j - 29) % p == 0)
            require(votes < 3, "witness unexpectedly reached 3 votes")
            hist[votes] += 1
        dists.append((hist[0], hist[1], hist[2]))
    require(dists == [(55, 36, 29), (53, 37, 30)], "witness vote distribution mismatch")
    p_base = board_palette(840, primes_5000)
    d_q = {q: sorted(set(board_palette(840 * q, primes_5000)) - set(p_base)) for q in (2, 3, 5)}
    r_cls = 9699691
    closed_parents = ((384, 444, 630), (174, 24, 210), (804, 444, 630), (594, 24, 210))
    solo_tuples = []
    for pu, pv, pt in closed_parents:
        base_one = 0
        base_two = 0
        for p in p_base:
            if p <= 23:
                mp = (r_cls + 29) % p
            else:
                mp = (h_val * pow(2, 12 * pu, p) * pow(3, 12 * pv, p) * pow(5, 12 * pt, p)) % p
            for j in range(121):
                if j != 29 and p > j - 39 and (mp + j - 29) % p == 0:
                    bit = 1 << j
                    require((base_two & bit) == 0, "base already 3 votes")
                    base_two |= base_one & bit
                    base_one |= bit
        layer_valid = []
        for q in (2, 3, 5):
            sigs = {}
            valid_cnt = 0
            for du, dv, dt in product(range(q), repeat=3):
                uu, vv, tt = pu + 840 * du, pv + 840 * dv, pt + 840 * dt
                if q == 3 and (2 * uu + 1) % 9 == 0 and (2 * vv + 1) % 9 == 0 and (2 * tt + 1) % 9 == 0:
                    continue
                s1 = 0
                s2 = 0
                dead = False
                for p in d_q[q]:
                    mp = (h_val * pow(2, 12 * uu, p) * pow(3, 12 * vv, p) * pow(5, 12 * tt, p)) % p
                    for j in range(121):
                        if j != 29 and p > j - 39 and (mp + j - 29) % p == 0:
                            bit = 1 << j
                            if (base_two & bit) or (s2 & bit) or ((base_one & bit) and (s1 & bit)):
                                dead = True
                                break
                            s2 |= s1 & bit
                            s1 |= bit
                    if dead:
                        break
                if not dead:
                    valid_cnt += 1
                    sigs[(s1, s2)] = sigs.get((s1, s2), 0) + 1
            require(valid_cnt > 0, "closed parent empty on solo board")
            layer_valid.append((valid_cnt, [(k[0], k[1], c) for k, c in sigs.items()]))
        solo_tuples.append(tuple(v[0] for v in layer_valid))
        fused, dom_fused = dp_projection_audit([v[1] for v in layer_valid], base_one)
        require(fused == 0 and dom_fused == 0, "cross-board closed parent survived 2/3/5 fusion")
    require(all(t == (4, 4, 64) for t in solo_tuples), "closed4 solo counts != (4,4,64)")
    return dists, len(closed_parents)


def audit_gcd3_tail84(primes_k):
    for z_val in range(1, 26):
        z2 = z_val * z_val
        z3 = z2 * z_val
        z6 = z3 * z3
        lhs = 30 * (z_val ** 18) + 590490
        rhs = 30 * (z2 + 3) * (z2 - 3 * z_val + 3) * (z2 + 3 * z_val + 3)
        rhs *= (z6 - 9 * z3 + 27) * (z6 + 9 * z3 + 27)
        require(lhs == rhs, "5-factor polynomial identity failed")
    for z_sub in (30, 60, 90, 150):
        z2 = z_sub * z_sub
        z3 = z2 * z_sub
        z6 = z3 * z3
        f_quad = (z2 + 3) * (z2 - 3 * z_sub + 3) * (z2 + 3 * z_sub + 3)
        f_sext = (z6 - 9 * z3 + 27) * (z6 + 9 * z3 + 27)
        e_q, _ = vp_decompose(f_quad, 3)
        e_s, _ = vp_decompose(f_sext, 3)
        require(e_q == 3 and e_q + e_s == 9, "3-adic factor valuation mismatch")
    for p in primes_k:
        if p <= 3 or p > 199:
            continue
        for x in range(p):
            x2 = (x * x) % p
            x3 = (x2 * x) % p
            x6 = (x3 * x3) % p
            fs = (
                (x2 + 3) % p,
                (x2 - 3 * x + 3) % p,
                (x2 + 3 * x + 3) % p,
                (x6 - 9 * x3 + 27) % p,
                (x6 + 9 * x3 + 27) % p,
            )
            zeros = sum(1 for v in fs if v == 0)
            require(zeros <= 1, "5-factor pairwise coprimality failed mod p")
            if fs[0] == 0 or fs[1] == 0 or fs[2] == 0:
                require(p % 3 == 1, "quadratic root prime != 1 mod 3")
            if fs[3] == 0 or fs[4] == 0:
                require(p % 18 == 1, "sextic root prime != 1 mod 18")
    c_yu = 303787474701063
    out = []
    for mod_step, lhs_mult, j_shift, const_add, want_cnt, want_t, want_j in (
        (3, 4, 3, 18, 24160, 550332234, 84),
        (18, 12, 5, 48, 8040, 183003318, 80),
    ):
        sub_p = [p for p in primes_k if 7 <= p <= 590480 and p % mod_step == 1]
        require(len(sub_p) == want_cnt, "prime sieve count mismatch")
        t_sum = 0
        for p in sub_p:
            denom = 693147 * (p.bit_length() - 1)
            t_sum += (p * 1000000 + denom - 1) // denom
        require(t_sum == want_t, "weight sum T mismatch")
        j_prev = want_j - 1
        require(lhs_mult * (1 << j_prev) <= const_add + 3 * c_yu * t_sum * (j_prev + j_shift), "J-1 passed")
        require(lhs_mult * (1 << want_j) > const_add + 3 * c_yu * t_sum * (want_j + j_shift), "J failed")
        require(lhs_mult * (1 << want_j) > 6 * c_yu * t_sum, "monotonicity guard failed")
        out.append((len(sub_p), t_sum, want_j))
    return tuple(out)


def rat_norm(num, den):
    require(den != 0, "zero denominator")
    if den < 0:
        num = -num
        den = -den
    g = gcd(abs(num), den)
    return num // g, den // g


def rat_add(a, b):
    return rat_norm(a[0] * b[1] + b[0] * a[1], a[1] * b[1])


def rat_mul(a, b):
    return rat_norm(a[0] * b[0], a[1] * b[1])


def poly_eval_riccati(p_cf, t_cf):
    deg = max(len(p_cf), len(t_cf)) - 1
    out_len = 2 * deg + 2
    lhs1 = [0] * out_len
    for i, pi in enumerate(p_cf):
        lhs1[i] += pi
        for j, pj in enumerate(p_cf):
            lhs1[i + j] += (1 - (i + j)) * pi * pj
    for i, ti in enumerate(t_cf):
        lhs1[i] -= 3 * ti
        for j, pj in enumerate(p_cf):
            lhs1[i + j] -= 6 * ti * pj
        for j, tj in enumerate(t_cf):
            lhs1[i + j] += 3 * ti * tj
    if out_len > 1:
        lhs1[1] -= 3
    u_cf = [(t_cf[i] if i < len(t_cf) else 0) - (p_cf[i] if i < len(p_cf) else 0) for i in range(deg + 1)]
    g_cf = [(1 if i == 0 else 0) + (1 + i) * (p_cf[i] if i < len(p_cf) else 0) for i in range(deg + 1)]
    lhs2 = [0] * out_len
    for i, ui in enumerate(u_cf):
        lhs2[i] -= 3 * ui
        for j, uj in enumerate(u_cf):
            lhs2[i + j] += 3 * ui * uj
    for i, pi in enumerate(p_cf):
        for j, gj in enumerate(g_cf):
            lhs2[i + j] -= 2 * pi * gj
    if out_len > 1:
        lhs2[1] -= 3
    require(lhs1 == lhs2, "square identity 3U(U-1)-2PG-3t mismatch")
    return lhs1


def audit_riccati_responses(n_max):
    poly_eval_riccati([-1, 5, -3, 7, 2], [0, 0, 4, -1, 6])
    c_ser = [(-1, 1)]
    for n in range(1, n_max + 1):
        acc = (3 if n == 1 else 0, 1)
        for j in range(1, n):
            term = rat_mul(c_ser[j], c_ser[n - j])
            acc = rat_add(acc, rat_mul((n - 1, 1), term))
        c_ser.append(rat_mul(acc, (1, 2 * n - 1)))
    for n, (cn, cd) in enumerate(c_ser):
        require(cd % 2 == 1, "C_n not 2-integral")
        is_zero_or_pow2 = n == 0 or (n & (n - 1)) == 0
        require((cn % 2 == 1) == is_zero_or_pow2, "C_n mod 2 Artin-Schreier clock mismatch")
    lin = {}
    for i in range(2, 26):
        ai = [rat_norm(-3, 2 * i - 1)]
        for s in range(1, n_max - i + 1):
            n = i + s
            conv = (0, 1)
            for u in range(s):
                conv = rat_add(conv, rat_mul(c_ser[s - u], ai[u]))
            num_r = rat_add(rat_mul((6, 1), c_ser[s]), rat_mul((2 * (n - 1), 1), conv))
            val_r = rat_mul(num_r, (1, 2 * n - 1))
            require(val_r[1] % 2 == 1 and tz2(val_r[0]) >= 1, "A_i(s) not in 2O")
            if n % 2 == 0:
                require(tz2(val_r[0]) >= 2, "even-output A_i(s) not in 4O")
            else:
                half_mod2 = ((val_r[0] // 2) * val_r[1]) & 1
                cs_mod2 = (c_ser[s][0] * c_ser[s][1]) & 1
                require(half_mod2 == cs_mod2, "odd-output A_i(s)/2 != C_s mod 2")
            ai.append(val_r)
        lin[i] = ai
    for q in range(2, 25, 2):
        ai0 = lin[q][0]
        h_qq = rat_mul(
            rat_add(rat_mul((2 * q - 1, 1), rat_mul(ai0, ai0)), rat_add(rat_mul((6, 1), ai0), (-3, 1))),
            (1, 4 * q - 1),
        )
        formula = rat_norm(-6 * (q + 1), (2 * q - 1) * (4 * q - 1))
        require(h_qq == formula, "H_qq(0) formula mismatch")
        require(tz2(h_qq[0]) == 1 and h_qq[1] % 2 == 1, "even-q H_qq(0) valuation != 1")
        require(((h_qq[0] // 2) % 2) == 1, "even-q H_qq(0)/2 residue != 1")
    return len(c_ser), len(lin)


def audit_thm1_and_even90():
    closed_2mod4 = []
    for q in range(6, 92, 4):
        d = 2 * q - 1
        require(tz2(12 * q) == 3 and d % 4 == 3, "q=2 mod 4 valuation setup failed")
        slots = [i for i in range(q, d) if i % 4 == 3]
        require(len(slots) >= 1, "no 3 mod 4 slot below d")
        i0 = slots[0]
        require(i0 <= d - 4 and i0 + 2 < d and 2 * (i0 + 2) < 2 * d, "shift i0+2 not strictly below top")
        require((2 * (i0 + 2) - d) % 4 == 3, "H^2 exponent - d not 3 mod 4")
        closed_2mod4.append(q)
    patches = (
        (60, 38, -92, -89, 728),
        (64, 30, -131, -128, 1032),
        (68, 57, -138, -135, 1096),
        (72, 52, -153, -153, 1160),
        (76, 64, -159, -156, 1224),
        (80, 48, -166, -163, 1288),
        (84, 70, -172, -169, 1352),
        (88, 62, -181, -180, 1416),
    )
    patch_qs = set()
    for q, h, b_val, e_err, want_4u in patches:
        j_log = (2 * q).bit_length() - 1
        u4 = (2 * q - 1) * max(0, j_log - 1, 2 * (j_log - 3)) + 2 * (1 + j_log)
        require(u4 == want_4u and 0 < h < q - 1 and e_err >= b_val and -8 * b_val - 4 >= u4, "pole row failed")
        patch_qs.add(q)
    jc2_logthr_even = set(range(2, 38, 2)) | {40, 44, 48, 52, 56}
    covered = jc2_logthr_even | set(closed_2mod4) | patch_qs
    target_even = set(range(2, 92, 2))
    require(target_even <= covered, "gap in even endpoints 2..90")
    return len(closed_2mod4), len(target_even)


def gf2_poly_mul(a, b):
    res = 0
    x = a
    y = b
    while y:
        if y & 1:
            res ^= x
        y >>= 1
        x <<= 1
    return res


def audit_thm2_crit22_and_general():
    p_test = list(range(1, 46))
    u_test = [-x for x in p_test]
    g_test = [(1 if i == 0 else 0) + (1 + i) * p_test[i] for i in range(len(p_test))]
    lhs66 = sum(3 * u_test[i] * u_test[66 - i] for i in range(22, 45))
    rhs66 = sum(2 * p_test[i] * g_test[66 - i] for i in range(22, 45))
    p2_66 = sum(p_test[i] * p_test[66 - i] for i in range(22, 45))
    require(rhs66 == 68 * p2_66 and lhs66 - rhs66 == 3 * sum(u_test[i] * u_test[66 - i] for i in range(22, 45)) - 68 * p2_66, "row 66 coeff != 68")
    zero_vanish = []
    for mask in range(1, 1 << 11):
        r_poly = 0
        for idx in range(11):
            if (mask >> idx) & 1:
                r_poly |= 1 << (23 + 2 * idx)
        q_poly = 0
        shift = 2
        while shift < 44:
            q_poly ^= r_poly << shift
            shift <<= 1
        q_poly &= (1 << 44) - 1
        q_sq = 0
        for bit in range(44):
            if (q_poly >> bit) & 1:
                q_sq |= 1 << (2 * bit)
        r1_poly = 0
        for deg in range(1, 44, 4):
            if (r_poly >> deg) & 1:
                r1_poly |= 1 << deg
        diff = q_sq ^ gf2_poly_mul(r_poly, r1_poly)
        require(diff != (1 << 64), "r=1 branch t^64 unexpectedly cancelled")
        if diff == 0:
            zero_vanish.append(r_poly)
    require(zero_vanish == [1 << 43], "r>1 branch unique t^43 forcing failed")
    checked_even = 0
    for q in range(6, 122, 2):
        if (q & (q - 1)) == 0:
            continue
        d = 2 * q
        j = 1 << (d.bit_length() - 1)
        k = 2 * j + 2
        require(q < j < d < k < 2 * d and j + 1 < d, "non-pow2 degree ordering failed")
        require(tz2(k + 2) == 2 and k - d >= 6 and tz2(k - d) == 1, "k+2 or k-d valuation failed")
        unit_supp = [0, d] + [1 << b for b in range(j.bit_length())]
        pairs = [(a, b) for a in unit_supp for b in unit_supp if a < b and a + b == k]
        require(not pairs, "unexpected cross-term pair summing to k")
        checked_even += 1
    return len(zero_vanish), checked_even


def qsqrt3_mul(a, b):
    r = rat_add(rat_mul(a[0], b[0]), rat_mul((3, 1), rat_mul(a[1], b[1])))
    s = rat_add(rat_mul(a[0], b[1]), rat_mul(a[1], b[0]))
    return r, s


def qsqrt3_add(a, b):
    return rat_add(a[0], b[0]), rat_add(a[1], b[1])


def qsqrt3_scale(c, a):
    return rat_mul(c, a[0]), rat_mul(c, a[1])


def audit_thm3_dense_bt():
    for q in range(3, 401):
        for h in range(1, q):
            det_val = (2 * q + 2 * h - 1) * (2 * q + 2) - 3 * h
            require(det_val > 0, "2x2 elimination determinant <= 0")
    primes_b = ((1009, 430), (2017, 129), (10007, 4265))
    for p, b_mod in primes_b:
        require((4 * b_mod * b_mod - 3) % p == 0, "4b^2 != 3 mod p")
        c_mod = (3 * (1 - b_mod)) % p
        p0, p1 = p - 1, c_mod
        t1 = b_mod
        r0 = (p0 * p0 + p0) % p
        r1 = (p1 - 3 - 6 * t1 * p0 - 3 * t1) % p
        r2 = (-p1 * p1 - 6 * t1 * p1 + 3 * t1 * t1) % p
        require(r0 == 0 and r1 == 0 and r2 == 0, "zero high-block base solution failed")
    table = []
    for q in range(3, 401):
        sq1 = isqrt(q)
        sq3 = isqrt(q // 3)
        if sq1 * sq1 != q and 3 * sq3 * sq3 != q:
            continue
        witness = None
        for p, b_mod in primes_b:
            if (6 * (2 * q - 1)) % p == 0:
                continue
            c_mod = (3 * (1 - b_mod)) % p
            xs = [(-3 * pow(2 * q - 1, p - 2, p)) % p]
            ys = [1]
            ok_p = True
            inv6 = pow(6, p - 2, p)
            for h in range(1, q):
                a11 = 2 * q + 2 * h - 1
                a22 = 2 * q + 2
                det_m = (a11 * a22 - 3 * h) % p
                if det_m == 0:
                    ok_p = False
                    break
                rhs1 = ((2 * (q + h - 1) * c_mod + 6 * b_mod) * xs[-1] + 6 * (c_mod - b_mod) * ys[-1]) % p
                conv = 0
                for i in range(1, h):
                    j = h - i
                    conv += (1 - 2 * q - h) * xs[i] * xs[j] - 6 * xs[i] * ys[j] + 3 * ys[i] * ys[j]
                rhs2 = ((1 - 2 * q) * inv6 * conv) % p
                inv_d = pow(det_m, p - 2, p)
                xs.append(((a22 * rhs1 - 3 * rhs2) * inv_d) % p)
                ys.append(((a11 * rhs2 - h * rhs1) * inv_d) % p)
            if ok_p:
                xq, yq = xs[-1], ys[-1]
                obs = ((3 - 4 * q) * xq * xq - 6 * xq * yq + 3 * yq * yq) % p
                if obs != 0:
                    witness = (q, p, obs)
                    break
        require(witness is not None, "unclosed residual q <= 400")
        table.append(witness)
    require(len(table) == 30, "residual q<=400 count != 30")
    spots = {3: (1009, 136), 4: (1009, 59), 81: (2017, 1901), 225: (10007, 7057), 400: (1009, 680)}
    for q, p, obs in table:
        if q in spots:
            require((p, obs) == spots[q], "spot residue mismatch")
    b_exact = ((0, 1), (1, 2))
    c_exact = ((3, 1), (-3, 2))
    for q in (3, 4, 9, 12, 16, 25):
        xs_k = [(rat_norm(-3, 2 * q - 1), (0, 1))]
        ys_k = [((1, 1), (0, 1))]
        for h in range(1, q):
            a11 = 2 * q + 2 * h - 1
            a22 = 2 * q + 2
            det_z = a11 * a22 - 3 * h
            coef_x = qsqrt3_add(qsqrt3_scale((2 * (q + h - 1), 1), c_exact), qsqrt3_scale((6, 1), b_exact))
            coef_y = qsqrt3_scale((6, 1), qsqrt3_add(c_exact, qsqrt3_scale((-1, 1), b_exact)))
            rhs1 = qsqrt3_add(qsqrt3_mul(coef_x, xs_k[-1]), qsqrt3_mul(coef_y, ys_k[-1]))
            conv = ((0, 1), (0, 1))
            for i in range(1, h):
                j = h - i
                t_xx = qsqrt3_scale((1 - 2 * q - h, 1), qsqrt3_mul(xs_k[i], xs_k[j]))
                t_xy = qsqrt3_scale((-6, 1), qsqrt3_mul(xs_k[i], ys_k[j]))
                t_yy = qsqrt3_scale((3, 1), qsqrt3_mul(ys_k[i], ys_k[j]))
                conv = qsqrt3_add(conv, qsqrt3_add(t_xx, qsqrt3_add(t_xy, t_yy)))
            rhs2 = qsqrt3_scale(rat_norm(1 - 2 * q, 6), conv)
            xn = qsqrt3_scale(
                (1, det_z),
                qsqrt3_add(qsqrt3_scale((a22, 1), rhs1), qsqrt3_scale((-3, 1), rhs2)),
            )
            yn = qsqrt3_scale(
                (1, det_z),
                qsqrt3_add(qsqrt3_scale((a11, 1), rhs2), qsqrt3_scale((-h, 1), rhs1)),
            )
            xs_k.append(xn)
            ys_k.append(yn)
        xh, yh = xs_k[-1], ys_k[-1]
        top_k = qsqrt3_add(
            qsqrt3_scale((3 - 4 * q, 1), qsqrt3_mul(xh, xh)),
            qsqrt3_add(
                qsqrt3_scale((-6, 1), qsqrt3_mul(xh, yh)),
                qsqrt3_scale((3, 1), qsqrt3_mul(yh, yh)),
            ),
        )
        require(top_k[0][0] != 0 or top_k[1][0] != 0, "char-0 Q(sqrt3) top vanished")
    for d in range(3, 60):
        require((d + 2) * (d + 2) > 6 * (d + 1), "sparse control discriminant bound failed")
    return len(table)


def audit_egf_square_carry():
    for k in range(1, 40):
        require(comb(2 * k, k) == 2 * comb(2 * k - 1, k - 1), "central binomial identity failed")
    for p_val in (1, 2, 4):
        j_seq = [0] + [(1 << p_val) * (2 * idx + 1) for idx in range(1, 14)]
        for n in range(1, 14):
            sq_n = sum(comb(n, i) * j_seq[i] * j_seq[n - i] for i in range(n + 1))
            require(tz2(sq_n) >= 2 * p_val + 1, "Hurwitz square carry < 2p+1")
    for m in (3, 5, 11):
        for e in (4, 5):
            big_n = 1 << e
            q = m * big_n
            for k in range(2, 3 * big_n + 3):
                dk = (1 + 4 * q) * k + q + 2 * q * q - 1
                require(dk == (1 + 4 * q) * (k - 1) + q * (2 * q + 5), "D_k decomposition mismatch")
                gain_z2 = 2 + tz2(k * (k - 1)) - tz2(dk)
                if tz2(k - 1) != e:
                    require(gain_z2 >= 2, "ordinary row z^2 gain < 2")
                else:
                    s0 = (k - 1) // big_n
                    cs = tz2(5 * m + s0 + 2 * m * (m + 2 * s0) * big_n)
                    require(gain_z2 == 2 - cs, "resonant row z^2 gain != 2 - c_s")
    for c_peak in range(0, 80):
        p_new = max(1, c_peak - 3)
        r_new = max(0, c_peak - 3)
        for crit in (0, 1):
            e_min = max(4, p_new + c_peak + crit)
            require(2 * p_new + 3 >= p_new + r_new, "ordinary carry < p+R")
            require(2 * p_new + 3 - c_peak >= p_new, "resonant carry < p")
            require(e_min - 1 >= p_new + r_new, "shift bound < p+R")
            require(e_min - c_peak - crit >= p_new, "ref bound < p")
    c_1025 = max(tz2(5 * 1025 + s) for s in range(1, 513))
    old_1025 = max(4, c_1025 + 1 + max(1, c_1025 - 2))
    new_1025 = max(4, c_1025 + 1 + max(1, c_1025 - 3))
    require((c_1025, old_1025, new_1025) == (9, 17, 16), "m=1025 threshold drop 17->16 mismatch")
    return old_1025, new_1025
# END PRODUCTION


def expect_check_error(fn, args):
    try:
        fn(*args)
    except CheckError:
        return
    raise CheckError("negative control unexpectedly passed")


def run_negative_controls(ns):
    f_lat = ns["verify_row_lattice"]
    good_b = [[3, 7, 0], [0, 7, 0], [0, 0, 11]]
    good_v = [77, -33, 21]
    require(f_lat(good_b, good_v, 231, 2) == 53361, "good lattice failed")
    bad_col_swap = [[row[1], row[0], row[2]] for row in good_b]
    expect_check_error(f_lat, (bad_col_swap, good_v, 231, 2))
    bad_sublat = [[2 * x for x in good_b[0]], good_b[1], good_b[2]]
    expect_check_error(f_lat, (bad_sublat, good_v, 231, 2))
    bad_shear = [[x + (1 << 35) * y for x, y in zip(good_b[0], good_b[1])], good_b[1], good_b[2]]
    expect_check_error(f_lat, (bad_shear, good_v, 231, 2))
    bad_singular = [good_b[0], good_b[0], good_b[2]]
    expect_check_error(f_lat, (bad_singular, good_v, 231, 1))
    diag = [[2, 0, 0], [0, 3, 0], [0, 0, 5]]
    expect_check_error(f_lat, (diag, [15, 10, 6], 30, 2))
    expect_check_error(f_lat, ([diag[1], diag[0], diag[2]], [15, 10, 6], 30, 2))
    expect_check_error(f_lat, ([diag[1], diag[2], diag[0]], [15, 10, 6], 30, 2))


def run_fast_fixture(ns, kind, ctx):
    p5000, p_small = ctx
    if kind == "tz_vp":
        require([ns["tz2"](x) for x in (0, 1, 12, 64)] == [999999, 0, 2, 6])
        require(ns["vp_decompose"](360, 2) == (3, 45) and ns["vp_decompose"](360, 3) == (2, 40))
    elif kind == "sieve_pal":
        ps = ns["sieve_primes"](100)
        require(len(ps) == 25 and ps[0] == 2 and ps[-1] == 97)
        require(len(ns["board_palette"](840, p5000)) == 32)
        require(ns["audit_palettes_and_norm"](p5000) == (32, 150, 221, 6, 3309, 2949, 1223))
    elif kind == "lattice":
        require(ns["det_bareiss"]([[2, 1], [5, 3]]) == 1 and ns["det_bareiss"]([[0, 2], [3, 4]]) == -6)
        run_negative_controls(ns)
        require(ns["padic_lift_check"]() == 210)
    elif kind == "low55":
        cnt, csum, _ = ns["enum_low_box55"](p5000)
        require((cnt, csum) == (57, 23212582))
    elif kind == "dp_wit":
        sigs = [[(1, 0, 2), (2, 2, 1)], [(1, 0, 3), (4, 0, 5)], [(3, 1, 1), (0, 0, 2)]]
        dp_c, dom_c = ns["dp_projection_audit"](sigs, 1)
        require(dp_c == 41 and 0 < dom_c < dp_c)
        dists, c4 = ns["audit_witness_and_closed4"](p5000)
        require(dists == [(55, 36, 29), (53, 37, 30)] and c4 == 4)
    elif kind == "tail84":
        require(ns["audit_gcd3_tail84"](p_small) == ((24160, 550332234, 84), (8040, 183003318, 80)))
    elif kind == "rat_ric":
        require(ns["rat_norm"](6, -8) == (-3, 4))
        require(ns["rat_add"]((1, 6), (1, 3)) == (1, 2))
        require(ns["rat_mul"]((-2, 3), (9, 4)) == (-3, 2))
        require(ns["poly_eval_riccati"]([-1, 3], [0, 0]) == [0, 3, -9, 0])
        require(ns["audit_riccati_responses"](30) == (31, 24))
    elif kind == "thm1_2":
        require(ns["audit_thm1_and_even90"]() == (22, 45))
        require(ns["gf2_poly_mul"](7, 5) == 27 and ns["gf2_poly_mul"](11, 13) == 127)
        require(ns["audit_thm2_crit22_and_general"]() == (1, 52))
    elif kind == "thm3_5":
        a_q = ((1, 1), (1, 1))
        b_q = ((2, 1), (-1, 1))
        require(ns["qsqrt3_mul"](a_q, b_q) == ((-1, 1), (1, 1)))
        require(ns["qsqrt3_add"](a_q, b_q) == ((3, 1), (0, 1)))
        require(ns["qsqrt3_scale"]((2, 1), a_q) == ((2, 1), (2, 1)))
        require(ns["audit_thm3_dense_bt"]() == 30)
        require(ns["audit_egf_square_carry"]() == (17, 16))


MUTATION_CASES = (
    ("return (m & -m", ").bit_length() - 1", "return (m & -m).bit_length()", "tz_vp"),
    ("if n == 0:\n        return ", "999999", "if n == 0:\n        return 0", "tz_vp"),
    ("while rem % ", "p == 0:", "while rem % (p * p) == 0:", "tz_vp"),
    ("e += ", "1\n        rem //= p", "e += 2\n        rem //= p", "tz_vp"),
    ("flags[0] = 0\n    flags[1", "] = 0", "flags[0] = 0\n    flags[1] = 1", "sieve_pal"),
    ("for p in range(2, ", "isqrt(limit) + 1):", "for p in range(3, isqrt(limit) + 1):", "sieve_pal"),
    ("if p <= 23:\n            ", "out.append(p)", "if p <= 19:\n            out.append(p)", "sieve_pal"),
    ("exp = 12 * ", "period", "exp = 6 * period", "sieve_pal"),
    ("dq = pq - ", "p840", "dq = pq & p840", "sieve_pal"),
    ("full_s = 840 * ", "prod(qs)", "full_s = 840 * qs[0]", "sieve_pal"),
    ("sign = ", "-sign", "sign = sign", "lattice"),
    ("a[i][j] = (a[i][j] * piv - ", "a[i][k] * a[k][j]) // prev", "a[i][j] = (a[i][j] * piv + a[i][k] * a[k][j]) // prev", "lattice"),
    ("require(dot % index_m", " == 0", "require(True", "lattice"),
    ("require(abs(det_bareiss(basis_rows))", " == index_m", "require(True", "lattice"),
    ("cur_minor > ", "r_sq * prev_minor", "cur_minor >= r_sq * prev_minor", "lattice"),
    ("exp0 = (p - ", "1) * (p ** (e - 1))", "exp0 = (p - 2) * (p ** (e - 1))", "lattice"),
    ("pow(u, exp0, p_2e) == ", "1", "pow(u, exp0, p_2e) == 0", "lattice"),
    ("cap = 1 << ", "55", "cap = 1 << 54", "low55"),
    ("val = base_n + ", "j", "val = base_n - j", "low55"),
    ("n2 = (b | y | (a & x", ")) & f1", "n2 = (b | y) & f1", "dp_wit"),
    ("n1 = ((a | x) & ", "f2) | n2", "n1 = ((a | x) & f1) & n2", "dp_wit"),
    ("votes = sum(1 for p in pal if p > thr and (m_mod_p[p] + j - ", "29) % p == 0)", "votes = sum(1 for p in pal if p > thr and (m_mod_p[p] + j - 28) % p == 0)", "dp_wit"),
    ("uu, vv, tt = pu + 840 * du, ", "pv + 840 * dv, pt + 840 * dt", "uu, vv, tt = pu + 420 * du, pv + 840 * dv, pt + 840 * dt", "dp_wit"),
    ("lhs = 30 * (z_val ** 18) + ", "590490", "lhs = 30 * (z_val ** 18) + 590480", "tail84"),
    ("denom = 693147 * ", "(p.bit_length() - 1)", "denom = 693147 * p.bit_length()", "tail84"),
    ("if den < 0:\n        num = ", "-num", "if den < 0:\n        num = num", "rat_ric"),
    ("return num // g, ", "den // g", "return num // g, den", "rat_ric"),
    ("a[0] * b[1] + ", "b[0] * a[1]", "a[0] * b[1] - b[0] * a[1]", "rat_ric"),
    ("a[1] * b[1]", ")\n\n\ndef rat_mul", "a[1] + b[1])\n\n\ndef rat_mul", "rat_ric"),
    ("a[0] * ", "b[0], a[1] * b[1]", "a[0] + b[0], a[1] * b[1]", "rat_ric"),
    ("a[0] * b[0], a[1] * ", "b[1])", "a[0] * b[0], a[1])", "rat_ric"),
    ("lhs1[i + j] -= 6 * ", "ti * pj", "lhs1[i + j] -= 3 * ti * pj", "rat_ric"),
    ("lhs2[i + j] += 3 * ", "ui * uj", "lhs2[i + j] += 2 * ui * uj", "rat_ric"),
    ("rat_norm(-3, 2 * i - ", "1)", "rat_norm(-3, 2 * i + 1)", "rat_ric"),
    ("rat_norm(-6 * (q + 1", "), (2 * q - 1) * (4 * q - 1))", "rat_norm(-6 * (q - 1), (2 * q - 1) * (4 * q - 1))", "rat_ric"),
    ("slots = [i for i in range(q, d) if i % 4 == ", "3]", "slots = [i for i in range(q, d) if i % 4 == 1]", "thm1_2"),
    ("-8 * b_val - 4 >= ", "u4", "-7 * b_val - 4 >= u4", "thm1_2"),
    ("res ^= ", "x", "res |= x", "thm1_2"),
    ("if y & ", "1:", "if (y & 1) == 0:", "thm1_2"),
    ("q_poly ^= r_poly << ", "shift", "q_poly |= r_poly << (shift + 1)", "thm1_2"),
    ("k = 2 * j + ", "2", "k = 2 * j", "thm1_2"),
    ("rat_mul((3, 1), rat_mul(a[1", "], b[1]))", "rat_mul((2, 1), rat_mul(a[1], b[1]))", "thm3_5"),
    ("s = rat_add(rat_mul(a[0], b[1]), ", "rat_mul(a[1], b[0]))", "s = rat_add(rat_mul(a[0], b[1]), rat_mul((-1, 1), rat_mul(a[1], b[0])))", "thm3_5"),
    ("return rat_add(a[0], b[0]), ", "rat_add(a[1], b[1])", "return rat_add(a[0], b[0]), a[1]", "thm3_5"),
    ("rat_add(a[0], b[0", "]), rat_add(a[1], b[1])", "rat_add(a[0], b[1]), rat_add(a[1], b[1])", "thm3_5"),
    ("return rat_mul(c, a[0]), ", "rat_mul(c, a[1])", "return rat_mul(c, a[0]), a[1]", "thm3_5"),
    ("rat_mul(c, a[0", "]), rat_mul(c, a[1])", "rat_add(c, a[0]), rat_mul(c, a[1])", "thm3_5"),
    ("det_m = (a11 * a22 - ", "3 * h) % p", "det_m = (a11 * a22 + 3 * h) % p", "thm3_5"),
    ("obs = ((3 - 4 * q) * xq * xq - ", "6 * xq * yq + 3 * yq * yq) % p", "obs = ((3 - 4 * q) * xq * xq + 6 * xq * yq + 3 * yq * yq) % p", "thm3_5"),
    ("p_new = max(1, c_peak - ", "3)", "p_new = max(1, c_peak - 4)", "thm3_5"),
    ("comb(2 * k, k) == 2 * ", "comb(2 * k - 1, k - 1)", "comb(2 * k, k) == 4 * comb(2 * k - 1, k - 1)", "thm3_5"),
)


def audit_self_hygiene_and_mutations(ctx):
    raw = Path(__file__).read_bytes()
    require(not raw.startswith(b"\xef\xbb\xbf") and b"\r" not in raw and raw.endswith(b"\n"), "encoding/LF violation")
    require(max(len(line) for line in raw.splitlines()) <= 240, "line > 240 UTF-8 bytes")
    src = raw.decode("utf-8")
    tree = ast.parse(src)
    for node in ast.walk(tree):
        require(not isinstance(node, (ast.Assert, ast.Div)), "assert or float division found")
        require(type(node).__name__ != "Match", "match/case found")
        require(not (isinstance(node, ast.Constant) and isinstance(node.value, float)), "float literal found")
        require(not (isinstance(node, ast.Attribute) and node.attr == "bit_count"), "bit_count found")
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow):
            require(not (isinstance(node.right, ast.UnaryOp) and isinstance(node.right.op, ast.USub)), "neg pow found")
    prod_src = src.split("# BEGIN " + "PRODUCTION\n")[1].split("# END " + "PRODUCTION\n")[0]
    prod_tree = ast.parse(prod_src)
    prod_funcs = {f.name: (f.lineno, f.end_lineno) for f in prod_tree.body if isinstance(f, ast.FunctionDef)}
    hits = {name: 0 for name in prod_funcs}
    for pfx, sfx, repl, kind in MUTATION_CASES:
        old = pfx + sfx
        require(src.count(old) == 1 and prod_src.count(old) == 1, "non-unique mutation anchor: " + old)
        line_no = prod_src[: prod_src.index(old)].count("\n") + 1
        owners = [name for name, (lo, hi) in prod_funcs.items() if lo <= line_no <= hi]
        require(len(owners) == 1, "mutation not inside unique production function")
        hits[owners[0]] += 1
        env = globals().copy()
        env["CheckError"] = CheckError
        exec(compile(prod_src.replace(old, repl, 1), "<mutant>", "exec"), env)
        try:
            run_fast_fixture(env, kind, ctx)
        except CheckError:
            continue
        raise CheckError("surviving mutation: " + old)
    require(all(c >= 2 for c in hits.values()), "production function with < 2 mutations: " + str(hits))
    return len(prod_funcs), len(MUTATION_CASES), min(hits.values())


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    primes_big = sieve_primes(590500)
    primes_5000 = [p for p in primes_big if p <= 5000]
    ctx = (primes_5000, primes_big)
    pal_res = audit_palettes_and_norm(primes_5000)
    run_negative_controls(globals())
    lift_cnt = padic_lift_check()
    low55_cnt, low55_sum, low55_hist = enum_low_box55(primes_5000)
    wit_dists, closed4_cnt = audit_witness_and_closed4(primes_5000)
    tail_res = audit_gcd3_tail84(primes_big)
    ric_c, ric_lin = audit_riccati_responses(68)
    thm1_2m4, thm1_ev = audit_thm1_and_even90()
    thm2_r3, thm2_ev = audit_thm2_crit22_and_general()
    thm3_cnt = audit_thm3_dense_bt()
    egf_old, egf_new = audit_egf_square_carry()
    n_funcs, n_muts, min_hits = audit_self_hygiene_and_mutations(ctx)
    summary = {
        "audit": "jc2_e889_2m4_aud-independent audit-e889_47328-jc2_2mod4",
        "verdict": "ALL_INDEPENDENT_CHECKS_PASS",
        "target_a_erdos889": {
            "palettes_base_union_max_dsum": list(pal_res),
            "padic_lifts_checked": lift_cnt,
            "low_box55_roots_checksum": [low55_cnt, low55_sum],
            "low_box55_first_j_hist": low55_hist,
            "witness_150_221_votes": [list(x) for x in wit_dists],
            "cross_board_235_closed_parents": closed4_cnt,
            "gcd3_tail84": [list(x) for x in tail_res],
        },
        "target_b_jc2": {
            "riccati_base_and_linear_orders": [ric_c, ric_lin],
            "thm1_2mod4_and_even_2_to_90": [thm1_2m4, thm1_ev],
            "thm2_crit22_unique_r3_and_nonpow2_even": [thm2_r3, thm2_ev],
            "thm3_dense_bt_good_prime_eliminated": thm3_cnt,
            "sec5_m1025_threshold_drop": [egf_old, egf_new],
        },
        "self_audit": {
            "production_functions": n_funcs,
            "mutations_killed": n_muts,
            "min_mutations_per_function": min_hits,
        },
    }
    digest = hashlib.sha256(json.dumps(summary, sort_keys=True).encode("utf-8")).hexdigest()[:16]
    summary["cert_sha256_16"] = digest
    print(json.dumps(summary, sort_keys=True, separators=(",", ":")))


if __name__ == "__main__":
    main()
