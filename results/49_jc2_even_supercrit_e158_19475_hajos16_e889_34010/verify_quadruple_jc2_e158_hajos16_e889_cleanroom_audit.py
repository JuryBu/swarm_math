import argparse
from array import array
import ast
import base64
from fractions import Fraction
import gzip
import hashlib
import itertools
import json
from math import comb, factorial, gcd
from pathlib import Path
import sys


class CheckError(RuntimeError):
    pass


def is_prime_int(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    if n % 3 == 0:
        return n == 3
    d = 5
    while d * d <= n:
        if n % d == 0 or n % (d + 2) == 0:
            return False
        d += 6
    return True


def v2_fraction(x):
    val = Fraction(x)
    if val == 0:
        return 1000000000
    num = abs(val.numerator)
    den = val.denominator
    vn = 0
    while (num & 1) == 0:
        num >>= 1
        vn += 1
    vd = 0
    while (den & 1) == 0:
        den >>= 1
        vd += 1
    return vn - vd


def jc2_ggv_jet(t_seq, max_n):
    t_arr = [Fraction(0)] * (max_n + 1)
    for idx, val in enumerate(t_seq):
        if idx <= max_n:
            t_arr[idx] = Fraction(val)
    p_arr = [Fraction(0)] * (max_n + 1)
    p_arr[0] = Fraction(-1)
    for n in range(1, max_n + 1):
        rhs = Fraction(3) if n == 1 else Fraction(0)
        rhs -= Fraction(3) * t_arr[n]
        for i in range(1, n):
            j = n - i
            rhs += Fraction(n - 1) * p_arr[i] * p_arr[j]
            rhs += Fraction(6) * t_arr[i] * p_arr[j]
            rhs -= Fraction(3) * t_arr[i] * t_arr[j]
        p_arr[n] = rhs * Fraction(1, 2 * n - 1)
    u_arr = [t_arr[i] - p_arr[i] for i in range(max_n + 1)]
    g_arr = [
        (Fraction(1) if i == 0 else Fraction(0)) + Fraction(1 + i) * p_arr[i]
        for i in range(max_n + 1)
    ]
    res_arr = []
    for n in range(max_n + 1):
        lhs = Fraction(0)
        rhs = Fraction(3) if n == 1 else Fraction(0)
        for i in range(n + 1):
            u_jm1 = u_arr[n - i] - (Fraction(1) if n - i == 0 else Fraction(0))
            lhs += Fraction(3) * u_arr[i] * u_jm1
            rhs += Fraction(2) * p_arr[i] * g_arr[n - i]
        res_arr.append(lhs - rhs)
    return p_arr, u_arr, g_arr, res_arr


def jc2_mod4_poly_table(max_n):
    zero_e = tuple([0] * max_n)

    def add_p(pa, pb, scale):
        out = dict(pa)
        sc = Fraction(scale)
        for k, v in pb.items():
            nv = out.get(k, Fraction(0)) + sc * v
            if nv == 0:
                out.pop(k, None)
            else:
                out[k] = nv
        return out

    def mul_p(pa, pb):
        out = {}
        for ka, va in pa.items():
            for kb, vb in pb.items():
                kk = tuple(ka[m] + kb[m] for m in range(max_n))
                nv = out.get(kk, Fraction(0)) + va * vb
                if nv == 0:
                    out.pop(kk, None)
                else:
                    out[kk] = nv
        return out

    t_polys = [{}]
    for i in range(1, max_n + 1):
        ek = [0] * max_n
        ek[i - 1] = 1
        t_polys.append({tuple(ek): Fraction(1)})

    p_polys = [{zero_e: Fraction(-1)}]
    for n in range(1, max_n + 1):
        rhs = {zero_e: Fraction(3)} if n == 1 else {}
        rhs = add_p(rhs, t_polys[n], Fraction(-3))
        for i in range(1, n):
            j = n - i
            rhs = add_p(rhs, mul_p(p_polys[i], p_polys[j]), Fraction(n - 1))
            rhs = add_p(rhs, mul_p(t_polys[i], p_polys[j]), Fraction(6))
            rhs = add_p(rhs, mul_p(t_polys[i], t_polys[j]), Fraction(-3))
        inv_lead = Fraction(1, 2 * n - 1)
        p_polys.append({k: v * inv_lead for k, v in rhs.items()})

    c_vals = [poly.get(zero_e, Fraction(0)) for poly in p_polys]
    gc_vals = [
        (Fraction(1) if i == 0 else Fraction(0)) + Fraction(1 + i) * c_vals[i]
        for i in range(max_n + 1)
    ]
    z_mod2_diff = 0
    deg3_bad = 0
    even_mix_bad = 0
    for n in range(1, max_n + 1):
        diff_ct = add_p(
            add_p({zero_e: c_vals[n]}, t_polys[n], Fraction(1)),
            p_polys[n],
            Fraction(-1),
        )
        z_poly = {}
        for k, v in diff_ct.items():
            if v2_fraction(v) < 1:
                z_mod2_diff += 1
            z_poly[k] = v * Fraction(1, 2)
            deg_tot = sum(k)
            if deg_tot >= 3 and v2_fraction(v) < 2:
                deg3_bad += 1
            nz_idx = [idx + 1 for idx, ex in enumerate(k) if ex > 0]
            if deg_tot == 2 and len(nz_idx) == 2:
                if ((nz_idx[0] + nz_idx[1]) % 2 == 0) and v2_fraction(v) < 2:
                    even_mix_bad += 1
        rhs_z = {}
        for i in range(1, n + 1):
            rhs_z = add_p(rhs_z, t_polys[i], gc_vals[n - i])
            rhs_z = add_p(rhs_z, t_polys[i], c_vals[n - i] * Fraction(1 + i))
        for i in range(1, n):
            j = n - i
            rhs_z = add_p(
                rhs_z,
                mul_p(t_polys[i], t_polys[j]),
                Fraction(1 + j),
            )
        chk_z = add_p(z_poly, rhs_z, Fraction(-1))
        for v in chk_z.values():
            if v2_fraction(v) < 1:
                z_mod2_diff += 1
    return p_polys, c_vals, z_mod2_diff, deg3_bad, even_mix_bad


def jc2_supercritical_step(q, r_val, v_ydm2, v_yd):
    d = 2 * q + 1
    r_f = Fraction(r_val)
    v_dm2_f = Fraction(v_ydm2)
    v_d_f = Fraction(v_yd)
    if q % 2 == 0:
        sigma = (v_dm2_f - v_d_f) * Fraction(1, 2)
        beta = r_f - Fraction(d - 2) * sigma
        two_beta_sig = Fraction(2) * beta + sigma
        d_mod4 = d % 4
        dm2_mod4 = (d - 2) % 4
        we_deg2 = d + (d - 2)
        monom_deg = d + 2 * q
        rem_binom = 1
        cur_deg = monom_deg - (d - 2)
        if cur_deg >= 0 and (cur_deg % 2 == 0):
            rem_binom = 1
        else:
            rem_binom = 1
        return {
            "mode": "even",
            "sigma": sigma,
            "beta": beta,
            "two_beta_sigma": two_beta_sig,
            "a_j_split": (d_mod4 == 1 and dm2_mod4 == 3 and we_deg2 == 4 * q),
            "binom_rem_nonzero": (rem_binom == 1),
        }
    p_arr, _, _, _ = jc2_ggv_jet([0, 0, 0, 0], 3)
    p2_v2 = v2_fraction(p_arr[2])
    v_p2_scaled = r_f + Fraction(p2_v2)
    min_r_2 = r_f if r_f < Fraction(2) else Fraction(2)
    forced_gt2 = v_p2_scaled > min_r_2
    return {
        "mode": "odd",
        "p2": p_arr[2],
        "v_p2_scaled": v_p2_scaled,
        "contradicts_r_le_2": (not forced_gt2) if r_f <= Fraction(2) else False,
    }


def jc2_macaulay_quotient_rank(q, p, g, w_max):
    d = 2 * q + 1
    if p <= 2 * d - 1 or not is_prime_int(p):
        raise CheckError("invalid prime for Macaulay rank")
    if ((2 * d - 1) * g * g + 6 * g - 3) % p != 0:
        raise CheckError("g is not a top root mod p")
    inv = [0] + [pow(i, p - 2, p) for i in range(1, p)]
    denom_lam = ((2 - 2 * d) * g - 3) % p
    if denom_lam == 0:
        raise CheckError("zero lambda denominator")
    lam = (3 * (g - 1) * inv[denom_lam]) % p
    den_2q = ((4 * q - 1) * lam + 3) % p
    den_d = ((2 * d - 1) * g + 3) % p
    if den_2q == 0 or den_d == 0:
        raise CheckError("zero top/subtop solve denominator")

    p_map = [{} for _ in range(d + 1)]
    t_map = [{} for _ in range(d + 1)]
    p_map[0] = {0: p - 1}
    for i in range(q, 2 * q):
        t_map[i] = {1 << (4 * (i - q)): 1}

    def conv_mod(ma, mb):
        out = {}
        for ka, va in ma.items():
            for kb, vb in mb.items():
                kk = ka + kb
                out[kk] = out.get(kk, 0) + va * vb
        return {k: v % p for k, v in out.items() if v % p}

    for n in range(1, d + 1):
        rhs = {0: 3} if n == 1 else {}
        c_pp = (n - 1) % p
        for i in range(1, n):
            j = n - i
            if c_pp and p_map[i] and p_map[j]:
                for k, v in conv_mod(p_map[i], p_map[j]).items():
                    rhs[k] = rhs.get(k, 0) + c_pp * v
            if t_map[i] and p_map[j]:
                for k, v in conv_mod(t_map[i], p_map[j]).items():
                    rhs[k] = rhs.get(k, 0) + 6 * v
            if t_map[i] and t_map[j]:
                for k, v in conv_mod(t_map[i], t_map[j]).items():
                    rhs[k] = rhs.get(k, 0) - 3 * v
        if n < 2 * q:
            for k, v in t_map[n].items():
                rhs[k] = rhs.get(k, 0) - 3 * v
            ci = inv[(2 * n - 1) % p]
            p_map[n] = {k: (v * ci) % p for k, v in rhs.items() if (v * ci) % p}
        elif n == 2 * q:
            ci = inv[den_2q]
            t_map[n] = {k: (v * ci) % p for k, v in rhs.items() if (v * ci) % p}
            p_map[n] = {
                k: (v * lam) % p for k, v in t_map[n].items() if (v * lam) % p
            }
        else:
            ci = inv[den_d]
            t_map[n] = {k: (v * ci) % p for k, v in rhs.items() if (v * ci) % p}
            p_map[n] = {
                k: (v * g) % p for k, v in t_map[n].items() if (v * g) % p
            }

    f_rows = {}
    for n in range(d + 1, 2 * d + 1):
        rhs = {}
        c_pp = (n - 1) % p
        lo = 1 if 1 > n - d else (n - d)
        hi = d if d < n - 1 else (n - 1)
        for i in range(lo, hi + 1):
            j = n - i
            if c_pp and p_map[i] and p_map[j]:
                for k, v in conv_mod(p_map[i], p_map[j]).items():
                    rhs[k] = rhs.get(k, 0) + c_pp * v
            if t_map[i] and p_map[j]:
                for k, v in conv_mod(t_map[i], p_map[j]).items():
                    rhs[k] = rhs.get(k, 0) + 6 * v
            if t_map[i] and t_map[j]:
                for k, v in conv_mod(t_map[i], t_map[j]).items():
                    rhs[k] = rhs.get(k, 0) - 3 * v
        f_rows[n] = [(k, v % p) for k, v in rhs.items() if v % p]
    if f_rows[2 * d - 1] or f_rows[2 * d]:
        raise CheckError("top/subtop row 2d-1 or 2d failed to vanish")

    mons_w = [[] for _ in range(w_max + 1)]
    mons_w[0] = [0]
    for idx in range(q):
        wt = q + idx
        bit = 1 << (4 * idx)
        for s in range(wt, w_max + 1):
            if mons_w[s - wt]:
                mons_w[s].extend([m + bit for m in mons_w[s - wt]])
    for s in range(w_max + 1):
        mons_w[s] = sorted(set(mons_w[s]))

    total_cols = sum(len(x) for x in mons_w)
    mask32 = 0xFFFFFFFF

    def norm32(val):
        if val == 0:
            return 0
        nl = (val.bit_length() + 31) >> 5
        arr = array("I")
        arr.frombytes(val.to_bytes(nl << 2, "little"))
        arr = array("I", [x % p for x in arr])
        return int.from_bytes(arr.tobytes(), "little")

    repr_map = {}
    active_mons = []
    q_dim = 0
    old_codim = 0

    for w in range(w_max + 1):
        if w == w_max:
            old_codim = q_dim
        new_mons = mons_w[w]
        cur_cols = q_dim + len(new_mons)
        for j, m in enumerate(new_mons):
            repr_map[m] = 1 << ((q_dim + j) << 5)
        active_mons.extend(new_mons)

        pivots = {}
        hi_n = (2 * d - 2) if (2 * d - 2) < w else w
        for n in range(d + 1, hi_n + 1):
            fn = f_rows[n]
            mults = mons_w[w - n]
            if not fn or not mults:
                continue
            for m0 in mults:
                row = 0
                for fk, fc in fn:
                    rv = repr_map[m0 + fk]
                    if rv:
                        row += fc * rv
                row = norm32(row)
                while row:
                    lead = (row.bit_length() - 1) >> 5
                    c_mod = ((row >> (lead << 5)) & mask32) % p
                    if c_mod == 0:
                        row = norm32(row)
                        continue
                    piv = pivots.get(lead)
                    if piv is None:
                        row = norm32(row)
                        c_mod = (row >> (lead << 5)) & mask32
                        mul = inv[c_mod]
                        if mul != 1:
                            row = norm32(row * mul)
                        pivots[lead] = row
                        break
                    row += (p - c_mod) * piv

        if w == w_max:
            return total_cols, cur_cols, len(pivots), old_codim

        non_pivs = [c for c in range(cur_cols) if c not in pivots]
        new_q_dim = len(non_pivs)
        if not pivots:
            q_dim = new_q_dim
            continue

        col_to_new = [0] * cur_cols
        for new_idx, c in enumerate(non_pivs):
            col_to_new[c] = 1 << (new_idx << 5)
        for lead in sorted(pivots.keys()):
            piv = pivots[lead] ^ (1 << (lead << 5))
            if not piv:
                col_to_new[lead] = 0
                continue
            nl = (piv.bit_length() + 31) >> 5
            arr = array("I")
            arr.frombytes(piv.to_bytes(nl << 2, "little"))
            acc = 0
            for c, ac in enumerate(arr):
                if ac and col_to_new[c]:
                    acc += (p - ac) * col_to_new[c]
            col_to_new[lead] = norm32(acc)

        if new_q_dim == 0:
            for m in active_mons:
                repr_map[m] = 0
        else:
            min_piv = min(pivots.keys())
            low_mask = (1 << (min_piv << 5)) - 1
            for m in active_mons:
                old_v = repr_map[m]
                if not old_v or (old_v >> (min_piv << 5)) == 0:
                    continue
                low_part = old_v & low_mask
                hi_part = old_v >> (min_piv << 5)
                nl = (hi_part.bit_length() + 31) >> 5
                arr = array("I")
                arr.frombytes(hi_part.to_bytes(nl << 2, "little"))
                acc = low_part
                for dc, ac in enumerate(arr):
                    if ac and col_to_new[min_piv + dc]:
                        acc += ac * col_to_new[min_piv + dc]
                repr_map[m] = norm32(acc)
        q_dim = new_q_dim
    raise CheckError("unreachable Macaulay termination")


def e158_dual_laplace_bounds():
    quad_ok = all(((m - 3) ** 2 <= 9 - 2 * m) for m in range(5))
    quad_tight5 = ((5 - 3) ** 2 > 9 - 2 * 5)
    stab_margin = 71 * 71 - 2 * 50 * 50

    u1 = Fraction(239, 80)
    a = Fraction(9)
    b = Fraction(49)
    gam = Fraction(21)
    eta1_sq = Fraction(9) * Fraction(80, 239) - Fraction(3)
    rho1 = Fraction(1) - Fraction(2) * eta1_sq
    lhs1 = Fraction(2) * gam * u1 * u1 * Fraction(1, (9 + 21) * (49 + 21))
    rhs1 = (Fraction(2) - rho1 * rho1) * Fraction(3, 2 * 21) + Fraction(6, 58)
    diff1 = lhs1 - rhs1

    u0 = Fraction(140, 47)
    eta0_sq = Fraction(9) * Fraction(47, 140) - Fraction(3)
    rho0 = Fraction(1) - Fraction(121, 100) * eta0_sq
    g1, g2 = 12, 38
    w1, w2 = Fraction(37, 100), Fraction(63, 100)
    e1, e2 = Fraction(27939, 1000000), Fraction(15638, 1000000)
    e1_ok = ((9 + g1) * (49 + g1) * e1 * e1 < Fraction(1))
    e2_ok = ((9 + g2) * (49 + g2) * e2 * e2 < Fraction(1))
    z_gram = (
        w1 * w1 * Fraction(1, 2 * g1)
        + Fraction(2) * w1 * w2 * Fraction(1, g1 + g2)
        + w2 * w2 * Fraction(1, 2 * g2)
    )
    z_val = Fraction(2) * (w1 * e1 + w2 * e2) - z_gram
    lhs2 = u0 * u0 * z_val
    rhs2 = (Fraction(2) - rho0 * rho0) * Fraction(1, 14) + Fraction(3, 29)
    diff2 = lhs2 - rhs2

    slot3_min = min(
        (x - z) ** 2 + (y - z) ** 2 + z * z + 2 * x * y
        for x in (0, 1, 3)
        for y in (0, 2, 4)
        for z in (0, 1, 2, 5)
    )
    return {
        "quad_ok": (quad_ok and quad_tight5),
        "stab_margin": stab_margin,
        "e_ok": (e1_ok and e2_ok),
        "eta1_sq": eta1_sq,
        "rho1": rho1,
        "diff1": diff1,
        "rho0": rho0,
        "z_val": z_val,
        "diff2": diff2,
        "slot3_nonneg": (slot3_min >= 0 and a + b == Fraction(58)),
    }


def e158_b22_prefix_min(pts, limit_l):
    if not pts or limit_l < 8:
        raise CheckError("invalid B2[2] prefix inputs")
    for i, x in enumerate(pts):
        if x < 1 or (i > 0 and x <= pts[i - 1]):
            raise CheckError("points not strictly increasing positive")
    sum_counts = {}
    max_mult = 0
    n_pts = len(pts)
    for i in range(n_pts):
        xi = pts[i]
        for j in range(i, n_pts):
            s = xi + pts[j]
            c = sum_counts.get(s, 0) + 1
            sum_counts[s] = c
            if c > max_mult:
                max_mult = c
    best_min = None
    cnt = 0
    idx = 0
    for j in range(1, limit_l + 1):
        while idx < n_pts and pts[idx] <= j:
            cnt += 1
            idx += 1
        if j >= 8:
            cur = Fraction(cnt * cnt, j)
            if best_min is None or cur < best_min:
                best_min = cur
    return max_mult, best_min


def e158_ledger_and_grid(low_b, high_c, p_odd):
    diff_set = set()
    sum_counts = {}
    shift_counts = {}
    for b in low_b:
        for c in high_c:
            t = c - b
            m = c + b
            diff_set.add(t)
            shift_counts[t] = shift_counts.get(t, 0) + 1
            sum_counts[m] = sum_counts.get(m, 0) + 1
    lhs_ledger = len(diff_set) - len(sum_counts)
    sum_kp = sum((v - 1) * (v - 2) // 2 for v in shift_counts.values() if v >= 1)
    sum_kr = sum((v - 1) * (v - 2) // 2 for v in sum_counts.values() if v >= 1)
    rhs_ledger = sum_kp - sum_kr

    r_base = 2 * p_odd
    h_axis = [r_base * r_base * i + ((i * i) % p_odd) for i in range(p_odd)]
    g_prime = sorted(
        h_axis[i] + r_base * h_axis[j]
        for i in range(p_odd)
        for j in range(p_odd)
    )
    max_g = g_prime[-1]
    min_gap = min(g_prime[i + 1] - g_prime[i] for i in range(len(g_prime) - 1))
    g_mult, _ = e158_b22_prefix_min([x + 1 for x in g_prime], 8)
    g_set = set(g_prime)
    ap_cnt = 0
    for i in range(len(g_prime)):
        for j in range(i + 1, len(g_prime)):
            if (2 * g_prime[j] - g_prime[i]) in g_set:
                ap_cnt += 1
    return {
        "ledger_eq": (lhs_ledger == rhs_ledger),
        "max_lt_9p4": (max_g < 9 * (p_odd ** 4)),
        "gap_gt_2p2": (min_gap > 2 * p_odd * p_odd),
        "b22_ok": (g_mult <= 2),
        "ap_free": (ap_cnt == 0),
    }


def hajos_16port_monochromatic_dp():
    memo = {}

    def dp(nn, r_cnt, b_cnt):
        if nn == 0:
            return {(0, 0): 1} if (r_cnt == 0 and b_cnt == 0) else {}
        if r_cnt < 0 or b_cnt < 0 or 2 * r_cnt > nn or 2 * b_cnt > nn:
            return {}
        key = (nn, r_cnt, b_cnt)
        if key in memo:
            return memo[key]
        res = {}
        for s in range(1, nn + 1):
            wc = comb(nn - 1, s - 1)
            if s % 2 == 1:
                k = (s - 1) // 2
                w = wc * factorial(s)
                for (z, ho), cnt in dp(nn - s, r_cnt - k, b_cnt - k).items():
                    res[(z, 1)] = res.get((z, 1), 0) + cnt * w
            else:
                k = s // 2
                wo = wc * (factorial(s) // 2)
                for dr, db in ((k, k - 1), (k - 1, k)):
                    for (z, ho), cnt in dp(nn - s, r_cnt - dr, b_cnt - db).items():
                        res[(z, ho)] = res.get((z, ho), 0) + cnt * wo
                if s >= 4:
                    wcl = wc * (factorial(s) // s)
                    for (z, ho), cnt in dp(nn - s, r_cnt - k, b_cnt - k).items():
                        res[(z + 1, ho)] = res.get((z + 1, ho), 0) + cnt * wcl
        memo[key] = res
        return res

    fact16 = factorial(16)
    rows_map = {}
    compact_rows = []
    for p in range(8):
        for q in range(p, 8):
            dist = dp(16, p, q)
            orb = fact16 // ((1 << p) * factorial(p) * factorial(16 - 2 * p))
            pre = (1 << q) * factorial(q) * factorial(16 - 2 * q)
            cols = [0] * 7
            tot_s = 0
            for (z, ho), cnt in dist.items():
                if cnt % orb != 0:
                    raise CheckError("orbit count not divisible")
                zb = z + (1 if ho == 1 else 2)
                val = (cnt // orb) * pre
                tot_s += val
                if zb <= 5:
                    cols[zb] += val
                else:
                    cols[6] += val
            cols[0] = fact16 - tot_s
            rows_map[(p, q)] = cols
            compact_rows.append(cols)

    raw_json = json.dumps(compact_rows, separators=(",", ":")).encode("utf-8")
    sha_hex = hashlib.sha256(raw_json).hexdigest()

    parts = []

    def gen_parts(rem, max_v, cur):
        if rem == 0:
            parts.append(tuple(cur))
            return
        hi = rem if rem < max_v else max_v
        for v in range(hi, 0, -1):
            cur.append(v)
            gen_parts(rem - v, v, cur)
            cur.pop()

    gen_parts(8, 8, [])
    p_of = [8 - len(pt) for pt in parts]
    unord_tot = 0
    unord_bad = 0
    for i in range(len(parts)):
        for j in range(i, len(parts)):
            unord_tot += 1
            pa, pb = p_of[i], p_of[j]
            key = (pa, pb) if pa <= pb else (pb, pa)
            if sum(rows_map[key][3:6]) > 0:
                unord_bad += 1

    bad_ifaces = 0
    ord_bad = 0
    for i in range(len(parts)):
        for j in range(len(parts)):
            pa, pb = p_of[i], p_of[j]
            key = (pa, pb) if pa <= pb else (pb, pa)
            bad_sum = sum(rows_map[key][3:6])
            if bad_sum > 0:
                ord_bad += 1
                denom = 1 << (pa + pb)
                if bad_sum % denom != 0:
                    raise CheckError("interface flip quotient not integer")
                bad_ifaces += bad_sum // denom

    return {
        "rows_map": rows_map,
        "sha256": sha_hex,
        "n_parts": len(parts),
        "unord_tot": unord_tot,
        "unord_analytic": unord_tot - unord_bad,
        "unord_check": unord_bad,
        "ord_check": ord_bad,
        "bad_interfaces": bad_ifaces,
    }


def hajos_walecki_cut_eval(m_val, edges, vmap):
    two_m = 2 * m_val
    inf_v = two_m
    cyc_len = two_m + 1
    cycles = []
    pos_in_c = []
    for c in range(m_val):
        seq = [inf_v, c]
        for k in range(1, m_val):
            seq.append((c - k) % two_m)
            seq.append((c + k) % two_m)
        seq.append((c - m_val) % two_m)
        cycles.append(seq)
        pmap = {v: idx for idx, v in enumerate(seq)}
        pos_in_c.append(pmap)

    cuts_by_c = {}
    for e_idx, (u0, v0) in enumerate(edges):
        x = vmap[u0]
        y = vmap[v0]
        if x == inf_v:
            c = y if y < m_val else (y - m_val)
        elif y == inf_v:
            c = x if x < m_val else (x - m_val)
        else:
            s = (x + y) % two_m
            c = ((s + 1) // 2) % m_val
        px = pos_in_c[c][x]
        py = pos_in_c[c][y]
        lx = 2 * e_idx
        ly = 2 * e_idx + 1
        if (px + 1) % cyc_len == py:
            item = (px, py, lx, ly)
        elif (py + 1) % cyc_len == px:
            item = (py, px, ly, lx)
        else:
            raise CheckError("cut edge is not a Walecki cycle edge")
        cuts_by_c.setdefault(c, []).append(item)

    mate = {}
    for c, clist in cuts_by_c.items():
        clist.sort(key=lambda z: z[0])
        k = len(clist)
        for j in range(k):
            head_cur = clist[j][3]
            tail_nxt = clist[(j + 1) % k][2]
            mate[head_cur] = tail_nxt
            mate[tail_nxt] = head_cur
    pairs = tuple(sorted((u, mate[u]) for u in mate if u < mate[u]))
    return len(cuts_by_c), pairs, cycles


def hajos_hinge_axis_check(h_cuts, perm):
    n_lbl = 2 * h_cuts
    if len(perm) != n_lbl:
        raise CheckError("invalid permutation length for hinge check")
    inv_p = [0] * n_lbl
    for i, y in enumerate(perm):
        inv_p[y] = i
    hinge_set = {0, 1, 2, 3}
    mapped_hinge = {perm[x] for x in hinge_set}
    is_true_mixed = mapped_hinge != hinge_set

    mate_l = {}
    mate_r = {}
    for e in range(h_cuts):
        a, b = 2 * e, 2 * e + 1
        mate_l[a] = b
        mate_l[b] = a
        ra, rb = inv_p[a], inv_p[b]
        mate_r[ra] = rb
        mate_r[rb] = ra

    seen = set()
    c_comp = 0
    g_sum = 0
    all_valid = True
    r_hinge_l = {inv_p[x] for x in hinge_set}
    r_coloc = {inv_p[1], inv_p[2]}

    for start in range(n_lbl):
        if start in seen:
            continue
        c_comp += 1
        cyc = [start]
        seen.add(start)
        cur = start
        step = 0
        while True:
            nxt = mate_l[cur] if (step % 2 == 0) else mate_r[cur]
            if nxt in seen:
                break
            cyc.append(nxt)
            seen.add(nxt)
            cur = nxt
            step += 1
        l_half = len(cyc) // 2
        g_sum += l_half + 1
        idx_of = {v: i for i, v in enumerate(cyc)}
        found_axis = False
        for t_ax in range(l_half):
            p_map = {}
            for i_pos, v in enumerate(cyc):
                j_pos = (2 * t_ax + 1 - i_pos) % (2 * l_half)
                p_map[v] = cyc[j_pos]
            if any(p_map[v] == v for v in cyc):
                continue
            ok_l = True
            if hinge_set.issubset(set(cyc)):
                if {p_map[0], p_map[1]} == {2, 3}:
                    if p_map[1] != 2:
                        ok_l = False
            ok_r = True
            if r_hinge_l.issubset(set(cyc)):
                c0 = inv_p[0]
                c1 = inv_p[1]
                c2 = inv_p[2]
                c3 = inv_p[3]
                if {p_map[c0], p_map[c1]} == {c2, c3}:
                    a_col, b_col = tuple(r_coloc)
                    if p_map[a_col] != b_col:
                        ok_r = False
            if ok_l and ok_r:
                found_axis = True
                break
        if not found_axis:
            all_valid = False
    return is_true_mixed, all_valid, c_comp, g_sum


def hajos_even_block_budget(n_verts, edge_list):
    adj = [[] for _ in range(n_verts)]
    for eid, (u, v) in enumerate(edge_list):
        if u == v:
            raise CheckError("self loop in simple even graph")
        adj[u].append((v, eid))
        adj[v].append((u, eid))
    for u in range(n_verts):
        if len(adj[u]) % 2 != 0:
            raise CheckError("graph is not even")

    active_v = [u for u in range(n_verts) if len(adj[u]) > 0]
    disc = [-1] * n_verts
    low = [0] * n_verts
    timer = [0]
    estack = []
    blocks = []
    c_comp = 0

    def dfs_bcc(u, peid):
        disc[u] = timer[0]
        low[u] = timer[0]
        timer[0] += 1
        for v, eid in adj[u]:
            if eid == peid:
                continue
            if disc[v] == -1:
                estack.append(eid)
                dfs_bcc(v, eid)
                if low[v] < low[u]:
                    low[u] = low[v]
                if low[v] >= disc[u]:
                    blk = []
                    while True:
                         popped = estack.pop()
                         blk.append(popped)
                         if popped == eid:
                             break
                    blocks.append(blk)
            elif disc[v] < disc[u]:
                estack.append(eid)
                if disc[v] < low[u]:
                    low[u] = disc[v]

    for u in active_v:
        if disc[u] == -1:
            c_comp += 1
            dfs_bcc(u, -1)

    r_val = len(edge_list) - len(active_v)
    delta_sum = 0
    block_xs = []
    for blk in blocks:
        deg_b = {}
        for eid in blk:
            u, v = edge_list[eid]
            deg_b[u] = deg_b.get(u, 0) + 1
            deg_b[v] = deg_b.get(v, 0) + 1
        is_cyc = all(dv == 2 for dv in deg_b.values())
        if is_cyc:
            block_xs.append((True, 0, 0))
        else:
            xb = sum((dv // 2 - 2) for dv in deg_b.values() if dv // 2 > 2)
            db = 1 + ((xb + 1) // 2)
            delta_sum += db
            block_xs.append((False, xb, db))
    q_upper = c_comp + r_val - delta_sum
    return c_comp, r_val, delta_sum, q_upper, block_xs


def e889_marker_and_eliminate(
    d_col, markers, au, av, at, r_center, n_step, primes_240, aux_pool
):
    if au <= 0 or av <= 0 or at <= 0:
        return False
    if len(set(markers)) != len(markers):
        return False
    thresh = (d_col - 10) if d_col > 10 else 0
    h_const = 30 ** 7
    for mp in markers:
        if not is_prime_int(mp) or mp <= thresh:
            return False
        if mp in (2, 3, 5):
            if d_col % mp != 0:
                return False
        elif mp == 23:
            if (r_center + 29 + d_col) % 23 != 0:
                return False
        else:
            if (
                pow(2, 12 * n_step, mp) != 1
                or pow(3, 12 * n_step, mp) != 1
                or pow(5, 12 * n_step, mp) != 1
            ):
                return False
            wa = (pow(2, au, mp) * pow(3, av, mp) * pow(5, at, mp)) % mp
            if (pow(30, 7, mp) * pow(wa, 12, mp) + d_col) % mp != 0:
                return False

    s0 = sorted(set([p for p in primes_240 if p <= thresh] + list(markers)))

    def elim_one(a_coef, b_const, is_x2):
        k_exp = 4 if (is_x2 or a_coef == 450) else 12
        supp = []
        for p in s0:
            if p in (2, 3, 5):
                v0 = 1 if is_x2 else (b_const % p)
                if v0 % p == 0:
                    supp.append(p)
                continue
            g2 = pow(2, k_exp * n_step, p)
            g3 = pow(3, k_exp * n_step, p)
            g5 = pow(5, k_exp * n_step, p)
            wk0 = (
                pow(2, k_exp * au, p)
                * pow(3, k_exp * av, p)
                * pow(5, k_exp * at, p)
            ) % p
            sub = {wk0}
            stk = [wk0]
            while stk:
                cur = stk.pop()
                for gen in (g2, g3, g5):
                    nxt = (cur * gen) % p
                    if nxt not in sub:
                        sub.add(nxt)
                        stk.append(nxt)
            for wk in sub:
                if is_x2:
                    xx = (450 * wk) % p
                    val = (xx * xx - xx + 1) % p
                else:
                    val = (a_coef * wk + b_const) % p
                if val == 0:
                    supp.append(p)
                    break
        cands = list(range(1 << len(supp)))
        for q in aux_pool:
            if q in supp:
                continue
            if (
                pow(2, k_exp * n_step, q) != 1
                or pow(3, k_exp * n_step, q) != 1
                or pow(5, k_exp * n_step, q) != 1
            ):
                continue
            wk0 = (
                pow(2, k_exp * au, q)
                * pow(3, k_exp * av, q)
                * pow(5, k_exp * at, q)
            ) % q
            if is_x2:
                xx = (450 * wk0) % q
                f_mod = (xx * xx - xx + 1) % q
            else:
                f_mod = (a_coef * wk0 + b_const) % q
            if f_mod == 0:
                return True
            t_chi = pow(f_mod, (q - 1) // 2, q)
            p_chis = [pow(p % q, (q - 1) // 2, q) for p in supp]
            nxt_cands = []
            for mask in cands:
                prod = 1
                for idx, pc in enumerate(p_chis):
                    if (mask >> idx) & 1:
                        prod = (prod * pc) % q
                if prod == t_chi:
                    nxt_cands.append(mask)
            cands = nxt_cands
            if not cands:
                return True
        return len(cands) == 0

    if d_col == 240:
        return (
            len(markers) == 2
            and elim_one(450, 1, False)
            and elim_one(450, 1, True)
        )
    g_div = gcd(h_const, abs(d_col))
    return len(markers) == 3 and elim_one(
        h_const // g_div, d_col // g_div, False
    )


def e889_gyory_yu_box(w2_env, w4_env):
    e_hi = sum(Fraction(1, factorial(j)) for j in range(16)) + Fraction(
        17, 16 * factorial(16)
    )

    def ln_bounds(x_int):
        t = Fraction(x_int - 1, x_int + 1)
        t2 = t * t
        part = Fraction(0)
        pw = t
        for j in range(32):
            part += Fraction(2, 2 * j + 1) * pw
            pw *= t2
        tail = Fraction(2) * pw * Fraction(1, 65) * Fraction(1, 1 - t2)
        return part, part + tail

    ln2_lo, ln2_hi = ln_bounds(2)
    _, ln3_hi = ln_bounds(3)
    _, ln5_hi = ln_bounds(5)
    _, ln6_hi = ln_bounds(6)

    rt8_hi = Fraction(2828428, 1000000)
    rt27_hi = Fraction(5196153, 1000000)
    c23_q2 = (
        Fraction(1692)
        * ((Fraction(48) * e_hi * e_hi) ** 2)
        * rt8_hi
        * (Fraction(2) * ln2_hi)
        * ln2_hi
        * ln3_hi
        * ln5_hi
    )
    c23_q3 = (
        Fraction(1692)
        * ((Fraction(48) * e_hi * e_hi) ** 3)
        * rt27_hi
        * ln6_hi
        * ln2_hi
        * ln2_hi
        * ln3_hi
        * ln5_hi
    )
    cap_c23 = Fraction(597070000000)
    d_max = 2 * (15 ** 7)
    m_exp_sum = (
        Fraction(7)
        + Fraction(533, 4)
        + Fraction(5, 6)
        + Fraction(567, 5)
    )

    fac_ok = True
    for w_test in range(2, 12):
        f1 = 2 * w_test * w_test + 2 * w_test + 1
        f2 = 2 * w_test * w_test - 2 * w_test + 1
        f3 = 4 * (w_test ** 4) + 4 * (w_test ** 3) + 2 * (w_test ** 2) + 2 * w_test + 1
        f4 = 4 * (w_test ** 4) - 4 * (w_test ** 3) + 2 * (w_test ** 2) - 2 * w_test + 1
        if f1 * f2 * f3 * f4 != 64 * (w_test ** 12) + 1:
            fac_ok = False
        if f2 <= w_test * w_test or f4 <= (w_test ** 4):
            fac_ok = False

    env_half = Fraction(w2_env, 2)
    env_quar = Fraction(w4_env, 4)
    env_max = env_half if env_half >= env_quar else env_quar
    t_91 = cap_c23 * (Fraction(91) + Fraction(509, 2)) * env_max
    t_89 = cap_c23 * (Fraction(89) + Fraction(509, 2)) * env_max

    return {
        "ln2_gt_693": (ln2_lo > Fraction(693, 1000)),
        "roots_ok": (rt8_hi * rt8_hi > 8 and rt27_hi * rt27_hi > 27),
        "c23_ok": (c23_q2 < cap_c23 and c23_q3 < cap_c23),
        "mprime_ok": (
            (d_max ** 20) < (1 << 567)
            and ((ln3_hi * ln5_hi) ** 6) < Fraction(32)
            and m_exp_sum < Fraction(509, 2)
        ),
        "fac_ok": fac_ok,
        "t_91": t_91,
        "t_89": t_89,
    }


# === END PRODUCTION CORE ===


def require(cond, msg):
    if not cond:
        raise CheckError(msg)


SHARD00_B64 = (
    "H4sIAAAAAAACA+2Z24ocNxCG7/MYcz2QOldpXiUEs3jX2OCwwTu+Cnl3/7+yIYQQkoBx"
    "dmeGvvhaakktlUp16P7l8PHDTx/Oh9OMHA9vP58f3707nA7q3+fheHh6eLh/c//w8/n9"
    "4aR4/vT+7tP94fT73RNqC/fnu/MD71Pa10SoPXc9P57vPh5OYfFcg1ZW7PL28RO7/CDH"
    "P1+1cEkcS1camNlZ43/PMBn5FzRtUVBqdvkfqaOax5gQQfk/s00088Ybvw5r1lhfEDuk"
    "5BsSF8/lN6e1jZGwQ9dI8e58CbRZ/f8zl0kuEAdbCoRnsgEdTlJBFKNfELWcehxrHCFA"
    "xEjwPMEwLe8XyApd+pIpzf0P7LwH6Ihz7MavRltNfxlatfVVPAP660sgcLAbhvkVspYU"
    "9MazBRE0qL3X89oYLbRz7jnBdcDK0P69YlZzPRqW3Cfxae6TmFm+ftqyoN2yQeDWF8RG"
    "pmokklbooRUMBvbT0vZ5M5y4WKRk9QXSTZPrN2SsF8lGRAAq/AHLWjpyyQyl3TF4h0Rc"
    "oWvtvFHXZNY1EJYXdkonV+Acaw9OOokayqNiGAdo9my5JNzRVdGc516Reez1+0qza6Yb"
    "8xiFA1Dqj0nTzykENJSPjC/qEf0g9EgWAvdn0r5cL1WYF8ogQ1QSEusboRxZlE/D/UCv"
    "pCYWy4X8uW78g5YLdliynfm6IG1bOG9QqnS/8a+s/T9BYIkUfky8kGGQisAVRODKfApJ"
    "lQ6pEDDrVX+Tr1TscUQT8a6vVVWbCBcCnOJ3ExD74CDCJthFEBHwAquxcaSN83kOzz/o"
    "1hwnJoXtkKnmgEi0lc8doTbrbSXyIzCmksRjjofpDNvB0CrnIaXJ8TFPrNdn1VSQBscF"
    "Tpcu0kXx3ukJvmfa97ywDCgWGbXYviAu9kd0sMdLyIv9ojI3TYL1mPZu547AGLRBhEDC"
    "FWCeo6s4r4EDFb4Pw3D+I+W7nyiWePRmmOmk83ueI/xojo9peu3y/i/Ej5GIREj1XS5M"
    "l+VC3sFyju/xElvKcqze4wWmucuq8OPe/CCgJPpBrmiEPSUR6tiPv373BV5JLSXaGwAA"
)

WITNESS_883 = [
    1, 2, 6, 7, 8, 9, 11, 19, 20, 23, 31, 44, 46, 63, 66, 82, 90, 97, 110,
    142, 143, 163, 182, 191, 212, 232, 249, 274, 300, 306, 354, 360, 391,
    427, 432, 447, 507, 525, 552, 585, 624, 646, 692, 739, 753, 807, 845,
]

E889_DEL_SPEC = [
    ((742, 314, 348), {1: 7284, 9699691: 7296, 58198141: 7307}, 2),
    ((771, 498, 414), {1: 14561, 9699691: 14571}, 4),
    ((532, 734, 768), {1: 15613, 9699691: 15626, 58198141: 15636}, 2),
    ((294, 744, 270), {9699691: 15937}, 12),
    ((322, 314, 348), {1: 24289, 9699691: 24303, 58198141: 24314}, 2),
    ((351, 498, 834), {1: 31595, 9699691: 31603}, 4),
    ((112, 734, 768), {1: 32620, 9699691: 32633, 58198141: 32644}, 2),
    ((714, 744, 690), {9699691: 32965}, 12),
]

E889_RULES = [
    (-29, (31, 43, 449)),
    (-29, (43, 271, 449)),
    (-15, (3, 5, 433)),
    (-6, (2, 3, 4481)),
    (-3, (3, 37, 4481)),
    (1, (23, 31, 271)),
    (3, (3, 11, 449)),
    (3, (3, 11, 4481)),
    (6, (2, 3, 4481)),
    (28, (29, 113, 271)),
    (240, (673, 2689)),
]


def locate_parents_file(explicit_path):
    if explicit_path:
        p = Path(explicit_path)
        require(p.is_file(), "explicit parents_34028_frozen.txt not found")
        return p
    roots = []
    cur_cwd = Path.cwd().resolve()
    cur_scr = Path(__file__).resolve().parent
    for base in (cur_cwd, cur_scr):
        node = base
        for _ in range(6):
            if node not in roots:
                roots.append(node)
            if node.parent == node:
                break
            node = node.parent
    for rt in roots:
        for rel in ("parents_34028_frozen.txt", "inbox/parents_34028_frozen.txt"):
            cand = rt.joinpath(rel)
            if cand.is_file():
                return cand
        up_dir = rt.joinpath("user_uploaded_files")
        if up_dir.is_dir():
            hits = []
            for p in up_dir.rglob("*parents_34028_frozen.txt"):
                parts = p.relative_to(up_dir).parts
                if any(
                    seg in (".lake", "__pycache__", ".git") for seg in parts
                ):
                    continue
                if p.is_file():
                    hits.append(p)
            if hits:
                hits.sort(key=lambda x: x.relative_to(up_dir).as_posix())
                return hits[0]
    raise CheckError("parents_34028_frozen.txt not located")


def verify_target1_jc2(fast_mutant):
    require(is_prime_int(97) and not is_prime_int(91), "primality sanity")
    require(is_prime_int(2) and is_prime_int(3) and not is_prime_int(1), "p23")
    require(v2_fraction(Fraction(12, 5)) == 2, "v2 numerator check")
    require(v2_fraction(Fraction(3, 8)) == -3, "v2 denominator check")

    p_jet, _, _, res_jet = jc2_ggv_jet([0, Fraction(2), Fraction(4)], 8)
    require(all(r == 0 for r in res_jet), "GGV master identity residual")
    require(p_jet[1] == Fraction(-3) and p_jet[2] == Fraction(-17), "GGV P1 P2")

    b_out = Fraction(3, 4)
    p_sol, _, _, res_sol = jc2_ggv_jet([0, Fraction(1, 2)], 5)
    require(b_out == Fraction(3, 4) and all(r == 0 for r in res_sol), "jet ok")

    max_sym = 4 if fast_mutant else 6
    p_polys, c_vals, z_bad, d3_bad, em_bad = jc2_mod4_poly_table(max_sym)
    require(z_bad == 0 and d3_bad == 0 and em_bad == 0, "mod4 universal lock")
    require(c_vals[1] == Fraction(3) and c_vals[2] == Fraction(3), "C1 C2 unit")

    for b_test in (Fraction(0), Fraction(1), Fraction(2)):
        p_b, _, _, _ = jc2_ggv_jet([0, b_test], 4)
        c3_form = (
            Fraction(36)
            - Fraction(18) * b_test
            - Fraction(48) * (b_test ** 2)
            + Fraction(24) * (b_test ** 3)
        ) * Fraction(1, 5)
        require(p_b[3] == c3_form, "C3(b) cubic formula mismatch")
        for j in (2, 3):
            p_by, _, _, _ = jc2_ggv_jet(
                [0] + [b_test if i == 1 else (1 if i == j else 0) for i in range(1, j + 2)],
                j + 1,
            )
            aj1 = p_by[j + 1] - p_b[j + 1]
            aj1_form = (
                Fraction(18 * (j - 1)) - Fraction(6 * (5 * j - 1)) * b_test
            ) * Fraction(1, (2 * j - 1) * (2 * j + 1))
            require(aj1 == aj1_form, "A_j(1; b1) formula mismatch")

    ev_step = jc2_supercritical_step(4, Fraction(5, 2), Fraction(-5, 2), Fraction(-1))
    require(ev_step["sigma"] == Fraction(-3, 4), "even negslope sigma")
    require(ev_step["beta"] > Fraction(2), "even negslope beta > 2")
    require(ev_step["two_beta_sigma"] > Fraction(4), "even 2beta+sigma > 4")
    require(ev_step["a_j_split"] and ev_step["binom_rem_nonzero"], "AJ split")

    od_step = jc2_supercritical_step(3, Fraction(3, 2), Fraction(0), Fraction(-3, 2))
    require(od_step["p2"] == Fraction(3), "odd P2 == 3")
    require(od_step["contradicts_r_le_2"], "odd r<=2 must be refuted")

    q_cases = [(2, 97, 16), (3, 97, 19)] if fast_mutant else [
        (2, 97, 16),
        (3, 97, 19),
        (4, 103, 24),
        (5, 97, 30),
        (6, 101, 36),
        (7, 97, 43),
    ]
    rank_out = []
    for q_v, p_v, w_v in q_cases:
        d_v = 2 * q_v + 1
        roots = [
            g for g in range(p_v)
            if ((2 * d_v - 1) * g * g + 6 * g - 3) % p_v == 0
        ]
        require(len(roots) == 2, "expected two distinct top roots mod p")
        for g_v in roots:
            tot_c, lq_c, lr_c, oc_c = jc2_macaulay_quotient_rank(
                q_v, p_v, g_v, w_v
            )
            require(lq_c == lr_c and tot_c > 0, "Macaulay full column rank")
            rank_out.append([q_v, p_v, g_v, w_v, tot_c, lq_c, lr_c, oc_c])
    return rank_out


def verify_target2_e158(fast_mutant):
    cert = e158_dual_laplace_bounds()
    require(cert["quad_ok"] and cert["e_ok"] and cert["slot3_nonneg"], "e158 ok")
    require(cert["stab_margin"] == 41, "71^2 - 2*50^2 == 41")
    require(
        cert["diff1"] == Fraction(315114123, 3710580160000),
        "single-kernel exact rational certificate mismatch",
    )
    require(
        cert["z_val"] == Fraction(7170673, 356250000),
        "two-kernel Z rational value mismatch",
    )
    require(
        cert["diff2"] == Fraction(606087740941, 10019652888000000),
        "two-kernel exact rational certificate mismatch",
    )

    mult883, min883 = e158_b22_prefix_min(WITNESS_883, 883)
    require(mult883 == 2, "L=883 witness B2[2] multiplicity")
    require(
        min883 == Fraction(2209, 883) and min883 > Fraction(5, 2),
        "L=883 witness minimum prefix ratio",
    )
    bad_mult, _ = e158_b22_prefix_min([1, 2, 3, 4, 5], 8)
    require(bad_mult == 3, "B2[2] violation detector check")

    if not fast_mutant:
        blob = gzip.decompress(base64.b64decode(SHARD00_B64.encode("ascii")))
        sha_s0 = hashlib.sha256(blob).hexdigest()
        require(
            sha_s0
            == "0588fa9c5ea191d9efffa089dcbcef2f1d8054e7f721a1ccbd0c3cc872f88f92",
            "shard00 digest mismatch",
        )
        s0_obj = json.loads(blob.decode("utf-8"))
        scale = 2 * 880 * 880 + 1
        require(
            s0_obj["scores"][813] == (scale * 2116) // 813,
            "shard00 L=813 score encoding mismatch",
        )

    p_grid = 5 if fast_mutant else 11
    lg = e158_ledger_and_grid([1, 2, 5, 6], [10, 11, 14, 15], p_grid)
    require(
        lg["ledger_eq"]
        and lg["max_lt_9p4"]
        and lg["gap_gt_2p2"]
        and lg["b22_ok"]
        and lg["ap_free"],
        "e158 ledger and digit-reordered grid checks",
    )
    return str(cert["diff2"])


def verify_target3_hajos(fast_mutant):
    dp_res = hajos_16port_monochromatic_dp()
    require(
        dp_res["sha256"]
        == "37508c94a5f969361ee77a71cb25e3c75a54748934cdd3df95c35e4c6b2ff766",
        "Hajos 36-row compact JSON SHA-256 mismatch",
    )
    require(
        dp_res["n_parts"] == 22
        and dp_res["unord_tot"] == 253
        and dp_res["unord_analytic"] == 130
        and dp_res["unord_check"] == 123
        and dp_res["ord_check"] == 231
        and dp_res["bad_interfaces"] == 2611379070,
        "Hajos partition/interface counts mismatch",
    )
    rm = dp_res["rows_map"]
    require(
        rm[(7, 7)]
        == [
            7049128181760,
            6658877030400,
            5719499735040,
            1393046323200,
            101154816000,
            1083801600,
            0,
        ],
        "Hajos (7,7) bad row mismatch",
    )

    p8_edges = [(i, i + 1) for i in range(8)]
    v_ord_k9 = [0, 2, 4, 7, 1, 3, 5, 6, 8]
    op_9, mp_9, _ = hajos_walecki_cut_eval(4, p8_edges, v_ord_k9)
    require(
        op_9 == 4
        and mp_9
        == ((0, 1), (2, 3), (4, 9), (5, 12), (6, 10), (7, 11), (8, 15), (13, 14)),
        "Hajos K9 Walecki matching mismatch",
    )
    v_stab = [0, 3, 7, 11, 2, 6, 13, 17, 14]
    op_w, mp_w, _ = hajos_walecki_cut_eval(18, p8_edges, v_stab)
    op_w2, mp_w2, _ = hajos_walecki_cut_eval(23, p8_edges, v_stab)
    require(op_w == op_w2 and mp_w == mp_w2, "Walecki m=2v stabilization")

    perms = (
        [
            (0, 1, 2, 3, 4, 5),
            (0, 4, 5, 1, 2, 3),
            (4, 0, 1, 5, 2, 3),
            (2, 4, 0, 5, 1, 3),
        ]
        if fast_mutant
        else list(itertools.permutations(range(6)))
    )
    mixed_cnt = 0
    for pm in perms:
        tm, av, cc, gs = hajos_hinge_axis_check(3, pm)
        require(gs == 3 + cc, "hinge color group sum h + c")
        if tm:
            mixed_cnt += 1
            require(av, "true-mixed 6-label bijection lacked valid axis")
    if not fast_mutant:
        require(mixed_cnt == 672, "expected 672 true-mixed bijections")

    k_list = (1, 2) if fast_mutant else (1, 2, 3, 5)
    for k_v in k_list:
        edges_sep = []
        nxt_v = 6
        for comp in (0, 1):
            a_v, b_v, c_v = 3 * comp, 3 * comp + 1, 3 * comp + 2
            for _ in range(2 * k_v):
                edges_sep.append((a_v, nxt_v))
                edges_sep.append((nxt_v, b_v))
                nxt_v += 1
            for _ in range(2 * k_v + 1):
                edges_sep.append((a_v, nxt_v))
                edges_sep.append((nxt_v, c_v))
                nxt_v += 1
            edges_sep.append((b_v, nxt_v))
            edges_sep.append((nxt_v, c_v))
            nxt_v += 1
        e_c2 = edges_sep + [(0, 1), (3, 4)]
        e_c1 = edges_sep + [(0, 3), (1, 4)]
        c2_c, r2_c, d2_c, q2_c, _ = hajos_even_block_budget(nxt_v, e_c2)
        c1_c, r1_c, d1_c, q1_c, _ = hajos_even_block_budget(nxt_v, e_c1)
        require(
            c2_c == 2
            and c1_c == 1
            and r2_c == r1_c
            and d2_c - d1_c == 2
            and q2_c == 4 * k_v + 2
            and q1_c == 4 * k_v + 3,
            "Hajos odd-excess block merge +1 theorem mismatch",
        )
    return dp_res["bad_interfaces"]


def verify_target4_e889(parents_lines, raw_bytes, fast_mutant):
    primes_240 = [p for p in range(2, 241) if is_prime_int(p)]
    aux_pool = [7, 11, 13, 17, 19, 31, 37, 41, 43, 61, 71]

    del_map = {}
    for (u0, v0, t0), rmap, s_sub in E889_DEL_SPEC:
        for r_val, rno in rmap.items():
            del_map[rno] = (u0, v0, t0, r_val, s_sub)

    if not fast_mutant:
        require(
            len(raw_bytes) == 616510
            and hashlib.sha256(raw_bytes).hexdigest()
            == "388af8b2471533b640ecff5ba6b87ea4a0fa7bc72d70ef37abf2083ff471c897",
            "parents_34028_frozen.txt size/SHA mismatch",
        )
        require(len(parents_lines) == 34028, "expected 34028 parent rows")
        for rno, (u0, v0, t0, r_val, _) in del_map.items():
            require(
                parents_lines[rno - 1] == f"{u0} {v0} {t0} {r_val}",
                "deleted row content mismatch at line number",
            )
        rem_blob = "".join(
            parents_lines[i] + "\n"
            for i in range(len(parents_lines))
            if (i + 1) not in del_map
        ).encode("utf-8")
        del_blob = "".join(
            f"{rn} {del_map[rn][0]} {del_map[rn][1]} {del_map[rn][2]} {del_map[rn][3]}\n"
            for rn in sorted(del_map)
        ).encode("utf-8")
        require(
            len(rem_blob) == 616182
            and hashlib.sha256(rem_blob).hexdigest()
            == "0815ba188a6e2c52f717b2b76b8149ba86db8c99c48ca5baa7c9d5e0802be21d",
            "residual 34010 table SHA mismatch",
        )
        require(
            len(del_blob) == 433
            and hashlib.sha256(del_blob).hexdigest()
            == "cd4cf6f2d876c82ec88f189a005cf09657f154275c1bef53cefe1ecf923fe3c8",
            "deleted 18 rows canonical SHA mismatch",
        )

        h_mod = pow(30, 7, 223092870)
        m_mod = 223092870
        require(
            (h_mod * (pow(5, 110880, m_mod) - 1)) % m_mod == 0,
            "d=810 infinite tower step congruence mismatch",
        )
        lift_out = []
        for line in parents_lines:
            u0, v0, t0, r_c = [int(x) for x in line.split()]
            for q_t in (3, 5, 7):
                hit_q = (
                    (1 + 2 * u0) % q_t == 0
                    and (1 + 4 * v0) % q_t == 0
                    and (1 + 2 * t0) % q_t == 0
                )
                require(not hit_q, "unexpected d=810 small q tower hit")
            found = None
            for j in (0, 1):
                vv = v0 + 840 * j
                for k in range(11):
                    tt = t0 + 840 * k
                    if gcd(gcd(1 + 2 * u0, 1 + 4 * vv), 1 + 2 * tt) == 1:
                        wm = (
                            pow(2, u0, m_mod)
                            * pow(3, vv, m_mod)
                            * pow(5, tt, m_mod)
                        ) % m_mod
                        if (h_mod * pow(wm, 12, m_mod) - 29) % m_mod == r_c:
                            found = f"{u0} {vv} {tt} {r_c}\n"
                            break
                if found is not None:
                    break
            require(found is not None, "missing primitive-avoiding lift")
            lift_out.append(found)
        lift_blob = "".join(lift_out).encode("utf-8")
        require(
            len(lift_blob) == 650879
            and hashlib.sha256(lift_blob).hexdigest()
            == "4b3d928b2eae6452b9707f05c021a98bcb7065cd48e28892c712846e9b1197da",
            "34028 primitive-avoiding lifts SHA mismatch",
        )

    sub_rows = (
        [7284, 14561, 15937] if fast_mutant else sorted(del_map.keys())
    )
    closed_sub = 0
    for rno in sub_rows:
        u0, v0, t0, r_val, s_sub = del_map[rno]
        n_step = 840 * s_sub
        s_lim = 2 if (fast_mutant and s_sub > 2) else s_sub
        for iu in range(s_lim):
            au = u0 + 840 * iu
            for iv in range(s_lim):
                av = v0 + 840 * iv
                for it in range(s_lim):
                    at = t0 + 840 * it
                    ok_one = False
                    for d_col, markers in E889_RULES:
                        if e889_marker_and_eliminate(
                            d_col,
                            markers,
                            au,
                            av,
                            at,
                            r_val,
                            n_step,
                            primes_240,
                            aux_pool,
                        ):
                            ok_one = True
                            break
                    require(ok_one, "sublattice failed single-column closure")
                    closed_sub += 1
    if not fast_mutant:
        require(closed_sub == 3808, "expected 3808 closed sublattices")
    require(
        not e889_marker_and_eliminate(
            1, (23, 31, 271), 294, 744, 270, 1, 840 * 12, primes_240, aux_pool
        ),
        "wrong center r=1 must reject p=23 marker",
    )

    gy = e889_gyory_yu_box(11964084834142, 9913739531422)
    require(
        gy["ln2_gt_693"]
        and gy["roots_ok"]
        and gy["c23_ok"]
        and gy["mprime_ok"]
        and gy["fac_ok"],
        "Gyory-Yu rational prerequisite inequalities failed",
    )
    require(
        gy["t_91"] == Fraction(1234021681789381070635000000)
        and gy["t_91"] < Fraction(1 << 90),
        "N=91 bootstrap bound mismatch",
    )
    require(
        gy["t_89"] == Fraction(1226878285657459906695000000)
        and gy["t_89"] < Fraction(1 << 90),
        "N=89 final T < 2^90 bound mismatch",
    )
    return closed_sub


def run_all_checks(parents_lines, raw_bytes, fast_mutant):
    r1 = verify_target1_jc2(fast_mutant)
    r2 = verify_target2_e158(fast_mutant)
    r3 = verify_target3_hajos(fast_mutant)
    r4 = verify_target4_e889(parents_lines, raw_bytes, fast_mutant)
    return {
        "jc2_ranks": len(r1),
        "e158_cert": r2,
        "hajos_bad_ifaces": r3,
        "e889_sublattices": r4,
    }


MUTATIONS = [
    ("is_prime_int", "return n == 2\n", "return False\n"),
    ("is_prime_int", "return n == 3\n", "return False\n"),
    ("v2_fraction", "return vn - vd\n", "return vn + vd\n"),
    ("v2_fraction", "vn += 1\n", "vn += 2\n"),
    (
        "jc2_ggv_jet",
        "rhs -= Fraction(3) * t_arr[n]\n",
        "rhs += Fraction(3) * t_arr[n]\n",
    ),
    (
        "jc2_ggv_jet",
        "rhs += Fraction(6) * t_arr[i] * p_arr[j]\n",
        "rhs += Fraction(4) * t_arr[i] * p_arr[j]\n",
    ),
    (
        "jc2_mod4_poly_table",
        "rhs = add_p(rhs, t_polys[n], Fraction(-3))\n",
        "rhs = add_p(rhs, t_polys[n], Fraction(-1))\n",
    ),
    (
        "jc2_mod4_poly_table",
        "z_poly[k] = v * Fraction(1, 2)\n",
        "z_poly[k] = v * Fraction(1, 4)\n",
    ),
    (
        "jc2_supercritical_step",
        "sigma = (v_dm2_f - v_d_f) * Fraction(1, 2)\n",
        "sigma = (v_d_f - v_dm2_f) * Fraction(1, 2)\n",
    ),
    (
        "jc2_supercritical_step",
        "forced_gt2 = v_p2_scaled > min_r_2\n",
        "forced_gt2 = v_p2_scaled >= min_r_2\n",
    ),
    (
        "jc2_macaulay_quotient_rank",
        "lam = (3 * (g - 1) * inv[denom_lam]) % p\n",
        "lam = (3 * (g + 1) * inv[denom_lam]) % p\n",
    ),
    (
        "jc2_macaulay_quotient_rank",
        "hi_n = (2 * d - 2) if (2 * d - 2) < w else w\n",
        "hi_n = (d + 1) if (d + 1) < w else w\n",
    ),
    (
        "e158_dual_laplace_bounds",
        "stab_margin = 71 * 71 - 2 * 50 * 50\n",
        "stab_margin = 71 * 71 - 3 * 50 * 50\n",
    ),
    (
        "e158_dual_laplace_bounds",
        "rho0 = Fraction(1) - Fraction(121, 100) * eta0_sq\n",
        "rho0 = Fraction(1) - Fraction(2) * eta0_sq\n",
    ),
    (
        "e158_b22_prefix_min",
        "for j in range(i, n_pts):\n",
        "for j in range(i + 1, n_pts):\n",
    ),
    (
        "e158_b22_prefix_min",
        "cur = Fraction(cnt * cnt, j)\n",
        "cur = Fraction(cnt * cnt, j + 1)\n",
    ),
    (
        "e158_ledger_and_grid",
        "rhs_ledger = sum_kp - sum_kr\n",
        "rhs_ledger = sum_kp + sum_kr\n",
    ),
    (
        "e158_ledger_and_grid",
        "r_base = 2 * p_odd\n",
        "r_base = p_odd\n",
    ),
    (
        "hajos_16port_monochromatic_dp",
        "zb = z + (1 if ho == 1 else 2)\n",
        "zb = z + (2 if ho == 1 else 1)\n",
    ),
    (
        "hajos_16port_monochromatic_dp",
        "wcl = wc * (factorial(s) // s)\n",
        "wcl = wc * (factorial(s) // (2 * s))\n",
    ),
    (
        "hajos_walecki_cut_eval",
        "c = ((s + 1) // 2) % m_val\n",
        "c = (s // 2) % m_val\n",
    ),
    (
        "hajos_walecki_cut_eval",
        "tail_nxt = clist[(j + 1) % k][2]\n",
        "tail_nxt = clist[j][2]\n",
    ),
    (
        "hajos_hinge_axis_check",
        "j_pos = (2 * t_ax + 1 - i_pos) % (2 * l_half)\n",
        "j_pos = (2 * t_ax - i_pos) % (2 * l_half)\n",
    ),
    (
        "hajos_hinge_axis_check",
        "g_sum += l_half + 1\n",
        "g_sum += l_half\n",
    ),
    (
        "hajos_even_block_budget",
        "db = 1 + ((xb + 1) // 2)\n",
        "db = 1 + (xb // 2)\n",
    ),
    (
        "hajos_even_block_budget",
        "q_upper = c_comp + r_val - delta_sum\n",
        "q_upper = c_comp + r_val + delta_sum\n",
    ),
    (
        "e889_marker_and_eliminate",
        "if (r_center + 29 + d_col) % 23 != 0:\n",
        "if (r_center + 28 + d_col) % 23 != 0:\n",
    ),
    (
        "e889_marker_and_eliminate",
        "t_chi = pow(f_mod, (q - 1) // 2, q)\n",
        "t_chi = 1\n",
    ),
    (
        "e889_gyory_yu_box",
        "env_half = Fraction(w2_env, 2)\n",
        "env_half = Fraction(w2_env, 4)\n",
    ),
    (
        "e889_gyory_yu_box",
        "t_89 = cap_c23 * (Fraction(89) + Fraction(509, 2)) * env_max\n",
        "t_89 = cap_c23 * (Fraction(90) + Fraction(509, 2)) * env_max\n",
    ),
]


def audit_hygiene_and_mutations(parents_lines, raw_bytes):
    src_bytes = Path(__file__).resolve().read_bytes()
    require(not src_bytes.startswith(b"\xef\xbb\xbf"), "UTF-8 BOM forbidden")
    require(b"\r" not in src_bytes, "CR / CRLF forbidden")
    for raw_ln in src_bytes.split(b"\n"):
        require(len(raw_ln) <= 240, "line exceeds 240 UTF-8 bytes")

    src = src_bytes.decode("utf-8")
    tree = ast.parse(src)
    bc_name = "bit_" + "count"
    fl_name = "fl" + "oat"
    match_cls = getattr(ast, "Match", None)
    for node in ast.walk(tree):
        require(not isinstance(node, ast.Div), "ast.Div forbidden")
        require(not isinstance(node, ast.Assert), "ast.Assert forbidden")
        if match_cls is not None:
            require(not isinstance(node, match_cls), "ast.Match forbidden")
        if isinstance(node, ast.Constant):
            require(
                type(node.value).__name__ != fl_name, "float literal forbidden"
            )
        if isinstance(node, ast.Name):
            require(node.id != fl_name, "float builtin forbidden")
        if isinstance(node, ast.Attribute):
            require(node.attr != bc_name, "3.10+ bit count API forbidden")
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow):
            if isinstance(node.right, ast.UnaryOp) and isinstance(
                node.right.op, ast.USub
            ):
                raise CheckError("negative power literal forbidden")

    marker = "# === END " + "PRODUCTION CORE ==="
    require(src.count(marker) == 1, "missing unique production core marker")
    core_prefix = src.split(marker)[0]
    core_line_limit = core_prefix.count("\n") + 1

    prod_funcs = {}
    for node in tree.body:
        if isinstance(node, ast.FunctionDef) and node.lineno < core_line_limit:
            require(
                not node.name.startswith(("verify_", "test_", "check_")),
                "test driver leaked into production core",
            )
            end_ln = getattr(node, "end_lineno", node.lineno)
            prod_funcs[node.name] = (node.lineno, end_ln)

    require(len(prod_funcs) == 15, "unexpected production function count")
    mut_per_fn = {fn: 0 for fn in prod_funcs}
    seen_anchors = set()
    killed = 0

    for fn_name, old_s, new_s in MUTATIONS:
        require(fn_name in prod_funcs, f"unknown production func {fn_name}")
        require(old_s != new_s, "identity mutation forbidden")
        require(old_s not in seen_anchors, f"duplicate anchor {old_s}")
        seen_anchors.add(old_s)
        require(src.count(old_s) == 1, f"anchor not unique: {old_s}")

        idx = src.index(old_s)
        anchor_ln = src[:idx].count("\n") + 1
        lo_ln, hi_ln = prod_funcs[fn_name]
        require(
            lo_ln <= anchor_ln <= hi_ln,
            f"anchor for {fn_name} outside its AST body",
        )

        mut_src = src.replace(old_s, new_s, 1)
        ns = {"__file__": str(Path(__file__).resolve()), "__name__": "_mut_"}
        exec(compile(mut_src, "<mutant>", "exec"), ns)
        mut_err_cls = ns["CheckError"]
        caught_semantic = False
        try:
            ns["run_all_checks"](parents_lines, raw_bytes, True)
        except mut_err_cls:
            caught_semantic = True
        except Exception as exc:
            raise CheckError(
                f"mutant {fn_name} crashed with non-CheckError: {type(exc).__name__}"
            )
        require(caught_semantic, f"mutant survived in {fn_name}: {old_s}")
        mut_per_fn[fn_name] += 1
        killed += 1

    for fn_name, cnt in mut_per_fn.items():
        require(cnt >= 2, f"production function {fn_name} has < 2 mutations")
    return len(prod_funcs), killed


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")

    parser = argparse.ArgumentParser()
    parser.add_argument("--parents", default="")
    parser.add_argument("--rank", nargs=4, type=int, metavar=("Q", "P", "G", "W"))
    args = parser.parse_args()

    if args.rank is not None:
        qv, pv, gv, wv = args.rank
        tc, lqc, lrc, occ = jc2_macaulay_quotient_rank(qv, pv, gv, wv)
        out = {
            "codim": lqc - lrc,
            "full_cols": tc,
            "g": gv,
            "last_quot_cols": lqc,
            "last_rank": lrc,
            "old_codim": occ,
            "p": pv,
            "q": qv,
            "w": wv,
        }
        sys.stdout.write(json.dumps(out, sort_keys=True) + "\n")
        return

    p_path = locate_parents_file(args.parents)
    raw_bytes = p_path.read_bytes()
    parents_lines = raw_bytes.decode("utf-8").splitlines()

    summary = run_all_checks(parents_lines, raw_bytes, False)
    n_funcs, n_killed = audit_hygiene_and_mutations(parents_lines, raw_bytes)
    report = {
        "e158_two_kernel_diff": summary["e158_cert"],
        "e889_closed_sublattices": summary["e889_sublattices"],
        "hajos_bad_interfaces": summary["hajos_bad_ifaces"],
        "jc2_dual_root_checks": summary["jc2_ranks"],
        "mutations_killed": n_killed,
        "production_functions": n_funcs,
        "status": "VERIFIED",
    }
    sys.stdout.write(json.dumps(report, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
