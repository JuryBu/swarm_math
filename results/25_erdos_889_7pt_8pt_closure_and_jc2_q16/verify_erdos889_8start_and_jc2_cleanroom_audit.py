# -*- coding: utf-8 -*-
import ast
import hashlib
import itertools
import math
import sys
from pathlib import Path


def sieve_primes(limit):
    flags = bytearray([1]) * (limit + 1)
    if limit >= 0:
        flags[0] = 0
    if limit >= 1:
        flags[1] = 0
    r = math.isqrt(limit)
    for i in range(2, r + 1):
        if flags[i]:
            step = i
            start = i * i
            cnt = (limit - start) // step + 1
            flags[start:limit + 1:step] = bytearray(cnt)
    return tuple(i for i, v in enumerate(flags) if v)


PRIMES_23 = sieve_primes(23)
MOD_23 = math.prod(PRIMES_23)
PRIMES_27K = sieve_primes(27000)
SUNIT_C23 = 6313843404
PERIOD_BASE = 7920
MOD_RANK = 1000003


def fail_if(cond, msg):
    if cond:
        raise ValueError(msg)


def q_make(n, d=1):
    if d == 0:
        raise ZeroDivisionError("zero denominator")
    if d < 0:
        n, d = -n, -d
    g = math.gcd(abs(n), d)
    return (n // g, d // g)


def q_add(a, b):
    return q_make(a[0] * b[1] + b[0] * a[1], a[1] * b[1])


def q_sub(a, b):
    return q_make(a[0] * b[1] - b[0] * a[1], a[1] * b[1])


def q_mul(a, b):
    return q_make(a[0] * b[0], a[1] * b[1])


def q_div(a, b):
    return q_make(a[0] * b[1], a[1] * b[0])


def v2_int(n):
    if n == 0:
        return 10 ** 9
    x = abs(n)
    c = 0
    while (x & 1) == 0:
        x >>= 1
        c += 1
    return c


def v2_rat(q):
    if q[0] == 0:
        return 10 ** 9
    return v2_int(q[0]) - v2_int(q[1])


def poly_add(p, q):
    m = max(len(p), len(q))
    out = [0] * m
    for i, c in enumerate(p):
        out[i] += c
    for i, c in enumerate(q):
        out[i] += c
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return tuple(out)


def poly_sub(p, q):
    m = max(len(p), len(q))
    out = [0] * m
    for i, c in enumerate(p):
        out[i] += c
    for i, c in enumerate(q):
        out[i] -= c
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return tuple(out)


def poly_mul(p, q):
    out = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if a:
            for j, b in enumerate(q):
                out[i + j] += a * b
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return tuple(out)


def is_psmooth(val, palette):
    if val == 0:
        return False
    x = abs(val)
    for p in palette:
        while x % p == 0:
            x //= p
    return x == 1


def odd_core(val):
    x = abs(val)
    while x > 0 and (x & 1) == 0:
        x >>= 1
    return x


# ==================== TARGET A: ERDOS #889 ====================

def a_entry_classes(w, r, h, palette):
    mod = math.prod(palette)
    survivors = []
    max_abs_d = 0
    for n in range(mod):
        center_off = (-n) % h
        eliminated = False
        for j in range(w + palette[-1] - 1):
            k = j - w + 1 if j >= w - 1 else 0
            votes = 0
            for p in palette:
                if p > k and (n + j) % p == 0:
                    votes += 1
            d = j - center_off
            if votes >= r:
                eliminated = True
                break
            if votes == r - 1 and is_psmooth(d, palette):
                if abs(d) > max_abs_d:
                    max_abs_d = abs(d)
                eliminated = True
                break
        if not eliminated:
            survivors.append(n)
    return tuple(survivors), max_abs_d


def a_enum_smooth_centers(lo, hi, offset, bases, mod_filter, allowed_set):
    out = []

    def dfs(idx, cur):
        if idx == len(bases):
            cand = cur - offset
            if lo <= cand <= hi and (cand % mod_filter) in allowed_set:
                out.append(cand)
            return
        p = bases[idx]
        nxt = cur * p
        lim = hi + offset
        while nxt <= lim:
            dfs(idx + 1, nxt)
            nxt *= p

    dfs(0, 1)
    out.sort()
    return tuple(out)


def a_fast_k0_witness(n, w, r):
    for j in range(w):
        x = n + j
        cnt = 0
        for p in PRIMES_27K:
            if p > 3000:
                break
            if x % p == 0:
                cnt += 1
                while x % p == 0:
                    x //= p
                if cnt == r - 1 and x > 1:
                    return (j, p)
    return None


def a_count_primes_gt_k(num, k):
    cnt = 0
    x = num
    for p in PRIMES_27K:
        if p * p > x:
            break
        if x % p == 0:
            if p > k:
                cnt += 1
            while x % p == 0:
                x //= p
    if x > 1 and x > k:
        cnt += 1
    return cnt


def a_is_window_all_low(n, w, r):
    for b in range(n, n + w):
        k = 0
        while k == 0 or (k ** r) < b:
            if a_count_primes_gt_k(b + k, k) >= r:
                return False
            k += 1
    return True


def a_audit_finite_patch(lo, hi, w, r, h, bases):
    centers = a_enum_smooth_centers(lo, hi + h - 1, 0, bases, 1, {0})
    checked = 0
    k1_needed = []
    failures = []
    for m in centers:
        start_n = m - h + 1 if m - h + 1 > lo else lo
        end_n = m if m < hi else hi
        for n in range(start_n, end_n + 1):
            checked += 1
            if a_fast_k0_witness(n, w, r) is None:
                k1_needed.append(n)
                if a_is_window_all_low(n, w, r):
                    failures.append(n)
    return checked, tuple(k1_needed), tuple(failures)


def a_old_phase_sieve():
    good_z = set()
    for s in (6, 6936):
        for z in range(s, MOD_23, 30030):
            ok = True
            for d in range(-5, 25):
                k = d - 2 if d > 2 else 0
                votes = sum(1 for p in PRIMES_23 if p > k and (z + d) % p == 0)
                if votes >= 3 or (votes == 2 and is_psmooth(d, PRIMES_23)):
                    ok = False
                    break
            if ok:
                good_z.add(z)
    lim = PERIOD_BASE // 6
    p2 = [pow(2, 1 + 6 * u, MOD_23) for u in range(lim)]
    p3 = [pow(3, 1 + 6 * v, MOD_23) for v in range(lim)]
    dropped = [0, 0, 0]
    kept = []
    for u in range(lim):
        for v in range((3 * u) % 10, lim, 10):
            if (p2[u] * p3[v]) % MOD_23 not in good_z:
                dropped[0] += 1
            elif odd_core(math.gcd(math.gcd(6 * u, 6 * v), PERIOD_BASE)) != 3:
                dropped[1] += 1
            elif any((pow(2, 2 * u, p) * pow(3, 2 * v, p) + 1) % p == 0
                     for p in (5, 13, 17)):
                dropped[2] += 1
            else:
                kept.append((u, v))
    return tuple(dropped), tuple(kept)


def a_compat_primes(period, cap=27000):
    return tuple(
        p for p in PRIMES_27K
        if 3 < p <= cap and pow(2, period, p) == 1 and pow(3, period, p) == 1
    )


def a_quad_char_refute(residues, q_primes, support_primes):
    valid_mask = 0
    target_vec = 0
    for idx, (r, q) in enumerate(zip(residues, q_primes)):
        rem = r % q
        if rem != 0:
            valid_mask |= (1 << idx)
            if pow(rem, (q - 1) // 2, q) == q - 1:
                target_vec |= (1 << idx)
    basis = {}
    for s in support_primes:
        vec = 0
        for idx, q in enumerate(q_primes):
            if (valid_mask >> idx) & 1:
                rem_s = s % q
                if rem_s != 0 and pow(rem_s, (q - 1) // 2, q) == q - 1:
                    vec |= (1 << idx)
        while vec:
            top = vec.bit_length() - 1
            if top not in basis:
                basis[top] = vec
                break
            vec ^= basis[top]
    cur = target_vec
    while cur:
        top = cur.bit_length() - 1
        if top not in basis:
            return True
        cur ^= basis[top]
    return False


_CHAR_CACHE = {}


def a_quad_char_fast(residues, q_primes, support_primes):
    key = q_primes
    table = _CHAR_CACHE.get(key)
    if table is None:
        table = {}
        _CHAR_CACHE[key] = table
    valid_mask = 0
    target_vec = 0
    for idx, (r, q) in enumerate(zip(residues, q_primes)):
        if r != 0:
            valid_mask |= (1 << idx)
            if pow(r, (q - 1) // 2, q) == q - 1:
                target_vec |= (1 << idx)
    basis = {}
    for s in support_primes:
        svec = table.get(s)
        if svec is None:
            v = 0
            for idx, q in enumerate(q_primes):
                rem_s = s % q
                if rem_s != 0 and pow(rem_s, (q - 1) // 2, q) == q - 1:
                    v |= (1 << idx)
            table[s] = v
            svec = v
        vec = svec & valid_mask
        while vec:
            top = vec.bit_length() - 1
            if top not in basis:
                basis[top] = vec
                break
            vec ^= basis[top]
    cur = target_vec
    while cur:
        top = cur.bit_length() - 1
        if top not in basis:
            return True
        cur ^= basis[top]
    return False


def a_ordinary_test(u, v, period, q_cap):
    ps = a_compat_primes(period, 27000)
    qs = tuple(p for p in ps if p <= q_cap)
    all_ps = (2, 3) + ps
    m_mod = {p: (pow(2, 1 + 6 * u, p) * pow(3, 1 + 6 * v, p)) % p for p in all_ps}
    col_votes = {}
    for p, r in m_mod.items():
        first_d = (5 - r) % p - 5
        hi_d = p + 2 if p + 2 < 202 else 202
        for d in range(first_d, hi_d, p):
            col_votes.setdefault(d, []).append(p)
    for z in col_votes.values():
        if len(z) >= 3:
            return 1
    for d, z in col_votes.items():
        if d != 0 and len(z) == 2 and d <= 200:
            k = d - 2 if d > 2 else 0
            supp = list(z)
            for p in PRIMES_27K:
                if p > k:
                    break
                if p not in m_mod or (m_mod[p] + d) % p == 0:
                    supp.append(p)
            rs = [(m_mod[q] + d) % q for q in qs]
            if a_quad_char_fast(rs, qs, supp):
                return 2
    return 0


def a_cyclo_test(u, v, period):
    ps = a_compat_primes(period // 3, 27000)
    qs = a_compat_primes(period, 1500)
    x2 = {p: (pow(2, 2 * u, p) * pow(3, 2 * v, p)) % p for p in ps}
    f1 = {p: (s + 1) % p for p, s in x2.items()}
    f2 = {p: (s * s - s + 1) % p for p, s in x2.items()}
    for fm in (f1, f2):
        divisors = [p for p in ps if fm[p] == 0]
        if len(divisors) >= 2:
            return 3
        if len(divisors) == 1:
            rs = [fm.get(q, 0) for q in qs]
            if a_quad_char_fast(rs, qs, divisors + [2]):
                return 4
    return 0


def a_aur_factors(w):
    return (
        (w - 1) * (w - 1) + 1,
        (w + 1) * (w + 1) + 1,
        w ** 4 - 2 * (w ** 3) + 2 * w * w - 4 * w + 4,
        w ** 4 + 2 * (w ** 3) + 2 * w * w + 4 * w + 4,
    )


_ORBIT_ROOT_CACHE = {}


def a_orbit_root_sets(p, e_step):
    key = (p, e_step)
    ans = _ORBIT_ROOT_CACHE.get(key)
    if ans is not None:
        return ans
    g2 = pow(2, e_step, p)
    g3 = pow(3, e_step, p)
    grp = {1}
    stack = [1]
    while stack:
        cur = stack.pop()
        for g in (g2, g3):
            nxt = (cur * g) % p
            if nxt not in grp:
                grp.add(nxt)
                stack.append(nxt)
    out = []
    for idx in range(4):
        roots = [w for w in range(p) if a_aur_factors(w)[idx] % p == 0]
        out.append({(r * h) % p for r in roots for h in grp})
    ans = tuple(out)
    _ORBIT_ROOT_CACHE[key] = ans
    return ans


def a_aur_four_test(u, v, period):
    if (u & 1) or (v & 1) or (period % 12 != 0):
        return 0
    e_step = period // 12
    small_ps = tuple(p for p in PRIMES_27K if 5 <= p <= 382)
    qs = a_compat_primes(e_step, 27000)
    w_map = {
        p: (pow(2, u // 2, p) * pow(3, v // 2, p)) % p
        for p in small_ps + qs
    }
    good_factors = 0
    for idx in range(4):
        supp = [2, 3]
        for p in small_ps:
            if w_map[p] in a_orbit_root_sets(p, e_step)[idx]:
                supp.append(p)
        rs = [a_aur_factors(w_map[q])[idx] % q for q in qs]
        has_big = any(r == 0 and q > 382 for q, r in zip(qs, rs))
        if has_big or a_quad_char_fast(rs, qs, supp):
            good_factors += 1
    return 5 if good_factors >= 3 else 0


def a_forty_classify(n_rep, palette):
    qs = tuple(p for p in palette if p > 5)
    if a_quad_char_fast([(n_rep + 29) % q for q in qs], qs, (2, 3, 5)):
        return 1
    cols = {}
    for p in palette:
        for j in range((-n_rep) % p, p + 39, p):
            cols.setdefault(j, []).append(p)
    for j, z in cols.items():
        if len(z) >= 4:
            return 2
        if j != 29 and len(z) == 3:
            k = j - 39 if j > 39 else 0
            supp = list(z) + [p for p in palette if p <= k and (n_rep + j) % p == 0]
            if a_quad_char_fast([(n_rep + j) % q for q in qs], qs, supp):
                return 3
    return 0


def a_non_n_ratio(palette):
    survive = 1
    tot = 1
    for idx, p in enumerate(palette):
        survive *= (p - idx)
        tot *= p
    return survive, tot


# ==================== TARGET B: JC2 2-ADIC ====================

def b_solve_base_series(b_coeffs, max_deg):
    b = [q_make(0)] * (max_deg + 1)
    for i, val in enumerate(b_coeffs):
        if i <= max_deg:
            b[i] = val
    p = [q_make(0)] * (max_deg + 1)
    p[0] = q_make(-1)
    for k in range(1, max_deg + 1):
        rhs = q_make(0)
        if k == 1:
            rhs = q_add(rhs, q_make(3))
        if k <= max_deg:
            rhs = q_add(rhs, q_mul(q_make(3), b[k]))
        t2 = q_make(0)
        for i in range(1, k):
            t2 = q_add(t2, q_mul(b[i], b[k - i]))
        rhs = q_sub(rhs, q_mul(q_make(3), t2))
        tp = q_make(0)
        for i in range(1, k + 1):
            if k - i >= 0:
                tp = q_add(tp, q_mul(b[i], p[k - i]))
        rhs = q_add(rhs, q_mul(q_make(6), tp))
        pp = q_make(0)
        for i in range(1, k):
            pp = q_add(pp, q_mul(p[i], p[k - i]))
        rhs = q_sub(rhs, q_mul(q_make(1 - k), pp))
        p[k] = q_div(rhs, q_make(2 * k - 1))
    return tuple(p)


def b_eval_residual_E(p_coeffs, t_coeffs, max_deg):
    out = []
    for k in range(max_deg + 1):
        val = p_coeffs[k] if k < len(p_coeffs) else q_make(0)
        if k == 1:
            val = q_sub(val, q_make(3))
        tk = t_coeffs[k] if k < len(t_coeffs) else q_make(0)
        val = q_sub(val, q_mul(q_make(3), tk))
        pp = q_make(0)
        for i in range(k + 1):
            if i < len(p_coeffs) and (k - i) < len(p_coeffs):
                pp = q_add(pp, q_mul(p_coeffs[i], p_coeffs[k - i]))
        val = q_add(val, q_mul(q_make(1 - k), pp))
        tp = q_make(0)
        for i in range(k + 1):
            if i < len(t_coeffs) and (k - i) < len(p_coeffs):
                tp = q_add(tp, q_mul(t_coeffs[i], p_coeffs[k - i]))
        val = q_sub(val, q_mul(q_make(6), tp))
        tt = q_make(0)
        for i in range(k + 1):
            if i < len(t_coeffs) and (k - i) < len(t_coeffs):
                tt = q_add(tt, q_mul(t_coeffs[i], t_coeffs[k - i]))
        val = q_add(val, q_mul(q_make(3), tt))
        out.append(val)
    return tuple(out)


def b_linear_response_col(c_series, deg_j, max_deg, b_coeffs=()):
    a = [q_make(0)] * (max_deg + 1)
    for k in range(deg_j, max_deg + 1):
        num = q_make(0)
        if k == deg_j:
            num = q_add(num, q_make(3))
        if k - deg_j < len(c_series):
            num = q_add(num, q_mul(q_make(6), c_series[k - deg_j]))
        if k - deg_j < len(b_coeffs):
            num = q_sub(num, q_mul(q_make(6), b_coeffs[k - deg_j]))
        conv = q_make(0)
        for m in range(deg_j, k):
            conv = q_add(conv, q_mul(c_series[k - m], a[m]))
        num = q_sub(num, q_mul(q_make(2 * (1 - k)), conv))
        bconv = q_make(0)
        for m in range(deg_j, k):
            if k - m < len(b_coeffs):
                bconv = q_add(bconv, q_mul(b_coeffs[k - m], a[m]))
        num = q_add(num, q_mul(q_make(6), bconv))
        a[k] = q_div(num, q_make(2 * k - 1))
    return tuple(a)


def b_quad_response_pair(c_series, i_deg, j_deg, max_deg):
    ai = b_linear_response_col(c_series, i_deg, max_deg)
    aj = ai if i_deg == j_deg else b_linear_response_col(c_series, j_deg, max_deg)
    h = [q_make(0)] * (max_deg + 1)
    mult = 1 if i_deg == j_deg else 2
    for k in range(i_deg + j_deg, max_deg + 1):
        # rhs = -(1-k)*(sum A*A + 2 sum_{m<k} C_{k-m} H_m) + 6*(Y*A) - 3*(Y*Y)
        aa = q_make(0)
        for m in range(i_deg, k - j_deg + 1):
            if i_deg == j_deg:
                aa = q_add(aa, q_mul(ai[m], ai[k - m]))
            else:
                aa = q_add(aa, q_mul(q_make(2), q_mul(ai[m], aj[k - m])))
        num = q_sub(q_make(0), q_mul(q_make(1 - k), aa))
        if i_deg == j_deg:
            if k >= i_deg:
                num = q_add(num, q_mul(q_make(6), ai[k - i_deg]))
            if k == 2 * i_deg:
                num = q_sub(num, q_make(3))
        else:
            if k >= i_deg:
                num = q_add(num, q_mul(q_make(6), aj[k - i_deg]))
            if k >= j_deg:
                num = q_add(num, q_mul(q_make(6), ai[k - j_deg]))
            if k == i_deg + j_deg:
                num = q_sub(num, q_make(6))
        ch = q_make(0)
        for m in range(i_deg + j_deg, k):
            ch = q_add(ch, q_mul(c_series[k - m], h[m]))
        num = q_sub(num, q_mul(q_make(2 * (1 - k)), ch))
        h[k] = q_div(num, q_make(2 * k - 1))
    return tuple(h), mult


def b_pole_upper_bound(q, d):
    taus = {i: v2_int(i + 1) for i in range(q, d + 1)}
    big_l = 1 + max(taus.values())
    f_map = {d: 0}
    g_map = {d: big_l}
    for i in range(d - 1, q, -1):
        g_map[i] = g_map[i + 1] + 1 + taus[i]
    for i in range(d, q, -1):
        f_map[i - 1] = f_map[i] + g_map[i]
    min_eq_slack = 10 ** 9
    min_lt_slack = 10 ** 9
    for i in range(q, d + 1):
        for j in range(q, d + 1):
            for h in range(j, d + 1):
                if j + h <= 2 * i and not (j == i and h == i):
                    slack = (1 + f_map[j] + f_map[h] - 2 * f_map[i]) - (1 + taus[i])
                    if j + h == 2 * i:
                        if slack < min_eq_slack:
                            min_eq_slack = slack
                    else:
                        if slack < min_lt_slack:
                            min_lt_slack = slack
    return 2 * f_map[q] + big_l, f_map[q], big_l, min_eq_slack, min_lt_slack


def b_rank_certificate_mod(s, sign, mod_p=MOD_RANK):
    d = 6 * s * s - 1
    l_deg = 18 if (d - 2) // 3 > 18 else (d - 2) // 3
    h_val = 1 + 2 * s if sign > 0 else 1 - 2 * s
    big_m = 3 * h_val * (h_val - 1)
    h_mod = h_val % mod_p
    n_u = d - l_deg
    u = [0] * n_u
    u[0] = pow(h_mod, mod_p - 2, mod_p)
    u_rev = [0] * n_u
    u_rev[n_u - 1] = u[0]
    for i in range(1, n_u):
        half = (i - 1) // 2
        if half > 0:
            s_half = sum(
                map(int.__mul__, u[1:half + 1], u_rev[n_u - i:n_u - i + half])
            )
            conv = 2 * s_half
        else:
            conv = 0
        if (i & 1) == 0:
            mid = u[i // 2]
            conv += mid * mid
        rhs = (1 - 2 * d + i) * (conv % mod_p) - 6 * u[i - 1]
        if i == 1:
            rhs += 6
        elif i == 2:
            rhs += 3
        den = (2 * (big_m - i)) % mod_p
        fail_if(den == 0, "singular top denominator")
        val = (rhs % mod_p) * h_mod % mod_p * pow(den, mod_p - 2, mod_p) % mod_p
        u[i] = val
        u_rev[n_u - 1 - i] = val

    def h_at(k):
        if l_deg < k <= d:
            return u[d - k]
        return 0

    def j_at(k):
        return 1 if (k == d or k == d - 1) else 0

    dim = 2 * l_deg + 2
    mat = []
    for k in range(d + l_deg, d + l_deg - dim, -1):
        fail_if(k <= 2 * l_deg, "row enters quadratic low zone")
        row = [((2 * k - 1) * h_at(k) + 3 * j_at(k)) % mod_p]
        for j in range(1, l_deg + 1):
            row.append((2 * (1 - k) * h_at(k - j) - 6 * j_at(k - j)) % mod_p)
        for j in range(1, l_deg + 1):
            row.append((-6 * h_at(k - j) + 6 * j_at(k - j)) % mod_p)
        # Compute [H^2]_k where H_m = u[d-m] for l_deg+1 <= m <= d
        lo_m = l_deg + 1 if l_deg + 1 > k - d else k - d
        hi_m = d if d < k - l_deg - 1 else k - l_deg - 1
        if lo_m <= hi_m:
            # u[d - m] * u[d - (k - m)]: let a = d - hi_m .. d - lo_m
            cnt = hi_m - lo_m + 1
            a_start = d - hi_m
            # second index is d - k + m: for m = hi_m down to lo_m, idx = d - k + hi_m down to d - k + lo_m
            # in u_rev: u_rev[n_u - 1 - idx] has increasing index!
            b_start = n_u - 1 - (d - k + hi_m)
            h2 = sum(
                map(int.__mul__, u[a_start:a_start + cnt], u_rev[b_start:b_start + cnt])
            ) % mod_p
        else:
            h2 = 0
        jh = (h_at(k - d) + h_at(k - d + 1)) % mod_p
        j2 = 1 if k == 2 * d else (2 if k == 2 * d - 1 else (1 if k == 2 * d - 2 else 0))
        rhs_col = (-((1 - k) * h2 - 6 * jh + 3 * j2)) % mod_p
        row.append(rhs_col)
        mat.append(row)

    det = 1
    for col in range(dim):
        piv = col
        while piv < dim and mat[piv][col] == 0:
            piv += 1
        if piv == dim:
            return d, l_deg, 0
        if piv != col:
            mat[col], mat[piv] = mat[piv], mat[col]
            det = (mod_p - det) % mod_p
        pv = mat[col][col]
        det = (det * pv) % mod_p
        inv = pow(pv, mod_p - 2, mod_p)
        piv_row = mat[col]
        for r_i in range(col + 1, dim):
            fac = (mat[r_i][col] * inv) % mod_p
            if fac:
                cur_row = mat[r_i]
                for c_i in range(col, dim):
                    cur_row[c_i] = (cur_row[c_i] - fac * piv_row[c_i]) % mod_p
    return d, l_deg, det


def b_galois_conjugate_polys():
    # Compute K(1+w) - K(1-w) in Z[w] using exact recurrence for u_1..u_4
    # h = 1 + w, M = 3*h*(h-1) = 3*w*(1+w), 2d - 1 = 3*w^2 - 3
    # Clear denominators step by step as rational functions (num_poly, den_poly) in Z[w]
    def r_norm(num, den):
        return (num, den)

    def r_sub(a, b):
        return (poly_sub(poly_mul(a[0], b[1]), poly_mul(b[0], a[1])), poly_mul(a[1], b[1]))

    def r_add(a, b):
        return (poly_add(poly_mul(a[0], b[1]), poly_mul(b[0], a[1])), poly_mul(a[1], b[1]))

    def r_mul(a, b):
        return (poly_mul(a[0], b[0]), poly_mul(a[1], b[1]))

    def r_div(a, b):
        return (poly_mul(a[0], b[1]), poly_mul(a[1], b[0]))

    def k_of_sign(sgn):
        # w_s = sgn * w
        ws = (0, sgn)
        h = poly_add((1,), ws)
        big_m = poly_mul(poly_mul((3,), h), ws)
        # 1 - 2d = 3 - 2*(d+1) = 3 - 3*w^2
        one_minus_2d = (3, 0, -3)
        u = {0: ((1,), h)}
        for i in range(1, 5):
            conv = ((0,), (1,))
            for j in range(1, i):
                conv = r_add(conv, r_mul(u[j], u[i - j]))
            coef = poly_add(one_minus_2d, (i,))
            rhs = r_mul((coef, (1,)), conv)
            rhs = r_sub(rhs, r_mul(((6,), (1,)), u[i - 1]))
            if i == 1:
                rhs = r_add(rhs, ((6,), (1,)))
            elif i == 2:
                rhs = r_add(rhs, ((3,), (1,)))
            den_i = poly_mul((2,), poly_sub(big_m, (i,)))
            u[i] = r_div(r_mul((h, (1,)), rhs), (den_i, (1,)))
        return r_div(r_mul(u[2], u[4]), r_mul(u[3], u[3]))

    kp = k_of_sign(1)
    km = k_of_sign(-1)
    diff = r_sub(kp, km)
    # Compare against claimed formula:
    # num_claim = -3*w * Q(w^2), den_claim = prod_{b=2,4}(3w^2-3w-b)(3w^2+3w-b) * [(3w^3-3w^2-3w+1)(3w^3+3w^2-3w-1)]^2
    q_desc = (243, -891, -486, 5373, -7503, 4605, -1350, 137)
    # In ascending powers of x = w^2:
    q_asc_w = [0] * 15
    for pwr_x, c in enumerate(reversed(q_desc)):
        q_asc_w[2 * pwr_x] = c
    num_claim = poly_mul((0, -3), tuple(q_asc_w))
    den_claim = (1,)
    for b_val in (2, 4):
        den_claim = poly_mul(den_claim, (-b_val, -3, 3))
        den_claim = poly_mul(den_claim, (-b_val, 3, 3))
    c1 = (1, -3, -3, 3)
    c2 = (-1, -3, 3, 3)
    prod_c = poly_mul(c1, c2)
    den_claim = poly_mul(den_claim, poly_mul(prod_c, prod_c))
    cross_diff = poly_sub(poly_mul(diff[0], den_claim), poly_mul(num_claim, diff[1]))
    # Compute Q(X + 4) in ascending powers of X, then reverse to descending
    q_shift = (0,)
    x_plus_4 = (4, 1)
    pw = (1,)
    for c in reversed(q_desc):
        q_shift = poly_add(q_shift, poly_mul((c,), pw))
        pw = poly_mul(pw, x_plus_4)
    q_shift_desc = tuple(reversed(q_shift))
    return cross_diff == (0,), q_shift_desc


def b_prefix10_bit(n):
    if n < 4:
        return 0
    bl = n.bit_length()
    top2 = n >> (bl - 2)
    return 1 if top2 == 2 else 0


def b_quad_clock_mod8(e_val, d_val, max_n):
    h_mod8 = [0] * (max_n + 1)
    h_mod8[2] = (3 * e_val * e_val - 1 - d_val) % 8
    a3 = 6 * e_val * 2 - 3 * 1
    inv5 = 5  # 5 * 5 = 25 = 1 mod 8
    h_mod8[3] = (inv5 * (a3 * h_mod8[2] + (18 * e_val - 12) * d_val)) % 8
    for n in range(4, max_n + 1):
        an = 6 * e_val * (n - 1) - 3 * (n - 2)
        rhs = an * h_mod8[n - 1] + 6 * d_val * h_mod8[n - 2]
        if n == 4:
            rhs -= 3 * d_val * d_val
        conv = 0
        half = (n - 1) // 2
        for i in range(2, half + 1):
            conv += 2 * (h_mod8[i] % 4) * (h_mod8[n - i] % 4)
        if (n & 1) == 0:
            mid = h_mod8[n // 2] % 4
            conv += mid * mid
        rhs += (n - 1) * conv
        inv_odd = pow(2 * n - 1, 3, 8)  # Euler phi(8)=4 -> a^3 = a^-1 mod 8 for odd a
        h_mod8[n] = (rhs * inv_odd) % 8
    return tuple(h_mod8)


def b_quad_prefix11_formula(n):
    bl = n.bit_length()
    big_l = 1 << (bl - 2)
    r = n - 3 * big_l
    z = r - (r & 1)
    term1 = 1 if z < (big_l // 2) else 0
    term2 = b_prefix10_bit(z)
    term3 = 1 if r == 1 else 0
    return (term1 + term2 + term3) & 1


def b_trinomial_top5(d, sign_branch, c_rat):
    # Requires d = 6*s^2 - 1 so h = 1 +/- 2*s is rational
    # 2(d+1) = 12*s^2 -> s = isqrt((d+1)//6)
    s = math.isqrt((d + 1) // 6)
    fail_if(6 * s * s - 1 != d, "trinomial rational test expects d=6s^2-1")
    h_int = 1 + 2 * s if sign_branch > 0 else 1 - 2 * s
    h = q_make(h_int)
    big_m = 3 * h_int * (h_int - 1)
    a_top = (q_make(1), q_make(1), c_rat, q_make(0), q_make(0), q_make(0))
    u = [q_make(0)] * 6
    u[0] = q_div(q_make(1), h)
    for i in range(1, 6):
        conv_u = q_make(0)
        for j in range(1, i):
            conv_u = q_add(conv_u, q_mul(u[j], u[i - j]))
        rhs = q_mul(q_make(1 - 2 * d + i), conv_u)
        au = q_make(0)
        for j in range(1, i + 1):
            au = q_add(au, q_mul(a_top[j], u[i - j]))
        rhs = q_sub(rhs, q_mul(q_make(6), au))
        aa = q_make(0)
        for j in range(0, i + 1):
            aa = q_add(aa, q_mul(a_top[j], a_top[i - j]))
        rhs = q_add(rhs, q_mul(q_make(3), aa))
        u[i] = q_div(q_mul(h, rhs), q_make(2 * (big_m - i)))
    a2 = q_make(3 * (h_int - 1), big_m - 2)
    b2 = q_div(
        q_mul(
            h,
            q_add(
                q_sub(
                    q_mul(q_make(3 - 2 * d), q_mul(u[1], u[1])),
                    q_mul(q_make(6), u[1]),
                ),
                q_make(3),
            ),
        ),
        q_make(2 * (big_m - 2)),
    )
    a2_minus_1 = q_sub(a2, q_make(1))
    c_star = q_sub(q_make(0), q_div(b2, a2_minus_1))
    cross = q_div(q_mul(u[3], u[5]), q_mul(u[4], u[4]))
    return tuple(u), a2_minus_1, c_star, cross, big_m


def b_halfpole_odd_shift_formula(b_int_coeffs, max_deg):
    # Formula (8): C_o / 2 mod 2 == ((t - B_o)/2 mod 2) + t * sum_{h>=1} t^{2^h}
    b_q = [q_make(c) for c in b_int_coeffs]
    c_ser = b_solve_base_series(b_q, max_deg)
    actual_bits = []
    formula_bits = []
    for m in range(1, max_deg + 1, 2):
        # c_ser[m] must be in 2 * Z_(2)
        cm = c_ser[m]
        fail_if(v2_rat(cm) < 1, "C_o not divisible by 2")
        # value of (cm / 2) mod 2:
        half_cm = q_div(cm, q_make(2))
        bit_act = (half_cm[0] * (half_cm[1] & 1)) & 1
        actual_bits.append(bit_act)
        bm = b_int_coeffs[m] if m < len(b_int_coeffs) else 0
        t_val = 1 if m == 1 else 0
        corr = ((t_val - bm) // 2) & 1
        diff = m - 1
        is_pow2 = 1 if (diff >= 2 and (diff & (diff - 1)) == 0) else 0
        formula_bits.append(corr ^ is_pow2)
    return tuple(actual_bits), tuple(formula_bits)


def b_bt_blindness_check(q, d):
    # j = least power of 2 >= q; returns (test_blind_by_8, in_interval_claim)
    j = 1
    while j < q:
        j <<= 1
    has_shift = False
    h = 1
    while (1 << h) + 1 < q:
        m = (1 << h) + 1
        if d - j < m < q:
            has_shift = True
            break
        h += 1
    blind_actual = not has_shift
    blind_claim = (3 * (j // 2) + 1 <= d < 2 * q)
    return blind_actual, blind_claim


# ==================== VERIFICATION & MUTATION HARNESS ====================

def eval_probe(ns, group):
    if group == "a_entry":
        c8, d8 = ns["a_entry_classes"](8, 3, 6, PRIMES_23[:6])
        c40, d40 = ns["a_entry_classes"](40, 4, 30, PRIMES_23[:6])
        cnt, k1, fl = ns["a_audit_finite_patch"](212, 2500, 8, 3, 6, (2, 3))
        lw = (
            ns["a_is_window_all_low"](211, 8, 3),
            ns["a_is_window_all_low"](212, 8, 3),
            ns["a_is_window_all_low"](1051, 40, 4),
            ns["a_is_window_all_low"](1052, 40, 4),
        )
        return (c8, d8, c40, d40, cnt, k1, fl, lw)
    if group == "a_old":
        dr, kp = ns["a_old_phase_sieve"]()
        return (dr, len(kp), kp[:8], kp[-8:])
    if group == "a_char":
        qs = (5, 7, 11, 13, 17)
        samps = ([2, 2, 2, 2, 2], [6, 6, 6, 6, 6], [0, 3, 5, 2, 0], [1, 2, 3, 4, 5])
        r1 = tuple(
            ns["a_quad_char_fast"](rs, qs, sp)
            for rs in samps
            for sp in ((2,), (2, 3), (2, 3, 5))
        )
        pts = ((22, 76), (52, 736), (112, 1096), (712, 736), (4, 32), (25, 193))
        r2 = tuple(ns["a_ordinary_test"](u, v, PERIOD_BASE, 27000) for u, v in pts)
        r3 = tuple(ns["a_cyclo_test"](u, v, PERIOD_BASE) for u, v in pts)
        return (r1, r2, r3)
    if group == "a_aur":
        six = ((112, 1096), (712, 736), (952, 376), (982, 1156), (1192, 16), (1192, 136))
        pts = six + ((22, 76), (52, 736), (112, 976))
        t1 = tuple(ns["a_aur_four_test"](u, v, PERIOD_BASE) for u, v in pts)
        t2 = tuple(
            ns["a_ordinary_test"](u + 1320 * i, v + 1320 * j, PERIOD_BASE * 2, 1500)
            or ns["a_cyclo_test"](u + 1320 * i, v + 1320 * j, PERIOD_BASE * 2)
            or ns["a_aur_four_test"](u + 1320 * i, v + 1320 * j, PERIOD_BASE * 2)
            for u, v in six[:3]
            for i in range(2)
            for j in range(2)
        )
        return (t1, t2)
    if group == "a_forty":
        tw = (1, 9699691, 23483461, 24272431, 38798761, 53371501)
        fc = tuple(ns["a_forty_classify"](x, PRIMES_23) for x in tw)
        ext29 = tuple(
            ns["a_forty_classify"](a + h * MOD_23, PRIMES_23 + (29,))
            for a in (1, 9699691, 24272431)
            for h in range(29)
        )
        nr = ns["a_non_n_ratio"](PRIMES_27K[:12])
        return (fc, ext29, nr)
    if group == "b_pole":
        c0 = ns["b_solve_base_series"]((), 14)
        col4 = ns["b_linear_response_col"](c0, 4, 10)
        h45, m45 = ns["b_quad_response_pair"](c0, 4, 5, 12)
        ub10 = ns["b_pole_upper_bound"](10, 19)
        ub14 = ns["b_pole_upper_bound"](14, 27)
        return (c0[:7], col4[4:9], h45[9:13], m45, ub10, ub14)
    if group == "b_rank":
        return (
            ns["b_rank_certificate_mod"](2, 1),
            ns["b_rank_certificate_mod"](2, -1),
            ns["b_rank_certificate_mod"](3, 1),
        )
    if group == "b_desc_clock":
        gd = ns["b_galois_conjugate_polys"]()
        ck = ns["b_quad_clock_mod8"](2, 1, 36)
        pf = tuple(ns["b_quad_prefix11_formula"](n) for n in range(12, 32))
        return (gd, ck[2:20], pf)
    if group == "b_tri_shift":
        tr1 = ns["b_trinomial_top5"](23, 1, q_make(1, 8))
        tr2 = ns["b_trinomial_top5"](23, 1, q_make(1, 2))
        sh = ns["b_halfpole_odd_shift_formula"]((0, 1, 1, 2, 1), 15)
        bl = tuple(
            ns["b_bt_blindness_check"](q, d)
            for q in (7, 8, 9, 12)
            for d in range(16 if q > 8 else 9, 2 * q)
        )
        return (tr1[1], tr1[2], tr1[3], tr2[3], sh, bl)
    raise ValueError("unknown probe group")


MUTATIONS = (
    # A1: finite entry & window patches (6)
    ("a_entry", "k = j - w +@@ 1 if j >= w - 1 else 0", "k = j - w + 2 if j >= w - 1 else 0"),
    ("a_entry", "if votes == r - 1 and@@ is_psmooth(d, palette):", "if votes == r - 1 and d > 0 and is_psmooth(d, palette):"),
    ("a_entry", "center_off = (-n)@@ % h", "center_off = n % h"),
    ("a_entry", "start_n = m - h +@@ 1 if m - h + 1 > lo else lo", "start_n = m - h + 2 if m - h + 2 > lo else lo"),
    ("a_entry", "if x % p == 0:\n            if p >@@ k:", "if x % p == 0:\n            if p >= k:"),
    ("a_entry", "while k == 0 or (k ** r)@@ < b:", "while k == 0:"),
    # A2: old phase, joint character, cyclotomic, Aurifeuillian & lift (10)
    ("a_old", "for v in range((3 * u)@@ % 10, lim, 10):", "for v in range(u % 10, lim, 10):"),
    ("a_old", "elif odd_core(math.gcd(math.gcd(6 * u, 6 * v), PERIOD_BASE)) !=@@ 3:", "elif odd_core(math.gcd(math.gcd(6 * u, 6 * v), PERIOD_BASE)) == 3:"),
    ("a_old", "for p in (5, 13,@@ 17)):", "for p in (5, 13)):"),
    ("a_char", "if rem_s != 0 and pow(rem_s, (q - 1) // 2, q) ==@@ q - 1:\n                    v |=", "if rem_s != 0 and pow(rem_s, (q - 1) // 2, q) == 1:\n                    v |="),
    ("a_char", "vec = svec &@@ valid_mask", "vec = svec | valid_mask"),
    ("a_char", "first_d = (5 - r) % p -@@ 5", "first_d = (5 - r) % p - 3"),
    ("a_char", "f2 = {p: (s * s -@@ s + 1) % p for p, s in x2.items()}", "f2 = {p: (s * s + s + 1) % p for p, s in x2.items()}"),
    ("a_aur", "w ** 4 - 2 * (w ** 3) + 2 * w * w -@@ 4 * w + 4,", "w ** 4 - 2 * (w ** 3) + 2 * w * w + 4 * w + 4,"),
    ("a_aur", "for g in (g2,@@ g3):", "for g in (g2,):"),
    ("a_aur", "return 5 if good_factors >=@@ 3 else 0", "return 5 if good_factors >= 4 else 0"),
    # A3: 40-pt & single-point non-N ratio (3)
    ("a_forty", "if a_quad_char_fast([(n_rep + 29) % q for q in qs], qs, (2, 3,@@ 5)):", "if a_quad_char_fast([(n_rep + 29) % q for q in qs], qs, (2, 3)):"),
    ("a_forty", "for j in range((-n_rep) % p, p +@@ 39, p):", "for j in range((-n_rep) % p, p + 29, p):"),
    ("a_forty", "survive *= (p -@@ idx)", "survive *= (p - idx - 1)"),
    # B1: JC2 base series, response & quadratic pole upper bound (5)
    ("b_pole", "rhs = q_sub(rhs, q_mul(q_make(1 -@@ k), pp))", "rhs = q_add(rhs, q_mul(q_make(1 - k), pp))"),
    ("b_pole", "if k == deg_j:\n            num = q_add(num, q_make(@@3))", "if k == deg_j:\n            num = q_add(num, q_make(-3))"),
    ("b_pole", "if k == i_deg + j_deg:\n                num = q_sub(num, q_make(@@6))", "if k == i_deg + j_deg:\n                num = q_sub(num, q_make(3))"),
    ("b_pole", "g_map[i] = g_map[i + 1] + 1 +@@ taus[i]", "g_map[i] = g_map[i + 1] + taus[i]"),
    ("b_pole", "return 2 *@@ f_map[q] + big_l,", "return f_map[q] + big_l,"),
    # B2: JC2 62 characteristic-zero augmented rank certificates (3)
    ("b_rank", "rhs = (1 - 2 * d + i) * (conv % mod_p) -@@ 6 * u[i - 1]", "rhs = (1 - 2 * d + i) * (conv % mod_p) + 6 * u[i - 1]"),
    ("b_rank", "row.append((2 * (1 - k) * h_at(k - j) -@@ 6 * j_at(k - j)) % mod_p)", "row.append((2 * (1 - k) * h_at(k - j) + 6 * j_at(k - j)) % mod_p)"),
    ("b_rank", "rhs_col = (-((1 - k) * h2 -@@ 6 * jh + 3 * j2)) % mod_p", "rhs_col = (-((1 - k) * h2 + 6 * jh + 3 * j2)) % mod_p"),
    # B3: Galois descent, prefix-11 clock, trinomial resonance & odd shift (6)
    ("b_desc_clock", "num_claim = poly_mul((0, -@@3), tuple(q_asc_w))", "num_claim = poly_mul((0, 3), tuple(q_asc_w))"),
    ("b_desc_clock", "if n == 4:\n            rhs -=@@ 3 * d_val * d_val", "if n == 4:\n            rhs += 3 * d_val * d_val"),
    ("b_desc_clock", "term3 = 1 if r ==@@ 1 else 0", "term3 = 0"),
    ("b_tri_shift", "rhs = q_sub(rhs, q_mul(q_make(@@6), au))", "rhs = q_add(rhs, q_mul(q_make(6), au))"),
    ("b_tri_shift", "corr = ((t_val -@@ bm) // 2) & 1", "corr = 0"),
    ("b_tri_shift", "blind_claim = (3 * (j // 2) +@@ 1 <= d < 2 * q)", "blind_claim = (3 * (j // 2) <= d < 2 * q)"),
)


def run_mutations(source_text):
    baseline = {}
    for grp, anchor, new_frag in MUTATIONS:
        old_frag = anchor.replace("@@", "")
        fail_if(source_text.count(old_frag) != 1, "non-unique anchor: " + old_frag)
        if grp not in baseline:
            baseline[grp] = eval_probe(globals(), grp)
        mutated_code = source_text.replace(old_frag, new_frag, 1)
        env = {"__name__": "__mutant_e889_jc2_aud1__"}
        exec(compile(mutated_code, "<mutant_e889_jc2_aud1>", "exec"), env)
        got = eval_probe(env, grp)
        fail_if(got == baseline[grp], "mutant survived: " + old_frag)
    return len(MUTATIONS)


def audit_self_hygiene():
    raw = Path(__file__).read_bytes()
    fail_if(raw.startswith(b"\xef\xbb\xbf"), "UTF-8 BOM forbidden")
    fail_if(b"\r" in raw, "CR/CRLF forbidden")
    max_w = max(len(line) for line in raw.split(b"\n"))
    fail_if(max_w > 240, "line exceeds 240 bytes")
    text = raw.decode("utf-8")
    tree = ast.parse(text)
    for node in ast.walk(tree):
        fail_if(isinstance(node, ast.Assert), "assert forbidden")
        fail_if(isinstance(node, ast.Div), "true division forbidden")
        fail_if(type(node).__name__ == "Match", "match/case forbidden")
        fail_if(getattr(node, "attr", "") == "bit_count", "int.bit_count forbidden")
        if isinstance(node, ast.Constant):
            fail_if(type(node.value).__name__ in ("float", "complex"), "float/complex literal forbidden")
        if isinstance(node, ast.Name):
            fail_if(node.id in ("float", "complex"), "float/complex call forbidden")
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow):
            if isinstance(node.right, ast.UnaryOp) and isinstance(node.right.op, ast.USub):
                raise ValueError("negative exponent power forbidden")
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == "pow":
            if len(node.args) >= 2 and isinstance(node.args[1], ast.UnaryOp):
                if isinstance(node.args[1].op, ast.USub):
                    raise ValueError("negative pow() exponent forbidden")
    return text, len(raw), max_w, hashlib.sha256(raw).hexdigest()


def verify_target_a():
    c8, d8 = a_entry_classes(8, 3, 6, PRIMES_23[:6])
    c40, d40 = a_entry_classes(40, 4, 30, PRIMES_23[:6])
    fail_if(c8 != (1, 6931, 13651, 27511) or d8 >= 52, "8pt mod-30030 entry mismatch")
    fail_if(c40 != (1, 8191) or d40 >= 52, "40pt mod-30030 entry mismatch")
    exp_pairs = [
        (a, b) for a in range(1, 61) for b in range(1, 61)
        if (pow(2, a, 30030) * pow(3, b, 30030) - 5) % 30030 in c8
    ]
    fail_if(len(exp_pairs) != 10, "mod-60 exponent count mismatch")
    fail_if(
        not all(a % 6 == 1 and b % 60 == (3 * a - 2) % 60 for a, b in exp_pairs),
        "mod-60 exponent congruence mismatch",
    )
    centers8 = {(pow(2, a, 30030) * pow(3, b, 30030) - 5) % 30030 for a, b in exp_pairs}
    fail_if(centers8 != {1, 6931}, "8pt surviving mod-30030 centers mismatch")

    patch_hi = 52 * SUNIT_C23
    cnt8, k1_8, bad8 = a_audit_finite_patch(212, patch_hi, 8, 3, 6, (2, 3))
    cnt40, k1_40, bad40 = a_audit_finite_patch(1052, patch_hi, 40, 4, 30, (2, 3, 5))
    fail_if(cnt8 != 2501 or k1_8 != (212, 2302) or bad8 != (), "8pt 52C patch mismatch")
    fail_if(cnt40 != 61709 or k1_40 != (1052,) or bad40 != (), "40pt 52C patch mismatch")
    fail_if(
        not (a_is_window_all_low(211, 8, 3) and not a_is_window_all_low(212, 8, 3)),
        "8pt 211/212 boundary mismatch",
    )
    fail_if(
        not (a_is_window_all_low(1051, 40, 4) and not a_is_window_all_low(1052, 40, 4)),
        "40pt 1051/1052 boundary mismatch",
    )

    dropped, rem6880 = a_old_phase_sieve()
    fail_if(dropped != (153780, 7708, 5872) or len(rem6880) != 6880, "6880 phase mismatch")

    # Verify slow vs fast quadratic character consistency on sample inputs
    qs_chk = (5, 7, 11, 13, 17, 19)
    for rs_chk in ([1, 2, 0, 4, 5, 3], [4, 1, 2, 9, 4, 5]):
        for sp_chk in ((2, 3), (2, 3, 5, 7)):
            fail_if(
                a_quad_char_refute(rs_chk, qs_chk, sp_chk)
                != a_quad_char_fast(rs_chk, qs_chk, sp_chk),
                "fast/refute quad char mismatch",
            )

    ord_c1, ord_c2, rem67 = 0, 0, []
    for u, v in rem6880:
        res = a_ordinary_test(u, v, PERIOD_BASE, 27000)
        if res == 1:
            ord_c1 += 1
        elif res == 2:
            ord_c2 += 1
        else:
            rem67.append((u, v))
    fail_if((ord_c1, ord_c2, len(rem67)) != (1134, 5679, 67), "6880->67 split mismatch")
    fail_if(any((u & 1) or (v & 1) for u, v in rem67), "rem67 parity mismatch")

    # Symbolic polynomial identity F1*F2*F3*F4 == w^12 + 64 and pairwise coprimality for p>3
    f1_p = (2, -2, 1)
    f2_p = (2, 2, 1)
    f3_p = (4, -4, 2, -2, 1)
    f4_p = (4, 4, 2, 2, 1)
    prod_p = poly_mul(poly_mul(f1_p, f2_p), poly_mul(f3_p, f4_p))
    target_p = (64, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1)
    fail_if(prod_p != target_p, "Aurifeuillian polynomial identity failed")
    for p in PRIMES_27K:
        if 3 < p <= 382:
            rsets = [{w for w in range(p) if a_aur_factors(w)[i] % p == 0} for i in range(4)]
            for i in range(4):
                for j in range(i + 1, 4):
                    fail_if(bool(rsets[i] & rsets[j]), "shared root mod p>3")

    cyc_67, aur_67, rem6 = 0, 0, []
    for u, v in rem67:
        c = a_cyclo_test(u, v, PERIOD_BASE)
        if c:
            cyc_67 += 1
        elif a_aur_four_test(u, v, PERIOD_BASE):
            aur_67 += 1
        else:
            rem6.append((u, v))
    expected_six = ((112, 1096), (712, 736), (952, 376), (982, 1156), (1192, 16), (1192, 136))
    fail_if((cyc_67, aur_67, tuple(rem6)) != (17, 44, expected_six), "67->6 split mismatch")

    lift_ord, lift_cyc, lift_aur, lift_rem = 0, 0, 0, 0
    step_uv = PERIOD_BASE // 6
    for u, v in rem6:
        for du in (0, step_uv):
            for dv in (0, step_uv):
                uu, vv = u + du, v + dv
                c = a_ordinary_test(uu, vv, PERIOD_BASE * 2, 1500)
                if c:
                    lift_ord += 1
                else:
                    c2 = a_cyclo_test(uu, vv, PERIOD_BASE * 2)
                    if c2:
                        lift_cyc += 1
                    elif a_aur_four_test(uu, vv, PERIOD_BASE * 2):
                        lift_aur += 1
                    else:
                        lift_rem += 1
    fail_if((lift_ord, lift_cyc, lift_aur, lift_rem) != (7, 8, 9, 0), "24->0 lift mismatch")

    # 40-pt 20 -> 8 -> 70 -> 462 -> 3010 & 10^120 sparse patch
    old20 = []
    for base_a in c40:
        for n in range(base_a, MOD_23, 30030):
            ok = True
            for j in range(62):
                k = j - 39 if j > 39 else 0
                vts = sum(1 for p in PRIMES_23 if p > k and (n + j) % p == 0)
                lim_v = 3 if is_psmooth(j - 29, PRIMES_23) else 4
                if vts >= lim_v:
                    ok = False
                    break
            if ok:
                old20.append(n)
    old20.sort()
    fail_if(len(old20) != 20, "old20 count mismatch")
    surv8 = [n for n in old20 if a_forty_classify(n, PRIMES_23) == 0]
    expected_8 = (1, 9699691, 24272431, 38798761, 58198141, 93933841, 103633531, 152131981)
    fail_if(tuple(surv8) != expected_8, "40pt 20->8 mismatch")

    sp8 = a_enum_smooth_centers(212, 10 ** 60, 5, (2, 3), 30030, centers8)
    sp40 = a_enum_smooth_centers(1052, 10 ** 120, 29, (2, 3, 5), MOD_23, set(surv8))
    w8 = [a_fast_k0_witness(n, 8, 3) for n in sp8]
    w40 = [a_fast_k0_witness(n, 40, 4) for n in sp40]
    fail_if(len(sp8) != 35 or None in w8 or max(x[0] for x in w8) != 3, "10^60 sparse 8pt")
    fail_if(len(sp40) != 40 or None in w40 or max(x[0] for x in w40) != 9, "10^120 sparse 40pt")

    cur_rows = list(surv8)
    cur_pal = PRIMES_23
    cur_mod = MOD_23
    for nxt_p, exp_tuple in (
        (29, (70, 112, 8, 42)),
        (31, (462, 1050, 71, 587)),
        (37, (3010, 8316, 554, 5214)),
    ):
        tally = [0, 0, 0, 0]
        nxt_rows = []
        ext_pal = cur_pal + (nxt_p,)
        for a_rep in cur_rows:
            for h_idx in range(nxt_p):
                cand = a_rep + h_idx * cur_mod
                cls = a_forty_classify(cand, ext_pal)
                tally[cls] += 1
                if cls == 0:
                    nxt_rows.append(cand)
        fail_if(tuple(tally) != exp_tuple, "40pt extension tally mismatch")
        fail_if({x % MOD_23 for x in nxt_rows} != set(expected_8), "parent survival mismatch")
        cur_rows = nxt_rows
        cur_pal = ext_pal
        cur_mod *= nxt_p

    miss32, tot32 = a_non_n_ratio(PRIMES_27K[:32])
    cov_ppm8 = ((tot32 - miss32) * 100000000) // tot32
    fail_if(cov_ppm8 != 99998377, "32-prime non-N ratio mismatch")


def verify_target_b():
    # 1. Base identity 3U(U-1) = 2PG + 3t & response equations (2), (3), (5)
    c0 = b_solve_base_series((), 24)
    res0 = b_eval_residual_E(c0, (q_make(0),) * 25, 24)
    fail_if(any(r != q_make(0) for r in res0), "E(C,0) != 0")
    fail_if(c0[0] != q_make(-1) or c0[1] != q_make(3) or c0[2] != q_make(3), "C_0..2 mismatch")
    fail_if(any(v2_rat(c0[k]) < 0 for k in range(1, 25)), "C not 2-integral")

    # Verify h_ij, h_ii, off-diagonal A parity & H mod 4
    for j_col in range(2, 11):
        acol = b_linear_response_col(c0, j_col, 22)
        fail_if(acol[j_col] != q_make(-3, 2 * j_col - 1), "A_jj mismatch")
        for k_row in range(j_col + 1, 22):
            min_v = 2 if (k_row & 1) == 0 else 1
            fail_if(v2_rat(acol[k_row]) < min_v, "off-diagonal A v2 violation")

    for i_idx in range(2, 9):
        for j_idx in range(i_idx, 9):
            h_col, _ = b_quad_response_pair(c0, i_idx, j_idx, 22)
            if i_idx == j_idx:
                exp_h = q_make(-6 * (i_idx + 1), (2 * i_idx - 1) * (4 * i_idx - 1))
            else:
                exp_h = q_make(
                    -6 * (4 * i_idx * j_idx + i_idx + j_idx - 2),
                    (2 * i_idx - 1) * (2 * j_idx - 1) * (2 * i_idx + 2 * j_idx - 1),
                )
            fail_if(h_col[i_idx + j_idx] != exp_h, "direct h_ij/h_ii formula mismatch")
            for k_row in range(i_idx + j_idx + 1, 22):
                fail_if(v2_rat(h_col[k_row]) < 2, "shifted H not divisible by 4")

    # Verify q == 2 mod 8 cancellation at k = 2q+2 = d+3 for q = 10, 18
    for q_val in (10, 18):
        d_val = 2 * q_val - 1
        c_ext = b_solve_base_series((), 2 * q_val + 6)
        a_top = b_linear_response_col(c_ext, d_val, 2 * q_val + 5)
        lin_3 = q_make(
            108 * (58 * (d_val ** 3) + 82 * (d_val ** 2) - 117 * d_val - 128),
            5 * (2 * d_val - 1) * (2 * d_val + 1) * (2 * d_val + 3) * (2 * d_val + 5),
        )
        fail_if(a_top[d_val + 3] != lin_3 or v2_rat(lin_3) != 2, "3-step linear mismatch")
        h_bc, _ = b_quad_response_pair(c_ext, q_val, q_val + 1, 2 * q_val + 5)
        mix_1 = q_make(
            -36 * (16 * (q_val ** 4) + 56 * (q_val ** 3) + 80 * (q_val ** 2) + 16 * q_val - 3),
            (2 * q_val - 1) * (2 * q_val + 1) * (2 * q_val + 3)
            * (4 * q_val + 1) * (4 * q_val + 3),
        )
        fail_if(h_bc[2 * q_val + 2] != mix_1 or v2_rat(mix_1) != 2, "1-step mixed mismatch")
        # From row d+2 = 2q+1: a_top[d+2]*a + h_bc[2q+1]*b*c' == 0 at leading level -> bc'/a = -a_top[d+2]/h_bc[2q+1]
        ratio = q_sub(q_make(0), q_div(a_top[d_val + 2], h_bc[2 * q_val + 1]))
        fail_if(v2_rat(q_sub(ratio, q_make(1))) < 1, "bc'/a reduction != 1")
        comb = q_add(lin_3, q_mul(ratio, mix_1))
        fail_if(v2_rat(comb) < 3, "q=2 mod 8 cancellation at d+3 failed")

    # Verify truncated affine polynomial P = [C + A(Y)]_{<=d} substituted into full E = 0
    # and explicit upper bound r <= 2*F_q + L
    q_t, d_t = 6, 11
    b_sample = (q_make(0), q_make(1), q_make(-2))
    c_t = b_solve_base_series(b_sample, 2 * d_t + 2)
    y_vals = {j: q_make(j + 1, 1) for j in range(q_t, d_t + 1)}
    p_trunc = list(c_t[:d_t + 1])
    for j_col, yj in y_vals.items():
        ac = b_linear_response_col(c_t, j_col, d_t, b_sample)
        for m in range(j_col, d_t + 1):
            p_trunc[m] = q_add(p_trunc[m], q_mul(ac[m], yj))
    t_poly = [q_make(0)] * (d_t + 1)
    t_poly[1], t_poly[2] = b_sample[1], b_sample[2]
    for j_col, yj in y_vals.items():
        t_poly[j_col] = yj
    res_trunc = b_eval_residual_E(p_trunc, t_poly, 2 * d_t)
    fail_if(any(r != q_make(0) for r in res_trunc[:d_t + 1]), "first window residual != 0")
    ub10, fq10, l10, s1_10, s2_10 = b_pole_upper_bound(10, 19)
    ub14, fq14, l14, s1_14, s2_14 = b_pole_upper_bound(14, 27)
    fail_if((ub10, fq10, l10) != (231, 113, 5) or min(s1_10, s2_10) <= 0, "q=10 upper bound")
    fail_if((ub14, fq14, l14) != (415, 205, 5) or min(s1_14, s2_14) <= 0, "q=14 upper bound")

    # Verify d = 2q even-q reverse-shallowing step v(Y_{q+1}) = v(Y_q) + 1/2
    for q_ev in (4, 6, 8):
        d_ev = 2 * q_ev
        c_ev = b_solve_base_series((), d_ev + 3)
        a_d = b_linear_response_col(c_ev, d_ev, d_ev + 2)
        h_q_qp1, _ = b_quad_response_pair(c_ev, q_ev, q_ev + 1, d_ev + 2)
        fail_if(v2_rat(a_d[d_ev + 1]) != 1, "d=2q A_{d+1,d} v2 != 1")
        fail_if(v2_rat(h_q_qp1[d_ev + 1]) != 1, "d=2q h_{q,q+1} v2 != 1")

    # 2. All 62 characteristic-zero augmented rank certificates (s = 2..32, sign = +1, -1)
    certs = []
    for s in range(2, 33):
        for sgn in (1, -1):
            certs.append(b_rank_certificate_mod(s, sgn))
    fail_if(len(certs) != 62 or any(c[2] == 0 for c in certs), "rank certificate zero det")
    fail_if(certs[0] != (23, 7, 235861) or certs[1] != (23, 7, 674334), "d=23 det mismatch")
    fail_if(certs[-2] != (6143, 18, 955512) or certs[-1] != (6143, 18, 304835), "d=6143 det")

    # 3. Galois conjugate descent & quadratic prefix-11 mod 4/8 clock
    ok_gal, q_shift_desc = b_galois_conjugate_polys()
    exp_q_shift = (243, 5913, 59778, 326133, 1037505, 1923369, 1921746, 797825)
    fail_if(not ok_gal or q_shift_desc != exp_q_shift, "Galois conjugate polynomial mismatch")

    h_m8 = b_quad_clock_mod8(2, 1, 512)
    # Cross-check first 20 entries against exact rational E = 0 base series!
    # e = 2, D = 1 => b1 = 1/(2e) = 1/4, b2 = D/e^2 = 1/4; H(x) = P_B(2x) + 1 => H_n = 2^n * C_n
    c_quad = b_solve_base_series((q_make(0), q_make(1, 4), q_make(1, 4)), 20)
    for n_chk in range(2, 21):
        hn_rat = q_mul(c_quad[n_chk], q_make(1 << n_chk))
        fail_if(v2_rat(hn_rat) < 0, "H_n not 2-integral")
        inv_den = pow(hn_rat[1] % 8, 3, 8)
        fail_if(((hn_rat[0] * inv_den) % 8) != h_m8[n_chk], "mod-8 recurrence != E=0")
    fail_if((h_m8[481], h_m8[482], h_m8[483]) != (0, 4, 4), "d=485 mod-8 triple mismatch")
    fail_if((h_m8[211], h_m8[212], h_m8[213]) != (0, 0, 0), "d=215 mod-8 triple mismatch")
    for k_pow in range(2, 8):
        big_l = 1 << k_pow
        ones = 0
        for r_off in range(big_l):
            n_pos = 3 * big_l + r_off
            fail_if((h_m8[n_pos] & 1) != 0, "prefix-11 evenness failed")
            bit2 = (h_m8[n_pos] // 2) & 1
            fbit = b_quad_prefix11_formula(n_pos)
            fail_if(bit2 != fbit, "prefix-11 second bit formula (11) mismatch")
            ones += bit2
        exp_ones = 1 if big_l == 4 else (big_l // 2 + 1)
        fail_if(ones != exp_ones, "prefix-11 second bit count mismatch")

    # Complementary v_2(b1) = -1 (e = 1, D = 1) prefix-11 unit clock
    h_unit = b_quad_clock_mod8(1, 1, 256)
    for n_pos in range(4, 257):
        bl = n_pos.bit_length()
        is_11 = 1 if (n_pos >> (bl - 2)) == 3 else 0
        fail_if((h_unit[n_pos] & 1) != is_11, "v2(b1)=-1 prefix-11 unit clock mismatch")

    # 4. Trinomial top 5-row recurrence & odd-d v(c) = -2 resonance ball (5), (6), (7)
    for s in (2, 3, 4):
        d_tri = 6 * s * s - 1
        for sgn in (1, -1):
            _, a2m1, c_st, _, big_m = b_trinomial_top5(d_tri, sgn, q_make(1, 8))
            fail_if(a2m1 != q_make(-2 * d_tri, big_m - 2), "A2 - 1 != -2d/(M-2)")
            fail_if(v2_rat(c_st) != -2, "odd-d v2(c_*) != -2")
            lam = 1 - v2_int(big_m - 2)
            # Test outside ball: v(c) = -3, v(c) = -1, and v(c) = -2 outside ball
            for c_out in (q_make(1, 8), q_make(1, 2), q_add(c_st, q_make(1, 4))):
                u_t, _, _, cr_out, _ = b_trinomial_top5(d_tri, sgn, c_out)
                if v2_rat(q_sub(c_out, c_st)) <= -2 - lam:
                    fail_if(v2_rat(cr_out) <= 0, "outside resonance ball cross-ratio <= 0")
                # Also verify direct top-5 residual of E = 0 for l=0 (B=0)!
                p_pol = [q_make(0)] * (d_tri + 1)
                p_pol[0] = q_make(-1)
                for idx_u in range(6):
                    p_pol[d_tri - idx_u] = u_t[idx_u]
                t_pol = [q_make(0)] * (d_tri + 1)
                t_pol[d_tri] = q_make(1)
                t_pol[d_tri - 1] = q_make(1)
                t_pol[d_tri - 2] = c_out
                res_top = b_eval_residual_E(p_pol, t_pol, 2 * d_tri)
                for idx_u in range(6):
                    fail_if(res_top[2 * d_tri - idx_u] != q_make(0), "top-5 E residual != 0")
            # Test deep inside resonance ball: c_in = c_* + 2^(4 - lam) => u_2 - c cancels deeply!
            shift_p = 4 - lam if 4 - lam > 0 else 2
            c_in = q_add(c_st, q_make(1 << shift_p))
            u_in, _, _, _, _ = b_trinomial_top5(d_tri, sgn, c_in)
            fail_if(v2_rat(c_in) != -2, "c_in not on v(c)=-2 sphere")
            fail_if(v2_rat(q_sub(u_in[2], c_in)) <= -2, "inside ball failed to cancel u2-c")

    # 5. Half-pole F = 0 second odd shift formula (8) & B = t blindness interval
    for b_test in (
        (0, 1),
        (0, 1, 1),
        (0, 1, 0, 0, 1),
        (0, 3, 1, 2, 1),
        (0, 1, 3, 4, 1, 2),
    ):
        act_b, frm_b = b_halfpole_odd_shift_formula(b_test, 21)
        fail_if(act_b != frm_b, "formula (8) mismatch on B_o = t mod 2")

    for q_b in range(7, 35):
        j_b = 1
        while j_b < q_b:
            j_b <<= 1
        for d_b in range(j_b + 1, 2 * q_b):
            b_act, b_clm = b_bt_blindness_check(q_b, d_b)
            fail_if(b_act != b_clm, "B=t blindness interval mismatch")


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    src_text, n_bytes, max_line, src_sha = audit_self_hygiene()
    verify_target_a()
    verify_target_b()
    killed = run_mutations(src_text)
    print(
        "hygiene: utf8-lf ok; bytes=%d; max_line=%d; sha256=%s"
        % (n_bytes, max_line, src_sha[:16])
    )
    print(
        "target_a: 8pt=[1,6931,13651,27511]->174240->6880->67->6->24->0; "
        "patches=2501,61709; 40pt=20->8->70/462/3010; 32p=99.998377%"
    )
    print(
        "target_b: bounds(q10=231,q14=415,q2mod8>15); rank62=62/62(235861..304835); "
        "galois_6s2m1+clock11+trinomial_ball+shift8 ok"
    )
    print("mutations: %d/%d uniquely anchored semantic mutants killed" % (killed, len(MUTATIONS)))


if __name__ == "__main__":
    main()
