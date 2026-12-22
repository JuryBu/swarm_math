#!/usr/bin/env python3
"""Clean-room zero-float Python 3.9 dual-mode independent audit verifier for jc2_hajos_aud.

Audits Target A (jc2_m2e: jc2_track JC2 stage) and Target B (hajos_8cut: open_problems_track Hajos stage)
from first principles with zero code sharing, zero floats, zero assert, and 37
production-kernel source mutations caught strictly via CheckError.
"""

import ast
from collections import deque
from fractions import Fraction
import hashlib
import itertools
import math
import sys


class CheckError(Exception):
    """Dedicated verification failure exception."""


def require(cond, msg):
    if not cond:
        raise CheckError(msg)


def popcount(x):
    return bin(x).count("1")


def v2_int(n):
    require(n != 0, "v2_int called on zero")
    m = abs(n)
    c = 0
    while (m & 1) == 0:
        m >>= 1
        c += 1
    return c


def v2_frac(q):
    if q == 0:
        return 10**9
    num = abs(q.numerator)
    den = abs(q.denominator)
    c = 0
    while (num & 1) == 0:
        num >>= 1
        c += 1
    while (den & 1) == 0:
        den >>= 1
        c -= 1
    return c


def mod_2adic(q, mod_pow2):
    """Reduce a 2-integral Fraction q modulo mod_pow2 = 2^k."""
    num = q.numerator
    den = q.denominator
    if (den & 1) == 0:
        raise CheckError("non-2-integral denominator in mod_2adic")
    inv = 1
    for _ in range(6):
        inv = (inv * (2 - den * inv)) % mod_pow2
    return (num * inv) % mod_pow2


# ============================================================================
# TARGET A (jc2_m2e) PRODUCTION MATHEMATICAL KERNELS
# ============================================================================

def poly_mul_trunc(a, b, max_deg):
    out = [Fraction(0)] * (max_deg + 1)
    la = min(len(a) - 1, max_deg)
    lb = min(len(b) - 1, max_deg)
    for i in range(la + 1):
        ai = a[i]
        if ai == 0:
            continue
        lim = min(lb, max_deg - i)
        for j in range(lim + 1):
            out[i + j] += ai * b[j]
    return out


def poly_theta(p):
    return [p[i] * i for i in range(len(p))]


def ggv_lhs_poly(p, y):
    max_deg = max(len(p), len(y)) * 2
    p_pad = p + [Fraction(0)] * (max_deg + 1 - len(p))
    y_pad = y + [Fraction(0)] * (max_deg + 1 - len(y))
    p2 = poly_mul_trunc(p_pad, p_pad, max_deg)
    tp2 = poly_theta(p2)
    yp = poly_mul_trunc(y_pad, p_pad, max_deg)
    y2 = poly_mul_trunc(y_pad, y_pad, max_deg)
    out = []
    for n in range(max_deg + 1):
        val = (p2[n] - tp2[n]) + p_pad[n] - (3 if n == 1 else 0)
        val += -6 * yp[n] + 3 * y2[n] - 3 * y_pad[n]
        out.append(val)
    return out


def ggv_ug_diff_poly(p, y):
    max_deg = max(len(p), len(y)) * 2
    p_pad = p + [Fraction(0)] * (max_deg + 1 - len(p))
    y_pad = y + [Fraction(0)] * (max_deg + 1 - len(y))
    u = [y_pad[i] - p_pad[i] for i in range(max_deg + 1)]
    u_m1 = list(u)
    u_m1[0] -= 1
    tp = poly_theta(p_pad)
    g = [p_pad[i] + tp[i] for i in range(max_deg + 1)]
    g[0] += 1
    lhs = poly_mul_trunc(u, u_m1, max_deg)
    pg = poly_mul_trunc(p_pad, g, max_deg)
    return [3 * lhs[n] - 2 * pg[n] - (3 if n == 1 else 0) for n in range(max_deg + 1)]


def solve_p_formal(y_coeffs, max_deg):
    y = y_coeffs + [Fraction(0)] * max(0, max_deg + 1 - len(y_coeffs))
    p = [Fraction(0)] * (max_deg + 1)
    p[0] = Fraction(-1)
    for n in range(1, max_deg + 1):
        conv_pp = Fraction(0)
        for t in range(1, n):
            conv_pp += p[t] * p[n - t]
        conv_yp = Fraction(0)
        for t in range(0, n):
            conv_yp += y[n - t] * p[t]
        conv_yy = Fraction(0)
        for t in range(0, n + 1):
            conv_yy += y[t] * y[n - t]
        rhs = (n - 1) * conv_pp + (3 if n == 1 else 0)
        rhs += 6 * conv_yp - 3 * conv_yy + 3 * y[n]
        p[n] = Fraction(rhs, 2 * n - 1)
    return p


def compute_c_series(max_deg):
    c = [Fraction(0)] * (max_deg + 1)
    c[0] = Fraction(-1)
    for n in range(1, max_deg + 1):
        s = Fraction(0)
        for t in range(1, n):
            s += c[t] * c[n - t]
        num = (3 if n == 1 else 0) + (n - 1) * s
        c[n] = Fraction(num, 2 * n - 1)
    return c


def compute_a_shifts(i_idx, max_u, c_seq):
    a = [Fraction(0)] * (max_u + 1)
    for u in range(max_u + 1):
        n = i_idx + u
        conv = Fraction(0)
        for s in range(u):
            conv += c_seq[u - s] * a[s]
        num = 6 * c_seq[u] + (3 if u == 0 else 0) + 2 * (n - 1) * conv
        a[u] = Fraction(num, 2 * n - 1)
    return a


def compute_h_shifts(i_idx, j_idx, max_u, c_seq):
    ai = compute_a_shifts(i_idx, max_u, c_seq)
    aj = ai if i_idx == j_idx else compute_a_shifts(j_idx, max_u, c_seq)
    nu = 1 if i_idx == j_idx else 2
    h = [Fraction(0)] * (max_u + 1)
    for u in range(max_u + 1):
        k_big = i_idx + j_idx + u
        conv_ch = Fraction(0)
        for s in range(u):
            conv_ch += c_seq[u - s] * h[s]
        conv_aa = Fraction(0)
        for s in range(u + 1):
            conv_aa += ai[s] * aj[u - s]
        inner = (k_big - 1) * conv_aa + 3 * (ai[u] + aj[u]) - (3 if u == 0 else 0)
        num = 2 * (k_big - 1) * conv_ch + nu * inner
        h[u] = Fraction(num, 2 * k_big - 1)
    return h


def h0_closed_form(i_idx, j_idx):
    if i_idx == j_idx:
        return Fraction(-6 * (i_idx + 1), (2 * i_idx - 1) * (4 * i_idx - 1))
    num = -6 * (4 * i_idx * j_idx + i_idx + j_idx - 2)
    den = (2 * i_idx - 1) * (2 * j_idx - 1) * (2 * i_idx + 2 * j_idx - 1)
    return Fraction(num, den)


def denom_d_value(q, k):
    return q + k - 1 + 2 * q * (q + 2 * k)


def resonance_cs_formula(m, e, s):
    n_pow = 1 << e
    return v2_int(5 * m + s + 2 * m * (m + 2 * s) * n_pow)


def gauss_pole_upper_bound(d, j_val):
    s0 = max(Fraction(0), Fraction(j_val - 1, 4), Fraction(j_val - 3, 2))
    return d * s0 + Fraction(j_val + 1, 2)


def odd_endpoint_clock_lb(e, k):
    return 5 + 2 * k * (e + 2) + 2 * v2_int(math.factorial(k))


def partial_clock_m3_lb(e):
    n_pow = 1 << e
    return 3 + 2 * n_pow * (e + 3)


def mod32_certificate_table(c_seq):
    mins = {
        "even_h1_off": 999,
        "even_h1_diag": 999,
        "even_h2_off": 999,
        "even_h2_diag": 999,
        "e0m8_h2_off": 999,
        "e0m8_h2_diag": 999,
        "e0m8_diff_off": 999,
        "e0m8_diff_diag": 999,
        "eo1m8_diff_off": 999,
    }
    for i in range(32, 64):
        h_diag = compute_h_shifts(i, i, 2, c_seq)
        if (i & 1) == 0:
            mins["even_h1_diag"] = min(mins["even_h1_diag"], v2_frac(h_diag[1]))
            mins["even_h2_diag"] = min(mins["even_h2_diag"], v2_frac(h_diag[2]))
            if (2 * i) % 8 == 0:
                mins["e0m8_h2_diag"] = min(mins["e0m8_h2_diag"], v2_frac(h_diag[2]))
                diff_d = h_diag[2] - 2 * h_diag[1]
                mins["e0m8_diff_diag"] = min(mins["e0m8_diff_diag"], v2_frac(diff_d))
        for j in range(64, 96):
            h_off = compute_h_shifts(i, j, 2, c_seq)
            if (i & 1) == 0 and (j & 1) == 0:
                mins["even_h1_off"] = min(mins["even_h1_off"], v2_frac(h_off[1]))
                mins["even_h2_off"] = min(mins["even_h2_off"], v2_frac(h_off[2]))
                if (i + j) % 8 == 0:
                    mins["e0m8_h2_off"] = min(mins["e0m8_h2_off"], v2_frac(h_off[2]))
                    diff_o = h_off[2] - 2 * h_off[1]
                    mins["e0m8_diff_off"] = min(mins["e0m8_diff_off"], v2_frac(diff_o))
            if (i & 1) == 0 and (j & 1) == 1 and (i + j) % 8 == 1:
                diff_eo = h_off[1] - 2 * h_off[0]
                mins["eo1m8_diff_off"] = min(mins["eo1m8_diff_off"], v2_frac(diff_eo))
    return mins


def qsqrt2_mul(u, v):
    return (u[0] * v[0] + 2 * u[1] * v[1], u[0] * v[1] + u[1] * v[0])


def qsqrt2_inv(u):
    norm = u[0] * u[0] - 2 * u[1] * u[1]
    require(norm != 0, "zero norm in Q(sqrt(2))")
    return (u[0] / norm, -u[1] / norm)


def qsqrt2_twice_val(u):
    v0 = 2 * v2_frac(u[0])
    v1 = 2 * v2_frac(u[1]) + 1
    return min(v0, v1)


def run_quadratic_clock_sample(m, e, critical_mode, c_seq):
    """Exact O(q^2) direct-convolution pure quadratic clock solver over Q(sqrt(2))."""
    n_pow = 1 << e
    q = m * n_pow
    z0 = (Fraction(0), Fraction(0))
    b = [z0] * q
    b[0] = (Fraction(1), Fraction(0))
    if critical_mode:
        x_val = (Fraction(0), Fraction(1, n_pow))
        y_val = (Fraction(0), Fraction(1))
    else:
        x_val = (Fraction(1, 1 << (e + 2)), Fraction(0))
        y_val = (Fraction(1, 2), Fraction(0))
    b[1] = y_val
    b[2] = x_val

    a_arr = [z0] * (2 * q)
    h_arr = [z0] * (3 * q)

    def eval_a_col(n_deg, y_n):
        s_ca = z0
        s_cy = z0
        for t in range(1, n_deg - q + 1):
            ct = c_seq[t]
            an_t = a_arr[n_deg - t]
            s_ca = (s_ca[0] + ct * an_t[0], s_ca[1] + ct * an_t[1])
            if n_deg - t < 2 * q:
                yn_t = b[n_deg - t - q]
                s_cy = (s_cy[0] + ct * yn_t[0], s_cy[1] + ct * yn_t[1])
        inv = Fraction(1, 2 * n_deg - 1)
        r0 = (-3 * y_n[0] + 2 * (n_deg - 1) * s_ca[0] + 6 * s_cy[0]) * inv
        r1 = (-3 * y_n[1] + 2 * (n_deg - 1) * s_ca[1] + 6 * s_cy[1]) * inv
        return (r0, r1)

    def eval_h_col(n_deg):
        s_ch = z0
        for t in range(1, n_deg - 2 * q + 1):
            hn_t = h_arr[n_deg - t]
            if hn_t != z0:
                ct = c_seq[t]
                s_ch = (s_ch[0] + ct * hn_t[0], s_ch[1] + ct * hn_t[1])
        s_aa = z0
        s_ya = z0
        s_yy = z0
        for s in range(q, n_deg - q + 1):
            p_aa = qsqrt2_mul(a_arr[s], a_arr[n_deg - s])
            s_aa = (s_aa[0] + p_aa[0], s_aa[1] + p_aa[1])
            if s < 2 * q:
                y_s = b[s - q]
                p_ya = qsqrt2_mul(y_s, a_arr[n_deg - s])
                s_ya = (s_ya[0] + p_ya[0], s_ya[1] + p_ya[1])
                if n_deg - s < 2 * q:
                    p_yy = qsqrt2_mul(y_s, b[n_deg - s - q])
                    s_yy = (s_yy[0] + p_yy[0], s_yy[1] + p_yy[1])
        inv = Fraction(1, 2 * n_deg - 1)
        c_lin = 2 * (n_deg - 1)
        r0 = (c_lin * s_ch[0] + (n_deg - 1) * s_aa[0] + 6 * s_ya[0] - 3 * s_yy[0]) * inv
        r1 = (c_lin * s_ch[1] + (n_deg - 1) * s_aa[1] + 6 * s_ya[1] - 3 * s_yy[1]) * inv
        return (r0, r1)

    for h_idx in (0, 1, 2):
        a_arr[q + h_idx] = eval_a_col(q + h_idx, b[h_idx])
    for h_idx in (0, 1, 2):
        h_arr[2 * q + h_idx] = eval_h_col(2 * q + h_idx)

    for h_idx in range(3, q):
        b[h_idx] = z0
        a_arr[q + h_idx] = eval_a_col(q + h_idx, z0)
        h_rem = eval_h_col(2 * q + h_idx)
        inv_lead = Fraction(-1, 1) / h0_closed_form(q, q + h_idx)
        b[h_idx] = (h_rem[0] * inv_lead, h_rem[1] * inv_lead)
        a_arr[q + h_idx] = eval_a_col(q + h_idx, b[h_idx])
        h_arr[2 * q + h_idx] = z0

    x_pows = [(Fraction(1), Fraction(0))]
    for _ in range(q // 2 + 1):
        x_pows.append(qsqrt2_mul(x_pows[-1], x_val))

    twice_vals = {}
    for h_idx in range(1, q):
        k = h_idx // 2
        delta = h_idx & 1
        denom = x_pows[k]
        if delta == 1:
            denom = qsqrt2_mul(denom, y_val)
        fk = Fraction(math.factorial(k))
        scaled = (b[h_idx][0] * fk, b[h_idx][1] * fk)
        r_kd = qsqrt2_mul(scaled, qsqrt2_inv(denom))
        diff = (r_kd[0] - 1, r_kd[1])
        twice_vals[(k, delta)] = qsqrt2_twice_val(diff)
    return twice_vals


def run_quadratic_clock_pairwise(m, e, critical_mode, c_seq):
    """Independent pairwise H_{ij}(u) polarization clock solver for cross-check."""
    n_pow = 1 << e
    q = m * n_pow
    h_cache = {}
    for i in range(q, 2 * q):
        for j in range(i, 2 * q):
            max_u = (3 * q - 1) - i - j
            if max_u >= 0:
                h_cache[(i, j)] = compute_h_shifts(i, j, max_u, c_seq)

    b = [(Fraction(0), Fraction(0))] * q
    b[0] = (Fraction(1), Fraction(0))
    if critical_mode:
        x_val = (Fraction(0), Fraction(1, n_pow))
        y_val = (Fraction(0), Fraction(1))
    else:
        x_val = (Fraction(1, 1 << (e + 2)), Fraction(0))
        y_val = (Fraction(1, 2), Fraction(0))
    b[1] = y_val
    b[2] = x_val

    for h_idx in range(3, q):
        acc = (Fraction(0), Fraction(0))
        for a_idx in range(0, h_idx + 1):
            for b_idx in range(a_idx, h_idx - a_idx + 1):
                if a_idx == 0 and b_idx == h_idx:
                    continue
                u_sh = h_idx - a_idx - b_idx
                coeff = h_cache[(q + a_idx, q + b_idx)][u_sh]
                prod = qsqrt2_mul(b[a_idx], b[b_idx])
                acc = (acc[0] + coeff * prod[0], acc[1] + coeff * prod[1])
        inv_lead = Fraction(-1, 1) / h_cache[(q, q + h_idx)][0]
        b[h_idx] = (acc[0] * inv_lead, acc[1] * inv_lead)

    x_pows = [(Fraction(1), Fraction(0))]
    for _ in range(q // 2 + 1):
        x_pows.append(qsqrt2_mul(x_pows[-1], x_val))
    twice_vals = {}
    for h_idx in range(1, q):
        k = h_idx // 2
        delta = h_idx & 1
        denom = x_pows[k]
        if delta == 1:
            denom = qsqrt2_mul(denom, y_val)
        fk = Fraction(math.factorial(k))
        scaled = (b[h_idx][0] * fk, b[h_idx][1] * fk)
        r_kd = qsqrt2_mul(scaled, qsqrt2_inv(denom))
        diff = (r_kd[0] - 1, r_kd[1])
        twice_vals[(k, delta)] = qsqrt2_twice_val(diff)
    return twice_vals


def true_top_quad_coeff(i_idx, j_idx):
    if i_idx == j_idx:
        return 2 * (2 * i_idx - 1) * (i_idx + 1)
    return 2 * (4 * i_idx * j_idx + i_idx + j_idx - 2)


def elim_homogeneous_block_leads(rows_dict, ordered_mons):
    col_map = {m: idx for idx, m in enumerate(ordered_mons)}
    pivots = {}
    for r_dict in rows_dict:
        cur = {}
        for m, val in r_dict.items():
            if val != 0:
                cur[col_map[m]] = val
        while cur:
            lead_c = min(cur)
            lead_v = cur[lead_c]
            if lead_c not in pivots:
                g = 0
                for v in cur.values():
                    g = math.gcd(g, abs(v))
                if lead_v < 0:
                    g = -g
                pivots[lead_c] = {c: v // g for c, v in cur.items()}
                break
            piv_row = pivots[lead_c]
            piv_v = piv_row[lead_c]
            g_mul = math.gcd(abs(lead_v), abs(piv_v))
            f_cur = piv_v // g_mul
            f_piv = lead_v // g_mul
            nxt = {}
            all_cols = set(cur.keys()) | set(piv_row.keys())
            for c in all_cols:
                if c == lead_c:
                    continue
                nv = cur.get(c, 0) * f_cur - piv_row.get(c, 0) * f_piv
                if nv != 0:
                    nxt[c] = nv
            if nxt:
                rg = 0
                for v in nxt.values():
                    rg = math.gcd(rg, abs(v))
                if rg > 1:
                    nxt = {c: v // rg for c, v in nxt.items()}
            cur = nxt
    return [ordered_mons[c] for c in sorted(pivots.keys())]


def count_surviving_monomials_dp(n_vars, bad_triples, bad_quads):
    bad3 = set(bad_triples)
    bad4 = set(bad_quads)
    dp = {(0, ()): 1}
    for nxt in range(n_vars):
        updates = []
        for (deg, tail), cnt in dp.items():
            if tail and nxt - tail[-1] <= 1:
                continue
            bad = False
            if len(tail) >= 2:
                for a, b in itertools.combinations(tail, 2):
                    if (a, b, nxt) in bad3:
                        bad = True
                        break
            if not bad and len(tail) == 3:
                if (tail[0], tail[1], tail[2], nxt) in bad4:
                    bad = True
            if not bad:
                updates.append(((deg + 1, (tail + (nxt,))[-3:]), cnt))
        for key, cnt in updates:
            dp[key] = dp.get(key, 0) + cnt

    deg_hist = [0] * (n_vars + 1)
    for (deg, _), cnt in dp.items():
        deg_hist[deg] += cnt
    while len(deg_hist) > 1 and deg_hist[-1] == 0:
        deg_hist.pop()
    return deg_hist


def run_true_top_elimination(q, max_layer):
    n_vars = q - 2
    quad_rows = []
    for s_sh in range(2 * n_vars - 1):
        row = {}
        u_min = max(0, s_sh - (n_vars - 1))
        u_max = s_sh // 2
        for u in range(u_min, u_max + 1):
            v = s_sh - u
            row[(u, v)] = true_top_quad_coeff(q + u, q + v)
        quad_rows.append((s_sh, row))

    cub_blocks = {}
    for s_sh, qrow in quad_rows:
        for w in range(n_vars):
            w_tot = s_sh + w
            d = {}
            for (u, v), val in qrow.items():
                mon = tuple(sorted((u, v, w)))
                d[mon] = d.get(mon, 0) + val
            cub_blocks.setdefault(w_tot, []).append(d)

    cub_mons_by_w = {}
    for mon in itertools.combinations_with_replacement(range(n_vars), 3):
        cub_mons_by_w.setdefault(sum(mon), []).append(mon)

    def mon_sort_key(mon):
        sq = sum((q + u) * (q + u) for u in mon)
        return (sq, mon)

    cub_rank = 0
    cub_leads = []
    for w_tot, rows in sorted(cub_blocks.items()):
        mons = sorted(cub_mons_by_w[w_tot], key=mon_sort_key)
        leads = elim_homogeneous_block_leads(rows, mons)
        cub_rank += len(leads)
        cub_leads.extend(leads)

    def is_quad_forbidden(mon):
        for idx in range(len(mon) - 1):
            if mon[idx + 1] - mon[idx] <= 1:
                return True
        return False

    new_triples = sorted([m for m in cub_leads if not is_quad_forbidden(m)])
    if max_layer == 3:
        hist3 = count_surviving_monomials_dp(n_vars, new_triples, [])
        return {
            "cub_rank": cub_rank,
            "new_triples": new_triples,
            "hist": hist3,
            "total": sum(hist3),
        }

    quart_blocks = {}
    deg2_pairs = list(itertools.combinations_with_replacement(range(n_vars), 2))
    for s_sh, qrow in quad_rows:
        for a, b in deg2_pairs:
            w_tot = s_sh + a + b
            d = {}
            for (u, v), val in qrow.items():
                mon = tuple(sorted((u, v, a, b)))
                d[mon] = d.get(mon, 0) + val
            quart_blocks.setdefault(w_tot, []).append(d)

    quart_mons_by_w = {}
    for mon in itertools.combinations_with_replacement(range(n_vars), 4):
        quart_mons_by_w.setdefault(sum(mon), []).append(mon)

    quart_rank = 0
    quart_leads = []
    for w_tot, rows in sorted(quart_blocks.items()):
        mons = sorted(quart_mons_by_w[w_tot], key=mon_sort_key)
        leads = elim_homogeneous_block_leads(rows, mons)
        quart_rank += len(leads)
        quart_leads.extend(leads)

    triple_set = set(new_triples)

    def is_prev_forbidden4(mon):
        if is_quad_forbidden(mon):
            return True
        for sub in itertools.combinations(mon, 3):
            if sub in triple_set:
                return True
        return False

    new_quads = sorted([m for m in quart_leads if not is_prev_forbidden4(m)])
    hist4 = count_surviving_monomials_dp(n_vars, new_triples, new_quads)
    return {
        "cub_rank": cub_rank,
        "new_triples": new_triples,
        "quart_rank": quart_rank,
        "new_quads": new_quads,
        "hist": hist4,
        "total": sum(hist4),
    }


def f2_poly_add(a, b):
    out = dict(a)
    for k, v in b.items():
        nv = (out.get(k, 0) + v) & 1
        if nv:
            out[k] = 1
        elif k in out:
            del out[k]
    return out


def f2_poly_mul(a, b):
    out = {}
    for (i1, j1), v1 in a.items():
        if not (v1 & 1):
            continue
        for (i2, j2), v2 in b.items():
            if not (v2 & 1):
                continue
            key = (i1 + i2, j1 + j2)
            nv = (out.get(key, 0) + 1) & 1
            if nv:
                out[key] = 1
            elif key in out:
                del out[key]
    return out


def f2_poly_dx(a):
    out = {}
    for (i, j), v in a.items():
        if (v & 1) and (i & 1):
            out[(i - 1, j)] = 1
    return out


def f2_poly_dy(a):
    out = {}
    for (i, j), v in a.items():
        if (v & 1) and (j & 1):
            out[(i, j - 1)] = 1
    return out


def f2_jacobian_det(f_poly, g_poly):
    fx = f2_poly_dx(f_poly)
    fy = f2_poly_dy(f_poly)
    gx = f2_poly_dx(g_poly)
    gy = f2_poly_dy(g_poly)
    return f2_poly_add(f2_poly_mul(fx, gy), f2_poly_mul(fy, gx))


def f2_cartier_exterior_d(f_poly, g_poly):
    """Compute d(C(f dg - x dy)) in Omega^2_{F_2[x,y]} as coeff of dx^dy."""
    p_dx = f2_poly_mul(f_poly, f2_poly_dx(g_poly))
    p_dy = f2_poly_add(f2_poly_mul(f_poly, f2_poly_dy(g_poly)), {(1, 0): 1})
    c_dx = {}
    for (a, b), v in p_dx.items():
        if (v & 1) and (a & 1) == 1 and (b & 1) == 0:
            c_dx[((a - 1) // 2, b // 2)] = 1
    c_dy = {}
    for (a, b), v in p_dy.items():
        if (v & 1) and (a & 1) == 0 and (b & 1) == 1:
            c_dy[(a // 2, (b - 1) // 2)] = 1
    return f2_poly_add(f2_poly_dx(c_dy), f2_poly_dy(c_dx))


def qb_poly_trim(p):
    out = list(p)
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def qb_poly_mul(a, b):
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            out[i + j] += ai * bj
    return qb_poly_trim(out)


def qb_poly_divisible_4b2_3(p):
    rem = [Fraction(x) for x in p]
    while len(rem) >= 3:
        top = rem.pop()
        deg = len(rem)
        if top != 0:
            rem[deg - 2] += top * Fraction(3, 4)
    rem = qb_poly_trim(rem)
    return len(rem) == 1 and rem[0] == 0


def solve_linear_low_block_qb(max_deg):
    p = [[Fraction(-1)]]
    y1 = [Fraction(0), Fraction(1)]
    for n in range(1, max_deg + 1):
        rhs = [Fraction(3 if n == 1 else 0)]

        def add_poly(dst, src, scale):
            while len(dst) < len(src):
                dst.append(Fraction(0))
            for idx, v in enumerate(src):
                dst[idx] += v * scale

        for t in range(1, n):
            add_poly(rhs, qb_poly_mul(p[t], p[n - t]), Fraction(n - 1))
        add_poly(rhs, qb_poly_mul(y1, p[n - 1]), Fraction(6))
        if n == 2:
            add_poly(rhs, [Fraction(0), Fraction(0), Fraction(1)], Fraction(-3))
        if n == 1:
            add_poly(rhs, y1, Fraction(3))
        inv = Fraction(1, 2 * n - 1)
        p.append(qb_poly_trim([x * inv for x in rhs]))
    return p


# ============================================================================
# TARGET B (hajos_8cut) PRODUCTION MATHEMATICAL KERNELS
# ============================================================================

def all_perfect_matchings(labels):
    if not labels:
        return [()]
    first = labels[0]
    rest = labels[1:]
    out = []
    for idx, partner in enumerate(rest):
        rem = rest[:idx] + rest[idx + 1 :]
        pair = (first, partner) if first < partner else (partner, first)
        for sub in all_perfect_matchings(rem):
            out.append((pair,) + sub)
    return out


def pairs_to_partner_tuple(n_labels, pairs):
    arr = [-1] * n_labels
    for u, v in pairs:
        arr[u] = v
        arr[v] = u
    return tuple(arr)


def count_alt_cycles(m1, m2):
    n_labels = len(m1)
    vis = [False] * n_labels
    cyc = 0
    for start in range(n_labels):
        if vis[start]:
            continue
        cyc += 1
        cur = start
        turn = 0
        while not vis[cur]:
            vis[cur] = True
            cur = m1[cur] if turn == 0 else m2[cur]
            turn ^= 1
    return cyc


def common_partner_matching(d_match, t_match):
    """Constructive smoothing induction from hajos_8cut Section 1."""
    active = [i for i, v in enumerate(d_match) if v != -1]
    n_act = len(active)
    require(n_act >= 2 and (n_act & 1) == 0, "invalid active label count")
    if n_act == 2:
        out = [-1] * len(d_match)
        u, v = active[0], active[1]
        out[u] = v
        out[v] = u
        return tuple(out)
    x = active[0]
    dx = d_match[x]
    tx = t_match[x]
    y = -1
    for cand in active[1:]:
        if cand != dx and cand != tx:
            y = cand
            break
    require(y != -1, "no valid y in common_partner_matching")
    dy = d_match[y]
    ty = t_match[y]
    d_sub = list(d_match)
    t_sub = list(t_match)
    d_sub[x] = -1
    d_sub[y] = -1
    d_sub[dx] = dy
    d_sub[dy] = dx
    t_sub[x] = -1
    t_sub[y] = -1
    t_sub[tx] = ty
    t_sub[ty] = tx
    j_sub = list(common_partner_matching(d_sub, t_sub))
    j_sub[x] = y
    j_sub[y] = x
    return tuple(j_sub)


def forest_pos_to_f_matching(pos_tuple):
    n_labels = len(pos_tuple)
    by_v = {}
    for lbl, phys in enumerate(pos_tuple):
        by_v.setdefault(phys, []).append(lbl)
    f_arr = [-1] * n_labels
    for lbls in by_v.values():
        require(len(lbls) <= 2, "linear forest vertex degree > 2")
        if len(lbls) == 2:
            a, b = lbls
            f_arr[a] = b
            f_arr[b] = a
    return tuple(f_arr)


def single_shore_valid_matchings(pos_tuple):
    n_labels = len(pos_tuple)
    m_base = tuple(i ^ 1 for i in range(n_labels))
    f_part = forest_pos_to_f_matching(pos_tuple)
    free = [i for i in range(n_labels) if f_part[i] == -1]
    out = []
    for sub in all_perfect_matchings(free):
        r_arr = list(f_part)
        for u, v in sub:
            r_arr[u] = v
            r_arr[v] = u
        r_tup = tuple(r_arr)
        if count_alt_cycles(m_base, r_tup) == 1:
            out.append(r_tup)
    return out


def theorem_a_k_star(f_left, f_right):
    """Exact optimal single-Hamilton cross-cycle formula k_* = z + b."""
    n_labels = len(f_left)
    vis = [False] * n_labels
    z_closed = 0
    has_mixed = False
    for start in range(n_labels):
        if vis[start]:
            continue
        deg_l = 1 if f_left[start] != -1 else 0
        deg_r = 1 if f_right[start] != -1 else 0
        if deg_l == 0 and deg_r == 0:
            vis[start] = True
            has_mixed = True
            continue
        if deg_l == 1 and deg_r == 1:
            continue
        start_miss_l = (deg_l == 0)
        cur = start
        use_left = not start_miss_l
        while True:
            vis[cur] = True
            nxt = f_left[cur] if use_left else f_right[cur]
            if nxt == -1:
                end_miss_l = use_left
                if start_miss_l != end_miss_l:
                    has_mixed = True
                break
            cur = nxt
            use_left = not use_left

    for start in range(n_labels):
        if not vis[start]:
            z_closed += 1
            cur = start
            use_left = True
            while not vis[cur]:
                vis[cur] = True
                cur = f_left[cur] if use_left else f_right[cur]
                use_left = not use_left

    b_open = 1 if has_mixed else 2
    return z_closed + b_open


def theorem_a_construct_shore_matchings(f_left, f_right, cross_perm):
    """Constructive 2-step realization attaining k_* = z + b on pulled-back labels."""
    n_labels = len(f_left)
    m_left = tuple(i ^ 1 for i in range(n_labels))
    inv_p = [0] * n_labels
    for i, ri in enumerate(cross_perm):
        inv_p[ri] = i
    m_right_pb = tuple(inv_p[cross_perm[i] ^ 1] for i in range(n_labels))
    f_right_pb = tuple(
        -1 if f_right[cross_perm[i]] == -1 else inv_p[f_right[cross_perm[i]]]
        for i in range(n_labels)
    )

    free_r = [i for i in range(n_labels) if f_right_pb[i] == -1]
    d_r = [-1] * n_labels
    for u in free_r:
        if d_r[u] != -1:
            continue
        cur = m_right_pb[u]
        while f_right_pb[cur] != -1:
            cur = m_right_pb[f_right_pb[cur]]
        d_r[u] = cur
        d_r[cur] = u

    t_r = [-1] * n_labels
    for u in free_r:
        if t_r[u] != -1:
            continue
        cur = u
        ok_rr = False
        while True:
            nxt_l = f_left[cur]
            if nxt_l == -1:
                break
            nxt_r = f_right_pb[nxt_l]
            if nxt_r == -1:
                ok_rr = True
                end_v = nxt_l
                break
            cur = nxt_r
        if ok_rr:
            t_r[u] = end_v
            t_r[end_v] = u

    rem_r = [u for u in free_r if t_r[u] == -1]
    for idx in range(0, len(rem_r), 2):
        a, b = rem_r[idx], rem_r[idx + 1]
        t_r[a] = b
        t_r[b] = a

    j_r = common_partner_matching(d_r, t_r)
    s_right = [f_right_pb[i] if f_right_pb[i] != -1 else j_r[i] for i in range(n_labels)]

    free_l = [i for i in range(n_labels) if f_left[i] == -1]
    d_l = [-1] * n_labels
    t_l = [-1] * n_labels
    for u in free_l:
        if d_l[u] == -1:
            cur = m_left[u]
            while f_left[cur] != -1:
                cur = m_left[f_left[cur]]
            d_l[u] = cur
            d_l[cur] = u
        if t_l[u] == -1:
            cur = s_right[u]
            while f_left[cur] != -1:
                cur = s_right[f_left[cur]]
            t_l[u] = cur
            t_l[cur] = u

    j_l = common_partner_matching(d_l, t_l)
    r_left = tuple(f_left[i] if f_left[i] != -1 else j_l[i] for i in range(n_labels))
    return r_left, tuple(s_right)


def walecki_cycles(m):
    """Walecki Hamilton cycle decomposition of K_{2m+1}; vertex 2m represents infinity."""
    inf_v = 2 * m
    mod_n = 2 * m
    cycles = []
    for c in range(m):
        cyc = [inf_v, c]
        for step in range(1, m):
            cyc.append((c - step) % mod_n)
            cyc.append((c + step) % mod_n)
        cyc.append((c - m) % mod_n)
        cycles.append(tuple(cyc))
    return cycles


def analytic_window06_color_pos(u, v):
    require(0 <= u <= 6 and 0 <= v <= 6 and u != v, "outside 0..6 window")
    color = (u + v + 1) // 2

    def pos_of(x):
        if x >= color:
            return 2 * (x - color)
        return 2 * (color - x) - 1

    return color, pos_of(u), pos_of(v)


def extract_p5_signatures_from_walecki(m):
    cycles = walecki_cycles(m)
    edge_lookup = {}
    cyc_len = 2 * m + 1
    for c, cyc in enumerate(cycles):
        pos_map = {v: idx for idx, v in enumerate(cyc)}
        for idx in range(cyc_len):
            u = cyc[idx]
            w = cyc[(idx + 1) % cyc_len]
            key = (u, w) if u < w else (w, u)
            require(key not in edge_lookup, "duplicate edge in Walecki decomposition")
            edge_lookup[key] = c, pos_map

    m_base = tuple(i ^ 1 for i in range(8))
    sig_witness = {}
    for verts in itertools.permutations(range(7), 5):
        half_phys = (
            verts[0], verts[1], verts[1], verts[2],
            verts[2], verts[3], verts[3], verts[4],
        )
        by_color = {}
        for e_idx in range(4):
            u = verts[e_idx]
            w = verts[e_idx + 1]
            key = (u, w) if u < w else (w, u)
            c, _ = edge_lookup[key]
            by_color.setdefault(c, []).append((e_idx, 2 * e_idx, 2 * e_idx + 1))

        p_sig = [-1] * 8
        for c, items in by_color.items():
            cyc = cycles[c]
            pos_map = {v: idx for idx, v in enumerate(cyc)}
            oriented = []
            for _, h0, h1 in items:
                p0 = pos_map[half_phys[h0]]
                p1 = pos_map[half_phys[h1]]
                diff = (p1 - p0) % cyc_len
                if diff == 1:
                    oriented.append((p0, h0, p1, h1))
                elif diff == cyc_len - 1:
                    oriented.append((p1, h1, p0, h0))
                else:
                    raise CheckError("deleted edge not adjacent on Walecki cycle")
            oriented.sort(key=lambda t: t[0])
            k_cut = len(oriented)
            for idx in range(k_cut):
                _, _, _, end_lbl = oriented[idx]
                _, next_start_lbl, _, _ = oriented[(idx + 1) % k_cut]
                p_sig[end_lbl] = next_start_lbl
                p_sig[next_start_lbl] = end_lbl

        p_tup = tuple(p_sig)
        a_aff = len(by_color)
        require(count_alt_cycles(m_base, p_tup) == a_aff, "a != alt_cycles(M u P)")
        if p_tup not in sig_witness:
            sig_witness[p_tup] = (verts, a_aff)
    return sig_witness


def extract_shore_segments_for_embedding(m, verts):
    cycles = walecki_cycles(m)
    cyc_len = 2 * m + 1
    half_phys = (
        verts[0], verts[1], verts[1], verts[2],
        verts[2], verts[3], verts[3], verts[4],
    )
    edge_color = {}
    for c, cyc in enumerate(cycles):
        for idx in range(cyc_len):
            u, w = cyc[idx], cyc[(idx + 1) % cyc_len]
            edge_color[(u, w) if u < w else (w, u)] = c

    by_color = {}
    for e_idx in range(4):
        u, w = verts[e_idx], verts[e_idx + 1]
        c = edge_color[(u, w) if u < w else (w, u)]
        by_color.setdefault(c, []).append((2 * e_idx, 2 * e_idx + 1))

    untouched = [list(cycles[c]) for c in range(m) if c not in by_color]
    seg_by_pair = {}
    for c, items in by_color.items():
        cyc = cycles[c]
        pos_map = {v: idx for idx, v in enumerate(cyc)}
        oriented = []
        for h0, h1 in items:
            p0, p1 = pos_map[half_phys[h0]], pos_map[half_phys[h1]]
            if (p1 - p0) % cyc_len == 1:
                oriented.append((p0, h0, p1, h1))
            else:
                oriented.append((p1, h1, p0, h0))
        oriented.sort(key=lambda t: t[0])
        k_cut = len(oriented)
        for idx in range(k_cut):
            _, _, p_end, lbl_end = oriented[idx]
            p_nxt, lbl_nxt, _, _ = oriented[(idx + 1) % k_cut]
            path = []
            cur = p_end
            while True:
                path.append(cyc[cur])
                if cur == p_nxt:
                    break
                cur = (cur + 1) % cyc_len
            seg_by_pair[(lbl_end, lbl_nxt)] = path
            seg_by_pair[(lbl_nxt, lbl_end)] = list(reversed(path))
    return untouched, seg_by_pair


def decompose_glued_k_p5(m_left, m_right, cross_perm, sig_witness):
    """Build actual vertex cycles for K_{2m_L+1} + K_{2m_R+1} glued along cross_perm."""
    best_sum = -1
    best_pair = None
    for p_sig, (verts_l, a_l) in sig_witness.items():
        q_arr = [0] * 8
        for i in range(8):
            q_arr[cross_perm[i]] = cross_perm[p_sig[i]]
        q_sig = tuple(q_arr)
        if q_sig in sig_witness:
            verts_r, a_r = sig_witness[q_sig]
            if a_l + a_r > best_sum:
                best_sum = a_l + a_r
                best_pair = (p_sig, verts_l, q_sig, verts_r)

    require(best_pair is not None and best_sum >= 4, "no valid Walecki signature pair")
    p_sig, verts_l, _, verts_r = best_pair
    off_r = 2 * m_left + 1
    unt_l, seg_l = extract_shore_segments_for_embedding(m_left, verts_l)
    unt_r, seg_r = extract_shore_segments_for_embedding(m_right, verts_r)

    all_cycles = [list(c) for c in unt_l]
    for c in unt_r:
        all_cycles.append([v + off_r for v in c])

    used_lbl = [False] * 8
    for i in range(8):
        if used_lbl[i]:
            continue
        j = p_sig[i]
        used_lbl[i] = True
        used_lbl[j] = True
        ri = cross_perm[i]
        rj = cross_perm[j]
        path_l = seg_l[(i, j)]
        path_r = [v + off_r for v in seg_r[(rj, ri)]]
        all_cycles.append(path_l + path_r)

    return best_sum, verts_l, verts_r, all_cycles


def bag_tree_unique_path(n_bags, bridges, b_start, b_end):
    if b_start == b_end:
        return []
    adj = [[] for _ in range(n_bags)]
    for b_idx, (u_bag, u_v, w_bag, w_v) in enumerate(bridges):
        adj[u_bag].append((w_bag, b_idx, u_v, w_v))
        adj[w_bag].append((u_bag, b_idx, w_v, u_v))
    prev = {b_start: None}
    q = deque([b_start])
    while q:
        cur = q.popleft()
        if cur == b_end:
            break
        for nxt, b_idx, exit_v, enter_v in adj[cur]:
            if nxt not in prev:
                prev[nxt] = (cur, b_idx, exit_v, enter_v)
                q.append(nxt)
    require(b_end in prev, "bag graph not connected")
    steps = []
    cur = b_end
    while prev[cur] is not None:
        p_bag, b_idx, exit_v, enter_v = prev[cur]
        steps.append((p_bag, b_idx, exit_v, cur, enter_v))
        cur = p_bag
    steps.reverse()
    return steps


def bag_tree_routability_criterion(sizes, bridges, ports, pairs):
    """Necessary and sufficient criterion from hajos_8cut Section 3."""
    n_bags = len(sizes)
    bridge_load = [0] * len(bridges)
    bag_segs = [[] for _ in range(n_bags)]

    for p0, p1, cyc_id in pairs:
        b0, v0 = ports[p0]
        b1, v1 = ports[p1]
        steps = bag_tree_unique_path(n_bags, bridges, b0, b1)
        if not steps:
            bag_segs[b0].append((v0, v1, cyc_id))
            continue
        cur_v = v0
        for p_bag, b_idx, exit_v, _, enter_v in steps:
            bridge_load[b_idx] += 1
            if bridge_load[b_idx] > 1:
                return False, None
            bag_segs[p_bag].append((cur_v, exit_v, cyc_id))
            cur_v = enter_v
        bag_segs[b1].append((cur_v, v1, cyc_id))

    for b_idx in range(n_bags):
        used_by_cyc = {}
        for u_v, w_v, cyc_id in bag_segs[b_idx]:
            pts = (u_v,) if u_v == w_v else (u_v, w_v)
            seen = used_by_cyc.setdefault(cyc_id, set())
            for pt in pts:
                if pt in seen:
                    return False, None
                seen.add(pt)
    return True, bag_segs


def bag_tree_route_constructive(sizes, bridges, ports, pairs):
    ok, _ = bag_tree_routability_criterion(sizes, bridges, ports, pairs)
    if not ok:
        return None
    n_bags = len(sizes)
    forced_pts = [set() for _ in range(n_bags)]
    proj_records = []
    for p0, p1, cyc_id in pairs:
        b0, v0 = ports[p0]
        b1, v1 = ports[p1]
        steps = bag_tree_unique_path(n_bags, bridges, b0, b1)
        segs = []
        if not steps:
            segs.append((b0, v0, v1, -1))
            forced_pts[b0].add(v0)
            forced_pts[b0].add(v1)
        else:
            cur_v = v0
            for p_bag, b_idx, exit_v, _, enter_v in steps:
                segs.append((p_bag, cur_v, exit_v, b_idx))
                forced_pts[p_bag].add(cur_v)
                forced_pts[p_bag].add(exit_v)
                cur_v = enter_v
            segs.append((b1, cur_v, v1, -1))
            forced_pts[b1].add(cur_v)
            forced_pts[b1].add(v1)
        proj_records.append((cyc_id, segs))

    free_pool = [
        [v for v in range(sizes[b]) if v not in forced_pts[b]]
        for b in range(n_bags)
    ]
    used_direct = [set() for _ in range(n_bags)]
    offsets = [0]
    for sz in sizes[:-1]:
        offsets.append(offsets[-1] + sz)

    routed_paths = []
    for _, segs in proj_records:
        full_path = []
        for b_idx, u_v, w_v, bridge_after in segs:
            off = offsets[b_idx]
            if u_v == w_v:
                local = [off + u_v]
            else:
                key = (u_v, w_v) if u_v < w_v else (w_v, u_v)
                if key not in used_direct[b_idx]:
                    used_direct[b_idx].add(key)
                    local = [off + u_v, off + w_v]
                else:
                    require(len(free_pool[b_idx]) > 0, "ran out of relays in bag")
                    relay = free_pool[b_idx].pop()
                    local = [off + u_v, off + relay, off + w_v]
            if not full_path:
                full_path.extend(local)
            else:
                require(full_path[-1] == local[0], "discontinuous bridge stitch")
                full_path.extend(local[1:])
            if bridge_after != -1:
                ub, uv, wb, wv = bridges[bridge_after]
                if ub == b_idx and uv == w_v:
                    full_path.append(offsets[wb] + wv)
                else:
                    full_path.append(offsets[ub] + uv)
        routed_paths.append(full_path)
    return routed_paths


def two_cap_combined_cycles(d_a, d_b, h, k_comp):
    return d_a + d_b - 2 * h + k_comp


def hajos_budget(n_order):
    return (n_order - 1) // 2


def star_shore_expand_cycles(h, outer_n, outer_cap_cycles):
    """Replace outer cap apex (vertex outer_n) with unique paths in 2h-vertex star."""
    apex = outer_n
    center = outer_n + 2 * h - 1
    expanded = []
    for cyc in outer_cap_cycles:
        if apex not in cyc:
            expanded.append(list(cyc))
            continue
        idx = cyc.index(apex)
        rot = cyc[idx:] + cyc[:idx]
        u_out = rot[1]
        v_out = rot[-1]
        u_star = outer_n + u_out
        v_star = outer_n + v_out
        if v_star == center or u_star == center:
            star_seg = [v_star, u_star]
        else:
            star_seg = [v_star, center, u_star]
        expanded.append(star_seg + list(rot[1:]))
    return expanded


def build_frozen_cap_obstacle(h):
    """Minimal frozen-cap counterexample on n = 4h vertices, m = 5h - 1 edges."""
    n_tot = 4 * h
    center_l = 2 * h - 1
    edges = []
    for leaf in range(2 * h - 1):
        edges.append((leaf, center_l))
    off = 2 * h
    edges.append((off + 0, off + 2))
    edges.append((off + 1, off + 3))
    for i in range(4, 2 * h, 2):
        edges.append((off + i, off + i + 1))
    for i in range(2 * h):
        edges.append((i, off + i))

    p_frozen = tuple(i ^ 1 for i in range(2 * h))
    q_list = [0] * (2 * h)
    q_list[0], q_list[2] = 2, 0
    q_list[1], q_list[3] = 3, 1
    for i in range(4, 2 * h, 2):
        q_list[i], q_list[i + 1] = i + 1, i
    q_frozen = tuple(q_list)
    return n_tot, edges, center_l, p_frozen, q_frozen


def gf2_aug_rank_consistent(row_masks, rhs_bits):
    """64-bit single-integer F_2 incremental augmented-rank consistency check."""
    basis = {}
    for mask, rhs in zip(row_masks, rhs_bits):
        cur = (mask << 1) | (rhs & 1)
        while cur > 1:
            top_bit = cur.bit_length() - 1
            if top_bit not in basis:
                basis[top_bit] = cur
                cur = 0
                break
            cur ^= basis[top_bit]
        if cur == 1:
            return False
    return True


def exact_5vertex_eulerian_min_cycles():
    all_pairs = list(itertools.combinations(range(5), 2))
    pair_idx = {e: idx for idx, e in enumerate(all_pairs)}
    cycle_masks = set()
    for length in (3, 4, 5):
        for comb in itertools.combinations(range(5), length):
            first = comb[0]
            for perm in itertools.permutations(comb[1:]):
                seq = (first,) + perm
                m = 0
                for idx in range(length):
                    u, v = seq[idx], seq[(idx + 1) % length]
                    e = (u, v) if u < v else (v, u)
                    m |= 1 << pair_idx[e]
                cycle_masks.add(m)
    cyc_list = sorted(cycle_masks)

    base_pairs = [e for e in all_pairs if 4 not in e]
    euler_masks = []
    for bits in range(1 << 6):
        deg = [0] * 5
        g_mask = 0
        for idx, (u, v) in enumerate(base_pairs):
            if (bits >> idx) & 1:
                g_mask |= 1 << pair_idx[(u, v)]
                deg[u] ^= 1
                deg[v] ^= 1
        for u in range(4):
            if deg[u] == 1:
                g_mask |= 1 << pair_idx[(u, 4)]
                deg[u] ^= 1
                deg[4] ^= 1
        require(all(d == 0 for d in deg), "5-vertex completion not Eulerian")
        euler_masks.append(g_mask)

    dist = {0: 0}
    q = deque([0])
    while q:
        cur = q.popleft()
        d_cur = dist[cur]
        for cm in cyc_list:
            if (cur & cm) == 0:
                nxt = cur | cm
                if nxt not in dist:
                    dist[nxt] = d_cur + 1
                    q.append(nxt)
    return [dist[gm] for gm in euler_masks]


# ============================================================================
# VERIFICATION SUITES (CALLED BOTH IN MAIN RUN AND BY MUTATION HARNESS)
# ============================================================================

def verify_target_a_s1_s2():
    p_test = [Fraction(-1), Fraction(3), Fraction(-5, 2), Fraction(7, 3)]
    y_test = [Fraction(0), Fraction(0), Fraction(11, 5), Fraction(-4, 7)]
    lhs = ggv_lhs_poly(p_test, y_test)
    diff = ggv_ug_diff_poly(p_test, y_test)
    require(lhs == diff, "3U(U-1)-2PG-3t != GGV LHS")

    c_seq = compute_c_series(180)
    require(c_seq[0] == -1 and c_seq[1] == 3 and c_seq[2] == 3, "bad C_0..C_2")
    require(c_seq[3] == Fraction(36, 5), "bad C_3")

    for q in (8, 12):
        max_d = 3 * q - 1
        y0 = [Fraction(0)] * (max_d + 1)
        p0 = solve_p_formal(y0, max_d)
        require(p0 == c_seq[: max_d + 1], "C_n mismatch vs formal solver")
        eps = Fraction(1, 1)
        for i, j in ((q, q), (q, q + 1), (q + 1, q + 3)):
            yi = [Fraction(0)] * (max_d + 1)
            yi[i] = eps
            pi = solve_p_formal(yi, max_d)
            ai = compute_a_shifts(i, max_d - i, c_seq)
            hi = compute_h_shifts(i, i, max_d - 2 * i, c_seq)
            for n in range(max_d + 1):
                exp_v = c_seq[n]
                if n >= i:
                    exp_v += ai[n - i]
                if n >= 2 * i:
                    exp_v += hi[n - 2 * i]
                require(pi[n] == exp_v, "single-mode P(Y) polarization mismatch")
            if i != j:
                yj = [Fraction(0)] * (max_d + 1)
                yj[j] = eps
                pij = solve_p_formal(
                    [yi[t] + yj[t] for t in range(max_d + 1)], max_d
                )
                pj = solve_p_formal(yj, max_d)
                hij = compute_h_shifts(i, j, max_d - i - j, c_seq)
                for n in range(i + j, max_d + 1):
                    cross = pij[n] - pi[n] - pj[n] + c_seq[n]
                    require(cross == hij[n - i - j], "cross H_{ij}(u) mismatch")

    for i in range(1, 35):
        ai = compute_a_shifts(i, 20, c_seq)
        require(ai[0] == Fraction(-3, 2 * i - 1), "A_i(0) closed form mismatch")
        for u in range(1, 21):
            require(v2_frac(ai[u]) >= 1, "A_i(u>0) not in (2)")
            if ((i + u) & 1) == 0:
                require(v2_frac(ai[u]) >= 2, "even-output A_i(u>0) not in (4)")
            if (i & 1) == 1:
                half_v = v2_frac(ai[u] * Fraction(1, 2))
                is_pow2 = u >= 2 and (u & (u - 1)) == 0
                require((half_v == 0) == is_pow2, "dyadic A_i(u)/2 mod 2 mismatch")
        for j in range(i, 28):
            hij = compute_h_shifts(i, j, 8, c_seq)
            require(hij[0] == h0_closed_form(i, j), "h_{ij} closed form mismatch")
            for u in range(1, 9):
                require(v2_frac(hij[u]) >= 2, "H_{ij}(u>0) not in (4)")

    for m in (3, 5, 7, 9):
        for e in (2, 3, 4, 5):
            n_pow = 1 << e
            q = m * n_pow
            for k in range(2, q // 2):
                d_val = denom_d_value(q, k)
                w_val = v2_int(d_val)
                if (k - 1) % n_pow != 0:
                    require(
                        w_val == v2_int(k - 1) and w_val < e,
                        "off-lattice w != v2(k-1)",
                    )
                else:
                    s = (k - 1) // n_pow
                    cs = resonance_cs_formula(m, e, s)
                    require(w_val == e + cs, "on-lattice w != e + c_s")
    return c_seq


def verify_target_a_s3(c_seq):
    for e in range(2, 7):
        n_pow = 1 << e
        q = 7 * n_pow
        require(
            [resonance_cs_formula(7, e, s) for s in (1, 2, 3)] == [2, 0, 1],
            "m=7 c_s != [2,0,1]",
        )
        half_c = math.comb(n_pow, n_pow // 2) // 2
        require(half_c % 4 == 3, "central binomial / 2 != 3 mod 4")
        for u in range(1, n_pow):
            if u not in (1, n_pow - 1, n_pow // 2):
                require(math.comb(n_pow, u) % 4 == 0, "inner binom(N,u) not 0 mod 4")

        diag_ratio = (2 * h0_closed_form(q + n_pow, q + n_pow)) / h0_closed_form(
            q, q + 2 * n_pow
        )
        require(mod_2adic(diag_ratio, 4) == 1, "k=N diag ratio != 1 mod 4")
        for u in range(n_pow + 1):
            i_idx = q + 2 * u
            j_idx = q + 2 * (n_pow - u) + 1
            odd_ratio = h0_closed_form(i_idx, j_idx) * Fraction(1, 2)
            require(mod_2adic(odd_ratio, 4) == 1, "k=N odd h_{ij}/2 != 1 mod 4")

        end_oo = h0_closed_form(q + 1, q + 2 * n_pow + 1) * Fraction(1, 8)
        mid_oo = h0_closed_form(q + n_pow + 1, q + n_pow + 1) * Fraction(1, 4)
        require(mod_2adic(end_oo, 4) == 3, "k=N+1 odd-odd endpoint != 3 mod 4")
        require(mod_2adic(mid_oo, 4) == 3, "k=N+1 odd-odd midpoint != 3 mod 4")
        require(
            (mod_2adic(end_oo, 4) + mod_2adic(mid_oo, 4) * (half_c % 4)) % 4 == 0,
            "k=N+1 odd-odd group != 0 mod 4",
        )

        h1_a = compute_h_shifts(q + 2 * n_pow, q + 1, 1, c_seq)[1] * Fraction(1, 4)
        h1_b = compute_h_shifts(q, q + 2 * n_pow + 1, 1, c_seq)[1] * Fraction(1, 4)
        h1_m = compute_h_shifts(q + n_pow, q + n_pow + 1, 1, c_seq)[1] * Fraction(1, 4)
        u_a = mod_2adic(h1_a, 4)
        require(
            u_a in (1, 3) and u_a == mod_2adic(h1_b, 4) and u_a == mod_2adic(h1_m, 4),
            "k=N+1 1-step odd-even units not equal mod 4",
        )
        require((u_a + u_a + 2 * u_a) % 4 == 0, "k=N+1 1-step odd-even != 0 mod 4")

        d = 2 * q - 1
        j_val = e + 3
        ub = gauss_pole_upper_bound(d, j_val)
        require(ub == 7 * n_pow * e + 2, "m=7 Gauss UB != 7Ne+2")
        k_top = q // 2 - 1
        lb_full = odd_endpoint_clock_lb(e, k_top)
        lb_nofact = 5 + 2 * k_top * (e + 2)
        require(lb_nofact > ub and lb_full > ub, "m=7 LB fails to exceed Gauss UB")

    r_ram = Fraction(3001, 1000)
    e_ram = 2
    n_ram = 1 << e_ram
    q_ram = 7 * n_ram
    x_ram = Fraction(-(e_ram + 2))
    for k in range(2, n_ram + 1):
        w_val = v2_int(denom_d_value(q_ram, k))
        fk = k * x_ram - v2_int(math.factorial(k))
        t_even = 2 + w_val + fk
        t_odd = 1 + fk - 1
        require(t_even.denominator == 1 and t_odd.denominator == 1, "non-integer T")
        require(1 - t_even >= 4 and (r_ram - 1) - t_even > 4, "even ramified margin")
        require(0 - t_odd >= 4 and (r_ram - 1) - t_odd > 4, "odd ramified margin")

    m3_pairs = {}
    for e in range(2, 12):
        n_pow = 1 << e
        q = 3 * n_pow
        d = 2 * q - 1
        j_val = (2 * q).bit_length() - 1
        ub = gauss_pole_upper_bound(d, j_val)
        lb = partial_clock_m3_lb(e)
        if e <= 9:
            require(lb > ub, f"m=3 e={e} should collide")
        else:
            require(lb < ub, f"m=3 e={e} should not collide")
        if e in (6, 7, 8, 9, 10):
            m3_pairs[e] = (int(lb), int(ub))
    require(
        m3_pairs == {
            6: (1155, 962),
            7: (2563, 2306),
            8: (5635, 5378),
            9: (12291, 12290),
            10: (26627, 27650),
        },
        "m=3 numerical LB/UB table mismatch",
    )

    for e, exp_pair in ((2, (121, 110)), (3, (289, 290))):
        n_pow = 1 << e
        q = 9 * n_pow
        d = 2 * q - 1
        j_val = (2 * q).bit_length() - 1
        ub = int(gauss_pole_upper_bound(d, j_val))
        k3 = 3 * n_pow
        lb = odd_endpoint_clock_lb(e, k3)
        require((lb, ub) == exp_pair, "m=9 LB/UB mismatch")

    for e in (3, 4, 5):
        n_pow = 1 << e
        q = 3 * n_pow
        cs = resonance_cs_formula(3, e, 1)
        require(cs >= 4, "c_1 < 4 for m=3, e>=3")
        k = n_pow + 1
        d_val = denom_d_value(q, k)
        coeff = Fraction(k) * (1 + Fraction(8 * n_pow, d_val))
        require(
            v2_frac(coeff) == 3 - cs and v2_frac(2 * coeff) == 4 - cs,
            "c_s>=4 1-bit perturbation valuation mismatch",
        )


def verify_target_a_s4(c_seq):
    mins = mod32_certificate_table(c_seq)
    require(mins["even_h1_off"] == 3 and mins["even_h1_diag"] == 2, "table row 1")
    require(mins["even_h2_off"] == 3 and mins["even_h2_diag"] == 3, "table row 2")
    require(mins["e0m8_h2_off"] == 4 and mins["e0m8_h2_diag"] == 3, "table row 3")
    require(mins["e0m8_diff_off"] == 5 and mins["e0m8_diff_diag"] == 4, "table row 4")
    require(mins["eo1m8_diff_off"] >= 5 and mins["eo1m8_diff_off"] == 6, "table row 5")

    # Cross-check direct convolution vs pairwise polarization on q=8 (m=2, e=2)
    for crit in (False, True):
        tv_conv = run_quadratic_clock_sample(2, 2, crit, c_seq)
        tv_pair = run_quadratic_clock_pairwise(2, 2, crit, c_seq)
        require(tv_conv == tv_pair, "direct convolution != pairwise polarization")

    # All 8 conditional Q(sqrt(2)) clock samples: m=5,7; e=2,3; odd & critical pricing
    for m in (5, 7):
        for e in (2, 3):
            exp_res = 6 if e == 2 else 8
            for crit in (False, True):
                tv = run_quadratic_clock_sample(m, e, crit, c_seq)
                require(min(tv.values()) > 0, "clock failed positive valuation")
                require(tv[((1 << e) + 1, 0)] == exp_res, "2v(R_{N+1,0}-1) != 6/8")

    # Top-2-row collision & exhaustive F_2[t] verification of r>1, kappa>=1-r truncation
    for q in (8, 12, 20):
        d = 2 * q
        c0, c1, c2 = -2 - 2 * d, -4 - 4 * d, 1 - 2 * d
        require(
            (v2_int(c0), v2_int(c1), v2_int(c2)) == (1, 2, 0),
            "top quadratic g=1+z valuations != (1,2,0)",
        )
        odd_degs = list(range(q + 1, d, 2))
        n_odd = len(odd_degs)
        valid_r = []
        for mask in range(1, 1 << n_odd):
            r_set = {odd_degs[idx] for idx in range(n_odd) if (mask >> idx) & 1}
            r1_set = {x for x in r_set if x % 4 == 1}
            q_set = set()
            for x in r_set:
                pw = 2
                while x + pw <= d:
                    q_set ^= {x + pw}
                    pw <<= 1
            q2_set = {2 * y for y in q_set}
            rr1_set = set()
            for x in r_set:
                for y in r1_set:
                    rr1_set ^= {x + y}
            if q2_set == rr1_set:
                valid_r.append(sorted(r_set))
        require(valid_r == [[d - 1]], "r>1, kappa>=1-r allows R other than t^{d-1}")


def verify_target_a_s5_s6():
    verify_upstream_true_top_quad_and_elim()
    expected_cubic = {
        22: (770, 46, 6136),
        26: (1118, 58, 32806),
        28: (1316, 64, 75848),
        30: (1530, 70, 175366),
    }
    exp_gap3 = {(2, 2), (2, 3), (3, 2)}
    for q, (exp_rk, exp_nt, exp_tot) in expected_cubic.items():
        d = 2 * q - 1
        disc = 24 * (d + 1)
        root = math.isqrt(disc)
        require(root * root != disc, "24(d+1) unexpectedly square")
        res = run_true_top_elimination(q, 3)
        require(res["cub_rank"] == exp_rk, f"cubic rank mismatch q={q}")
        require(len(res["new_triples"]) == exp_nt, f"new triples count q={q}")
        gaps3 = {(b - a, c - b) for (a, b, c) in res["new_triples"]}
        require(gaps3 == exp_gap3, f"cubic gap patterns mismatch q={q}")
        require(res["total"] == exp_tot, f"cubic surviving bound mismatch q={q}")

    res22 = run_true_top_elimination(22, 4)
    require(res22["quart_rank"] == 7070, "q=22 quartic rank != 7070")
    require(len(res22["new_quads"]) == 86, "q=22 new forbidden 4-tuples != 86")
    exp_gap4 = {
        (2, 4, 2), (2, 4, 3), (2, 5, 2), (3, 3, 3),
        (3, 3, 4), (3, 4, 2), (4, 2, 4), (4, 3, 3),
    }
    gaps4 = {(b - a, c - b, d - c) for (a, b, c, d) in res22["new_quads"]}
    require(gaps4 == exp_gap4, "q=22 quartic gap triples mismatch")
    require(
        res22["hist"] == [1, 20, 171, 770, 1785, 1778, 391] and res22["total"] == 4916,
        "q=22 quartic degree histogram or 4916 total mismatch",
    )

    f_mon = {(1, 0): 1, (2, 1): 1, (4, 0): 1, (6, 2): 1}
    g_mon = {(0, 1): 1, (5, 0): 1, (6, 1): 1, (7, 2): 1, (8, 3): 1}
    require(f2_jacobian_det(f_mon, g_mon) == {(0, 0): 1}, "Mondello det J != 1")
    for x_pt, y_pt in ((0, 1), (1, 0), (1, 1)):
        fv = sum(x_pt**a * y_pt**b for (a, b) in f_mon) & 1
        gv = sum(x_pt**a * y_pt**b for (a, b) in g_mon) & 1
        require((fv, gv) == (0, 1), "Mondello 3-point fiber != (0,1)")
    dc_mon = f2_cartier_exterior_d(f_mon, g_mon)
    require(
        dc_mon == {(0, 0): 1, (3, 0): 1, (4, 1): 1},
        "Mondello dC(Phi) != (1 + x^3 + x^4 y) dx^dy",
    )
    f_shear = {(1, 0): 1, (0, 2): 1}
    g_shear = {(0, 1): 1}
    require(f2_cartier_exterior_d(f_shear, g_shear) == {}, "shear dC(Phi) != 0")

    p_qb = solve_linear_low_block_qb(14)
    require(p_qb[1] == [Fraction(3), Fraction(-3)], "H_1(b) != 3(1-b)")
    require(p_qb[2] == [Fraction(3), Fraction(0), Fraction(-4)], "H_2(b) != 3-4b^2")
    for deg_n in range(2, 15):
        require(qb_poly_divisible_4b2_3(p_qb[deg_n]), f"4b^2-3 does not divide H_{deg_n}")
    return res22["quart_rank"], res22["total"]


def verify_target_b_s1():
    total_pairs = 0
    for two_n in (2, 4, 6, 8):
        pms = [
            pairs_to_partner_tuple(two_n, pm)
            for pm in all_perfect_matchings(tuple(range(two_n)))
        ]
        for d_m in pms:
            for t_m in pms:
                j_m = common_partner_matching(d_m, t_m)
                require(count_alt_cycles(d_m, j_m) == 1, "D u J not 1 cycle")
                require(count_alt_cycles(t_m, j_m) == 1, "T u J not 1 cycle")
                total_pairs += 1
    require(total_pairs == 11260, "two-matching pair count != 11260")

    h3_types = (
        (0, 1, 2, 3, 4, 5),
        (0, 1, 1, 2, 3, 4),
        (0, 1, 1, 2, 2, 3),
    )
    h3_f = [forest_pos_to_f_matching(pos) for pos in h3_types]
    h3_valid_r = [single_shore_valid_matchings(pos) for pos in h3_types]
    cnt_k1 = 0
    cnt_k2 = 0
    cnt_illegal = 0
    perms6 = list(itertools.permutations(range(6)))
    for li, pos_l in enumerate(h3_types):
        fl = h3_f[li]
        rl_list = h3_valid_r[li]
        for ri, pos_r in enumerate(h3_types):
            fr = h3_f[ri]
            rr_list = h3_valid_r[ri]
            for perm in perms6:
                cross_edges = {(pos_l[i], pos_r[perm[i]]) for i in range(6)}
                if len(cross_edges) < 6:
                    cnt_illegal += 1
                    continue
                inv_p = [0] * 6
                for i, rv in enumerate(perm):
                    inv_p[rv] = i
                fr_pb = tuple(
                    -1 if fr[perm[i]] == -1 else inv_p[fr[perm[i]]] for i in range(6)
                )
                k_thm = theorem_a_k_star(fl, fr_pb)
                r_con, s_con = theorem_a_construct_shore_matchings(fl, fr, perm)
                require(count_alt_cycles(r_con, s_con) == k_thm, "Thm A construct != k_*")
                best_bf = 99
                for rr in rr_list:
                    rr_pb = tuple(inv_p[rr[perm[i]]] for i in range(6))
                    for rl in rl_list:
                        c = count_alt_cycles(rl, rr_pb)
                        if c < best_bf:
                            best_bf = c
                require(best_bf == k_thm, "Thm A != brute-force minimum on h=3")
                if k_thm == 1:
                    cnt_k1 += 1
                elif k_thm == 2:
                    cnt_k2 += 1
                else:
                    raise CheckError("unexpected k_* >= 3 on h=3")
    require(
        (cnt_k1, cnt_k2, cnt_illegal) == (5808, 256, 416),
        "h=3 counts != 5808/256/416",
    )

    h4_types = (
        (0, 1, 2, 3, 4, 5, 6, 7),
        (0, 1, 1, 2, 3, 4, 5, 6),
        (0, 1, 1, 2, 3, 4, 4, 5),
        (0, 1, 1, 2, 2, 3, 4, 5),
        (0, 1, 1, 2, 2, 3, 3, 4),
    )
    h4_f = [forest_pos_to_f_matching(pos) for pos in h4_types]
    perms8 = list(itertools.permutations(range(8)))
    pb_cache = {}
    for ri, pos_r in enumerate(h4_types):
        fr = h4_f[ri]
        entries = []
        for perm in perms8:
            inv_p = [0] * 8
            for i, rv in enumerate(perm):
                inv_p[rv] = i
            fr_pb = tuple(
                -1 if fr[perm[i]] == -1 else inv_p[fr[perm[i]]] for i in range(8)
            )
            r_phys = tuple(pos_r[perm[i]] for i in range(8))
            entries.append((perm, fr_pb, r_phys))
        pb_cache[ri] = entries

    k3_perms = []
    p5_counts = {1: 0, 2: 0, 3: 0, "illegal": 0}
    for li, pos_l in enumerate(h4_types):
        fl = h4_f[li]
        k_memo = {}
        for ri in range(5):
            for perm, fr_pb, r_phys in pb_cache[ri]:
                seen_e = set()
                legal = True
                for i in range(8):
                    e = (pos_l[i], r_phys[i])
                    if e in seen_e:
                        legal = False
                        break
                    seen_e.add(e)
                if not legal:
                    if li == 4 and ri == 4:
                        p5_counts["illegal"] += 1
                    continue
                ks = k_memo.get(fr_pb)
                if ks is None:
                    ks = theorem_a_k_star(fl, fr_pb)
                    k_memo[fr_pb] = ks
                if li != 4 or ri != 4:
                    require(ks <= 2, "non-P5xP5 pair produced k_* > 2")
                else:
                    p5_counts[ks] += 1
                    if ks == 3:
                        k3_perms.append(perm)

    require(
        (p5_counts[1], p5_counts[2], p5_counts[3], p5_counts["illegal"])
        == (18432, 9984, 576, 11328),
        "P5xP5 8! counts != 18432/9984/576/11328",
    )

    for d in (1, 2, 3, 4):
        h_val = 2 * d + 1
        pos_long = [0]
        for v in range(1, h_val):
            pos_long.extend([v, v])
        pos_long.append(h_val)
        fl = forest_pos_to_f_matching(tuple(pos_long))
        perm = [0] * (2 * h_val)
        perm[0] = 0
        perm[2 * h_val - 1] = 2 * h_val - 1
        for g_idx in range(d):
            base = 4 * g_idx + 1
            perm[base] = base
            perm[base + 1] = base + 2
            perm[base + 2] = base + 1
            perm[base + 3] = base + 3
        cross_e = {(pos_long[i], pos_long[perm[i]]) for i in range(2 * h_val)}
        require(len(cross_e) == 2 * h_val, "K_{2,2} excess family not simple")
        inv_p = [0] * (2 * h_val)
        for i, rv in enumerate(perm):
            inv_p[rv] = i
        fr_pb = tuple(
            -1 if fl[perm[i]] == -1 else inv_p[fl[perm[i]]] for i in range(2 * h_val)
        )
        require(theorem_a_k_star(fl, fr_pb) == d + 1, "excess family k_* != d + 1")

    return k3_perms


def check_full_graph_cycle_decomposition(m_left, m_right, verts_l, verts_r, cross_perm, cycles):
    n_left = 2 * m_left + 1
    n_right = 2 * m_right + 1
    expected_edges = set()
    for u in range(n_left):
        for v in range(u + 1, n_left):
            expected_edges.add((u, v))
    for i in range(4):
        u, v = verts_l[i], verts_l[i + 1]
        expected_edges.remove((u, v) if u < v else (v, u))

    for u in range(n_right):
        for v in range(u + 1, n_right):
            expected_edges.add((n_left + u, n_left + v))
    for i in range(4):
        u, v = verts_r[i], verts_r[i + 1]
        e = (n_left + u, n_left + v) if u < v else (n_left + v, n_left + u)
        expected_edges.remove(e)

    half_l = (
        verts_l[0], verts_l[1], verts_l[1], verts_l[2],
        verts_l[2], verts_l[3], verts_l[3], verts_l[4],
    )
    half_r = (
        verts_r[0], verts_r[1], verts_r[1], verts_r[2],
        verts_r[2], verts_r[3], verts_r[3], verts_r[4],
    )
    for i in range(8):
        e = (half_l[i], n_left + half_r[cross_perm[i]])
        require(e not in expected_edges, "parallel cross-edge in glued graph")
        expected_edges.add(e)

    covered = set()
    for cyc in cycles:
        k_len = len(cyc)
        require(k_len >= 3 and len(set(cyc)) == k_len, "non-simple output cycle")
        for idx in range(k_len):
            u, v = cyc[idx], cyc[(idx + 1) % k_len]
            e = (u, v) if u < v else (v, u)
            require(e in expected_edges and e not in covered, "bad or duplicate cycle edge")
            covered.add(e)
    require(len(covered) == len(expected_edges), "uncovered edges in decomposition")


def verify_target_b_s2(k3_perms):
    sig_sets = {}
    for m in (7, 10, 11):
        cycs = walecki_cycles(m)
        for u in range(7):
            for v in range(u + 1, 7):
                c_an, pu_an, pv_an = analytic_window06_color_pos(u, v)
                require(1 <= c_an <= 6 and pu_an <= 11 and pv_an <= 11, "window bound")
                cyc = cycs[c_an]
                require(cyc[1 + pu_an] == u and cyc[1 + pv_an] == v, "analytic pos mismatch")
                require(abs(pu_an - pv_an) == 1, "u,v not adjacent in cycle c")
        sigs = extract_p5_signatures_from_walecki(m)
        require(len(sigs) == 24, f"Walecki signature count != 24 on m={m}")
        sig_sets[m] = sigs

    require(
        set(sig_sets[7].keys()) == set(sig_sets[10].keys())
        and set(sig_sets[7].keys()) == set(sig_sets[11].keys()),
        "24 Walecki signatures differ across K_15, K_21, K_23",
    )

    sigs_ref = sig_sets[7]
    sum_hist = {4: 0, 5: 0, 6: 0, 7: 0, 8: 0}
    k21_23_cyc_hist = {}
    for perm in k3_perms:
        best_s15, vl15, vr15, cycs15 = decompose_glued_k_p5(7, 7, perm, sigs_ref)
        require(len(cycs15) == 14 - best_s15 + 4 and len(cycs15) <= 14, "K15/K15 budget")
        check_full_graph_cycle_decomposition(7, 7, vl15, vr15, perm, cycs15)

        best_s21, vl21, vr23, cycs21 = decompose_glued_k_p5(10, 11, perm, sigs_ref)
        require(best_s21 == best_s15, "a_L+a_R changed between K15 and K21/K23")
        tot_c = len(cycs21)
        require(tot_c == 21 - best_s21 + 4 and tot_c <= 21, "K21/K23 budget")
        check_full_graph_cycle_decomposition(10, 11, vl21, vr23, perm, cycs21)

        sum_hist[best_s21] += 1
        k21_23_cyc_hist[tot_c] = k21_23_cyc_hist.get(tot_c, 0) + 1

    require(
        (sum_hist[4], sum_hist[5], sum_hist[6], sum_hist[7], sum_hist[8])
        == (6, 258, 230, 76, 6),
        "a_L+a_R distribution != 6/258/230/76/6",
    )
    require(
        k21_23_cyc_hist == {21: 6, 20: 258, 19: 230, 18: 76, 17: 6},
        "K21/K23 total cycle histogram mismatch",
    )


def check_routed_bag_paths(sizes, bridges, ports, pairs, paths):
    offsets = [0]
    for sz in sizes[:-1]:
        offsets.append(offsets[-1] + sz)
    valid_edges = set()
    for b_idx, sz in enumerate(sizes):
        off = offsets[b_idx]
        for u in range(sz):
            for v in range(u + 1, sz):
                valid_edges.add((off + u, off + v))
    for ub, uv, wb, wv in bridges:
        a, b = offsets[ub] + uv, offsets[wb] + wv
        valid_edges.add((a, b) if a < b else (b, a))

    used_edges = set()
    used_verts_by_cyc = {}
    for idx, (p0, p1, cyc_id) in enumerate(pairs):
        path = paths[idx]
        b0, v0 = ports[p0]
        b1, v1 = ports[p1]
        require(
            path[0] == offsets[b0] + v0 and path[-1] == offsets[b1] + v1,
            "routed path endpoints mismatch",
        )
        require(len(set(path)) == len(path), "single shore path self-intersects")
        cset = used_verts_by_cyc.setdefault(cyc_id, set())
        for v in path:
            require(v not in cset, "same-cycle shore paths share vertex")
            cset.add(v)
        for j in range(len(path) - 1):
            u, w = path[j], path[j + 1]
            e = (u, w) if u < w else (w, u)
            require(e in valid_edges and e not in used_edges, "invalid or shared bag edge")
            used_edges.add(e)


def verify_target_b_s3_s4_s5():
    ports10_rep = [(0, 0), (0, 1)] * 5
    pairs10_rep = [(2 * i, 2 * i + 1, i) for i in range(5)]
    paths = bag_tree_route_constructive([10], [], ports10_rep, pairs10_rep)
    require(paths is not None, "10-port max-relay valid demand rejected")
    check_routed_bag_paths([10], [], ports10_rep, pairs10_rep, paths)

    sizes12 = [12, 12, 12]
    bridges12 = [(0, 0, 1, 0), (1, 1, 2, 0)]
    ports12 = [
        (0, 0), (2, 5),
        (0, 1), (0, 2),
        (1, 0), (1, 0),
        (1, 2), (1, 3),
        (1, 2), (1, 3),
        (2, 5), (2, 5),
    ]
    pairs12 = [
        (0, 1, 0), (2, 3, 0), (4, 5, 1),
        (6, 7, 2), (8, 9, 3), (10, 11, 4),
    ]
    paths12 = bag_tree_route_constructive(sizes12, bridges12, ports12, pairs12)
    require(paths12 is not None, "12-port zero-seg + bridge=port valid case rejected")
    check_routed_bag_paths(sizes12, bridges12, ports12, pairs12, paths12)

    pairs12_bad_zero = list(pairs12)
    pairs12_bad_zero[2] = (4, 5, 0)
    require(
        bag_tree_route_constructive(sizes12, bridges12, ports12, pairs12_bad_zero) is None,
        "same-cycle zero-segment collision not rejected",
    )
    ports_overload = [(0, 1), (1, 2), (0, 3), (1, 4)]
    pairs_overload = [(0, 1, 0), (2, 3, 1)]
    require(
        bag_tree_route_constructive([4, 4], [(0, 0, 1, 0)], ports_overload, pairs_overload)
        is None,
        "bridge load 2 not rejected",
    )

    seed = 20261222
    yes_cnt = 0
    for trial in range(240):
        h_val = 2 + (trial % 4)
        n_bags = 1 + (trial % 3)
        sizes = [2 * h_val] * n_bags
        bridges = []
        for b in range(1, n_bags):
            seed = (1103515245 * seed + 12345) & 0x7FFFFFFF
            p_bag = seed % b
            seed = (1103515245 * seed + 12345) & 0x7FFFFFFF
            uv = seed % (2 * h_val)
            seed = (1103515245 * seed + 12345) & 0x7FFFFFFF
            wv = seed % (2 * h_val)
            bridges.append((p_bag, uv, b, wv))
        ports = []
        for _ in range(2 * h_val):
            seed = (1103515245 * seed + 12345) & 0x7FFFFFFF
            pb = seed % n_bags
            seed = (1103515245 * seed + 12345) & 0x7FFFFFFF
            pv = seed % (h_val + 1)
            ports.append((pb, pv))
        pairs = []
        for idx in range(h_val):
            seed = (1103515245 * seed + 12345) & 0x7FFFFFFF
            pairs.append((2 * idx, 2 * idx + 1, seed % h_val))
        ok, _ = bag_tree_routability_criterion(sizes, bridges, ports, pairs)
        routed = bag_tree_route_constructive(sizes, bridges, ports, pairs)
        require((routed is not None) == ok, "criterion vs constructive router mismatch")
        if ok:
            yes_cnt += 1
            check_routed_bag_paths(sizes, bridges, ports, pairs, routed)
    require(yes_cnt >= 40, "too few feasible random bag-tree instances")

    for h_val in range(1, 7):
        for a in range(2 * h_val, 2 * h_val + 8):
            for b in range(2 * h_val, 2 * h_val + 8):
                da_max = hajos_budget(a + 1)
                db_max = hajos_budget(b + 1)
                for k_c in range(1, h_val + 1):
                    tot = two_cap_combined_cycles(da_max, db_max, h_val, k_c)
                    require(tot <= hajos_budget(a + b), "two-cap bound exceeded")

    for h_val in (3, 4):
        outer_n = 2 * h_val
        outer_cap_cycs = [list(c) for c in walecki_cycles(h_val)]
        expanded = star_shore_expand_cycles(h_val, outer_n, outer_cap_cycs)
        require(len(expanded) == len(outer_cap_cycs), "star expansion changed cycle count")
        exp_edges = set()
        for u in range(outer_n):
            for v in range(u + 1, outer_n):
                exp_edges.add((u, v))
        center = outer_n + 2 * h_val - 1
        for leaf in range(outer_n, center):
            exp_edges.add((leaf, center))
        for i in range(2 * h_val):
            exp_edges.add((i, outer_n + i))
        cov = set()
        for cyc in expanded:
            require(len(set(cyc)) == len(cyc) and len(cyc) >= 3, "non-simple star lift cycle")
            for idx in range(len(cyc)):
                u, v = cyc[idx], cyc[(idx + 1) % len(cyc)]
                e = (u, v) if u < v else (v, u)
                require(e in exp_edges and e not in cov, "star lift bad/duplicate edge")
                cov.add(e)
        require(cov == exp_edges, "star lift missed edges")

    for h_val, exp_nm_b in ((3, (12, 14, 5)), (4, (16, 19, 7))):
        n_tot, edges, center_l, p_fr, q_fr = build_frozen_cap_obstacle(h_val)
        require(
            (n_tot, len(edges), hajos_budget(n_tot)) == exp_nm_b,
            "frozen-cap (n, m, budget) mismatch",
        )
        deg = [0] * n_tot
        for u, v in edges:
            deg[u] += 1
            deg[v] += 1
        require(deg[center_l] == 2 * h_val and all((d & 1) == 0 for d in deg), "not Eulerian")
        edge_set = {(u, v) if u < v else (v, u) for u, v in edges}
        off_r = 2 * h_val
        for i_lbl in range(2 * h_val):
            j_lbl = q_fr[i_lbl]
            require(j_lbl != i_lbl and q_fr[j_lbl] == i_lbl, "q_fr not fixed-point-free inv")
            a_r, b_r = off_r + i_lbl, off_r + j_lbl
            require(((a_r, b_r) if a_r < b_r else (b_r, a_r)) in edge_set, "q_fr != right edge")
        require(count_alt_cycles(p_fr, q_fr) == h_val - 1, "frozen P u Q alt cycles != h-1")
        require(count_alt_cycles(q_fr, q_fr) == h_val, "1-swap alt cycles != h")

    min_cycs = exact_5vertex_eulerian_min_cycles()
    require(len(min_cycs) == 64, "5-vertex Eulerian count != 64")
    cum_budgets = [sum(1 for x in min_cycs if x <= b) for b in (0, 1, 2, 3)]
    require(cum_budgets == [1, 38, 64, 64], "5-vertex budget distribution != [1,38,64,64]")

    require(not gf2_aug_rank_consistent([0b011, 0b101, 0b110], [1, 1, 1]), "GF2 missed incon")
    rows_3tri = [0b111, 0b001, 0b001, 0b010, 0b010, 0b100, 0b100]
    rhs_3tri = [1] * 7
    require(gf2_aug_rank_consistent(rows_3tri, rhs_3tri), "GF2 rejected mod-2 3-tri solution")
    require(popcount(rows_3tri[0] & 0b111) == 3, "3-triangle integer overlap != 3")

    require(len(all_perfect_matchings(tuple(range(10)))) == 945, "10-port != 945")
    require(len(all_perfect_matchings(tuple(range(12)))) == 10395, "12-port != 10395")


# ============================================================================
# DESTRUCTIVE PRODUCTION-KERNEL SOURCE MUTATION SELF-AUDIT (37 MUTATIONS)
# ============================================================================

ALLOWED_KERNEL_FUNCS = {
    "ggv_lhs_poly",
    "ggv_ug_diff_poly",
    "solve_p_formal",
    "compute_c_series",
    "compute_a_shifts",
    "compute_h_shifts",
    "h0_closed_form",
    "denom_d_value",
    "resonance_cs_formula",
    "gauss_pole_upper_bound",
    "odd_endpoint_clock_lb",
    "partial_clock_m3_lb",
    "mod32_certificate_table",
    "qsqrt2_mul",
    "run_quadratic_clock_sample",
    "true_top_quad_coeff",
    "elim_homogeneous_block_leads",
    "count_surviving_monomials_dp",
    "f2_jacobian_det",
    "f2_cartier_exterior_d",
    "qb_poly_divisible_4b2_3",
    "common_partner_matching",
    "single_shore_valid_matchings",
    "theorem_a_k_star",
    "theorem_a_construct_shore_matchings",
    "walecki_cycles",
    "analytic_window06_color_pos",
    "extract_p5_signatures_from_walecki",
    "decompose_glued_k_p5",
    "bag_tree_routability_criterion",
    "bag_tree_route_constructive",
    "two_cap_combined_cycles",
    "star_shore_expand_cycles",
    "build_frozen_cap_obstacle",
    "gf2_aug_rank_consistent",
    "exact_5vertex_eulerian_min_cycles",
}


MUTATION_SPECS = (
    (
        'MUT01_ggv_lhs_theta_sign',
        ('val = (p2[n] - tp2[n]) + p_p', 'ad[n] - (3 if n == 1 else 0)'),
        'val = (p2[n] + tp2[n]) + p_pad[n] - (3 if n == 1 else 0)',
        't_a12_fast',
    ),
    (
        'MUT02_ggv_ug_coeff',
        ('return [3 * lhs[n] - 2 * pg[n] - (3 if n ', '== 1 else 0) for n in range(max_deg + 1)]'),
        'return [3 * lhs[n] - 4 * pg[n] - (3 if n == 1 else 0) for n in range(max_deg + 1)]',
        't_a12_fast',
    ),
    (
        'MUT03_formal_p_yp_coeff',
        ('rhs += 6 * conv_yp - ', '3 * conv_yy + 3 * y[n]'),
        'rhs += 3 * conv_yp - 3 * conv_yy + 3 * y[n]',
        't_a12_fast',
    ),
    (
        'MUT04_c_series_factor',
        ('num = (3 if n == 1 e', 'lse 0) + (n - 1) * s'),
        'num = (3 if n == 1 else 0) + n * s',
        't_a12_fast',
    ),
    (
        'MUT05_a_shifts_conv_factor',
        ('num = 6 * c_seq[u] + (3 if u ==', ' 0 else 0) + 2 * (n - 1) * conv'),
        'num = 6 * c_seq[u] + (3 if u == 0 else 0) + (n - 1) * conv',
        't_a12_fast',
    ),
    (
        'MUT06_h_shifts_nu_diag',
        ('nu = 1 if i_idx', ' == j_idx else 2'),
        'nu = 2 if i_idx == j_idx else 2',
        't_a12_fast',
    ),
    (
        'MUT07_h0_closed_offdiag',
        ('num = -6 * (4 * i_idx * j', '_idx + i_idx + j_idx - 2)'),
        'num = -6 * (4 * i_idx * j_idx + i_idx + j_idx - 1)',
        't_a12_fast',
    ),
    (
        'MUT08_denom_d_formula',
        ('return q + k - 1 + ', '2 * q * (q + 2 * k)'),
        'return q + k - 1 + 2 * q * (q + k)',
        't_a12_fast',
    ),
    (
        'MUT09_resonance_cs_5m',
        ('return v2_int(5 * m + s + 2', ' * m * (m + 2 * s) * n_pow)'),
        'return v2_int(3 * m + s + 2 * m * (m + 2 * s) * n_pow)',
        't_a12_fast',
    ),
    (
        'MUT10_gauss_pole_ub_s0',
        ('s0 = max(Fraction(0), Fraction(j_v', 'al - 1, 4), Fraction(j_val - 3, 2))'),
        's0 = max(Fraction(0), Fraction(j_val - 1, 4), Fraction(j_val - 1, 2))',
        't_a3',
    ),
    (
        'MUT11_odd_clock_lb_const',
        ('return 5 + 2 * k * (e + 2) + ', '2 * v2_int(math.factorial(k))'),
        'return 3 + 2 * k * (e + 2) + 2 * v2_int(math.factorial(k))',
        't_a3',
    ),
    (
        'MUT12_m3_partial_clock_lb',
        ('return 3 + 2 * ', 'n_pow * (e + 3)'),
        'return 3 + 2 * n_pow * (e + 2)',
        't_a3',
    ),
    (
        'MUT13_mod32_row_diff_factor',
        ('diff_o = h_off[2', '] - 2 * h_off[1]'),
        'diff_o = h_off[2] - h_off[1]',
        't_a4_fast',
    ),
    (
        'MUT14_qsqrt2_mul_norm2',
        ('return (u[0] * v[0] + 2 * u[1] *', ' v[1], u[0] * v[1] + u[1] * v[0])'),
        'return (u[0] * v[0] + 4 * u[1] * v[1], u[0] * v[1] + u[1] * v[0])',
        't_a4_fast',
    ),
    (
        'MUT15_true_top_quad_diag',
        ('return 2 * (2 * i_id', 'x - 1) * (i_idx + 1)'),
        'return 2 * (2 * i_idx + 1) * (i_idx + 1)',
        't_a56_fast',
    ),
    (
        'MUT16_elim_row_comb_sign',
        ('nv = cur.get(c, 0) * f_cur ', '- piv_row.get(c, 0) * f_piv'),
        'nv = cur.get(c, 0) * f_cur + piv_row.get(c, 0) * f_piv',
        't_a56_fast',
    ),
    (
        'MUT17_cartier_parity_swap',
        ('if (v & 1) and (a & 1)', ' == 1 and (b & 1) == 0:'),
        'if (v & 1) and (a & 1) == 0 and (b & 1) == 0:',
        't_a56_fast',
    ),
    (
        'MUT18_4b2_3_modulus',
        ('rem[deg - 2] += to', 'p * Fraction(3, 4)'),
        'rem[deg - 2] += top * Fraction(1, 4)',
        't_a56_fast',
    ),
    (
        'MUT19_common_partner_filter',
        ('if cand != dx ', 'and cand != tx:'),
        'if cand != dx:',
        't_b1_fast',
    ),
    (
        'MUT20_common_partner_smooth_t',
        ('t_sub[t', 'x] = ty'),
        't_sub[tx] = dy',
        't_b1_fast',
    ),
    (
        'MUT21_single_shore_alt_cycle',
        ('if count_alt_cycles(', 'm_base, r_tup) == 1:'),
        'if count_alt_cycles(m_base, r_tup) <= 2:',
        't_b1_fast',
    ),
    (
        'MUT22_theorem_a_b_open',
        ('b_open = 1 if h', 'as_mixed else 2'),
        'b_open = 2 if has_mixed else 1',
        't_b1_fast',
    ),
    (
        'MUT23_theorem_a_isolated_mixed',
        ('if deg_l == 0 and deg_r == 0:\n            vi', 's[start] = True\n            has_mixed = True'),
        'if deg_l == 0 and deg_r == 0:\n            vis[start] = True\n            has_mixed = False',
        't_b1_fast',
    ),
    (
        'MUT24_theorem_a_construct_step2',
        ('cur = s_', 'right[u]'),
        'cur = m_left[u]',
        't_b1_fast',
    ),
    (
        'MUT25_walecki_step_offset',
        ('cyc.append((c +', ' step) % mod_n)'),
        'cyc.append((c + step + 1) % mod_n)',
        't_b2_fast',
    ),
    (
        'MUT26_analytic_window_color',
        ('color = (u +', ' v + 1) // 2'),
        'color = (u + v) // 2',
        't_b2_fast',
    ),
    (
        'MUT27_analytic_window_pos',
        ('return 2 * (c', 'olor - x) - 1'),
        'return 2 * (color - x) + 1',
        't_b2_fast',
    ),
    (
        'MUT28_p5_sig_circular_pair',
        ('_, next_start_lbl, _, _ = ', 'oriented[(idx + 1) % k_cut]'),
        '_, _, _, next_start_lbl = oriented[(idx + 1) % k_cut]',
        't_b2_fast',
    ),
    (
        'MUT29_decompose_p5_min_threshold',
        ('if a_l + a_r', ' > best_sum:'),
        'if a_l + a_r < best_sum or best_sum == -1:',
        't_b2_fast',
    ),
    (
        'MUT30_bag_bridge_load_cap',
        ('if bridge_loa', 'd[b_idx] > 1:'),
        'if bridge_load[b_idx] > 2:',
        't_b345',
    ),
    (
        'MUT31_bag_zero_seg_pts',
        ('pts = (u_v,) if u_v =', '= w_v else (u_v, w_v)'),
        'pts = () if u_v == w_v else (u_v, w_v)',
        't_b345',
    ),
    (
        'MUT32_bag_relay_reuse_bug',
        ('relay = free_po', 'ol[b_idx].pop()'),
        'relay = free_pool[b_idx][-1]',
        't_b345',
    ),
    (
        'MUT33_two_cap_formula',
        ('return d_a + d_b', ' - 2 * h + k_comp'),
        'return d_a + d_b - h + k_comp',
        't_b345',
    ),
    (
        'MUT34_star_expand_leaf_center',
        ('star_seg = [v_sta', 'r, center, u_star]'),
        'star_seg = [v_star, u_star]',
        't_b345',
    ),
    (
        'MUT35_frozen_cap_q_wiring',
        ('q_list[0], q_', 'list[2] = 2, 0'),
        'q_list[0], q_list[1] = 1, 0',
        't_b345',
    ),
    (
        'MUT36_gf2_inconsistent_pivot',
        ('if cur == 1:\n     ', '       return False'),
        'if cur == 1:\n            return True',
        't_b345',
    ),
    (
        'MUT37_surviving_dp_adj_gap',
        ('if tail and nxt - ', 'tail[-1] <= 1:'),
        'if tail and nxt - tail[-1] < 1:',
        't_a56_fast',
    ),
)


def verify_fast_a12_for_mutation():
    p_test = [Fraction(-1), Fraction(3), Fraction(-5, 2), Fraction(7, 3)]
    y_test = [Fraction(0), Fraction(0), Fraction(11, 5), Fraction(-4, 7)]
    require(ggv_lhs_poly(p_test, y_test) == ggv_ug_diff_poly(p_test, y_test), "fast ug")
    c_seq = compute_c_series(30)
    require(c_seq[0] == -1 and c_seq[1] == 3 and c_seq[3] == Fraction(36, 5), "fast c")
    q = 4
    max_d = 3 * q - 1
    yi = [Fraction(0)] * (max_d + 1)
    yi[q] = Fraction(1)
    yj = [Fraction(0)] * (max_d + 1)
    yj[q + 1] = Fraction(1)
    pi = solve_p_formal(yi, max_d)
    pj = solve_p_formal(yj, max_d)
    pij = solve_p_formal([yi[t] + yj[t] for t in range(max_d + 1)], max_d)
    ai = compute_a_shifts(q, max_d - q, c_seq)
    hii = compute_h_shifts(q, q, max_d - 2 * q, c_seq)
    hij = compute_h_shifts(q, q + 1, max_d - 2 * q - 1, c_seq)
    require(hii[0] == h0_closed_form(q, q) and hij[0] == h0_closed_form(q, q + 1), "fast h0")
    for n in range(2 * q + 1, max_d + 1):
        require(pi[n] == c_seq[n] + ai[n - q] + hii[n - 2 * q], "fast diag polar")
        require(pij[n] - pi[n] - pj[n] + c_seq[n] == hij[n - 2 * q - 1], "fast off polar")
    for m in (3, 5, 7):
        q_m = m * 4
        for k in (3, 5):
            w_val = v2_int(denom_d_value(q_m, k))
            if (k - 1) % 4 != 0:
                require(w_val == v2_int(k - 1), "fast off-lattice")
            else:
                require(w_val == 2 + resonance_cs_formula(m, 2, (k - 1) // 4), "fast cs")


def verify_fast_a4_for_mutation(c_seq):
    mins = mod32_certificate_table(c_seq)
    require(mins["e0m8_diff_off"] == 5 and mins["e0m8_diff_diag"] == 4, "fast row 4")
    require(mins["eo1m8_diff_off"] == 6, "fast row 5")
    tv = run_quadratic_clock_sample(5, 2, True, c_seq)
    require(min(tv.values()) > 0 and tv[(5, 0)] == 6, "fast Q(sqrt2) clock")


def verify_upstream_true_top_quad_and_elim():
    a0 = [Fraction(0)] * 8
    a0[4], a0[5], a0[6], a0[7] = Fraction(2), Fraction(-3), Fraction(5), Fraction(7)
    ta0 = poly_theta(a0)
    b_pol = [(a0[i] - 2 * ta0[i]) * Fraction(1, 3) for i in range(8)]
    a0_sq = poly_mul_trunc(a0, a0, 14)
    ta0_sq = poly_theta(a0_sq)
    ba0 = poly_mul_trunc(b_pol, a0, 14)
    b_sq = poly_mul_trunc(b_pol, b_pol, 14)
    lhs_q = [3 * ((a0_sq[s] - ta0_sq[s]) - 6 * ba0[s] + 3 * b_sq[s]) for s in range(15)]
    rhs_q = [Fraction(0)] * 15
    for i in range(4, 8):
        for j in range(i, 8):
            rhs_q[i + j] += true_top_quad_coeff(i, j) * a0[i] * a0[j]
    require(lhs_q == rhs_q, "true_top_quad_coeff != upstream 3[(1-Theta)A0^2-6BA0+3B^2]")
    mons4 = ["m0", "m1", "m2", "m3"]
    rows_dep = [
        {"m0": 2, "m1": 3, "m2": 5, "m3": 7},
        {"m0": 2, "m1": 5, "m2": 11, "m3": 13},
        {"m0": 10, "m1": 21, "m2": 43, "m3": 53},
    ]
    leads_dep = elim_homogeneous_block_leads(rows_dep, mons4)
    require(leads_dep == ["m0", "m1"], "elim_homogeneous_block_leads failed syzygy rank 2")


def verify_fast_a56_for_mutation():
    verify_upstream_true_top_quad_and_elim()
    res22_c = run_true_top_elimination(22, 3)
    require(res22_c["cub_rank"] == 770 and res22_c["total"] == 6136, "fast cubic q=22")
    f_mon = {(1, 0): 1, (2, 1): 1, (4, 0): 1, (6, 2): 1}
    g_mon = {(0, 1): 1, (5, 0): 1, (6, 1): 1, (7, 2): 1, (8, 3): 1}
    require(
        f2_cartier_exterior_d(f_mon, g_mon) == {(0, 0): 1, (3, 0): 1, (4, 1): 1},
        "fast Mondello Cartier",
    )
    p_qb = solve_linear_low_block_qb(6)
    for deg_n in range(2, 7):
        require(qb_poly_divisible_4b2_3(p_qb[deg_n]), "fast 4b^2-3")


def verify_fast_b1_for_mutation():
    for two_n in (2, 4, 6):
        pms = [
            pairs_to_partner_tuple(two_n, pm)
            for pm in all_perfect_matchings(tuple(range(two_n)))
        ]
        for d_m in pms:
            for t_m in pms:
                j_m = common_partner_matching(d_m, t_m)
                require(
                    count_alt_cycles(d_m, j_m) == 1 and count_alt_cycles(t_m, j_m) == 1,
                    "fast two-matching",
                )
    h3_types = ((0, 1, 2, 3, 4, 5), (0, 1, 1, 2, 3, 4), (0, 1, 1, 2, 2, 3))
    h3_f = [forest_pos_to_f_matching(p) for p in h3_types]
    h3_r = [single_shore_valid_matchings(p) for p in h3_types]
    require([len(x) for x in h3_r] == [8, 2, 1], "fast single-shore counts")
    perms6 = list(itertools.permutations(range(6)))
    k1, k2, kil = 0, 0, 0
    for li, pos_l in enumerate(h3_types):
        for ri, pos_r in enumerate(h3_types):
            for idx_p, perm in enumerate(perms6):
                if len({(pos_l[i], pos_r[perm[i]]) for i in range(6)}) < 6:
                    kil += 1
                    continue
                inv_p = [0] * 6
                for i, rv in enumerate(perm):
                    inv_p[rv] = i
                fr_pb = tuple(
                    -1 if h3_f[ri][perm[i]] == -1 else inv_p[h3_f[ri][perm[i]]]
                    for i in range(6)
                )
                ks = theorem_a_k_star(h3_f[li], fr_pb)
                if (idx_p & 15) == 0:
                    rc, sc = theorem_a_construct_shore_matchings(h3_f[li], h3_f[ri], perm)
                    require(count_alt_cycles(rc, sc) == ks, "fast Thm A construct")
                if ks == 1:
                    k1 += 1
                elif ks == 2:
                    k2 += 1
    require((k1, k2, kil) == (5808, 256, 416), "fast h=3 full counts")


def verify_fast_b2_for_mutation(sample_k3_perms):
    for u in range(7):
        for v in range(u + 1, 7):
            c_an, pu_an, pv_an = analytic_window06_color_pos(u, v)
            cyc = walecki_cycles(7)[c_an]
            require(
                cyc[1 + pu_an] == u and cyc[1 + pv_an] == v and abs(pu_an - pv_an) == 1,
                "fast analytic window",
            )
    sigs = extract_p5_signatures_from_walecki(7)
    require(len(sigs) == 24, "fast 24 sigs")
    for perm in sample_k3_perms:
        bs, vl, vr, cycs = decompose_glued_k_p5(7, 7, perm, sigs)
        require(bs >= 4 and len(cycs) == 18 - bs and len(cycs) <= 14, "fast K15 budget")
        check_full_graph_cycle_decomposition(7, 7, vl, vr, perm, cycs)


def locate_enclosing_func(tree, line_no):
    for node in tree.body:
        if isinstance(node, ast.FunctionDef):
            end_ln = getattr(node, "end_lineno", None)
            if end_ln is not None and node.lineno <= line_no <= end_ln:
                return node.name
    return None


def run_mutation_self_audit(c_seq, k3_perms):
    with open(__file__, "r", encoding="utf-8") as fh:
        src = fh.read()
    tree = ast.parse(src, filename=__file__)

    sigs7 = extract_p5_signatures_from_walecki(7)
    by_sum = {}
    for perm in k3_perms:
        bs, _, _, _ = decompose_glued_k_p5(7, 7, perm, sigs7)
        if bs not in by_sum:
            by_sum[bs] = perm
    sample_k3 = [by_sum[s] for s in sorted(by_sum.keys())]

    killed = 0
    for mut_id, old_parts, new_s, target_key in MUTATION_SPECS:
        old_s = "".join(old_parts)
        require(old_s != new_s, f"no-op mutation {mut_id}")
        cnt = src.count(old_s)
        require(cnt == 1, f"mutation {mut_id} anchor count={cnt} != 1")
        pos = src.index(old_s)
        line_no = src[:pos].count("\n") + 1
        fn_name = locate_enclosing_func(tree, line_no)
        require(
            fn_name in ALLOWED_KERNEL_FUNCS,
            f"mutation {mut_id} in {fn_name} outside ALLOWED_KERNEL_FUNCS",
        )

        mut_src = src.replace(old_s, new_s, 1)
        code_obj = compile(mut_src, f"<mutation:{mut_id}>", "exec")
        ns = {"__name__": "__mutation__", "__file__": __file__}
        exec(code_obj, ns)

        caught = False
        try:
            if target_key == "t_a12_fast":
                ns["verify_fast_a12_for_mutation"]()
            elif target_key == "t_a3":
                ns["verify_target_a_s3"](c_seq)
            elif target_key == "t_a4_fast":
                ns["verify_fast_a4_for_mutation"](c_seq)
            elif target_key == "t_a56_fast":
                ns["verify_fast_a56_for_mutation"]()
            elif target_key == "t_b1_fast":
                ns["verify_fast_b1_for_mutation"]()
            elif target_key == "t_b2_fast":
                ns["verify_fast_b2_for_mutation"](sample_k3)
            elif target_key == "t_b345":
                ns["verify_target_b_s3_s4_s5"]()
            else:
                raise RuntimeError(f"unknown target_key {target_key}")
        except ns["CheckError"]:
            caught = True

        require(caught, f"SURVIVING MUTATION: {mut_id} in {fn_name}")
        killed += 1

    require(killed == len(MUTATION_SPECS) and killed >= 24, "incomplete mutation kills")
    return killed


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")

    c_seq = verify_target_a_s1_s2()
    verify_target_a_s3(c_seq)
    verify_target_a_s4(c_seq)
    q22_rk4, q22_dim = verify_target_a_s5_s6()

    k3_perms = verify_target_b_s1()
    verify_target_b_s2(k3_perms)
    verify_target_b_s3_s4_s5()

    # Validate fast mutation harnesses pass unmutated before running mutations
    verify_fast_a12_for_mutation()
    verify_fast_a4_for_mutation(c_seq)
    verify_fast_a56_for_mutation()
    verify_fast_b1_for_mutation()

    killed = run_mutation_self_audit(c_seq, k3_perms)

    digest = hashlib.sha256(
        f"A:{q22_rk4}:{q22_dim}|B:{len(k3_perms)}|M:{killed}".encode("utf-8")
    ).hexdigest()[:16]

    sys.stdout.write(
        "jc2_hajos_aud INDEPENDENT VERIFIER: PASS\n"
        f"TARGET_A_jc2_m2e: eq1_polar=PASS m7_mod4=PASS m3_e2_9=PASS q36=PASS "
        f"crit_5N_7N=PASS mod32_cert=PASS q22_quartic_rank={q22_rk4} "
        f"q22_branch_ub={q22_dim} cartier_4b2_3=PASS\n"
        f"TARGET_B_hajos_8c: two_matching=11260/11260 h3=5808/256/416 "
        f"h4_p5=18432/9984/576/11328 walecki_sigs=24 "
        f"k15_k21_k23_576_decomps=PASS bag_tree_2h=PASS caps_star_frozen=PASS "
        f"euler5_gf2=64/64\n"
        f"MUTATIONS_KILLED: {killed}/{len(MUTATION_SPECS)} (CheckError-only) "
        f"CERT={digest}\n"
    )


if __name__ == "__main__":
    main()
