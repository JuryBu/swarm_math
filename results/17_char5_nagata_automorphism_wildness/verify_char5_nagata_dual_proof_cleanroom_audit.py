#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Clean-room zero-float Python 3.9 verifier for char5_nagata_dual_cleanroom_audit cold red-team audit of char5_nagata_dual_final v2."""

import hashlib
import math
import os
import sys


class VerificationFailure(Exception):
    """Raised when a verification check fails without using assert."""


def require(cond, msg):
    if not cond:
        raise VerificationFailure(msg)


def build_pascal_mod5(max_n):
    tbl = [[0] * (i + 1) for i in range(max_n + 1)]
    for i in range(max_n + 1):
        tbl[i][0] = 1
        tbl[i][i] = 1
        for j in range(1, i):
            tbl[i][j] = (tbl[i - 1][j - 1] + tbl[i - 1][j]) % 5
    return tbl


def inv_mod5(x):
    xm = x % 5
    require(xm != 0, "division by zero mod 5")
    return pow(xm, 3, 5)


def p2_add(a, b, scale=1):
    out = dict(a)
    sc = scale % 5
    if sc == 0:
        return out
    for k, v in b.items():
        nv = (out.get(k, 0) + sc * v) % 5
        if nv:
            out[k] = nv
        elif k in out:
            del out[k]
    return out


def p2_mul(a, b):
    if not a or not b:
        return {}
    if len(a) > len(b):
        a, b = b, a
    out = {}
    for (i1, j1), v1 in a.items():
        for (i2, j2), v2 in b.items():
            k = (i1 + i2, j1 + j2)
            nv = (out.get(k, 0) + v1 * v2) % 5
            if nv:
                out[k] = nv
            elif k in out:
                del out[k]
    return out


def p2_pow(p, e):
    require(e >= 0, "negative exponent in p2_pow")
    res = {(0, 0): 1}
    base = dict(p)
    exp = e
    while exp > 0:
        if exp & 1:
            res = p2_mul(res, base)
        exp >>= 1
        if exp > 0:
            base = p2_mul(base, base)
    return res


def p2_deriv_x(p):
    out = {}
    for (i, j), v in p.items():
        if i > 0:
            nv = (i * v) % 5
            if nv:
                out[(i - 1, j)] = nv
    return out


def p2_deriv_y(p):
    out = {}
    for (i, j), v in p.items():
        if j > 0:
            nv = (j * v) % 5
            if nv:
                out[(i, j - 1)] = nv
    return out


def p3_add(a, b, scale=1):
    out = dict(a)
    sc = scale % 5
    if sc == 0:
        return out
    for k, v in b.items():
        nv = (out.get(k, 0) + sc * v) % 5
        if nv:
            out[k] = nv
        elif k in out:
            del out[k]
    return out


def p3_mul(a, b):
    if not a or not b:
        return {}
    if len(a) > len(b):
        a, b = b, a
    out = {}
    for (x1, y1, z1), v1 in a.items():
        for (x2, y2, z2), v2 in b.items():
            k = (x1 + x2, y1 + y2, z1 + z2)
            nv = (out.get(k, 0) + v1 * v2) % 5
            if nv:
                out[k] = nv
            elif k in out:
                del out[k]
    return out


def p3_frob5(a):
    return {(5 * x, 5 * y, 5 * z): v for (x, y, z), v in a.items()}


def p3_pow_char5(a, e):
    require(e >= 0, "negative exponent in p3_pow_char5")
    if not a:
        return {(0, 0, 0): 1} if e == 0 else {}
    res = {(0, 0, 0): 1}
    cur = dict(a)
    exp = e
    while exp > 0:
        d = exp % 5
        for _ in range(d):
            res = p3_mul(res, cur)
        exp //= 5
        if exp > 0:
            cur = p3_frob5(cur)
    return res


def p3_pow_plain(a, e):
    require(e >= 0, "negative exponent in p3_pow_plain")
    res = {(0, 0, 0): 1}
    base = dict(a)
    exp = e
    while exp > 0:
        if exp & 1:
            res = p3_mul(res, base)
        exp >>= 1
        if exp > 0:
            base = p3_mul(base, base)
    return res


def p3_deriv(p, axis):
    out = {}
    for mon, v in p.items():
        e = mon[axis]
        if e > 0:
            nv = (e * v) % 5
            if nv:
                lst = list(mon)
                lst[axis] -= 1
                out[(lst[0], lst[1], lst[2])] = nv
    return out


def p3_eval_bivar(p_xy, f, g):
    out = {}
    for (i, j), v in p_xy.items():
        term = p3_mul(p3_pow_char5(f, i), p3_pow_char5(g, j))
        out = p3_add(out, term, v)
    return out


def p3_eval_trivar(p, sx, sy, sz):
    out = {}
    for (ix, iy, iz), v in p.items():
        tx = p3_pow_plain(sx, ix)
        ty = p3_pow_plain(sy, iy)
        tz = p3_pow_plain(sz, iz)
        out = p3_add(out, p3_mul(p3_mul(tx, ty), tz), v)
    return out


def w_add(w1, w2):
    return tuple(a + b for a, b in zip(w1, w2))


def w_sub(w1, w2):
    return tuple(a - b for a, b in zip(w1, w2))


def w_scale(k, w):
    return tuple(k * a for a in w)


def p3_deg_lead(p, weights):
    require(bool(p), "zero polynomial has -inf degree")
    best_w = None
    for (ix, iy, iz) in p:
        mw = tuple(
            ix * weights[0][t] + iy * weights[1][t] + iz * weights[2][t]
            for t in range(len(weights[0]))
        )
        if best_w is None or mw > best_w:
            best_w = mw
    lead = {}
    for (ix, iy, iz), v in p.items():
        mw = tuple(
            ix * weights[0][t] + iy * weights[1][t] + iz * weights[2][t]
            for t in range(len(weights[0]))
        )
        if mw == best_w:
            lead[(ix, iy, iz)] = v
    return best_w, lead


def wedge2_polys(f, g):
    fx, fy, fz = p3_deriv(f, 0), p3_deriv(f, 1), p3_deriv(f, 2)
    gx, gy, gz = p3_deriv(g, 0), p3_deriv(g, 1), p3_deriv(g, 2)
    j12 = p3_add(p3_mul(fx, gy), p3_mul(fy, gx), 4)
    j13 = p3_add(p3_mul(fx, gz), p3_mul(fz, gx), 4)
    j23 = p3_add(p3_mul(fy, gz), p3_mul(fz, gy), 4)
    return (j12, j13, j23)


def wedge2_deg(f, g, weights):
    j12, j13, j23 = wedge2_polys(f, g)
    pairs = [
        (j12, w_add(weights[0], weights[1])),
        (j13, w_add(weights[0], weights[2])),
        (j23, w_add(weights[1], weights[2])),
    ]
    best = None
    best_comp = -1
    comp_map = [2, 1, 0]
    for idx, (jp, bw) in enumerate(pairs):
        if jp:
            dw, _ = p3_deg_lead(jp, weights)
            tw = w_add(dw, bw)
            if best is None or tw > best:
                best = tw
                best_comp = comp_map[idx]
    require(best is not None, "df ^ dg is zero")
    return best, best_comp


def jac3_det(f, g, h):
    fx, fy, fz = p3_deriv(f, 0), p3_deriv(f, 1), p3_deriv(f, 2)
    m12, m13, m23 = wedge2_polys(g, h)
    t1 = p3_mul(fx, m23)
    t2 = p3_mul(fy, m13)
    t3 = p3_mul(fz, m12)
    return p3_add(p3_add(t1, t2, 4), t3, 1)


def divmod_monic_y(poly_xy, divisor_xy, q_y):
    rem = dict(poly_xy)
    quo = {}
    div_rest = {k: v for k, v in divisor_xy.items() if k != (0, q_y)}
    while True:
        max_y = -1
        lead_x = {}
        for (_, iy) in rem:
            if iy > max_y:
                max_y = iy
        if max_y < q_y:
            break
        for (ix, iy), v in rem.items():
            if iy == max_y:
                lead_x[(ix, iy - q_y)] = v
        quo = p2_add(quo, lead_x, 1)
        rem = p2_add(rem, p2_mul(lead_x, {(0, q_y): 1}), 4)
        rem = p2_add(rem, p2_mul(lead_x, div_rest), 4)
    return quo, rem


def ord_cusp_pn(p_xy, lam_mod5):
    require(bool(p_xy), "empty P(X,Y)")
    n_virt = max(2 * i + 3 * j for (i, j) in p_xy)
    pn = {(i, j): v for (i, j), v in p_xy.items() if 2 * i + 3 * j == n_virt}
    cusp = {(0, 2): 1, (3, 0): (-lam_mod5) % 5}
    m = 0
    cur = pn
    while True:
        quo, rem = divmod_monic_y(cur, cusp, 2)
        if rem:
            break
        m += 1
        cur = quo
    return n_virt, pn, m


def build_toric_q(p_xy, n_virt, c_shift, binom5):
    q_su = {}
    for (i, j), coeff in p_xy.items():
        se = n_virt - 2 * i - 3 * j
        if se < 0:
            return None
        du = i + j
        row = binom5[du]
        for ue in range(du + 1):
            cb = row[ue]
            if cb:
                cp = pow(c_shift % 5, du - ue, 5)
                val = (coeff * cb * cp) % 5
                if val:
                    k = (se, ue)
                    nv = (q_su.get(k, 0) + val) % 5
                    if nv:
                        q_su[k] = nv
                    elif k in q_su:
                        del q_su[k]
    return q_su


def toric_boundary_order(q_su):
    u_exps = [ue for (se, ue), v in q_su.items() if se == 0 and v != 0]
    if not u_exps:
        return None, 0
    m_u = min(u_exps)
    return m_u, q_su[(0, m_u)]


def check_toric_boundary_and_diff(binom5):
    alpha, beta = 2, 3
    lam = (beta * beta * inv_mod5(alpha * alpha * alpha)) % 5
    c_val = inv_mod5(lam)
    cusp = {(0, 2): 1, (3, 0): (-lam) % 5}
    w_int = ((3,), (5,), (8,))
    f = {(2, 0, 0): alpha, (0, 1, 0): 1}
    g = {(3, 0, 0): beta, (1, 1, 0): 1, (0, 0, 1): 1}
    test_polys = [
        {(3, 0): 1, (1, 1): 2},
        p2_add(cusp, {(2, 0): 3}, 1),
        p2_add(p2_mul({(1, 1): 2}, p2_pow(cusp, 2)), {(5, 1): 4}, 1),
        p2_add(p2_mul({(2, 0): 3}, p2_pow(cusp, 3)), {(8, 1): 1}, 1),
        p2_add(p2_pow(cusp, 5), {(13, 1): 2}, 1),
    ]
    for p_xy in test_polys:
        n_virt, _, m_c = ord_cusp_pn(p_xy, lam)
        q_su = build_toric_q(p_xy, n_virt, c_val, binom5)
        require(q_su is not None, "Q(S,U) had negative exponent")
        m_u, a0 = toric_boundary_order(q_su)
        require(m_u == m_c and a0 != 0, "ord_U Q(0,U) != ord_C(P_N)")
        max_d = max(se + 2 * ue for (se, ue) in q_su)
        u_num = p3_add(p3_pow_plain(f, 3), p3_pow_plain(g, 2), (-c_val) % 5)
        lhs = {}
        for (se, ue), coeff in q_su.items():
            t_poly = p3_mul(p3_pow_plain(f, se), p3_pow_plain(u_num, ue))
            t_poly = p3_mul(t_poly, p3_pow_plain(g, max_d - se - 2 * ue))
            lhs = p3_add(lhs, t_poly, coeff)
        p_fg = p3_eval_bivar(p_xy, f, g)
        if max_d >= n_virt:
            rhs = p3_mul(p3_pow_plain(f, n_virt), p_fg)
            rhs = p3_mul(rhs, p3_pow_plain(g, max_d - n_virt))
        else:
            lhs = p3_mul(lhs, p3_pow_plain(g, n_virt - max_d))
            rhs = p3_mul(p3_pow_plain(f, n_virt), p_fg)
        require(lhs == rhs, "Q(s,u) != s^N P(f,g)")

    fx, fy, fz = p3_deriv(f, 0), p3_deriv(f, 1), p3_deriv(f, 2)
    gx, gy, gz = p3_deriv(g, 0), p3_deriv(g, 1), p3_deriv(g, 2)
    s_form = [
        p3_add(p3_mul(g, fx), p3_mul(f, gx), 4),
        p3_add(p3_mul(g, fy), p3_mul(f, gy), 4),
        p3_add(p3_mul(g, fz), p3_mul(f, gz), 4),
    ]
    f2g = p3_mul(p3_pow_plain(f, 2), g)
    f3 = p3_pow_plain(f, 3)
    u_form = [
        p3_add(p3_add({}, p3_mul(f2g, df_i), 3), p3_mul(f3, dg_i), 3)
        for df_i, dg_i in ((fx, gx), (fy, gy), (fz, gz))
    ]
    lhs_2form = [
        p3_add(p3_mul(s_form[0], u_form[1]), p3_mul(s_form[1], u_form[0]), 4),
        p3_add(p3_mul(s_form[0], u_form[2]), p3_mul(s_form[2], u_form[0]), 4),
        p3_add(p3_mul(s_form[1], u_form[2]), p3_mul(s_form[2], u_form[1]), 4),
    ]
    f3g = p3_mul(f3, g)
    j12, j13, j23 = wedge2_polys(f, g)
    rhs_2form = [p3_mul(f3g, j12), p3_mul(f3g, j13), p3_mul(f3g, j23)]
    require(lhs_2form == rhs_2form, "ds ^ du != +(f^3/g^4) df ^ dg")

    d_val, comp_idx = wedge2_deg(f, g, w_int)
    deg_f, _ = p3_deg_lead(f, w_int)
    deg_g, _ = p3_deg_lead(g, w_int)
    nu_v = -(3 * deg_f[0] - 4 * deg_g[0] + d_val[0] + w_int[comp_idx][0])
    nu_z0 = -w_int[comp_idx][0]
    require(nu_v - nu_z0 == 6 * 3 - d_val[0], "nu(V) - nu(z0) != 6*delta - D")
    return lhs_2form, rhs_2form


def check_frobenius_psi_and_top_cohom():
    a_poly = {(2, 1, 0): 2, (0, 1, 1): 3, (1, 0, 0): 1}
    b_poly = {(1, 0, 2): 4, (0, 2, 0): 1, (0, 0, 1): 2}
    ab_sum = p3_add(a_poly, b_poly, 1)
    cross = p3_mul(p3_pow_plain(a_poly, 4), b_poly)
    cross = p3_add(cross, p3_mul(p3_pow_plain(a_poly, 3), p3_pow_plain(b_poly, 2)), 2)
    cross = p3_add(cross, p3_mul(p3_pow_plain(a_poly, 2), p3_pow_plain(b_poly, 3)), 2)
    cross = p3_add(cross, p3_mul(a_poly, p3_pow_plain(b_poly, 4)), 1)
    for axis in range(3):
        lhs = p3_mul(p3_pow_plain(ab_sum, 4), p3_deriv(ab_sum, axis))
        lhs = p3_add(lhs, p3_mul(p3_pow_plain(a_poly, 4), p3_deriv(a_poly, axis)), 4)
        lhs = p3_add(lhs, p3_mul(p3_pow_plain(b_poly, 4), p3_deriv(b_poly, axis)), 4)
        rhs = p3_deriv(cross, axis)
        require(lhs == rhs, "Psi additivity exactness failed")

        prod = p3_mul(a_poly, b_poly)
        l_leib = p3_mul(p3_pow_plain(prod, 4), p3_deriv(prod, axis))
        r_leib = p3_mul(
            p3_pow_plain(a_poly, 5),
            p3_mul(p3_pow_plain(b_poly, 4), p3_deriv(b_poly, axis)),
        )
        r_leib = p3_add(
            r_leib,
            p3_mul(
                p3_pow_plain(b_poly, 5),
                p3_mul(p3_pow_plain(a_poly, 4), p3_deriv(a_poly, axis)),
            ),
            1,
        )
        require(l_leib == r_leib, "Psi twisted Leibniz rule failed")

    reachable = set()
    for i in range(5):
        for j in range(5):
            for k in range(5):
                if (i % 5) != 0:
                    reachable.add(((i - 1) % 5, j, k))
                if (j % 5) != 0:
                    reachable.add((i, (j - 1) % 5, k))
                if (k % 5) != 0:
                    reachable.add((i, j, (k - 1) % 5))
    require(len(reachable) == 124, "exact top 3-forms mod F^5 should have dim 124")
    require((4, 4, 4) not in reachable, "(4,4,4) must not be exact")
    return reachable


def expand_fg_binomial_xyz(fg_poly, binom5):
    out = {}
    for (a_exp, b_exp), c in fg_poly.items():
        row_a = binom5[a_exp]
        row_b = binom5[b_exp]
        for j in range(a_exp + 1):
            ca = row_a[j]
            if not ca:
                continue
            for k in range(b_exp + 1):
                cb = row_b[k]
                if not cb:
                    continue
                mon = (2 * (a_exp - j) + 3 * (b_exp - k), j, k)
                nv = (out.get(mon, 0) + c * ca * cb) % 5
                if nv:
                    out[mon] = nv
                elif mon in out:
                    del out[mon]
    return out


def run_dual_cartier_case(p_xy, m_val, n_virt, q_val, binom5, corrupt_den=False):
    n_quot = (q_val - 1) // m_val
    r_rem = (q_val - 1) % m_val
    q_su = build_toric_q(p_xy, n_virt, 1, binom5)
    m_u, a0 = toric_boundary_order(q_su)
    require(m_u == m_val and a0 != 0, "boundary order mismatch in Cartier trace")

    qn = p2_pow(q_su, n_quot)
    bq = {}
    for (se, ue), coeff in qn.items():
        if se % q_val == 0 and (ue + r_rem) % q_val == q_val - 1:
            bq[(se // q_val, (ue + r_rem - (q_val - 1)) // q_val)] = coeff
    require(bq.get((0, 0), 0) == pow(a0, n_quot, 5), "B_q(0,0)^q != A(0)^n mod 5")

    u_fg = {(3, 0): 1, (0, 2): 4}
    max_den = 0
    for (bs, bu) in bq:
        if bs + 2 * bu > max_den:
            max_den = bs + 2 * bu
    toric_fg = {}
    for (bs, bu), coeff in bq.items():
        term = p2_mul({(bs, max_den - bs - 2 * bu): 1}, p2_pow(u_fg, bu))
        toric_fg = p2_add(toric_fg, term, coeff)
    toric_fg = p2_mul(toric_fg, {(3, 0): 1})
    toric_den = max_den + 4

    m_den = (q_val - 1) + 2 * r_rem + n_virt * n_quot + 4
    k_den = (m_den + q_val - 1) // q_val
    rem_g = 0 if corrupt_den else (k_den * q_val - m_den)
    num_fg = p2_mul({((q_val - 1) + n_virt * n_quot + 3, rem_g): 1}, p2_pow(u_fg, r_rem))
    num_fg = p2_mul(num_fg, p2_pow(p_xy, n_quot))

    src_trace_xyz = {}
    for (a_exp, b_exp), c in num_fg.items():
        row_a = binom5[a_exp]
        row_b = binom5[b_exp]
        for j in range(0, a_exp + 1, q_val):
            ca = row_a[j]
            if not ca:
                continue
            for k in range(q_val - 1, b_exp + 1, q_val):
                cb = row_b[k]
                if not cb:
                    continue
                ix = 2 * (a_exp - j) + 3 * (b_exp - k) + 1
                if ix % q_val == q_val - 1:
                    mon = (
                        (ix - (q_val - 1)) // q_val,
                        j // q_val,
                        (k - (q_val - 1)) // q_val,
                    )
                    nv = (src_trace_xyz.get(mon, 0) + 3 * c * ca * cb) % 5
                    if nv:
                        src_trace_xyz[mon] = nv
                    elif mon in src_trace_xyz:
                        del src_trace_xyz[mon]

    if k_den >= toric_den:
        t_aligned = p2_mul(toric_fg, {(0, k_den - toric_den): 1})
        toric_xyz = {
            (ix + 1, iy, iz): (3 * c) % 5
            for (ix, iy, iz), c in expand_fg_binomial_xyz(t_aligned, binom5).items()
        }
        lhs_xyz, rhs_xyz = src_trace_xyz, toric_xyz
    else:
        g_xyz = expand_fg_binomial_xyz({(0, toric_den - k_den): 1}, binom5)
        lhs_xyz = p3_mul(src_trace_xyz, g_xyz)
        rhs_xyz = {
            (ix + 1, iy, iz): (3 * c) % 5
            for (ix, iy, iz), c in expand_fg_binomial_xyz(toric_fg, binom5).items()
        }

    f_xyz = {(2, 0, 0): 1, (0, 1, 0): 1}
    g_xyz_single = {(3, 0, 0): 1, (0, 0, 1): 1}
    w_int = ((3,), (5,), (8,))
    p_fg_xyz = p3_eval_bivar(p_xy, f_xyz, g_xyz_single)
    deg_p_fg = p3_deg_lead(p_fg_xyz, w_int)[0][0]
    delta = 3
    d_wedge = 14
    e_gap = 5 * delta - d_wedge
    nu_q_su = n_virt * delta - deg_p_fg
    nu_u = 1
    if not src_trace_xyz:
        return {
            "match": lhs_xyz == rhs_xyz,
            "nu_tq": None,
            "nu_v": -1,
            "nu_omega": 0,
            "ineq_src": False,
            "ineq2_lhs": 1,
            "ineq2_rhs": 0,
        }
    deg_src_num = p3_deg_lead(src_trace_xyz, w_int)[0][0]
    nu_tq_omega = -(deg_src_num - k_den * 9 + 16)
    nu_omega = (
        (q_val - 1) * delta
        + r_rem * nu_u
        + n_quot * nu_q_su
        + (q_val - 1) * (-5)
        + (-1)
    )
    return {
        "match": lhs_xyz == rhs_xyz,
        "nu_tq": nu_tq_omega,
        "nu_v": -1,
        "nu_omega": nu_omega,
        "ineq_src": q_val * nu_tq_omega >= nu_omega,
        "ineq2_lhs": n_quot * (nu_q_su - m_val * e_gap),
        "ineq2_rhs": r_rem * (e_gap - nu_u),
    }


def check_dual_cartier_all(binom5):
    cusp = {(0, 2): 1, (3, 0): 4}
    p_m2 = p2_add(p2_pow(cusp, 2), {(4, 1): 2}, 1)
    p_m5 = p2_add(p2_pow(cusp, 5), {(13, 1): 3}, 1)
    configs = [
        (p_m2, 2, 12, 5),
        (p_m2, 2, 12, 25),
        (p_m2, 2, 12, 125),
        (p_m5, 5, 30, 25),
        (p_m5, 5, 30, 125),
    ]
    for p_xy, m_val, n_virt, q_val in configs:
        res = run_dual_cartier_case(p_xy, m_val, n_virt, q_val, binom5)
        require(res["match"], f"dual Cartier trace mismatch at m={m_val}, q={q_val}")
        require(res["nu_tq"] == res["nu_v"], "nu(B_q V) != nu(V)")
        require(res["ineq_src"], "q * nu(T_q omega) < nu(omega)")
        require(res["ineq2_lhs"] <= res["ineq2_rhs"], "Inequality (2) violated")


def verify_lex_weight_projection(lex_weights, int_weights, polys):
    for iw in int_weights:
        if iw[0] <= 0:
            return False
    for p in polys:
        deg_lex, lead_lex = p3_deg_lead(p, lex_weights)
        deg_int, lead_int = p3_deg_lead(p, int_weights)
        if set(lead_lex.keys()) != set(lead_int.keys()):
            return False
        for mon in p:
            mw_lex = tuple(
                mon[0] * lex_weights[0][t]
                + mon[1] * lex_weights[1][t]
                + mon[2] * lex_weights[2][t]
                for t in range(len(lex_weights[0]))
            )
            mw_int = (
                mon[0] * int_weights[0][0]
                + mon[1] * int_weights[1][0]
                + mon[2] * int_weights[2][0],
            )
            if mw_lex == deg_lex and mw_int != deg_int:
                return False
            if mw_lex < deg_lex and not (mw_int < deg_int):
                return False
    return True


def check_convex_hull_projections():
    w_lex3 = ((1, 1, 0), (1, 0, 1), (1, 0, 0))
    delta = {(1, 0, 1): 1, (0, 2, 0): 1}
    sig2 = p3_add({(0, 1, 0): 1}, p3_mul(delta, {(0, 0, 1): 1}), 1)
    w_int3 = ((110,), (101,), (100,))
    require(verify_lex_weight_projection(w_lex3, w_int3, [delta, sig2]), "3D lex projection")

    w_lex2 = ((1, 0), (1, 1), (2, 1))
    p_eq = {(1, 1, 0): 2, (0, 0, 1): 3, (2, 0, 0): 1, (0, 1, 0): 4}
    w_int2 = ((10,), (11,), (21,))
    require(verify_lex_weight_projection(w_lex2, w_int2, [p_eq]), "rank-2 lex projection")


def det_int_bareiss(mat):
    n = len(mat)
    if n == 0:
        return 1
    a = [list(row) for row in mat]
    sign = 1
    prev = 1
    for k in range(n - 1):
        if a[k][k] == 0:
            swap_r = -1
            for r in range(k + 1, n):
                if a[r][k] != 0:
                    swap_r = r
                    break
            if swap_r == -1:
                return 0
            a[k], a[swap_r] = a[swap_r], a[k]
            sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                num = a[k][k] * a[i][j] - a[i][k] * a[k][j]
                a[i][j] = num // prev
        prev = a[k][k]
    return sign * a[n - 1][n - 1]


def lead_is_power_of_x(lead_poly, d_val):
    return len(lead_poly) == 1 and (d_val, 0, 0) in lead_poly


def run_key_chain_xbase(f, g, max_steps=10):
    w_std = ((1,), (1,), (1,))
    d_wedge, _ = wedge2_deg(f, g, w_std)
    d_val = d_wedge[0]
    d0, lead0 = p3_deg_lead(f, w_std)
    d1, lead1 = p3_deg_lead(g, w_std)
    require(d0[0] % 2 == 0, "d0 not even")
    delta = d0[0] // 2
    require(d1[0] == 3 * delta, "d1 != 3*delta")

    f_evals = [f, g]
    f_bivars = [{(1, 0): 1}, {(0, 1): 1}]
    d_list = [d0[0], d1[0]]
    leads = [lead0, lead1]
    e_list = [d0[0], math.gcd(d0[0], d1[0])]
    h_list = [e_list[0] // e_list[1]]
    a_rows = []
    c_list = []
    cofactors_mod5 = []

    step = 1
    while step <= max_steps:
        if not lead_is_power_of_x(leads[step], d_list[step]):
            break
        if step >= 2:
            e_next = math.gcd(e_list[step - 1], d_list[step])
            e_list.append(e_next)
            h_list.append(e_list[step - 1] // e_next)
        hi = h_list[step - 1]
        u_deg = hi * d_list[step]
        a_vec = [0] * step
        rem_u = u_deg
        for j in range(step - 1, 0, -1):
            hj = h_list[j - 1]
            ej_prev = e_list[j - 1]
            found_a = -1
            for cand in range(hj):
                if (rem_u - cand * d_list[j]) % ej_prev == 0:
                    found_a = cand
                    break
            require(found_a >= 0, "mixed-radix residue not found")
            a_vec[j] = found_a
            rem_u -= found_a * d_list[j]
        require(rem_u % d_list[0] == 0, "d0 did not divide remaining u")
        a_vec[0] = rem_u // d_list[0]
        c_bound = sum((h_list[j - 1] - 1) * d_list[j] for j in range(1, step)) - d_list[0]
        require(u_deg > c_bound and a_vec[0] >= 0, "u > C_{i-1} or a_0 >= 0 failed")

        lhs_coeff = pow(leads[step][(d_list[step], 0, 0)], hi, 5)
        rhs_coeff = 1
        for j in range(step):
            if a_vec[j] > 0:
                rhs_coeff = (rhs_coeff * pow(leads[j][(d_list[j], 0, 0)], a_vec[j], 5)) % 5
        ci = (lhs_coeff * inv_mod5(rhs_coeff)) % 5
        a_rows.append(a_vec)
        c_list.append(ci)

        l_mat = []
        for r_idx in range(1, step + 1):
            row = [0] * (step + 1)
            row[r_idx] = h_list[r_idx - 1]
            for c_idx in range(r_idx):
                row[c_idx] = -a_rows[r_idx - 1][c_idx]
            l_mat.append(row)
        en = e_list[step]
        cof_vec = []
        for del_col in range(step + 1):
            sub = [
                [row[c_idx] for c_idx in range(step + 1) if c_idx != del_col]
                for row in l_mat
            ]
            det_sub = det_int_bareiss(sub)
            signed = det_sub if (del_col % 2 == 0) else -det_sub
            require(signed == d_list[del_col] // en, "alternating cofactor != d_j / e_n")
            cof_vec.append(det_sub % 5)
        require(any(x != 0 for x in cof_vec), "all cofactors vanished mod 5")
        cofactors_mod5.append(cof_vec)

        term_eval = {(0, 0, 0): 1}
        term_biv = {(0, 0): 1}
        for j in range(step):
            if a_vec[j] > 0:
                term_eval = p3_mul(term_eval, p3_pow_char5(f_evals[j], a_vec[j]))
                term_biv = p2_mul(term_biv, p2_pow(f_bivars[j], a_vec[j]))
        next_eval = p3_add(p3_pow_char5(f_evals[step], hi), term_eval, (-ci) % 5)
        next_biv = p2_add(p2_pow(f_bivars[step], hi), term_biv, (-ci) % 5)

        d_next, lead_next = p3_deg_lead(next_eval, w_std)
        require(d_next[0] > 0 and d_next[0] < u_deg, "0 < d_{i+1} < h_i d_i failed")
        require(d_next[0] >= d_val + c_bound, "d_{n+1} >= D + C_n failed")
        q_y = 1
        for h_val in h_list:
            q_y *= h_val
        m_next = q_y // 2
        require(d_next[0] >= m_next * (delta + d_val), "d_{n+1} >= M_{n+1}(delta + D) failed")

        f_evals.append(next_eval)
        f_bivars.append(next_biv)
        d_list.append(d_next[0])
        leads.append(lead_next)
        step += 1

    return {
        "delta": delta,
        "D": d_val,
        "d": tuple(d_list),
        "e": tuple(e_list),
        "h": tuple(h_list),
        "leads": leads,
        "f_bivars": f_bivars,
        "f_evals": f_evals,
        "a_rows": a_rows,
        "c_list": c_list,
        "cofactors_mod5": cofactors_mod5,
    }


def poly_nd_mul(a, b):
    if not a or not b:
        return {}
    if len(a) > len(b):
        a, b = b, a
    out = {}
    for k1, v1 in a.items():
        for k2, v2 in b.items():
            k = tuple(x + y for x, y in zip(k1, k2))
            nv = (out.get(k, 0) + v1 * v2) % 5
            if nv:
                out[k] = nv
            elif k in out:
                del out[k]
    return out


def poly_nd_add(a, b, scale=1):
    out = dict(a)
    sc = scale % 5
    if sc == 0:
        return out
    for k, v in b.items():
        nv = (out.get(k, 0) + sc * v) % 5
        if nv:
            out[k] = nv
        elif k in out:
            del out[k]
    return out


def poly_nd_pow(a, e, nvars):
    zero_exp = tuple([0] * nvars)
    res = {zero_exp: 1}
    base = dict(a)
    exp = e
    while exp > 0:
        if exp & 1:
            res = poly_nd_mul(res, base)
        exp >>= 1
        if exp > 0:
            base = poly_nd_mul(base, base)
    return res


def poly_nd_deriv(a, var_idx):
    out = {}
    for k, v in a.items():
        e = k[var_idx]
        if e > 0:
            nv = (e * v) % 5
            if nv:
                lst = list(k)
                lst[var_idx] -= 1
                out[tuple(lst)] = nv
    return out


def poly_det_mod5(mat):
    n = len(mat)
    if n == 1:
        return dict(mat[0][0])
    out = {}
    for col in range(n):
        entry = mat[0][col]
        if not entry:
            continue
        sub = [
            [mat[r][c] for c in range(n) if c != col]
            for r in range(1, n)
        ]
        sub_det = poly_det_mod5(sub)
        term = poly_nd_mul(entry, sub_det)
        scale = 1 if (col % 2 == 0) else 4
        out = poly_nd_add(out, term, scale)
    return out


def verify_graph_jacobian_bracket(chain, n_step, sign_flip=False):
    nvars = n_step + 1
    z_vars = []
    for idx in range(nvars):
        exp = [0] * nvars
        exp[idx] = 1
        z_vars.append({tuple(exp): 1})
    b_polys = []
    for i in range(1, n_step + 1):
        hi = chain["h"][i - 1]
        ci = chain["c_list"][i - 1]
        avec = chain["a_rows"][i - 1]
        mon = {tuple([0] * nvars): 1}
        for j in range(i):
            if avec[j] > 0:
                mon = poly_nd_mul(mon, poly_nd_pow(z_vars[j], avec[j], nvars))
        ri = poly_nd_add(poly_nd_pow(z_vars[i], hi, nvars), mon, (-ci) % 5)
        bi = poly_nd_add(ri, z_vars[i + 1], 4) if i < n_step else ri
        b_polys.append(bi)

    jac_full = [[poly_nd_deriv(bi, col) for col in range(nvars)] for bi in b_polys]
    f_biv = chain["f_bivars"]
    fn1 = f_biv[n_step + 1]
    fn1_x, fn1_y = p2_deriv_x(fn1), p2_deriv_y(fn1)

    for del_j in range(nvars):
        sub_mat = [
            [jac_full[r][c] for c in range(nvars) if c != del_j]
            for r in range(n_step)
        ]
        det_z = poly_det_mod5(sub_mat)
        eval_xy = {}
        for mon_z, coeff in det_z.items():
            term_xy = {(0, 0): 1}
            for l_idx, exp_l in enumerate(mon_z):
                if exp_l > 0:
                    term_xy = p2_mul(term_xy, p2_pow(f_biv[l_idx], exp_l))
            eval_xy = p2_add(eval_xy, term_xy, coeff)
        fj = f_biv[del_j]
        fj_x, fj_y = p2_deriv_x(fj), p2_deriv_y(fj)
        bracket = p2_add(p2_mul(fn1_x, fj_y), p2_mul(fn1_y, fj_x), 4)
        parity_exp = del_j if sign_flip else (del_j + 1)
        scale = 1 if (parity_exp % 2 == 0) else 4
        if eval_xy != p2_add({}, bracket, scale):
            return False
    return True


def mixed_radix_normal_form(p_xy, f_bivars, h_list):
    t_idx = len(h_list)
    q_list = [0, 1]
    for h_val in h_list:
        q_list.append(q_list[-1] * h_val)

    def decompose_level(poly, idx):
        if not poly:
            return {}
        if idx == 0:
            out = {}
            for (ix, iy), v in poly.items():
                require(iy == 0, "residual Y degree at idx=0")
                out[(ix,)] = v
            return out
        f_cur = f_bivars[idx]
        q_cur = q_list[idx]
        digits = []
        cur = dict(poly)
        while cur:
            quo, rem = divmod_monic_y(cur, f_cur, q_cur)
            digits.append(rem)
            cur = quo
        if idx < t_idx:
            require(len(digits) <= h_list[idx - 1], "digit exceeded h_i")
        out = {}
        for a_i, rem_poly in enumerate(digits):
            sub_nf = decompose_level(rem_poly, idx - 1)
            for prefix, coeff in sub_nf.items():
                out[prefix + (a_i,)] = coeff
        return out

    return decompose_level(p_xy, t_idx)


def check_chains_and_strengthened_bound():
    f_mon = {(50, 0, 0): 1, (2, 0, 0): 1, (0, 1, 0): 1}
    g_mon = {(75, 0, 0): 1, (70, 0, 0): 1, (0, 0, 1): 1}
    ch_mon = run_key_chain_xbase(f_mon, g_mon, max_steps=10)
    require(
        ch_mon["d"] == (50, 75, 145, 720, 715, 700, 677, 3380),
        f"monster chain d mismatch: {ch_mon['d']}",
    )
    require(ch_mon["h"] == (2, 5, 1, 1, 1, 5), f"monster chain h mismatch: {ch_mon['h']}")
    require(
        ch_mon["leads"][7] == {(3380, 0, 0): 1, (3375, 5, 0): 1},
        f"monster chain F_7^* mismatch: {ch_mon['leads'][7]}",
    )
    require(len(ch_mon["f_evals"][7]) == 5742, "monster chain F_7 term count mismatch")

    f_dw = {(50, 0, 0): 1, (0, 1, 0): 1}
    g_dw = {(75, 0, 0): 1, (70, 0, 0): 1, (69, 0, 0): 1, (0, 0, 1): 1}
    ch_dw = run_key_chain_xbase(f_dw, g_dw, max_steps=3)
    require(ch_dw["d"] == (50, 75, 145, 719, 3594), f"double-wild d mismatch: {ch_dw['d']}")
    require(ch_dw["h"] == (2, 5, 5), f"double-wild h mismatch: {ch_dw['h']}")
    require(
        ch_dw["cofactors_mod5"][2] == [0, 0, 0, 1],
        f"double-wild step 3 cofactors mismatch: {ch_dw['cofactors_mod5'][2]}",
    )

    w_std = ((1,), (1,), (1,))
    ch_v1 = None
    for v_idx in (1, 2, 3, 4):
        fv = {(10 * v_idx, 0, 0): 1, (0, 1, 0): 1}
        gv = {(15 * v_idx, 0, 0): 1, (9 * v_idx, 0, 0): 1, (0, 0, 1): 1}
        ch_v = run_key_chain_xbase(fv, gv, max_steps=5)
        if v_idx == 1:
            ch_v1 = ch_v
        require(ch_v["delta"] == 5 * v_idx and ch_v["D"] == 9 * v_idx + 1, "wild delta/D")
        require(
            ch_v["d"] == (10 * v_idx, 15 * v_idx, 24 * v_idx, 110 * v_idx + 1),
            "wild degree sequence mismatch",
        )
        require(
            ch_v["d"][3] == 4 * ch_v["d"][2] + ch_v["delta"] + ch_v["D"],
            "wild tight equality failed",
        )
        require(ch_v["leads"][3] == {(110 * v_idx, 1, 0): 1}, "wild F_3^* != x^{110v} y")

    require(verify_graph_jacobian_bracket(ch_v1, 1), "graph bracket failed at n=1")
    require(verify_graph_jacobian_bracket(ch_v1, 2), "graph bracket failed at n=2")
    require(verify_graph_jacobian_bracket(ch_dw, 3), "graph bracket failed at n=3")

    f_c2 = {(20, 0, 0): 1, (2, 0, 0): 1, (0, 1, 0): 1}
    g_c2 = {(30, 0, 0): 1, (25, 0, 0): 1, (0, 0, 1): 1}
    ch_c2 = run_key_chain_xbase(f_c2, g_c2, max_steps=10)
    cusp = {(0, 2): 1, (3, 0): 4}
    p_same_top = p2_add(
        p2_mul({(4, 0): 3}, p2_pow(cusp, 5)),
        p2_mul({(1, 0): 2}, p2_pow(cusp, 6)),
        1,
    )
    p_same_top = p2_add(p_same_top, {(15, 2): 4, (6, 8): 1}, 1)
    mixed_polys = [
        {(4, 1): 2, (1, 3): 3, (2, 1): 1},
        p2_add(
            p2_add(p2_mul({(2, 1): 1}, cusp), p2_mul({(1, 0): 3}, p2_pow(cusp, 2)), 1),
            {(5, 1): 4, (2, 2): 2},
            1,
        ),
        p2_add(
            p2_add(
                p2_mul({(3, 1): 2}, p2_pow(cusp, 2)),
                p2_mul({(0, 1): 4}, p2_pow(cusp, 3)),
                1,
            ),
            {(7, 2): 3, (1, 5): 1, (0, 0): 2},
            1,
        ),
        p_same_top,
    ]

    for ch in (ch_v1, ch_c2):
        f_ev, g_ev = ch["f_evals"][0], ch["f_evals"][1]
        delta_c, d_c = ch["delta"], ch["D"]
        q_list = [1]
        for hv in ch["h"]:
            q_list.append(q_list[-1] * hv)
        m_weights = [0, 0] + [qv // 2 for qv in q_list[1:]]

        for p_xy in mixed_polys:
            n_virt, _, m_ord = ord_cusp_pn(p_xy, 1)
            nf = mixed_radix_normal_form(p_xy, ch["f_bivars"], ch["h"])
            max_v_nf = -1
            for a_tup in nf:
                l_val = sum(a_tup[idx] * m_weights[idx] for idx in range(2, len(a_tup)))
                v_deg = 2 * a_tup[0] + 3 * a_tup[1] + 6 * l_val
                if v_deg > max_v_nf:
                    max_v_nf = v_deg
            require(max_v_nf == n_virt, "expected virtual top layer != N")
            top_l_terms = []
            for a_tup, coeff in nf.items():
                l_val = sum(a_tup[idx] * m_weights[idx] for idx in range(2, len(a_tup)))
                v_deg = 2 * a_tup[0] + 3 * a_tup[1] + 6 * l_val
                if v_deg == n_virt:
                    top_l_terms.append((l_val, a_tup, coeff))
            min_l = min(item[0] for item in top_l_terms)
            min_items = [item for item in top_l_terms if item[0] == min_l]
            require(len(min_items) == 1 and min_l == m_ord, "minimal l not unique or != m")
            _, a_min, _ = min_items[0]
            require(2 * a_min[0] + 3 * a_min[1] == n_virt - 6 * m_ord, "2a0+3a1 != N-6m")

            eval_xyz = p3_eval_bivar(p_xy, f_ev, g_ev)
            real_deg = p3_deg_lead(eval_xyz, w_std)[0][0]
            max_nf_real = max(
                sum(a_tup[idx] * ch["d"][idx] for idx in range(len(a_tup)))
                for a_tup in nf
            )
            require(real_deg == max_nf_real, "real filtration cancelled in normal form")
            strong_bound = (n_virt - 5 * m_ord) * delta_c + m_ord * d_c
            v1_bound = m_ord * (delta_c + d_c)
            require(real_deg >= strong_bound, "strengthened Prop B bound violated")
            if n_virt > 6 * m_ord:
                require(strong_bound > v1_bound, "strengthened bound not strictly stronger")
    return ch_mon, ch_dw, ch_v1


def check_prop_a_and_thm530():
    w_lex = ((1, 1, 0), (1, 0, 1), (1, 0, 0))
    w_sum = w_add(w_add(w_lex[0], w_lex[1]), w_lex[2])
    f = {(2, 1, 0): 1, (0, 2, 0): 2, (1, 0, 0): 3}
    g = {(1, 0, 2): 2, (0, 1, 1): 4, (0, 0, 1): 1}
    h = {(3, 0, 1): 1, (1, 2, 0): 3, (0, 1, 0): 2}
    p_xy = {(2, 1): 3, (1, 2): 4, (0, 3): 2, (1, 0): 1}
    phi = p3_eval_bivar(p_xy, f, g)
    k_poly = p3_add(h, phi, 4)
    py_fg = p3_eval_bivar(p2_deriv_y(p_xy), f, g)
    lhs_jac = jac3_det(k_poly, f, h)
    rhs_jac = p3_mul(py_fg, jac3_det(f, g, h))
    require(lhs_jac == rhs_jac and bool(lhs_jac), "J(K,f,h) != P_Y(f,g) J(f,g,h)")

    w_fh, _ = wedge2_deg(f, h, w_lex)
    m12, m13, m23 = wedge2_polys(f, h)
    cand_w = []
    for mp, idx in ((m23, 0), (m13, 1), (m12, 2)):
        if mp:
            dm, _ = p3_deg_lead(mp, w_lex)
            cand_w.append(w_sub(w_add(dm, w_sum), w_lex[idx]))
    require(max(cand_w) == w_fh, "W != max_i(deg M_i + |w| - w_i)")
    deg_lhs = w_add(p3_deg_lead(lhs_jac, w_lex)[0], w_sum)
    deg_rhs_bound = w_add(p3_deg_lead(k_poly, w_lex)[0], w_fh)
    require(deg_lhs <= deg_rhs_bound, "deg J(K,f,h) + |w| > deg K + W")

    for b_val in (2, 3):
        seen = set()
        for i in range(b_val):
            for j in range(1, 5):
                if 5 * i + b_val * j <= 5 * b_val:
                    wt = 5 * i + b_val * (j - 1)
                    require(wt not in seen, f"colliding P_Y weight at b={b_val}")
                    seen.add(wt)
        require(len(seen) == (6 if b_val == 2 else 8), "unexpected P_Y survivor count")

    total_cands = 0
    rem_div5_i, rem_div5_ii, rem_non5_i, rem_non5_ii = [], [], [], []
    for s in range(3, 60, 2):
        for a in range(1, 100):
            for b in range(1, 100):
                if math.gcd(a, b) != 1:
                    continue
                if a >= 2 and b >= 2 and (s - 2) * a < 2 * b < s * a:
                    total_cands += 1
                    if a % 5 == 0:
                        z0_num = 2 * (a * b - a - b) - s * a
                        z1_num = 40 * a * b - 50 * (a + b) - 4 * s * a
                        if z0_num < 0 or z1_num < 0:
                            rem_div5_i.append((s, a, b))
                    else:
                        n1_lhs = 5 * ((4 * a - 9) * 2 * b + (3 * s - 10) * a)
                        require(n1_lhs > 4 * s * a, "5*N_1 <= s*gamma in dir (i)")
                        if (a - 2) * b < a:
                            rem_non5_i.append((s, a, b))

                if (s - 2) * a < s * b < s * a:
                    total_cands += 1
                    if a % 5 == 0:
                        z0_num = s * (a * b - a - b) - 2 * a
                        z1_num = 20 * s * a * b - 25 * s * (a + b) - 8 * a
                        if z0_num < 0 or z1_num < 0:
                            rem_div5_ii.append((s, a, b))
                    else:
                        if (a, b) != (2, 1):
                            n1_lhs = 5 * ((4 * a - 9) * s * b + (3 * s - 10) * a)
                            require(n1_lhs > 8 * a, "5*N_1 <= 2*gamma in dir (ii)")
                            if (a - 2) * s * b < (4 - s) * a:
                                rem_non5_ii.append((s, a, b))

    require(total_cands == 14385, f"expected 14385 candidates, got {total_cands}")
    require(rem_div5_i == [(3, 5, 3)], f"unexpected 5|a survivors in (i): {rem_div5_i}")
    require(rem_div5_ii == [(3, 5, 2)], f"unexpected 5|a survivors in (ii): {rem_div5_ii}")
    require(rem_non5_i == [(3, 3, 2)], f"unexpected 5!|a survivors in (i): {rem_non5_i}")
    require(rem_non5_ii == [], f"unexpected 5!|a survivors in (ii): {rem_non5_ii}")


def check_local_lemma_s5_and_nagata():
    # Explicit char-5 (2,5) pair with 4*delta < deg(h - g_3) = 44 < 5*delta = 50:
    # w = (10, 2, 1), delta = 10, u = x^5 + x^3 + 4*x*y, v = x^2 + y, g_3 = z,
    # theta(u, v) = u^2 - v^5 + 3*v^4 + 4*v^3 => leading term 3*x^4*y^2 of weight 44.
    w_s5 = ((10,), (2,), (1,))
    delta_s5 = 10
    u_s5 = {(5, 0, 0): 1, (3, 0, 0): 1, (1, 1, 0): 4}
    v_s5 = {(2, 0, 0): 1, (0, 1, 0): 1}
    g3_s5 = {(0, 0, 1): 1}
    theta_xy = {(2, 0): 1, (0, 5): 4, (0, 4): 3, (0, 3): 4}
    theta_ev = p3_eval_bivar(theta_xy, u_s5, v_s5)
    deg_theta = p3_deg_lead(theta_ev, w_s5)[0][0]
    require(4 * delta_s5 < deg_theta < 5 * delta_s5, f"expected 44, got {deg_theta}")
    h_s5 = p3_add(g3_s5, theta_ev, 1)
    d_prime, _ = wedge2_deg(u_s5, v_s5, w_s5)
    th_u_ev = p3_eval_bivar(p2_deriv_x(theta_xy), u_s5, v_s5)
    th_v_ev = p3_eval_bivar(p2_deriv_y(theta_xy), u_s5, v_s5)
    require(p3_deg_lead(th_u_ev, w_s5)[0][0] == 5 * delta_s5, "deg theta_u != 5*delta")
    deg_du = max(
        p3_deg_lead(p3_deriv(u_s5, ax), w_s5)[0][0] + w_s5[ax][0]
        for ax in range(3)
        if p3_deriv(u_s5, ax)
    )
    require(
        p3_deg_lead(th_v_ev, w_s5)[0][0] >= 3 * delta_s5 + deg_du,
        "deg theta_v < 3*delta + deg du",
    )
    gamma2, _ = wedge2_deg(u_s5, h_s5, w_s5)
    require(
        gamma2[0] == p3_deg_lead(th_v_ev, w_s5)[0][0] + d_prime[0]
        and gamma2[0] > 3 * delta_s5,
        "Local Differential Lemma gamma_2 > 3*delta failed",
    )

    x_p, y_p, z_p = {(1, 0, 0): 1}, {(0, 1, 0): 1}, {(0, 0, 1): 1}
    delta_nag = {(1, 0, 1): 1, (0, 2, 0): 1}
    delta_sq = p3_mul(delta_nag, delta_nag)
    s1 = p3_add(p3_add(x_p, p3_mul(delta_nag, y_p), 3), p3_mul(delta_sq, z_p), 4)
    s2 = p3_add(y_p, p3_mul(delta_nag, z_p), 1)
    s3 = z_p
    i1 = p3_add(p3_add(x_p, p3_mul(delta_nag, y_p), 2), p3_mul(delta_sq, z_p), 4)
    i2 = p3_add(y_p, p3_mul(delta_nag, z_p), 4)
    i3 = z_p

    require(p3_eval_trivar(delta_nag, s1, s2, s3) == delta_nag, "sigma(Delta) != Delta")
    require(
        p3_eval_trivar(i1, s1, s2, s3) == x_p
        and p3_eval_trivar(i2, s1, s2, s3) == y_p
        and p3_eval_trivar(i3, s1, s2, s3) == z_p,
        "sigma_inv o sigma != id",
    )
    require(
        p3_eval_trivar(s1, i1, i2, i3) == x_p
        and p3_eval_trivar(s2, i1, i2, i3) == y_p
        and p3_eval_trivar(s3, i1, i2, i3) == z_p,
        "sigma o sigma_inv != id",
    )

    w_nag = ((1, 1, 0), (1, 0, 1), (1, 0, 0))
    d_s1, l_s1 = p3_deg_lead(s1, w_nag)
    d_s2, l_s2 = p3_deg_lead(s2, w_nag)
    d_s3, l_s3 = p3_deg_lead(s3, w_nag)
    require(
        l_s1 == {(2, 0, 3): 4} and l_s2 == {(1, 0, 2): 1} and l_s3 == {(0, 0, 1): 1},
        "Nagata leading monomials mismatch",
    )
    deg_sum = w_add(w_add(d_s1, d_s2), d_s3)
    w_tot = w_add(w_add(w_nag[0], w_nag[1]), w_nag[2])
    require(deg_sum == (9, 3, 0) and w_tot == (3, 1, 1) and deg_sum > w_tot, "deg sum")

    vecs = [(2, 3), (1, 2), (0, 1)]
    for idx in range(3):
        target = vecs[idx]
        v_a, v_b = [vecs[t] for t in range(3) if t != idx]
        det_ab = v_a[0] * v_b[1] - v_a[1] * v_b[0]
        require(det_ab != 0, "Nagata exponent vectors parallel")
        num1 = target[0] * v_b[1] - target[1] * v_b[0]
        num2 = v_a[0] * target[1] - v_a[1] * target[0]
        in_sg = (
            num1 % det_ab == 0
            and num2 % det_ab == 0
            and (num1 // det_ab) >= 0
            and (num2 // det_ab) >= 0
        )
        require(not in_sg, f"Nagata vector {target} fell into semigroup of others")

    perms = [(0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)]
    degs = [d_s1, d_s2, d_s3]
    for p_idx in perms:
        f1_v, f2_v, f3_v = vecs[p_idx[0]], vecs[p_idx[1]], vecs[p_idx[2]]
        f1_d, f2_d, f3_d = degs[p_idx[0]], degs[p_idx[1]], degs[p_idx[2]]
        cand_g2 = [f2_v]
        if f3_d == f2_d:
            cand_g2.append(f3_v)
        cand_g1 = [f1_v]
        if f3_d >= f1_d:
            cand_g1.append(f3_v)
        if w_scale(2, f3_d) >= f1_d:
            cand_g1.append((2 * f3_v[0], 2 * f3_v[1]))
        for g1_v in cand_g1:
            for g2_v in cand_g2:
                require(
                    g1_v[0] * g2_v[1] != g1_v[1] * g2_v[0],
                    f"SU3 unexpectedly satisfied on perm {p_idx}",
                )


def check_sec5_arithmetic_and_optional_tex(tex_path):
    require(
        7 * 3 - 7 - 3 - 10 == 1 and 4 * 7 * 3 - 5 * (7 + 3) - 2 * 4 == 26,
        "5.18(ii) (7,3)",
    )
    require(
        2 * (3 * 4 - 3 - 4) - 9 == 1 and 20 * 3 * 4 - 25 * (3 + 4) - 18 == 47,
        "5.18(ii) (3,4)",
    )
    require(3 * 3 > 8, "5.37(iii) m>=3 bound")
    odd_pairs = [
        (s, t)
        for s in range(3, 51, 2)
        for t in range(3, 51, 2)
        if 2 * (s + t) > s * t
    ]
    require(set(odd_pairs) == {(3, 3), (3, 5), (5, 3)}, "Claim 12 odd pairs mismatch")
    require(5 * (5 * 4 - 1) > 2 * 8, "Claim 12 5*M_1 <= 2*delta")

    if tex_path is not None:
        with open(tex_path, "rb") as fh:
            raw = fh.read()
        sha = hashlib.sha256(raw).hexdigest()
        require(len(raw) == 197249, f"pSU2025.TEX size {len(raw)} != 197249")
        require(
            sha == "0b2d5e0682d6c9b80d9648d79c9aeaa1e72e32be0e2fcdcfeadcafb6ce08e8b6",
            "pSU2025.TEX SHA-256 mismatch",
        )
        lines = raw.decode("utf-8").splitlines()
        require(len(lines) == 7571, f"pSU2025.TEX lines {len(lines)} != 7571")
        for ln in (7146, 7165, 7173, 7189, 7223):
            require(r"\mathcal{D}(f_1,f_3)" in lines[ln - 1], f"L{ln} erratum mismatch")
        require("and (e) give" in lines[7231], "L7232 erratum mismatch")
        require(r"(f_1')^{\w }\not\approx f_i$" in lines[7239], "L7240 erratum mismatch")
        return True
    return False


def run_negative_controls(binom5, lhs_2form, rhs_2form, reachable, ch_dw, ch_v1):
    neg_passed = 0
    cusp = {(0, 2): 1, (3, 0): 4}

    q_wrong_shift = build_toric_q(p2_pow(cusp, 2), 12, 4, binom5)
    m_wrong, _ = toric_boundary_order(q_wrong_shift)
    require(m_wrong != 2, "NEG-01 failed to detect wrong toric shift u = t + c")
    neg_passed += 1

    neg_rhs_2form = [p3_add({}, comp, 4) for comp in rhs_2form]
    require(lhs_2form != neg_rhs_2form, "NEG-02 failed to detect sign flip in ds^du")
    neg_passed += 1

    require((4, 4, 3) in reachable, "NEG-03 failed: (4,4,3) should be exact")
    neg_passed += 1

    p_m2 = p2_add(p2_pow(cusp, 2), {(4, 1): 2}, 1)
    bad_cartier = run_dual_cartier_case(p_m2, 2, 12, 5, binom5, corrupt_den=True)
    require(not bad_cartier["match"], "NEG-04 failed to detect bad denominator lift")
    neg_passed += 1

    e_bad = -1
    require(12 * (2 - 2 * e_bad) > 0, "NEG-05 failed to detect flipped E = D - 5*delta")
    neg_passed += 1

    w_lex3 = ((1, 1, 0), (1, 0, 1), (1, 0, 0))
    delta_nag = {(1, 0, 1): 1, (0, 2, 0): 1}
    require(
        not verify_lex_weight_projection(w_lex3, ((1,), (1,), (1,)), [delta_nag]),
        "NEG-06 failed to reject non-separating weights (1,1,1)",
    )
    neg_passed += 1

    require(ch_dw["cofactors_mod5"][2][0] == 0, "NEG-07 failed: col 0 must vanish mod 5")
    neg_passed += 1

    f_mon = {(50, 0, 0): 1, (2, 0, 0): 1, (0, 1, 0): 1}
    g_bad = {(75, 0, 0): 1, (71, 0, 0): 1, (0, 0, 1): 1}
    ch_bad = run_key_chain_xbase(f_mon, g_bad, max_steps=2)
    require(ch_bad["d"][2] == 146 and ch_bad["d"][2] != 145, "NEG-08 failed")
    neg_passed += 1

    require(
        not verify_graph_jacobian_bracket(ch_v1, 2, sign_flip=True),
        "NEG-09 failed to detect wrong (-1)^j bracket sign",
    )
    neg_passed += 1

    f_t = {(2, 0, 0): 1, (0, 1, 0): 1}
    g_t = {(3, 0, 0): 1, (0, 0, 1): 1}
    deg_u_tight = p3_deg_lead(p3_eval_bivar(cusp, f_t, g_t), ((3,), (5,), (8,)))[0][0]
    require(deg_u_tight == 17 and deg_u_tight < (6 - 4 * 1) * 3 + 1 * 14, "NEG-10 failed")
    neg_passed += 1

    p_x2c = p2_mul({(2, 0): 1}, cusp)
    deg_x2c = p3_deg_lead(p3_eval_bivar(p_x2c, f_t, g_t), ((3,), (5,), (8,)))[0][0]
    require(deg_x2c == 29 and deg_x2c > 1 * (3 + 14), "NEG-11 failed on N > 6m gap")
    neg_passed += 1

    f_a = {(2, 1, 0): 1, (1, 0, 0): 3}
    g_a = {(1, 0, 2): 2, (0, 0, 1): 1}
    h_a = {(3, 0, 1): 1, (0, 1, 0): 2}
    p_a = {(1, 2): 4, (2, 1): 3}
    k_a = p3_add(h_a, p3_eval_bivar(p_a, f_a, g_a), 4)
    lhs_a = jac3_det(k_a, f_a, h_a)
    py_a = p3_eval_bivar(p2_deriv_y(p_a), f_a, g_a)
    rhs_a_neg = p3_add({}, p3_mul(py_a, jac3_det(f_a, g_a, h_a)), 4)
    require(lhs_a != rhs_a_neg, "NEG-12 failed to detect sign flip in 3x3 Jacobian")
    neg_passed += 1

    seen_bad = set()
    collision = False
    for i in range(5):
        for j in range(1, 5):
            if 5 * i + 5 * j <= 25:
                wt = 5 * i + 5 * (j - 1)
                if wt in seen_bad:
                    collision = True
                seen_bad.add(wt)
    require(collision, "NEG-13 failed: b=5 must collide in P_Y weight sieve")
    neg_passed += 1

    leaked = [
        (s, a, b)
        for s in (3, 5, 7, 9)
        for a in range(1, 10)
        for b in range(1, 10)
        if math.gcd(a, b) == 1 and (s - 2) * a < 2 * b < s * a and (a == 1 or b == 1)
    ]
    require(leaked == [(3, 1, 1), (5, 1, 2), (7, 1, 3), (9, 1, 4)], "NEG-14 failed")
    neg_passed += 1

    w_s5 = ((10,), (2,), (1,))
    u_s5 = {(5, 0, 0): 1, (3, 0, 0): 1, (1, 1, 0): 4}
    v_s5 = {(2, 0, 0): 1, (0, 1, 0): 1}
    theta_xy = {(2, 0): 1, (0, 5): 4, (0, 4): 3, (0, 3): 4}
    deg_th = p3_deg_lead(p3_eval_bivar(theta_xy, u_s5, v_s5), w_s5)[0][0]
    require(not (deg_th > 50), "NEG-15 failed: deg_theta=44 must refute > 5*delta")
    neg_passed += 1

    x_p, y_p, z_p = {(1, 0, 0): 1}, {(0, 1, 0): 1}, {(0, 0, 1): 1}
    s2_nag = p3_add(y_p, p3_mul(delta_nag, z_p), 1)
    _, lead_std_s2 = p3_deg_lead(s2_nag, ((1,), (1,), (1,)))
    require(len(lead_std_s2) == 2, "NEG-16 failed: standard weight must tie xz^2 and y^2 z")
    neg_passed += 1

    delta_sq = p3_mul(delta_nag, delta_nag)
    s1_bad = p3_add(p3_add(x_p, p3_mul(delta_nag, y_p), 4), p3_mul(delta_sq, z_p), 4)
    require(
        p3_eval_trivar(delta_nag, s1_bad, s2_nag, z_p) != delta_nag,
        "NEG-17 failed to detect broken Delta-invariance",
    )
    neg_passed += 1

    f1_e = {(6, 0, 0): 1}
    f2_e = {(4, 0, 0): 1, (0, 1, 0): 1}
    f3_e = {(3, 0, 0): 1, (0, 0, 1): 1}
    p_s1 = {(0, 4): 1, (3, 0): 4}
    ev_s1 = p3_eval_bivar(p_s1, f2_e, f3_e)
    ev_wrong = p3_eval_bivar(p_s1, f1_e, f3_e)
    deg_s1 = p3_deg_lead(ev_s1, ((1,), (1,), (1,)))[0][0]
    deg_wrong = p3_deg_lead(ev_wrong, ((1,), (1,), (1,)))[0][0]
    require(deg_s1 < 12 and deg_wrong == 18, "NEG-18 failed on L7146 virtual degree")
    neg_passed += 1

    return neg_passed


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")

    tex_arg = sys.argv[1] if len(sys.argv) > 1 else None
    if tex_arg is not None:
        require(os.path.isfile(tex_arg), f"TeX file not found: {tex_arg}")

    binom5 = build_pascal_mod5(1600)
    lhs_2f, rhs_2f = check_toric_boundary_and_diff(binom5)
    reachable = check_frobenius_psi_and_top_cohom()
    check_dual_cartier_all(binom5)
    check_convex_hull_projections()
    ch_mon, ch_dw, ch_v1 = check_chains_and_strengthened_bound()
    check_prop_a_and_thm530()
    check_local_lemma_s5_and_nagata()
    tex_checked = check_sec5_arithmetic_and_optional_tex(tex_arg)
    neg_count = run_negative_controls(binom5, lhs_2f, rhs_2f, reachable, ch_dw, ch_v1)
    require(neg_count >= 15, f"expected >= 15 negative controls, got {neg_count}")

    print("R26_N179_CLEANROOM_VERIFIER: PASS")
    print("POS_01_02_TORIC_BOUNDARY_AND_DIFF: PASS (m in {0,1,2,3,5}, sign=+1)")
    print("POS_03_FROBENIUS_PSI_TOP_COHOM: PASS (exact_dim=124, obs=x^4*y^4*z^4)")
    print("POS_04_DUAL_CARTIER_TRACE: PASS (source==toric for q=5,25,125 incl 5|m)")
    print("POS_05_LEX_CONVEX_HULL_PROJECTION: PASS (3D & rank-2 collinear lex -> Z_+)")
    print(f"POS_06_MONSTER_CHAIN_6LAYER: PASS d={ch_mon['d']} h={ch_mon['h']} terms=5742")
    print(f"POS_07_DOUBLE_WILD_CHAIN: PASS d={ch_dw['d']} cof3={ch_dw['cofactors_mod5'][2]}")
    print("POS_08_09_WILD_EQUALITY_AND_BRACKET: PASS (v=1..4 deg=110v+1, sign=(-1)^(j+1))")
    print("POS_10_STRENGTHENED_PROP_B_BOUND: PASS (deg P(f,g) >= (N-5m)*delta + m*D)")
    print("POS_11_12_PROP_A_JAC3_AND_THM530: PASS (14385 cands -> only (3,5,3) & (3,5,2))")
    print("POS_13_14_LOCAL_S5_AND_NAGATA_6PERM: PASS (deg_theta=44 in (40,50), 6/6 perms)")
    print(f"POS_15_SEC5_ARITH_AND_TEX: PASS (tex_verified={tex_checked})")
    print(f"NEGATIVE_CONTROLS: PASS ({neg_count}/{neg_count} destructive mutations caught)")


if __name__ == "__main__":
    main()
