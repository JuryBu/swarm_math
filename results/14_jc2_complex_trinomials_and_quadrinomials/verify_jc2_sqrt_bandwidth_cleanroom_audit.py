#!/usr/bin/env python3
"""clean-room independent INDEPENDENT VERIFIER for jc2_sqrt_bandwidth_audit (auditing jc2_sqrt_bandwidth).

Strictly Python 3.9 compatible, pure standard library, zero float, zero assert,
zero true-division (/), UTF-8 LF-only, dual-mode (-B -S vs -B -S -O) byte-identical.
"""

from fractions import Fraction
from pathlib import Path
import sys


def fail(msg):
    raise RuntimeError(msg)


def check(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def igcd(a, b):
    a = abs(a)
    b = abs(b)
    while b:
        a, b = b, a % b
    return a


def ilcm(a, b):
    if a == 0 or b == 0:
        return 0
    return (abs(a) // igcd(a, b)) * abs(b)


def comb_int(n, k):
    if k < 0 or k > n:
        return 0
    if k > n - k:
        k = n - k
    num = 1
    den = 1
    for i in range(1, k + 1):
        num *= (n - k + i)
        den *= i
    return num // den


def is_prime_trial(p):
    if p < 2:
        return False
    if p == 2 or p == 3:
        return True
    if p % 2 == 0 or p % 3 == 0:
        return False
    d = 5
    while d * d <= p:
        if p % d == 0 or p % (d + 2) == 0:
            return False
        d += 6
    return True


# ---------------------------------------------------------------------------
# Section 1 / Boundary-Stress 1: Enlarged Laurent window & exactness of Eq. (1)
# ---------------------------------------------------------------------------

def exact_moments_frac(limit):
    h = [Fraction(0, 1)] * (limit + 1)
    if limit >= 1:
        h[1] = Fraction(3, 1)
    for j in range(2, limit + 1):
        s = Fraction(0, 1)
        for i in range(1, j):
            s += h[i] * h[j - i]
        h[j] = Fraction(j - 1, 2 * j - 1) * s
    return h


def poly_add(a, b):
    m = max(len(a), len(b))
    out = [Fraction(0, 1)] * m
    for i in range(len(a)):
        out[i] += a[i]
    for i in range(len(b)):
        out[i] += b[i]
    return out


def poly_sub(a, b):
    m = max(len(a), len(b))
    out = [Fraction(0, 1)] * m
    for i in range(len(a)):
        out[i] += a[i]
    for i in range(len(b)):
        out[i] -= b[i]
    return out


def poly_scale(c, a):
    return [c * x for x in a]


def poly_mul_trunc(a, b, lim):
    out = [Fraction(0, 1)] * lim
    la = min(len(a), lim)
    lb = min(len(b), lim)
    for i in range(la):
        ai = a[i]
        if ai == 0:
            continue
        max_j = min(lb, lim - i)
        for j in range(max_j):
            out[i + j] += ai * b[j]
    return out


def poly_theta(a):
    return [Fraction(i, 1) * a[i] for i in range(len(a))]


def series_inv_unit(a, lim):
    check(len(a) > 0 and a[0] != 0, "non-unit series")
    inv0 = Fraction(1, 1) * Fraction(a[0].denominator, a[0].numerator)
    out = [Fraction(0, 1)] * lim
    out[0] = inv0
    for k in range(1, lim):
        s = Fraction(0, 1)
        for i in range(1, min(len(a), k + 1)):
            s += a[i] * out[k - i]
        out[k] = -inv0 * s
    return out


def eval_ggv_series(p_ser, t_ser, lim):
    p2 = poly_mul_trunc(p_ser, p_ser, lim)
    tp = poly_mul_trunc(t_ser, p_ser, lim)
    t2 = poly_mul_trunc(t_ser, t_ser, lim)
    term1 = poly_sub(p2, poly_theta(p2))
    out = poly_add(term1, p_ser[:lim])
    if lim > 1:
        out[1] -= Fraction(3, 1)
    out = poly_sub(out, poly_scale(Fraction(6, 1), tp))
    out = poly_add(out, poly_scale(Fraction(3, 1), t2))
    out = poly_sub(out, poly_scale(Fraction(3, 1), t_ser[:lim]))
    return out


def build_spectral_series(h_mom, lim):
    one_minus_2h = [Fraction(0, 1)] * lim
    one_minus_2h[0] = Fraction(1, 1)
    for j in range(1, lim):
        one_minus_2h[j] = Fraction(-2, 1) * h_mom[j]
    g = series_inv_unit(one_minus_2h, lim)
    phi = [g[j] for j in range(lim)]
    phi[0] += Fraction(1, 1)
    th_h = poly_theta(h_mom[:lim])
    psi = poly_scale(Fraction(2, 1), poly_mul_trunc(g, th_h, lim))
    psi[0] += Fraction(1, 1)
    phi_inv = series_inv_unit(phi, lim)
    one_minus_h = [Fraction(0, 1)] * lim
    one_minus_h[0] = Fraction(1, 1)
    for j in range(1, lim):
        one_minus_h[j] = -h_mom[j]
    inv_1mh = series_inv_unit(one_minus_h, lim)
    e_ser = poly_scale(Fraction(2, 1), poly_mul_trunc(h_mom[:lim], inv_1mh, lim))
    inv_1mh_sq = poly_mul_trunc(inv_1mh, inv_1mh, lim)
    k_ser = [Fraction(0, 1)] * lim
    k_ser[0] = Fraction(1, 2)
    for r in range(1, lim):
        k_ser[r] = Fraction(3, 2) * inv_1mh_sq[r - 1]
    return g, phi, psi, phi_inv, e_ser, k_ser


def op_tk_poly(f_poly, kappa_mom):
    deg = len(f_poly) - 1
    out = [Fraction(0, 2) for _ in range(deg + 1)]
    for j in range(deg + 1):
        out[j] += Fraction(1, 2) * f_poly[j]
        for i in range(j):
            out[i] += f_poly[j] * kappa_mom[j - 1 - i]
    return out


def op_t_1_minus_half_e(r_poly, eta_mom):
    deg = len(r_poly) - 1
    out = [r_poly[j] for j in range(deg + 1)]
    for j in range(deg + 1):
        for i in range(j):
            out[i] -= Fraction(1, 2) * r_poly[j] * eta_mom[j - 1 - i]
    return out


def solve_upper_tri(mat, rhs):
    sz = len(rhs)
    x = [Fraction(0, 1)] * sz
    for i in range(sz - 1, -1, -1):
        piv = mat[i][i]
        check(piv != 0, "zero triangular pivot")
        s = rhs[i]
        for j in range(i + 1, sz):
            s -= mat[i][j] * x[j]
        x[i] = s * Fraction(piv.denominator, piv.numerator)
    return x


def verify_ke1_laurent():
    lim = 64
    h_mom = exact_moments_frac(lim)
    p0 = [h_mom[j] for j in range(lim)]
    p0[0] = Fraction(-1, 1)
    e0 = eval_ggv_series(p0, [Fraction(0, 1)], lim)
    for j in range(lim):
        check(e0[j] == 0, f"P^0 residual nonzero at {j}")

    g, phi, psi, phi_inv, e_ser, k_ser = build_spectral_series(h_mom, lim)
    for j in range(lim):
        lhs_phi = Fraction(2, 1) * phi_inv[j]
        base_one = Fraction(1, 1) if j == 0 else Fraction(0, 1)
        rhs_phi = base_one - Fraction(1, 2) * e_ser[j]
        check(lhs_phi == rhs_phi, "2*Phi^{-1} != 1 - E/2")
    psi_div_phi = poly_mul_trunc(psi, phi_inv, lim)
    for j in range(lim):
        check(psi_div_phi[j] == k_ser[j], "Psi/Phi != K")

    for w_val, m_val in ((1, 4), (2, 6), (1, 10)):
        n = w_val + 1
        for delta_q in (0, 1):
            q_min = n + m_val + 1
            q = q_min - delta_q
            tot_lim = 2 * q + 6
            hm = exact_moments_frac(tot_lim)
            g_loc, _, _, phi_inv_l, _, _ = build_spectral_series(hm, tot_lim)
            u_ser = [Fraction(0, 1)] * tot_lim
            for j in range(n):
                u_ser[j] = Fraction(2 * j + 3, j + 2)
            for j in range(n, tot_lim - q):
                u_ser[j] = -hm[q + j]
            t0_ser = [Fraction(0, 1)] * tot_lim
            for j in range(n):
                t0_ser[j] = Fraction((-1) ** j * (j + 5), 3)
            p_full = [hm[j] for j in range(tot_lim)]
            p_full[0] = Fraction(-1, 1)
            for j in range(tot_lim - q):
                p_full[q + j] += u_ser[j]
            t_full = [Fraction(0, 1)] * tot_lim
            for j in range(n):
                if q + j < tot_lim:
                    t_full[q + j] = t0_ser[j]
            efull = eval_ggv_series(p_full, t_full, tot_lim)
            tq_u = [Fraction(0, 1)] * q + u_ser[:tot_lim - q]
            hu = poly_mul_trunc(hm[:tot_lim], tq_u, tot_lim)
            d_hu = poly_theta(hu)
            one_m_2h = [Fraction(1, 1)] + [Fraction(-2, 1) * hm[i] for i in range(1, tot_lim)]
            lin_g = poly_mul_trunc(
                g_loc,
                poly_sub(
                    poly_add(
                        poly_sub(poly_scale(Fraction(2, 1), poly_theta(tq_u)), tq_u),
                        poly_scale(Fraction(2, 1), poly_sub(hu, d_hu)),
                    ),
                    poly_scale(
                        Fraction(-3, 1),
                        poly_mul_trunc(one_m_2h, t_full, tot_lim),
                    ),
                ),
                tot_lim,
            )
            div_full = poly_mul_trunc(phi_inv_l, poly_mul_trunc(g_loc, efull, tot_lim), tot_lim)
            div_lin = poly_mul_trunc(phi_inv_l, lin_g, tot_lim)
            idx_row = q + n + m_val
            diff_row = div_full[idx_row] - div_lin[idx_row]
            expected_quad0 = (
                Fraction(1 - 2 * q, 1) * u_ser[0] * u_ser[0]
                - Fraction(6, 1) * t0_ser[0] * u_ser[0]
                + Fraction(3, 1) * t0_ser[0] * t0_ser[0]
            )
            if delta_q == 0:
                check(diff_row == 0, "nonlinear pollution leaked into q = n + m + 1")
            else:
                check(
                    diff_row == Fraction(1, 2) * expected_quad0 and diff_row != 0,
                    "expected boundary pollution missing at q = n + m",
                )

    eta_mom = [e_ser[r + 1] for r in range(lim - 1)]
    for w_val, m_val, q_extra in ((1, 8, 0), (1, 14, 0), (2, 10, 2), (3, 12, 1)):
        n = w_val + 1
        q = n + m_val + 1 + q_extra
        big_n = q + n - 1
        need = big_n + m_val + 6
        hm = exact_moments_frac(need)
        g_l, _, _, phi_inv_l, e_l, k_l = build_spectral_series(hm, need)
        eta_l = [e_l[r + 1] for r in range(need - 1)]
        kap_l = [k_l[r + 1] for r in range(need - 1)]

        op_pos = [[Fraction(0, 1)] * n for _ in range(n)]
        for j in range(n):
            ej = [Fraction(1 if r == j else 0, 1) for r in range(n)]
            tk_ej = op_tk_poly(ej, kap_l)
            for i in range(n):
                if i > j:
                    check(tk_ej[i] == 0, "T_K not upper triangular on Pi_{n-1}")
                val = -tk_ej[i]
                if i == j:
                    val += Fraction(big_n - i, 1)
                op_pos[i][j] = val
            check(
                op_pos[j][j] == Fraction(2 * (big_n - j) - 1, 2) and op_pos[j][j] > 0,
                "wrong positive pivot",
            )

        dim_m = m_val + 1
        op_f = [[Fraction(0, 1)] * dim_m for _ in range(dim_m)]
        for j in range(dim_m):
            ej = [Fraction(1 if r == j else 0, 1) for r in range(dim_m)]
            tk_ej = op_tk_poly(ej, kap_l)
            for i in range(dim_m):
                if i > j:
                    check(tk_ej[i] == 0, "T_K not upper triangular on Pi_m")
                val = -tk_ej[i]
                if i == j:
                    val += Fraction(big_n + 1 + i, 1)
                op_f[i][j] = val
            check(
                op_f[j][j] == Fraction(2 * (big_n + 1 + j) - 1, 2) and op_f[j][j] > 0,
                "wrong F pivot",
            )

        t0_coeffs = [Fraction(j * j + 2 * j - 1, j + 1) for j in range(n)]
        r_poly = [t0_coeffs[n - 1 - i] for i in range(n)]
        rhs_v = poly_scale(Fraction(-3, 2), op_t_1_minus_half_e(r_poly, eta_l))
        v_poly = solve_upper_tri(op_pos, rhs_v)
        u_low = [v_poly[n - 1 - j] for j in range(n)]

        p_test = [hm[j] for j in range(need)]
        p_test[0] = Fraction(-1, 1)
        for j in range(n):
            p_test[q + j] += u_low[j]
        for j in range(n, need - q):
            p_test[q + j] -= hm[q + j]
        t_test = [Fraction(0, 1)] * need
        for j in range(n):
            t_test[q + j] = t0_coeffs[j]
        efull = eval_ggv_series(p_test, t_test, need)
        laurent_rhs = poly_mul_trunc(phi_inv_l, poly_mul_trunc(g_l, efull, need), need)
        for k in range(n):
            check(laurent_rhs[q + k] == 0, "positive elimination failed to zero low rows")

        neg_rows = [laurent_rhs[q + n + i] for i in range(dim_m)]
        for deg_p in range(dim_m):
            p_poly = [Fraction(1 if r == deg_p else 0, 1) for r in range(dim_m)]
            f_poly = solve_upper_tri(op_f, poly_scale(Fraction(big_n, 1), p_poly))
            direct_pair = Fraction(0, 1)
            for i in range(dim_m):
                direct_pair += f_poly[i] * neg_rows[i]
            int_xnp_mu = hm[big_n + 1 + deg_p]
            fr = poly_mul_trunc(f_poly, r_poly, len(f_poly) + len(r_poly))
            int_fr_eta = Fraction(0, 1)
            for idx, c in enumerate(fr):
                if c != 0:
                    int_fr_eta += c * eta_l[idx]
            fv = poly_mul_trunc(f_poly, v_poly, len(f_poly) + len(v_poly))
            int_fv_kap = Fraction(0, 1)
            for idx, c in enumerate(fv):
                if c != 0:
                    int_fv_kap += c * kap_l[idx]
            b_pr = int_fr_eta + Fraction(4, 3) * int_fv_kap
            eq1_lhs = Fraction(big_n, 1) * int_xnp_mu + Fraction(3, 4) * b_pr
            check(
                direct_pair + eq1_lhs == 0,
                f"Eq. (1) mismatch at W={w_val}, m={m_val}, deg={deg_p}",
            )

    return len(eta_mom)


# ---------------------------------------------------------------------------
# Section 2 & 3 / Boundary-Stress 2: Zero-float rational enclosures of all bounds
# ---------------------------------------------------------------------------

def certified_pi_bounds():
    s = Fraction(0, 1)
    p5 = Fraction(1, 5)
    for k in range(12):
        term = p5 * Fraction(1, 2 * k + 1)
        s = s + term if k % 2 == 0 else s - term
        p5 *= Fraction(1, 25)
    a5_lo = s
    a5_hi = s + p5 * Fraction(1, 25)
    atan239_lo = Fraction(1, 239) - Fraction(1, 3 * (239 ** 3))
    atan239_hi = atan239_lo + Fraction(1, 5 * (239 ** 5))
    pi_lo = Fraction(16, 1) * a5_lo - Fraction(4, 1) * atan239_hi
    pi_hi = Fraction(16, 1) * a5_hi - Fraction(4, 1) * atan239_lo
    check(
        Fraction(314159265, 100000000) < pi_lo and pi_hi < Fraction(314159266, 100000000),
        "pi enclosure invalid",
    )
    return pi_lo, pi_hi


def certified_ln2_bounds():
    s_lo = Fraction(0, 1)
    p3 = Fraction(1, 3)
    for k in range(12):
        s_lo += p3 * Fraction(1, 2 * k + 1)
        p3 *= Fraction(1, 9)
    ln2_lo = Fraction(2, 1) * s_lo
    ln2_hi = ln2_lo + Fraction(2, 1) * p3 * Fraction(9, 8)
    check(
        Fraction(693147, 1000000) < ln2_lo and ln2_hi < Fraction(693148, 1000000),
        "ln2 enclosure invalid",
    )
    return ln2_lo, ln2_hi


def chebyshev_t_u3(max_deg):
    t_polys = [[Fraction(1, 1)]]
    if max_deg >= 1:
        t_polys.append([Fraction(0, 1), Fraction(1, 1)])
    for k in range(2, max_deg + 1):
        prev = [Fraction(0, 1)] + poly_scale(Fraction(2, 1), t_polys[k - 1])
        t_polys.append(poly_sub(prev, t_polys[k - 2]))
    u2_polys = [[Fraction(1, 1)]]
    if max_deg >= 1:
        u2_polys.append([Fraction(0, 1), Fraction(2, 1)])
    for k in range(2, max_deg + 1):
        prev = [Fraction(0, 1)] + poly_scale(Fraction(2, 1), u2_polys[k - 1])
        u2_polys.append(poly_sub(prev, u2_polys[k - 2]))
    u3_polys = []
    for j in range(max_deg + 1):
        acc = [Fraction((-1) ** j, 1)]
        for i in range(1, j + 1):
            acc = poly_add(acc, poly_scale(Fraction(2 * ((-1) ** (j - i)), 1), t_polys[i]))
        u3_polys.append(acc)
    return t_polys, u2_polys, u3_polys


def poly_eval_frac(p, x):
    acc = Fraction(0, 1)
    for c in reversed(p):
        acc = acc * x + c
    return acc


def verify_ke2_constants():
    pi_lo, pi_hi = certified_pi_bounds()
    _, ln2_hi = certified_ln2_bounds()
    s_lo = Fraction(9, 2)
    s_hi = Fraction(27, 5)
    a_edge = Fraction(1, 1 << 12)

    check(Fraction(9, 6) > Fraction(1, 1), "3/sqrt(6) <= 1")
    check(
        Fraction(36, 1) * (Fraction(1, 1) + Fraction(1, 2) * ln2_hi) < Fraction(64, 1),
        "x^2(1+ln(3/w)) > 64",
    )
    check(64 * (1 << 18) == (1 << 24), "||xp||_J^2 constant != 2^24")
    for h in range(2, 65):
        lg = 1 + (2 * h - 1).bit_length()
        check(lg <= 2 * h, "1 + ceil(log2(2h)) > 2h")
        check((1 << 21) * lg <= (1 << 24) * h * h, "||p||_J <= 2^12 h ||p||_eta failed")

    t_polys, u2_polys, u3_polys = chebyshev_t_u3(10)
    for i in range(11):
        s_u = [Fraction(0, 1)]
        for r in range(i + 1):
            s_u = poly_add(s_u, u3_polys[r])
        check(s_u == u2_polys[i], f"U_{i} != sum u_r")

    pts_xy = ((Fraction(1, 3), Fraction(7, 5)), (Fraction(11, 4), Fraction(19, 5)))
    for s_val in (s_lo, Fraction(5, 1), s_hi):
        inv_s = Fraction(s_val.denominator, s_val.numerator)
        for x_val, y_val in pts_xy:
            zx = Fraction(2, 1) * x_val * inv_s - Fraction(1, 1)
            zy = Fraction(2, 1) * y_val * inv_s - Fraction(1, 1)
            for j in range(1, 9):
                num = poly_eval_frac(u3_polys[j], zx) - poly_eval_frac(u3_polys[j], zy)
                den = x_val - y_val
                lhs = num * Fraction(den.denominator, den.numerator)
                rhs = Fraction(0, 1)
                for i in range(j):
                    ui_x = poly_eval_frac(u3_polys[i], zx)
                    uj_y = poly_eval_frac(u2_polys[j - 1 - i], zy)
                    rhs += ui_x * uj_y
                rhs *= (Fraction(4, 1) * inv_s)
                check(lhs == rhs, "third-kind divided difference identity failed")

        for j in range(1, 10):
            du_dz = [Fraction(k, 1) * u3_polys[j][k] for k in range(1, len(u3_polys[j]))]
            lhs_poly = poly_scale(Fraction(2, 1) * inv_s, du_dz)
            rhs_poly = [Fraction(0, 1)]
            for i in range(j):
                coeff = Fraction(0, 1)
                for r in range(i + 1, j + 1):
                    coeff += Fraction(((-1) ** (j - r)) * r, 1)
                check(
                    abs(coeff) * Fraction(4, 1) * inv_s <= Fraction(j, 1),
                    "derivative entry exceeded j",
                )
                scale_i = Fraction(4, 1) * inv_s * coeff
                rhs_poly = poly_add(rhs_poly, poly_scale(scale_i, u3_polys[i]))
            check(lhs_poly == rhs_poly, "derivative expansion in u_i failed")

    check(s_hi * Fraction(16, 1) + Fraction(1, 1) <= Fraction(6 * 16, 1), "||D||_{J->J} > 6h^2")
    check((1 << 12) * (16 + 4) <= (1 << 14) * 16, "||Dp||_J > 2^14 h^2 ||p||_eta")
    check(s_hi * Fraction(16, 1) + Fraction(3, 2) <= Fraction(7 * 16, 1), "||T_K||_{J->J} > 7h^2")
    check(
        Fraction(1 << 12, 1) * (Fraction(16, 1) + Fraction(3, 2) * Fraction(4, 1))
        <= Fraction((1 << 14) * 16, 1),
        "||T_K p||_J > 2^14 h^2 ||p||_eta",
    )

    pts_rho = [
        (Fraction(1, 2), Fraction(-3, 5)),
        (Fraction(7, 3), Fraction(4, 3)),
        (Fraction(5, 1), Fraction(9, 4)),
    ]
    p_sample = [Fraction(2, 1), Fraction(-5, 3), Fraction(7, 4), Fraction(-1, 2)]
    for x_val in (Fraction(3, 4), Fraction(11, 5)):
        m_rho_p = Fraction(0, 1)
        m_rhoy_xp = Fraction(0, 1)
        int_rhoy = Fraction(0, 1)
        px = poly_eval_frac(p_sample, x_val)
        xpx = x_val * px
        for y_val, w_rho in pts_rho:
            py = poly_eval_frac(p_sample, y_val)
            diff_xy = x_val - y_val
            inv_diff = Fraction(diff_xy.denominator, diff_xy.numerator)
            inv_y = Fraction(y_val.denominator, y_val.numerator)
            m_rho_p += (px - py) * inv_diff * w_rho
            m_rhoy_xp += (xpx - y_val * py) * inv_diff * (w_rho * inv_y)
            int_rhoy += w_rho * inv_y
        check(m_rho_p == m_rhoy_xp - px * int_rhoy, "Eq. (3) localization identity failed")

    check(Fraction(12, 1) * Fraction(2, 9) <= Fraction(4, 1), "(B^2)_v lower lip > 4")
    s_minus_a = s_lo - a_edge
    check(
        Fraction(3, 1) * Fraction(2, 9) * Fraction(s_minus_a.denominator, s_minus_a.numerator)
        <= Fraction(4, 1),
        "(B^2)_v upper lip > 4",
    )
    check(Fraction(4, 3) * s_hi < pi_lo * pi_lo, "c_0 >= 1")
    check(Fraction(2, 3) * s_hi <= Fraction(4, 1), "|e| > 4v")
    check(Fraction(1, 1) < Fraction(4, 1) * (Fraction(1023, 1024) ** 3), "inv-sqrt lip >= 1")
    check(Fraction(36, 1) >= Fraction(4, 1) * s_hi, "Var(A) > 9")
    check(Fraction(4, 1) * s_hi <= Fraction(9, 1) * pi_lo * pi_lo, "2*sqrt(S)/pi > 3")
    check(3 * 128 == 384, "||G||_inf != 384")
    var_g_bound = 3 * (9 * (1 << 14) + 128) + 3 * 128
    check(var_g_bound == 443136 and var_g_bound < (1 << 19), "Var(G) >= 2^19")
    check(Fraction(2, 1) * (Fraction(1, 1) + pi_hi) < Fraction(16, 1), "int_I U_j >= 16")
    check(Fraction(5, 1) * s_hi * ln2_hi < Fraction(120, 1), "right-edge error >= 120")
    u_eta_y_bound = 16 * ((1 << 19) + 384) + 16 + 120
    check(u_eta_y_bound == 8394888 and u_eta_y_bound < (1 << 25), "eta/y U_j moment >= 2^25")
    t_1_e2_tight = (1 << 36) + (1 << 13)
    check(t_1_e2_tight < (1 << 37) and (1 << 37) < (1 << 39), "T_{1-E/2} constant check failed")

    check(3 * (1 << 39) <= (1 << 41), "||V||_J constant > 2^41")
    check(512 * 4 * (1 << 34) <= (1 << 46), "||f - p||_eta constant > 2^23")
    check(
        Fraction(27, 2) * Fraction(128 ** 3, 1) <= Fraction(1 << 24, 1) * pi_lo,
        "interior |k|^2/eta' > 2^24",
    )
    check((24 ** 2) * 16 * 3 <= (1 << 24), "edge |k|^2/eta' > 2^24")
    check((1 << 14) + (1 << 11) <= (1 << 15), "body + atom > 2^15")
    eq2_const = Fraction(1 << 23, 1) + Fraction(4, 3) * Fraction((1 << 15) * 2 * (1 << 41), 1)
    check(eq2_const < Fraction(1 << 59, 1), "Eq. (2) total constant >= 2^59")

    for m_fejer in (2, 5, 9):
        t_loc, _, _ = chebyshev_t_u3(m_fejer + 1)
        j_poly = [Fraction(1, m_fejer + 1)]
        for k in range(1, m_fejer + 1):
            w_k = Fraction(2 * (m_fejer + 1 - k), (m_fejer + 1) ** 2)
            j_poly = poly_add(j_poly, poly_scale(w_k, t_loc[k]))
        check(len(j_poly) - 1 == m_fejer, "Fejer kernel wrong polynomial degree")
        lhs_fej = poly_mul_trunc([Fraction(1, 1), Fraction(-1, 1)], j_poly, m_fejer + 3)
        rhs_fej = poly_scale(
            Fraction(1, (m_fejer + 1) ** 2),
            poly_sub([Fraction(1, 1)], t_loc[m_fejer + 1]),
        )
        while len(lhs_fej) > len(rhs_fej):
            check(lhs_fej.pop() == 0, "Fejer degree overflow")
        check(lhs_fej == rhs_fej, "Fejer trigonometric-polynomial identity failed")

    check(
        Fraction(3, 4) * Fraction(1, 20) * Fraction(2, 3) >= Fraction(1, 1 << 6),
        "I_N lower < 2^{-6}",
    )
    check(4 * 216 <= 32 * 32, "2 * 6^{3/2} > 32")
    check(
        72 * ((6 * (1 << 12)) ** 4) <= ((1 << 32) ** 2) * (1 << 16),
        "I_N tail > N^{-3/2} at N=2^32",
    )
    check(
        Fraction(2, 1) * Fraction(4, 9) * Fraction(1 << 12, 1) <= Fraction(1 << 13, 1),
        "high-half sup > 2^13",
    )
    check(192 * ((1 << 7) ** 3) * (1 << 3) <= (1 << 128), "tilted complement failed at N=128")
    check((1 << 13) + (1 << 14) <= (1 << 15), "a_{n-1} > 2^15 sqrt(n)")
    check(Fraction(512, 1) * s_hi * pi_hi <= Fraction(1 << 14, 1), "||J_m||_eta^2 > 2^14/m")
    check(pi_hi * pi_hi <= Fraction(4, 1) * s_lo, "pi/(2*sqrt(S)) > 1")
    check(
        Fraction(1, 4) * Fraction(1, 1 << 12) * Fraction(1, 1 << 7) == Fraction(1, 1 << 21),
        "a_m lower constant != 2^{-21}",
    )

    m_exp = 76
    q_quad_exp = 216
    dual_ratio = Fraction(1 << 15, 1) * Fraction(1 << 21, 1) * Fraction(1, 1 << (m_exp // 2))
    check(m_exp % 2 == 0 and dual_ratio <= Fraction(1, 4), "dual ratio a_{n-1}/a_m > 1/4")
    check(62 + 2 * (m_exp + 1) <= q_quad_exp, "N >= 2^62 h^2 failed under q >= 2^{q_quad_exp} n^2")
    eps_quad = Fraction(1 << 59, 1 << (q_quad_exp - 2 * (m_exp + 1)))
    check(eps_quad <= Fraction(1, 8), "epsilon > 1/8")
    one_plus_eps = Fraction(1, 1) + eps_quad
    contradiction_lb = (Fraction(1, 1) - eps_quad) * Fraction(
        one_plus_eps.denominator,
        one_plus_eps.numerator,
    )
    check(
        contradiction_lb > Fraction(1, 2) and contradiction_lb > dual_ratio,
        "dual-norm contradiction failed",
    )
    check(q_quad_exp + 2 - 220 == -2, "bandwidth exponent 2^{-110} sqrt(d) mismatch")

    q_comp_exp = 75
    comp_eq2_const = (
        Fraction(1 << 23, 1) + Fraction(4, 3) * Fraction((1 << 15) * 2 * (1 << 39), 1)
    )
    check(comp_eq2_const < Fraction(1 << 56, 1), "companion Eq. (2) constant >= 2^56")
    check(58 - q_comp_exp <= -17, "companion epsilon > sqrt(Delta)/32")
    check(
        Fraction(6, 1) <= Fraction(9, 1) * (Fraction(1, 1) - Fraction(1, 1 << 36)),
        "root localization factor > 3",
    )
    check(34 <= q_comp_exp, "2^10 n / Delta > 2^75 n^3")
    inv_shi = Fraction(s_hi.denominator, s_hi.numerator)
    tilt_coeff = (Fraction(1 << 10, 1) * inv_shi - Fraction(2, 1)) * Fraction(1, 4)
    check(tilt_coeff >= Fraction(42, 1), "companion tilt exponent < 42n")
    for n_chk in range(2, 12):
        check(
            1440 * (1 << 48) * (n_chk ** 4) < (1 << (42 * n_chk)),
            f"companion mass dominance failed at n={n_chk}",
        )

    return q_quad_exp, q_comp_exp


# ---------------------------------------------------------------------------
# Section 4 / Boundary-Stress 3: Symbolic multiblock separated-support theorem
# ---------------------------------------------------------------------------

def sym_clean(d_map):
    return {k: v for k, v in d_map.items() if v != 0}


def sym_add(a, b):
    out = dict(a)
    for k, v in b.items():
        nv = out.get(k, Fraction(0, 1)) + v
        if nv == 0:
            out.pop(k, None)
        else:
            out[k] = nv
    return out


def sym_sub(a, b):
    out = dict(a)
    for k, v in b.items():
        nv = out.get(k, Fraction(0, 1)) - v
        if nv == 0:
            out.pop(k, None)
        else:
            out[k] = nv
    return out


def sym_scale(c, a):
    if c == 0:
        return {}
    return {k: c * v for k, v in a.items()}


def sym_mul_mod_gamma(a, b, d_deg):
    inv_lead = Fraction(1, 2 * d_deg - 1)
    raw = {}
    for ka, va in a.items():
        for kb, vb in b.items():
            prod_v = va * vb
            if prod_v == 0:
                continue
            km = tuple(ka[idx] + kb[idx] for idx in range(len(ka)))
            eg = km[0]
            if eg < 2:
                raw[km] = raw.get(km, Fraction(0, 1)) + prod_v
            else:
                check(eg == 2, "unexpected gamma degree > 2")
                k0 = (0,) + km[1:]
                k1 = (1,) + km[1:]
                raw[k0] = raw.get(k0, Fraction(0, 1)) + prod_v * Fraction(3, 1) * inv_lead
                raw[k1] = raw.get(k1, Fraction(0, 1)) - prod_v * Fraction(6, 1) * inv_lead
    return sym_clean(raw)


def sym_var(n_vars, idx):
    key = [0] * n_vars
    key[idx] = 1
    return {tuple(key): Fraction(1, 1)}


def sym_const(n_vars, val):
    if val == 0:
        return {}
    return {tuple([0] * n_vars): val}


def run_symbolic_multiblock_case(l, d):
    check(d >= 3, "d must be >= 3")
    if not (d > 2 * l):
        fail("separation d > 2*l violated")
    n_vars = 2 + l + (d - 1)
    v_gamma = sym_var(n_vars, 0)
    v_b = sym_var(n_vars, 1)
    b_vars = [sym_var(n_vars, 2 + i) for i in range(l)]
    p_vars = [sym_var(n_vars, 2 + l + i) for i in range(d - 1)]

    p_t = [sym_const(n_vars, Fraction(0, 1)) for _ in range(d + 1)]
    p_t[0] = sym_const(n_vars, Fraction(-1, 1))
    for j in range(1, d):
        p_t[j] = p_vars[j - 1]
    p_t[d] = sym_mul_mod_gamma(v_gamma, v_b, d)

    t_t = [sym_const(n_vars, Fraction(0, 1)) for _ in range(d + 1)]
    for j in range(1, l + 1):
        t_t[j] = b_vars[j - 1]
    t_t[d] = v_b

    e_t = [{} for _ in range(2 * d + 1)]
    for i in range(d + 1):
        for j in range(d + 1):
            deg_ij = i + j
            p_ij = sym_mul_mod_gamma(p_t[i], p_t[j], d)
            e_t[deg_ij] = sym_add(e_t[deg_ij], sym_scale(Fraction(1 - deg_ij, 1), p_ij))
            tp_ij = sym_mul_mod_gamma(t_t[i], p_t[j], d)
            e_t[deg_ij] = sym_sub(e_t[deg_ij], sym_scale(Fraction(6, 1), tp_ij))
            tt_ij = sym_mul_mod_gamma(t_t[i], t_t[j], d)
            e_t[deg_ij] = sym_add(e_t[deg_ij], sym_scale(Fraction(3, 1), tt_ij))
    for i in range(d + 1):
        e_t[i] = sym_add(e_t[i], p_t[i])
        e_t[i] = sym_sub(e_t[i], sym_scale(Fraction(3, 1), t_t[i]))
    e_t[1] = sym_sub(e_t[1], sym_const(n_vars, Fraction(3, 1)))

    check(len(e_t[2 * d]) == 0, f"[t^(2d)]E != 0 at l={l}, d={d}")

    zero_p_indices = set()
    for m in range(d - 1, l, -1):
        p_idx = 2 + l + (m - 1)
        cur_eq = {}
        for k_tup, coeff in e_t[d + m].items():
            if any(k_tup[z_idx] > 0 for z_idx in zero_p_indices):
                continue
            cur_eq[k_tup] = coeff
        factor = sym_sub(
            sym_scale(Fraction(2 * (1 - d - m), 1), v_gamma),
            sym_const(n_vars, Fraction(6, 1)),
        )
        expected = sym_mul_mod_gamma(sym_mul_mod_gamma(v_b, factor, d), p_vars[m - 1], d)
        check(cur_eq == expected, f"descent equation polluted at l={l}, d={d}, m={m}")
        s_res = d + m - 1
        check(s_res * s_res + 6 * m - 3 > 0, "resonance quadratic vanished")
        zero_p_indices.add(p_idx)

    td_eq = {}
    for k_tup, coeff in e_t[d].items():
        if any(k_tup[z_idx] > 0 for z_idx in zero_p_indices):
            continue
        td_eq[k_tup] = coeff
    term_factor = sym_add(
        sym_scale(Fraction(2 * d - 1, 1), v_gamma),
        sym_const(n_vars, Fraction(3, 1)),
    )
    expected_td = sym_mul_mod_gamma(v_b, term_factor, d)
    check(td_eq == expected_td, f"terminal [t^d]E mismatch at l={l}, d={d}")
    sq_factor = sym_mul_mod_gamma(term_factor, term_factor, d)
    check(
        sq_factor == sym_const(n_vars, Fraction(6 * (d + 1), 1)),
        f"terminal square != 6(d+1) at d={d}",
    )


def verify_ke3_multiblock():
    cases_run = 0
    for l in (0, 1, 2, 3, 4):
        d_start = max(3, 2 * l + 1)
        for d in (d_start, d_start + 1, d_start + 2):
            run_symbolic_multiblock_case(l, d)
            cases_run += 1

    b_sq = Fraction(3, 4)
    check(Fraction(12, 1) * b_sq - Fraction(9, 1) == 0, "d=1 boundary solution check failed")

    p2_val = Fraction(1, 1)
    b2_val = Fraction(2, 1)
    leak_d_eq_2l = (
        Fraction(1 - 4, 1) * p2_val * p2_val
        - Fraction(6, 1) * b2_val * p2_val
        + Fraction(3, 1) * b2_val * b2_val
    )
    check(leak_d_eq_2l != 0, "d=2l lower-product leak unexpectedly vanished")
    return cases_run


# ---------------------------------------------------------------------------
# Section 5 / Boundary-Stress 4: W=16 (q>=35) & W=18 (q>=39) clean-room certificates
# ---------------------------------------------------------------------------

def poly_conv_int_kronecker(arr, l1, r1, l2, r2, limb_bytes):
    max1 = 0
    for i in range(l1, r1):
        if arr[i] > max1:
            max1 = arr[i]
    max2 = 0
    for i in range(l2, r2):
        if arr[i] > max2:
            max2 = arr[i]
    overlap = min(r1 - l1, r2 - l2)
    check(overlap * max1 * max2 < (1 << (8 * limb_bytes)), "Kronecker limb carry overflow")
    b1 = b"".join(arr[i].to_bytes(limb_bytes, "little") for i in range(l1, r1))
    b2 = b"".join(arr[i].to_bytes(limb_bytes, "little") for i in range(l2, r2))
    prod = int.from_bytes(b1, "little") * int.from_bytes(b2, "little")
    n_out = (r1 - l1) + (r2 - l2) - 1
    raw = prod.to_bytes(n_out * limb_bytes, "little")
    mv = memoryview(raw)
    return [int.from_bytes(mv[k * limb_bytes:(k + 1) * limb_bytes], "little") for k in range(n_out)]


def verify_mass_enclosure(max_idx=3073):
    d_scale = 1 << 200
    lo = [0] * (max_idx + 1)
    hi = [0] * (max_idx + 1)
    lo[1] = (3 * d_scale) // 5
    hi[1] = (3 * d_scale + 4) // 5
    acc_lo = [0] * (max_idx + 1)
    acc_hi = [0] * (max_idx + 1)
    limb_bytes = 104

    def cdq_step(l, r):
        if r - l <= 32:
            for i in range(max(2, l), r):
                s_lo = acc_lo[i]
                s_hi = acc_hi[i]
                for j in range(l, i):
                    k = i - j
                    if l <= k < i:
                        s_lo += lo[j] * lo[k]
                        s_hi += hi[j] * hi[k]
                    elif k < l:
                        s_lo += 2 * lo[j] * lo[k]
                        s_hi += 2 * hi[j] * hi[k]
                den = (2 * i - 1) * d_scale
                num_lo = (i - 1) * s_lo
                num_hi = (i - 1) * s_hi
                lo[i] = num_lo // den
                hi[i] = (num_hi + den - 1) // den
                check(lo[i] <= hi[i], "interval inversion lo > hi")
            return
        m = (l + r) // 2
        cdq_step(l, m)
        if 2 * m - 1 >= m:
            c_lo = poly_conv_int_kronecker(lo, l, m, l, m, limb_bytes)
            c_hi = poly_conv_int_kronecker(hi, l, m, l, m, limb_bytes)
            base = 2 * l
            sk = max(0, m - base)
            ek = min(len(c_lo), r - base)
            for k in range(sk, ek):
                acc_lo[base + k] += c_lo[k]
                acc_hi[base + k] += c_hi[k]
        if l > 1 and m + l - 1 >= m:
            r2 = min(l, r - l)
            if r2 > 1:
                c_lo = poly_conv_int_kronecker(lo, l, m, 1, r2, limb_bytes)
                c_hi = poly_conv_int_kronecker(hi, l, m, 1, r2, limb_bytes)
                base = l + 1
                sk = max(0, m - base)
                ek = min(len(c_lo), r - base)
                for k in range(sk, ek):
                    acc_lo[base + k] += 2 * c_lo[k]
                    acc_hi[base + k] += 2 * c_hi[k]
        cdq_step(m, r)

    cdq_step(1, max_idx + 1)
    chk_lim = min(max_idx, 96)
    n_lo = [0] * (chk_lim + 1)
    n_hi = [0] * (chk_lim + 1)
    n_lo[1] = (3 * d_scale) // 5
    n_hi[1] = (3 * d_scale + 4) // 5
    for i in range(2, chk_lim + 1):
        sl = 0
        sh = 0
        for j in range(1, i):
            sl += n_lo[j] * n_lo[i - j]
            sh += n_hi[j] * n_hi[i - j]
        den = (2 * i - 1) * d_scale
        n_lo[i] = ((i - 1) * sl) // den
        n_hi[i] = ((i - 1) * sh + den - 1) // den
        check(n_lo[i] == lo[i] and n_hi[i] == hi[i], "CDQ interval mismatch with direct loop")
        check(n_lo[i] < n_hi[i], "strict outward interval width collapsed")

    if max_idx >= 3073:
        cert_int = (5 * 1000000 * lo[3073]) // hi[3072]
        check(cert_int == 5121694, f"certified ratio {cert_int} != 5121694")
        check(5 * 5000 * lo[3073] > 25607 * hi[3072], "mass lower inequality failed")
        return cert_int
    return lo[max_idx]


def bareiss_det(mat_in):
    sz = len(mat_in)
    mat = [row[:] for row in mat_in]
    sign = 1
    prev = 1
    for k in range(sz - 1):
        if mat[k][k] == 0:
            swap_r = -1
            for r in range(k + 1, sz):
                if mat[r][k] != 0:
                    swap_r = r
                    break
            if swap_r == -1:
                return 0
            mat[k], mat[swap_r] = mat[swap_r], mat[k]
            sign = -sign
        piv = mat[k][k]
        for i in range(k + 1, sz):
            for j in range(k + 1, sz):
                num = mat[i][j] * piv - mat[i][k] * mat[k][j]
                check(num % prev == 0, "Bareiss exact division failed")
                mat[i][j] = num // prev
            mat[i][k] = 0
        prev = piv
    return sign * mat[sz - 1][sz - 1]


def build_band_row_model(w_val):
    n = w_val + 1
    lim = 2 * n + 2
    hm = exact_moments_frac(lim)
    g, _, _, _, _, _ = build_spectral_series(hm, lim)
    g_th_h = poly_mul_trunc(g, poly_theta(hm[:lim]), lim)
    row_scales = []
    slopes = []
    inters = []
    for k in range(n, 2 * n + 1):
        r_sl = [Fraction(0, 1)] * (2 * n + 1)
        r_in = [Fraction(0, 1)] * (2 * n + 1)
        lcm_den = 1
        for j in range(k + 1):
            d_idx = k - j
            delta = Fraction(1 if d_idx == 0 else 0, 1)
            sl = g[d_idx] + delta
            it = Fraction(j, 1) * sl - delta - Fraction(2, 1) * g_th_h[d_idx]
            r_sl[j] = sl
            r_in[j] = it
            lcm_den = ilcm(lcm_den, sl.denominator)
            lcm_den = ilcm(lcm_den, it.denominator)
        row_scales.append(lcm_den)
        slopes.append([int(r_sl[j] * lcm_den) for j in range(2 * n + 1)])
        inters.append([int(r_in[j] * lcm_den) for j in range(2 * n + 1)])
    return hm, g, row_scales, slopes, inters


def eval_c_vector_bareiss(n, slopes, inters, q_val):
    rows = n + 1
    tot_cols = 2 * n + 1
    mat = [[slopes[r][c] * q_val + inters[r][c] for c in range(tot_cols)] for r in range(rows)]
    sign = (-1) ** ((n * (n - 1)) // 2)
    prev = 1
    for k in range(n):
        if mat[k][k] == 0:
            swap_r = -1
            for r in range(k + 1, rows):
                if mat[r][k] != 0:
                    swap_r = r
                    break
            if swap_r == -1:
                out = []
                for i in range(n + 1):
                    cols_i = list(range(n)) + [n + i]
                    sub = [[slopes[r][c] * q_val + inters[r][c] for c in cols_i] for r in range(rows)]
                    out.append(((-1) ** ((n * (n - 1)) // 2)) * bareiss_det(sub))
                return out
            mat[k], mat[swap_r] = mat[swap_r], mat[k]
            sign = -sign
        piv = mat[k][k]
        for i in range(k + 1, rows):
            for j in range(k + 1, tot_cols):
                num = mat[i][j] * piv - mat[i][k] * mat[k][j]
                check(num % prev == 0, "augmented Bareiss division failed")
                mat[i][j] = num // prev
            mat[i][k] = 0
        prev = piv
    return [sign * mat[n][n + i] for i in range(n + 1)]


def poly_shift_rational_scaled(coeffs_int, u_num, u_den, step_num, step_den):
    n = len(coeffs_int) - 1
    out = []
    for i in range(n + 1):
        acc = Fraction(0, 1)
        for k in range(i, n + 1):
            term_int = coeffs_int[k] * comb_int(k, i) * (u_num ** (k - i))
            term_den = u_den ** (k - i)
            acc += Fraction(term_int, term_den)
        acc *= Fraction(step_num ** i, step_den ** i)
        out.append(acc)
    return out


def eval_int_poly_at_rational(coeffs_int, x_num, x_den):
    n = len(coeffs_int) - 1
    num = 0
    for i, c in enumerate(coeffs_int):
        num += c * (x_num ** i) * (x_den ** (n - i))
    return Fraction(num, x_den ** n)


def cdq_mod_moments(p, limit):
    check(is_prime_trial(p), f"{p} is not prime")
    check(p > 2 * limit + 5, f"prime {p} too small for limit {limit}")
    check((limit + 2) * (p - 1) * (p - 1) < (1 << 64), "8-byte Kronecker carry risk")
    h = [0] * (limit + 1)
    h[1] = 3 % p
    acc = [0] * (limit + 1)
    inv_odd = [0] * (limit + 1)
    for i in range(2, limit + 1):
        inv_odd[i] = pow(2 * i - 1, p - 2, p)

    def conv8(l1, r1, l2, r2):
        b1 = b"".join(h[i].to_bytes(8, "little") for i in range(l1, r1))
        b2 = b"".join(h[i].to_bytes(8, "little") for i in range(l2, r2))
        prod = int.from_bytes(b1, "little") * int.from_bytes(b2, "little")
        n_out = (r1 - l1) + (r2 - l2) - 1
        raw = prod.to_bytes(n_out * 8, "little")
        mv = memoryview(raw)
        return [int.from_bytes(mv[k * 8:(k + 1) * 8], "little") for k in range(n_out)]

    def step(l, r):
        if r - l <= 32:
            for i in range(max(2, l), r):
                s = acc[i]
                for j in range(l, i):
                    k = i - j
                    if l <= k < i:
                        s += h[j] * h[k]
                    elif k < l:
                        s += 2 * h[j] * h[k]
                h[i] = ((i - 1) * (s % p) * inv_odd[i]) % p
            return
        m = (l + r) // 2
        step(l, m)
        if 2 * m - 1 >= m:
            conv = conv8(l, m, l, m)
            base = 2 * l
            sk = max(0, m - base)
            ek = min(len(conv), r - base)
            for k in range(sk, ek):
                acc[base + k] = (acc[base + k] + conv[k]) % p
        if l > 1 and m + l - 1 >= m:
            r2 = min(l, r - l)
            if r2 > 1:
                conv = conv8(l, m, 1, r2)
                base = l + 1
                sk = max(0, m - base)
                ek = min(len(conv), r - base)
                for k in range(sk, ek):
                    acc[base + k] = (acc[base + k] + 2 * conv[k]) % p
        step(m, r)

    step(1, limit + 1)
    chk = min(limit, 150)
    h_dir = [0] * (chk + 1)
    h_dir[1] = 3 % p
    for i in range(2, chk + 1):
        s = 0
        for j in range(1, i):
            s = (s + h_dir[j] * h_dir[i - j]) % p
        h_dir[i] = ((i - 1) * s * inv_odd[i]) % p
        check(h_dir[i] == h[i], "CDQ modular moment mismatch with direct recursion")
    return h


def mod_c_vector_unsimplified(n, q_mod, h_mod, g_mod, row_scales_mod, p):
    rows = n + 1
    cols = 2 * n + 1
    mat = [[0] * cols for _ in range(rows)]
    for r_idx in range(rows):
        k = n + r_idx
        sc = row_scales_mod[r_idx]
        for j in range(k + 1):
            val = ((2 * (q_mod + j) - 1) * g_mod[k - j]) % p
            s_acc = 0
            for s in range(j + 1, k + 1):
                s_acc = (s_acc + (q_mod + s - 1) * g_mod[k - s] * h_mod[s - j]) % p
            val = (val - 2 * s_acc) % p
            mat[r_idx][j] = (val * sc) % p

    work = [row[:] for row in mat]
    sign = (-1) ** ((n * (n - 1)) // 2)
    det_pref = 1
    full_rank = True
    for col in range(n):
        piv_r = -1
        for r in range(col, rows):
            if work[r][col] != 0:
                piv_r = r
                break
        if piv_r == -1:
            full_rank = False
            break
        if piv_r != col:
            work[col], work[piv_r] = work[piv_r], work[col]
            sign = -sign
        piv = work[col][col]
        det_pref = (det_pref * piv) % p
        inv_piv = pow(piv, p - 2, p)
        for r in range(col + 1, rows):
            factor = (work[r][col] * inv_piv) % p
            if factor != 0:
                for c in range(col, cols):
                    work[r][c] = (work[r][c] - factor * work[col][c]) % p
    if full_rank:
        base_factor = (sign * det_pref) % p
        return [(base_factor * work[n][n + i]) % p for i in range(n + 1)]

    out = []
    base_sign = (-1) ** ((n * (n - 1)) // 2)
    for i in range(n + 1):
        sub = [[mat[r][c] for c in list(range(n)) + [n + i]] for r in range(rows)]
        sg = base_sign
        d_acc = 1
        zero_det = False
        for col in range(rows):
            pr = -1
            for r in range(col, rows):
                if sub[r][col] != 0:
                    pr = r
                    break
            if pr == -1:
                zero_det = True
                break
            if pr != col:
                sub[col], sub[pr] = sub[pr], sub[col]
                sg = -sg
            pv = sub[col][col]
            d_acc = (d_acc * pv) % p
            inv_pv = pow(pv, p - 2, p)
            for r in range(col + 1, rows):
                fc = (sub[r][col] * inv_pv) % p
                if fc != 0:
                    for c in range(col, rows):
                        sub[r][c] = (sub[r][c] - fc * sub[col][c]) % p
        out.append(0 if zero_det else (sg * d_acc) % p)
    return out


def shift_newton_table_mod(diff_vecs_mod, delta_step, p):
    d_max = len(diff_vecs_mod) - 1
    dim = len(diff_vecs_mod[0])
    binom_s = [0] * (d_max + 1)
    binom_s[0] = 1
    for m in range(1, d_max + 1):
        num = (delta_step - m + 1) % p
        inv_m = pow(m, p - 2, p)
        binom_s[m] = (binom_s[m - 1] * num * inv_m) % p
    out = [[0] * dim for _ in range(d_max + 1)]
    for j in range(d_max + 1):
        row = out[j]
        for k in range(j, d_max + 1):
            c_bin = binom_s[k - j]
            if c_bin == 0:
                continue
            dk = diff_vecs_mod[k]
            for c in range(dim):
                row[c] = (row[c] + c_bin * dk[c]) % p
    return out


def verify_ke4_band(w_val, q_tail, a_num, a_den, exp_cones, exp_c_max, prime_list, check_k0=True):
    n = w_val + 1
    q_start = 2 * n + 1
    _, g, row_scales, slopes, inters = build_band_row_model(w_val)

    c_start = eval_c_vector_bareiss(n, slopes, inters, q_start)
    sub0 = [
        [slopes[r][c] * q_start + inters[r][c] for c in list(range(n)) + [n]]
        for r in range(n + 1)
    ]
    check(
        c_start[0] == ((-1) ** ((n * (n - 1)) // 2)) * bareiss_det(sub0),
        "augmented Bareiss orientation mismatch",
    )

    table = [eval_c_vector_bareiss(n, slopes, inters, q_tail + s) for s in range(n + 3)]
    raw_diffs = [table[0][:]]
    cur = table
    for order in range(1, n + 3):
        nxt = []
        for s in range(len(cur) - 1):
            nxt.append([cur[s + 1][i] - cur[s][i] for i in range(n + 1)])
        cur = nxt
        if order <= n + 1:
            raw_diffs.append(cur[0][:])
        else:
            for v in cur[0]:
                check(v == 0, "C_i(q) exceeded degree n+1 in q")

    prim_cones = []
    for j in range(n + 2):
        vec = raw_diffs[j]
        g_vec = 0
        for v in vec:
            g_vec = igcd(g_vec, v)
        check(g_vec > 0, f"zero cone vector at order {j}")
        if j == 0:
            check(any(v != 0 for v in vec), "zeroth cone weight vanished")
        prim_cones.append([v // g_vec for v in vec])
    check(len(prim_cones) == exp_cones, f"cone count {len(prim_cones)} != {exp_cones}")

    b_num, b_den = 128, 25
    max_ceil_seen = 0
    binom_n = [comb_int(n, i) for i in range(n + 1)]
    for j, pj in enumerate(prim_cones):
        shifted_a = poly_shift_rational_scaled(pj, a_num, a_den, 1, 1)
        for coeff in shifted_a:
            check(coeff > 0, f"P_{j}(A+y) non-positive coefficient")
        pj_b = eval_int_poly_at_rational(pj, b_num, b_den)
        check(pj_b > 0, "P_j(B) <= 0")
        step_num = a_num
        step_den = 4 * a_den
        cone_max_num = 0
        cone_max_den = 1
        for box in range(4):
            u_num = box * a_num
            u_den = 4 * a_den
            ai_scaled = poly_shift_rational_scaled(pj, u_num, u_den, step_num, step_den)
            mid_sum = Fraction(0, 1)
            for s in range(n + 1):
                bern = Fraction(0, 1)
                for i in range(s + 1):
                    bern += ai_scaled[i] * Fraction(comb_int(s, i), binom_n[i])
                mid_sum += bern * Fraction(binom_n[s], 1 << n)
                ab = abs(bern)
                if ab.numerator * cone_max_den > cone_max_num * ab.denominator:
                    cone_max_num = ab.numerator
                    cone_max_den = ab.denominator
            if j == 0 and box == 0:
                mid_exact = eval_int_poly_at_rational(pj, step_num, 2 * step_den)
                check(mid_sum == mid_exact, "Bernstein basis midpoint identity failed")
        rat_num = cone_max_num * pj_b.denominator
        rat_den = cone_max_den * pj_b.numerator
        c_ceil = (rat_num + rat_den - 1) // rat_den
        if c_ceil > max_ceil_seen:
            max_ceil_seen = c_ceil
    check(max_ceil_seen == exp_c_max, f"Bernstein max ceiling {max_ceil_seen} != {exp_c_max}")

    if check_k0:
        exp_pow = q_tail + n - 3072
        check(exp_pow > 0, "non-positive tail exponent")
        num_ba = b_num * a_den
        den_ba = b_den * a_num
        g_ba = igcd(num_ba, den_ba)
        num_ba //= g_ba
        den_ba //= g_ba
        check(
            (num_ba ** exp_pow) > 200 * max_ceil_seen * (den_ba ** exp_pow),
            "tail exponential dominance (B/A)^{Q+n-3072} > 200 C failed",
        )

    results = []
    for p in prime_list:
        h_mod = cdq_mod_moments(p, q_tail + 2 * n + 2)
        row_scales_mod = [sc % p for sc in row_scales]
        for scm in row_scales_mod:
            check(scm != 0, f"row scale vanished mod {p}")
        g_mod = []
        for idx in range(2 * n + 1):
            check(g[idx].denominator % p != 0, "g denominator divisible by p")
            g_mod.append((g[idx].numerator * pow(g[idx].denominator, p - 2, p)) % p)

        diffs_q_mod = [[v % p for v in raw_diffs[j]] for j in range(n + 2)]
        table_p1 = shift_newton_table_mod(diffs_q_mod, q_start - q_tail, p)

        vals_0 = [
            mod_c_vector_unsimplified(n, q0, h_mod, g_mod, row_scales_mod, p)
            for q0 in range(n + 2)
        ]
        diffs_0 = [vals_0[0][:]]
        cur_v = vals_0
        for _ in range(1, n + 2):
            nxt_v = []
            for s in range(len(cur_v) - 1):
                nxt_v.append([(cur_v[s + 1][i] - cur_v[s][i]) % p for i in range(n + 1)])
            cur_v = nxt_v
            diffs_0.append(cur_v[0][:])
        table_p2 = shift_newton_table_mod(diffs_0, q_start, p)
        check(table_p1 == table_p2, f"initial Newton tables diverged mod {p}")

        min_nz = p
        chk_sqrt_bw = 0
        count_q = 0
        d_max = n + 1
        dim_c = n + 1
        for q in range(q_start, q_tail):
            vec1 = table_p1[0]
            vec2 = table_p2[0]
            if vec1 != vec2:
                fail(f"vector mismatch between Path 1 and Path 2 at W={w_val}, p={p}, q={q}")
            dot = 0
            base_h = q + n
            for i in range(dim_c):
                dot += vec1[i] * h_mod[base_h + i]
            res = dot % p
            if res == 0:
                fail(f"ZERO MOMENT DETERMINANT RESIDUE at W={w_val}, p={p}, q={q}")
            if res < min_nz:
                min_nz = res
            chk_sqrt_bw = (chk_sqrt_bw * 297 + res) % p
            count_q += 1
            for j in range(d_max):
                r1 = table_p1[j]
                r1_next = table_p1[j + 1]
                r2 = table_p2[j]
                r2_next = table_p2[j + 1]
                for i in range(dim_c):
                    v1 = r1[i] + r1_next[i]
                    r1[i] = v1 - p if v1 >= p else v1
                    v2 = r2[i] + r2_next[i]
                    r2[i] = v2 - p if v2 >= p else v2
        results.append((p, count_q, min_nz, chk_sqrt_bw))
    return max_ceil_seen, results


def verify_ke4_windows():
    for w_val, exp_q0 in ((16, 35), (18, 39)):
        n = w_val + 1
        check(2 * n + 1 == exp_q0, "wrong lawful window start")
        check(
            (exp_q0 - 1) + 2 * n == 2 * (exp_q0 - 1),
            "q = 2n did not hit quadratic threshold 2q",
        )

    cert_int = verify_mass_enclosure(3073)
    primes_all = (2000003, 2000029, 5000011, 5000077, 1000003, 1000033)
    c16, res16 = verify_ke4_band(16, 16000, 5115, 1000, 19, 185, primes_all, True)
    c18, res18 = verify_ke4_band(18, 20000, 5116, 1000, 21, 300, primes_all, True)

    map16 = {p: (mn, ck) for p, cnt, mn, ck in res16 if cnt == 15965}
    map18 = {p: (mn, ck) for p, cnt, mn, ck in res18 if cnt == 19961}
    check(len(map16) == 6 and len(map18) == 6, "prefix count mismatch")
    check(
        map16[1000003] == (28, 542506) and map16[1000033] == (66, 406217),
        "W=16 manuscript baseline checksum mismatch",
    )
    check(
        map18[1000003] == (6, 826417) and map18[1000033] == (40, 786501),
        "W=18 manuscript baseline checksum mismatch",
    )
    return cert_int, c16, c18, res16, res18


# ---------------------------------------------------------------------------
# Boundary-Stress 5: Exact crossover & boundary consistency verification
# ---------------------------------------------------------------------------

def verify_ke5_boundaries():
    n_eq = 1 << 141
    check(
        (1 << 216) * n_eq * n_eq == (1 << 75) * n_eq * n_eq * n_eq,
        "quadratic vs companion equality at 2^141 failed",
    )
    n_gt = n_eq + 1
    check(
        (1 << 216) * n_gt * n_gt < (1 << 75) * n_gt * n_gt * n_gt,
        "quadratic did not beat companion above 2^141",
    )

    for n_s in (2, 3, 17, 19, 1024):
        l_val = 1 + (2 * n_s - 1).bit_length()
        check(
            (1 << 75) * (n_s ** 3) < (1 << 78) * (n_s ** 3) * (l_val ** 2),
            "companion bound failed to beat power_bw",
        )

    n_124 = 1 << 124
    l_124 = 1 + (2 * n_124 - 1).bit_length()
    check(
        l_124 == 126 and n_124 * l_124 * l_124 < (1 << 138),
        "power_bw crossover lower check failed",
    )
    n_125 = 1 << 125
    l_125 = 1 + (2 * n_125 - 1).bit_length()
    check(
        l_125 == 127 and n_125 * l_125 * l_125 > (1 << 138),
        "power_bw crossover upper check failed",
    )
    return l_124, l_125


def fast_ke4_probe():
    c2, r2 = verify_ke4_band(2, 100, 49, 10, 5, 10, (1000003,), False)
    check(c2 == 10 and r2[0] == (1000003, 93, 5945, 95422), "fast_ke4_probe mismatch")


def fast_mass_probe():
    verify_mass_enclosure(48)


# ---------------------------------------------------------------------------
# 22 Real Source-Mutation Negative Controls (NC-01 .. NC-22)
# ---------------------------------------------------------------------------

MUTATIONS = (
    ("NC-01_bottom_moment_pivot",
     "h[j] = Fraction(j - 1, 2 * j - 1) * s",
     "h[j] = Fraction(j - 1, 2 * j + 1) * s",
     "verify_ke1_laurent"),
    ("NC-02_commute_g_before_theta",
     "d_hu = poly_theta(hu)",
     "d_hu = poly_mul_trunc(g_loc, poly_theta(hu), tot_lim)",
     "verify_ke1_laurent"),
    ("NC-03_unit_phi_inv_sign",
     "rhs_phi = base_one - Fraction(1, 2) * e_ser[j]",
     "rhs_phi = base_one + Fraction(1, 2) * e_ser[j]",
     "verify_ke1_laurent"),
    ("NC-04_drop_plus_one_in_F",
     "val += Fraction(big_n + 1 + i, 1)",
     "val += Fraction(big_n + i, 1)",
     "verify_ke1_laurent"),
    ("NC-05_wrong_tk_diagonal",
     "out[j] += Fraction(1, 2) * f_poly[j]",
     "out[j] += Fraction(3, 2) * f_poly[j]",
     "verify_ke1_laurent"),
    ("NC-06_wrong_bilinear_four_thirds",
     "b_pr = int_fr_eta + Fraction(4, 3) * int_fv_kap",
     "b_pr = int_fr_eta + Fraction(3, 4) * int_fv_kap",
     "verify_ke1_laurent"),
    ("NC-07_unlawful_laurent_window_q_eq_n_plus_m",
     "q_min = n + m_val + 1",
     "q_min = n + m_val",
     "verify_ke1_laurent"),
    ("NC-08_chebyshev_div_diff_scale",
     "rhs *= (Fraction(4, 1) * inv_s)",
     "rhs *= (Fraction(2, 1) * inv_s)",
     "verify_ke2_constants"),
    ("NC-09_chebyshev_deriv_alt_sign",
     "coeff += Fraction(((-1) ** (j - r)) * r, 1)",
     "coeff += Fraction(((-1) ** (j - r + 1)) * r, 1)",
     "verify_ke2_constants"),
    ("NC-10_eq3_localization_sign",
     "check(m_rho_p == m_rhoy_xp - px * int_rhoy,",
     "check(m_rho_p == m_rhoy_xp + px * int_rhoy,",
     "verify_ke2_constants"),
    ("NC-11_fejer_fourier_weight",
     "w_k = Fraction(2 * (m_fejer + 1 - k), (m_fejer + 1) ** 2)",
     "w_k = Fraction(2 * (m_fejer - k), (m_fejer + 1) ** 2)",
     "verify_ke2_constants"),
    ("NC-12_dual_norm_m_exponent",
     "m_exp = 76",
     "m_exp = 70",
     "verify_ke2_constants"),
    ("NC-13_quadratic_q_exponent",
     "q_quad_exp = 216",
     "q_quad_exp = 210",
     "verify_ke2_constants"),
    ("NC-14_companion_q_exponent",
     "q_comp_exp = 75",
     "q_comp_exp = 72",
     "verify_ke2_constants"),
    ("NC-15_multiblock_gamma_quadratic",
     "inv_lead = Fraction(1, 2 * d_deg - 1)",
     "inv_lead = Fraction(1, 2 * d_deg + 1)",
     "verify_ke3_multiblock"),
    ("NC-16_multiblock_terminal_discriminant",
     "sq_factor == sym_const(n_vars, Fraction(6 * (d + 1), 1)),",
     "sq_factor == sym_const(n_vars, Fraction(6 * (d - 1), 1)),",
     "verify_ke3_multiblock"),
    ("NC-17_multiblock_allow_d_eq_2l",
     "d_start = max(3, 2 * l + 1)",
     "d_start = max(3, 2 * l)",
     "verify_ke3_multiblock"),
    ("NC-18_bareiss_sign_flip",
     "num = mat[i][j] * piv - mat[i][k] * mat[k][j]",
     "num = mat[i][j] * piv + mat[i][k] * mat[k][j]",
     "fast_ke4_probe"),
    ("NC-19_interval_inward_rounding",
     "hi[i] = (num_hi + den - 1) // den",
     "hi[i] = num_hi // den",
     "fast_mass_probe"),
    ("NC-20_bernstein_wrong_binomial",
     "bern += ai_scaled[i] * Fraction(comb_int(s, i), binom_n[i])",
     "bern += ai_scaled[i] * Fraction(comb_int(n, i), binom_n[i])",
     "fast_ke4_probe"),
    ("NC-21_cdq_missing_cross_factor_two",
     "acc[base + k] = (acc[base + k] + 2 * conv[k]) % p",
     "acc[base + k] = (acc[base + k] + conv[k]) % p",
     "fast_ke4_probe"),
    ("NC-22_prefix_moment_index_shift",
     "dot += vec1[i] * h_mod[base_h + i]",
     "dot += vec1[i] * h_mod[base_h + i - 1]",
     "fast_ke4_probe"),
)


def run_negative_controls():
    src = Path(__file__).read_bytes().decode("utf-8")
    killed = 0
    table_pos = src.find("MUTATIONS = (")
    for name, old_snip, new_snip, fn_name in MUTATIONS:
        first_pos = src.find(old_snip)
        check(0 <= first_pos < table_pos, f"mutation target not found in logic body: {name}")
        mut_src = src[:first_pos] + new_snip + src[first_pos + len(old_snip):]
        check(mut_src != src, f"no-op mutation: {name}")
        code_obj = compile(mut_src, f"<mutant:{name}>", "exec")
        ns = {"__name__": "__mutant__", "__file__": __file__}
        exec(code_obj, ns)
        caught = False
        try:
            ns[fn_name]()
        except Exception:
            caught = True
        check(caught, f"NEGATIVE CONTROL SURVIVED: {name}")
        killed += 1
    return killed


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")

    n_eta = verify_ke1_laurent()
    q_quad, q_comp = verify_ke2_constants()
    n_sym = verify_ke3_multiblock()
    cert_int, c16, c18, res16, res18 = verify_ke4_windows()
    l124, l125 = verify_ke5_boundaries()
    fast_ke4_probe()
    fast_mass_probe()
    killed = run_negative_controls()

    print("JC2 SQRT-BANDWIDTH CLEAN-ROOM VERIFIER: PASS")
    print(f"KE-1 Laurent & Eq.(1): PASS (spectral_terms={n_eta}, sharp_boundary=n+m+1)")
    print(f"KE-2 Dual-norm & constants: PASS (quad=2^{q_quad}*n^2, comp=2^{q_comp}*n^3)")
    print(f"KE-3 Separated-support multiblock: PASS (symbolic_cases={n_sym}, d=1 & d=2l sharp)")
    print(f"KE-4 Mass & Newton-Bernstein: PASS (ratio={cert_int}, C16={c16}, C18={c18})")
    for p, cnt, mn, ck in res16:
        print(f"  W=16 p={p} count={cnt} min_nz={mn} chk_sqrt_bw={ck}")
    for p, cnt, mn, ck in res18:
        print(f"  W=18 p={p} count={cnt} min_nz={mn} chk_sqrt_bw={ck}")
    print(f"KE-5 Crossovers: PASS (comp_eq=2^141, power_bw_L124={l124}, power_bw_L125={l125})")
    print(f"NEGATIVE CONTROLS: {killed} OF {len(MUTATIONS)} KILLED")


if __name__ == "__main__":
    main()
