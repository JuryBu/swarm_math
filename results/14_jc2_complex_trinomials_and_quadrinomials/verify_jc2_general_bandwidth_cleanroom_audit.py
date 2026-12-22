#!/usr/bin/env python3
"""Clean-room zero-float verifier for jc2_general_bandwidth_cleanroom_audit cold audit of jc2_general_bandwidth."""

import ast
from fractions import Fraction
import hashlib
import math
from pathlib import Path
import sys


def fdiv(a, b):
    if b == 0:
        raise ZeroDivisionError("exact rational division by zero")
    return Fraction(a.numerator * b.denominator, a.denominator * b.numerator)


def ceil_frac(q):
    num = q.numerator
    den = q.denominator
    return -((-num) // den)


def floor_frac(q):
    return q.numerator // q.denominator


def is_prime_int(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def lcm_int(a, b):
    if a == 0 or b == 0:
        return 0
    return abs(a * b) // math.gcd(a, b)


def build_moments(max_k):
    h = [Fraction(0)] * (max_k + 1)
    if max_k >= 1:
        h[1] = Fraction(3, 1)
    for i in range(2, max_k + 1):
        acc = Fraction(0)
        for j in range(1, i):
            acc += h[j] * h[i - j]
        h[i] = Fraction(i - 1, 2 * i - 1) * acc

    g = [Fraction(0)] * (max_k + 1)
    g[0] = Fraction(1, 1)
    for i in range(1, max_k + 1):
        acc = Fraction(0)
        for j in range(1, i + 1):
            acc += h[j] * g[i - j]
        g[i] = 2 * acc

    e1 = [Fraction(0)] * (max_k + 1)
    for i in range(1, max_k + 1):
        acc = 2 * h[i]
        for j in range(1, i):
            acc += h[j] * e1[i - j]
        e1[i] = acc

    e2 = [Fraction(0)] * (max_k + 1)
    for i in range(1, max_k + 1):
        acc = g[i]
        for j in range(1, i):
            acc -= Fraction(1, 2) * g[j] * e2[i - j]
        e2[i] = acc

    return h, g, e1, e2


def build_g_theta_h(h, g, max_l):
    gth = [Fraction(0)] * (max_l + 1)
    for l in range(1, max_l + 1):
        acc = Fraction(0)
        for r in range(1, l + 1):
            acc += g[l - r] * r * h[r]
        gth[l] = acc
    return gth


def affine_ab_tables(n, h, g, drop_j_shift=False, drop_gth=False):
    max_l = 2 * n
    gth = build_g_theta_h(h, g, max_l)
    a_mat = []
    b_mat = []
    for i in range(n + 1):
        k = n + i
        arow = []
        brow = []
        for j in range(2 * n + 1):
            if j > k:
                arow.append(Fraction(0))
                brow.append(Fraction(0))
            else:
                l = k - j
                d0 = 1 if l == 0 else 0
                aval = g[l] + d0
                j_term = Fraction(0) if drop_j_shift else j * aval
                g_term = Fraction(0) if drop_gth else 2 * gth[l]
                bval = j_term - d0 - g_term
                arow.append(aval)
                brow.append(bval)
        a_mat.append(arow)
        b_mat.append(brow)
    return a_mat, b_mat


def conv_entry_a275(k, j, q_val, h, g):
    if j > k:
        return Fraction(0)
    l = k - j
    acc = (2 * (q_val + j) - 1) * g[l]
    sub = Fraction(0)
    for v in range(j, k + 1):
        sub += g[k - v] * (q_val + v - 1) * h[v - j]
    return acc - 2 * sub


def row_scale_ab(a_mat, b_mat):
    n_rows = len(a_mat)
    n_cols = len(a_mat[0])
    factors = []
    sa = []
    sb = []
    for i in range(n_rows):
        lc = 1
        for j in range(n_cols):
            lc = lcm_int(lc, a_mat[i][j].denominator)
            lc = lcm_int(lc, b_mat[i][j].denominator)
        factors.append(lc)
        sa.append([int((a_mat[i][j] * lc).numerator) for j in range(n_cols)])
        sb.append([int((b_mat[i][j] * lc).numerator) for j in range(n_cols)])
    return sa, sb, factors


def bareiss_det_int(mat):
    m = len(mat)
    if m == 0:
        return 1
    a = [list(row) for row in mat]
    sign = 1
    prev = 1
    for k in range(m - 1):
        if a[k][k] == 0:
            piv = -1
            for r in range(k + 1, m):
                if a[r][k] != 0:
                    piv = r
                    break
            if piv == -1:
                return 0
            a[k], a[piv] = a[piv], a[k]
            sign = -sign
        ak = a[k][k]
        for i in range(k + 1, m):
            for j in range(k + 1, m):
                a[i][j] = (a[i][j] * ak - a[i][k] * a[k][j]) // prev
            a[i][k] = 0
        prev = ak
    return sign * a[m - 1][m - 1]


def det_frac(mat):
    m = len(mat)
    if m == 0:
        return Fraction(1, 1)
    factors = []
    imat = []
    prod = 1
    for i in range(m):
        lc = 1
        for j in range(m):
            lc = lcm_int(lc, mat[i][j].denominator)
        factors.append(lc)
        prod *= lc
        imat.append([int((mat[i][j] * lc).numerator) for j in range(m)])
    return Fraction(bareiss_det_int(imat), prod)


def orientation_sign(n, wrong_sign=False):
    exp = (n * (n - 1)) // 2 if wrong_sign else (n * (n + 1)) // 2
    return -1 if (exp % 2 == 1) else 1


def eval_p_from_rows_int(rows_int, n, wrong_sign=False):
    s = orientation_sign(n, wrong_sign=wrong_sign)
    d_vals = []
    for i in range(n + 1):
        minor = [rows_int[r][:n] for r in range(n + 1) if r != i]
        di = bareiss_det_int(minor)
        lam = s * (-1 if (i % 2 == 1) else 1) * di
        d_vals.append(lam)
    coeffs = [0] * (n + 1)
    for i in range(n + 1):
        lam = d_vals[i]
        for v in range(n + 1):
            coeffs[v] += lam * rows_int[i][n + v]
    return coeffs, d_vals


def eval_p_at_q_int(sa, sb, n, q_val, wrong_sign=False):
    rows = [
        [q_val * sa[i][j] + sb[i][j] for j in range(2 * n + 1)]
        for i in range(n + 1)
    ]
    coeffs, _ = eval_p_from_rows_int(rows, n, wrong_sign=wrong_sign)
    return coeffs


def newton_to_power_basis_frac(vals_at_0_to_m, scale_den):
    m = len(vals_at_0_to_m) - 1
    deg_x = len(vals_at_0_to_m[0]) - 1
    diffs = [[Fraction(c, scale_den) for c in row] for row in vals_at_0_to_m]
    newton_c = [list(diffs[0])]
    for step in range(1, m + 1):
        nxt = []
        for idx in range(m + 1 - step):
            nxt.append([
                diffs[idx + 1][v] - diffs[idx][v] for v in range(deg_x + 1)
            ])
        diffs = nxt
        newton_c.append(list(diffs[0]))

    binom_poly = [[Fraction(1, 1)]]
    for k in range(1, m + 1):
        prev = binom_poly[k - 1]
        cur = [Fraction(0)] * (k + 1)
        for d in range(k):
            cur[d + 1] += fdiv(prev[d], Fraction(k, 1))
            cur[d] -= fdiv(prev[d] * (k - 1), Fraction(k, 1))
        binom_poly.append(cur)

    c_ij = [[Fraction(0)] * (deg_x + 1) for _ in range(m + 1)]
    for k in range(m + 1):
        bp = binom_poly[k]
        nc = newton_c[k]
        for i_pow in range(k + 1):
            w = bp[i_pow]
            for j_pow in range(deg_x + 1):
                c_ij[i_pow][j_pow] += w * nc[j_pow]
    return c_ij


def solve_linear_frac(mat, rhs):
    n = len(mat)
    aug = [list(mat[i]) + [rhs[i]] for i in range(n)]
    for col in range(n):
        piv = col
        while piv < n and aug[piv][col] == 0:
            piv += 1
        if piv == n:
            raise ValueError("singular linear system")
        aug[col], aug[piv] = aug[piv], aug[col]
        pv = aug[col][col]
        for row in range(col + 1, n):
            if aug[row][col] != 0:
                fac = fdiv(aug[row][col], pv)
                for c in range(col, n + 1):
                    aug[row][c] -= fac * aug[col][c]
    sol = [Fraction(0)] * n
    for row in range(n - 1, -1, -1):
        acc = aug[row][n]
        for c in range(row + 1, n):
            acc -= aug[row][c] * sol[c]
        sol[row] = fdiv(acc, aug[row][row])
    return sol


def poly_eval_frac(poly, x):
    acc = Fraction(0)
    for c in reversed(poly):
        acc = acc * x + c
    return acc


def poly_divmod_frac(a_poly, b_poly):
    a = list(a_poly)
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    b = list(b_poly)
    while len(b) > 1 and b[-1] == 0:
        b.pop()
    da = len(a) - 1
    db = len(b) - 1
    if da < db:
        return [Fraction(0)], a
    quo = [Fraction(0)] * (da - db + 1)
    rem = list(a)
    lcb = b[-1]
    for k in range(da - db, -1, -1):
        c = fdiv(rem[k + db], lcb)
        quo[k] = c
        for j in range(db + 1):
            rem[k + j] -= c * b[j]
    while len(rem) > 1 and rem[-1] == 0:
        rem.pop()
    return quo, rem


def sturm_simple_roots_in_open(poly, left_x, right_x):
    if poly_eval_frac(poly, left_x) == 0 or poly_eval_frac(poly, right_x) == 0:
        return -2
    dpoly = [poly[i] * i for i in range(1, len(poly))]
    chain = [list(poly), dpoly]
    while len(chain[-1]) > 1:
        _, rem = poly_divmod_frac(chain[-2], chain[-1])
        if len(rem) == 1 and rem[0] == 0:
            return -1
        chain.append([-c for c in rem])

    def changes(pt):
        vals = [poly_eval_frac(f, pt) for f in chain]
        signs = [1 if v > 0 else -1 for v in vals if v != 0]
        cnt = 0
        for idx in range(len(signs) - 1):
            if signs[idx] != signs[idx + 1]:
                cnt += 1
        return cnt

    return changes(left_x) - changes(right_x)


def series_mul_trunc(a, b, deg):
    out = [Fraction(0)] * (deg + 1)
    la = min(len(a) - 1, deg)
    lb = min(len(b) - 1, deg)
    for i in range(la + 1):
        ai = a[i]
        if ai == 0:
            continue
        lim = min(lb, deg - i)
        for j in range(lim + 1):
            out[i + j] += ai * b[j]
    return out


def full_nonlinear_g_times_e(p0, g_ser, u_vec, t0_vec, q_val, max_deg):
    p_ser = list(p0[: max_deg + 1])
    for j, uj in enumerate(u_vec):
        if q_val + j <= max_deg:
            p_ser[q_val + j] += uj
    t_ser = [Fraction(0)] * (max_deg + 1)
    for r, tr in enumerate(t0_vec):
        if q_val + r <= max_deg:
            t_ser[q_val + r] += tr

    p2 = series_mul_trunc(p_ser, p_ser, max_deg)
    tp = series_mul_trunc(t_ser, p_ser, max_deg)
    t2 = series_mul_trunc(t_ser, t_ser, max_deg)

    e_ser = [Fraction(0)] * (max_deg + 1)
    for m in range(max_deg + 1):
        val = (1 - m) * p2[m] + p_ser[m] - 6 * tp[m] + 3 * t2[m] - 3 * t_ser[m]
        if m == 1:
            val -= 3
        e_ser[m] = val
    return series_mul_trunc(g_ser, e_ser, max_deg)


def check_pos01_a226_and_analytic_constants():
    r = Fraction(1, 4)
    n_steps = 128
    rs_map = Fraction(0)
    rs_lip = Fraction(0)
    for k in range(1, n_steps + 1):
        u = fdiv(r * k, Fraction(n_steps, 1))
        lu = Fraction(5, 9) - 2 * u * u
        du = lu - u - u * u
        if du <= 0:
            return False, "D(u) non-positive"
        du_step = fdiv(r, Fraction(n_steps, 1))
        rs_map += fdiv(Fraction(2, 3) * u * lu, du) * du_step
        rs_lip += fdiv(2 * (u ** 3) * (u + u * u), du * du) * du_step
    rs_map = fdiv(rs_map, r * r)
    rs_lip = fdiv(rs_lip, r * r)
    if not (rs_map < Fraction(646, 1000) and rs_lip < Fraction(243, 1000)):
        return False, "TRINOMIAL_ZERO_GAP Riemann sums failed"

    lr = Fraction(5, 9) - 2 * r * r
    delta = fdiv(r + r * r, lr)
    re_a_min = fdiv(Fraction(1, 1), 3 * (1 + delta))
    r_max = Fraction(2, 9)
    sr = Fraction(23, 100)
    if not (delta == Fraction(45, 62) and re_a_min == Fraction(62, 321)):
        return False, "TRINOMIAL_ZERO_GAP delta/Re(A) mismatch"
    if not (fdiv(r * r * re_a_min, r_max) > sr * sr):
        return False, "TRINOMIAL_ZERO_GAP Rouche s_r bound failed"

    q1_sq_min = 3 * Fraction(5, 27)
    q1_sq_max = 3 * Fraction(2, 9)
    if not (Fraction(49, 100) < q1_sq_min and q1_sq_max < 1):
        return False, "TRINOMIAL_ZERO_GAP Q1 range failed"

    t_max = Fraction(1, 100)
    inv_sr = Fraction(100, 23)
    geom_tail = fdiv(
        Fraction(1, 4) * inv_sr * inv_sr,
        1 - inv_sr * t_max,
    )
    if not (geom_tail == Fraction(1250, 253) and geom_tail < 5):
        return False, "Sec3 5*t^2 bound failed"
    if not (Fraction(7, 10) - 5 * t_max > Fraction(1, 2)):
        return False, "Sec3 Im(q_*) >= t/2 failed"
    if not (1 + 5 * t_max < 2):
        return False, "Sec3 |q_*| <= 2t failed"

    pi_lo = Fraction(31415, 10000)
    pi_hi = Fraction(31416, 10000)
    if not (4 * pi_hi * pi_hi * 6 < 400):
        return False, "Sec3 dmu/dx >= sqrt(u)/20 failed"
    if not (2 * pi_hi < 16):
        return False, "Sec3 deta/dx >= 1/(16*sqrt(u)) failed"
    if not (16 * 16 * 6 < 16 * 16 * pi_lo * pi_lo):
        return False, "Sec3 deta/dx <= 16/sqrt(u) failed"

    if not (fdiv(Fraction(1, 4), Fraction(27, 5)) > Fraction(1, 24)):
        return False, "Sec4 B/A >= 1 + delta/24 failed"

    for ell in (Fraction(1, 1), Fraction(1, 8192), Fraction(3, 5)):
        for n in range(1, 6):
            gram = [
                [fdiv(ell ** (i + j + 1), Fraction(i + j + 1, 1))
                 for j in range(n)]
                for i in range(n)
            ]
            lhs = det_frac(gram)
            rhs = Fraction(1, 1)
            for j in range(n):
                c2j = math.comb(2 * j, j)
                rhs *= fdiv(
                    ell ** (2 * j + 1),
                    Fraction((2 * j + 1) * c2j * c2j, 1),
                )
            if lhs != rhs:
                return False, "Sec4 shifted Legendre Gram det failed"

    return True, "OK"


def check_pos02_sec1_identities(h, g, q_offset=1, drop_gth=False):
    p0 = [Fraction(0)] * 90
    p0[0] = Fraction(-1, 1)
    for k in range(1, 90):
        p0[k] = h[k]
    e0 = full_nonlinear_g_times_e(p0, [Fraction(1, 1)], [], [], 10, 40)
    if any(c != 0 for c in e0):
        return False, "E(P^0, 0) != 0"

    for w in range(1, 11):
        n = w + 1
        a_mat, b_mat = affine_ab_tables(n, h, g, drop_gth=drop_gth)
        for q_val in (2 * n + 1, 2 * n + 6):
            for i in range(n + 1):
                k = n + i
                for j in range(2 * n + 1):
                    lhs = q_val * a_mat[i][j] + b_mat[i][j]
                    rhs = conv_entry_a275(k, j, q_val, h, g)
                    if lhs != rhs:
                        return False, f"affine!=conv at W={w}"

    for w in (1, 2, 3, 4, 8, 10):
        n = w + 1
        q_val = 2 * n + q_offset
        max_deg = q_val + 2 * n
        if max_deg >= len(h):
            return False, "moment table too short"
        p0_loc = [Fraction(-1, 1)] + [h[k] for k in range(1, max_deg + 1)]
        g_loc = g[: max_deg + 1]
        a_mat, b_mat = affine_ab_tables(n, h, g, drop_gth=drop_gth)

        u_sample = [Fraction((j % 5) - 2, 3) for j in range(n)]
        for j in range(n, 2 * n + 1):
            u_sample.append(-h[q_val + j])

        for r_dir in range(w + 1):
            t0 = [Fraction(0)] * (w + 1)
            t0[r_dir] = Fraction(7, 5)
            ge = full_nonlinear_g_times_e(
                p0_loc, g_loc, u_sample, t0, q_val, max_deg
            )
            for i in range(n + 1):
                k = n + i
                lin = Fraction(0)
                for j in range(2 * n + 1):
                    lin += (q_val * a_mat[i][j] + b_mat[i][j]) * u_sample[j]
                if ge[q_val + k] != lin:
                    return False, f"nonlinear mismatch W={w} q={q_val}"
    return True, "OK"


def check_pos03_sec2_spectral_and_subleading(
    h, g, e1, e2, wrong_sign=False, use_sigma_for_ortho=False,
    drop_j_shift=False
):
    for k in range(1, len(e1)):
        if e1[k] != e2[k]:
            return False, "eta moments dual recurrence mismatch"

    for w in range(1, 11):
        n = w + 1
        gn = [[g[1 + i + j] for j in range(n)] for i in range(n)]
        en = [[e1[1 + i + j] for j in range(n)] for i in range(n)]
        det_gn = det_frac(gn)
        det_en = det_frac(en)
        if not (det_gn > 0 and det_en > 0):
            return False, f"Gram not positive definite at W={w}"

        pi_n = solve_linear_frac(
            gn, [-g[1 + n + i] for i in range(n)]
        ) + [Fraction(1, 1)]
        rn = [Fraction(0)] * n
        for deg_i in range(1, n + 1):
            ci = pi_n[deg_i]
            for v in range(deg_i):
                rn[v] += ci * g[deg_i - v]
        pi_tilde = [
            pi_n[v] + (Fraction(1, 2) * rn[v] if v < n else Fraction(0))
            for v in range(n + 1)
        ]

        a_mat, b_mat = affine_ab_tables(
            n, h, g, drop_j_shift=drop_j_shift
        )
        sa, sb, factors = row_scale_ab(a_mat, b_mat)
        fprod = 1
        for f in factors:
            fprod *= f

        da_int, lams_int = eval_p_from_rows_int(
            sa, n, wrong_sign=wrong_sign
        )
        lam_n = Fraction(lams_int[n], fprod // factors[n])
        if lam_n != det_gn:
            return False, f"lambda_n != det(G_n) at W={w}"

        da_poly = [Fraction(c, fprod) for c in da_int]
        kn = 2 * det_gn
        for v in range(n + 1):
            if da_poly[v] != kn * pi_tilde[v]:
                return False, f"D(a;x) != 2*det(G_n)*pi_tilde at W={w}"

        meas = g if use_sigma_for_ortho else e1
        for k_pow in range(n):
            ip = Fraction(0)
            for v in range(n + 1):
                ip += pi_tilde[v] * meas[1 + k_pow + v]
            if ip != 0:
                return False, f"orthogonality failed at W={w} k={k_pow}"

        roots_cnt = sturm_simple_roots_in_open(
            pi_tilde, Fraction(0, 1), Fraction(5115, 1000)
        )
        if roots_cnt != n:
            return False, f"pi_tilde roots outside (0, 5.115) at W={w}"

        if poly_eval_frac(pi_n, Fraction(27, 5)) >= 0:
            return False, f"sigma pi_n missing outlier sign at W={w}"
        if poly_eval_frac(pi_n, Fraction(12, 1)) <= 0:
            return False, f"sigma pi_n missing <12 root at W={w}"

        vals = [
            eval_p_at_q_int(sa, sb, n, qv, wrong_sign=wrong_sign)
            for qv in range(n + 2)
        ]
        c_ij = newton_to_power_basis_frac(vals, fprod)
        if c_ij[n + 1] != da_poly:
            return False, f"leading q^(n+1) mismatch at W={w}"

        sub_sum = [Fraction(0)] * (n + 1)
        a_ref, b_ref = affine_ab_tables(n, h, g, drop_j_shift=False)
        sa_ref, sb_ref, fac_ref = row_scale_ab(a_ref, b_ref)
        fp_ref = 1
        for f in fac_ref:
            fp_ref *= f
        vals_ref = [
            eval_p_at_q_int(sa_ref, sb_ref, n, qv, wrong_sign=wrong_sign)
            for qv in range(n + 2)
        ]
        c_ij_ref = newton_to_power_basis_frac(vals_ref, fp_ref)
        for row_idx in range(n + 1):
            mixed = [
                sb[r] if r == row_idx else sa[r] for r in range(n + 1)
            ]
            m_int, _ = eval_p_from_rows_int(
                mixed, n, wrong_sign=wrong_sign
            )
            for v in range(n + 1):
                sub_sum[v] += Fraction(m_int[v], fprod)
        if sub_sum != c_ij_ref[n]:
            return False, f"subleading q^n mismatch at W={w}"

    return True, "OK"


def compute_explicit_qw_list(h, g, drop_leading_layer=False):
    expected_bits = [158, 197, 238, 278, 319, 361, 403, 445, 488, 531]
    got_bits = []
    a_band = Fraction(1, 4096)
    for w in range(1, 11):
        n = w + 1
        a_mat, b_mat = affine_ab_tables(n, h, g)
        sa, sb, factors = row_scale_ab(a_mat, b_mat)
        fprod = 1
        for f in factors:
            fprod *= f
        vals = [eval_p_at_q_int(sa, sb, n, qv) for qv in range(n + 2)]
        c_ij = newton_to_power_basis_frac(vals, 1)
        if drop_leading_layer:
            c_ij[n + 1] = [Fraction(0)] * (n + 1)

        u_star = Fraction(0)
        for i_pow in range(n + 2):
            for j_pow in range(n + 1):
                u_star += abs(c_ij[i_pow][j_pow]) * (6 ** j_pow)

        gn = [[g[1 + i + j] for j in range(n)] for i in range(n)]
        kn_scaled = 2 * det_frac(gn) * fprod
        if c_ij[n + 1][n] != kn_scaled:
            return False, f"scaled K_n mismatch at W={w}", []

        delta_n = fdiv(
            a_band,
            Fraction(2 + 512 * ((2 * n + 1) ** 2), 1),
        )
        h_star = Fraction(1, 2) * kn_scaled * (fdiv(delta_n, Fraction(2, 1)) ** n)
        b_star = fdiv(fdiv(delta_n, Fraction(4, 1)) ** 2, Fraction(30, 1))

        t1 = 2 * n
        t2 = floor_frac(fdiv(u_star, h_star))
        t3 = floor_frac(fdiv(72 * u_star, delta_n * h_star * b_star))
        qw = 1 + max(t1, t2, t3)
        got_bits.append(qw.bit_length())

    if got_bits != expected_bits:
        return False, f"Q(W) bits {got_bits} != {expected_bits}", got_bits
    return True, "OK", got_bits


def check_pos05_moment_envelope(
    b_cut=Fraction(5115, 1000), corrupt_recurrence=False
):
    d_scale = 1 << 180
    ell = [0] * 1026
    upp = [0] * 1026
    ell[1] = (3 * d_scale) // 5
    upp[1] = -((-3 * d_scale) // 5)
    for k in range(2, 1026):
        s_lo = 0
        s_hi = 0
        half = k // 2
        for j in range(1, half + 1):
            if j == k - j:
                s_lo += ell[j] * ell[j]
                s_hi += upp[j] * upp[j]
            else:
                s_lo += 2 * ell[j] * ell[k - j]
                s_hi += 2 * upp[j] * upp[k - j]
        mult = k if corrupt_recurrence else (k - 1)
        den = (2 * k - 1) * d_scale
        ell[k] = (mult * s_lo) // den
        upp[k] = -((-mult * s_hi) // den)

    digits = (1000000 * 5 * ell[1025]) // upp[1024]
    if digits != 5116695:
        return False, f"moment ratio digits={digits} != 5116695"

    mean_lo = Fraction(5 * ell[1025], upp[1024])
    if not (mean_lo > Fraction(51166, 10000)):
        return False, "mean_lo <= 5.1166"

    s_hi = Fraction(27, 5)
    if b_cut >= s_hi:
        return False, "B >= 27/5"
    theta_lo = fdiv(mean_lo - b_cut, s_hi - b_cut)
    if not (theta_lo > Fraction(1, 180)):
        return False, "theta_lo <= 1/180"
    return True, "OK"


def shift_poly_frac(poly_int, shift_x):
    deg = len(poly_int) - 1
    c = [Fraction(v, 1) for v in poly_int]
    for k in range(deg):
        for i in range(deg - 1, k - 1, -1):
            c[i] += shift_x * c[i + 1]
    return c


def bernstein_max_on_boxes(poly_int, box_starts, box_len):
    n = len(poly_int) - 1
    l_max = Fraction(0)
    c_n = [math.comb(n, j) for j in range(n + 1)]
    for u in box_starts:
        e_vec = shift_poly_frac(poly_int, u)
        ell_pows = [Fraction(1, 1)]
        for _ in range(n):
            ell_pows.append(ell_pows[-1] * box_len)
        for s in range(n + 1):
            beta_s = Fraction(0)
            for j in range(s + 1):
                w = Fraction(math.comb(s, j), c_n[j])
                beta_s += e_vec[j] * ell_pows[j] * w
            if abs(beta_s) > l_max:
                l_max = abs(beta_s)
    return l_max


def verify_cone_and_tail_for_w(
    w, q_tail, a_cut, b_cut, expected_ceils, cap_c, h, g,
    primitive_before_diff=False, single_box_only=False
):
    n = w + 1
    a_mat, b_mat = affine_ab_tables(n, h, g)
    sa, sb, _ = row_scale_ab(a_mat, b_mat)

    nodes = [
        eval_p_at_q_int(sa, sb, n, q_tail + idx) for idx in range(n + 3)
    ]
    base_nodes = [list(row) for row in nodes[: n + 2]]
    if primitive_before_diff:
        for idx in range(n + 2):
            gv = 0
            for c in base_nodes[idx]:
                gv = math.gcd(gv, abs(c))
            if gv > 0:
                base_nodes[idx] = [c // gv for c in base_nodes[idx]]

    diffs = [list(row) for row in base_nodes]
    raw_deltas = [list(diffs[0])]
    for step in range(1, n + 2):
        nxt = []
        for idx in range(n + 2 - step):
            nxt.append([
                diffs[idx + 1][v] - diffs[idx][v] for v in range(n + 1)
            ])
        diffs = nxt
        raw_deltas.append(list(diffs[0]))

    d_list = []
    p_list = []
    for i in range(n + 2):
        gv = 0
        for c in raw_deltas[i]:
            gv = math.gcd(gv, abs(c))
        if gv <= 0:
            return False, f"zero forward difference i={i}"
        d_list.append(gv)
        p_list.append([c // gv for c in raw_deltas[i]])

    recon = [0] * (n + 1)
    for i in range(n + 2):
        w_bin = math.comb(n + 2, i) * d_list[i]
        for v in range(n + 1):
            recon[v] += w_bin * p_list[i][v]
    if recon != nodes[n + 2]:
        return False, "Newton cone reconstruction failed at Q+n+2"

    got_ceils = []
    for i in range(n + 2):
        shifted = shift_poly_frac(p_list[i], a_cut)
        if any(c <= 0 for c in shifted):
            return False, f"P_{i}(A+y) not all positive"

        hi = poly_eval_frac([Fraction(c, 1) for c in p_list[i]], b_cut)
        if hi <= 0:
            return False, f"H_{i} <= 0"

        if single_box_only:
            starts = (Fraction(0, 1),)
            blen = a_cut
        else:
            half_a = fdiv(a_cut, Fraction(2, 1))
            starts = (Fraction(0, 1), half_a)
            blen = half_a

        li = bernstein_max_on_boxes(p_list[i], starts, blen)
        ci = ceil_frac(fdiv(li, hi))
        got_ceils.append(ci)
        if ci > cap_c:
            return False, f"ceil(L_{i}/H_{i})={ci} > {cap_c}"

    if expected_ceils is not None and got_ceils != expected_ceils:
        return False, f"ceil table {got_ceils} != {expected_ceils}"

    e_min = q_tail + n - 1024
    if e_min <= 0:
        return False, "e_min <= 0"
    common_den = lcm_int(a_cut.denominator, b_cut.denominator)
    b_int = int((b_cut * common_den).numerator)
    a_int = int((a_cut * common_den).numerator)
    if not ((b_int ** e_min) > 180 * cap_c * (a_int ** e_min)):
        return False, "tail integer power inequality failed"

    return True, "OK"


def build_moments_mod_p(max_k, mod_p):
    if not is_prime_int(mod_p):
        return None, None, "modulus is composite"
    inv_odd = [0] * (max_k + 1)
    for k in range(1, max_k + 1):
        denom = (2 * k - 1) % mod_p
        if denom == 0:
            return None, None, f"2k-1 divisible by p at k={k}"
        inv_odd[k] = pow(denom, mod_p - 2, mod_p)

    h_mod = [0] * (max_k + 1)
    if max_k >= 1:
        h_mod[1] = 3 % mod_p
    for i in range(2, max_k + 1):
        acc = 0
        half = i // 2
        for j in range(1, half + 1):
            if j == i - j:
                acc += h_mod[j] * h_mod[j]
            else:
                acc += 2 * h_mod[j] * h_mod[i - j]
        h_mod[i] = ((i - 1) * (acc % mod_p) * inv_odd[i]) % mod_p

    g_mod = [0] * (max_k + 1)
    g_mod[0] = 1
    for i in range(1, min(max_k, 40) + 1):
        acc = 0
        for j in range(1, i + 1):
            acc += h_mod[j] * g_mod[i - j]
        g_mod[i] = (2 * acc) % mod_p

    return h_mod, g_mod, "OK"


def det_mod_p(mat, mod_p):
    m = len(mat)
    a = [list(row) for row in mat]
    det = 1
    for col in range(m):
        piv = col
        while piv < m and a[piv][col] == 0:
            piv += 1
        if piv == m:
            return 0
        if piv != col:
            a[col], a[piv] = a[piv], a[col]
            det = (mod_p - det) % mod_p
        pv = a[col][col]
        det = (det * pv) % mod_p
        inv_pv = pow(pv, mod_p - 2, mod_p)
        for row in range(col + 1, m):
            entry = a[row][col]
            if entry != 0:
                fac = (entry * inv_pv) % mod_p
                r_ref = a[row]
                c_ref = a[col]
                for c in range(col + 1, m):
                    r_ref[c] = (r_ref[c] - fac * c_ref[c]) % mod_p
    return det


def verify_prefix_dual_routes_mod_p(
    w, q_start, q_end, mod_p, h_frac, g_frac, h_mod, g_mod,
    inject_zero_at=None, tamper_route2=False
):
    if h_mod[1] % mod_p != 3 % mod_p:
        return False, 'h_mod[1] tampered', 0
    for chk_i in (2, 5, 19, 23, q_start + w + 1, q_end + 2 * (w + 1)):
        if chk_i < len(h_mod):
            acc_chk = 0
            for j_chk in range(1, chk_i):
                acc_chk += h_mod[j_chk] * h_mod[chk_i - j_chk]
            lhs_chk = ((2 * chk_i - 1) * h_mod[chk_i]) % mod_p
            rhs_chk = ((chk_i - 1) * acc_chk) % mod_p
            if lhs_chk != rhs_chk:
                return False, f'h_mod tampered at {chk_i}', 0
    n = w + 1
    a_mat, b_mat = affine_ab_tables(n, h_frac, g_frac)
    sa, sb, factors = row_scale_ab(a_mat, b_mat)
    fprod_mod = 1
    for f in factors:
        fprod_mod = (fprod_mod * (f % mod_p)) % mod_p

    small_vals = [eval_p_at_q_int(sa, sb, n, qv) for qv in range(n + 2)]
    diffs = [[[c % mod_p for c in row] for row in small_vals][0]]
    cur = [[c % mod_p for c in row] for row in small_vals]
    for step in range(1, n + 2):
        nxt = []
        for idx in range(n + 2 - step):
            nxt.append([
                (cur[idx + 1][v] - cur[idx][v]) % mod_p for v in range(n + 1)
            ])
        cur = nxt
        diffs.append(list(cur[0]))

    state = [list(row) for row in diffs]
    r1_map = {}
    for q_val in range(0, q_end + 1):
        if q_val >= q_start:
            poly_q = state[0]
            acc = 0
            base_idx = q_val + n
            for v in range(n + 1):
                acc += poly_q[v] * h_mod[base_idx + v]
            val = acc % mod_p
            if inject_zero_at is not None and q_val == inject_zero_at:
                val = 0
            r1_map[q_val] = val
        for d_idx in range(n + 1):
            s_cur = state[d_idx]
            s_nxt = state[d_idx + 1]
            for v in range(n + 1):
                s_cur[v] = (s_cur[v] + s_nxt[v]) % mod_p

    a_raw = [[0] * (2 * n + 1) for _ in range(n + 1)]
    b_raw = [[0] * (2 * n + 1) for _ in range(n + 1)]
    for i in range(n + 1):
        k = n + i
        for j in range(k + 1):
            l = k - j
            a_entry = 2 * g_mod[l]
            b_entry = (2 * j - 1) * g_mod[l]
            sub_a = 0
            sub_b = 0
            for v in range(j + 1, k + 1):
                gh = (g_mod[k - v] * h_mod[v - j]) % mod_p
                sub_a += gh
                sub_b += (v - 1) * gh
            a_raw[i][j] = (a_entry - 2 * sub_a) % mod_p
            b_raw[i][j] = (b_entry - 2 * sub_b) % mod_p

    if tamper_route2:
        b_raw[0][0] = (b_raw[0][0] + 1) % mod_p

    s_orient = orientation_sign(n)
    neg1_n = -1 if (n % 2 == 1) else 1
    scale_orient = (s_orient * neg1_n * fprod_mod) % mod_p

    min_res = mod_p
    zeros = 0
    for q_val in range(q_start, q_end + 1):
        aug = []
        base_idx = q_val + n
        for i in range(n + 1):
            ar = a_raw[i]
            br = b_raw[i]
            row = [(q_val * ar[j] + br[j]) % mod_p for j in range(n)]
            tail = 0
            for v in range(n + 1):
                col = n + v
                tail += ((q_val * ar[col] + br[col]) % mod_p) * h_mod[base_idx + v]
            row.append(tail % mod_p)
            aug.append(row)
        r2_val = (scale_orient * det_mod_p(aug, mod_p)) % mod_p
        r1_val = r1_map[q_val]
        if r1_val != r2_val:
            return False, f"R1!=R2 at W={w} p={mod_p} q={q_val}", min_res
        if r1_val == 0:
            zeros += 1
        if r1_val < min_res:
            min_res = r1_val

    if zeros != 0:
        return False, f"found {zeros} zero residues at W={w} p={mod_p}", min_res
    return True, "OK", min_res


def scan_source_hygiene(raw_bytes):
    if raw_bytes.startswith(b"\xef\xbb\xbf"):
        return False, "BOM detected"
    if b"\r" in raw_bytes:
        return False, "CR/CRLF detected"
    lines = raw_bytes.split(b"\n")
    max_len = max(len(line) for line in lines)
    if max_len > 240:
        return False, f"line exceeds 240 UTF-8 bytes ({max_len})"

    src = raw_bytes.decode("utf-8")
    tree = ast.parse(src)
    for node in ast.walk(tree):
        if isinstance(node, ast.Assert):
            return False, "ast.Assert forbidden"
        if hasattr(ast, "Match") and isinstance(node, ast.Match):
            return False, "ast.Match forbidden"
        if isinstance(node, ast.Div):
            return False, "ast.Div true-division forbidden"
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            return False, "float constant forbidden"
        if isinstance(node, ast.Attribute) and node.attr == "bit_count":
            return False, "int.bit_count forbidden (Py3.10+)"
        if isinstance(node, ast.Call):
            if isinstance(node.func, ast.Name) and node.func.id == "float":
                return False, "float() call forbidden"
            if isinstance(node.func, ast.Name) and node.func.id == "zip":
                for kw in node.keywords:
                    if kw.arg == "strict":
                        return False, "zip(strict=...) forbidden (Py3.10+)"
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow):
            rhs = node.right
            if isinstance(rhs, ast.UnaryOp) and isinstance(rhs.op, ast.USub):
                if isinstance(rhs.operand, ast.Constant):
                    return False, "negative literal power forbidden"
    return True, f"max_line_bytes={max_len}"


def run_negative_controls(h, g, e1, e2, h_p0, g_p0):
    controls = []

    ok, _ = check_pos02_sec1_identities(h, g, q_offset=1, drop_gth=True)
    controls.append(("NEG01_drop_gThetaH_operator_order", not ok))

    ok, _ = check_pos02_sec1_identities(h, g, q_offset=0, drop_gth=False)
    controls.append(("NEG02_nonlinear_window_touch_q_2n", not ok))

    ok, _ = check_pos03_sec2_spectral_and_subleading(
        h, g, e1, e2, wrong_sign=True
    )
    controls.append(("NEG03_wrong_orientation_sign_s", not ok))

    ok, _ = check_pos03_sec2_spectral_and_subleading(
        h, g, e1, e2, use_sigma_for_ortho=True
    )
    controls.append(("NEG04_wrong_measure_sigma_vs_eta", not ok))

    ok, _ = check_pos03_sec2_spectral_and_subleading(
        h, g, e1, e2, drop_j_shift=True
    )
    controls.append(("NEG05_drop_subleading_j_shift", not ok))

    ok, _ = verify_cone_and_tail_for_w(
        8, 3072, Fraction(5091, 1000), Fraction(5115, 1000),
        None, 85, h, g, primitive_before_diff=True
    )
    controls.append(("NEG06_primitive_before_difference", not ok))

    ok, _ = verify_cone_and_tail_for_w(
        8, 3072, Fraction(4500, 1000), Fraction(5115, 1000),
        None, 85, h, g
    )
    controls.append(("NEG07_cone_left_endpoint_A_below_root", not ok))

    ok, _ = verify_cone_and_tail_for_w(
        8, 3072, Fraction(5091, 1000), Fraction(5115, 1000),
        None, 85, h, g, single_box_only=True
    )
    controls.append(("NEG08_single_box_bernstein_overflow", not ok))

    ok, _ = verify_cone_and_tail_for_w(
        8, 2500, Fraction(5091, 1000), Fraction(5115, 1000),
        None, 85, h, g
    )
    controls.append(("NEG09_premature_tail_Q2500_power_fail", not ok))

    ok, _ = check_pos05_moment_envelope(corrupt_recurrence=True)
    controls.append(("NEG10_corrupted_moment_recurrence", not ok))

    ok, _ = check_pos05_moment_envelope(b_cut=Fraction(5116, 1000))
    controls.append(("NEG11_inflated_B_breaks_theta_1_180", not ok))

    ok, _, _ = verify_prefix_dual_routes_mod_p(
        8, 19, 60, 1000003, h, g, h_p0, g_p0, inject_zero_at=35
    )
    controls.append(("NEG12_zeroed_prefix_residue_rejected", not ok))

    ok, _, _ = verify_prefix_dual_routes_mod_p(
        8, 19, 60, 1000003, h, g, h_p0, g_p0, tamper_route2=True
    )
    controls.append(("NEG13_route2_augmented_entry_tamper", not ok))

    hm_bad, _, _ = build_moments_mod_p(4822, 1000001)
    hm_small, _, _ = build_moments_mod_p(4822, 4001)
    controls.append((
        "NEG14_composite_and_bad_denom_primes",
        (hm_bad is None) and (hm_small is None),
    ))

    ok_drop, _, _ = compute_explicit_qw_list(
        h, g, drop_leading_layer=True
    )
    controls.append(("NEG15_drop_leading_q_layer_rejected", not ok_drop))

    h_tampered = list(h_p0)
    h_tampered[23] = (h_tampered[23] + 1) % 1000003
    ok_hm, _, _ = verify_prefix_dual_routes_mod_p(
        8, 19, 60, 1000003, h, g, h_tampered, g_p0
    )
    controls.append(("NEG16_tamper_prime_moment_table", not ok_hm))

    mutated_src = b"def bad():\n    x = 1.5\n    assert x > 0\n"
    ok_hyg, _ = scan_source_hygiene(mutated_src)
    controls.append(("NEG17_hygiene_float_assert_canary", not ok_hyg))

    return controls


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")

    self_bytes = Path(__file__).read_bytes()
    ok_hyg, msg_hyg = scan_source_hygiene(self_bytes)
    if not ok_hyg:
        sys.stderr.write(f"HYGIENE_FAIL: {msg_hyg}\n")
        return 1

    ok01, msg01 = check_pos01_a226_and_analytic_constants()
    if not ok01:
        sys.stderr.write(f"POS01_FAIL: {msg01}\n")
        return 1

    h, g, e1, e2 = build_moments(95)

    ok02, msg02 = check_pos02_sec1_identities(h, g)
    if not ok02:
        sys.stderr.write(f"POS02_FAIL: {msg02}\n")
        return 1

    ok03, msg03 = check_pos03_sec2_spectral_and_subleading(h, g, e1, e2)
    if not ok03:
        sys.stderr.write(f"POS03_FAIL: {msg03}\n")
        return 1

    ok04, msg04, qw_bits = compute_explicit_qw_list(h, g)
    if not ok04:
        sys.stderr.write(f"POS04_FAIL: {msg04}\n")
        return 1

    ok05, msg05 = check_pos05_moment_envelope()
    if not ok05:
        sys.stderr.write(f"POS05_FAIL: {msg05}\n")
        return 1

    exp_w8 = [85] * 11
    exp_w10 = [172, 172, 172, 173, 173, 173, 173, 173, 173, 173, 174, 174, 174]
    ok06a, msg06a = verify_cone_and_tail_for_w(
        8, 3072, Fraction(5091, 1000), Fraction(5115, 1000),
        exp_w8, 85, h, g
    )
    ok06b, msg06b = verify_cone_and_tail_for_w(
        10, 4800, Fraction(5101, 1000), Fraction(5115, 1000),
        exp_w10, 174, h, g
    )
    if not (ok06a and ok06b):
        sys.stderr.write(f"POS06_FAIL: {msg06a} | {msg06b}\n")
        return 1

    p0 = 1000003
    p1 = 1000033
    h_p0, g_p0, mp0 = build_moments_mod_p(4822, p0)
    h_p1, g_p1, mp1 = build_moments_mod_p(4822, p1)
    if h_p0 is None or h_p1 is None:
        sys.stderr.write(f"MOD_INIT_FAIL: {mp0} | {mp1}\n")
        return 1

    ok_w8_p0, m1, min_w8_p0 = verify_prefix_dual_routes_mod_p(
        8, 19, 3071, p0, h, g, h_p0, g_p0
    )
    ok_w10_p0, m2, min_w10_p0 = verify_prefix_dual_routes_mod_p(
        10, 23, 4799, p0, h, g, h_p0, g_p0
    )
    ok_w8_p1, m3, min_w8_p1 = verify_prefix_dual_routes_mod_p(
        8, 19, 3071, p1, h, g, h_p1, g_p1
    )
    ok_w10_p1, m4, min_w10_p1 = verify_prefix_dual_routes_mod_p(
        10, 23, 4799, p1, h, g, h_p1, g_p1
    )
    if not (ok_w8_p0 and ok_w10_p0 and ok_w8_p1 and ok_w10_p1):
        sys.stderr.write(f"POS07_FAIL: {m1}|{m2}|{m3}|{m4}\n")
        return 1
    if not (min_w8_p0 == 244 and min_w10_p0 == 10):
        sys.stderr.write("POS07_MIN_RESIDUE_MISMATCH\n")
        return 1

    neg_results = run_negative_controls(h, g, e1, e2, h_p0, g_p0)
    failed_negs = [name for name, caught in neg_results if not caught]
    if failed_negs:
        sys.stderr.write(f"NEG_CONTROL_ESCAPED: {failed_negs}\n")
        return 1

    cone_digest = hashlib.sha256(
        (f"{exp_w8}|{exp_w10}|{qw_bits}").encode("utf-8")
    ).hexdigest()

    sys.stdout.write("R26_N177_COLD_REDTEAM_VERIFIER=PASS\n")
    sys.stdout.write(f"HYGIENE_PY39_ZERO_FLOAT_AST=PASS ({msg_hyg})\n")
    sys.stdout.write("POS01_A226_SEC2_AND_SEC3_SEC4_CONSTANTS=PASS\n")
    sys.stdout.write("POS02_SEC1_AFFINE_CONV_AND_NONLINEAR_MOD2Q=PASS\n")
    sys.stdout.write("POS03_SEC2_ETA_ORTHO_STURM_AND_SUBLEADING_QN=PASS\n")
    sys.stdout.write(f"POS04_QW_BITLENGTHS_W1_10={qw_bits}\n")
    sys.stdout.write("POS05_D2_180_MOMENT_RATIO_DIGITS=5116695 (theta>1/180)\n")
    sys.stdout.write(
        "POS06_W8_W10_CONE_BERNSTEIN_TAIL=PASS (caps=85,174; e=2057,3787)\n"
    )
    sys.stdout.write(
        f"POS07_PREFIX_P0_{p0}=PASS (W8:3053,min={min_w8_p0}; "
        f"W10:4777,min={min_w10_p0}; zeros=0)\n"
    )
    sys.stdout.write(
        f"POS07_PREFIX_P1_{p1}=PASS (W8:3053,min={min_w8_p1}; "
        f"W10:4777,min={min_w10_p1}; zeros=0)\n"
    )
    sys.stdout.write(
        f"NEGATIVE_CONTROLS={len(neg_results)}/{len(neg_results)}_CAUGHT\n"
    )
    for name, _ in neg_results:
        sys.stdout.write(f"  CAUGHT {name}\n")
    sys.stdout.write(f"SUMMARY_DIGEST={cone_digest}\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
