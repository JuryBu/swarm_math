#!/usr/bin/env python3
"""Clean-room zero-shared independent_audit verifier for jc2_quadrinomials_zero_gap (mission jc2_quadrinomials_audit).

Pure Python 3.9 standard library, zero floating-point operations, zero assert,
zero true-division operator, pure UTF-8 LF, dual-stream reconfigured.
Independently reconstructs and stress-tests all four Boundary-Stresss plus 24 real
adversarial negative controls against core verification routines.
"""

from fractions import Fraction
import hashlib
import math
import sys


EXPECTED_P_CONE_SHA256 = (
    "81af9f1b3944df09bbb084dc00e7a5a55ba6247d2ef4ca1dacff7569b8254119"
)

EXPECTED_ROW_LCMS = [
    25025,
    875875,
    14889875,
    282907625,
    9901766875,
    2505147019375,
    62628675484375,
    814172781296875,
]

EXPECTED_BERNSTEIN_CEILS = [62, 62, 62, 63, 63, 63, 63, 63, 63]

MANUSCRIPT_PREFIX_TABLE = [
    (4, 100003, 48634, 47599, 68266, 31134, 23078),
    (5, 100103, 20641, 89496, 21183, 29107, 49864),
    (6, 100003, 44361, 78687, 16, 45993, 8664),
    (7, 100003, 31941, 45582, 41175, 45514, 11322),
    (8, 100019, 39569, 39315, 23448, 10116, 8710),
    (9, 100043, 12941, 77636, 96292, 37341, 72641),
]

INDEP_PRIME_SET_A = [
    (4, 250013),
    (5, 250007),
    (6, 250027),
    (7, 250007),
    (8, 250007),
    (9, 250031),
]

INDEP_PRIME_SET_B = [
    (4, 500029),
    (5, 500009),
    (6, 500009),
    (7, 500041),
    (8, 500029),
    (9, 500041),
]


class AuditFailure(Exception):
    """Raised when any positive or negative independent_audit gate fails."""


def require(cond, tag, detail):
    if not cond:
        raise AuditFailure(tag + ": " + detail)


def fdiv(num, den):
    fa = num if isinstance(num, Fraction) else Fraction(num)
    fb = den if isinstance(den, Fraction) else Fraction(den)
    if fb.numerator == 0:
        raise ZeroDivisionError("exact rational division by zero")
    return Fraction(
        fa.numerator * fb.denominator,
        fa.denominator * fb.numerator,
    )


def ceil_div(num, den):
    if den <= 0:
        raise ValueError("denominator must be positive")
    return -((-num) // den)


def ceil_frac(val):
    return ceil_div(val.numerator, val.denominator)


def lcm_two(a, b):
    if a == 0 or b == 0:
        return 0
    return abs(a * b) // math.gcd(a, b)


def gcd_list(vals):
    g = 0
    for v in vals:
        g = math.gcd(g, abs(v))
    return g


def compute_exact_moments_and_g(max_n):
    h = [Fraction(0)] * (max_n + 1)
    h[1] = Fraction(3)
    for n in range(2, max_n + 1):
        acc = Fraction(0)
        for i in range(1, n):
            acc += h[i] * h[n - i]
        h[n] = Fraction(n - 1, 2 * n - 1) * acc
    g = [Fraction(0)] * (max_n + 1)
    g[0] = Fraction(1)
    for i in range(1, max_n + 1):
        acc = Fraction(0)
        for v in range(1, i + 1):
            acc += h[v] * g[i - v]
        g[i] = Fraction(2) * acc
    return h, g


def series_mul(a, b, limit):
    out = [Fraction(0)] * limit
    la = min(len(a), limit)
    lb = min(len(b), limit)
    for i in range(la):
        ai = a[i]
        if ai == 0:
            continue
        max_j = min(lb, limit - i)
        for j in range(max_j):
            out[i + j] += ai * b[j]
    return out


def series_theta(a, limit):
    out = [Fraction(0)] * limit
    for i in range(min(len(a), limit)):
        out[i] = Fraction(i) * a[i]
    return out


def raw_riccati_eval(p_ser, t_ser, limit):
    p2 = series_mul(p_ser, p_ser, limit)
    tp2_prime = series_theta(p2, limit)
    tp = series_mul(t_ser, p_ser, limit)
    t2 = series_mul(t_ser, t_ser, limit)
    out = [Fraction(0)] * limit
    for k in range(limit):
        pk = p_ser[k] if k < len(p_ser) else Fraction(0)
        tk = t_ser[k] if k < len(t_ser) else Fraction(0)
        val = p2[k] - tp2_prime[k] + pk
        if k == 1:
            val -= Fraction(3)
        val -= Fraction(6) * tp[k]
        val += Fraction(3) * t2[k]
        val -= Fraction(3) * tk
        out[k] = val
    return out


def solve_raw_riccati_u(h, t_ser, q_val, max_deg):
    limit = max_deg + 1
    p_ser = [Fraction(0)] * limit
    p_ser[0] = Fraction(-1)
    for n in range(1, min(q_val, limit)):
        p_ser[n] = h[n]
    for n in range(q_val, limit):
        tp_part = Fraction(0)
        for i in range(n + 1):
            ti = t_ser[i] if i < len(t_ser) else Fraction(0)
            if ti != 0 and n - i > 0:
                tp_part += ti * p_ser[n - i]
        t2_n = Fraction(0)
        for i in range(n + 1):
            ti = t_ser[i] if i < len(t_ser) else Fraction(0)
            tn_i = t_ser[n - i] if n - i < len(t_ser) else Fraction(0)
            t2_n += ti * tn_i
        p2_mid = Fraction(0)
        for i in range(1, n):
            p2_mid += p_ser[i] * p_ser[n - i]
        tn = t_ser[n] if n < len(t_ser) else Fraction(0)
        # [t^n](P^2 - t(P^2)' + P) = (2n - 1)P_n + (1 - n)*p2_mid (P_0 = -1);
        # -6*T*P - 3*T contributes +3*T_n on LHS, i.e. -3*T_n on RHS.
        rhs = (
            Fraction(n - 1) * p2_mid
            + (Fraction(3) if n == 1 else Fraction(0))
            + Fraction(6) * tp_part
            - Fraction(3) * tn
            - Fraction(3) * t2_n
        )
        p_ser[n] = fdiv(rhs, Fraction(2 * n - 1))
    chk = raw_riccati_eval(p_ser, t_ser, limit)
    for n in range(limit):
        if chk[n] != 0:
            raise AuditFailure("raw_riccati_solver", f"nonzero residual at {n}")
    u_ser = [Fraction(0)] * limit
    for n in range(1, limit):
        u_ser[n] = p_ser[n] - h[n]
    return u_ser


def linearized_eq3_eval(h, u_ser, t_ser, limit):
    h_ser = [Fraction(0)] * limit
    for i in range(1, min(len(h), limit)):
        h_ser[i] = h[i]
    tu = series_theta(u_ser, limit)
    hu = series_mul(h_ser, u_ser, limit)
    thu = series_theta(hu, limit)
    ht = series_mul(h_ser, t_ser, limit)
    out = [Fraction(0)] * limit
    for k in range(limit):
        val = Fraction(2) * tu[k] - u_ser[k]
        val += Fraction(2) * (hu[k] - thu[k])
        tk = t_ser[k] if k < len(t_ser) else Fraction(0)
        val += Fraction(3) * tk - Fraction(6) * ht[k]
        out[k] = val
    return out


def build_affine_A_rows(h, g, commuted_bug=False):
    """Returns exact cleared integer affine entries (alpha, beta) for k=7..14.

    A_{k,j}(q) = alpha * q + beta after clearing row k by q-independent LCM.
    If commuted_bug=True, applies Theta AFTER multiplying by g (wrong order).
    """
    raw_rows = []
    row_lcms = []
    for k in range(7, 15):
        row = []
        lcm_den = 1
        for j in range(15):
            if j > k:
                row.append((Fraction(0), Fraction(0)))
                continue
            alpha = Fraction(0)
            beta = Fraction(0)
            if not commuted_bug:
                # Correct Eq (4): B_{ij}(q) first, then multiply by g_{k-i}
                for i in range(j, k + 1):
                    g_ki = g[k - i]
                    if i == j:
                        alpha += g_ki * Fraction(2)
                        beta += g_ki * Fraction(2 * i - 1)
                    else:
                        hij = h[i - j]
                        alpha -= g_ki * Fraction(2) * hij
                        beta -= g_ki * Fraction(2 * (i - 1)) * hij
            else:
                # Buggy commuted order: Theta applied at outer index q+k
                for i in range(j, k + 1):
                    g_ki = g[k - i]
                    if i == j:
                        alpha += g_ki * Fraction(2)
                        beta += g_ki * Fraction(2 * k - 1)
                    else:
                        hij = h[i - j]
                        alpha -= g_ki * Fraction(2) * hij
                        beta -= g_ki * Fraction(2 * (k - 1)) * hij
            row.append((alpha, beta))
            lcm_den = lcm_two(lcm_den, alpha.denominator)
            lcm_den = lcm_two(lcm_den, beta.denominator)
        row_lcms.append(lcm_den)
        int_row = []
        for alpha, beta in row:
            ia = (alpha.numerator * lcm_den) // alpha.denominator
            ib = (beta.numerator * lcm_den) // beta.denominator
            int_row.append((ia, ib))
        raw_rows.append(int_row)
    return raw_rows, row_lcms


def eval_A_at_q(int_rows, q_val):
    mat = []
    for row in int_rows:
        mat.append([ia * q_val + ib for ia, ib in row])
    return mat


def bareiss_det_int(mat):
    n = len(mat)
    if n == 0:
        return 1
    m = [list(row) for row in mat]
    sign = 1
    prev_piv = 1
    for k in range(n - 1):
        if m[k][k] == 0:
            swap_r = -1
            for r in range(k + 1, n):
                if m[r][k] != 0:
                    swap_r = r
                    break
            if swap_r == -1:
                return 0
            m[k], m[swap_r] = m[swap_r], m[k]
            sign = -sign
        piv = m[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                num = m[i][j] * piv - m[i][k] * m[k][j]
                m[i][j] = num // prev_piv
            m[i][k] = 0
        prev_piv = piv
    return sign * m[n - 1][n - 1]


def compute_lambda_and_pq(mat_A, drop_alt_sign=False):
    c_cols = [row[:7] for row in mat_A]
    lam = []
    for i in range(8):
        minor = [c_cols[r] for r in range(8) if r != i]
        d = bareiss_det_int(minor)
        if not drop_alt_sign and (i % 2 == 1):
            d = -d
        lam.append(d)
    pq = []
    for v in range(8):
        acc = 0
        for i in range(8):
            acc += lam[i] * mat_A[i][7 + v]
        pq.append(acc)
    return lam, pq


def poly_trim_q(p):
    out = list(p)
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def poly_gcd_rational(p, q):
    a = [Fraction(x) for x in poly_trim_q(p)]
    b = [Fraction(x) for x in poly_trim_q(q)]
    while len(b) > 1 or b[0] != 0:
        a = poly_trim_q(a)
        b = poly_trim_q(b)
        if len(b) == 1 and b[0] == 0:
            break
        while len(a) >= len(b) and not (len(a) == 1 and a[0] == 0):
            shift = len(a) - len(b)
            lead = fdiv(a[-1], b[-1])
            for idx in range(len(b)):
                a[shift + idx] -= lead * b[idx]
            a = poly_trim_q(a)
        a, b = b, a
    a = poly_trim_q(a)
    if a[-1] != 0:
        inv = a[-1]
        a = [fdiv(c, inv) for c in a]
    return a


def newton_interp_poly_from_nodes0(vals):
    """Exact polynomial in Z[q] (or Q[q]) given values at q = 0, 1, ..., d."""
    n = len(vals)
    diffs = [Fraction(x) for x in vals]
    newton_c = [diffs[0]]
    for step in range(1, n):
        nxt = []
        for i in range(len(diffs) - 1):
            nxt.append(diffs[i + 1] - diffs[i])
        diffs = nxt
        newton_c.append(diffs[0])
    # Expand sum_{k=0}^{n-1} newton_c[k] * q*(q-1)*...*(q-k+1) / k!
    res = [Fraction(0)] * n
    basis = [Fraction(1)]
    fact = 1
    for k in range(n):
        if k > 0:
            fact *= k
            # multiply basis by (q - (k - 1))
            nb = [Fraction(0)] * (len(basis) + 1)
            for idx, c in enumerate(basis):
                nb[idx] -= Fraction(k - 1) * c
                nb[idx + 1] += c
            basis = nb
        scale = fdiv(newton_c[k], Fraction(fact))
        for idx, c in enumerate(basis):
            res[idx] += scale * c
    int_res = []
    for c in res:
        require(c.denominator == 1, "interp_Z", "non-integer polynomial coeff")
        int_res.append(c.numerator)
    return poly_trim_q(int_res)


def build_newton_cone_at_Q(int_rows, q_base=2048, pre_primitivize_bug=False):
    table = []
    for offset in range(9):
        mat = eval_A_at_q(int_rows, q_base + offset)
        _, pq = compute_lambda_and_pq(mat)
        if pre_primitivize_bug:
            g0 = gcd_list(pq)
            pq = [c // g0 for c in pq]
        table.append(pq)
    v_diffs = [list(table[0])]
    cur = table
    for _ in range(1, 9):
        nxt = []
        for i in range(len(cur) - 1):
            nxt.append([cur[i + 1][v] - cur[i][v] for v in range(8)])
        cur = nxt
        v_diffs.append(list(cur[0]))
    d_vals = []
    p_prim = []
    for v_poly in v_diffs:
        di = gcd_list(v_poly)
        require(di > 0, "newton_cone", "zero forward-difference row")
        d_vals.append(di)
        p_prim.append([c // di for c in v_poly])
    lines = []
    for row in p_prim:
        lines.append(" ".join(str(c) for c in row) + "\n")
    digest = hashlib.sha256("".join(lines).encode("utf-8")).hexdigest()
    return d_vals, p_prim, digest


def eval_newton_cone_pq(d_vals, p_prim, q_val, q_base=2048):
    require(q_val >= q_base, "newton_cone_domain", "q < Q violates cone")
    out = [0] * 8
    dq = q_val - q_base
    for i in range(9):
        w = math.comb(dq, i) * d_vals[i]
        for v in range(8):
            out[v] += w * p_prim[i][v]
    return out


def poly_shift_rational(coeffs, x0):
    """Returns exact coefficients e_j of P(x0 + y) = sum_{j=0}^7 e_j y^j."""
    deg = len(coeffs) - 1
    e = [Fraction(0)] * (deg + 1)
    x0_pows = [Fraction(1)] * (deg + 1)
    for k in range(1, deg + 1):
        x0_pows[k] = x0_pows[k - 1] * x0
    for m_idx in range(deg + 1):
        cm = Fraction(coeffs[m_idx])
        for j in range(m_idx + 1):
            term = cm * Fraction(math.comb(m_idx, j)) * x0_pows[m_idx - j]
            e[j] += term
    return e


def check_bernstein_cone(p_prim, a0_val, b0_val, cap_c, num_boxes=2):
    ceils = []
    pos_counts = []
    for i in range(9):
        pi = p_prim[i]
        shifted_a0 = poly_shift_rational(pi, a0_val)
        pos_cnt = sum(1 for c in shifted_a0 if c > 0)
        require(pos_cnt == 8, "shifted_pos", f"P_{i}(A0+y) has {pos_cnt}<8 pos")
        pos_counts.append(pos_cnt)
        hi = Fraction(0)
        b_pow = Fraction(1)
        for c in pi:
            hi += Fraction(c) * b_pow
            b_pow *= b0_val
        require(hi > 0, "high_anchor", f"H_{i} <= 0")
        box_len = fdiv(a0_val, Fraction(num_boxes))
        li = Fraction(0)
        for b_idx in range(num_boxes):
            u_left = box_len * Fraction(b_idx)
            e_loc = poly_shift_rational(pi, u_left)
            l_pows = [Fraction(1)] * 8
            for j in range(1, 8):
                l_pows[j] = l_pows[j - 1] * box_len
            for s in range(8):
                beta_s = Fraction(0)
                for j in range(s + 1):
                    w = Fraction(math.comb(s, j), math.comb(7, j))
                    beta_s += w * e_loc[j] * l_pows[j]
                if abs(beta_s) > li:
                    li = abs(beta_s)
        ratio = fdiv(li, hi)
        ci = ceil_frac(ratio)
        require(ci <= cap_c, "bernstein_cap", f"ceil(L_{i}/H_{i})={ci}>{cap_c}")
        require(ratio < Fraction(cap_c), "bernstein_strict", f"L_{i}/H_{i}>=C")
        ceils.append(ci)
    return pos_counts, ceils


def compute_moment_intervals(max_n, scale_bits=180):
    d_scale = 1 << scale_bits
    ell = [0] * (max_n + 1)
    upp = [0] * (max_n + 1)
    ell[1] = (3 * d_scale) // 5
    upp[1] = ceil_div(3 * d_scale, 5)
    for n in range(2, max_n + 1):
        half = (n + 1) // 2
        s_lo = 2 * sum(ell[j] * ell[n - j] for j in range(1, half))
        s_hi = 2 * sum(upp[j] * upp[n - j] for j in range(1, half))
        if n % 2 == 0:
            mid = n // 2
            s_lo += ell[mid] * ell[mid]
            s_hi += upp[mid] * upp[mid]
        den = (2 * n - 1) * d_scale
        ell[n] = ((n - 1) * s_lo) // den
        upp[n] = ceil_div((n - 1) * s_hi, den)
    return d_scale, ell, upp


def check_tail_mass_and_power_gap(ell, upp, a0_val, b0_val, cap_c, e_exp):
    require(
        5000 * ell[513] > 5109 * upp[512],
        "moment_ratio_513_512",
        "5000*ell_513 <= 5109*upp_512",
    )
    mean_lb = Fraction(5109, 1000)
    s_ub = Fraction(27, 5)
    require(s_ub > b0_val, "support_order", "27/5 <= B0")
    theta_lb = fdiv(mean_lb - b0_val, s_ub - b0_val)
    require(theta_lb > 0, "theta_pos", "theta lower bound <= 0")
    # Compare theta_lb * B0^e > cap_c * A0^e in pure integers
    # With A0 = a_n/a_d, B0 = b_n/b_d, theta_lb = t_n/t_d:
    # t_n * (b_n * a_d)^e > cap_c * t_d * (a_n * b_d)^e
    lhs_base = b0_val.numerator * a0_val.denominator
    rhs_base = a0_val.numerator * b0_val.denominator
    lhs = theta_lb.numerator * (lhs_base ** e_exp)
    rhs = cap_c * theta_lb.denominator * (rhs_base ** e_exp)
    require(lhs > rhs, "tail_power_gap", f"failed at exponent e={e_exp}")
    return theta_lb


def enclose_scaled_Jq(pq_coeffs, q_val, ell, upp, swap_neg_branch_bug=False):
    lb = 0
    ub = 0
    p5 = 1
    for j in range(8):
        wj = pq_coeffs[j] * p5
        idx = q_val + 7 + j
        if wj >= 0:
            lb += wj * ell[idx]
            ub += wj * upp[idx]
        else:
            if not swap_neg_branch_bug:
                lb += wj * upp[idx]
                ub += wj * ell[idx]
            else:
                lb += wj * ell[idx]
                ub += wj * upp[idx]
        p5 *= 5
    require(lb <= ub, "interval_order", "lb > ub")
    require(ub < 0 or lb > 0, "interval_nonzero", f"straddles zero at q={q_val}")
    return lb, ub


def is_prime_trial(n):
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


def mod_inv(a, p):
    a_mod = a % p
    if a_mod == 0:
        raise AuditFailure("mod_inv", f"zero inverse mod {p}")
    return pow(a_mod, p - 2, p)


def find_sqrt_mod_p(target, p):
    t = target % p
    if t == 0:
        return 0
    if pow(t, (p - 1) // 2, p) != 1:
        raise AuditFailure("non_splitting_prime", f"{t} non-square mod {p}")
    if p % 4 == 3:
        r = pow(t, (p + 1) // 4, p)
        return min(r, p - r)
    # Tonelli-Shanks in pure integer modular arithmetic
    q = p - 1
    s = 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m_ts = s
    c = pow(z, q, p)
    t_ts = pow(t, q, p)
    r = pow(t, (q + 1) // 2, p)
    while t_ts != 1:
        i = 1
        tmp = (t_ts * t_ts) % p
        while tmp != 1:
            tmp = (tmp * tmp) % p
            i += 1
        b = pow(c, 1 << (m_ts - i - 1), p)
        m_ts = i
        c = (b * b) % p
        t_ts = (t_ts * c) % p
        r = (r * b) % p
    return min(r, p - r)


def biv_add(p1, p2, p):
    out = dict(p1)
    for k, v in p2.items():
        nv = (out.get(k, 0) + v) % p
        if nv == 0:
            out.pop(k, None)
        else:
            out[k] = nv
    return out


def biv_sub(p1, p2, p):
    out = dict(p1)
    for k, v in p2.items():
        nv = (out.get(k, 0) - v) % p
        if nv == 0:
            out.pop(k, None)
        else:
            out[k] = nv
    return out


def biv_scale(poly, c, p):
    c_mod = c % p
    if c_mod == 0 or not poly:
        return {}
    return {k: (v * c_mod) % p for k, v in poly.items()}


def biv_mul(p1, p2, p):
    if not p1 or not p2:
        return {}
    out = {}
    for (a1, b1), v1 in p1.items():
        for (a2, b2), v2 in p2.items():
            key = (a1 + a2, b1 + b2)
            nv = (out.get(key, 0) + v1 * v2) % p
            if nv == 0:
                out.pop(key, None)
            else:
                out[key] = nv
    return out


def build_sec5_biv_system_mod_p(m_val, p, w_mod):
    """Directly builds f_1, f_2, f_3 in F_p[a, b] via §5 recurrence."""
    d = 2 * m_val + 1
    w = w_mod % p
    w2 = (w * w) % p
    require((4 * (m_val + 1) * w2 - 3) % p == 0, "w_sq", "4(m+1)w^2 != 3")
    require((1 + w) % p != 0, "alpha_den", "1+w == 0 mod p")
    alpha = (w * mod_inv(1 + w, p)) % p
    # Verify top quadratic: (1-2d)alpha^2 - 6*alpha + 3 == 0 mod p
    top_q = ((1 - 2 * d) * alpha * alpha - 6 * alpha + 3) % p
    require(top_q == 0, "alpha_quad", "top quadratic failed")

    # S(X) = (1 + X + a X^2 + b X^3)^2 = sum_{j=0}^6 S_j X^j
    f_coeffs = [
        {(0, 0): 1},
        {(0, 0): 1},
        {(1, 0): 1},
        {(0, 1): 1},
    ]
    max_j = 11 if m_val >= 7 else d - 1
    s_arr = [{} for _ in range(max_j + 1)]
    for i in range(4):
        for j in range(4):
            if i + j <= max_j:
                s_arr[i + j] = biv_add(
                    s_arr[i + j], biv_mul(f_coeffs[i], f_coeffs[j], p), p
                )
    s2_arr = [{} for _ in range(max_j + 1)]
    for i in range(min(7, max_j + 1)):
        for j in range(min(7, max_j + 1)):
            if i + j <= max_j:
                s2_arr[i + j] = biv_add(
                    s2_arr[i + j], biv_mul(s_arr[i], s_arr[j], p), p
                )

    d_arr = [{} for _ in range(max_j + 1)]
    for j in range(1, max_j + 1):
        piv = (6 + 6 * w - 2 * j * w2) % p
        require(piv != 0, "top_pivot", f"zero pivot at m={m_val}, j={j}")
        inv_piv = mod_inv(piv, p)
        rhs = biv_scale(s2_arr[j], j * w2, p)
        d2_j = {}
        for i in range(1, j):
            d2_j = biv_add(d2_j, biv_mul(d_arr[i], d_arr[j - i], p), p)
        rhs = biv_add(rhs, biv_scale(d2_j, -3 + (3 + j) * w2, p), p)
        sd_tail = {}
        for i in range(1, min(6, j) + 1):
            if j - i >= 1:
                sd_tail = biv_add(
                    sd_tail, biv_mul(s_arr[i], d_arr[j - i], p), p
                )
        rhs = biv_sub(rhs, biv_scale(sd_tail, piv, p), p)
        d_arr[j] = biv_scale(rhs, inv_piv, p)

    # Also check a=0, c1=0 subcase F = 1 + b X^3 => S_7 = D_7 = 0
    s_c0_a0 = [{} for _ in range(8)]
    s_c0_a0[0] = {(0, 0): 1}
    s_c0_a0[3] = {(0, 1): 2 % p}
    s_c0_a0[6] = {(0, 2): 1}
    s2_c0_a0 = [{} for _ in range(8)]
    for i in (0, 3, 6):
        for j in (0, 3, 6):
            if i + j <= 7:
                s2_c0_a0[i + j] = biv_add(
                    s2_c0_a0[i + j], biv_mul(s_c0_a0[i], s_c0_a0[j], p), p
                )
    d_c0_a0 = [{} for _ in range(8)]
    for j in range(1, 8):
        piv = (6 + 6 * w - 2 * j * w2) % p
        inv_piv = mod_inv(piv, p)
        rhs = biv_scale(s2_c0_a0[j], j * w2, p)
        d2_j = {}
        for i in range(1, j):
            d2_j = biv_add(d2_j, biv_mul(d_c0_a0[i], d_c0_a0[j - i], p), p)
        rhs = biv_add(rhs, biv_scale(d2_j, -3 + (3 + j) * w2, p), p)
        sd_tail = {}
        for i in (3, 6):
            if j - i >= 1:
                sd_tail = biv_add(
                    sd_tail, biv_mul(s_c0_a0[i], d_c0_a0[j - i], p), p
                )
        rhs = biv_sub(rhs, biv_scale(sd_tail, piv, p), p)
        d_c0_a0[j] = biv_scale(rhs, inv_piv, p)
    require(not d_c0_a0[7], "a0_D7_zero", "D_7 != 0 for F=1+bX^3")

    # Moments mod p up to 2m
    h_mod = [0] * (2 * m_val + 2)
    h_mod[1] = 3 % p
    for n in range(2, 2 * m_val + 2):
        acc = 0
        for i in range(1, n):
            acc = (acc + h_mod[i] * h_mod[n - i]) % p
        h_mod[n] = (acc * (n - 1) * mod_inv(2 * n - 1, p)) % p
    require(h_mod[d - 7] != 0, "a0_hd7_nonzero", "h_{d-7} == 0 mod p")

    if m_val >= 7:
        f_list = []
        for j in (7, 8, 9):
            c1 = (h_mod[2 * m_val - j] * h_mod[2 * m_val - j]) % p
            c2 = (h_mod[2 * m_val - j - 1] * h_mod[2 * m_val - j + 1]) % p
            t1 = biv_scale(biv_mul(d_arr[j], d_arr[j + 2], p), c1, p)
            t2 = biv_scale(biv_mul(d_arr[j + 1], d_arr[j + 1], p), c2, p)
            f_list.append(biv_sub(t1, t2, p))
        a_bounds = [16, 18, 20]
    else:
        s_k = [{} for _ in range(d + 1)]
        p_k = [{} for _ in range(d + 1)]
        for k in range(1, d + 1):
            idx = d - k
            sk_val = s_arr[idx] if idx <= 6 else {}
            dk_val = d_arr[idx] if idx > 0 else {}
            s_k[k] = sk_val
            p_k[k] = biv_scale(biv_add(sk_val, dk_val, p), alpha, p)

        def x_of_k(k_idx):
            pp = {}
            sp = {}
            ss = {}
            for i in range(1, k_idx):
                j = k_idx - i
                if i <= d and j <= d:
                    pp = biv_add(pp, biv_mul(p_k[i], p_k[j], p), p)
                    sp = biv_add(sp, biv_mul(s_k[i], p_k[j], p), p)
                    ss = biv_add(ss, biv_mul(s_k[i], s_k[j], p), p)
            if k_idx <= d:
                # Note s_0 = p_0 = 0 by "zero outside range" (1 <= k <= d)
                pass
            res = biv_scale(pp, 1 - k_idx, p)
            res = biv_sub(res, biv_scale(sp, 6, p), p)
            res = biv_add(res, biv_scale(ss, 3, p), p)
            return res

        def y_of_k(k_idx):
            return biv_add(
                biv_scale(p_k[k_idx], 2 * k_idx - 1, p),
                biv_scale(s_k[k_idx], 3, p),
                p,
            )

        xd = x_of_k(d)
        yd = y_of_k(d)
        require(bool(yd), "yd_nonzero", "Y_d vanished")
        f_list = []
        for i in (1, 2, 3):
            k_sub = d - i
            require(k_sub >= 2, "k_range", "d-i < 2")
            xk = x_of_k(k_sub)
            yk = y_of_k(k_sub)
            f_list.append(
                biv_sub(biv_mul(xd, yk, p), biv_mul(xk, yd, p), p)
            )
        a_bounds = [d + 1, d + 2, d + 3]

    return f_list, a_bounds


def build_zero_linear_system_mod_p(m_val, p, w_mod):
    """Builds univariate f_1(b), f_2(b) in F_p[b] for F = 1 + X^2 + b X^3."""
    d = 2 * m_val + 1
    w = w_mod % p
    w2 = (w * w) % p
    alpha = (w * mod_inv(1 + w, p)) % p

    def u_add(u1, u2):
        n = max(len(u1), len(u2))
        out = [0] * n
        for i in range(len(u1)):
            out[i] = (out[i] + u1[i]) % p
        for i in range(len(u2)):
            out[i] = (out[i] + u2[i]) % p
        while len(out) > 1 and out[-1] == 0:
            out.pop()
        return out

    def u_sub(u1, u2):
        n = max(len(u1), len(u2))
        out = [0] * n
        for i in range(len(u1)):
            out[i] = (out[i] + u1[i]) % p
        for i in range(len(u2)):
            out[i] = (out[i] - u2[i]) % p
        while len(out) > 1 and out[-1] == 0:
            out.pop()
        return out

    def u_scale(u1, c):
        cm = c % p
        if cm == 0:
            return [0]
        out = [(x * cm) % p for x in u1]
        while len(out) > 1 and out[-1] == 0:
            out.pop()
        return out

    def u_mul(u1, u2):
        if (len(u1) == 1 and u1[0] == 0) or (len(u2) == 1 and u2[0] == 0):
            return [0]
        out = [0] * (len(u1) + len(u2) - 1)
        for i, x in enumerate(u1):
            if x == 0:
                continue
            for j, y in enumerate(u2):
                out[i + j] = (out[i + j] + x * y) % p
        while len(out) > 1 and out[-1] == 0:
            out.pop()
        return out

    f_c = [[1], [0], [1], [0, 1]]
    max_j = 11 if m_val >= 7 else d - 1
    s_arr = [[0] for _ in range(max_j + 1)]
    for i in range(4):
        for j in range(4):
            if i + j <= max_j:
                s_arr[i + j] = u_add(s_arr[i + j], u_mul(f_c[i], f_c[j]))
    s2_arr = [[0] for _ in range(max_j + 1)]
    for i in range(min(7, max_j + 1)):
        for j in range(min(7, max_j + 1)):
            if i + j <= max_j:
                s2_arr[i + j] = u_add(
                    s2_arr[i + j], u_mul(s_arr[i], s_arr[j])
                )
    d_arr = [[0] for _ in range(max_j + 1)]
    for j in range(1, max_j + 1):
        piv = (6 + 6 * w - 2 * j * w2) % p
        inv_piv = mod_inv(piv, p)
        rhs = u_scale(s2_arr[j], j * w2)
        d2_j = [0]
        for i in range(1, j):
            d2_j = u_add(d2_j, u_mul(d_arr[i], d_arr[j - i]))
        rhs = u_add(rhs, u_scale(d2_j, -3 + (3 + j) * w2))
        sd_tail = [0]
        for i in range(1, min(6, j) + 1):
            if j - i >= 1:
                sd_tail = u_add(sd_tail, u_mul(s_arr[i], d_arr[j - i]))
        rhs = u_sub(rhs, u_scale(sd_tail, piv))
        d_arr[j] = u_scale(rhs, inv_piv)

    h_mod = [0] * (2 * m_val + 2)
    h_mod[1] = 3 % p
    for n in range(2, 2 * m_val + 2):
        acc = 0
        for i in range(1, n):
            acc = (acc + h_mod[i] * h_mod[n - i]) % p
        h_mod[n] = (acc * (n - 1) * mod_inv(2 * n - 1, p)) % p

    if m_val >= 7:
        f_list = []
        for j in (7, 8):
            c1 = (h_mod[2 * m_val - j] * h_mod[2 * m_val - j]) % p
            c2 = (h_mod[2 * m_val - j - 1] * h_mod[2 * m_val - j + 1]) % p
            t1 = u_scale(u_mul(d_arr[j], d_arr[j + 2]), c1)
            t2 = u_scale(u_mul(d_arr[j + 1], d_arr[j + 1]), c2)
            f_list.append(u_sub(t1, t2))
        a_bounds = [16, 18]
    else:
        s_k = [[0] for _ in range(d + 1)]
        p_k = [[0] for _ in range(d + 1)]
        for k in range(1, d + 1):
            idx = d - k
            sk_v = s_arr[idx] if idx <= 6 else [0]
            dk_v = d_arr[idx] if idx > 0 else [0]
            s_k[k] = sk_v
            p_k[k] = u_scale(u_add(sk_v, dk_v), alpha)

        def x_k(k_idx):
            pp = [0]
            sp = [0]
            ss = [0]
            for i in range(1, k_idx):
                j = k_idx - i
                if i <= d and j <= d:
                    pp = u_add(pp, u_mul(p_k[i], p_k[j]))
                    sp = u_add(sp, u_mul(s_k[i], p_k[j]))
                    ss = u_add(ss, u_mul(s_k[i], s_k[j]))
            res = u_scale(pp, 1 - k_idx)
            res = u_sub(res, u_scale(sp, 6))
            res = u_add(res, u_scale(ss, 3))
            return res

        def y_k(k_idx):
            return u_add(
                u_scale(p_k[k_idx], 2 * k_idx - 1), u_scale(s_k[k_idx], 3)
            )

        xd = x_k(d)
        yd = y_k(d)
        f_list = []
        for i in (1, 2):
            xk = x_k(d - i)
            yk = y_k(d - i)
            f_list.append(u_sub(u_mul(xd, yk), u_mul(xk, yd)))
        a_bounds = [d + 1, d + 2]
    return f_list, a_bounds


def det_mod_p(mat, p):
    n = len(mat)
    if n == 0:
        return 1
    m = [[x % p for x in row] for row in mat]
    det = 1
    for col in range(n):
        piv_row = -1
        for r in range(col, n):
            if m[r][col] != 0:
                piv_row = r
                break
        if piv_row == -1:
            return 0
        if piv_row != col:
            m[col], m[piv_row] = m[piv_row], m[col]
            det = (p - det) % p
        piv_val = m[col][col]
        det = (det * piv_val) % p
        inv_piv = mod_inv(piv_val, p)
        for r in range(col + 1, n):
            factor = (m[r][col] * inv_piv) % p
            if factor != 0:
                row_c = m[col]
                row_r = m[r]
                for c in range(col + 1, n):
                    row_r[c] = (row_r[c] - factor * row_c[c]) % p
                row_r[col] = 0
    return det


def fixed_sylvester_res_mod_p(poly_f, deg_f, poly_g, deg_g, p):
    """Fixed-size (deg_f + deg_g) Sylvester determinant over F_p.

    poly_f, poly_g are ascending lists [c_0, c_1, ...]; checks actual degree
    does not exceed prescribed deg_f, deg_g.
    """
    for idx in range(deg_f + 1, len(poly_f)):
        require(poly_f[idx] % p == 0, "sylv_deg_f", "deg(f) > prescribed bound")
    for idx in range(deg_g + 1, len(poly_g)):
        require(poly_g[idx] % p == 0, "sylv_deg_g", "deg(g) > prescribed bound")
    size = deg_f + deg_g
    if size == 0:
        return 1
    # Descending coefficients of length deg_f+1 and deg_g+1
    cf = [0] * (deg_f + 1)
    for k in range(min(len(poly_f), deg_f + 1)):
        cf[deg_f - k] = poly_f[k] % p
    cg = [0] * (deg_g + 1)
    for k in range(min(len(poly_g), deg_g + 1)):
        cg[deg_g - k] = poly_g[k] % p
    mat = [[0] * size for _ in range(size)]
    for r in range(deg_g):
        for idx, val in enumerate(cf):
            mat[r][r + idx] = val
    for r in range(deg_f):
        for idx, val in enumerate(cg):
            mat[deg_g + r][r + idx] = val
    return det_mod_p(mat, p)


def lagrange_interp_mod_p(xs, ys, p):
    """Interpolates polynomial [c_0, ..., c_{n-1}] in F_p[a] at xs[0..n-1]."""
    n = len(xs)
    # Build master polynomial M(a) = prod_{i=0}^{n-1} (a - xs[i])
    master = [1]
    for x_i in xs:
        nxt = [0] * (len(master) + 1)
        neg_x = (p - (x_i % p)) % p
        for k, v in enumerate(master):
            nxt[k] = (nxt[k] + v * neg_x) % p
            nxt[k + 1] = (nxt[k + 1] + v) % p
        master = nxt
    res = [0] * n
    for i in range(n):
        xi = xs[i] % p
        # Synthetic division of master by (a - xi)
        quot = [0] * n
        rem = master[n]
        for k in range(n - 1, -1, -1):
            quot[k] = rem
            rem = (master[k] + rem * xi) % p
        denom = 1
        for j in range(n):
            if j != i:
                denom = (denom * (xi - xs[j])) % p
        weight = (ys[i] * mod_inv(denom, p)) % p
        for k in range(n):
            res[k] = (res[k] + quot[k] * weight) % p
    return res


def eval_biv_at_a(biv_poly, a_val, max_b, p):
    a_mod = a_val % p
    max_a = 0
    for da, _ in biv_poly:
        if da > max_a:
            max_a = da
    a_pows = [1] * (max_a + 1)
    for k in range(1, max_a + 1):
        a_pows[k] = (a_pows[k - 1] * a_mod) % p
    out = [0] * (max_b + 1)
    for (da, db), coeff in biv_poly.items():
        require(db <= max_b, "b_deg_overflow", f"db={db} > {max_b}")
        out[db] = (out[db] + coeff * a_pows[da]) % p
    return out


def eval_univariate_mod_p(coeffs, x_val, p):
    acc = 0
    xp = 1
    xm = x_val % p
    for c in coeffs:
        acc = (acc + c * xp) % p
        xp = (xp * xm) % p
    return acc


def verify_short_prefix_row(
    m_val,
    p,
    w_pos=None,
    w_neg_override=None,
    u3_delta=0,
    u2_prime_delta=0,
):
    require(p > 4 * m_val + 3, "prime_floor", f"p={p} <= 4m+3")
    require(is_prime_trial(p), "prime_primality", f"p={p} composite")
    target = (3 * mod_inv(4 * (m_val + 1), p)) % p
    if w_pos is None:
        w_pos = find_sqrt_mod_p(target, p)
    w_neg = (p - w_pos) % p if w_neg_override is None else w_neg_override % p
    require(w_pos != w_neg, "distinct_branches", "w_pos == w_neg mod p")
    require((w_pos + w_neg) % p == 0, "opposite_branches", "w_neg != -w_pos")

    res_two = []
    res_zero_lin = []
    for w_branch in (w_pos, w_neg):
        f_list, a_bounds = build_sec5_biv_system_mod_p(m_val, p, w_branch)
        u_bounds = [ab // 3 for ab in a_bounds]
        u_bounds[2] += u3_delta
        require(u_bounds[2] >= 0, "u3_nonneg", "u3 < 0")
        for idx_f in range(3):
            for (da, db), _ in f_list[idx_f].items():
                require(
                    2 * da + 3 * db <= a_bounds[idx_f],
                    "wdeg_bound",
                    f"2*{da}+3*{db} > {a_bounds[idx_f]}",
                )
                require(
                    db <= u_bounds[idx_f],
                    "bdeg_bound",
                    f"db={db} > u={u_bounds[idx_f]}",
                )
        n_bounds = []
        for idx_i in (1, 2):
            ui = u_bounds[idx_i]
            ai = a_bounds[idx_i]
            u1 = u_bounds[0]
            a1 = a_bounds[0]
            ni = (ui * a1 + u1 * ai - 3 * ui * u1) // 2
            n_bounds.append(ni)

        r_polys = []
        for idx_pair, idx_i in enumerate((1, 2)):
            ni = n_bounds[idx_pair]
            xs = list(range(ni + 1))
            ys = []
            for a_pt in xs:
                f1_b = eval_biv_at_a(f_list[0], a_pt, u_bounds[0], p)
                fi_b = eval_biv_at_a(f_list[idx_i], a_pt, u_bounds[idx_i], p)
                ys.append(
                    fixed_sylvester_res_mod_p(
                        f1_b, u_bounds[0], fi_b, u_bounds[idx_i], p
                    )
                )
            ri_poly = lagrange_interp_mod_p(xs, ys, p)
            # Extra out-of-grid point check at a = ni + 1
            a_extra = ni + 1
            f1_e = eval_biv_at_a(f_list[0], a_extra, u_bounds[0], p)
            fi_e = eval_biv_at_a(f_list[idx_i], a_extra, u_bounds[idx_i], p)
            y_extra = fixed_sylvester_res_mod_p(
                f1_e, u_bounds[0], fi_e, u_bounds[idx_i], p
            )
            require(
                eval_univariate_mod_p(ri_poly, a_extra, p) == y_extra,
                "out_of_grid_R_i",
                f"R_{idx_i+1} exceeded degree bound {ni}",
            )
            require(
                ri_poly[ni] % p != 0,
                "second_layer_hit_bound",
                f"R_{idx_i+1} missed top degree {ni}",
            )
            r_polys.append(ri_poly)

        r_final = fixed_sylvester_res_mod_p(
            r_polys[0], n_bounds[0], r_polys[1], n_bounds[1], p
        )
        require(r_final != 0, "res_nonzero", f"R == 0 at m={m_val}")
        res_two.append(r_final)

        # Zero-linear-coefficient chart F = 1 + X^2 + b X^3
        zf_list, za_bounds = build_zero_linear_system_mod_p(m_val, p, w_branch)
        zu_bounds = []
        for idx_z, ab in enumerate(za_bounds):
            best = -1
            for cand in range((ab // 3) + 1):
                if (cand % 2) == (ab % 2):
                    best = cand
            if idx_z == 1:
                best += u2_prime_delta
            require(best >= 0, "zu_nonneg", "u'_i < 0")
            zu_bounds.append(best)
        zp_val = fixed_sylvester_res_mod_p(
            zf_list[0], zu_bounds[0], zf_list[1], zu_bounds[1], p
        )
        require(zp_val != 0, "zero_lin_nonzero", f"R' == 0 at m={m_val}")
        res_zero_lin.append(zp_val)

    norm_main = (res_two[0] * res_two[1]) % p
    norm_zlin = (res_zero_lin[0] * res_zero_lin[1]) % p
    require(norm_main != 0 and norm_zlin != 0, "norm_unit", "zero norm mod p")
    return w_pos, res_two[0], res_two[1], res_zero_lin[0], res_zero_lin[1]


def expect_negative_control(nc_id, fn):
    try:
        fn()
    except AuditFailure:
        return nc_id
    raise RuntimeError(f"NEGATIVE CONTROL {nc_id} DID NOT REJECT!")


def run_all_audits():
    # --- Boundary-Stress 1 & 4: Algebraic Truncation, Operator Order & Degeneracy ---
    h, g = compute_exact_moments_and_g(45)
    p0_ser = [Fraction(-1)] + h[1:35]
    e0 = raw_riccati_eval(p0_ser, [Fraction(0)], 35)
    for k in range(35):
        require(e0[k] == 0, "E_P0_zero", f"E(P^0,0) nonzero at {k}")
    # Check g * (1 - 2H) == 1 mod t^20
    one_minus_2h = [Fraction(1)] + [Fraction(-2) * h[k] for k in range(1, 20)]
    prod_g = series_mul(g[:20], one_minus_2h, 20)
    require(prod_g[0] == 1, "g_inv_0", "g_0 != 1")
    for k in range(1, 20):
        require(prod_g[k] == 0, "g_inv_k", f"g*(1-2H) nonzero at {k}")

    # Check TRINOMIAL_ZG §2 integral fixed-point and real radius barriers 5/27 <= R <= 2/9
    g1 = [Fraction(0)] * 20
    g1[0] = Fraction(1)
    for k in range(1, 20):
        g1[k] = sum(h[i] * g1[k - i] for i in range(1, k + 1))
    for k in range(19):
        require(
            h[k + 1] == Fraction(3, 2 * k + 1) * g1[k],
            "trin_zg_integral_fp",
            f"mismatch at {k}",
        )
    r_lo = Fraction(1, 3) - Fraction(1, 9) - Fraction(1, 27)
    r_hi = Fraction(1, 3) - Fraction(1, 9)
    require(
        r_lo == Fraction(5, 27) and r_hi == Fraction(2, 9),
        "trin_zg_radius_barriers",
        "real radius barriers mismatch",
    )

    # Exact Eq (3) modulo-t^{2q} check at q=15 (m=10) and q=17 (m=11)
    for q_val in (15, 17):
        limit = 2 * q_val + 4
        t_dense = [Fraction(0)] * limit
        coeffs_7 = [
            Fraction(3, 2),
            Fraction(-5, 3),
            Fraction(7, 4),
            Fraction(-11, 5),
            Fraction(13, 6),
            Fraction(-17, 7),
            Fraction(19, 8),
        ]
        for r_idx, cv in enumerate(coeffs_7):
            t_dense[q_val + r_idx] = cv
        u_exact = solve_raw_riccati_u(h, t_dense, q_val, limit - 1)
        lin_res = linearized_eq3_eval(h, u_exact, t_dense, limit)
        u2 = series_mul(u_exact, u_exact, limit)
        tu2 = series_theta(u2, limit)
        tu_prod = series_mul(t_dense, u_exact, limit)
        t2_prod = series_mul(t_dense, t_dense, limit)
        for k in range(limit):
            rem_k = (
                (u2[k] - tu2[k])
                - Fraction(6) * tu_prod[k]
                + Fraction(3) * t2_prod[k]
            )
            require(
                lin_res[k] + rem_k == 0,
                "eq3_exact_decomp",
                f"Eq(1)-Eq(3) mismatch at q={q_val}, k={k}",
            )
            if k < 2 * q_val:
                require(
                    lin_res[k] == 0 and rem_k == 0,
                    "eq3_no_leak",
                    f"leak below 2q at q={q_val}, k={k}",
                )

    int_rows, row_lcms = build_affine_A_rows(h, g, commuted_bug=False)
    require(row_lcms == EXPECTED_ROW_LCMS, "row_lcms", "row LCM table mismatch")

    # Basis forcing cancellation & 5 degeneracy shapes + T=0 at q=15, 17
    degen_forcings = [
        [Fraction(1), Fraction(2), Fraction(3), Fraction(4), Fraction(3), Fraction(2), Fraction(1)],
        [Fraction(0), Fraction(0), Fraction(0), Fraction(0), Fraction(1), Fraction(2), Fraction(1)],
        [Fraction(1), Fraction(4), Fraction(6), Fraction(4), Fraction(1), Fraction(0), Fraction(0)],
        [Fraction(0), Fraction(0), Fraction(1), Fraction(4), Fraction(6), Fraction(4), Fraction(1)],
        [Fraction(1), Fraction(6), Fraction(15), Fraction(20), Fraction(15), Fraction(6), Fraction(1)],
        [Fraction(1), Fraction(0), Fraction(2), Fraction(0), Fraction(1), Fraction(0), Fraction(1)],
        [Fraction(0), Fraction(0), Fraction(0), Fraction(0), Fraction(0), Fraction(0), Fraction(1)],
        [Fraction(0), Fraction(0), Fraction(0), Fraction(0), Fraction(0), Fraction(0), Fraction(0)],
    ]
    for q_val in (15, 17):
        mat_q = eval_A_at_q(int_rows, q_val)
        for r_idx in range(7):
            t_b = [Fraction(0)] * (q_val + 15)
            t_b[q_val + r_idx] = Fraction(1)
            u_b = solve_raw_riccati_u(h, t_b, q_val, q_val + 14)
            u_vec = [u_b[q_val + j] for j in range(15)]
            for row_i in range(8):
                acc = sum(
                    Fraction(mat_q[row_i][j]) * u_vec[j] for j in range(15)
                )
                require(acc == 0, "basis_annihilate", f"failed r={r_idx}")
        for shape_idx, t_7 in enumerate(degen_forcings):
            t_s = [Fraction(0)] * (q_val + 15)
            for r_idx, cv in enumerate(t_7):
                t_s[q_val + r_idx] = cv
            u_s = solve_raw_riccati_u(h, t_s, q_val, q_val + 14)
            u_vec = [u_s[q_val + j] for j in range(15)]
            for row_i in range(8):
                acc = sum(
                    Fraction(mat_q[row_i][j]) * u_vec[j] for j in range(15)
                )
                require(acc == 0, "degen_annihilate", f"shape {shape_idx}")

    # Reconstruct exact lambda_i(q) in Z[q] (q=0..7) and p_q(x) in Z[q,x] (q=0..8)
    lam_samples = [[] for _ in range(8)]
    pq_samples = [[] for _ in range(8)]
    for q_node in range(9):
        mat_n = eval_A_at_q(int_rows, q_node)
        lam_n, pq_n = compute_lambda_and_pq(mat_n)
        if q_node < 8:
            for i in range(8):
                lam_samples[i].append(lam_n[i])
        for v in range(8):
            pq_samples[v].append(pq_n[v])
    lam_polys = [newton_interp_poly_from_nodes0(lam_samples[i]) for i in range(8)]
    pq_q_polys = [newton_interp_poly_from_nodes0(pq_samples[v]) for v in range(8)]
    for i in range(8):
        require(len(lam_polys[i]) == 8, "deg_lambda", f"deg(lambda_{i}) != 7")
    for v in range(8):
        require(len(pq_q_polys[v]) == 9, "deg_pq", f"deg_q([x^{v}]p_q) != 8")
    require(pq_q_polys[7][-1] > 0, "lead_x7_q8", "[q^8 x^7]p_q <= 0")
    g_lam = [Fraction(x) for x in lam_polys[0]]
    for i in range(1, 8):
        g_lam = poly_gcd_rational(g_lam, lam_polys[i])
    require(
        len(g_lam) == 1 and g_lam[0] == 1,
        "lambda_coprime",
        "common complex root in lambda_0..lambda_7",
    )

    # --- Boundary-Stress 2: Q=2048 Newton Cone, Bernstein Boxes & Tail Mass ---
    d_vals, p_prim, cone_sha = build_newton_cone_at_Q(int_rows, q_base=2048)
    require(
        cone_sha == EXPECTED_P_CONE_SHA256,
        "cone_sha256",
        f"got {cone_sha}",
    )
    # Row-scaling invariance check
    scales = [3, 5, 7, 11, 13, 17, 19, 23]
    scaled_rows = [
        [(ia * scales[i], ib * scales[i]) for ia, ib in int_rows[i]]
        for i in range(8)
    ]
    _, p_prim_scaled, sha_scaled = build_newton_cone_at_Q(
        scaled_rows, q_base=2048
    )
    require(
        p_prim_scaled == p_prim and sha_scaled == EXPECTED_P_CONE_SHA256,
        "row_scale_invariance",
        "P_i changed under positive row scaling",
    )
    for q_chk in (2048, 2049, 2100, 4096):
        _, pq_direct = compute_lambda_and_pq(eval_A_at_q(int_rows, q_chk))
        pq_cone = eval_newton_cone_pq(d_vals, p_prim, q_chk, q_base=2048)
        require(pq_direct == pq_cone, "newton_cone_eval", f"mismatch q={q_chk}")

    a0_val = Fraction(5071, 1000)
    b0_val = Fraction(51, 10)
    pos_counts, ceils = check_bernstein_cone(
        p_prim, a0_val, b0_val, cap_c=64, num_boxes=2
    )
    require(pos_counts == [8] * 9, "pos_counts", "shifted pos count != 8")
    require(
        ceils == EXPECTED_BERNSTEIN_CEILS,
        "bernstein_ceils",
        f"got {ceils}",
    )

    d_scale, ell, upp = compute_moment_intervals(2065, scale_bits=180)
    for n_chk in range(1, 36):
        exact_scaled = fdiv(Fraction(d_scale) * h[n_chk], Fraction(5 ** n_chk))
        require(
            Fraction(ell[n_chk]) <= exact_scaled <= Fraction(upp[n_chk]),
            "interval_soundness",
            f"h_{n_chk} outside [ell, upp]",
        )
    theta_lb = check_tail_mass_and_power_gap(
        ell, upp, a0_val, b0_val, cap_c=64, e_exp=1543
    )
    require(theta_lb == Fraction(3, 100), "theta_3_100", f"got {theta_lb}")

    # --- Boundary-Stress 3A: All 1,017 Orders m=10..1026 (q=15,17,..,2047) ---
    def eval_pq_from_interp(q_val):
        q_pows = [1] * 9
        for k in range(1, 9):
            q_pows[k] = q_pows[k - 1] * q_val
        out = []
        for v in range(8):
            poly_v = pq_q_polys[v]
            out.append(sum(poly_v[k] * q_pows[k] for k in range(9)))
        return out

    neg_cnt = 0
    pos_cnt = 0
    spot_qs = {15, 17, 93, 95, 511, 1025, 2047}
    for m_val in range(10, 1027):
        q_val = 2 * m_val - 5
        pq_val = eval_pq_from_interp(q_val)
        if q_val in spot_qs:
            _, pq_dir = compute_lambda_and_pq(eval_A_at_q(int_rows, q_val))
            require(pq_val == pq_dir, "interp_vs_bareiss", f"q={q_val}")
        lb, ub = enclose_scaled_Jq(pq_val, q_val, ell, upp)
        if ub < 0:
            neg_cnt += 1
            require(10 <= m_val <= 49, "neg_range", f"unexpected neg m={m_val}")
        else:
            pos_cnt += 1
            require(
                50 <= m_val <= 1026, "pos_range", f"unexpected pos m={m_val}"
            )
    require(
        neg_cnt == 40 and pos_cnt == 977 and neg_cnt + pos_cnt == 1017,
        "count_1017",
        f"neg={neg_cnt}, pos={pos_cnt}",
    )
    # Cross-check handoff q=2048 and m=1027 (q=2049)
    for q_ho in (2048, 2049):
        lb_ho, _ = enclose_scaled_Jq(eval_pq_from_interp(q_ho), q_ho, ell, upp)
        require(lb_ho > 0, "handoff_pos", f"q={q_ho} not positive")

    # --- Boundary-Stress 3B: m=4..9 Manuscript Table + 2 Independent Prime Sets ---
    for m_val, p, w_exp, rw_exp, rnw_exp, rzp_exp, rzn_exp in (
        MANUSCRIPT_PREFIX_TABLE
    ):
        got = verify_short_prefix_row(m_val, p, w_pos=w_exp)
        require(
            got == (w_exp, rw_exp, rnw_exp, rzp_exp, rzn_exp),
            "ms_prefix_table",
            f"m={m_val}: got {got}",
        )
    ms_primes = {row[1] for row in MANUSCRIPT_PREFIX_TABLE}
    indep_a_results = []
    for m_val, p in INDEP_PRIME_SET_A:
        require(p not in ms_primes, "disjoint_primes_A", f"reused {p}")
        indep_a_results.append((m_val, p) + verify_short_prefix_row(m_val, p))
    indep_b_results = []
    set_a_primes = {row[1] for row in INDEP_PRIME_SET_A}
    for m_val, p in INDEP_PRIME_SET_B:
        require(
            p not in ms_primes and p not in set_a_primes,
            "disjoint_primes_B",
            f"reused {p}",
        )
        indep_b_results.append((m_val, p) + verify_short_prefix_row(m_val, p))

    # --- 24 Real Adversarial Negative Controls ---
    neg_controls = []

    def nc_01():
        # m=9 (q=13): window q+14=27 >= 2q=26 leaks nonlinear terms at t^26, t^27
        q9 = 13
        t9 = [Fraction(0)] * 28
        t9[q9] = Fraction(1)
        u9 = solve_raw_riccati_u(h, t9, q9, 27)
        lin9 = linearized_eq3_eval(h, u9, t9, 28)
        for k in range(q9, q9 + 15):
            require(lin9[k] == 0, "m9_window", f"leak at k={k}")

    neg_controls.append(expect_negative_control("NC-01_m9_window_leak", nc_01))

    def nc_02():
        bad_rows, _ = build_affine_A_rows(h, g, commuted_bug=True)
        mat15 = eval_A_at_q(bad_rows, 15)
        t15 = [Fraction(0)] * 30
        t15[15] = Fraction(1)
        u15 = solve_raw_riccati_u(h, t15, 15, 29)
        u_vec = [u15[15 + j] for j in range(15)]
        for r_i in range(8):
            acc = sum(Fraction(mat15[r_i][j]) * u_vec[j] for j in range(15))
            require(acc == 0, "commuted_A", "failed annihilation")

    neg_controls.append(expect_negative_control("NC-02_commuted_g_theta", nc_02))

    def nc_03():
        mat15 = eval_A_at_q(int_rows, 15)
        lam15, _ = compute_lambda_and_pq(mat15)
        mat15_bad = [list(r) for r in mat15]
        mat15_bad[0][0] += 1
        col0 = sum(lam15[i] * mat15_bad[i][0] for i in range(8))
        require(col0 == 0, "perturbed_A", "lambda^T C != 0")

    neg_controls.append(
        expect_negative_control("NC-03_perturbed_A_entry", nc_03)
    )

    def nc_04():
        q_v = 15
        lim = 32
        t_v = [Fraction(0)] * lim
        t_v[q_v] = Fraction(1)
        u_v = solve_raw_riccati_u(h, t_v, q_v, lim - 1)
        lin_v = linearized_eq3_eval(h, u_v, t_v, lim)
        u2 = series_mul(u_v, u_v, lim)
        tu2 = series_theta(u2, lim)
        tu_p = series_mul(t_v, u_v, lim)
        t2_p = series_mul(t_v, t_v, lim)
        # Wrong sign +6*T*U instead of -6*T*U at degree 2*q_v = 30
        rem_bad = (
            (u2[30] - tu2[30]) + Fraction(6) * tu_p[30] + Fraction(3) * t2_p[30]
        )
        require(lin_v[30] + rem_bad == 0, "bad_rem_sign", "nonzero at 2q")

    neg_controls.append(
        expect_negative_control("NC-04_wrong_eq3_rem_sign", nc_04)
    )

    def nc_05():
        mat15 = eval_A_at_q(int_rows, 15)
        lam_bad, _ = compute_lambda_and_pq(mat15, drop_alt_sign=True)
        for col in range(7):
            s_c = sum(lam_bad[i] * mat15[i][col] for i in range(8))
            require(s_c == 0, "no_alt_sign", "nonzero dot")

    neg_controls.append(
        expect_negative_control("NC-05_drop_cofactor_sign", nc_05)
    )

    def nc_06():
        # Setting u_j = 0 for j>=7 instead of -h_{q+j} destroys raw Eq(1) at q+7
        p_bad = [Fraction(-1)] + h[1:22] + [Fraction(0)] * 9
        t_z = [Fraction(0)] * 31
        res_bad = raw_riccati_eval(p_bad, t_z, 31)
        require(res_bad[22] == 0, "wrong_u_tail", "nonzero at d+1")

    neg_controls.append(
        expect_negative_control("NC-06_wrong_u_tail_zero", nc_06)
    )

    def nc_07():
        d_b, p_b, _ = build_newton_cone_at_Q(
            int_rows, q_base=2048, pre_primitivize_bug=True
        )
        _, pq_true = compute_lambda_and_pq(eval_A_at_q(int_rows, 2049))
        pq_bad = eval_newton_cone_pq(d_b, p_b, 2049, q_base=2048)
        require(pq_bad == pq_true, "pre_prim_bug", "Newton mismatch")

    neg_controls.append(
        expect_negative_control("NC-07_pre_diff_primitivize", nc_07)
    )

    def nc_08():
        eval_newton_cone_pq(d_vals, p_prim, 2047, q_base=2048)

    neg_controls.append(expect_negative_control("NC-08_newton_below_Q", nc_08))

    def nc_09():
        check_bernstein_cone(
            p_prim, Fraction(5, 1), b0_val, cap_c=64, num_boxes=2
        )

    neg_controls.append(
        expect_negative_control("NC-09_low_A0_neg_shift", nc_09)
    )

    def nc_10():
        check_bernstein_cone(p_prim, a0_val, b0_val, cap_c=64, num_boxes=1)

    neg_controls.append(
        expect_negative_control("NC-10_single_box_bernstein", nc_10)
    )

    def nc_11():
        check_bernstein_cone(p_prim, a0_val, b0_val, cap_c=61, num_boxes=2)

    neg_controls.append(
        expect_negative_control("NC-11_tight_cap_C61", nc_11)
    )

    def nc_12():
        check_tail_mass_and_power_gap(
            ell, upp, a0_val, Fraction(511, 100), cap_c=64, e_exp=1543
        )

    neg_controls.append(
        expect_negative_control("NC-12_inflated_B0_theta", nc_12)
    )

    def nc_13():
        _, ell_c, upp_c = compute_moment_intervals(514, scale_bits=20)
        check_tail_mass_and_power_gap(
            ell_c, upp_c, a0_val, b0_val, cap_c=64, e_exp=1543
        )

    neg_controls.append(
        expect_negative_control("NC-13_coarse_D_2_20", nc_13)
    )

    def nc_14():
        check_tail_mass_and_power_gap(
            ell, upp, a0_val, b0_val, cap_c=64, e_exp=1344
        )

    neg_controls.append(
        expect_negative_control("NC-14_premature_exp_e1344", nc_14)
    )

    def nc_15():
        lb15, _ = enclose_scaled_Jq(eval_pq_from_interp(15), 15, ell, upp)
        require(lb15 > 0, "all_pos_myth", "J(15) <= 0")

    neg_controls.append(
        expect_negative_control("NC-15_false_all_positive_J", nc_15)
    )

    def nc_16():
        ell_z = list(ell)
        upp_z = list(upp)
        for idx in range(22, 30):
            ell_z[idx] = 0
            upp_z[idx] = 1 << 185
        enclose_scaled_Jq(eval_pq_from_interp(15), 15, ell_z, upp_z)

    neg_controls.append(
        expect_negative_control("NC-16_straddling_interval", nc_16)
    )

    def nc_17():
        # Coarse scale + swapped negative branch violates lower<=upper or exact J
        _, ell_s, upp_s = compute_moment_intervals(35, scale_bits=12)
        lb_bad, ub_bad = enclose_scaled_Jq(
            eval_pq_from_interp(15), 15, ell_s, upp_s, swap_neg_branch_bug=True
        )
        pq15 = eval_pq_from_interp(15)
        j15_exact = sum(
            Fraction(pq15[j] * (5 ** j))
            * fdiv(Fraction(1 << 12) * h[22 + j], Fraction(5 ** (22 + j)))
            for j in range(8)
        )
        require(
            Fraction(lb_bad) <= j15_exact <= Fraction(ub_bad),
            "swapped_branch_unsound",
            "unsound enclosure",
        )

    neg_controls.append(
        expect_negative_control("NC-17_swapped_neg_branch", nc_17)
    )

    def nc_18():
        verify_short_prefix_row(4, 100003, w_pos=48634, w_neg_override=48634)

    neg_controls.append(
        expect_negative_control("NC-18_same_branch_dup", nc_18)
    )

    def nc_19():
        # At m=4, 4(m+1)=20, target=3/20 mod 100007: check non-splitting prime
        # 100019 for m=4: 3/20 mod 100019 -> test non-square prime 100043 for m=4
        verify_short_prefix_row(4, 100043)

    neg_controls.append(
        expect_negative_control("NC-19_non_splitting_prime", nc_19)
    )

    def nc_20():
        verify_short_prefix_row(4, 19)

    neg_controls.append(
        expect_negative_control("NC-20_small_bad_prime", nc_20)
    )

    def nc_21():
        verify_short_prefix_row(4, 100003, w_pos=48634, u3_delta=-1)

    neg_controls.append(
        expect_negative_control("NC-21_shrunk_sylvester_u3", nc_21)
    )

    def nc_22():
        verify_short_prefix_row(4, 100003, w_pos=48634, u2_prime_delta=-2)

    neg_controls.append(
        expect_negative_control("NC-22_shrunk_zero_lin_deg", nc_22)
    )

    def nc_23():
        # Planted common root b = 7 mod 100003 => Res_b == 0
        p_t = 100003
        # (b - 7)(b + 2) = -14 - 5b + b^2; (b - 7)(2b + 3) = -21 - 11b + 2b^2
        r_pl = fixed_sylvester_res_mod_p(
            [p_t - 14, p_t - 5, 1], 2, [p_t - 21, p_t - 11, 2], 2, p_t
        )
        require(r_pl != 0, "planted_root", "common root yielded Res=0")

    neg_controls.append(
        expect_negative_control("NC-23_planted_common_root", nc_23)
    )

    def nc_24():
        # Double degree drop below prescribed bounds => col 1 zero => Res == 0
        p_t = 100003
        r_dd = fixed_sylvester_res_mod_p([5, 3, 0], 2, [7, 11, 0], 2, p_t)
        require(r_dd != 0, "double_deg_drop", "double degree drop gave Res=0")

    neg_controls.append(
        expect_negative_control("NC-24_double_degree_drop", nc_24)
    )

    return {
        "cone_sha": cone_sha,
        "ceils": ceils,
        "neg_cnt": neg_cnt,
        "pos_cnt": pos_cnt,
        "indep_a": indep_a_results,
        "indep_b": indep_b_results,
        "neg_controls": neg_controls,
    }


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    res = run_all_audits()
    print("jc2_quadrinomials_audit INDEPENDENT VERIFIER FOR jc2_quadrinomials_zero_gap: PASS")
    print("KE1_EQ3_NONCOMM_ROW_LCMS_COPRIME_LAMBDA: PASS (8 rows, gcd=1)")
    print("KE2_NEWTON_CONE_SHA256: " + res["cone_sha"])
    print(
        "KE2_BERNSTEIN_CEILS: "
        + ",".join(str(c) for c in res["ceils"])
        + " (all < 64, theta > 3/100, e=1543 PASS)"
    )
    print(
        f"KE3_INTERVAL_1017: neg={res['neg_cnt']} (m=10..49), "
        f"pos={res['pos_cnt']} (m=50..1026), straddle=0"
    )
    print("KE3_MS_PRIMES_M4_9: 6/6 rows (24/24 resultants) EXACT MATCH")
    for tag, rows in (("SET_A", res["indep_a"]), ("SET_B", res["indep_b"])):
        summary = " ".join(
            f"m={r[0]}@p={r[1]}:R=({r[3]},{r[4]}),R'=({r[5]},{r[6]})"
            for r in rows
        )
        print(f"KE3_INDEP_PRIMES_{tag}: {summary}")
    print("KE4_FIVE_DEGENERACIES_AND_BOUNDED_WIDTH_T0: PASS")
    print(
        f"NEGATIVE_CONTROLS_REJECTED: {len(res['neg_controls'])}/24 "
        + "(" + ", ".join(res["neg_controls"]) + ")"
    )


if __name__ == "__main__":
    main()
