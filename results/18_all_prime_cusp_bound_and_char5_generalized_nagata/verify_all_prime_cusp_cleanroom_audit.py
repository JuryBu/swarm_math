#!/usr/bin/env python3
"""Clean-room zero-float Python 3.9 verifier for all_prime_cusp_audit audit of all_prime_cusp_char5_sigma_k.

Author script verify_all_prime_cusp_and_char5_sigma_k.py was withheld (zero code sharing).
Covers:
  1. Theorem A.1 sharp cusp cancellation bounds across p in {2,3,5,7}
     including p|r, p|s, p|m, imperfect K=F_p(v) parameter witnesses,
     monic C-division vs toric U-order, and univariate multiplicities.
  2. Lemma A.4 intrinsic top-degree Cartier trace T_q (q=p^e, e in {1,2})
     exact rational dual-basis agreement (source (x,y,z) vs toric (S_0,u,z_0))
     over F_p and F_{p^2} across p in {2,3,5,7} with p|r, p|s, p|m.
  3. Section 2 convex-hull reduction from totally ordered abelian group
     weights (both independent Z^3_lex and tied Z^2_lex) to Z_{>0}^3.
  4. Characteristic-5 generalized Nagata sigma_k (k=1..10 incl. k=5,10)
     and parametric F_{h,c}: Delta-invariance, group law, two-sided inverse,
     J=1, fixed-lex leading monomials, semigroup & all-6-permutation
     elementary / standard SU / weak SU exclusions.
  5. Char-3 char3_counterexample tame counterexample, n=0 tame shear decomposition,
     and char5_nagata_dual_final fixed-weight interface checks.
  6. 16 genuine destructive mathematical negative controls (NC01..NC16).
"""

import ast
import hashlib
import math
import pathlib
import sys


def fail(msg):
    raise RuntimeError(msg)


def check(cond, msg):
    if not cond:
        fail(msg)


def mod_inv(a, p):
    a0 = a % p
    check(a0 != 0, "mod_inv zero")
    t, new_t = 0, 1
    r, new_r = p, a0
    while new_r != 0:
        q = r // new_r
        t, new_t = new_t, t - q * new_t
        r, new_r = new_r, r - q * new_r
    check(r == 1, "mod_inv non-coprime")
    return t % p


# --- Exact rational arithmetic (num, den) with den > 0, zero floats ---

def q_norm(num, den):
    check(den != 0, "zero denominator")
    if den < 0:
        num = -num
        den = -den
    if num == 0:
        return (0, 1)
    g = math.gcd(abs(num), den)
    return (num // g, den // g)


def q_add(a, b):
    return q_norm(a[0] * b[1] + b[0] * a[1], a[1] * b[1])


def q_sub(a, b):
    return q_norm(a[0] * b[1] - b[0] * a[1], a[1] * b[1])


def q_mul(a, b):
    return q_norm(a[0] * b[0], a[1] * b[1])


def q_div(a, b):
    check(b[0] != 0, "q_div by zero")
    return q_norm(a[0] * b[1], a[1] * b[0])


def q_gt(a, b):
    return a[0] * b[1] > b[0] * a[1]


# --- F_{p^2} = F_p[theta] / (theta^2 + u1*theta + u0) ---

def fp2_irred_coeffs(p):
    if p == 2:
        return (1, 1)
    if p in (3, 7):
        return (0, 1)
    if p == 5:
        return (0, 2)
    fail("unsupported p for fp2")


def fp2_add(a, b, p):
    return ((a[0] + b[0]) % p, (a[1] + b[1]) % p)


def fp2_sub(a, b, p):
    return ((a[0] - b[0]) % p, (a[1] - b[1]) % p)


def fp2_neg(a, p):
    return ((-a[0]) % p, (-a[1]) % p)


def fp2_mul(a, b, p):
    u1, u0 = fp2_irred_coeffs(p)
    c0 = a[0] * b[0]
    c1 = a[0] * b[1] + a[1] * b[0]
    c2 = a[1] * b[1]
    r0 = (c0 - c2 * u0) % p
    r1 = (c1 - c2 * u1) % p
    return (r0, r1)


def fp2_pow(a, exp, p):
    check(exp >= 0, "negative exponent forbidden")
    res = (1, 0)
    base = (a[0] % p, a[1] % p)
    e = exp
    while e > 0:
        if e % 2 == 1:
            res = fp2_mul(res, base, p)
        base = fp2_mul(base, base, p)
        e = e // 2
    return res


def fp2_inv(a, p):
    check(a != (0, 0), "fp2_inv zero")
    # In F_{p^2}^*, order divides p^2 - 1, so a^(p^2 - 2) is exact inverse
    return fp2_pow(a, p * p - 2, p)


def fp2_qth_root(a, p, e, omit_root=False):
    if omit_root:
        return a
    if e % 2 == 1:
        return fp2_pow(a, p, p)
    return (a[0] % p, a[1] % p)


# --- Multivariate polynomials over F_{p^2}: dict[tuple[int,...], (int,int)] ---

def poly_clean(d):
    return {k: v for k, v in d.items() if v != (0, 0)}


def poly_const(c, nvars=3):
    if c == (0, 0):
        return {}
    return {(0,) * nvars: c}


def poly_var(idx, p, nvars=3):
    ex = [0] * nvars
    ex[idx] = 1
    return {tuple(ex): (1 % p, 0)}


def poly_add(a, b, p):
    out = dict(a)
    for k, v in b.items():
        nv = fp2_add(out.get(k, (0, 0)), v, p)
        if nv == (0, 0):
            out.pop(k, None)
        else:
            out[k] = nv
    return out


def poly_sub(a, b, p):
    out = dict(a)
    for k, v in b.items():
        nv = fp2_sub(out.get(k, (0, 0)), v, p)
        if nv == (0, 0):
            out.pop(k, None)
        else:
            out[k] = nv
    return out


def poly_scale(a, c, p):
    if c == (0, 0) or not a:
        return {}
    out = {}
    for k, v in a.items():
        nv = fp2_mul(v, c, p)
        if nv != (0, 0):
            out[k] = nv
    return out


def poly_mul(a, b, p):
    if not a or not b:
        return {}
    out = {}
    for ka, va in a.items():
        for kb, vb in b.items():
            kk = tuple(ka[i] + kb[i] for i in range(len(ka)))
            nv = fp2_add(out.get(kk, (0, 0)), fp2_mul(va, vb, p), p)
            if nv == (0, 0):
                out.pop(kk, None)
            else:
                out[kk] = nv
    return out


def poly_pow(a, exp, p, nvars=3):
    check(exp >= 0, "negative poly_pow")
    res = poly_const((1 % p, 0), nvars)
    base = a
    e = exp
    while e > 0:
        if e % 2 == 1:
            res = poly_mul(res, base, p)
        if e > 1:
            base = poly_mul(base, base, p)
        e = e // 2
    return res


def poly_deriv(a, var_idx, p):
    out = {}
    for k, v in a.items():
        ei = k[var_idx]
        if ei % p != 0:
            nk = list(k)
            nk[var_idx] = ei - 1
            nv = fp2_mul(v, (ei % p, 0), p)
            if nv != (0, 0):
                out[tuple(nk)] = nv
    return out


def weight_dot(exp_vec, weights):
    # weights is sequence of tuples (or ints converted to 1-tuples)
    dim = len(weights[0])
    acc = [0] * dim
    for i, e in enumerate(exp_vec):
        wi = weights[i]
        for j in range(dim):
            acc[j] += e * wi[j]
    return tuple(acc)


def weight_add(w1, w2):
    return tuple(w1[i] + w2[i] for i in range(len(w1)))


def weight_sub(w1, w2):
    return tuple(w1[i] - w2[i] for i in range(len(w1)))


def weight_mul_int(m, w):
    return tuple(m * w[i] for i in range(len(w)))


def poly_deg_and_lead(a, weights):
    check(bool(a), "degree of zero polynomial requested")
    best_w = None
    for k in a:
        wk = weight_dot(k, weights)
        if best_w is None or wk > best_w:
            best_w = wk
    lead = {k: v for k, v in a.items() if weight_dot(k, weights) == best_w}
    return best_w, lead


def diff2_wedge(f, g, p):
    # Returns (c12, c13, c23) in basis dx1^dx2, dx1^dx3, dx2^dx3
    fx = [poly_deriv(f, i, p) for i in range(3)]
    gx = [poly_deriv(g, i, p) for i in range(3)]
    c12 = poly_sub(poly_mul(fx[0], gx[1], p), poly_mul(fx[1], gx[0], p), p)
    c13 = poly_sub(poly_mul(fx[0], gx[2], p), poly_mul(fx[2], gx[0], p), p)
    c23 = poly_sub(poly_mul(fx[1], gx[2], p), poly_mul(fx[2], gx[1], p), p)
    return (c12, c13, c23)


def diff2_deg_and_comp(f, g, weights, p, omit_basis_w=False):
    c12, c13, c23 = diff2_wedge(f, g, p)
    pairs = [
        (c12, (0, 1), 2),
        (c13, (0, 2), 1),
        (c23, (1, 2), 0),
    ]
    best_d = None
    best_comp = -1
    dim = len(weights[0])
    zero_w = (0,) * dim
    for cij, (i, j), comp in pairs:
        if not cij:
            continue
        dc, _ = poly_deg_and_lead(cij, weights)
        bw = zero_w if omit_basis_w else weight_add(weights[i], weights[j])
        tot = weight_add(dc, bw)
        if best_d is None or tot > best_d:
            best_d = tot
            best_comp = comp
    check(best_d is not None, "df ^ dg == 0")
    return best_d, best_comp, (c12, c13, c23)


# --- Bivariate P(X,Y) cusp tools & Cartier operator ---

def bivar_eval(P, f, g, p):
    max_i = max((ij[0] for ij in P), default=0)
    max_j = max((ij[1] for ij in P), default=0)
    f_pows = [poly_const((1 % p, 0), 3)]
    for _ in range(max_i):
        f_pows.append(poly_mul(f_pows[-1], f, p))
    g_pows = [poly_const((1 % p, 0), 3)]
    for _ in range(max_j):
        g_pows.append(poly_mul(g_pows[-1], g, p))
    acc = {}
    for (i, j), coeff in P.items():
        term = poly_scale(poly_mul(f_pows[i], g_pows[j], p), coeff, p)
        acc = poly_add(acc, term, p)
    return acc


def bivar_divmod_cusp(F, r, s, lam, p):
    # Monic division of F(X,Y) in F_{p^2}[X][Y] by C = Y^r - lam * X^s
    rem = dict(F)
    quot = {}
    while True:
        high = [ij for ij in rem if ij[1] >= r]
        if not high:
            break
        i0, j0 = max(high, key=lambda ij: (ij[1], ij[0]))
        c0 = rem[(i0, j0)]
        qi, qj = i0, j0 - r
        quot[(qi, qj)] = fp2_add(quot.get((qi, qj), (0, 0)), c0, p)
        # Subtract c0 * X^qi * Y^qj * (Y^r - lam * X^s)
        rem.pop((i0, j0))
        low_key = (qi + s, qj)
        nv = fp2_add(rem.get(low_key, (0, 0)), fp2_mul(c0, lam, p), p)
        if nv == (0, 0):
            rem.pop(low_key, None)
        else:
            rem[low_key] = nv
    return poly_clean(quot), poly_clean(rem)


def ord_cusp_div(P_N, r, s, lam, p):
    check(bool(P_N), "P_N empty")
    m = 0
    cur = dict(P_N)
    while True:
        q_pol, r_pol = bivar_divmod_cusp(cur, r, s, lam, p)
        if r_pol:
            return m, cur
        m += 1
        cur = q_pol


def bezout_toric(r, s, flip_sign=False):
    # Find 1 <= B < r with B*s == 1 (mod r), A = (B*s - 1)//r >= 1
    found_b = None
    for b_cand in range(1, r):
        if (b_cand * s) % r == 1:
            found_b = b_cand
            break
    check(found_b is not None, "bezout B not found")
    a_val = (found_b * s - 1) // r
    if flip_sign:
        return a_val + 1, found_b
    return a_val, found_b


def build_toric_Q(P, N, r, s, c0, A, B, p):
    # Q(S, U) = sum P_{ij} S^{N - r*i - s*j} (c0 + U)^{B*i + A*j} in F_{p^2}[S, U]
    one_Plus = {(0, 0): c0, (0, 1): (1 % p, 0)}
    max_pow = max((B * ij[0] + A * ij[1] for ij in P), default=0)
    u_pows = [poly_const((1 % p, 0), 2)]
    for _ in range(max_pow):
        u_pows.append(poly_mul(u_pows[-1], one_Plus, p))
    Q = {}
    for (i, j), coeff in P.items():
        s_exp = N - r * i - s * j
        check(s_exp >= 0, "negative S exponent in Q")
        bp = u_pows[B * i + A * j]
        s_mon = {(s_exp, 0): coeff}
        Q = poly_add(Q, poly_mul(s_mon, bp, p), p)
    return Q


def ord_toric_boundary(Q):
    # Extract Q(0, U) = sum_{(0, k)} c_{0,k} U^k
    u_terms = {k[1]: v for k, v in Q.items() if k[0] == 0}
    check(bool(u_terms), "Q(0, U) identically zero")
    m = min(u_terms.keys())
    return m, u_terms[m]


def univariate_root_ord_Y(P_N, r, s, a_sc, b_sc, p):
    # Specialize X = a_sc * L^r, test root Y = b_sc * L^s in F_{p^2}(L)[Y]
    # Since P_N is (r,s)-homogeneous of weight N, setting L=1 gives univariate F(Y)=P_N(a_sc, Y)
    # with root Y = b_sc! Check exact root multiplicity of Y = b_sc in P_N(a_sc, Y).
    uni = {}
    for (i, j), coeff in P_N.items():
        val = fp2_mul(coeff, fp2_pow(a_sc, i, p), p)
        uni[j] = fp2_add(uni.get(j, (0, 0)), val, p)
    uni = {k: v for k, v in uni.items() if v != (0, 0)}
    # Expand in U = Y - b_sc: Y = b_sc + U
    y_shift = {(0,): b_sc, (1,): (1 % p, 0)}
    max_j = max(uni.keys(), default=0)
    pows = [poly_const((1 % p, 0), 1)]
    for _ in range(max_j):
        pows.append(poly_mul(pows[-1], y_shift, p))
    shifted = {}
    for j, c in uni.items():
        shifted = poly_add(shifted, poly_scale(pows[j], c, p), p)
    check(bool(shifted), "univariate specialization zero")
    return min(k[0] for k in shifted)


def cartier_poly_3d(poly3, p, e, wrong_res=False, wrong_shift=False, omit_root=False):
    q = 1
    for _ in range(e):
        q *= p
    target_mod = 0 if wrong_res else (q - 1)
    out = {}
    for k, v in poly3.items():
        if (k[0] % q == target_mod) and (k[1] % q == target_mod) and (k[2] % q == target_mod):
            if wrong_shift:
                nk = ((k[0] + 1) // q, (k[1] + 1) // q, (k[2] + 1) // q)
            else:
                nk = ((k[0] + 1) // q - 1, (k[1] + 1) // q - 1, (k[2] + 1) // q - 1)
            check(nk[0] >= 0 and nk[1] >= 0 and nk[2] >= 0, "negative cartier poly exponent")
            nv = fp2_qth_root(v, p, e, omit_root=omit_root)
            if nv != (0, 0):
                out[nk] = nv
    return out


def vp_int(n, p):
    c = 0
    cur = n
    while cur > 0 and cur % p == 0:
        c += 1
        cur = cur // p
    return c


# --- Suite 1: Theorem A.1 sharp cusp cancellation & imperfect parameter ---

def run_suite_a1(
    omit_basis_w=False,
    false_overclaim=False,
    use_univar_mult=False,
):
    cases = [
        # (p, r, s, m, weights, a_sc, b_sc, add_low)
        (2, 2, 3, 0, ((1,), (1,), (1,)), (1, 0), (1, 0), True),
        (2, 2, 3, 1, ((1,), (1,), (1,)), (1, 0), (1, 1), True),
        (2, 2, 3, 2, ((2,), (3,), (1,)), (1, 1), (1, 0), False),
        (2, 3, 2, 4, ((1,), (1,), (1,)), (1, 0), (1, 0), True),
        (3, 3, 2, 1, ((1,), (2,), (1,)), (2, 0), (1, 1), True),
        (3, 3, 2, 3, ((1,), (1,), (1,)), (1, 0), (2, 0), False),
        (3, 2, 3, 6, ((2,), (1,), (3,)), (2, 1), (1, 0), True),
        (5, 5, 2, 1, ((1,), (1,), (1,)), (2, 0), (3, 0), True),
        (5, 5, 2, 5, ((1,), (2,), (1,)), (1, 1), (2, 0), False),
        (5, 2, 5, 5, ((1,), (1,), (1,)), (3, 0), (4, 0), True),
        (5, 2, 3, 5, ((2,), (3,), (1,)), (2, 0), (1, 1), False),
        (7, 7, 2, 1, ((1,), (1,), (1,)), (3, 0), (5, 0), True),
        (7, 2, 7, 7, ((1,), (1,), (1,)), (2, 0), (3, 0), False),
        (7, 2, 3, 7, ((1,), (2,), (3,)), (4, 0), (2, 1), True),
    ]
    x = None
    verified = 0
    for p, r, s, m, w, a_sc, b_sc, add_low in cases:
        x = poly_var(0, p, 3)
        y = poly_var(1, p, 3)
        z = poly_var(2, p, 3)
        # H = x + z if w[0]==w[2] else x
        if w[0] == w[2]:
            H = poly_add(x, z, p)
        else:
            H = x
        delta, _ = poly_deg_and_lead(H, w)
        # Construct f, g with f* = a_sc * H^r, g* = b_sc * H^s and df^dg != 0
        # Ensure y has strictly lower weight than H^r and H^s (since r,s>=2 and w_x>=1, w_y<=3)
        hr = poly_scale(poly_pow(H, r, p, 3), a_sc, p)
        hs = poly_scale(poly_pow(H, s, p, 3), b_sc, p)
        if r % p == 0:
            f = poly_add(hr, y, p)
            g = hs
            if w[0] != w[2]:
                g = poly_add(hs, z, p)
        else:
            f = hr
            g = poly_add(hs, y, p)
        df_deg, f_lead = poly_deg_and_lead(f, w)
        dg_deg, g_lead = poly_deg_and_lead(g, w)
        check(f_lead == hr, "f* mismatch in suite A1")
        check(g_lead == hs, "g* mismatch in suite A1")
        check(df_deg == weight_mul_int(r, delta), "deg f != r*delta")
        check(dg_deg == weight_mul_int(s, delta), "deg g != s*delta")
        D, _, _ = diff2_deg_and_comp(f, g, w, p, omit_basis_w=omit_basis_w)

        # Build P = X * Y * C^m (+ low term X if add_low)
        lam = fp2_mul(fp2_pow(b_sc, r, p), fp2_inv(fp2_pow(a_sc, s, p), p), p)
        C_pol = {(0, r): (1 % p, 0), (s, 0): fp2_neg(lam, p)}
        P_top = {(1, 1): (1 % p, 0)}
        for _ in range(m):
            P_top = poly_mul(P_top, C_pol, p)
        P = dict(P_top)
        if add_low:
            P[(1, 0)] = fp2_add(P.get((1, 0), (0, 0)), (1 % p, 0), p)

        N = max(r * ij[0] + s * ij[1] for ij in P)
        P_N = {ij: val for ij, val in P.items() if r * ij[0] + s * ij[1] == N}
        m_div, R_pol = ord_cusp_div(P_N, r, s, lam, p)
        check(m_div == m, "ord_C mismatch")

        A, B = bezout_toric(r, s)
        c0 = fp2_inv(lam, p)
        Q = build_toric_Q(P, N, r, s, c0, A, B, p)
        m_tor, a00 = ord_toric_boundary(Q)
        check(m_tor == m, "toric boundary m != m_div")
        check(a00 != (0, 0), "A_0(0) == 0")

        # Formula check for A_0(0) = (-lam)^m * c0^(m*A*r) * v^d * R(a, b)
        v_sc = fp2_mul(fp2_pow(a_sc, A, p), fp2_inv(fp2_pow(b_sc, B, p), p), p)
        d_wt = N - r * s * m
        r_ab = (0, 0)
        for (ri_e, rj_e), rc in R_pol.items():
            term_v = fp2_mul(
                rc,
                fp2_mul(fp2_pow(a_sc, ri_e, p), fp2_pow(b_sc, rj_e, p), p),
                p,
            )
            r_ab = fp2_add(r_ab, term_v, p)
        expected_a00 = fp2_mul(
            fp2_pow(fp2_neg(lam, p), m, p),
            fp2_mul(
                fp2_pow(c0, m * A * r, p),
                fp2_mul(fp2_pow(v_sc, d_wt, p), r_ab, p),
                p,
            ),
            p,
        )
        check(a00 == expected_a00, "exact A_0(0) formula mismatch")

        # Kuroda univariate directional root multiplicities
        mult_y = univariate_root_ord_Y(P_N, r, s, a_sc, b_sc, p)
        p_vpr = 1
        for _ in range(vp_int(r, p)):
            p_vpr *= p
        check(mult_y == m * p_vpr, "univariate Y-multiplicity mismatch")

        P_eval = bivar_eval(P, f, g, p)
        check(bool(P_eval), "P(f,g) == 0")
        deg_P, _ = poly_deg_and_lead(P_eval, w)

        m_used = mult_y if use_univar_mult else m_div
        coeff_shift = (r + s - 1) if false_overclaim else (r + s)
        rhs1 = weight_add(
            weight_mul_int(N - coeff_shift * m_used, delta),
            weight_mul_int(m_used, D),
        )
        rhs2 = weight_mul_int(
            m_used,
            weight_add(weight_mul_int(r * s - r - s, delta), D),
        )
        if m_div == 0:
            check(deg_P == rhs1, "m=0 equality failed")
        check(deg_P == rhs1, "Theorem A.1 sharp witness equality failed")
        check(rhs1 >= rhs2, "Theorem A.1 bound (1b) violated")
        verified += 1

    # Imperfect base field K = F_p(v) witness: simulate K[x,y] inside F_p[v,x,y]
    # where v has weight 0 (scalar in K = F_p(v)), f = v*x^p + y, g = x^2 (for p=3,5)
    for p in (2, 3, 5):
        r_imp = p
        s_imp = 3 if p == 2 else 2
        # Variables (v, x, y) with weights (0, 1, 1): v is non-p-th-power scalar in F_p(v)
        w_imp = ((0,), (1,), (1,))
        v_var = poly_var(0, p, 3)
        x_var = poly_var(1, p, 3)
        y_var = poly_var(2, p, 3)
        # f = v * x^p + y, g = v^2 * x^s, C_scaled = v^s * Y^p - v^{2p} * X^s
        f_imp = poly_add(poly_mul(v_var, poly_pow(x_var, r_imp, p, 3), p), y_var, p)
        g_imp = poly_mul(poly_pow(v_var, 2, p, 3), poly_pow(x_var, s_imp, p, 3), p)
        # P_scaled(f,g) = v^s * g^p - v^{2p} * f^s (m = 1, N = p*s)
        t1 = poly_mul(poly_pow(v_var, s_imp, p, 3), poly_pow(g_imp, r_imp, p, 3), p)
        t2 = poly_mul(poly_pow(v_var, 2 * r_imp, p, 3), poly_pow(f_imp, s_imp, p, 3), p)
        val_imp = poly_sub(t1, t2, p)
        check(bool(val_imp), "imperfect P(f,g) == 0")
        deg_val, _ = poly_deg_and_lead(val_imp, w_imp)
        # D in (x,y) variables: df^dg = d(v*x^p + y) ^ d(v^2*x^s) = -s*v^2*x^{s-1} dx^dy
        # so D = (s - 1) + 1 + 1 = s + 1; delta = 1; N = p*s; m = 1
        # Bound: (p*s - p - s)*1 + 1*(s + 1) = p*s - p + 1
        bound_imp = (r_imp * s_imp - r_imp + 1,)
        check(deg_val == bound_imp, "imperfect K=F_p(v) sharp cusp bound mismatch")
        # Confirm A_0(0) exponent of v is NOT divisible by p when h=1, q=p^2:
        # Here lambda = v^{2p - s}, A_0(0) ~ (-lambda)^1 * c0^{A*p} has v-degree not a q-multiple
        check((2 * r_imp - s_imp) % p != 0, "v-exponent unexpectedly divisible by p")
        verified += 1

    return verified


# --- Suite 2: Lemma A.4 dual-basis rational top-degree Cartier trace ---

def run_suite_a4_cartier(
    flip_bezout=False,
    wrong_res=False,
    wrong_shift=False,
    omit_root=False,
    naive_denom=False,
):
    # Explicit rational cusp 3-forms omega = S_0^{q-1} u^j Q(S_0,u)^h z^{q-1} dS_0^du^dz
    # tested across p in {2,3,5,7}, e in {1,2}, including p|r, p|s, p|m, and F_{p^2} scalars!
    cases = [
        # (p, e, r, s, m, a_sc, b_sc, w)
        (2, 1, 2, 3, 1, (1, 1), (1, 0), ((1,), (1,), (1,))),
        (2, 2, 2, 3, 2, (1, 0), (1, 1), ((2,), (1,), (1,))),
        (2, 2, 3, 2, 2, (1, 1), (1, 0), ((1,), (1,), (2,))),
        (3, 1, 3, 2, 2, (1, 1), (2, 0), ((1,), (1,), (1,))),
        (3, 2, 3, 2, 3, (2, 0), (1, 0), ((1,), (2,), (1,))),
        (3, 2, 2, 3, 3, (1, 0), (2, 0), ((1,), (1,), (1,))),
        (5, 1, 5, 2, 2, (2, 1), (3, 0), ((1,), (1,), (1,))),
        (5, 1, 2, 5, 3, (1, 1), (2, 0), ((2,), (1,), (1,))),
        (5, 2, 2, 3, 5, (2, 0), (1, 0), ((1,), (1,), (1,))),
        (7, 1, 7, 2, 1, (3, 1), (2, 0), ((1,), (1,), (1,))),
        (7, 1, 2, 7, 2, (1, 1), (4, 0), ((1,), (2,), (1,))),
    ]
    checked = 0
    for p, e, r, s, m, a_sc, b_sc, w in cases:
        q = 1
        for _ in range(e):
            q *= p
        check(q > m and m > 0, "invalid q, m in Cartier suite")
        h = (q - 1) // m
        j = (q - 1) - m * h

        x = poly_var(0, p, 3)
        y = poly_var(1, p, 3)
        z = poly_var(2, p, 3)

        # Choose f, g in F_{p^2}[x,y] so z_0 = z is complementary coordinate
        if r % p == 0:
            # f = a_sc * x^r + y, g = b_sc * x^s (df^dg = -s*b_sc*x^{s-1} dx^dy != 0 since gcd(r,s)=1 => p nmid s)
            f = poly_add(poly_scale(poly_pow(x, r, p, 3), a_sc, p), y, p)
            g = poly_scale(poly_pow(x, s, p, 3), b_sc, p)
        else:
            # p nmid r: f = a_sc * x^r, g = b_sc * (x^s + y) (with nontrivial binomial denominator g!)
            f = poly_scale(poly_pow(x, r, p, 3), a_sc, p)
            g = poly_scale(poly_add(poly_pow(x, s, p, 3), y, p), b_sc, p)

        # C = Y^r - lam * X^s, P = C^m (N = r*s*m)
        lam = fp2_mul(fp2_pow(b_sc, r, p), fp2_inv(fp2_pow(a_sc, s, p), p), p)
        c0 = fp2_inv(lam, p)
        C_pol = {(0, r): (1 % p, 0), (s, 0): fp2_neg(lam, p)}
        P = poly_const((1 % p, 0), 2)
        for _ in range(m):
            P = poly_mul(P, C_pol, p)
        N = r * s * m

        A, B = bezout_toric(r, s, flip_sign=flip_bezout)
        Q = build_toric_Q(P, N, r, s, c0, A, B, p)
        _, a00 = ord_toric_boundary(Q)

        # 1) Toric Cartier extraction in (S_0, u, z) basis:
        # Coeff of dS_0^du^dz is S^{q-1} * U^j * Q(S, U)^h * z^{q-1}.
        # z^{q-1} dz maps to z^0 dz = dz; extract (S, U) exponents == q-1 (mod q).
        Q_pow = poly_const((1 % p, 0), 2)
        for _ in range(h):
            Q_pow = poly_mul(Q_pow, Q, p)
        toric_in_3d = {}
        for (es, eu), val in Q_pow.items():
            toric_in_3d[(es + q - 1, eu + j, q - 1)] = val
        B_q = cartier_poly_3d(
            toric_in_3d,
            p,
            e,
            wrong_res=wrong_res,
            wrong_shift=wrong_shift,
            omit_root=omit_root,
        )
        check(bool(B_q), "B_q unexpectedly zero")
        bq_const = B_q.get((0, 0, 0), (0, 0))
        check(fp2_pow(bq_const, q, p) == fp2_pow(a00, h, p), "B_q(0,0)^q != A_0(0)^h")

        # Express B_q(S_0, u) * dS_0^du^dz in source (x,y,z) as Num_toric / g^D_toric dx^dy^dz:
        # S_0 = f^A / g^B, u = (f^s - c0*g^r) / g^r, dS_0^du^dz = (f^{A+s-1} / g^{B+r+1}) c12 dx^dy^dz
        c12, _, _ = diff2_wedge(f, g, p)
        check(bool(c12), "c12 == 0 in Cartier suite")
        u_num = poly_sub(poly_pow(f, s, p, 3), poly_scale(poly_pow(g, r, p, 3), c0, p), p)

        max_bs = max(k[0] for k in B_q)
        max_bu = max(k[1] for k in B_q)
        D_tor = max_bs * B + max_bu * r + B + r + 1
        tor_num_acc = {}
        for (bs, bu, bz), bcoeff in B_q.items():
            check(bz == 0, "B_q depended on z")
            g_pad = D_tor - (bs * B + bu * r + B + r + 1)
            term = poly_scale(
                poly_mul(
                    poly_pow(f, bs * A + A + s - 1, p, 3),
                    poly_mul(
                        poly_pow(u_num, bu, p, 3),
                        poly_mul(poly_pow(g, g_pad, p, 3), c12, p),
                        p,
                    ),
                    p,
                ),
                bcoeff,
                p,
            )
            tor_num_acc = poly_add(tor_num_acc, term, p)

        # 2) Direct source-coordinate (x,y,z) rational Cartier extraction:
        # omega = [ f^{A*(q + h*N) + s - 1} * u_num^j * P(f,g)^h * z^{q-1} * c12 ] / g^{E_g} dx^dy^dz
        P_fg = bivar_eval(P, f, g, p)
        E_g = B * (q + h * N) + (j + 1) * r + 1
        K_g = (E_g + q - 1) // q
        pad_g = 1 if (naive_denom and K_g * q > E_g) else (K_g * q - E_g)

        omega_poly_num = poly_mul(
            poly_pow(f, A * (q + h * N) + s - 1, p, 3),
            poly_mul(
                poly_pow(u_num, j, p, 3),
                poly_mul(
                    poly_pow(P_fg, h, p, 3),
                    poly_mul(
                        poly_pow(g, pad_g, p, 3),
                        poly_mul({(0, 0, q - 1): (1 % p, 0)}, c12, p),
                        p,
                    ),
                    p,
                ),
                p,
            ),
            p,
        )
        src_tq_num = cartier_poly_3d(
            omega_poly_num,
            p,
            e,
            wrong_res=wrong_res,
            wrong_shift=wrong_shift,
            omit_root=omit_root,
        )
        check(bool(src_tq_num), "source T_q numerator vanished")

        # Cross-multiply rational equality: src_tq_num / g^{K_g} == tor_num_acc / g^{D_tor}
        if K_g >= D_tor:
            lhs = src_tq_num
            rhs = poly_mul(tor_num_acc, poly_pow(g, K_g - D_tor, p, 3), p)
        else:
            lhs = poly_mul(src_tq_num, poly_pow(g, D_tor - K_g, p, 3), p)
            rhs = tor_num_acc
        check(lhs == rhs, "Dual-basis Cartier trace mismatch: T_q^{src} != T_q^{toric}")

        # Verify valuation contraction q * nu(T_q omega) >= nu(omega), where nu = -deg
        # deg(omega) = deg(omega_poly_num) - pad_g*deg(g) - E_g*deg(g) + w_x + w_y + w_z?
        # Using cleared denominator g^{K_g*q} (when not naive_denom):
        if not naive_denom:
            w_sum = weight_add(weight_add(w[0], w[1]), w[2])
            deg_g, _ = poly_deg_and_lead(g, w)
            deg_om_num, _ = poly_deg_and_lead(omega_poly_num, w)
            deg_tq_num, _ = poly_deg_and_lead(src_tq_num, w)
            # nu(omega) = K_g*q*deg(g) - deg_om_num - w_sum
            # q*nu(T_q omega) = q*(K_g*deg(g) - deg_tq_num - w_sum)
            nu_omega = weight_sub(
                weight_mul_int(K_g * q, deg_g),
                weight_add(deg_om_num, w_sum),
            )
            q_nu_tq = weight_mul_int(
                q,
                weight_sub(
                    weight_mul_int(K_g, deg_g),
                    weight_add(deg_tq_num, w_sum),
                ),
            )
            check(q_nu_tq >= nu_omega, "Inequality (5) q*nu(T_q omega) >= nu(omega) failed")

            # Also check nu(B_q(S_0, u)) == 0: deg(tor_num_acc) - D_tor*deg(g) == deg(dS_0^du^dz coeff)
            deg_tor_num, _ = poly_deg_and_lead(tor_num_acc, w)
            deg_f, _ = poly_deg_and_lead(f, w)
            deg_c12, _ = poly_deg_and_lead(c12, w)
            # deg(B_q(S_0,u) * V_coeff) = deg(tor_num_acc) - D_tor * deg_g
            # deg(V_coeff) = (A+s-1)*deg_f - (B+r+1)*deg_g + deg_c12
            lhs_bq = weight_add(
                deg_tor_num,
                weight_mul_int(B + r + 1, deg_g),
            )
            rhs_bq = weight_add(
                weight_mul_int(D_tor, deg_g),
                weight_add(weight_mul_int(A + s - 1, deg_f), deg_c12),
            )
            check(lhs_bq == rhs_bq, "nu(B_q(S_0, u)) != 0")

        checked += 1
    return checked


# --- Suite 3: Section 2 convex-hull weight reduction (Span_Q(w) vs Q^3) ---

def collect_layer_diffs(poly3, w):
    _, lead = poly_deg_and_lead(poly3, w)
    top_w = weight_dot(next(iter(lead.keys())), w)
    diffs = []
    for k in poly3:
        wk = weight_dot(k, w)
        if wk != top_w:
            d = weight_sub(top_w, wk)
            check(d > (0,) * len(top_w), "non-positive top-vs-lower diff")
            diffs.append(d)
    return diffs


def project_weights_convex_hull(w, strict_diffs_in_value_space, split_on_q3=False):
    # w is tuple of 3 weight vectors in Z^dim_lex (representing elements of Span_Q(w_1,w_2,w_3)).
    # In exact rational arithmetic, find integer functional l on Span_Q(w) strictly positive on S.
    if split_on_q3:
        # BUGGY negative control: ignore linear relation w_1 == w_2 and assign distinct free Z^3 weights!
        return ((3,), (5,), (1,))

    dim = len(w[0])
    # All vectors in S = list(w) + strict_diffs_in_value_space live in Q^dim with lex-positivity!
    S = list(w) + list(strict_diffs_in_value_space)
    for vec in S:
        check(vec > (0,) * dim, "S contains non-positive vector in Gamma")

    # Construct rational functional q_func = (M^{dim-1}, M^{dim-2}, ..., 1) with M > max |coord|
    # (equivalent to rational point near minimum-norm separator of finite lex-positive polytope)
    # AND verify exact separating-hyperplane certificate <q_func, v> > 0 for every v in S!
    max_abs = 1
    for vec in S:
        for c in vec:
            if abs(c) > max_abs:
                max_abs = abs(c)
    base_m = 2 * max_abs + 3
    q_func = []
    for idx in range(dim):
        p_m = 1
        for _ in range(dim - 1 - idx):
            p_m *= base_m
        q_func.append((p_m, 1))

    # Verify strict positivity on every difference vector in S (0 not in conv(S))
    for vec in S:
        dot = (0, 1)
        for idx in range(dim):
            dot = q_add(dot, q_mul(q_func[idx], (vec[idx], 1)))
        check(q_gt(dot, (0, 1)), "convex-hull separator failed strict positivity")

    # Evaluate w'_i = l(w_i) in Z_{>0}
    w_proj = []
    for wi in w:
        val = (0, 1)
        for idx in range(dim):
            val = q_add(val, q_mul(q_func[idx], (wi[idx], 1)))
        check(val[1] == 1 and val[0] > 0, "projected weight not positive integer")
        w_proj.append((val[0],))
    return tuple(w_proj)


def run_suite_weight_reduction(split_on_q3=False):
    p = 5
    x1 = poly_var(0, p, 3)
    x2 = poly_var(1, p, 3)
    x3 = poly_var(2, p, 3)

    # Case A: Tied non-Archimedean weight w = ((1,0), (1,0), (0,1)) in Z^2_lex
    # H = x1 + x2 has TWO equal-weight monomials! x3 has infinitesimal weight (0,1) << (1,0).
    w_tied = ((1, 0), (1, 0), (0, 1))
    H_tied = poly_add(x1, x2, p)
    r, s, m = 5, 2, 1
    # f = (x1 + x2)^5 + x3^7 (note deg((x1+x2)^5) = (5,0) > deg(x3^7) = (0,7) in Z^2_lex!)
    # g = (x1 + x2)^2 + x1 * x3^4 (deg = (2,0) > (1,4)!)
    f_t = poly_add(poly_pow(H_tied, r, p, 3), poly_pow(x3, 7, p, 3), p)
    g_t = poly_add(
        poly_pow(H_tied, s, p, 3),
        poly_mul(x1, poly_pow(x3, 4, p, 3), p),
        p,
    )
    P_t = {(0, r): (1, 0), (s, 0): (4, 0)}  # Y^5 - X^2
    P_eval_t = bivar_eval(P_t, f_t, g_t, p)

    # Collect finite strict difference set S in Span_Q(w_1, w_2, w_3)
    S_diffs = []
    for pol in (H_tied, f_t, g_t, P_eval_t):
        S_diffs.extend(collect_layer_diffs(pol, w_tied))
    D_tied, _, comps_t = diff2_deg_and_comp(f_t, g_t, w_tied, p)
    for idx_pair, cij in zip(((0, 1), (0, 2), (1, 2)), comps_t):
        bw = weight_add(w_tied[idx_pair[0]], w_tied[idx_pair[1]])
        for k in cij:
            wt_k = weight_add(weight_dot(k, w_tied), bw)
            if wt_k != D_tied:
                S_diffs.append(weight_sub(D_tied, wt_k))

    w_int = project_weights_convex_hull(w_tied, S_diffs, split_on_q3=split_on_q3)

    # Verify equal-weight ties in H_tied, f_t*, g_t* are 100% preserved!
    _, h_lead_orig = poly_deg_and_lead(H_tied, w_tied)
    delta_int, h_lead_proj = poly_deg_and_lead(H_tied, w_int)
    check(h_lead_proj == h_lead_orig, "Equal-weight monomials of H split after projection!")

    _, f_lead_orig = poly_deg_and_lead(f_t, w_tied)
    _, f_lead_proj = poly_deg_and_lead(f_t, w_int)
    check(f_lead_proj == f_lead_orig, "f* changed after weight projection!")

    _, g_lead_orig = poly_deg_and_lead(g_t, w_tied)
    _, g_lead_proj = poly_deg_and_lead(g_t, w_int)
    check(g_lead_proj == g_lead_orig, "g* changed after weight projection!")

    _, p_lead_orig = poly_deg_and_lead(P_eval_t, w_tied)
    deg_p_int, p_lead_proj = poly_deg_and_lead(P_eval_t, w_int)
    check(p_lead_proj == p_lead_orig, "P(f,g)* changed after weight projection!")

    D_int, _, _ = diff2_deg_and_comp(f_t, g_t, w_int, p)
    N = r * s * m
    rhs_int = weight_add(
        weight_mul_int(N - (r + s) * m, delta_int),
        weight_mul_int(m, D_int),
    )
    check(deg_p_int >= rhs_int, "Projected integer-weight Theorem A.1 failed")

    # Case B: Independent 3D lex weight ((1,1,0),(1,0,1),(1,0,0))
    w_lex = ((1, 1, 0), (1, 0, 1), (1, 0, 0))
    f_l = poly_add(poly_pow(x1, 3, p, 3), poly_pow(x2, 3, p, 3), p)
    g_l = poly_add(poly_pow(x1, 2, p, 3), x3, p)
    P_l = {(0, 3): (1, 0), (2, 0): (4, 0)}
    P_eval_l = bivar_eval(P_l, f_l, g_l, p)
    S_l = []
    for pol in (x1, f_l, g_l, P_eval_l):
        S_l.extend(collect_layer_diffs(pol, w_lex))
    D_lex, _, comps_l = diff2_deg_and_comp(f_l, g_l, w_lex, p)
    for idx_pair, cij in zip(((0, 1), (0, 2), (1, 2)), comps_l):
        bw = weight_add(w_lex[idx_pair[0]], w_lex[idx_pair[1]])
        for k in cij:
            wt_k = weight_add(weight_dot(k, w_lex), bw)
            if wt_k != D_lex:
                S_l.append(weight_sub(D_lex, wt_k))
    w_lex_int = project_weights_convex_hull(w_lex, S_l, split_on_q3=False)
    _, fl_orig = poly_deg_and_lead(f_l, w_lex)
    _, fl_proj = poly_deg_and_lead(f_l, w_lex_int)
    check(fl_orig == fl_proj, "3D lex tie-break between x1^3 and x2^3 collapsed!")
    return 2


# --- Suite 4: Characteristic-5 generalized Nagata sigma_k & F_{h,c} ---

def poly_z(coeffs, p):
    # coeffs is dict[deg_z, int] -> 3-var poly in z (var 2)
    out = {}
    for dz, c in coeffs.items():
        c_mod = c % p
        if c_mod != 0:
            out[(0, 0, dz)] = (c_mod, 0)
    return out


def build_F_hc(h_pol, c_pol, p=5, wrong_shear=False, drop_c_sq=False):
    x = poly_var(0, p, 3)
    y = poly_var(1, p, 3)
    z = poly_var(2, p, 3)
    # Delta = h*x + y^2, u = c*Delta
    delta_pol = poly_add(poly_mul(h_pol, x, p), poly_pow(y, 2, p, 3), p)
    u_pol = poly_mul(c_pol, delta_pol, p)
    shear_c = (4 % p, 0) if wrong_shear else (3 % p, 0)  # -1 vs -2 mod 5
    term_yu = poly_scale(poly_mul(y, u_pol, p), shear_c, p)
    if drop_c_sq:
        # Buggy: -h * c * Delta^2 instead of -h * u^2 = -h * c^2 * Delta^2
        term_hu2 = poly_scale(
            poly_mul(h_pol, poly_mul(c_pol, poly_pow(delta_pol, 2, p, 3), p), p),
            (4 % p, 0),
            p,
        )
    else:
        term_hu2 = poly_scale(poly_mul(h_pol, poly_pow(u_pol, 2, p, 3), p), (4 % p, 0), p)
    f1 = poly_add(x, poly_add(term_yu, term_hu2, p), p)
    f2 = poly_add(y, poly_mul(h_pol, u_pol, p), p)
    f3 = z
    return (f1, f2, f3), delta_pol


def compose_3d(G, F, p=5):
    # Evaluate G(F(x,y,z)): replace (x,y,z) in each G_m by (F_1, F_2, F_3)
    f1, f2, f3 = F
    max_x = max((max((k[0] for k in gm), default=0) for gm in G), default=0)
    max_y = max((max((k[1] for k in gm), default=0) for gm in G), default=0)
    max_z = max((max((k[2] for k in gm), default=0) for gm in G), default=0)
    p1 = [poly_const((1, 0), 3)]
    for _ in range(max_x):
        p1.append(poly_mul(p1[-1], f1, p))
    p2 = [poly_const((1, 0), 3)]
    for _ in range(max_y):
        p2.append(poly_mul(p2[-1], f2, p))
    p3 = [poly_const((1, 0), 3)]
    for _ in range(max_z):
        p3.append(poly_mul(p3[-1], f3, p))

    out = []
    for gm in G:
        acc = {}
        for (ix, iy, iz), c in gm.items():
            term = poly_scale(
                poly_mul(p1[ix], poly_mul(p2[iy], p3[iz], p), p),
                c,
                p,
            )
            acc = poly_add(acc, term, p)
        out.append(acc)
    return tuple(out)


def jacobian_det_3d(F, p=5):
    # det d(f1,f2,f3)/d(x,y,z) in F_p[x,y,z]
    J = [[poly_deriv(F[r_i], c_i, p) for c_i in range(3)] for r_i in range(3)]
    m0 = poly_sub(poly_mul(J[1][1], J[2][2], p), poly_mul(J[1][2], J[2][1], p), p)
    m1 = poly_sub(poly_mul(J[1][0], J[2][2], p), poly_mul(J[1][2], J[2][0], p), p)
    m2 = poly_sub(poly_mul(J[1][0], J[2][1], p), poly_mul(J[1][1], J[2][0], p), p)
    t0 = poly_mul(J[0][0], m0, p)
    t1 = poly_mul(J[0][1], m1, p)
    t2 = poly_mul(J[0][2], m2, p)
    return poly_add(poly_sub(t0, t1, p), t2, p)


def in_nonneg_semigroup_2d(target, v1, v2, use_rational_cone=False):
    # Solve target = i*v1 + j*v2
    det = v1[0] * v2[1] - v1[1] * v2[0]
    check(det != 0, "v1, v2 parallel in semigroup test")
    num_i = target[0] * v2[1] - target[1] * v2[0]
    num_j = v1[0] * target[1] - v1[1] * target[0]
    if det < 0:
        det = -det
        num_i = -num_i
        num_j = -num_j
    if use_rational_cone:
        return num_i >= 0 and num_j >= 0
    return (num_i >= 0) and (num_j >= 0) and (num_i % det == 0) and (num_j % det == 0)


def run_suite_char5_nagata(
    wrong_shear=False,
    drop_c_sq=False,
    mod5_det_bug=False,
    use_rational_cone=False,
    drop_lex_tiebreak=False,
    omit_su3p_div=False,
):
    p = 5
    if drop_lex_tiebreak:
        w_fix = ((1,), (1,), (1,))
    else:
        w_fix = ((1, 1, 0), (1, 0, 1), (1, 0, 0))

    id_map = (poly_var(0, p, 3), poly_var(1, p, 3), poly_var(2, p, 3))

    # Build family specs: all sigma_k for k = 1..10 (incl. k=5, 10!) plus general (h(z), c(z))
    specs = []
    for k in range(1, 11):
        specs.append(({k: 1}, {0: 1}))
    specs.extend([
        ({1: 2, 0: 3}, {0: 4}),
        ({2: 3, 1: 1, 0: 4}, {1: 2, 0: 1}),
        ({3: 4, 0: 2}, {2: 3, 1: 4, 0: 1}),
        ({5: 2, 2: 3, 0: 4}, {0: 3}),
        ({5: 3, 1: 2, 0: 1}, {5: 4, 1: 1, 0: 2}),
        ({6: 2, 3: 1}, {2: 2, 0: 3}),
    ])

    perms6 = [
        (0, 1, 2),
        (0, 2, 1),
        (1, 0, 2),
        (1, 2, 0),
        (2, 0, 1),
        (2, 1, 0),
    ]

    tested = 0
    for h_dict, c_dict in specs:
        n = max(h_dict.keys())
        d = max(c_dict.keys())
        alpha = h_dict[n] % p
        beta = c_dict[d] % p
        h_pol = poly_z(h_dict, p)
        c_pol = poly_z(c_dict, p)
        neg_c_pol = poly_scale(c_pol, (4, 0), p)

        F, delta_pol = build_F_hc(
            h_pol,
            c_pol,
            p=p,
            wrong_shear=wrong_shear,
            drop_c_sq=drop_c_sq,
        )
        F_inv, _ = build_F_hc(
            h_pol,
            neg_c_pol,
            p=p,
            wrong_shear=wrong_shear,
            drop_c_sq=drop_c_sq,
        )

        # 1) Delta-invariance & two-sided polynomial inverse & additive group law
        delta_after = compose_3d((delta_pol,), F, p=p)[0]
        check(delta_after == delta_pol, "F_{h,c}(Delta) != Delta")
        check(compose_3d(F, F_inv, p=p) == id_map, "F o F_inv != id")
        check(compose_3d(F_inv, F, p=p) == id_map, "F_inv o F != id")

        if n <= 5 and d <= 2:
            c2_pol = poly_z({1: 1, 0: 2}, p)
            F2, _ = build_F_hc(h_pol, c2_pol, p=p, wrong_shear=wrong_shear, drop_c_sq=drop_c_sq)
            F12, _ = build_F_hc(
                h_pol,
                poly_add(c_pol, c2_pol, p),
                p=p,
                wrong_shear=wrong_shear,
                drop_c_sq=drop_c_sq,
            )
            check(compose_3d(F2, F, p=p) == F12, "Group law F_{h,c+c'} failed")

        # 2) Jacobian == 1 and (df1 ^ df2)_{dx^dy} == 1 (even when 5 | n!)
        j_det = jacobian_det_3d(F, p=p)
        check(j_det == poly_const((1, 0), 3), "J(F_{h,c}) != 1")
        c12, c13, c23 = diff2_wedge(F[0], F[1], p)
        check(c12 == poly_const((1, 0), 3), "(df1 ^ df2)_{dx^dy} != 1")
        if h_dict == {5: 1} and c_dict == {0: 1}:
            check(not poly_deriv(F[0], 2, p) and not poly_deriv(F[1], 2, p), "d_z sigma_5 != 0")
            check(not c13 and not c23, "df1^df2 != dx^dy for sigma_5")

        # 3) Leading monomials under fixed lex weight
        d1, l1 = poly_deg_and_lead(F[0], w_fix)
        d2, l2 = poly_deg_and_lead(F[1], w_fix)
        d3, l3 = poly_deg_and_lead(F[2], w_fix)
        exp1 = {(2, 0, 3 * n + 2 * d): (((-pow(alpha, 3, p) * pow(beta, 2, p)) % p), 0)}
        exp2 = {(1, 0, 2 * n + d): (((pow(alpha, 2, p) * beta) % p), 0)}
        exp3 = {(0, 0, 1): (1, 0)}
        check(l1 == exp1 and l2 == exp2 and l3 == exp3, "Formula (7) leading monomial mismatch")
        if not drop_lex_tiebreak:
            deg_sum = weight_add(weight_add(d1, d2), d3)
            check(deg_sum == (5 * n + 3 * d + 4, 3, 0), "deg F formula mismatch")
            check(deg_sum > (3, 1, 1), "deg F <= |w|")

        # 4) Integer lattice determinants & monomial algebraic independence (esp. 5 | n!)
        vecs = [(2, 3 * n + 2 * d), (1, 2 * n + d), (0, 1)]
        det_ab = vecs[0][0] * vecs[1][1] - vecs[0][1] * vecs[1][0]
        det_ac = vecs[0][0] * vecs[2][1] - vecs[0][1] * vecs[2][0]
        det_bc = vecs[1][0] * vecs[2][1] - vecs[1][1] * vecs[2][0]
        if mod5_det_bug:
            det_ab = det_ab % p
        check(det_ab == n and det_ab != 0, "det(A, B) == 0 (false algebraic dependence!)")
        check(det_ac == 2 and det_bc == 1, "det(A,C0) or det(B,C0) wrong")

        # Explicit monomial injectivity test on (f1*)^i * (f2*)^j for 0 <= i, j <= 6
        seen_exps = set()
        for i_e in range(7):
            for j_e in range(7):
                m_exp = (2 * i_e + j_e, (3 * n + 2 * d) * i_e + (2 * n + d) * j_e)
                check(m_exp not in seen_exps, "f1*, f2* algebraically dependent!")
                seen_exps.add(m_exp)

        # 5) All 6 permutations: semigroup, elementary, standard SU, and weak SU exclusions
        leads_list = [l1, l2, l3]
        degs_list = [d1, d2, d3]
        for p_idx in perms6:
            u_v, v_v, w_v = vecs[p_idx[0]], vecs[p_idx[1]], vecs[p_idx[2]]
            u_d, v_d, w_d = degs_list[p_idx[0]], degs_list[p_idx[1]], degs_list[p_idx[2]]
            # Elementary exclusion: u_v not in N*v_v + N*w_v
            check(
                not in_nonneg_semigroup_2d(u_v, v_v, w_v, use_rational_cone=use_rational_cone),
                "Elementary reduction unexpectedly permitted!",
            )

            # Standard SU exclusion: G2* ~ V*, G1* candidate exponents in {u_v, w_v, 2*w_v}
            # SU3 requires 2 * exp(G1*) == s_odd * v_v for some odd s_odd >= 3 (in particular parallel!)
            for cand_g1 in (u_v, w_v, (2 * w_v[0], 2 * w_v[1])):
                cross = cand_g1[0] * v_v[1] - cand_g1[1] * v_v[0]
                check(cross != 0, "Standard SU3 parallel candidate found!")

            # Weak SU exclusion across Branches 1 & 2:
            # Branch 1 (G2* ~ V*): any dependent G1* from {U*} U {i*V* + j*W*} must have j=0 => G1* in K[G2*]
            for i_e in range(5):
                for j_e in range(5):
                    cand_v = (i_e * v_v[0] + j_e * w_v[0], i_e * v_v[1] + j_e * w_v[1])
                    if cand_v[0] * v_v[1] - cand_v[1] * v_v[0] == 0:
                        check(j_e == 0, "Branch 1 dependent term with j > 0!")

            # Branch 2 (G2* ~ (W*)^l, l >= 1 with l*deg(W) > deg(V), G1* ~ (W*)^v):
            # Test exponent grid 1 <= l, v <= 20 (covering 5|l, 5|v, 5|gcd(l,v))
            for l_exp in range(1, 21):
                if weight_mul_int(l_exp, w_d) <= v_d:
                    continue
                for v_exp in range(1, 21):
                    su3p_ok = (v_exp > l_exp) and (True if omit_su3p_div else (v_exp % l_exp != 0))
                    if not su3p_ok:
                        continue
                    # Check if G1* in K[G2*] leaked through (catches NC15 omit_su3p_div at l=1,v=2 where W* in K[G2*]!)
                    if v_exp % l_exp == 0:
                        fail("Weak SU3' violation: G_1* lies in K[G_2*]!")
                    b0 = math.gcd(l_exp, v_exp)
                    r_p = v_exp // b0
                    s_p = l_exp // b0
                    check(r_p >= 2 and s_p >= 2, "r', s' < 2 in Weak SU Branch 2")
                    delta_p = weight_mul_int(b0, w_d)
                    # Minimum possible D' under w_fix is w_y + w_z = (2, 0, 1) > (0,0,0)
                    min_Dp = (2, 0, 1) if not drop_lex_tiebreak else (2,)
                    lower_R = weight_add(
                        weight_mul_int(r_p * s_p - r_p - s_p, delta_p),
                        min_Dp,
                    )
                    check(lower_R > w_d, "Weak SU Branch 2 Theorem A.1 contradiction failed!")

            # Explicit polynomial realization of Weak SU Branch 2 at (l, v) = (5, 15) fails? No, 5|15;
            # take (l, v) = (10, 15) (where 5 | b0 = 5, r'=3, s'=2!) when W = f3 = z and n <= 2
            if n <= 2 and d <= 1 and p_idx == (0, 1, 2) and not drop_lex_tiebreak:
                U_pol, V_pol, W_pol = F[0], F[1], F[2]
                l_w, v_w = 10, 15  # 10*deg(z) = (10,0,0) > deg(f2) = (2n+d+1,1,0) since 2n+d+1 <= 6!
                G1 = poly_add(U_pol, poly_pow(W_pol, v_w, p, 3), p)
                G2 = poly_add(V_pol, poly_pow(W_pol, l_w, p, 3), p)
                Dp_real, _, _ = diff2_deg_and_comp(G1, G2, w_fix, p)
                check(Dp_real >= (2, 0, 1), "Realized D' < (2,0,1)")
                # Smallest cusp cancellation R = G1^2 - G2^3 (m'=1, b0=5, r'=3, s'=2)
                R_eval = poly_sub(poly_pow(G1, 2, p, 3), poly_pow(G2, 3, p, 3), p)
                deg_R, _ = poly_deg_and_lead(R_eval, w_fix)
                bound_R = weight_add(weight_mul_int(5, w_d), Dp_real)
                check(deg_R >= bound_R and deg_R > w_d, "Explicit (l,v)=(10,15) weak-SU check failed")

        tested += 1
    return tested


# --- Suite 5: Char-3 char3_counterexample tame counterexample, n=0 tame boundary & dual_final interface ---

def run_suite_boundaries_and_interface(claim_n0_wild=False):
    # 1) char3_counterexample in characteristic 3: A1 = x^18 + x^9 + y, B1 = x^12 + z, U1 = A1^2 - B1^3
    p3 = 3
    x3 = poly_var(0, p3, 3)
    y3 = poly_var(1, p3, 3)
    z3 = poly_var(2, p3, 3)
    A1 = poly_add(poly_pow(x3, 18, p3, 3), poly_add(poly_pow(x3, 9, p3, 3), y3, p3), p3)
    B1 = poly_add(poly_pow(x3, 12, p3, 3), z3, p3)
    U1 = poly_sub(poly_pow(A1, 2, p3, 3), poly_pow(B1, 3, p3, 3), p3)
    w_tot = ((1,), (1,), (1,))
    deg_u1, _ = poly_deg_and_lead(U1, w_tot)
    check(deg_u1 == (27,), "char3_counterexample deg(U1) != 27 in char 3")
    tame_char3_ex = (poly_add(x3, U1, p3), A1, B1)
    check(jacobian_det_3d(tame_char3_ex, p=p3) == poly_const((1, 0), 3), "char3_counterexample J != 1")
    reduced_x = poly_sub(tame_char3_ex[0], poly_sub(poly_pow(tame_char3_ex[1], 2, p3, 3), poly_pow(tame_char3_ex[2], 3, p3, 3), p3), p3)
    deg_red, _ = poly_deg_and_lead(reduced_x, w_tot)
    check(reduced_x == x3 and deg_red == (1,), "char3_counterexample reduction to deg 1 failed")
    # Confirm d_Y(X^2 - Y^3) == 0 mod 3
    cusp_23 = {(2, 0): (1, 0), (0, 3): (2, 0)}
    check(not poly_deriv(cusp_23, 1, p3), "d_Y(X^2 - Y^3) != 0 in char 3")

    # 2) Boundary c = 0 is identity; boundary deg_z(h) = 0 (h = alpha in F_5^*) is tame!
    p5 = 5
    id5 = (poly_var(0, p5, 3), poly_var(1, p5, 3), poly_var(2, p5, 3))
    F_c0, _ = build_F_hc(poly_z({5: 1}, p5), poly_const((0, 0), 3), p=p5)
    check(F_c0 == id5, "F_{h,0} != id")

    # Explicit tame decomposition for n=0: h = 2, c = z + 1 in F_5[z]
    # T1(x,y,z) = (2*x + y^2, y, z) [affine scale + elementary shear]
    # T2(X,Y,Z) = (X, Y + 2*c(Z)*X, Z) [elementary shear]
    # T1^{-1}(X,Y,Z) = (3*(X - Y^2), Y, Z)
    h_const = poly_z({0: 2}, p5)
    c_lin = poly_z({1: 1, 0: 1}, p5)
    F_n0, _ = build_F_hc(h_const, c_lin, p=p5)
    x5, y5, z5 = id5
    T1 = (poly_add(poly_scale(x5, (2, 0), p5), poly_pow(y5, 2, p5, 3), p5), y5, z5)
    T2 = (x5, poly_add(y5, poly_scale(poly_mul(c_lin, x5, p5), (2, 0), p5), p5), z5)
    T1_inv = (poly_scale(poly_sub(x5, poly_pow(y5, 2, p5, 3), p5), (3, 0), p5), y5, z5)
    check(compose_3d(T1_inv, compose_3d(T2, T1, p=p5), p=p5) == F_n0, "n=0 tame shear conjugation failed")

    w_fix = ((1, 1, 0), (1, 0, 1), (1, 0, 0))
    # For n=0, f1* = -2^3 * x^2 * z^2, f2* = 2^2 * x * z: A=(2,2), B=(1,1) are PARALLEL (A = 2*B)!
    _, l1_n0 = poly_deg_and_lead(F_n0[0], w_fix)
    _, l2_n0 = poly_deg_and_lead(F_n0[1], w_fix)
    k1 = next(iter(l1_n0.keys()))
    k2 = next(iter(l2_n0.keys()))
    is_parallel_n0 = (k1[0] * k2[2] - k1[2] * k2[0] == 0)
    if claim_n0_wild:
        check(not is_parallel_n0, "n=0 falsely assumed non-parallel/wild!")
    check(is_parallel_n0, "n=0 leading monomials should be parallel")

    # 3) char5_nagata_dual_final fixed-weight interface: det(W) == +1, positivity, finite initial segments
    det_w = (
        w_fix[0][0] * (w_fix[1][1] * w_fix[2][2] - w_fix[1][2] * w_fix[2][1])
        - w_fix[0][1] * (w_fix[1][0] * w_fix[2][2] - w_fix[1][2] * w_fix[2][0])
        + w_fix[0][2] * (w_fix[1][0] * w_fix[2][1] - w_fix[1][1] * w_fix[2][0])
    )
    check(det_w == 1, "det(w_fix) != +1")
    # Initial segment {m in N^3 : m . w_fix <= (4, 4, 4)} has exact size binom(4+3, 3) = 35
    seg = [
        (i, j, k)
        for i in range(6)
        for j in range(6)
        for k in range(6)
        if weight_dot((i, j, k), w_fix) <= (4, 4, 4)
    ]
    check(len(seg) == 35, "initial segment count mismatch")
    return 4


# --- Suite 6: 16 Destructive Negative Controls ---

def expect_mutation_caught(label, fn):
    caught = False
    try:
        fn()
    except RuntimeError:
        caught = True
    check(caught, "Negative control NOT caught: " + label)


def run_negative_controls():
    controls = [
        ("NC01_drop_toric_bezout_sign", lambda: run_suite_a4_cartier(flip_bezout=True)),
        ("NC02_cartier_wrong_residue_class", lambda: run_suite_a4_cartier(wrong_res=True)),
        ("NC03_cartier_wrong_exponent_shift", lambda: run_suite_a4_cartier(wrong_shift=True)),
        ("NC04_cartier_omit_qth_root_fp2", lambda: run_suite_a4_cartier(omit_root=True)),
        ("NC05_cartier_rational_naive_denom", lambda: run_suite_a4_cartier(naive_denom=True)),
        ("NC06_diff_form_omit_basis_weights", lambda: run_suite_a1(omit_basis_w=True)),
        ("NC07_thm_a1_false_coeff_overclaim", lambda: run_suite_a1(false_overclaim=True)),
        ("NC08_univariate_mult_confuse_cusp_m", lambda: run_suite_a1(use_univar_mult=True)),
        ("NC09_weight_proj_split_ties_on_Q3", lambda: run_suite_weight_reduction(split_on_q3=True)),
        ("NC10_nagata_shear_wrong_coeff", lambda: run_suite_char5_nagata(wrong_shear=True)),
        ("NC11_nagata_drop_c_square", lambda: run_suite_char5_nagata(drop_c_sq=True)),
        ("NC12_mod5_det_confused_for_dep", lambda: run_suite_char5_nagata(mod5_det_bug=True)),
        ("NC13_semigroup_relax_to_rational_cone", lambda: run_suite_char5_nagata(use_rational_cone=True)),
        ("NC14_lex_weight_drop_x_tiebreaker", lambda: run_suite_char5_nagata(drop_lex_tiebreak=True)),
        ("NC15_weak_su_omit_divisibility_SU3p", lambda: run_suite_char5_nagata(omit_su3p_div=True)),
        ("NC16_boundary_n0_claim_wild", lambda: run_suite_boundaries_and_interface(claim_n0_wild=True)),
    ]
    for label, fn in controls:
        expect_mutation_caught(label, fn)
    return len(controls)


# --- Self-hygiene AST & byte scanner (Python 3.9 cross-platform hygiene) ---

def run_self_hygiene_scan():
    me = pathlib.Path(__file__)
    raw = me.read_bytes()
    check(not raw.startswith(b"\xef\xbb\xbf"), "UTF-8 BOM forbidden")
    check(b"\r" not in raw, "CR/CRLF forbidden")
    lines = raw.split(b"\n")
    max_len = max(len(ln) for ln in lines)
    check(max_len <= 240, "line exceeds 240 UTF-8 bytes")

    src = raw.decode("utf-8")
    tree = ast.parse(src)
    match_cls = getattr(ast, "Match", None)
    for node in ast.walk(tree):
        check(not isinstance(node, ast.Assert), "ast.Assert forbidden")
        check(not isinstance(node, ast.Div), "float division ast.Div forbidden")
        if match_cls is not None:
            check(not isinstance(node, match_cls), "ast.Match forbidden")
        if isinstance(node, ast.Attribute):
            check(node.attr != "bit_count", "int.bit_count() forbidden")
        bad_t = ("fl" + "oat", "comp" + "lex")
        if isinstance(node, ast.Constant):
            check(type(node.value).__name__ not in bad_t, "fl-oat/comp-lex constant forbidden")
        if isinstance(node, ast.Name):
            check(node.id not in bad_t, "fl-oat/comp-lex builtin forbidden")
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow):
            if isinstance(node.right, ast.UnaryOp) and isinstance(node.right.op, ast.USub):
                fail("negative power literal forbidden")
    return len(raw), max_len, hashlib.sha256(raw).hexdigest()


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")

    n_bytes, max_line, self_sha = run_self_hygiene_scan()
    c_a1 = run_suite_a1()
    c_a4 = run_suite_a4_cartier()
    c_wt = run_suite_weight_reduction()
    c_nag = run_suite_char5_nagata()
    c_bnd = run_suite_boundaries_and_interface()
    c_nc = run_negative_controls()

    sys.stdout.write("ALL_PRIME_CUSP_VERIFIER=PASS\n")
    sys.stdout.write(
        "POSITIVE_SUITES: A1_CUSP=" + str(c_a1)
        + " A4_CARTIER=" + str(c_a4)
        + " WEIGHT_PROJ=" + str(c_wt)
        + " CHAR5_FHC=" + str(c_nag)
        + " BOUNDARY_DUAL_FINAL=" + str(c_bnd) + "\n"
    )
    sys.stdout.write("DESTRUCTIVE_NEGATIVE_CONTROLS=" + str(c_nc) + "/16_CAUGHT\n")
    sys.stdout.write(
        "HYGIENE_PY39: BYTES=" + str(n_bytes)
        + " MAX_LINE_BYTES=" + str(max_line)
        + " FLOAT=0 ASSERT=0 BIT_COUNT=0 MATCH=0 NEG_POW=0 CRLF=0\n"
    )
    sys.stdout.write("SCRIPT_SHA256=" + self_sha + "\n")


if __name__ == "__main__":
    main()
