#!/usr/bin/env python3
"""Cleanroom zero-float verifier for jc2_q_ge_w_plus_2_audit of jc2_q_ge_w_plus_2."""

import ast
import hashlib
from fractions import Fraction
from pathlib import Path
import sys


class VerificationError(Exception):
    """Raised when any verification invariant or mutation check fails."""


def check(cond, msg):
    if not cond:
        raise VerificationError(msg)


def v2_int(n):
    check(isinstance(n, int) and n != 0, "v2_int expects nonzero int")
    x = abs(n)
    c = 0
    while (x & 1) == 0:
        x >>= 1
        c += 1
    return c


def v2_frac(q):
    q = Fraction(q)
    check(q != 0, "v2_frac expects nonzero Fraction")
    return v2_int(q.numerator) - v2_int(q.denominator)


def poly_trim(p):
    out = list(p)
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out if out else [Fraction(0)]


def poly_add(a, b, sign=1):
    n = max(len(a), len(b))
    out = []
    for i in range(n):
        va = a[i] if i < len(a) else Fraction(0)
        vb = b[i] if i < len(b) else Fraction(0)
        out.append(va + sign * vb)
    return poly_trim(out)


def poly_scale(a, c):
    return poly_trim([c * x for x in a])


def poly_mul(a, b, limit=None):
    if not a or not b:
        return [Fraction(0)]
    deg = len(a) + len(b) - 1
    if limit is not None and deg > limit:
        deg = limit
    out = [Fraction(0)] * deg
    for i, va in enumerate(a):
        if va == 0:
            continue
        jmax = min(len(b), deg - i)
        for j in range(jmax):
            out[i + j] += va * b[j]
    return poly_trim(out)


def poly_theta(a):
    return poly_trim([Fraction(i) * x for i, x in enumerate(a)])


def eq_residual_E(P, T):
    p2 = poly_mul(P, P)
    tp2 = poly_theta(p2)
    term1 = poly_add(p2, tp2, -1)
    term2 = P
    term3 = [Fraction(0), Fraction(-3)]
    term4 = poly_scale(poly_mul(T, P), Fraction(-6))
    term5 = poly_scale(poly_mul(T, T), Fraction(3))
    term6 = poly_scale(T, Fraction(-3))
    res = poly_add(term1, term2, 1)
    res = poly_add(res, term3, 1)
    res = poly_add(res, term4, 1)
    res = poly_add(res, term5, 1)
    res = poly_add(res, term6, 1)
    return poly_trim(res)


def square_identity_diff(P, T):
    U = poly_add(T, P, -1)
    u_m1 = poly_add(U, [Fraction(1)], -1)
    lhs = poly_scale(poly_mul(U, u_m1), Fraction(3))
    G = poly_add(poly_add(P, poly_theta(P), 1), [Fraction(1)], 1)
    rhs = poly_add(poly_scale(poly_mul(P, G), Fraction(2)), [Fraction(0), Fraction(3)], 1)
    return poly_add(lhs, rhs, -1)


def solve_bottom_rational(B, max_deg):
    C = [Fraction(0)] * (max_deg + 1)
    C[0] = Fraction(-1)
    for n in range(1, max_deg + 1):
        quad_c = Fraction(0)
        for i in range(1, n):
            quad_c += C[i] * C[n - i]
        bn = B[n] if n < len(B) else Fraction(0)
        conv_bc = Fraction(0)
        for i in range(1, min(len(B), n + 1)):
            conv_bc += B[i] * C[n - i]
        conv_bb = Fraction(0)
        for i in range(1, min(len(B), n)):
            j = n - i
            if j < len(B):
                conv_bb += B[i] * B[j]
        t_lin = Fraction(3) if n == 1 else Fraction(0)
        rhs = -(1 - n) * quad_c + t_lin + 6 * conv_bc - 3 * conv_bb + 3 * bn
        C[n] = rhs / Fraction(2 * n - 1)
    return C


# Elements of Q(zeta)/(zeta^4 - 2) represented as 4-tuples of Fractions.
def z4_zero():
    return (Fraction(0), Fraction(0), Fraction(0), Fraction(0))


def z4_const(c):
    return (Fraction(c), Fraction(0), Fraction(0), Fraction(0))


def z4_add(x, y, sign=1):
    return (
        x[0] + sign * y[0],
        x[1] + sign * y[1],
        x[2] + sign * y[2],
        x[3] + sign * y[3],
    )


def z4_scale(x, c):
    c = Fraction(c)
    return (c * x[0], c * x[1], c * x[2], c * x[3])


def z4_mul(x, y):
    c0 = x[0] * y[0] + 2 * (x[1] * y[3] + x[2] * y[2] + x[3] * y[1])
    c1 = x[0] * y[1] + x[1] * y[0] + 2 * (x[2] * y[3] + x[3] * y[2])
    c2 = x[0] * y[2] + x[1] * y[1] + x[2] * y[0] + 2 * (x[3] * y[3])
    c3 = x[0] * y[3] + x[1] * y[2] + x[2] * y[1] + x[3] * y[0]
    return (c0, c1, c2, c3)


def z4_val4(x):
    best = None
    for idx, coeff in enumerate(x):
        if coeff != 0:
            cur = 4 * v2_frac(coeff) + idx
            if best is None or cur < best:
                best = cur
    return best


def z4_mod_m(x):
    check(all(c == 0 or v2_frac(c) >= 0 for c in x), "z4_mod_m requires integral element")
    if x[0] == 0:
        return 0
    return (x[0].numerator & 1)


def z4p_add(a, b, sign=1):
    n = max(len(a), len(b))
    out = []
    z0 = z4_zero()
    for i in range(n):
        va = a[i] if i < len(a) else z0
        vb = b[i] if i < len(b) else z0
        out.append(z4_add(va, vb, sign))
    return out


def z4p_scale(a, c_z4):
    return [z4_mul(x, c_z4) for x in a]


def z4p_mul(a, b, limit=None):
    deg = len(a) + len(b) - 1
    if limit is not None and deg > limit:
        deg = limit
    out = [z4_zero() for _ in range(max(1, deg))]
    for i, va in enumerate(a):
        if va == z4_zero():
            continue
        jmax = min(len(b), deg - i)
        for j in range(jmax):
            out[i + j] = z4_add(out[i + j], z4_mul(va, b[j]), 1)
    return out


def z4p_theta(a):
    return [z4_scale(x, i) for i, x in enumerate(a)]


def z4p_split_eo(a):
    z0 = z4_zero()
    ae = [x if (i % 2 == 0) else z0 for i, x in enumerate(a)]
    ao = [x if (i % 2 == 1) else z0 for i, x in enumerate(a)]
    return ae, ao


def solve_bottom_z4(B, max_deg):
    z0 = z4_zero()
    C = [z0 for _ in range(max_deg + 1)]
    C[0] = z4_const(-1)
    for n in range(1, max_deg + 1):
        quad_c = z0
        for i in range(1, n):
            quad_c = z4_add(quad_c, z4_mul(C[i], C[n - i]), 1)
        bn = B[n] if n < len(B) else z0
        conv_bc = z0
        for i in range(1, min(len(B), n + 1)):
            conv_bc = z4_add(conv_bc, z4_mul(B[i], C[n - i]), 1)
        conv_bb = z0
        for i in range(1, min(len(B), n)):
            j = n - i
            if j < len(B):
                conv_bb = z4_add(conv_bb, z4_mul(B[i], B[j]), 1)
        rhs = z4_scale(quad_c, -(1 - n))
        if n == 1:
            rhs = z4_add(rhs, z4_const(3), 1)
        rhs = z4_add(rhs, z4_scale(conv_bc, 6), 1)
        rhs = z4_add(rhs, z4_scale(conv_bb, -3), 1)
        rhs = z4_add(rhs, z4_scale(bn, 3), 1)
        C[n] = z4_scale(rhs, Fraction(1, 2 * n - 1))
    return C


def solve_affine_V_z4(C, B, Y, limit_2q):
    z0 = z4_zero()
    cy = z4p_mul(C, Y, limit_2q)
    rhs = z4p_add(z4p_add(z4p_scale(cy, z4_const(2)), z4p_theta(cy), 1), Y, 1)
    V = [z0 for _ in range(limit_2q)]
    for n in range(1, limit_2q):
        rn = rhs[n] if n < len(rhs) else z0
        conv_cv = z0
        for i in range(1, n):
            conv_cv = z4_add(conv_cv, z4_mul(C[n - i], V[i]), 1)
        conv_bv = z0
        for i in range(1, min(len(B), n)):
            conv_bv = z4_add(conv_bv, z4_mul(B[i], V[n - i]), 1)
        num = z4_add(rn, z4_scale(conv_cv, -2 * (1 - n)), 1)
        num = z4_add(num, z4_scale(conv_bv, 6), 1)
        V[n] = z4_scale(num, Fraction(1, 2 * n - 1))
    return V


def is_pow2(n):
    return n >= 1 and (n & (n - 1)) == 0


def mod1_foundation_and_nilpotent_clock():
    samples = [
        ([Fraction(-1), Fraction(3), Fraction(-5, 2), Fraction(7, 3)],
         [Fraction(0), Fraction(1, 2), Fraction(-3, 4), Fraction(2)]),
        ([Fraction(-1), Fraction(0), Fraction(4), Fraction(-1), Fraction(9, 5)],
         [Fraction(0), Fraction(-2), Fraction(0), Fraction(1, 3), Fraction(5)]),
    ]
    for P, T in samples:
        e_res = eq_residual_E(P, T)
        s_diff = square_identity_diff(P, T)
        check(e_res == s_diff, "Eq.(2) square identity mismatch with E(P,T)")

    q = 5
    lim = 2 * q
    B = [Fraction(0), Fraction(1), Fraction(3, 5), Fraction(-2, 3)]
    C = solve_bottom_rational(B, lim)
    Y = [Fraction(0)] * q + [Fraction(1, 2), Fraction(-3, 4), Fraction(5, 8)]
    Bz = [z4_const(x) for x in B]
    Cz = [z4_const(x) for x in C]
    Yz = [z4_const(x) for x in Y]
    Vz = solve_affine_V_z4(Cz, Bz, Yz, lim)
    V = [x[0] for x in Vz]
    P_approx = [
        (C[i] if i < len(C) else Fraction(0))
        + (Y[i] if i < len(Y) else Fraction(0))
        + 2 * (V[i] if i < len(V) else Fraction(0))
        for i in range(lim)
    ]
    T_full = poly_add(B, Y, 1)
    res_aff = eq_residual_E(P_approx, T_full)
    for k in range(lim):
        rk = res_aff[k] if k < len(res_aff) else Fraction(0)
        check(rk == 0, f"Eq.(1) affine response nonzero at k={k}")

    B_nil = [
        z4_zero(),
        (Fraction(1), Fraction(1), Fraction(0), Fraction(1)),
        (Fraction(0), Fraction(1, 3), Fraction(1), Fraction(0)),
        (Fraction(3, 5), Fraction(0), Fraction(1), Fraction(1)),
    ]
    N_nil = 20
    C_nil = solve_bottom_z4(B_nil, N_nil)
    for n in range(N_nil + 1):
        bn = B_nil[n] if n < len(B_nil) else z4_zero()
        cb = z4_add(C_nil[n], bn, 1)
        ln = z4_const(1 if (n == 0 or is_pow2(n)) else 0)
        diff = z4_add(cb, ln, -1)
        v4 = z4_val4(diff)
        check(v4 is None or v4 >= 4, f"Nilpotent leakage in C+B-L at n={n}: v4={v4}")
    return N_nil + 1


def f2_mul(a, b, limit=None):
    deg = len(a) + len(b) - 1
    if limit is not None and deg > limit:
        deg = limit
    out = [0] * max(1, deg)
    for i, va in enumerate(a):
        if va:
            for j in range(min(len(b), deg - i)):
                if b[j]:
                    out[i + j] ^= 1
    return out


def d3_index(d):
    return d - ((d - 3) % 4)


def mod2_four_layers_and_deep_criterion():
    checked = 0
    for d in range(1, 41):
        L_d = [1 if (i == 0 or is_pow2(i)) else 0 for i in range(d + 1)]
        sq = f2_mul(L_d, L_d)
        lhs = [0] * len(sq)
        for i, v in enumerate(sq):
            lhs[i] ^= v
        for i, v in enumerate(L_d):
            lhs[i] ^= v
        lhs[1] ^= 1
        J = 1
        while J <= d:
            J <<= 1
        for i, v in enumerate(lhs):
            exp = 1 if i == J else 0
            check(v == exp, f"[L]_d^2 + [L]_d + t mismatch at d={d}, i={i}")
        checked += 1

    # r=1 and r>1 exhaustive F_2 verification on [q, d] (d>=2)
    for q in range(3, 8):
        for W in range(0, q - 1):
            d = q + W
            lim = 2 * q
            B_e_bar = [0] * (d + 1)
            if q > 2:
                B_e_bar[2] = 1
            S = [0] * lim
            for i in range(2, lim, 2):
                be = B_e_bar[i] if i < len(B_e_bar) else 0
                S[i] = be ^ (1 if is_pow2(i) else 0)
            C_bar = [0] * lim
            C_bar[0] = 1
            C_bar[1] = 1
            for i in range(2, lim, 2):
                C_bar[i] = S[i]
            odd_pos = [i for i in range(q, d + 1) if (i & 1) == 1]
            J = 1
            while J <= d:
                J <<= 1
            for mask in range(1, 1 << len(odd_pos)):
                R = [0] * (d + 1)
                R1 = [0] * (d + 1)
                for bit, pos in enumerate(odd_pos):
                    if (mask >> bit) & 1:
                        R[pos] = 1
                        if (pos & 3) == 1:
                            R1[pos] = 1
                        # Verify K_i = ((1+i)/2 mod 2) R_i selects 1 mod 4
                        k_odd_coeff = ((1 + pos) // 2) & 1
                        check(R1[pos] == k_odd_coeff, "K_i = ((1+i)/2) R_i mod 2 mismatch")
                cr = f2_mul(C_bar, R, lim)
                rhs1 = [(cr[i] if (i & 1) == 1 else 0) ^ (R[i] if i <= d else 0) for i in range(lim)]
                rs = f2_mul(R, S, lim)
                check(rhs1 == rs, "r=1 response reduction (2+Theta)(C R)+R != R S")
                Q = rs[: d + 1]
                q2 = f2_mul(Q, Q)
                rr1 = f2_mul(R, R1)
                max_len = max(J + 1, len(q2), len(rr1))
                eq_r1 = True
                for i in range(max_len):
                    lv = (1 if i == J else 0) ^ (q2[i] if i < len(q2) else 0)
                    rv = rr1[i] if i < len(rr1) else 0
                    if lv != rv:
                        eq_r1 = False
                        break
                check(not eq_r1, f"r=1 unexpected survivor at q={q}, d={d}, mask={mask}")

                # r>1 equation Q^2 == R * R1 holds iff R1 == 0 and Q == 0
                len_gt1 = max(len(q2), len(rr1))
                eq_gt1 = all(
                    (q2[i] if i < len(q2) else 0) == (rr1[i] if i < len(rr1) else 0)
                    for i in range(len_gt1)
                )
                is_r3_q0 = all(x == 0 for x in R1) and all(x == 0 for x in Q)
                check(eq_gt1 == is_r3_q0, "r>1 collapse Q^2=R*R1 <-> (R=R3, Q=0) failed")
                checked += 1

    for W in range(1, 35):
        for q in range(W + 2, W + 6):
            d = q + W
            check(d3_index(d) + 2 < 2 * q, f"Zero-lowblock q>=W+2 failed at q={q}, W={W}")
            checked += 1
        q_ep = W + 1
        d_ep = q_ep + W
        if (q_ep & 1) == 1:
            check(d3_index(d_ep) + 2 < 2 * q_ep, f"Zero-lowblock odd q=W+1 failed at q={q_ep}")
        else:
            check(d3_index(d_ep) == 2 * q_ep - 1, f"Zero-lowblock even q=W+1 d3!=2q-1 at q={q_ep}")
        checked += 1
    return checked


def build_eq5_sides(A0, De, Do, Be, Ke, Ko):
    lhs5 = z4p_add(z4p_mul(A0, A0), z4p_mul(A0, z4p_theta(A0)), 1)
    d_part = z4p_scale(
        z4p_add(z4p_add(z4p_mul(De, De), z4p_mul(Do, Do), 1), De, -1),
        z4_const(3),
    )
    k_part = z4p_scale(z4p_add(z4p_mul(Ke, Ke), z4p_mul(Ko, Ko), 1), z4_const(6))
    rhs5 = z4p_add(z4p_add(d_part, z4p_scale(Be, z4_const(-6)), 1), k_part, 1)
    return lhs5, rhs5


def mod3_half_layer_odd_even_identities():
    theta = (Fraction(0), Fraction(0), Fraction(1), Fraction(0))
    inv_theta = (Fraction(0), Fraction(0), Fraction(1, 2), Fraction(0))
    inv_zeta = (Fraction(0), Fraction(0), Fraction(0), Fraction(1, 2))
    z0 = z4_zero()
    trials = 0

    configs = [
        (4, 2, [z0, z4_const(0)]),
        (4, 3, [z0, z4_const(1), z4_const(1)]),
        (8, 5, [z0, z4_const(2), (Fraction(1), Fraction(1), Fraction(0), Fraction(0)), z4_const(1)]),
        (8, 6, [z0, z4_const(1), z4_const(3), z4_const(2), z4_const(1)]),
    ]
    for q, W, B in configs:
        d = q + W
        lim = 2 * q
        j = 1
        while (j << 1) <= d:
            j <<= 1
        check(q <= j <= d, "config expects j in [q, d]")
        C = solve_bottom_z4(B, lim)
        C_star = C[: d + 1]
        B_pad = [B[i] if i < len(B) else z0 for i in range(d + 1)]
        D = z4p_add(C_star, B_pad, -1)

        for i in range(d + 1):
            li = z4_const(1 if (i == 0 or is_pow2(i)) else 0)
            v4 = z4_val4(z4_add(D[i], li, -1))
            check(v4 is None or v4 >= 4, f"D != [L]_d mod 2 at i={i}")

        for odd_c in (0, 1, 3):
            for frac_noise in (0, 1):
                Y = [z0 for _ in range(d + 1)]
                Y[j] = z4_add(Y[j], inv_theta, 1)
                if frac_noise and j + 2 <= d:
                    Y[j + 2] = z4_add(Y[j + 2], inv_zeta, 1)
                if j + 1 <= d:
                    Y[j + 1] = z4_add(Y[j + 1], z4_const(odd_c), 1)
                if q < j and (q & 1) == 1:
                    Y[q] = z4_add(Y[q], z4_const(1), 1)

                V = solve_affine_V_z4(C, B, Y, lim)
                V_d = V[: d + 1]
                P = z4p_add(z4p_add(C_star, Y, 1), z4p_scale(V_d, z4_const(2)), 1)
                T = z4p_add(B_pad, Y, 1)
                U = z4p_add(T, P, -1)
                K = z4p_scale(V_d, z4_scale(theta, -1))

                u_rhs = z4p_add(z4p_scale(D, z4_const(-1)), z4p_scale(K, theta), 1)
                check(U == u_rhs, "U != -D + theta K")

                F_bar = [0] * (d + 1)
                F_bar[1] = 1
                for i in range(1, min(len(B), d + 1), 2):
                    F_bar[i] ^= z4_mod_m(B[i])
                for i in range(d + 1):
                    kb = z4_mod_m(K[i])
                    exp_kb = 0
                    if i == j:
                        exp_kb ^= 1
                    if i >= j and (i - j) <= d:
                        exp_kb ^= F_bar[i - j]
                    check(kb == exp_kb, f"K_bar mismatch at i={i}")

                A = z4p_scale(P, theta)
                A0, Ao = z4p_split_eo(A)
                Ue, Uo = z4p_split_eo(U)
                De, Do = z4p_split_eo(D)
                Ke, Ko = z4p_split_eo(K)
                Be, _ = z4p_split_eo(B_pad)

                u2m1 = z4p_add(z4p_scale(Ue, z4_const(2)), [z4_const(1)], -1)
                lhs3 = z4p_add(z4p_scale(z4p_mul(u2m1, Uo), z4_const(3)), [z0, z4_const(3)], -1)
                rhs3_a = z4p_mul(A0, z4p_theta(Ao))
                br3 = z4p_add(z4p_add(z4p_scale(A0, z4_const(2)), z4p_theta(A0), 1), [theta], 1)
                rhs3 = z4p_add(rhs3_a, z4p_mul(br3, Ao), 1)

                G = z4p_add(z4p_add(P, z4p_theta(P), 1), [z4_const(1)], 1)
                e_full = z4p_add(
                    z4p_scale(z4p_mul(U, z4p_add(U, [z4_const(1)], -1)), z4_const(3)),
                    z4p_add(z4p_scale(z4p_mul(P, G), z4_const(2)), [z0, z4_const(3)], 1),
                    -1,
                )
                e_even, e_odd = z4p_split_eo(e_full)
                diff3 = z4p_add(lhs3, rhs3, -1)
                for i in range(max(len(diff3), len(e_odd))):
                    d3i = diff3[i] if i < len(diff3) else z0
                    eoi = e_odd[i] if i < len(e_odd) else z0
                    check(d3i == eoi, f"Eq.(3) algebraic odd split failed at i={i}")

                Ce, _ = z4p_split_eo(C_star)
                ke_rel = z4p_add(z4p_add(Ke, A0, 1), z4p_scale(Ce, theta), -1)
                for i, coeff in enumerate(ke_rel):
                    v4 = z4_val4(coeff)
                    check(v4 is None or v4 >= 4, f"Ke congruence < 1 at i={i}: v4={v4}")

                lhs5, rhs5 = build_eq5_sides(A0, De, Do, Be, Ke, Ko)
                err5 = z4p_add(z4p_add(rhs5, lhs5, -1), e_even, -1)
                for i, coeff in enumerate(err5):
                    v4 = z4_val4(coeff)
                    check(v4 is None or v4 >= 6, f"Eq.(5) error valuation < 3/2 at i={i}: v4={v4}")

                for m in range(1, d - j + 1, 2):
                    if F_bar[m] == 1:
                        k_row = 2 * (j + m)
                        lk = lhs5[k_row] if k_row < len(lhs5) else z0
                        rk = rhs5[k_row] if k_row < len(rhs5) else z0
                        row_div2 = z4_scale(z4_add(rk, lk, -1), Fraction(1, 2))
                        check(z4_mod_m(row_div2) == 1, f"Row 2(j+m) failed to reduce to 1 at k={k_row}")
                trials += 1

    for a in range(2, 7):
        j = 1 << a
        d = j
        q = (d + 2) // 2
        check(q >= 3 and j + 1 > d, "Endpoint setup invalid")
        C0 = solve_bottom_rational([Fraction(0)], q)
        check((C0[1].numerator & 1) == 1, "Zero-lowblock P_1 not odd unit")
        trials += 1
    return trials


def smallest_even_pow2_gt(l):
    m = 2
    while m <= l:
        m <<= 1
    return m


def is_valid_f0_shift_row(s, k, d, q, l):
    return k > d and (s == 2 or (k < 2 * q and k > 2 * l))


def has_valid_f0_shift(q, W, l):
    d = q + W
    j = 1
    while (j << 1) <= d:
        j <<= 1
    if j < q:
        return True
    s = 2
    while s < j:
        k = j + s
        if is_valid_f0_shift_row(s, k, d, q, l):
            return True
        s <<= 1
    return False


def eval_f0_shift_row_mod_m(q, W, B, Y_extra, k_target):
    theta = (Fraction(0), Fraction(0), Fraction(1), Fraction(0))
    inv_theta = (Fraction(0), Fraction(0), Fraction(1, 2), Fraction(0))
    z0 = z4_zero()
    d = q + W
    lim = 2 * q
    j = 1
    while (j << 1) <= d:
        j <<= 1
    C = solve_bottom_z4(B, lim)
    C_star = C[: d + 1]
    B_pad = [B[i] if i < len(B) else z0 for i in range(d + 1)]
    D = z4p_add(C_star, B_pad, -1)
    Y = [z0 for _ in range(d + 1)]
    Y[j] = inv_theta
    for pos, val in Y_extra.items():
        Y[pos] = z4_add(Y[pos], val, 1)
    V = solve_affine_V_z4(C, B, Y, lim)
    V_d = V[: d + 1]
    P = z4p_add(z4p_add(C_star, Y, 1), z4p_scale(V_d, z4_const(2)), 1)
    K = z4p_scale(V_d, z4_scale(theta, -1))
    A0, _ = z4p_split_eo(z4p_scale(P, theta))
    De, Do = z4p_split_eo(D)
    Ke, Ko = z4p_split_eo(K)
    Be, _ = z4p_split_eo(B_pad)
    lhs5, rhs5 = build_eq5_sides(A0, De, Do, Be, Ke, Ko)
    lk = lhs5[k_target] if k_target < len(lhs5) else z0
    rk = rhs5[k_target] if k_target < len(rhs5) else z0
    diff_div2 = z4_scale(z4_add(rk, lk, -1), Fraction(1, 2))
    return z4_mod_m(diff_div2)


def mod4_shift_criterion_and_bounds():
    inv_zeta = (Fraction(0), Fraction(0), Fraction(0), Fraction(1, 2))
    z0 = z4_zero()
    count = 0

    # 4A. Positive polynomial verification of F=0 shift rows (both s=2 and s>=4, with -1/4 noise)
    shift_cases = [
        (7, 1, [z0, z4_const(1)]),
        (8, 1, [z0, z4_const(1), z4_const(2)]),
        (8, 2, [z0, z4_const(1), z4_const(1)]),
        (15, 4, [z0, z4_const(1), z4_const(0), z4_const(2)]),
    ]
    for q, W, B in shift_cases:
        l = len(B) - 1
        d = q + W
        j = 1
        while (j << 1) <= d:
            j <<= 1
        extra = {j + 2: inv_zeta} if (j + 2 <= d) else {}
        hit = 0
        s = 2
        while s < j:
            k = j + s
            if is_valid_f0_shift_row(s, k, d, q, l):
                res_bit = eval_f0_shift_row_mod_m(q, W, B, extra, k)
                check(res_bit == 1, f"F=0 shift row k={k} did not reduce to 1")
                hit += 1
            s <<= 1
        check(hit >= 1, "Expected at least one valid shift in shift_cases")
        count += hit

    # 4B. Tightness boundary counterexamples proving k < 2q, k/2 > l, and m_0 > l are necessary!
    # Boundary 1 (k == 2q fails): q=10, W=9 => d=19, j=16, s=4 => k=20 == 2q, Y_10 = 1 cancels diagonal!
    check(not is_valid_f0_shift_row(4, 20, 19, 10, 1), "k == 2q must be rejected by shift rule")
    bit_k_eq_2q = eval_f0_shift_row_mod_m(10, 9, [z0, z4_const(1)], {10: z4_const(1)}, 20)
    check(bit_k_eq_2q == 0, "Boundary k==2q witness should cancel to 0 mod m")

    # Boundary 2 (k/2 == l fails): q=12, W=7 => d=19, j=16, s=4 => k=20 < 24, l=10 == k/2, B = t + t^10!
    check(not is_valid_f0_shift_row(4, 20, 19, 12, 10), "k/2 == l must be rejected by shift rule")
    B_l10 = [z0] * 11
    B_l10[1] = z4_const(1)
    B_l10[10] = z4_const(1)
    bit_k2_eq_l = eval_f0_shift_row_mod_m(12, 7, B_l10, {}, 20)
    check(bit_k2_eq_l == 0, "Boundary k/2==l witness should cancel to 0 mod m")

    # Boundary 3 (m_0 > l strictly necessary): for l = 2, B = t^2 cancels t^2 in S so s_0 = 4, hence m_0 = 4 > 2!
    check(smallest_even_pow2_gt(2) == 4, "m_0 for l=2 must be 4 (strictly > l)")

    # 4C. Exhaustive parameter grid check for §1(2) unified bound and F!=0 slope-1 bound
    for l in range(0, 45):
        m0 = smallest_even_pow2_gt(l)
        check(m0 > l and is_pow2(m0) and m0 >= 2, "Invalid m0")
        for W in range(0, 45):
            q_uni_min = max(2 * W, 2 * l, W + m0, 4) + 1
            for q in range(q_uni_min, q_uni_min + 12):
                d = q + W
                check(q > max(W, l, 2), "Unified bound prerequisite failure")
                check(d3_index(d) + m0 < 2 * q, "Unified bound deep-layer failure")
                check(has_valid_f0_shift(q, W, l), f"Unified bound shift failure at q={q},W={W},l={l}")
                count += 1
            q_s1_min = max(W + m0 + 1, l + 1, 3)
            for q in range(q_s1_min, q_s1_min + 6):
                d = q + W
                check(d3_index(d) + m0 < 2 * q, f"Slope-1 F!=0 bound failed at q={q},W={W},l={l}")
                count += 1

    # 4D. Explicit shift-test gap family B=t, q=j=2^a, W=j-C' (C'>=3, j>=2C')
    for c_gap in (3, 4, 5):
        for a in range(3, 8):
            j = 1 << a
            if j < 2 * c_gap:
                continue
            q = j
            W = j - c_gap
            d = q + W
            check(d3_index(d) + 2 < 2 * q, "Gap family should still clear deep layer")
            check(not has_valid_f0_shift(q, W, 1), f"Gap family unexpectedly had shift at j={j},C'={c_gap}")
            count += 1
    return count


def solve_bivariate_H(B, q, max_y_deg=3):
    lim_t = 2 * q + 1
    H = [[Fraction(0)] * lim_t for _ in range(max_y_deg + 1)]
    for n in range(1, lim_t):
        bn = B[n] if n < len(B) else Fraction(0)
        for a in range(0, max_y_deg + 1):
            rhs = Fraction(0)
            if a == 0 and n == 1:
                rhs += Fraction(3)
            if a == 0:
                rhs -= 3 * bn
            elif a == 1 and n == q:
                rhs -= Fraction(3)
            for i in range(1, min(len(B), n)):
                rhs += 6 * B[i] * H[a][n - i]
            if a >= 1 and n > q:
                rhs += 6 * H[a - 1][n - q]
            if a == 0:
                for i in range(1, min(len(B), n)):
                    j = n - i
                    if j < len(B):
                        rhs -= 3 * B[i] * B[j]
            elif a == 1 and n > q and (n - q) < len(B):
                rhs -= 6 * B[n - q]
            elif a == 2 and n == 2 * q:
                rhs -= Fraction(3)
            conv_h2 = Fraction(0)
            for a1 in range(0, a + 1):
                a2 = a - a1
                for i in range(1, n):
                    conv_h2 += H[a1][i] * H[a2][n - i]
            rhs += Fraction(n - 1) * conv_h2
            H[a][n] = rhs / Fraction(2 * n - 1)
    return H


def mod5_quadratic_defect_q_le_w():
    lowblocks = [
        [Fraction(0)],
        [Fraction(0), Fraction(1)],
        [Fraction(0), Fraction(3), Fraction(2)],
        [Fraction(0), Fraction(1, 3), Fraction(5, 7), Fraction(-1)],
    ]
    checked = 0
    for B in lowblocks:
        for q in range(1, 11):
            H = solve_bivariate_H(B, q, 3)
            for a in range(1, 4):
                for n in range(0, min(a * q, 2 * q + 1)):
                    check(H[a][n] == 0, f"ord_t H^({a}) < a*q at q={q}, n={n}")
            exp_lin = Fraction(-3, 2 * q - 1)
            exp_quad = Fraction(-6 * (q + 1), (2 * q - 1) * (4 * q - 1))
            check(H[1][q] == exp_lin, f"[y t^q]P mismatch at q={q}")
            check(H[2][2 * q] == exp_quad, f"Eq.(7) [y^2 t^(2q)]P mismatch at q={q}")
            check(H[3][2 * q] == 0, f"[y^3 t^(2q)]P nonzero at q={q}")
            checked += 1

    B_int = [Fraction(0), Fraction(1), Fraction(2), Fraction(-3)]
    for q in range(1, 11):
        H = solve_bivariate_H(B_int, q, 3)
        r = 2 + v2_int(q + 1)
        y_val = Fraction(1, 1 << r)
        p_2q = H[0][2 * q] + y_val * H[1][2 * q] + (y_val * y_val) * H[2][2 * q]
        b_2q = B_int[2 * q] if 2 * q < len(B_int) else Fraction(0)
        u_2q = b_2q - p_2q
        expected_v = 1 + v2_int(q + 1) - 2 * r
        check(v2_frac(u_2q) == expected_v, f"Witness valuation mismatch at q={q}")
        check(expected_v < 1 - r, "Witness failed to beat linear bound 1-r")
        checked += 1
    return checked


def squarefree_decomp(n):
    m = 1
    d0 = 1
    p = 2
    x = n
    while p * p <= x:
        cnt = 0
        while x % p == 0:
            x //= p
            cnt += 1
        if cnt >= 2:
            m *= p ** (cnt // 2)
        if (cnt & 1) == 1:
            d0 *= p
        p += 1 if p == 2 else 2
    if x > 1:
        d0 *= x
    check(m * m * d0 == n, "squarefree_decomp error")
    return m, d0


def qf_add(x, y, sign=1):
    return (x[0] + sign * y[0], x[1] + sign * y[1])


def qf_mul(x, y, d0):
    return (x[0] * y[0] + d0 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def qf_div(x, y, d0):
    norm_y = y[0] * y[0] - d0 * y[1] * y[1]
    check(norm_y != 0, "qf_div zero norm")
    conj_y = (y[0], -y[1])
    num = qf_mul(x, conj_y, d0)
    return (num[0] / norm_y, num[1] / norm_y)


def hensel_sqrt_mod_2k(d0, bits=64):
    check((d0 & 7) == 1, "hensel_sqrt_mod_2k requires d0 == 1 mod 8")
    alpha = 1
    for k in range(3, bits):
        if ((alpha * alpha - d0) >> k) & 1:
            alpha += 1 << (k - 1)
    mask = (1 << bits) - 1
    check(((alpha * alpha - d0) & mask) == 0, "Hensel lift verification failed")
    return alpha


def qf_2adic_vals(x, d0):
    a, b = x
    if d0 == 1:
        return [Fraction(v2_frac(a + b))]
    norm = a * a - d0 * b * b
    check(norm != 0, "qf_2adic_vals expects nonzero element")
    if (d0 & 7) != 1:
        return [Fraction(v2_frac(norm), 2)]
    alpha = hensel_sqrt_mod_2k(d0, 64)
    v_plus = v2_frac(a + b * alpha)
    v_minus = v2_frac(a - b * alpha)
    check(v_plus < 48 and v_minus < 48, "Hensel precision exceeded")
    check(v_plus + v_minus == v2_frac(norm), "Split 2-adic valuation norm sum mismatch")
    return [Fraction(v_plus), Fraction(v_minus)]


def top_four_u_qf(d, sign):
    m, d0 = squarefree_decomp(6 * (d + 1))
    h = (Fraction(1), Fraction(sign * m, 3))
    one = (Fraction(1), Fraction(0))
    hm1 = qf_add(h, one, -1)
    M = qf_mul((Fraction(3), Fraction(0)), qf_mul(h, hm1, d0), d0)
    u = [qf_div(one, h, d0)]
    for i in range(1, 5):
        conv = (Fraction(0), Fraction(0))
        for a in range(1, i):
            conv = qf_add(conv, qf_mul(u[a], u[i - a], d0), 1)
        rhs = qf_mul((Fraction(1 - 2 * d + i), Fraction(0)), conv, d0)
        rhs = qf_add(rhs, qf_mul((Fraction(-6), Fraction(0)), u[i - 1], d0), 1)
        if i == 1:
            rhs = qf_add(rhs, (Fraction(6), Fraction(0)), 1)
        elif i == 2:
            rhs = qf_add(rhs, (Fraction(3), Fraction(0)), 1)
        mi = qf_add(M, (Fraction(i), Fraction(0)), -1)
        denom = qf_div(qf_mul((Fraction(2), Fraction(0)), mi, d0), h, d0)
        u.append(qf_div(rhs, denom, d0))
    return d0, h, M, u


def solve_top_from_original_E(d, B, a_val, z_val, h_rat):
    T = [Fraction(0)] * (d + 1)
    for idx, val in enumerate(B):
        T[idx] += val
    T[d - 1] += a_val * z_val
    T[d] += a_val
    P = [Fraction(0)] * (d + 1)
    P[0] = Fraction(-1)
    P[d] = a_val / h_rat
    for i in range(1, 5):
        k = 2 * d - i
        quad_other = Fraction(0)
        for r in range(0, d + 1):
            s = k - r
            if 0 <= s <= d and not ((r == d and s == d - i) or (r == d - i and s == d)):
                quad_other += P[r] * P[s]
        tp_other = Fraction(0)
        for j in range(0, d + 1):
            s = k - j
            if 0 <= s <= d and s != d - i:
                tp_other += T[j] * P[s]
        tt_sum = Fraction(0)
        for j in range(0, d + 1):
            s = k - j
            if 0 <= s <= d:
                tt_sum += T[j] * T[s]
        pk_lin = P[k] if k <= d else Fraction(0)
        tk_lin = T[k] if k <= d else Fraction(0)
        t1_lin = Fraction(-3) if k == 1 else Fraction(0)
        const_part = (1 - k) * quad_other + pk_lin + t1_lin - 6 * tp_other + 3 * tt_sum - 3 * tk_lin
        pivot = 2 * (1 - k) * P[d] - 6 * T[d]
        P[d - i] = -const_part / pivot
    return P


def mod6_top_four_rows_pole_comparison():
    checked = 0
    for s in range(2, 7):
        d = 6 * s * s - 1
        l = d - 5
        B = [Fraction(0)] * (l + 1)
        B[1] = Fraction(3, 8)
        B[l] = Fraction(-5, 12)
        a_val = Fraction(7, 11)
        z_val = Fraction(-13, 5)
        for sign in (-1, 1):
            d0, h, _, u = top_four_u_qf(d, sign)
            check(d0 == 1, "Expected rational branch d0 == 1")
            h_rat = h[0] + h[1]
            P_top = solve_top_from_original_E(d, B, a_val, z_val, h_rat)
            for i in range(0, 5):
                ui = u[i][0] + u[i][1]
                expected_pi = a_val * (z_val ** i) * ui
                check(P_top[d - i] == expected_pi, f"Eq.(8) vs E=0 mismatch at d={d}, i={i}")
            cr_p = (P_top[d - 2] * P_top[d - 4]) / (P_top[d - 3] * P_top[d - 3])
            cr_u = ((u[2][0] + u[2][1]) * (u[4][0] + u[4][1])) / ((u[3][0] + u[3][1]) ** 2)
            check(cr_p == cr_u, "Cross-ratio failed to cancel (a, z)")
            checked += 1

    P_b0 = solve_top_from_original_E(5, [Fraction(0)], Fraction(2), Fraction(3), Fraction(3))
    P_bt = solve_top_from_original_E(5, [Fraction(0), Fraction(1)], Fraction(2), Fraction(3), Fraction(3))
    check(P_b0[1] != P_bt[1], "Boundary d = l + 4 failed to exhibit lowblock pollution at i=4")

    delicate_hits = 0
    for d in range(6, 65):
        lhs_m = 2 * (d + 1) - 4
        check(lhs_m > 0 and lhs_m * lhs_m > 6 * (d + 1), f"M > 4 failed at d={d}")
        delta = Fraction(1 + v2_int(d + 1), 2)
        for sign in (-1, 1):
            d0, h, M, u = top_four_u_qf(d, sign)
            hm1 = qf_add(h, (Fraction(1), Fraction(0)), -1)
            mm2 = qf_add(M, (Fraction(2), Fraction(0)), -1)
            mm3 = qf_add(M, (Fraction(3), Fraction(0)), -1)
            mm4 = qf_add(M, (Fraction(4), Fraction(0)), -1)
            cr = qf_div(qf_mul(u[2], u[4], d0), qf_mul(u[3], u[3], d0), d0)

            vals_hm1 = qf_2adic_vals(hm1, d0)
            vals_M = qf_2adic_vals(M, d0)
            vals_u1 = qf_2adic_vals(u[1], d0)
            vals_mm2 = qf_2adic_vals(mm2, d0)
            vals_mm3 = qf_2adic_vals(mm3, d0)
            vals_mm4 = qf_2adic_vals(mm4, d0)
            vals_u2 = qf_2adic_vals(u[2], d0)
            vals_u3 = qf_2adic_vals(u[3], d0)
            vals_u4 = qf_2adic_vals(u[4], d0)
            vals_cr = qf_2adic_vals(cr, d0)

            for idx in range(len(vals_M)):
                check(vals_hm1[idx] == delta, f"v(h-1) != delta at d={d}")
                check(vals_M[idx] == delta, f"v(M) != delta at d={d}")
                check(vals_u1[idx] == delta, f"v(u1) != delta at d={d}")
                check(vals_mm3[idx] == 0, f"v(M-3) != 0 at d={d}")
                vm2 = vals_mm2[idx]
                vm4 = vals_mm4[idx]
                check(vm2 > 0 and vm4 > 0, f"v(M-2) or v(M-4) <= 0 at d={d}")
                if delta == 1 and vm2 > 1:
                    delicate_hits += 1
                nu = -1 - vm2
                check(nu < -1, f"nu >= -1 at d={d}")
                check(vals_u2[idx] == nu, f"v(u2) != nu at d={d}")
                check(vals_u3[idx] == nu, f"v(u3) != nu at d={d}")
                check(vals_u4[idx] == 2 * nu - 1 - vm4, f"v(u4) formula mismatch at d={d}")
                check(vals_cr[idx] == nu - 1 - vm4 and vals_cr[idx] < 0, f"Eq.(9) failed at d={d}")
                checked += 1
    check(delicate_hits >= 6, "Expected delicate delta=1, v(M-2)>1 cases (e.g. d=9,13,17,21)")
    return checked


def solve_H0_scaled(e_val, max_deg):
    K = [Fraction(0)] * (max_deg + 1)
    K[1] = 3 * e_val - Fraction(3, 2)
    if max_deg >= 2:
        K[2] = 3 * e_val * e_val - Fraction(1)
    for n in range(3, max_deg + 1):
        conv = Fraction(0)
        for i in range(2, n - 1):
            conv += K[i] * K[n - i]
        rhs = 3 * (2 * e_val * (n - 1) - (n - 2)) * K[n - 1] + (n - 1) * conv
        K[n] = rhs / Fraction(2 * n - 1)
    return K


def forced_Z_bits(D_bar, max_deg):
    Z = [0] * (max_deg + 1)
    for n in range(1, max_deg + 1):
        inj = D_bar[n - 1] if ((n & 1) == 1 and (n - 1) < len(D_bar)) else 0
        Z[n] = Z[n >> 1] ^ inj
    return Z


def mod7_rational_bottom_clock_and_prefixes():
    max_n = 48
    cases = [
        [Fraction(0), Fraction(1, 8), Fraction(1, 8)],
        [Fraction(0), Fraction(1, 8), Fraction(1, 16)],
        [Fraction(0), Fraction(1, 8), Fraction(1, 8), Fraction(1, 64)],
        [Fraction(0), Fraction(1, 4), Fraction(1, 4), Fraction(1, 8), Fraction(1, 16)],
        [Fraction(0), Fraction(1, 8), Fraction(1, 16), Fraction(0), Fraction(1, 256), Fraction(1, 1024)],
        [Fraction(0), Fraction(1, 4), Fraction(0), Fraction(3, 8), Fraction(1, 8), Fraction(5, 32)],
        [Fraction(0), Fraction(3, 16), Fraction(5, 16), Fraction(-7, 64)],
        [Fraction(0), Fraction(-5, 8), Fraction(3, 8), Fraction(1, 32), Fraction(1, 128)],
    ]
    checked = 0
    for B in cases:
        b1 = B[1]
        check(v2_frac(b1) <= -2, "Test case must have v2(b1) <= -2")
        e_val = Fraction(1, 2) / b1
        check(v2_frac(e_val) >= 1, "e must lie in 2 Z_(2)")

        C_unscaled = solve_bottom_rational(B, max_n)
        C_lin = solve_bottom_rational([Fraction(0), b1], max_n)
        H0 = solve_H0_scaled(e_val, max_n)
        for n in range(1, max_n + 1):
            check(H0[n] == C_lin[n] * (e_val ** n), f"H0_n != e^n C_lin_n at n={n}")
            if n >= 2:
                check(v2_frac(H0[n]) == 0, f"K_n not 2-adic unit at n={n}")

        D_scaled = [Fraction(0)] * (max_n + 1)
        D_bar = [0] * (max_n + 1)
        for i in range(2, len(B)):
            di = B[i] * (e_val ** i)
            check(di == 0 or v2_frac(di) >= 0, f"D_i not 2-integral at i={i}")
            D_scaled[i] = di
            D_bar[i] = 0 if (di == 0 or v2_frac(di) > 0) else 1

        Z = forced_Z_bits(D_bar, max_n)
        z_sq = f2_mul(Z, Z, max_n + 1)
        xz_sq = [0] + z_sq[:max_n]
        D_e_bar = [D_bar[i] if (i & 1) == 0 else 0 for i in range(max_n + 1)]
        x_de = [0] + D_e_bar[:max_n]
        for n in range(0, max_n + 1):
            rhs_zn = (z_sq[n] if n < len(z_sq) else 0) ^ (xz_sq[n] if n < len(xz_sq) else 0) ^ x_de[n]
            check(Z[n] == rhs_zn, f"Eq.(10) Z=(1+x)Z^2+x D_e_bar failed at n={n}")

        for n in range(2, max_n + 1):
            h_tilde_n = C_unscaled[n] * (e_val ** n)
            delta_n = h_tilde_n - H0[n]
            check(delta_n == 0 or v2_frac(delta_n) >= 0, f"Delta_n not 2-integral at n={n}")
            is_unit = 1 if (h_tilde_n != 0 and v2_frac(h_tilde_n) == 0) else 0
            clock_bit = 1 ^ D_bar[n] ^ Z[n]
            check(is_unit == clock_bit, f"Bottom mod-2 clock mismatch at n={n}")
            checked += 1

        l = len(B) - 1
        if all(D_e_bar[i] == 0 for i in range(len(D_e_bar))):
            for d in range(max(6, l + 5), max_n + 2):
                cr = (C_unscaled[d - 2] * C_unscaled[d - 4]) / (C_unscaled[d - 3] ** 2)
                check(v2_frac(cr) == 0, f"Non-resonant cross-ratio v2 != 0 at d={d}")

    B_res = [Fraction(0), Fraction(1, 8), Fraction(1, 16)]
    e_res = Fraction(4)
    C_res = solve_bottom_rational(B_res, 64)
    Z_res = forced_Z_bits([0, 0, 1], 64)
    neg_in_11 = 0
    for n in range(3, 65):
        bstr = bin(n)[2:]
        check(Z_res[n] == (1 if bstr.startswith("11") else 0), f"Z_n != prefix 11 at n={n}")
        hn = C_res[n] * (e_res ** n)
        unit_n = (hn != 0 and v2_frac(hn) == 0)
        check(unit_n == bstr.startswith("10"), f"Unit != prefix 10 at n={n}")
        checked += 1
    for d in range(7, 65):
        prefs = [bin(d - k)[2:][:2] for k in (4, 3, 2)]
        cr = (C_res[d - 2] * C_res[d - 4]) / (C_res[d - 3] ** 2)
        if prefs == ["10", "10", "10"]:
            check(v2_frac(cr) == 0, f"Prefix 10 triple failed unit cross-ratio at d={d}")
        elif prefs == ["11", "11", "11"] and v2_frac(cr) < 0:
            neg_in_11 += 1
    check(neg_in_11 >= 2, "Expected negative cross-ratio valuation witnesses inside 11 intervals")
    return checked


def run_all_core_checks():
    c1 = mod1_foundation_and_nilpotent_clock()
    c2 = mod2_four_layers_and_deep_criterion()
    c3 = mod3_half_layer_odd_even_identities()
    c4 = mod4_shift_criterion_and_bounds()
    c5 = mod5_quadratic_defect_q_le_w()
    c6 = mod6_top_four_rows_pole_comparison()
    c7 = mod7_rational_bottom_clock_and_prefixes()
    return (c1, c2, c3, c4, c5, c6, c7)


MUTATIONS = [
    # Module 1 (4 mutations)
    ("MUT01_eqE_theta_sign", "term1 = poly_add(p2, tp2, -1)", "term1 = poly_add(p2, tp2, 1)"),
    ("MUT02_eq2_3t_coeff", "[Fraction(0), Fraction(3)], 1)", "[Fraction(0), Fraction(-3)], 1)"),
    ("MUT03_eq1_rhs_2cy", "z4p_scale(cy, z4_const(2))", "z4p_scale(cy, z4_const(-2))"),
    ("MUT04_nilpotent_mod_m_vs_mod2", "cb = z4_add(C_nil[n], bn, 1)", "cb = z4_add(C_nil[n], z4_const(z4_mod_m(bn)), 1)"),
    # Module 2 (4 mutations)
    ("MUT05_AS_poly_t_term", "lhs[1] ^= 1", "lhs[0] ^= 1"),
    ("MUT06_r1_R1_mod4_class", "if (pos & 3) == 1:", "if (pos & 3) == 3:"),
    ("MUT07_d3_formula_shift", "return d - ((d - 3) % 4)", "return d - ((d - 1) % 4)"),
    ("MUT08_zero_lb_even_ep", "d3_index(d_ep) == 2 * q_ep - 1", "d3_index(d_ep) + 2 < 2 * q_ep"),
    # Module 3 (4 mutations)
    ("MUT09_U_decomp_sign", "z4p_scale(K, theta), 1)", "z4p_scale(K, theta), -1)"),
    ("MUT10_eq3_odd_br_2A0", "z4p_scale(A0, z4_const(2))", "z4p_scale(A0, z4_const(-2))"),
    ("MUT11_eq5_drop_minus6Be", "z4p_scale(Be, z4_const(-6))", "z4p_scale(Be, z4_const(0))"),
    ("MUT12_eq5_wrong_Ksq_coeff", "z4p_add(z4p_mul(Ke, Ke), z4p_mul(Ko, Ko), 1), z4_const(6)", "z4p_add(z4p_mul(Ke, Ke), z4p_mul(Ko, Ko), 1), z4_const(4)"),
    # Module 4 (4 mutations)
    ("MUT13_f0_shift_allow_k_eq_2q", "return k > d and (s == 2 or (k < 2 * q and k > 2 * l))", "return k > d and (s == 2 or (k <= 2 * q and k > 2 * l))"),
    ("MUT14_f0_shift_allow_k2_eq_l", "return k > d and (s == 2 or (k < 2 * q and k > 2 * l))", "return k > d and (s == 2 or (k < 2 * q and k >= 2 * l))"),
    ("MUT15_m0_allow_equal_l", "while m <= l:", "while m < l:"),
    ("MUT16_shift_row_div4", "diff_div2 = z4_scale(z4_add(rk, lk, -1), Fraction(1, 2))", "diff_div2 = z4_scale(z4_add(rk, lk, -1), Fraction(1, 4))"),
    # Module 5 (4 mutations)
    ("MUT17_eq6_H2_theta_sign", "rhs += Fraction(n - 1) * conv_h2", "rhs += Fraction(1 - n) * conv_h2"),
    ("MUT18_eq7_num_q_minus_1", "Fraction(-6 * (q + 1), (2 * q - 1) * (4 * q - 1))", "Fraction(-6 * (q - 1), (2 * q - 1) * (4 * q - 1))"),
    ("MUT19_eq7_pos_sign", "Fraction(-6 * (q + 1), (2 * q - 1) * (4 * q - 1))", "Fraction(6 * (q + 1), (2 * q - 1) * (4 * q - 1))"),
    ("MUT20_witness_val_formula", "expected_v = 1 + v2_int(q + 1) - 2 * r", "expected_v = v2_int(q + 1) - 2 * r"),
    # Module 6 (4 mutations)
    ("MUT21_eq8_i2_const", "rhs = qf_add(rhs, (Fraction(3), Fraction(0)), 1)", "rhs = qf_add(rhs, (Fraction(-3), Fraction(0)), 1)"),
    ("MUT22_eq8_denom_M_plus_i", "mi = qf_add(M, (Fraction(i), Fraction(0)), -1)", "mi = qf_add(M, (Fraction(i), Fraction(0)), 1)"),
    ("MUT23_nu_formula_naive_min", "nu = -1 - vm2", "nu = -1 - min(delta, Fraction(1))"),
    ("MUT24_eq9_cr_missing_m1", "vals_u4[idx] == 2 * nu - 1 - vm4", "vals_u4[idx] == 2 * nu - vm4"),
    # Module 7 (4 mutations)
    ("MUT25_H0_K2_sign", "K[2] = 3 * e_val * e_val - Fraction(1)", "K[2] = 3 * e_val * e_val + Fraction(1)"),
    ("MUT26_eq10_drop_1plusx", "(xz_sq[n] if n < len(xz_sq) else 0) ^ x_de[n]", "0 ^ x_de[n]"),
    ("MUT27_clock_drop_Dbar", "clock_bit = 1 ^ D_bar[n] ^ Z[n]", "clock_bit = 1 ^ Z[n]"),
    ("MUT28_prefix_swap_10_11", "check(unit_n == bstr.startswith(\"10\")", "check(unit_n == bstr.startswith(\"11\")"),
]


def audit_self_hygiene(src_bytes, src_text):
    check(not src_bytes.startswith(b"\xef\xbb\xbf"), "UTF-8 BOM detected")
    check(b"\r\n" not in src_bytes and b"\r" not in src_bytes, "CR/CRLF detected")
    max_len = max(len(line) for line in src_bytes.split(b"\n"))
    check(max_len <= 240, f"Line length {max_len} B exceeds 240 B limit")

    tree = ast.parse(src_text)
    match_cls = getattr(ast, "Match", None)
    bad_t = "fl" + "oat"
    for node in ast.walk(tree):
        check(not isinstance(node, ast.Assert), "AST Assert forbidden")
        if match_cls is not None:
            check(not isinstance(node, match_cls), "AST Match forbidden")
        if isinstance(node, ast.Attribute):
            check(node.attr != "bit_count", "Python 3.10+ int.bit_count forbidden")
        if isinstance(node, ast.Constant):
            check(type(node.value).__name__ != bad_t, "Floating literal forbidden")
        if isinstance(node, ast.Name):
            check(node.id != bad_t, "Floating builtin forbidden")
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow):
            check(
                not (isinstance(node.right, ast.UnaryOp) and isinstance(node.right.op, ast.USub)),
                "Negative power neg_pow forbidden",
            )
    return max_len


def run_mutation_suite(src_text):
    check(len(MUTATIONS) >= 20, "Requires >= 20 mutations")
    head, sep, tail = src_text.partition("\nMUTATIONS = [\n")
    check(sep != "", "MUTATIONS table marker missing")
    killed = 0
    for name, old, new in MUTATIONS:
        occ = head.count(old)
        check(occ == 1, f"Mutation {name} target count={occ} != 1")
        mut_src = head.replace(old, new, 1) + sep + tail
        code_obj = compile(mut_src, f"<mut:{name}>", "exec")
        ns = {"__name__": "__mut_test__", "__file__": __file__}
        exec(code_obj, ns)
        caught = False
        try:
            ns["run_all_core_checks"]()
        except Exception:
            caught = True
        check(caught, f"SURVIVING MUTATION: {name}")
        killed += 1
    return killed


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")

    self_path = Path(__file__).resolve()
    src_bytes = self_path.read_bytes()
    src_text = src_bytes.decode("utf-8")
    max_line_b = audit_self_hygiene(src_bytes, src_text)
    counts = run_all_core_checks()
    killed = run_mutation_suite(src_text)
    self_sha = hashlib.sha256(src_bytes).hexdigest()

    sys.stdout.write("jc2_q_ge_w_plus_2_audit CLEANROOM ZERO-FLOAT VERIFIER: PASS\n")
    sys.stdout.write(f"SELF_BYTES={len(src_bytes)} MAX_LINE_BYTES={max_line_b} SELF_SHA256={self_sha}\n")
    sys.stdout.write(
        "CORE_COUNTS="
        f"M1:{counts[0]},M2:{counts[1]},M3:{counts[2]},M4:{counts[3]},"
        f"M5:{counts[4]},M6:{counts[5]},M7:{counts[6]}\n"
    )
    sys.stdout.write(f"MUTATIONS_KILLED={killed}/{len(MUTATIONS)}\n")


if __name__ == "__main__":
    main()
