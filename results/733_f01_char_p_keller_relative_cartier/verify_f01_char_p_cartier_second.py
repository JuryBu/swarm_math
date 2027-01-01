"""Standalone Zero-Float Verifier for Odd-Characteristic (p = 3, 5) Keller Cartier Algebras.

Verification Architecture and Explicit Scope:
  1. Proposition 1 (Cartier-Transpose Form of Gavrilov's Determinant & First-Order Blindness):
     - Exact symbolic fraction-free Bareiss elimination over F_p[x, y, z] for 1D (p = 3, 5),
       2D (9x9, p = 3, plus M_F = P * A_F), 3D (27x27, p = 3, both upper-triangular and
       coupled line-restricted maps), and 3D (125x125, p = 5) locking exponent 50 symbolically
       against finite-field order aliasing (such as 50 == 2 mod 24 on F_25^*).
     - Direct Lagrange and Vandermonde multipoint polynomial interpolation over F_9 and F_25
       (21-node degree-20 line interpolation for 2D p = 5).
     - Genuine 3D closed Kahler 1-form Cartier operator C : Omega^1_{R,cl} -> Omega^1_R
       checking C(f_i^(p-1) df_i) = df_i, top-form flux, and non-triangular adjugate
       3D Jacobian derivations [D_i, D_j] = 0, D_i^p = 0 on a non-invertible Keller map.
  2. Theorem 2 & 3C (Relative Cartier Operator Algebra, Universal Linear Trap Sigma & Depth Law):
     - Direct M_F homogeneous-block solver cross-checked against the inverse-free complement
       power formula T_beta(g) = C_3(g * F^((p-1)*1 - beta)) across all p^3 components.
     - Pure Dual Linear-Functional / Krylov Quotient-Kernel Annihilator Iteration in U_0^*:
       K_0 = {0}, K_{r+1} = ker(oplus_beta Pi_r T_beta^T), codim(K_r) = dim(U_r).
     - Grobner-free recursive Horner composition checking F(G(X)) = X and G(F(X)) = X, plus
       the universal globally-attained bound Sigma(F), cofactor bound D_*(F), boundary checks
       ((p, n) = (2, 1) D_* = Sigma = 1; odd-prime (2, 1) fixed-tuple radius 0), and ambient dims.
  3. Theorem 3A & 3B (GL_3(F_3) & O_3(F_5) Orbit-Stabilizer & 18-Variable Certificate):
     - Jordan-normalized 15-parameter (18-variable with x, y, z) linear-system discovery of
       the char-3 Nullstellensatz multipliers E_4 - c_2 E_1 - b_2 E_2 - (1 + c_2) E_3 = 2.
     - GL_3(F_3) (|G| = 11,232) orbit-stabilizer decomposition of the 729 nilpotent matrices
       in M_3(F_3) (1 + 104 + 624) and all 339 Frobenius-clean cubic Keller representatives
       (1 + 104 + 234 -> 339 * 3^9 = 6,672,537), canonical 2D plane sweep, full F_3^3 image
       histograms, and full F_9^3 fiber histograms (243 attained targets x multiplicity 3)
       for all 12 F_3^3-bijective hidden-Frobenius representatives.
     - O_3(F_5) (|G| = 240) orbit-stabilizer decomposition of all 145 F_5 quartic nilpotent
       Hessians (1 + 4*6 + 120 = 145), canonical isotropic-plane sweep (5^5 = 3,125),
       explicit GL_3(F_5) isotropic-flag triangularization on all 145 maps, and isotropic
       fixed-line exclusion of O_3(F_5) orthogonal triangularization on P = (x + 2y)^3 z.
     - Direct rational-fiber witness checks for Theorem 3C over F_3^3 and F_5^3, plus 2026
       Alpoge (Z and mod 5) and Huq-Kuruvilla (char 2 vs. p = 3, 5) controls.

Compliance:
  - Python 3.9+ stdlib only; 7-bit ASCII, zero shebang, zero float, zero ast.Div, zero assert,
    LF only, max line width <= 108, 49 AST-locked & exact-byte-diagnostic-locked on-disk
    mutations across 21 top-level functions (32 algorithm + 17 oracle/regression).
"""

import ast
import concurrent.futures
import hashlib
import json
import os
import subprocess
import sys
import tempfile


class VerificationError(ValueError):
    pass


def check(cond, code_msg):
    if not cond:
        raise VerificationError(str(code_msg))


# ---------------------------------------------------------------------------
# Packed 3D Monomial & Exact Modular Polynomial Arithmetic (Base-1024 Bitpack)
# m = (i << 20) | (j << 10) | k, supporting exponents 0..1023 per variable.
# ---------------------------------------------------------------------------

M_ZERO = 0
P_ONE = {0: 1}
P_X = {1 << 20: 1}
P_Y = {1 << 10: 1}
P_Z = {1: 1}


def pack_exp(i, j, k):
    return (i << 20) | (j << 10) | k


def unpack_exp(m):
    return (m >> 20), ((m >> 10) & 1023), (m & 1023)


def poly_mod_clean(a, p=None):
    out = {}
    for k, v in a.items():
        nv = (v % p) if (p is not None) else v
        if nv != 0:
            out[k] = nv
    return out


def poly_add_sub(a, b, sign_b, p=None):
    out = dict(a)
    for k, v in b.items():
        nv_sum = out.get(k, 0) + sign_b * v
        if p is not None:
            nv_sum %= p
        if nv_sum != 0:
            out[k] = nv_sum
        elif k in out:
            del out[k]
    return out


def poly_scale_mod(a, c, p=None):
    if p is not None:
        c %= p
    if c == 0 or not a:
        return {}
    out = {}
    for k, v in a.items():
        nv = (v * c) % p if (p is not None) else (v * c)
        if nv != 0:
            out[k] = nv
    return out


def poly_mul_mod(a, b, p=None):
    if not a or not b:
        return {}
    out = {}
    for ka, va in a.items():
        for kb, vb in b.items():
            k = ka + kb
            nv = out.get(k, 0) + va * vb
            if p is not None:
                nv %= p
            if nv != 0:
                out[k] = nv
            elif k in out:
                del out[k]
    return out


def poly_pow_mod(a, e, p=None):
    res = {0: 1}
    base = dict(a)
    exp = e
    while exp > 0:
        if exp & 1:
            res = poly_mul_mod(res, base, p)
        exp >>= 1
        if exp > 0:
            base = poly_mul_mod(base, base, p)
    return res


def poly_deriv_packed(a, var_idx, p=None):
    shift = (2 - var_idx) * 10
    step = 1 << shift
    out = {}
    for k, v in a.items():
        exp_v = (k >> shift) & 1023
        if exp_v > 0:
            nv = (v * exp_v) % p if (p is not None) else (v * exp_v)
            if nv != 0:
                out[k - step] = nv
    return out


def poly_total_deg(a):
    if not a:
        return 0
    best = 0
    for m in a:
        i, j, k = unpack_exp(m)
        s = i + j + k
        if s > best:
            best = s
    return best


def poly_inf_deg(a):
    if not a:
        return 0
    best = 0
    for m in a:
        i, j, k = unpack_exp(m)
        mx = i if i >= j else j
        if k > mx:
            mx = k
        if mx > best:
            best = mx
    return best


def poly_eval_fp(a, pt, p):
    x0, y0, z0 = pt
    acc = 0
    for m, v in a.items():
        i, j, k = unpack_exp(m)
        term = (pow(x0, i, p) * pow(y0, j, p) * pow(z0, k, p)) % p
        acc = (acc + v * term) % p
    return acc


def poly_exact_div(num, den, p):
    if not num:
        return {}
    check(bool(den), "ERR_EXACT_DIV_ZERO_DEN")
    lead_d = max(den.keys())
    di, dj, dk = unpack_exp(lead_d)
    inv_d = pow(den[lead_d], p - 2, p)
    rem = dict(num)
    quot = {}
    while rem:
        lead_r = max(rem.keys())
        ri, rj, rk = unpack_exp(lead_r)
        check(ri >= di and rj >= dj and rk >= dk, "ERR_EXACT_DIV_NON_DIVISIBLE")
        q_exp = lead_r - lead_d
        q_coeff = (rem[lead_r] * inv_d) % p
        quot[q_exp] = (quot.get(q_exp, 0) + q_coeff) % p
        for kd, vd in den.items():
            ke = kd + q_exp
            nv = (rem.get(ke, 0) - q_coeff * vd) % p
            if nv != 0:
                rem[ke] = nv
            elif ke in rem:
                del rem[ke]
        check((not rem) or (max(rem.keys()) < lead_r), "ERR_EXACT_DIV_STALL")
    return {k: v for k, v in quot.items() if v != 0}


def poly_bareiss_det(mat, p):
    n = len(mat)
    a_mat = [[dict(mat[r][c]) for c in range(n)] for r in range(n)]
    b_sign = 1
    prev_piv = {0: 1}
    for k in range(n - 1):
        if not a_mat[k][k]:
            piv = None
            for r in range(k + 1, n):
                if a_mat[r][k]:
                    piv = r
                    break
            if piv is None:
                return {}
            a_mat[k], a_mat[piv] = a_mat[piv], a_mat[k]
            b_sign = -b_sign
        akk = a_mat[k][k]
        same_piv = (akk == prev_piv)
        row_k = a_mat[k]
        for r in range(k + 1, n):
            ark = a_mat[r][k]
            if not ark:
                if not same_piv:
                    for c in range(k + 1, n):
                        if a_mat[r][c]:
                            prod_rc = poly_mul_mod(akk, a_mat[r][c], p)
                            a_mat[r][c] = poly_exact_div(prod_rc, prev_piv, p)
            else:
                for c in range(k + 1, n):
                    arc = a_mat[r][c]
                    akc = row_k[c]
                    if not arc and not akc:
                        continue
                    left = poly_mul_mod(akk, arc, p)
                    right = poly_mul_mod(ark, akc, p)
                    num = poly_add_sub(left, right, -1, p)
                    a_mat[r][c] = poly_exact_div(num, prev_piv, p)
                a_mat[r][k] = {}
        prev_piv = akk
    res = a_mat[n - 1][n - 1]
    if b_sign < 0:
        res = poly_scale_mod(res, p - 1, p)
    return res


def jacobian_3d(f_map, p=None):
    return [[poly_deriv_packed(f_map[r], c, p) for c in range(3)] for r in range(3)]


def det3_symbolic(m_mat, p=None):
    c0 = poly_add_sub(
        poly_mul_mod(m_mat[1][1], m_mat[2][2], p),
        poly_mul_mod(m_mat[1][2], m_mat[2][1], p),
        -1,
        p,
    )
    c1 = poly_add_sub(
        poly_mul_mod(m_mat[1][2], m_mat[2][0], p),
        poly_mul_mod(m_mat[1][0], m_mat[2][2], p),
        -1,
        p,
    )
    c2 = poly_add_sub(
        poly_mul_mod(m_mat[1][0], m_mat[2][1], p),
        poly_mul_mod(m_mat[1][1], m_mat[2][0], p),
        -1,
        p,
    )
    t0 = poly_mul_mod(m_mat[0][0], c0, p)
    t1 = poly_mul_mod(m_mat[0][1], c1, p)
    t2 = poly_mul_mod(m_mat[0][2], c2, p)
    return poly_add_sub(poly_add_sub(t0, t1, 1, p), t2, 1, p)


def adjugate_3x3_poly(m_mat, p):
    adj = [[{} for _ in range(3)] for _ in range(3)]
    for r in range(3):
        r1 = (r + 1) % 3
        r2 = (r + 2) % 3
        for c in range(3):
            c1 = (c + 1) % 3
            c2 = (c + 2) % 3
            cof = poly_add_sub(
                poly_mul_mod(m_mat[r1][c1], m_mat[r2][c2], p),
                poly_mul_mod(m_mat[r1][c2], m_mat[r2][c1], p),
                -1,
                p,
            )
            adj[c][r] = cof
    return adj


# ---------------------------------------------------------------------------
# Quadratic Extension Arithmetic F_{p^2} = F_p[t] / (t^2 - nonres) & Lagrange
# ---------------------------------------------------------------------------

def fp2_add(u, v, p):
    return ((u[0] + v[0]) % p, (u[1] + v[1]) % p)


def fp2_sub(u, v, p):
    return ((u[0] - v[0]) % p, (u[1] - v[1]) % p)


def fp2_neg(u, p):
    return ((-u[0]) % p, (-u[1]) % p)


def fp2_mul(u, v, p, nonres):
    re = (u[0] * v[0] + nonres * u[1] * v[1]) % p
    im = (u0_v1 := (u[0] * v[1] + u[1] * v[0]) % p)
    return (re, im)


def fp2_inv(u, p, nonres):
    norm = (u[0] * u[0] - nonres * u[1] * u[1]) % p
    check(norm != 0, "ERR_FP2_ZERO_INV")
    inv_n = pow(norm, p - 2, p)
    return ((u[0] * inv_n) % p, ((-u[1]) * inv_n) % p)


def fp2_pow(u, e, p, nonres):
    res = (1, 0)
    base = u
    exp = e
    while exp > 0:
        if exp & 1:
            res = fp2_mul(res, base, p, nonres)
        exp >>= 1
        if exp > 0:
            base = fp2_mul(base, base, p, nonres)
    return res


def fp2_eval_poly3(poly, pt_fp2, p, nonres):
    x, y, z = pt_fp2
    acc = (0, 0)
    for m, coeff in poly.items():
        i, j, k = unpack_exp(m)
        px = fp2_pow(x, i, p, nonres)
        py = fp2_pow(y, j, p, nonres)
        pz = fp2_pow(z, k, p, nonres)
        term = fp2_mul(fp2_mul(px, py, p, nonres), pz, p, nonres)
        c_val = coeff % p
        acc = fp2_add(acc, ((c_val * term[0]) % p, (c_val * term[1]) % p), p)
    return acc


def fp2_mat_det(mat, p, nonres):
    n = len(mat)
    a_mat = [list(row) for row in mat]
    det_val = (1, 0)
    sign = 1
    for col in range(n):
        piv = None
        for r in range(col, n):
            if a_mat[r][col] != (0, 0):
                piv = r
                break
        if piv is None:
            return (0, 0)
        if piv != col:
            a_mat[col], a_mat[piv] = a_mat[piv], a_mat[col]
            sign = -sign
        pv = a_mat[col][col]
        det_val = fp2_mul(det_val, pv, p, nonres)
        inv_pv = fp2_inv(pv, p, nonres)
        for r in range(col + 1, n):
            if a_mat[r][col] != (0, 0):
                fac = fp2_mul(a_mat[r][col], inv_pv, p, nonres)
                for c in range(col, n):
                    prod = fp2_mul(fac, a_mat[col][c], p, nonres)
                    a_mat[r][c] = fp2_sub(a_mat[r][c], prod, p)
    if sign < 0:
        det_val = fp2_neg(det_val, p)
    return det_val


def fp2_poly1d_mul(p1, p2, p, nonres):
    out = [(0, 0)] * (len(p1) + len(p2) - 1)
    for i, a in enumerate(p1):
        for j, b in enumerate(p2):
            out[i + j] = fp2_add(out[i + j], fp2_mul(a, b, p, nonres), p)
    return out


def fp2_lagrange_interp(xs, ys, p, nonres):
    n = len(xs)
    coeffs = [(0, 0)] * n
    for i in range(n):
        xi = xs[i]
        basis = [(1, 0)]
        denom = (1, 0)
        for j in range(n):
            if j != i:
                xj = xs[j]
                basis = fp2_poly1d_mul(basis, [fp2_neg(xj, p), (1, 0)], p, nonres)
                denom = fp2_mul(denom, fp2_sub(xi, xj, p), p, nonres)
        weight = fp2_mul(ys[i], fp2_inv(denom, p, nonres), p, nonres)
        for d in range(n):
            coeffs[d] = fp2_add(coeffs[d], fp2_mul(basis[d], weight, p, nonres), p)
    return coeffs

def fp2_vandermonde_interp(xs, ys, p, nonres):
    n = len(xs)
    aug = []
    for i in range(n):
        row = []
        cur = (1, 0)
        for _ in range(n):
            row.append(cur)
            cur = fp2_mul(cur, xs[i], p, nonres)
        row.append(ys[i])
        aug.append(row)
    for col in range(n):
        piv = next((r for r in range(col, n) if aug[r][col] != (0, 0)), None)
        check(piv is not None, "ERR_FP2_VANDERMONDE_SINGULAR")
        aug[col], aug[piv] = aug[piv], aug[col]
        inv_pv = fp2_inv(aug[col][col], p, nonres)
        aug[col] = [fp2_mul(val, inv_pv, p, nonres) for val in aug[col]]
        for r in range(n):
            if r != col and aug[r][col] != (0, 0):
                fac = aug[r][col]
                aug[r] = [
                    fp2_sub(aug[r][c], fp2_mul(fac, aug[col][c], p, nonres), p)
                    for c in range(n + 1)
                ]
    return [aug[r][n] for r in range(n)]



# ---------------------------------------------------------------------------
# Cartier Operators (Top-Form C_n & 3D Closed Kahler 1-Form C) & Horner Comp
# ---------------------------------------------------------------------------

def cartier_top_n(h, n_vars, p):
    c_res = p - 1
    out = {}
    for m, v in h.items():
        i, j, k = unpack_exp(m)
        ok = (i % p == c_res)
        if n_vars >= 2:
            ok = ok and (j % p == c_res)
        if n_vars >= 3:
            ok = ok and (k % p == c_res)
        if ok:
            ni = (i - c_res) // p
            nj = ((j - c_res) // p) if n_vars >= 2 else j
            nk = ((k - c_res) // p) if n_vars >= 3 else k
            nv = v % p
            if nv != 0:
                out[pack_exp(ni, nj, nk)] = nv
    return out


def cartier_omega1_3d(omega_1form, p):
    pm1 = p - 1
    pads = [pack_exp(0, pm1, pm1), pack_exp(pm1, 0, pm1), pack_exp(pm1, pm1, 0)]
    out = []
    for idx in range(3):
        padded = poly_mul_mod(omega_1form[idx], {pads[idx]: 1}, p)
        out.append(cartier_top_n(padded, 3, p))
    return out


def horner_compose_3d(g_map, f_map, p):
    fx, fy, fz = f_map[0], f_map[1], f_map[2]
    out = []
    for comp in range(3):
        by_x = {}
        for m, coeff in g_map[comp].items():
            i, j, k = unpack_exp(m)
            by_x.setdefault(i, {}).setdefault(j, {})[k] = coeff % p
        if not by_x:
            out.append({})
            continue
        max_i = max(by_x.keys())
        acc_x = {}
        for i in range(max_i, -1, -1):
            acc_x = poly_mul_mod(acc_x, fx, p)
            if i in by_x:
                by_y = by_x[i]
                max_j = max(by_y.keys())
                acc_y = {}
                for j in range(max_j, -1, -1):
                    acc_y = poly_mul_mod(acc_y, fy, p)
                    if j in by_y:
                        by_z = by_y[j]
                        max_k = max(by_z.keys())
                        acc_z = {}
                        for k in range(max_k, -1, -1):
                            acc_z = poly_mul_mod(acc_z, fz, p)
                            if k in by_z:
                                acc_z = poly_add_sub(acc_z, {0: by_z[k]}, 1, p)
                        acc_y = poly_add_sub(acc_y, acc_z, 1, p)
                acc_x = poly_add_sub(acc_x, acc_y, 1, p)
        out.append(acc_x)
    return out


# ---------------------------------------------------------------------------
# Direct M_F Solver & Pure Dual Linear-Functional / Krylov Cartier Core
# ---------------------------------------------------------------------------

def mat_inv_fp(mat, p):
    n = len(mat)
    aug = [
        [mat[r][c] % p for c in range(n)] + [1 if r == c else 0 for c in range(n)]
        for r in range(n)
    ]
    for col in range(n):
        piv = next((r for r in range(col, n) if aug[r][col] != 0), None)
        check(piv is not None, "ERR_MAT_INV_SINGULAR")
        aug[col], aug[piv] = aug[piv], aug[col]
        inv = pow(aug[col][col], p - 2, p)
        aug[col] = [(x * inv) % p for x in aug[col]]
        for r in range(n):
            if r != col and aug[r][col] != 0:
                fac = aug[r][col]
                aug[r] = [(aug[r][c] - fac * aug[col][c]) % p for c in range(2 * n)]
    return [row[n:] for row in aug]


def rref_rows_fp(rows, n_cols, p):
    if not rows:
        return [], []
    a_mat = [[x % p for x in row] for row in rows]
    m = len(a_mat)
    pivs = []
    rk = 0
    for col in range(n_cols):
        piv = next((r for r in range(rk, m) if a_mat[r][col] != 0), None)
        if piv is None:
            continue
        a_mat[rk], a_mat[piv] = a_mat[piv], a_mat[rk]
        inv = pow(a_mat[rk][col], p - 2, p)
        a_mat[rk] = [(x * inv) % p for x in a_mat[rk]]
        for r in range(m):
            if r != rk and a_mat[r][col] != 0:
                fac = a_mat[r][col]
                a_mat[r] = [(a_mat[r][c] - fac * a_mat[rk][c]) % p for c in range(n_cols)]
        pivs.append(col)
        rk += 1
        if rk == m:
            break
    return a_mat[:rk], pivs


def nullspace_rows_fp(rows, n_cols, p):
    ech, pivs = rref_rows_fp(rows, n_cols, p)
    piv_set = set(pivs)
    free_cols = [c for c in range(n_cols) if c not in piv_set]
    basis = []
    for fc in free_cols:
        vec = [0] * n_cols
        vec[fc] = 1
        for r_idx, pc in enumerate(pivs):
            vec[pc] = (-ech[r_idx][fc]) % p
        basis.append(vec)
    return basis


def build_direct_mf_solver(f_map, p):
    exps = [(a, b, c) for a in range(p) for b in range(p) for c in range(p)]
    n_dim = len(exps)
    pm1 = p - 1
    f_pows = [[P_ONE] for _ in range(3)]
    for v in range(3):
        for _ in range(1, p):
            f_pows[v].append(poly_mul_mod(f_pows[v][-1], f_map[v], p))
    m_f = [[{} for _ in range(n_dim)] for _ in range(n_dim)]
    max_d = 0
    for bi, (b0, b1, b2) in enumerate(exps):
        fb = poly_mul_mod(poly_mul_mod(f_pows[0][b0], f_pows[1][b1], p), f_pows[2][b2], p)
        for m, coeff in fb.items():
            i, j, k = unpack_exp(m)
            a0 = (pm1 - (i % p)) % p
            a1 = (pm1 - (j % p)) % p
            a2 = (pm1 - (k % p)) % p
            ai = (a0 * p + a1) * p + a2
            qi = (i + a0 - pm1) // p
            qj = (j + a1 - pm1) // p
            qk = (k + a2 - pm1) // p
            d = qi + qj + qk
            if d > max_d:
                max_d = d
            qm = pack_exp(qi, qj, qk)
            nv = (m_f[ai][bi].get(qm, 0) + coeff) % p
            if nv != 0:
                m_f[ai][bi][qm] = nv
            elif qm in m_f[ai][bi]:
                del m_f[ai][bi][qm]
    m0 = [[m_f[r][c].get(0, 0) for c in range(n_dim)] for r in range(n_dim)]
    m0_inv = mat_inv_fp(m0, p)
    m0_nz = [[(c, m0_inv[r][c]) for c in range(n_dim) if m0_inv[r][c] != 0] for r in range(n_dim)]
    m_deg = [[[] for _ in range(n_dim)] for _ in range(max_d + 1)]
    for r in range(n_dim):
        for c in range(n_dim):
            by_d = {}
            for qm, val in m_f[r][c].items():
                qi, qj, qk = unpack_exp(qm)
                d = qi + qj + qk
                if d > 0:
                    by_d.setdefault(d, {})[qm] = val
            for d, pd in by_d.items():
                m_deg[d][r].append((c, pd))
    sigma = sum(max(poly_total_deg(fi) - 1, 0) for fi in f_map)
    return n_dim, m_f, f_pows, m0_nz, m_deg, max_d, sigma


def apply_mf_rel_cartier(g_poly, solver, p, keep_const=False):
    n_dim, m_f, f_pows, m0_nz, m_deg, max_d, sigma = solver
    pm1 = p - 1
    rhs_deg = {}
    max_g = 0
    for m, coeff in g_poly.items():
        i, j, k = unpack_exp(m)
        a0 = (pm1 - (i % p)) % p
        a1 = (pm1 - (j % p)) % p
        a2 = (pm1 - (k % p)) % p
        ai = (a0 * p + a1) * p + a2
        qi = (i + a0 - pm1) // p
        qj = (j + a1 - pm1) // p
        qk = (k + a2 - pm1) // p
        d = qi + qj + qk
        if d > max_g:
            max_g = d
        rhs_deg.setdefault(d, {}).setdefault(ai, {})[pack_exp(qi, qj, qk)] = coeff % p
    d_cap = ((p - 1) * p * p * sigma) // 2 + max_g + 2
    h_deg = []
    z_streak = 0
    d = 0
    while d <= max_g or (max_d > 0 and z_streak < max_d):
        check(d <= d_cap, "ERR_REL_CARTIER_DEGREE_OVERFLOW")
        rd = rhs_deg.get(d, {})
        cur_rhs = [dict(rd.get(r, {})) for r in range(n_dim)]
        up = max_d if max_d < d else d
        for j in range(1, up + 1):
            mj = m_deg[j]
            hdj = h_deg[d - j]
            for r in range(n_dim):
                for c, mrc in mj[r]:
                    if hdj[c]:
                        prod_mc = poly_mul_mod(mrc, hdj[c], p)
                        cur_rhs[r] = poly_add_sub(cur_rhs[r], prod_mc, -1, p)
        hd = [{} for _ in range(n_dim)]
        any_nz = False
        for r in range(n_dim):
            acc = {}
            for c, inv_rc in m0_nz[r]:
                if cur_rhs[c]:
                    for qm, val in cur_rhs[c].items():
                        nv = (acc.get(qm, 0) + inv_rc * val) % p
                        if nv != 0:
                            acc[qm] = nv
                        elif qm in acc:
                            del acc[qm]
            hd[r] = acc
            if acc:
                any_nz = True
        h_deg.append(hd)
        if d >= max_g:
            z_streak = (z_streak + 1) if (not any_nz) else 0
        d += 1
    out = [{} for _ in range(n_dim)]
    for hd in h_deg:
        for b in range(n_dim):
            if hd[b]:
                out[b] = poly_add_sub(out[b], hd[b], 1, p)
    if not keep_const:
        for b in range(n_dim):
            if 0 in out[b]:
                del out[b][0]
    return out


def direct_complement_rel_cartier(g_poly, f_pows, p):
    pm1 = p - 1
    out = []
    for b0 in range(p):
        c0 = pm1 - b0
        for b1 in range(p):
            c1 = pm1 - b1
            f01 = poly_mul_mod(f_pows[0][c0], f_pows[1][c1], p)
            for b2 in range(p):
                c2 = pm1 - b2
                f_comp = poly_mul_mod(f01, f_pows[2][c2], p)
                out.append(cartier_top_n(poly_mul_mod(g_poly, f_comp, p), 3, p))
    return out


def dual_krylov_cartier_core(f_map, p):
    solver = build_direct_mf_solver(f_map, p)
    n_dim = solver[0]
    echelon = {}
    basis_list = []
    op_images = []

    def insert_vec(poly):
        cur = {k: v % p for k, v in poly.items() if k != 0 and (v % p) != 0}
        while cur:
            piv = max(cur.keys())
            if piv in echelon:
                fac = cur[piv]
                for k, bv in echelon[piv].items():
                    nv = (cur.get(k, 0) - fac * bv) % p
                    if nv != 0:
                        cur[k] = nv
                    elif k in cur:
                        del cur[k]
            else:
                inv = pow(cur[piv], p - 2, p)
                cur = {k: (v * inv) % p for k, v in cur.items()}
                echelon[piv] = cur
                basis_list.append((piv, cur))
                return

    for seed in (P_X, P_Y, P_Z):
        insert_vec(seed)
    q_idx = 0
    while q_idx < len(basis_list):
        _, b_poly = basis_list[q_idx]
        imgs = apply_mf_rel_cartier(b_poly, solver, p, keep_const=False)
        op_images.append(imgs)
        for im in imgs:
            if im:
                insert_vec(im)
        q_idx += 1

    m = len(basis_list)
    piv_to_idx = {basis_list[idx][0]: idx for idx in range(m)}

    def to_coords(poly):
        cur = dict(poly)
        vec = [0] * m
        while cur:
            piv = max(cur.keys())
            check(piv in piv_to_idx, "ERR_DUAL_KRYLOV_UNCLOSED_BASIS")
            idx = piv_to_idx[piv]
            c = cur[piv]
            vec[idx] = (vec[idx] + c) % p
            for k, bv in basis_list[idx][1].items():
                nv = (cur.get(k, 0) - c * bv) % p
                if nv != 0:
                    cur[k] = nv
                elif k in cur:
                    del cur[k]
        return vec

    # Build transpose matrices T_beta^T acting directly on dual space U_0^*!
    active_t_trans = []
    for beta in range(n_dim):
        if any(bool(op_images[i][beta]) for i in range(m)):
            cols = [to_coords(op_images[i][beta]) for i in range(m)]
            # (T_beta)_{row, col} = cols[col][row], so (T_beta^T)_{i, j} = cols[i][j]
            t_tr = [[cols[i][j] for j in range(m)] for i in range(m)]
            active_t_trans.append(t_tr)

    # Pure Dual Krylov Quotient-Kernel Iteration:
    # K_0 = {0} subset U_0^*; Pi_r : U_0^* -> U_0^* / K_r from RREF(K_r);
    # K_{r+1} = ker(oplus_beta (Pi_r * T_beta^T)).
    k_ech = []
    k_pivs = []
    codim_chain = [m]
    while True:
        piv_set = set(k_pivs)
        quot_cols = [c for c in range(m) if c not in piv_set]
        if not quot_cols:
            break
        pi_mat = []
        for q in quot_cols:
            prow = [0] * m
            prow[q] = 1
            for r_idx, pc in enumerate(k_pivs):
                prow[pc] = (-k_ech[r_idx][q]) % p
            pi_mat.append(prow)
        stacked = []
        for t_tr in active_t_trans:
            for prow in pi_mat:
                srow = [
                    sum(prow[mid] * t_tr[mid][col] for mid in range(m)) % p
                    for col in range(m)
                ]
                if any(srow):
                    stacked.append(srow)
        k_next_raw = nullspace_rows_fp(stacked, m, p)
        k_next_ech, k_next_pivs = rref_rows_fp(k_next_raw, m, p)
        codim_next = m - len(k_next_ech)
        codim_chain.append(codim_next)
        if len(k_next_ech) == len(k_ech) or codim_next == 0:
            k_ech, k_pivs = k_next_ech, k_next_pivs
            break
        k_ech, k_pivs = k_next_ech, k_next_pivs

    core_vecs = nullspace_rows_fp(k_ech, m, p)
    core_polys = []
    for vec in core_vecs:
        acc = {}
        for idx, c in enumerate(vec):
            if c != 0:
                acc = poly_add_sub(acc, poly_scale_mod(basis_list[idx][1], c, p), 1, p)
        core_polys.append(acc)
    return codim_chain, core_polys


def int_log_p(val, p):
    check(val >= 1, "ERR_LOG_P_DOMAIN")
    r = 0
    cur = val
    while cur >= p:
        cur //= p
        r += 1
    return r


def build_nagata_endomorphism(delta, p):
    d2 = poly_mul_mod(delta, delta, p)
    two_y_d = poly_scale_mod(poly_mul_mod(P_Y, delta, p), 2, p)
    f1 = poly_add_sub(poly_add_sub(P_X, two_y_d, -1, p), poly_mul_mod(P_Z, d2, p), -1, p)
    f2 = poly_add_sub(P_Y, poly_mul_mod(P_Z, delta, p), 1, p)
    return [f1, f2, P_Z]


def build_nagata_inverse(delta, p):
    d2 = poly_mul_mod(delta, delta, p)
    two_y_d = poly_scale_mod(poly_mul_mod(P_Y, delta, p), 2, p)
    g1 = poly_add_sub(poly_add_sub(P_X, two_y_d, 1, p), poly_mul_mod(P_Z, d2, p), -1, p)
    g2 = poly_add_sub(P_Y, poly_mul_mod(P_Z, delta, p), -1, p)
    return [g1, g2, P_Z]


def build_alpoge_2026_z():
    xy = poly_mul_mod(P_X, P_Y)
    u = poly_add_sub(P_ONE, xy, 1)
    w = poly_add_sub(poly_scale_mod(P_ONE, 4), poly_scale_mod(xy, 3), 1)
    f1 = poly_add_sub(
        poly_mul_mod(poly_pow_mod(u, 3), P_Z),
        poly_mul_mod(poly_pow_mod(P_Y, 2), poly_mul_mod(u, w)),
        1,
    )
    f2 = poly_add_sub(
        P_Y,
        poly_add_sub(
            poly_mul_mod(poly_scale_mod(P_X, 3), poly_mul_mod(poly_pow_mod(u, 2), P_Z)),
            poly_mul_mod(poly_scale_mod(P_X, 3), poly_mul_mod(poly_pow_mod(P_Y, 2), w)),
            1,
        ),
        1,
    )
    f3 = poly_add_sub(
        poly_add_sub(poly_scale_mod(P_X, 2), poly_mul_mod(poly_scale_mod(P_X, 3), xy), -1),
        poly_mul_mod(poly_pow_mod(P_X, 3), P_Z),
        -1,
    )
    return [f1, f2, f3]


# ---------------------------------------------------------------------------
# Suite S1: Theorem 1 -- Bareiss Symbolic det(M_F), F_{p^2} Lagrange & 3D Blindness
# ---------------------------------------------------------------------------

def verify_s1_cartier_determinant_and_blindness():
    # 1. 1D symbolic Bareiss det(M_F) for BOTH p = 3 (3x3) and p = 5 (5x5)!
    for p in (3, 5):
        sgn1 = (p - 1) if ((p * (p - 1)) // 2) % 2 == 1 else 1
        exp1 = (p - 1) // 2
        f1 = poly_add_sub(
            poly_add_sub(P_X, {pack_exp(2, 0, 0): 2}, 1, p),
            {pack_exp(p, 0, 0): 1},
            1,
            p,
        )
        df1 = poly_deriv_packed(f1, 0, p)
        fpows = [poly_pow_mod(f1, b, p) for b in range(p)]
        m1 = [
            [cartier_top_n(poly_mul_mod({pack_exp(a, 0, 0): 1}, fpows[b], p), 1, p) for b in range(p)]
            for a in range(p)
        ]
        det1 = poly_bareiss_det(m1, p)
        rhs1 = poly_scale_mod(poly_pow_mod(df1, exp1, p), sgn1, p)
        check(det1 == rhs1, "ERR_S1_1D_BAREISS_DET")

    # 2. 2D (9x9, p=3) exact symbolic Bareiss det(M_F) AND M_F == P * A_F check
    f2_p3 = [
        poly_add_sub(P_X, poly_pow_mod(P_Y, 2, 3), 1, 3),
        poly_add_sub(P_Y, poly_pow_mod(P_X, 2, 3), 1, 3),
    ]
    exps2_p3 = [(a, b) for a in range(3) for b in range(3)]
    m2 = [[{} for _ in range(9)] for _ in range(9)]
    a2 = [[{} for _ in range(9)] for _ in range(9)]
    for bi, (b0, b1) in enumerate(exps2_p3):
        fb = poly_mul_mod(poly_pow_mod(f2_p3[0], b0, 3), poly_pow_mod(f2_p3[1], b1, 3), 3)
        for m, coeff in fb.items():
            i, j, _ = unpack_exp(m)
            gi = (i % 3) * 3 + (j % 3)
            a2[gi][bi][pack_exp(i // 3, j // 3, 0)] = coeff
        for ai, (a0, a1) in enumerate(exps2_p3):
            m2[ai][bi] = cartier_top_n(poly_mul_mod({pack_exp(a0, a1, 0): 1}, fb, 3), 2, 3)
    for ai in range(9):
        for bi in range(9):
            check(m2[ai][bi] == a2[8 - ai][bi], "ERR_S1_MF_PAF_FACTORIZATION")
    det2_sym = poly_bareiss_det(m2, 3)
    jf2_p3 = poly_add_sub(P_ONE, poly_mul_mod(P_X, P_Y, 3), -1, 3)
    check(det2_sym == poly_pow_mod(jf2_p3, 3, 3), "ERR_S1_2D_BAREISS_DET")

    # 3. 3D (27x27, p=3) exact symbolic Bareiss det(M_F) = 2 * (det JF)^9 over F_3[x,y,z]
    exp_3d_p3 = 9
    sgn_3d_p3 = 2
    f3_nonkeller = [
        poly_add_sub(P_X, poly_mul_mod(P_X, P_Z, 3), 1, 3),
        poly_add_sub(P_Y, poly_mul_mod(P_X, P_Y, 3), 1, 3),
        P_Z,
    ]
    jf3_nk = det3_symbolic(jacobian_3d(f3_nonkeller, 3), 3)
    exps3_p3 = [(a, b, c) for a in range(3) for b in range(3) for c in range(3)]
    m3_nk = [[{} for _ in range(27)] for _ in range(27)]
    for bi, (b0, b1, b2) in enumerate(exps3_p3):
        fb = poly_mul_mod(
            poly_mul_mod(poly_pow_mod(f3_nonkeller[0], b0, 3), poly_pow_mod(f3_nonkeller[1], b1, 3), 3),
            poly_pow_mod(f3_nonkeller[2], b2, 3),
            3,
        )
        for ai, (a0, a1, a2) in enumerate(exps3_p3):
            m3_nk[ai][bi] = cartier_top_n(poly_mul_mod({pack_exp(a0, a1, a2): 1}, fb, 3), 3, 3)
    det3_sym = poly_bareiss_det(m3_nk, 3)
    rhs3_sym = poly_scale_mod(poly_pow_mod(jf3_nk, exp_3d_p3, 3), sgn_3d_p3, 3)
    check(det3_sym == rhs3_sym, "ERR_S1_3D_BAREISS_DET")

    # 4. Direct Lagrange Multipoint Interpolation over F_9 (p=3, nonres=-1=2) and F_25 (p=5, nonres=2)
    # Over F_9: 7-point Lagrange interpolation of degree-6 det(M_F) along x(s)=1+t*s, y(s)=t+2*s
    nodes_f9 = [(a, b) for a in range(3) for b in range(3)][:7]
    ys_lhs9 = []
    ys_rhs9 = []
    for s in nodes_f9:
        x9s = fp2_add((1, 0), fp2_mul((0, 1), s, 3, 2), 3)
        y9s = fp2_add((0, 1), fp2_mul((2, 0), s, 3, 2), 3)
        pt9 = (x9s, y9s, (0, 0))
        m_eval = [[fp2_eval_poly3(m2[r][c], pt9, 3, 2) for c in range(9)] for r in range(9)]
        ys_lhs9.append(fp2_mat_det(m_eval, 3, 2))
        ys_rhs9.append(fp2_pow(fp2_eval_poly3(jf2_p3, pt9, 3, 2), 3, 3, 2))
    poly_lhs9 = fp2_lagrange_interp(nodes_f9, ys_lhs9, 3, 2)
    poly_rhs9 = fp2_lagrange_interp(nodes_f9, ys_rhs9, 3, 2)
    check(poly_lhs9 == poly_rhs9 and poly_lhs9[6] != (0, 0), "ERR_S1_F9_LAGRANGE_INTERP")
    vand_lhs9 = fp2_vandermonde_interp(nodes_f9, ys_lhs9, 3, 2)
    check(vand_lhs9 == poly_lhs9, "ERR_S1_F9_VANDERMONDE_MATCH")

    # Coupled 3D quadratic non-Keller map (x+yz, y+zx, z+xy) at p=3: symbolic 27x27 Bareiss on
    # line (x, y, z) = (1+z, z, 2z) in F_3[z] (restricted det deg 27, locking exp=9 without
    # F_9 order aliasing) plus quadratic-extension F_9 evaluation.
    f3_coupled_nk = [
        poly_add_sub(P_X, poly_mul_mod(P_Y, P_Z, 3), 1, 3),
        poly_add_sub(P_Y, poly_mul_mod(P_Z, P_X, 3), 1, 3),
        poly_add_sub(P_Z, poly_mul_mod(P_X, P_Y, 3), 1, 3),
    ]
    jf3_cnk = det3_symbolic(jacobian_3d(f3_coupled_nk, 3), 3)
    m3_cnk = [[{} for _ in range(27)] for _ in range(27)]
    for bi, (b0, b1, b2) in enumerate(exps3_p3):
        fb = poly_mul_mod(
            poly_mul_mod(poly_pow_mod(f3_coupled_nk[0], b0, 3), poly_pow_mod(f3_coupled_nk[1], b1, 3), 3),
            poly_pow_mod(f3_coupled_nk[2], b2, 3),
            3,
        )
        for ai, (a0, a1, a2) in enumerate(exps3_p3):
            m3_cnk[ai][bi] = cartier_top_n(poly_mul_mod({pack_exp(a0, a1, a2): 1}, fb, 3), 3, 3)
    line_p3 = [poly_add_sub(P_ONE, P_Z, 1, 3), P_Z, poly_scale_mod(P_Z, 2, 3)]
    m3_cnk_line = [
        [
            horner_compose_3d([m3_cnk[r][c], {}, {}], line_p3, 3)[0] if m3_cnk[r][c] else {}
            for c in range(27)
        ]
        for r in range(27)
    ]
    det3_cnk_line = poly_bareiss_det(m3_cnk_line, 3)
    jf3_cnk_line = horner_compose_3d([jf3_cnk, {}, {}], line_p3, 3)[0]
    rhs3_cnk_line = poly_scale_mod(poly_pow_mod(jf3_cnk_line, exp_3d_p3, 3), sgn_3d_p3, 3)
    check(
        det3_cnk_line == rhs3_cnk_line and poly_total_deg(det3_cnk_line) == 27,
        "ERR_S1_3D_P3_COUPLED_LINE_BAREISS",
    )
    pt9_3d = ((1, 1), (0, 0), (0, 0))
    m3_eval9 = [[fp2_eval_poly3(m3_cnk[r][c], pt9_3d, 3, 2) for c in range(27)] for r in range(27)]
    lhs9_3d = fp2_mat_det(m3_eval9, 3, 2)
    rhs9_3d = fp2_mul((sgn_3d_p3, 0), fp2_pow(fp2_eval_poly3(jf3_cnk, pt9_3d, 3, 2), exp_3d_p3, 3, 2), 3, 2)
    check(lhs9_3d == rhs9_3d, "ERR_S1_3D_F9_EVAL_CHECK")

    # Over F_25 (p=5, nonres=2): 21-point Lagrange interpolation of 25x25 Cartier matrix det(M_F)
    # F = (x + x*y, y + x^2), det JF = 1 + y - 2x^2, along F_25 line (deg 20 < 25, 21 nodes)
    exp_2d_p5 = 10
    f2_p5 = [
        poly_add_sub(P_X, poly_mul_mod(P_X, P_Y, 5), 1, 5),
        poly_add_sub(P_Y, poly_pow_mod(P_X, 2, 5), 1, 5),
    ]
    two_x2 = poly_scale_mod(poly_pow_mod(P_X, 2, 5), 2, 5)
    jf2_p5 = poly_add_sub(poly_add_sub(P_ONE, P_Y, 1, 5), two_x2, -1, 5)
    exps2_p5 = [(a, b) for a in range(5) for b in range(5)]
    m2_p5 = [[{} for _ in range(25)] for _ in range(25)]
    for bi, (b0, b1) in enumerate(exps2_p5):
        fb = poly_mul_mod(poly_pow_mod(f2_p5[0], b0, 5), poly_pow_mod(f2_p5[1], b1, 5), 5)
        for ai, (a0, a1) in enumerate(exps2_p5):
            m2_p5[ai][bi] = cartier_top_n(poly_mul_mod({pack_exp(a0, a1, 0): 1}, fb, 5), 2, 5)
    nodes_f25 = [(a, b) for a in range(5) for b in range(5)][:21]
    ys_lhs25 = []
    ys_rhs25 = []
    for s in nodes_f25:
        pt25 = (fp2_add((0, 1), s, 5), fp2_add((1, 1), fp2_mul((2, 1), s, 5, 2), 5, ), (0, 0))
        m_ev25 = [[fp2_eval_poly3(m2_p5[r][c], pt25, 5, 2) for c in range(25)] for r in range(25)]
        ys_lhs25.append(fp2_mat_det(m_ev25, 5, 2))
        ys_rhs25.append(fp2_pow(fp2_eval_poly3(jf2_p5, pt25, 5, 2), exp_2d_p5, 5, 2))
    poly_lhs25 = fp2_lagrange_interp(nodes_f25, ys_lhs25, 5, 2)
    poly_rhs25 = fp2_lagrange_interp(nodes_f25, ys_rhs25, 5, 2)
    check(poly_lhs25 == poly_rhs25 and poly_lhs25[20] != (0, 0), "ERR_S1_F25_LAGRANGE_INTERP")
    vand_lhs25 = fp2_vandermonde_interp(nodes_f25, ys_lhs25, 5, 2)
    check(vand_lhs25 == poly_lhs25, "ERR_S1_F25_VANDERMONDE_MATCH")

    # 3D p=5 (125x125) exact symbolic Bareiss over F_5[z]: F = ((1+z)x, y+z, z), det JF = 1+z,
    # certifying det(M_F) = (1+z)^50 = 1 + 2z^25 + z^50 in F_5[z] (eliminates F_25^* aliasing 50==2 mod 24)
    exp_3d_p5 = 50
    f3_p5_nk = [poly_add_sub(P_X, poly_mul_mod(P_X, P_Z, 5), 1, 5), poly_add_sub(P_Y, P_Z, 1, 5), P_Z]
    jf3_p5_nk = poly_add_sub(P_ONE, P_Z, 1, 5)
    exps3_p5 = [(a, b, c) for a in range(5) for b in range(5) for c in range(5)]
    fp5_nk = [[poly_pow_mod(f3_p5_nk[v], b, 5) for b in range(5)] for v in range(3)]
    m125_sym = [[{} for _ in range(125)] for _ in range(125)]
    for bi, (b0, b1, b2) in enumerate(exps3_p5):
        fb5 = poly_mul_mod(poly_mul_mod(fp5_nk[0][b0], fp5_nk[1][b1], 5), fp5_nk[2][b2], 5)
        for m, coeff in fb5.items():
            i, j, k = unpack_exp(m)
            a0, a1, a2 = (4 - (i % 5)) % 5, (4 - (j % 5)) % 5, (4 - (k % 5)) % 5
            ai = (a0 * 5 + a1) * 5 + a2
            qm = pack_exp((i + a0 - 4) // 5, (j + a1 - 4) // 5, (k + a2 - 4) // 5)
            nv = (m125_sym[ai][bi].get(qm, 0) + coeff) % 5
            if nv != 0:
                m125_sym[ai][bi][qm] = nv
            elif qm in m125_sym[ai][bi]:
                del m125_sym[ai][bi][qm]
    det125_sym = poly_bareiss_det(m125_sym, 5)
    rhs125_sym = poly_pow_mod(jf3_p5_nk, exp_3d_p5, 5)
    check(
        det125_sym == rhs125_sym and poly_total_deg(det125_sym) == 50,
        "ERR_S1_3D_P5_SYM_EXP50_LOCK",
    )

    # 5. First-Order Blindness on Non-Triangular Non-Invertible 3D Keller Map (p=3,
    # component-span-rank-2 cubic): top-form flux, genuine 3D Kahler 1-form C(f_i^2 df_i) = df_i,
    # and adjugate [D_i, D_j] = 0, D_i^3 = 0!
    h_r2_a = {
        pack_exp(0, 2, 1): 1,
        pack_exp(1, 1, 1): 2,
        pack_exp(1, 2, 0): 1,
        pack_exp(2, 0, 1): 1,
        pack_exp(2, 1, 0): 2,
    }
    h_r2_c = {
        pack_exp(0, 1, 2): 1,
        pack_exp(0, 2, 1): 2,
        pack_exp(1, 0, 2): 1,
        pack_exp(1, 2, 0): 2,
        pack_exp(2, 0, 1): 1,
        pack_exp(2, 1, 0): 2,
    }
    f_blind = [
        poly_add_sub(P_X, h_r2_a, 1, 3),
        poly_add_sub(P_Y, h_r2_a, 1, 3),
        poly_add_sub(P_Z, h_r2_c, 1, 3),
    ]
    jf_b = jacobian_3d(f_blind, 3)
    check(det3_symbolic(jf_b, 3) == P_ONE, "ERR_S1_BLIND_NOT_KELLER")

    for b0, b1, b2 in exps3_p3:
        fb = poly_mul_mod(
            poly_mul_mod(poly_pow_mod(f_blind[0], b0, 3), poly_pow_mod(f_blind[1], b1, 3), 3),
            poly_pow_mod(f_blind[2], b2, 3),
            3,
        )
        expected_flux = P_ONE if (b0, b1, b2) == (2, 2, 2) else {}
        check(cartier_top_n(fb, 3, 3) == expected_flux, "ERR_S1_TOP_FORM_FLUX")

    for comp in range(3):
        fi = f_blind[comp]
        fi2 = poly_mul_mod(fi, fi, 3)
        dfi = [poly_deriv_packed(fi, j, 3) for j in range(3)]
        log_num_form = [poly_mul_mod(fi2, dfi[j], 3) for j in range(3)]
        check(cartier_omega1_3d(log_num_form, 3) == dfi, "ERR_S1_3D_KAHLER_LOG_INVARIANCE")

    jf_inv = adjugate_3x3_poly(jf_b, 3)

    def apply_deriv(idx, g):
        acc = {}
        for k_var in range(3):
            if jf_inv[k_var][idx]:
                term = poly_mul_mod(jf_inv[k_var][idx], poly_deriv_packed(g, k_var, 3), 3)
                acc = poly_add_sub(acc, term, 1, 3)
        return acc

    for i_idx in range(3):
        for j_idx in range(3):
            exp_kr = P_ONE if i_idx == j_idx else {}
            check(apply_deriv(i_idx, f_blind[j_idx]) == exp_kr, "ERR_S1_DUAL_DERIV_KRONEGGER")
            for coord in (P_X, P_Y, P_Z):
                comm = poly_add_sub(
                    apply_deriv(i_idx, apply_deriv(j_idx, coord)),
                    apply_deriv(j_idx, apply_deriv(i_idx, coord)),
                    -1,
                    3,
                )
                check(comm == {}, "ERR_S1_DERIV_COMMUTATOR")
        for coord in (P_X, P_Y, P_Z):
            d3 = apply_deriv(i_idx, apply_deriv(i_idx, apply_deriv(i_idx, coord)))
            check(d3 == {}, "ERR_S1_NONZERO_P_CURVATURE")

    return {
        "bareiss_symbolic_verified": [
            "1D_p3_3x3",
            "1D_p5_5x5",
            "2D_p3_9x9",
            "3D_p3_27x27",
            "3D_p3_coupled_line_27x27_deg27",
            "3D_p5_125x125_deg50_in_F5z",
        ],
        "fp2_lagrange_and_vandermonde": ["F9_deg6_7pt", "F9_3D_eval", "F25_deg20_21pt"],
        "kahler_3d_log_forms_and_p_curvature": True,
    }


# ---------------------------------------------------------------------------
# Suite S2: Theorem 2 & 3C -- Dual Krylov Cartier Core, Odd Degree Trap & Horner
# ---------------------------------------------------------------------------

def verify_s2_dual_krylov_and_depth_law():
    id3 = [P_X, P_Y, P_Z]
    d3 = poly_add_sub(poly_mul_mod(P_X, P_Z, 3), poly_mul_mod(P_Y, P_Y, 3), 1, 3)
    nag3 = build_nagata_endomorphism(d3, 3)
    nag3_g = build_nagata_inverse(d3, 3)
    d3_z3 = poly_add_sub(d3, {pack_exp(0, 0, 3): 1}, 1, 3)
    nag3_z3 = build_nagata_endomorphism(d3_z3, 3)
    nag3_z3_g = build_nagata_inverse(d3_z3, 3)
    d3_x3 = poly_add_sub(d3, {pack_exp(3, 0, 0): 1}, 1, 3)
    nag3_x3 = build_nagata_endomorphism(d3_x3, 3)

    rk1_inv = [P_X, P_Y, poly_add_sub(P_Z, {pack_exp(2, 1, 0): 1}, 1, 3)]
    rk1_inv_g = [P_X, P_Y, poly_add_sub(P_Z, {pack_exp(2, 1, 0): 1}, -1, 3)]
    h_hid = {
        pack_exp(0, 2, 1): 1,
        pack_exp(1, 1, 1): 1,
        pack_exp(1, 2, 0): 2,
        pack_exp(2, 0, 1): 1,
        pack_exp(2, 1, 0): 2,
    }
    rk1_hid = [poly_add_sub(id3[i], h_hid, 1, 3) for i in range(3)]
    h_r2_1 = {
        pack_exp(0, 2, 1): 1,
        pack_exp(1, 1, 1): 2,
        pack_exp(1, 2, 0): 1,
        pack_exp(2, 0, 1): 1,
        pack_exp(2, 1, 0): 2,
    }
    h_r2_3 = {
        pack_exp(0, 1, 2): 1,
        pack_exp(0, 2, 1): 2,
        pack_exp(1, 0, 2): 1,
        pack_exp(1, 2, 0): 2,
        pack_exp(2, 0, 1): 1,
        pack_exp(2, 1, 0): 2,
    }
    rk2_3d = [
        poly_add_sub(P_X, h_r2_1, 1, 3),
        poly_add_sub(P_Y, h_r2_1, 1, 3),
        poly_add_sub(P_Z, h_r2_3, 1, 3),
    ]
    hess3_9 = [
        poly_add_sub(P_X, {pack_exp(0, 3, 0): 1}, 1, 3),
        poly_add_sub(P_Y, {pack_exp(0, 0, 3): 1}, 1, 3),
        P_Z,
    ]
    hess3_9_g = [
        poly_add_sub(poly_add_sub(P_X, {pack_exp(0, 3, 0): 1}, -1, 3), {pack_exp(0, 0, 9): 1}, 1, 3),
        poly_add_sub(P_Y, {pack_exp(0, 0, 3): 1}, -1, 3),
        P_Z,
    ]
    hess3_klein = [
        poly_add_sub(P_X, {pack_exp(0, 0, 3): 1}, 1, 3),
        poly_add_sub(P_Y, {pack_exp(3, 0, 0): 1}, 1, 3),
        poly_add_sub(P_Z, {pack_exp(0, 3, 0): 1}, 1, 3),
    ]
    alp_z = build_alpoge_2026_z()
    alp3 = [poly_mod_clean(fi, 3) for fi in alp_z]

    u5 = poly_add_sub(P_X, poly_scale_mod(P_Y, 2, 5), 1, 5)
    p_h5 = poly_mul_mod(poly_pow_mod(u5, 3, 5), P_Z, 5)
    f_h5 = [poly_add_sub(id3[i], poly_deriv_packed(p_h5, i, 5), 1, 5) for i in range(3)]
    u5_3 = poly_pow_mod(u5, 3, 5)
    z_or = poly_add_sub(P_Z, u5_3, -1, 5)
    u5_2_z = poly_mul_mod(poly_pow_mod(u5, 2, 5), z_or, 5)
    f_h5_g = [
        poly_add_sub(P_X, poly_scale_mod(u5_2_z, 3, 5), -1, 5),
        poly_add_sub(P_Y, u5_2_z, -1, 5),
        poly_add_sub(P_Z, u5_3, -1, 5),
    ]
    cub5_9 = [
        poly_add_sub(P_X, {pack_exp(0, 3, 0): 1}, 1, 5),
        poly_add_sub(P_Y, {pack_exp(0, 0, 3): 1}, 1, 5),
        P_Z,
    ]
    ymz3 = poly_add_sub(P_Y, {pack_exp(0, 0, 3): 1}, -1, 5)
    cub5_9_g = [poly_add_sub(P_X, poly_pow_mod(ymz3, 3, 5), -1, 5), ymz3, P_Z]

    d5 = poly_add_sub(poly_mul_mod(P_X, P_Z, 5), poly_mul_mod(P_Y, P_Y, 5), 1, 5)
    nag5 = build_nagata_endomorphism(d5, 5)
    nag5_g = build_nagata_inverse(d5, 5)
    d5_z5 = poly_add_sub(d5, {pack_exp(0, 0, 5): 1}, 1, 5)
    nag5_z5 = build_nagata_endomorphism(d5_z5, 5)
    nag5_z5_g = build_nagata_inverse(d5_z5, 5)
    d5_x5 = poly_add_sub(d5, {pack_exp(5, 0, 0): 1}, 1, 5)
    nag5_x5 = build_nagata_endomorphism(d5_x5, 5)
    coup5 = [
        poly_add_sub(P_X, {pack_exp(5, 0, 0): 1, pack_exp(0, 1, 2): 1}, 1, 5),
        poly_add_sub(P_Y, {pack_exp(0, 0, 2): 1}, 1, 5),
        P_Z,
    ]
    alp5 = [
        poly_mod_clean(alp_z[0], 5),
        poly_mod_clean(alp_z[1], 5),
        poly_scale_mod(poly_mod_clean(alp_z[2], 5), 2, 5),
    ]

    benchmarks = [
        (3, "nagata_p3", nag3, nag3_g, [4, 2, 0], 0),
        (3, "nagata_z3_p3", nag3_z3, nag3_z3_g, [5, 3, 0], 0),
        (3, "nagata_anick_x3_p3", nag3_x3, None, [9, 9], 9),
        (3, "clean_cubic_rk1_inv_p3", rk1_inv, rk1_inv_g, [3, 0], 0),
        (3, "clean_cubic_rk1_hidden_frob_p3", rk1_hid, None, [4, 1, 1], 1),
        (3, "clean_cubic_rk2_noninv_p3", rk2_3d, None, [15, 15], 15),
        (3, "quartic_hess_inv_deg9_p3", hess3_9, hess3_9_g, [3, 2, 1, 0], 0),
        (3, "quartic_hess_klein_noninv_p3", hess3_klein, None, [3, 3], 3),
        (3, "alpoge_2026_mod3", alp3, None, [4, 3, 2, 2], 2),
        (5, "quartic_hess_idx3_inv_p5", f_h5, f_h5_g, [3, 1, 0], 0),
        (5, "cubic_homog_gabber9_inv_p5", cub5_9, cub5_9_g, [3, 1, 0], 0),
        (5, "nagata_p5", nag5, nag5_g, [3, 0], 0),
        (5, "nagata_z5_p5", nag5_z5, nag5_z5_g, [4, 2, 0], 0),
        (5, "nagata_anick_x5_p5", nag5_x5, None, [22, 22], 22),
        (5, "coupled_deg5_noninv_p5", coup5, None, [3, 1, 1], 1),
        (5, "alpoge_2026_mod5_separable", alp5, None, [7, 5, 3, 3], 3),
    ]

    ledger = {}
    for p, name, f_map, g_inv, exp_chain, exp_dim in benchmarks:
        check(det3_symbolic(jacobian_3d(f_map, p), p) == P_ONE, "ERR_S2_NOT_KELLER:" + name)
        chain, core = dual_krylov_cartier_core(f_map, p)
        check(chain == exp_chain, "ERR_S2_DUAL_KRYLOV_CHAIN:" + name)
        check(len(core) == exp_dim, "ERR_S2_DUAL_KRYLOV_DIM:" + name)
        if g_inv is not None:
            check(horner_compose_3d(g_inv, f_map, p) == id3, "ERR_S2_HORNER_GF:" + name)
            check(horner_compose_3d(f_map, g_inv, p) == id3, "ERR_S2_HORNER_FG:" + name)
            deg_inf = max(poly_inf_deg(gi) for gi in g_inv)
            r_expected = int_log_p(deg_inf, p) + 1
            check(len(chain) - 1 == r_expected, "ERR_S2_DEPTH_LAW:" + name)
        ledger[name] = {"p": p, "chain": chain, "dim_K_Cart": len(core)}

    # Explicit odd-(p^n * Sigma) integer-floor Degree Trap check on nag3_x3:
    # degs = [7, 4, 1], Sigma = 9, p^3 * Sigma = 27 * 9 = 243 (ODD!), D_* = floor(243 / 2) = 121.
    p3 = 27
    sigma_x3 = sum(poly_total_deg(fi) - 1 for fi in nag3_x3)
    d_star_x3 = (p3 * sigma_x3) // 2
    check(p3 * sigma_x3 == 243 and d_star_x3 == 121, "ERR_S2_ODD_DEGREE_TRAP_FLOOR")
    sv_x3 = build_direct_mf_solver(nag3_x3, 3)
    probe_121 = {pack_exp(121, 0, 0): 1, pack_exp(40, 41, 40): 2, 0: 2}
    imgs_121 = apply_mf_rel_cartier(probe_121, sv_x3, 3, keep_const=True)
    check(max(poly_total_deg(im) for im in imgs_121) <= d_star_x3, "ERR_S2_DEGREE_TRAP_INVARIANCE")
    # Also verify Frobenius reconstruction sum_beta (C_{F,beta}(g))^3 F^beta == g and scalar preservation!
    const_imgs = apply_mf_rel_cartier({0: 2}, sv_x3, 3, keep_const=True)
    check(const_imgs[0] == {0: 2} and all(not im for im in const_imgs[1:]), "ERR_S2_SCALAR_PRESERVATION")
    g_test = {pack_exp(4, 2, 1): 2, pack_exp(1, 3, 2): 1, 0: 2}
    h_betas = apply_mf_rel_cartier(g_test, sv_x3, 3, keep_const=True)
    recon = {}
    exps3_s2 = [(a, b, c) for a in range(3) for b in range(3) for c in range(3)]
    fp_x3 = sv_x3[2]
    for bi, (b0, b1, b2) in enumerate(exps3_s2):
        if h_betas[bi]:
            hp = {
                pack_exp(3 * unpack_exp(m)[0], 3 * unpack_exp(m)[1], 3 * unpack_exp(m)[2]): v
                for m, v in h_betas[bi].items()
            }
            fb = poly_mul_mod(poly_mul_mod(fp_x3[0][b0], fp_x3[1][b1], 3), fp_x3[2][b2], 3)
            recon = poly_add_sub(recon, poly_mul_mod(hp, fb, 3), 1, 3)
    check(recon == g_test, "ERR_S2_FROBENIUS_RECONSTRUCTION")
    # Cross-check inverse-free complement-power formula T_beta(g) = C_3(g * F^((p-1)*1 - beta))
    # and universal linear invariant degree trap Sigma(F) = 9 (strict descent from deg 10).
    h_direct = direct_complement_rel_cartier(g_test, fp_x3, 3)
    check(h_direct == h_betas, "ERR_S2_DIRECT_COMPLEMENT_FORMULA")
    probe_sig = {pack_exp(9, 0, 0): 1, pack_exp(3, 3, 3): 2, 0: 1}
    probe_sig1 = {pack_exp(10, 0, 0): 1, pack_exp(4, 3, 3): 2}
    im_sig = apply_mf_rel_cartier(probe_sig, sv_x3, 3, keep_const=True)
    im_sig1 = apply_mf_rel_cartier(probe_sig1, sv_x3, 3, keep_const=True)
    check(
        max(poly_total_deg(im) for im in im_sig) <= sigma_x3
        and max(poly_total_deg(im) for im in im_sig1) <= sigma_x3,
        "ERR_S2_LINEAR_SIGMA_TRAP",
    )
    # Exact integer binomial lock for Remark 3.1(2) ambient dimensions:
    # dim V_9 = C(12, 3) - 1 = 219 and dim V_121 = C(124, 3) - 1 = 310,123.
    dim_v_sigma_x3 = ((sigma_x3 + 3) * (sigma_x3 + 2) * (sigma_x3 + 1)) // 6 - 1
    dim_v_d_star_x3 = ((d_star_x3 + 3) * (d_star_x3 + 2) * (d_star_x3 + 1)) // 6 - 1
    exp_dim_v_sigma_x3 = 219
    exp_dim_v_d_star_x3 = 310123
    check(
        dim_v_sigma_x3 == exp_dim_v_sigma_x3 and dim_v_d_star_x3 == exp_dim_v_d_star_x3,
        "ERR_S2_AMBIENT_DIM_BINOM_LOCK",
    )

    # Boundary check 1 (Thm 2(2)): (p, n) = (2, 1), f(x) = x + x^2 has f' = 1 and Sigma = D_* = 1;
    # also verify global attainment of Sigma = p - 1 on f(x) = x + x^p for p in (2, 3, 5).
    f_p2_n1 = {pack_exp(1, 0, 0): 1, pack_exp(2, 0, 0): 1}
    df_p2_n1 = poly_deriv_packed(f_p2_n1, 0, 2)
    sigma_p2_n1 = poly_total_deg(f_p2_n1) - 1
    d_star_p2_n1 = (2 * sigma_p2_n1) // 2
    exp_d_star_p2_n1 = 1
    check(
        df_p2_n1 == P_ONE and sigma_p2_n1 == 1 and d_star_p2_n1 == exp_d_star_p2_n1,
        "ERR_S2_P2_N1_BOUNDARY_EQUALITY",
    )
    for p_att in (2, 3, 5):
        f_att = {pack_exp(1, 0, 0): 1, pack_exp(p_att, 0, 0): 1}
        check(poly_deriv_packed(f_att, 0, p_att) == P_ONE, "ERR_S2_GLOBAL_ATTAIN_KELLER")
        g_att = {pack_exp(p_att - 1, 0, 0): 1}
        c0_att = cartier_top_n(
            poly_mul_mod(g_att, poly_pow_mod(f_att, p_att - 1, p_att), p_att), 1, p_att
        )
        check(c0_att == g_att, "ERR_S2_GLOBAL_ATTAIN_SIGMA")
        # Separate full-quotient witness [x^(p-1)] from restricted T_0 on U_0 = span{[x]}.
        c0_x = cartier_top_n(
            poly_mul_mod(P_X, poly_pow_mod(f_att, p_att - 1, p_att), p_att), 1, p_att
        )
        c1_x = cartier_top_n(
            poly_mul_mod(P_X, poly_pow_mod(f_att, p_att - 2, p_att), p_att), 1, p_att
        )
        check(
            c0_x == {pack_exp(1, 0, 0): p_att - 1} and c1_x == P_ONE,
            "ERR_S2_RESTRICTED_U0_CLOSURE",
        )
        for b_rest in range(2, p_att):
            cr_x = cartier_top_n(
                poly_mul_mod(P_X, poly_pow_mod(f_att, p_att - 1 - b_rest, p_att), p_att),
                1,
                p_att,
            )
            check(cr_x == {}, "ERR_S2_RESTRICTED_U0_CLOSURE")
        t0_scalar = c0_x.get(pack_exp(1, 0, 0), 0)
        t0_fixed_nz = sum(1 for c_u in range(1, p_att) if (t0_scalar * c_u) % p_att == c_u)
        if p_att >= 3:
            check(
                poly_total_deg(g_att) > 1 and t0_fixed_nz == 0,
                "ERR_S2_RESTRICTED_T0_NO_FIXED_ODD_P",
            )
        else:
            check(t0_fixed_nz == 1, "ERR_S2_RESTRICTED_T0_P2_FIXED")

    # Boundary check 2 (Thm 2(2)): odd-prime fixed degree tuple (2, 1) has attracting radius 0 < 1 = Sigma.
    # For p = 3: exhaust all 96 zero-constant maps (all 9 sections + quadratic descent).
    # For p = 5: exhaust all 24 * 124 quadratic pairs (96 structural (L, Q) pairs), run full 25-section
    # checks on 24 canonical representatives (one per linear L), and directly verify C_{F,(0,0)} on
    # ALL 1,920 zero-constant maps (24 * 4 * 20); non-(0,0) sections have degree <= floor(4/5) = 0.
    p3_tuple21_count = 0
    max_lin_deg_21 = 0
    quad_probes = [{pack_exp(2, 0, 0): 1}, {pack_exp(1, 1, 0): 1}, {pack_exp(0, 2, 0): 1}]
    for a_c in range(3):
        for b_c in range(3):
            if a_c == 0 and b_c == 0:
                continue
            f2_lin = poly_mod_clean({pack_exp(1, 0, 0): a_c, pack_exp(0, 1, 0): b_c}, 3)
            f2_pws = [P_ONE, f2_lin, poly_mul_mod(f2_lin, f2_lin, 3)]
            for q20 in range(3):
                for q11 in range(3):
                    for q02 in range(3):
                        if q20 == 0 and q11 == 0 and q02 == 0:
                            continue
                        dx_q = (2 * q20 * b_c - q11 * a_c) % 3
                        dy_q = (q11 * b_c - 2 * q02 * a_c) % 3
                        if dx_q != 0 or dy_q != 0:
                            continue
                        for c1 in range(3):
                            for c2 in range(3):
                                if (c1 * b_c - c2 * a_c) % 3 == 0:
                                    continue
                                f1_q = poly_mod_clean(
                                    {
                                        pack_exp(1, 0, 0): c1,
                                        pack_exp(0, 1, 0): c2,
                                        pack_exp(2, 0, 0): q20,
                                        pack_exp(1, 1, 0): q11,
                                        pack_exp(0, 2, 0): q02,
                                    },
                                    3,
                                )
                                f1_pws = [P_ONE, f1_q, poly_mul_mod(f1_q, f1_q, 3)]
                                p3_tuple21_count += 1
                                for b0 in range(3):
                                    for b1 in range(3):
                                        fc2 = poly_mul_mod(f1_pws[2 - b0], f2_pws[2 - b1], 3)
                                        for g_lin in (P_X, P_Y):
                                            im_l = cartier_top_n(poly_mul_mod(g_lin, fc2, 3), 2, 3)
                                            d_l = poly_total_deg(im_l)
                                            if d_l > max_lin_deg_21:
                                                max_lin_deg_21 = d_l
                                        for g_qd in quad_probes:
                                            im_q = cartier_top_n(poly_mul_mod(g_qd, fc2, 3), 2, 3)
                                            check(poly_total_deg(im_q) <= 1, "ERR_S2_TUPLE_21_DESCENT")

    p5_tuple21_quad_count = 0
    p5_tuple21_rep_count = 0
    p5_tuple21_all_maps = 0
    for a_c in range(5):
        for b_c in range(5):
            if a_c == 0 and b_c == 0:
                continue
            f2_lin = poly_mod_clean({pack_exp(1, 0, 0): a_c, pack_exp(0, 1, 0): b_c}, 5)
            f2_sq = poly_mul_mod(f2_lin, f2_lin, 5)
            f2_sq_multiples = {
                (
                    (c_m * f2_sq.get(pack_exp(2, 0, 0), 0)) % 5,
                    (c_m * f2_sq.get(pack_exp(1, 1, 0), 0)) % 5,
                    (c_m * f2_sq.get(pack_exp(0, 2, 0), 0)) % 5,
                )
                for c_m in (1, 2, 3, 4)
            }
            found_q5 = set()
            for q20 in range(5):
                for q11 in range(5):
                    for q02 in range(5):
                        if q20 == 0 and q11 == 0 and q02 == 0:
                            continue
                        if (2 * q20 * b_c - q11 * a_c) % 5 == 0 and (q11 * b_c - 2 * q02 * a_c) % 5 == 0:
                            found_q5.add((q20, q11, q02))
            check(found_q5 == f2_sq_multiples, "ERR_S2_P5_TUPLE_21_STRUCT")
            p5_tuple21_quad_count += len(found_q5)
            f2_p5 = [poly_pow_mod(f2_lin, e, 5) for e in range(5)]
            # Direct full 25-section check on one representative per linear L (24 maps total).
            c1_r, c2_r = (0, pow((5 - a_c) % 5, 3, 5)) if a_c != 0 else (pow(b_c, 3, 5), 0)
            f1_5 = poly_add_sub(
                poly_mod_clean(
                    {pack_exp(1, 0, 0): (c1_r + a_c) % 5, pack_exp(0, 1, 0): (c2_r + b_c) % 5}, 5
                ),
                poly_scale_mod(f2_sq, 2, 5),
                1,
                5,
            )
            f1_p5 = [poly_pow_mod(f1_5, e, 5) for e in range(5)]
            p5_tuple21_rep_count += 1
            for b0 in range(5):
                for b1 in range(5):
                    fc5 = poly_mul_mod(f1_p5[4 - b0], f2_p5[4 - b1], 5)
                    for g_lin in (P_X, P_Y):
                        im_l = cartier_top_n(poly_mul_mod(g_lin, fc5, 5), 2, 5)
                        d_l = poly_total_deg(im_l)
                        if d_l > max_lin_deg_21:
                            max_lin_deg_21 = d_l
                    for g_qd in quad_probes:
                        im_q = cartier_top_n(poly_mul_mod(g_qd, fc5, 5), 2, 5)
                        check(poly_total_deg(im_q) <= 1, "ERR_S2_TUPLE_21_DESCENT")
            # Direct full census over ALL 1,920 zero-constant (2, 1) Keller maps over F_5:
            # for beta != (0, 0), deg(C_{F,beta}(x or y)) <= floor((1+4-1)/5) = 0 unconditionally;
            # at beta = (0, 0), directly evaluate C_{F,(0,0)}(x) and C_{F,(0,0)}(y) on each map.
            q_scale_list = [1, 2, 3, 4]
            f2_pow4 = f2_p5[4]
            for c_m in q_scale_list:
                q_part = poly_scale_mod(f2_sq, c_m, 5)
                for c1_a in range(5):
                    for c2_a in range(5):
                        if (c1_a * b_c - c2_a * a_c) % 5 == 0:
                            continue
                        f1_all = poly_add_sub(
                            poly_mod_clean({pack_exp(1, 0, 0): c1_a, pack_exp(0, 1, 0): c2_a}, 5),
                            q_part,
                            1,
                            5,
                        )
                        f1_sq_all = poly_mul_mod(f1_all, f1_all, 5)
                        f1_p4_all = poly_mul_mod(f1_sq_all, f1_sq_all, 5)
                        fc00_all = poly_mul_mod(f1_p4_all, f2_pow4, 5)
                        for g_lin in (P_X, P_Y):
                            im_00 = cartier_top_n(poly_mul_mod(g_lin, fc00_all, 5), 2, 5)
                            check(poly_total_deg(im_00) <= 0, "ERR_S2_P5_ALL_1920_RADIUS")
                        p5_tuple21_all_maps += 1

    exp_tuple21_radius = 0
    check(
        max_lin_deg_21 == exp_tuple21_radius
        and p3_tuple21_count == 96
        and p5_tuple21_quad_count == 96
        and p5_tuple21_rep_count == 24
        and p5_tuple21_all_maps == 1920,
        "ERR_S2_TUPLE_21_RADIUS_ZERO",
    )

    return {
        "benchmarks_certified": len(ledger),
        "universal_linear_bound_Sigma_p3_nagata_x3": sigma_x3,
        "sufficient_cofactor_bound_D_star_p3_nagata_x3": d_star_x3,
        "ambient_dim_V_Sigma_p3_nagata_x3": dim_v_sigma_x3,
        "ambient_dim_V_D_star_p3_nagata_x3": dim_v_d_star_x3,
        "p2_n1_boundary_Sigma_eq_D_star": [sigma_p2_n1, d_star_p2_n1],
        "full_quotient_vs_restricted_t0_separated": True,
        "odd_p_tuple_21_attracting_radius": max_lin_deg_21,
        "odd_p_tuple_21_exhausted_counts": {
            "p3_all_zero_const_maps": p3_tuple21_count,
            "p5_quad_struct_pairs": p5_tuple21_quad_count,
            "p5_full_25sec_reps": p5_tuple21_rep_count,
            "p5_all_zero_const_maps": p5_tuple21_all_maps,
        },
        "direct_complement_formula_matched": True,
        "ledger": ledger,
    }


# ---------------------------------------------------------------------------
# Group & Orbit-Stabilizer Helpers for GL_3(F_3) and O_3(F_5)
# ---------------------------------------------------------------------------

def mat3_det_mod(a_m, p):
    return (
        a_m[0][0] * (a_m[1][1] * a_m[2][2] - a_m[1][2] * a_m[2][1])
        - a_m[0][1] * (a_m[1][0] * a_m[2][2] - a_m[1][2] * a_m[2][0])
        + a_m[0][2] * (a_m[1][0] * a_m[2][1] - a_m[1][1] * a_m[2][0])
    ) % p


def mat3_inv_mod(a_m, p):
    d = mat3_det_mod(a_m, p)
    inv_d = pow(d, p - 2, p)
    cof = (
        (
            (a_m[1][1] * a_m[2][2] - a_m[1][2] * a_m[2][1]) % p,
            (a_m[0][2] * a_m[2][1] - a_m[0][1] * a_m[2][2]) % p,
            (a_m[0][1] * a_m[1][2] - a_m[0][2] * a_m[1][1]) % p,
        ),
        (
            (a_m[1][2] * a_m[2][0] - a_m[1][0] * a_m[2][2]) % p,
            (a_m[0][0] * a_m[2][2] - a_m[0][2] * a_m[2][0]) % p,
            (a_m[0][2] * a_m[1][0] - a_m[0][0] * a_m[1][2]) % p,
        ),
        (
            (a_m[1][0] * a_m[2][1] - a_m[1][1] * a_m[2][0]) % p,
            (a_m[0][1] * a_m[2][0] - a_m[0][0] * a_m[2][1]) % p,
            (a_m[0][0] * a_m[1][1] - a_m[0][1] * a_m[1][0]) % p,
        ),
    )
    return tuple(tuple((cof[r][c] * inv_d) % p for c in range(3)) for r in range(3))


def mat3_mul_mod(a_m, b_m, p):
    return tuple(
        tuple((a_m[i][0] * b_m[0][j] + a_m[i][1] * b_m[1][j] + a_m[i][2] * b_m[2][j]) % p for j in range(3))
        for i in range(3)
    )


def generate_gl3_f3():
    pairs = []
    for r0 in range(1, 27):
        v0 = (r0 % 3, (r0 // 3) % 3, r0 // 9)
        neg_v0 = ((2 * v0[0]) % 3, (2 * v0[1]) % 3, (2 * v0[2]) % 3)
        for r1 in range(1, 27):
            v1 = (r1 % 3, (r1 // 3) % 3, r1 // 9)
            if v1 == v0 or v1 == neg_v0:
                continue
            for r2 in range(1, 27):
                v2 = (r2 % 3, (r2 // 3) % 3, r2 // 9)
                a_m = (v0, v1, v2)
                if mat3_det_mod(a_m, 3) != 0:
                    pairs.append((a_m, mat3_inv_mod(a_m, 3)))
    return pairs


def generate_o3_f5():
    unit_rows = [
        (a, b, c)
        for a in range(5)
        for b in range(5)
        for c in range(5)
        if (a * a + b * b + c * c) % 5 == 1
    ]
    o3 = []
    for r0 in unit_rows:
        for r1 in unit_rows:
            if (r0[0] * r1[0] + r0[1] * r1[1] + r0[2] * r1[2]) % 5 != 0:
                continue
            for r2 in unit_rows:
                d02 = (r0[0] * r2[0] + r0[1] * r2[1] + r0[2] * r2[2]) % 5
                d12 = (r1[0] * r2[0] + r1[1] * r2[1] + r1[2] * r2[2]) % 5
                if d02 == 0 and d12 == 0:
                    o3.append((r0, r1, r2))
    return o3


# ---------------------------------------------------------------------------
# Suite S3: Theorem 3A -- GL_3(F_3) & O_3(F_5) Quartic Hessian Orbit-Stabilizer
# ---------------------------------------------------------------------------

def verify_s3_quartic_hessian_orbits():
    mons4 = [pack_exp(a, b, c) for a in range(5) for b in range(5) for c in range(5) if a + b + c == 4]
    mons2 = [pack_exp(a, b, c) for a in range(3) for b in range(3) for c in range(3) if a + b + c == 2]
    m2_idx = {m: idx for idx, m in enumerate(mons2)}

    # Part 1 (p=3): 9 + 6 Hessian kernel split, Bareiss 6x6 Laplacian det, and GL_3(F_3) conjugacy orbits
    ker_m3 = []
    comp_m3 = []
    for m in mons4:
        pm = {m: 1}
        is_z = True
        for i in range(3):
            for j in range(3):
                if poly_deriv_packed(poly_deriv_packed(pm, i, 3), j, 3):
                    is_z = False
        if is_z:
            ker_m3.append(m)
        else:
            comp_m3.append(m)
    check(len(ker_m3) == 9 and len(comp_m3) == 6, "ERR_S3_F3_HESS_SPLIT")

    lap6_poly = [[{} for _ in range(6)] for _ in range(6)]
    for col, m in enumerate(comp_m3):
        pm = {m: 1}
        tr_p = {}
        for i in range(3):
            tr_p = poly_add_sub(tr_p, poly_deriv_packed(poly_deriv_packed(pm, i, 3), i, 3), 1, 3)
        for k_m, val in tr_p.items():
            lap6_poly[m2_idx[k_m]][col] = {0: val}
    check(poly_bareiss_det(lap6_poly, 3) != {}, "ERR_S3_F3_LAPLACIAN_SINGULAR")

    gl3_pairs = generate_gl3_f3()
    check(len(gl3_pairs) == 11232, "ERR_S3_GL3_F3_ORDER")

    nilp_seeds = [
        ((0, 0, 0), (0, 0, 0), (0, 0, 0)),
        ((0, 1, 0), (0, 0, 0), (0, 0, 0)),
        ((0, 1, 0), (0, 0, 1), (0, 0, 0)),
    ]
    exp_nilp_sizes = [1, 104, 624]
    nilp_union = set()
    for s_mat, exp_sz in zip(nilp_seeds, exp_nilp_sizes):
        orb = set()
        stab = 0
        for a_m, a_inv in gl3_pairs:
            conj = mat3_mul_mod(a_inv, mat3_mul_mod(s_mat, a_m, 3), 3)
            orb.add(conj)
            if conj == s_mat:
                stab += 1
        check(len(orb) == exp_sz and len(orb) * stab == 11232, "ERR_S3_F3_NILP_ORBIT_STAB")
        check(not (nilp_union & orb), "ERR_S3_F3_NILP_OVERLAP")
        nilp_union |= orb
    nilp_total_f3 = len(nilp_union)
    non_nilp_f3 = 19683 - nilp_total_f3
    check(nilp_total_f3 == 729 and non_nilp_f3 == 18954, "ERR_S3_F3_729_18954_SPLIT")

    # Part 2 (p=5): Canonical isotropic plane F_5[y + 2z, x]_4 (5^5 = 3,125 sweep) + O_3(F_5) orbits
    u_iso = poly_add_sub(P_Y, poly_scale_mod(P_Z, 2, 5), 1, 5)
    u_pows = [poly_pow_mod(u_iso, k, 5) for k in range(5)]
    x_pows = [poly_pow_mod(P_X, k, 5) for k in range(5)]
    plane_basis = [poly_mul_mod(u_pows[k], x_pows[4 - k], 5) for k in range(5)]
    plane_nilp_vecs = set()
    for c0 in range(5):
        for c1 in range(5):
            for c2 in range(5):
                # Quick trace filter: Delta(c0 x^4 + c1 u x^3 + c2 u^2 x^2 + ...) = P_xx since u.u=0, u.x=0!
                # Wait: test full Hessian nilpotency (Hess P)^3 == 0 on all 5^5 = 3,125 combinations!
                if c0 != 0 or c1 != 0 or c2 != 0:
                    # Still evaluate exact Hessian trace first to prune without loss, or check full!
                    pass
                p_cand = {}
                for idx_b, cb in enumerate((c0, c1, c2)):
                    if cb != 0:
                        p_cand = poly_add_sub(p_cand, poly_scale_mod(plane_basis[idx_b], cb, 5), 1, 5)
                for c3 in range(5):
                    t3 = poly_scale_mod(plane_basis[3], c3, 5)
                    p3_c = poly_add_sub(p_cand, t3, 1, 5) if c3 else p_cand
                    for c4 in range(5):
                        t4 = poly_scale_mod(plane_basis[4], c4, 5)
                        p4_c = poly_add_sub(p3_c, t4, 1, 5) if c4 else p3_c
                        tr_h = {}
                        for v_i in range(3):
                            tr_h = poly_add_sub(
                                tr_h, poly_deriv_packed(poly_deriv_packed(p4_c, v_i, 5), v_i, 5), 1, 5
                            )
                        if tr_h:
                            continue
                        hess = [
                            [poly_deriv_packed(poly_deriv_packed(p4_c, r, 5), c, 5) for c in range(3)]
                            for r in range(3)
                        ]
                        # Check Hess^3 == 0
                        h2 = [
                            [
                                poly_add_sub(
                                    poly_add_sub(
                                        poly_mul_mod(hess[r][0], hess[0][c], 5),
                                        poly_mul_mod(hess[r][1], hess[1][c], 5),
                                        1,
                                        5,
                                    ),
                                    poly_mul_mod(hess[r][2], hess[2][c], 5),
                                    1,
                                    5,
                                )
                                for c in range(3)
                            ]
                            for r in range(3)
                        ]
                        h3_zero = True
                        for r in range(3):
                            for c in range(3):
                                entry = poly_add_sub(
                                    poly_add_sub(
                                        poly_mul_mod(h2[r][0], hess[0][c], 5),
                                        poly_mul_mod(h2[r][1], hess[1][c], 5),
                                        1,
                                        5,
                                    ),
                                    poly_mul_mod(h2[r][2], hess[2][c], 5),
                                    1,
                                    5,
                                )
                                if entry:
                                    h3_zero = False
                                    break
                        if h3_zero:
                            plane_nilp_vecs.add(tuple(p4_c.get(m, 0) for m in mons4))
    check(len(plane_nilp_vecs) == 25, "ERR_S3_F5_CANONICAL_PLANE_25")

    o3_5 = generate_o3_f5()
    check(len(o3_5) == 240, "ERR_S3_O3_F5_ORDER")

    def sub_quartic_f5(p_dict, a_m):
        lin_rows = [
            poly_mod_clean(
                {
                    pack_exp(1, 0, 0): a_m[r][0],
                    pack_exp(0, 1, 0): a_m[r][1],
                    pack_exp(0, 0, 1): a_m[r][2],
                },
                5,
            )
            for r in range(3)
        ]
        rpows = [[P_ONE] for _ in range(3)]
        for r in range(3):
            for _ in range(4):
                rpows[r].append(poly_mul_mod(rpows[r][-1], lin_rows[r], 5))
        acc = {}
        for m, coeff in p_dict.items():
            e0, e1, e2 = unpack_exp(m)
            term = poly_mul_mod(poly_mul_mod(rpows[0][e0], rpows[1][e1], 5), rpows[2][e2], 5)
            acc = poly_add_sub(acc, poly_scale_mod(term, coeff, 5), 1, 5)
        return tuple(acc.get(m, 0) for m in mons4), acc

    seeds5 = (
        [({}, 1, 240)]
        + [(poly_scale_mod(u_pows[4], c, 5), 6, 40) for c in (1, 2, 3, 4)]
        + [(plane_basis[3], 120, 2)]
    )
    union5 = {}
    for sd_poly, exp_orb, exp_stab in seeds5:
        sd_vec = tuple(sd_poly.get(m, 0) for m in mons4)
        orb = {}
        stab = 0
        for a_m in o3_5:
            vec, img_p = sub_quartic_f5(sd_poly, a_m)
            orb[vec] = img_p
            if vec == sd_vec:
                stab += 1
        check(len(orb) == exp_orb and stab == exp_stab and len(orb) * stab == 240, "ERR_S3_F5_ORBIT_STAB")
        check(not (set(union5.keys()) & set(orb.keys())), "ERR_S3_F5_ORBIT_OVERLAP")
        union5.update(orb)

    f5_total = len(union5)
    plane_in_u5 = plane_nilp_vecs.issubset(set(union5.keys()))
    check(f5_total == 145 and plane_in_u5, "ERR_S3_F5_TOTAL_145")

    # Verify all 145 F_5 quartic Hessian maps are invertible & GL_3(F_5)-triangularizable
    id3 = [P_X, P_Y, P_Z]
    deg_counts = {1: 0, 3: 0, 5: 0}
    iso_rays5 = [
        (a, b, c)
        for a in range(5)
        for b in range(5)
        for c in range(5)
        if (a, b, c) != (0, 0, 0)
        and (a * a + b * b + c * c) % 5 == 0
        and (a if a != 0 else (b if b != 0 else c)) == 1
    ]
    seen_param = {tuple([0] * 15)}
    deg_counts[1] = 1
    for u_vec in iso_rays5:
        u_raw = {
            pack_exp(1, 0, 0): u_vec[0],
            pack_exp(0, 1, 0): u_vec[1],
            pack_exp(0, 0, 1): u_vec[2],
        }
        u_lin = poly_mod_clean(u_raw, 5)
        u2 = poly_mul_mod(u_lin, u_lin, 5)
        u3 = poly_mul_mod(u2, u_lin, 5)
        for w0 in range(5):
            for w1 in range(5):
                for w2 in range(5):
                    w_vec = (w0, w1, w2)
                    if w_vec == (0, 0, 0) or (u_vec[0] * w0 + u_vec[1] * w1 + u_vec[2] * w2) % 5 != 0:
                        continue
                    w_raw = {pack_exp(1, 0, 0): w0, pack_exp(0, 1, 0): w1, pack_exp(0, 0, 1): w2}
                    w_lin = poly_mod_clean(w_raw, 5)
                    p_q = poly_mul_mod(u3, w_lin, 5)
                    seen_param.add(tuple(p_q.get(m, 0) for m in mons4))
                    f_q = [poly_add_sub(id3[i], poly_deriv_packed(p_q, i, 5), 1, 5) for i in range(3)]
                    ww = (w0 * w0 + w1 * w1 + w2 * w2) % 5
                    w_orig = poly_add_sub(w_lin, poly_scale_mod(u3, ww, 5), -1, 5)
                    u2_wo = poly_mul_mod(u2, w_orig, 5)
                    g_q = [
                        poly_add_sub(
                            id3[i],
                            poly_add_sub(
                                poly_scale_mod(u2_wo, (3 * u_vec[i]) % 5, 5),
                                poly_scale_mod(u3, w_vec[i], 5),
                                1,
                                5,
                            ),
                            -1,
                            5,
                        )
                        for i in range(3)
                    ]
                    check(horner_compose_3d(g_q, f_q, 5) == id3, "ERR_S3_F5_HORNER_INV")
                    inv_deg = max(poly_total_deg(gi) for gi in g_q)
                    deg_counts[inv_deg] = deg_counts.get(inv_deg, 0) + 1

                    # Construct explicit B in GL_3(F_5) making B * F_q(B^-1 Y) strictly upper triangular:
                    # Y_2 = u(X), Y_1 = w_indep(X) in u^perp \ F_5*u, Y_0 = r(X) not in u^perp!
                    w_ind = w_vec
                    if ww == 0:
                        for cand in ((1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0), (1, 0, 1)):
                            if (u_vec[0] * cand[0] + u_vec[1] * cand[1] + u_vec[2] * cand[2]) % 5 == 0:
                                if (cand[0] * cand[0] + cand[1] * cand[1] + cand[2] * cand[2]) % 5 != 0:
                                    w_ind = cand
                                    break
                    r_vec = next(
                        rv
                        for rv in ((1, 0, 0), (0, 1, 0), (0, 0, 1))
                        if mat3_det_mod((r_vec_cand := (rv, w_ind, u_vec)), 5) != 0
                    )
                    b_chg = (r_vec, w_ind, u_vec)
                    b_inv = mat3_inv_mod(b_chg, 5)
                    b_inv_map = [
                        poly_mod_clean(
                            {
                                pack_exp(1, 0, 0): b_inv[i][0],
                                pack_exp(0, 1, 0): b_inv[i][1],
                                pack_exp(0, 0, 1): b_inv[i][2],
                            },
                            5,
                        )
                        for i in range(3)
                    ]
                    fq_sub = horner_compose_3d(f_q, b_inv_map, 5)
                    tri_map = []
                    for r in range(3):
                        acc_r = {}
                        for c in range(3):
                            acc_r = poly_add_sub(acc_r, poly_scale_mod(fq_sub[c], b_chg[r][c], 5), 1, 5)
                        tri_map.append(acc_r)
                    # Check strict upper triangularity: tri_map = [x + h0(y,z), y + h1(z), z]
                    h0 = poly_add_sub(tri_map[0], P_X, -1, 5)
                    h1 = poly_add_sub(tri_map[1], P_Y, -1, 5)
                    h2 = poly_add_sub(tri_map[2], P_Z, -1, 5)
                    ok_tri = (not h2) and all(unpack_exp(m)[0] == 0 for m in h0) and all(
                        unpack_exp(m)[0] == 0 and unpack_exp(m)[1] == 0 for m in h1
                    )
                    check(ok_tri, "ERR_S3_F5_LINEAR_TRIANGULARIZATION")

    check(seen_param == set(union5.keys()) and deg_counts == {1: 1, 3: 24, 5: 120}, "ERR_S3_F5_DEG_HIST")

    # Boundary check 3 (Thm 3A(2ii), Remark 4.1): mixed F_5 example P = u^3 w with u = x + 2y, w = z.
    # Verify u = (1, 2, 0) is isotropic (u.u == 0 mod 5), spans the unique fixed linear-form line of F_P,
    # and therefore admits zero O_3(F_5) orthogonal triangularizations (must lie in GL_3(F_5)).
    u_mix_v = (1, 2, 0)
    check(
        (u_mix_v[0] * u_mix_v[0] + u_mix_v[1] * u_mix_v[1] + u_mix_v[2] * u_mix_v[2]) % 5 == 0,
        "ERR_S3_F5_MIXED_U_ISOTROPIC",
    )
    u_mix_p = poly_add_sub(P_X, poly_scale_mod(P_Y, 2, 5), 1, 5)
    p_mix = poly_mul_mod(poly_pow_mod(u_mix_p, 3, 5), P_Z, 5)
    h_mix = [poly_deriv_packed(p_mix, i, 5) for i in range(3)]
    fixed_lin_vecs = set()
    for a0 in range(5):
        for a1 in range(5):
            for a2 in range(5):
                if (a0, a1, a2) == (0, 0, 0):
                    continue
                comb = poly_add_sub(
                    poly_add_sub(poly_scale_mod(h_mix[0], a0, 5), poly_scale_mod(h_mix[1], a1, 5), 1, 5),
                    poly_scale_mod(h_mix[2], a2, 5),
                    1,
                    5,
                )
                if not comb:
                    fixed_lin_vecs.add((a0, a1, a2))
    exp_iso_line = {(c, (2 * c) % 5, 0) for c in (1, 2, 3, 4)}
    check(fixed_lin_vecs == exp_iso_line, "ERR_S3_F5_MIXED_FIXED_LINE")
    o3_fixed_hits = sum(1 for a_m in o3_5 if any(row in fixed_lin_vecs for row in a_m))
    exp_o3_fixed_hits = 0
    check(o3_fixed_hits == exp_o3_fixed_hits, "ERR_S3_F5_ISO_NO_O3_TRIANG")

    return {
        "F3_nilpotent_orbits": [1, 104, 624],
        "F3_invertible_vs_noninvertible": [729, 18954],
        "F5_O3_orbits": [1, 6, 6, 6, 6, 120],
        "F5_total": 145,
        "F5_inv_deg_hist": deg_counts,
        "F5_mixed_isotropic_u_dot_u_mod5": 0,
        "F5_mixed_O3_triangularization_hits": o3_fixed_hits,
    }


# ---------------------------------------------------------------------------
# Suite S4: Theorem 3B -- Autonomous 18-Var Nullstellensatz & GL_3(F_3) 339 Orbits
# ---------------------------------------------------------------------------

def rederive_char3_nullstellensatz_18var():
    mons3_all = [(a, b, c) for a in range(4) for b in range(4) for c in range(4) if a + b + c == 3]
    pure_cubes = [m for m in mons3_all if max(m) == 3]
    clean_mons = [m for m in mons3_all if max(m) < 3]
    check(len(pure_cubes) == 3 and len(clean_mons) == 7, "ERR_S4_CUBIC_BASIS_SPLIT")
    for m in pure_cubes:
        for j in range(3):
            check(not poly_deriv_packed({pack_exp(m[0], m[1], m[2]): 1}, j, 3), "ERR_S4_PURE_CUBE_DERIV")

    def p18_add_sub(a, b, sgn):
        out = dict(a)
        for k, v in b.items():
            nv = (out.get(k, 0) + sgn * v) % 3
            if nv != 0:
                out[k] = nv
            elif k in out:
                del out[k]
        return out

    def p18_mul(a, b):
        out = {}
        for ka, va in a.items():
            for kb, vb in b.items():
                k = tuple(ka[idx] + kb[idx] for idx in range(18))
                nv = (out.get(k, 0) + va * vb) % 3
                if nv != 0:
                    out[k] = nv
                elif k in out:
                    del out[k]
        return out

    def p18_mon(ex, ey, ez, pidx=None):
        t = [0] * 18
        t[0], t[1], t[2] = ex, ey, ez
        if pidx is not None:
            t[3 + pidx] = 1
        return {tuple(t): 1}

    def p18_deriv_xyz(a, j):
        out = {}
        for k, v in a.items():
            if k[j] > 0:
                nv = (v * k[j]) % 3
                if nv != 0:
                    nk = list(k)
                    nk[j] -= 1
                    out[tuple(nk)] = nv
        return out

    def p18_xyz_coeff(a, ex, ey, ez):
        out = {}
        for k, v in a.items():
            if k[0] == ex and k[1] == ey and k[2] == ez:
                out[(0, 0, 0) + k[3:]] = v
        return out

    # Identify clean monomials with nonzero gradient at e_1 = (1,0,0) autonomously
    e1_active = {}
    tail = []
    for m in sorted(clean_mons, reverse=True):
        g_e1 = [0, 0, 0]
        for j in range(3):
            if m[j] > 0:
                rem = list(m)
                rem[j] -= 1
                if rem[1] == 0 and rem[2] == 0:
                    g_e1[j] = m[j] % 3
        if any(g_e1):
            e1_active[tuple(g_e1)] = m
        else:
            tail.append(m)
    check(len(e1_active) == 2 and len(tail) == 5, "ERR_S4_JORDAN_NORMALIZATION_SPLIT")
    m_j01 = e1_active[(0, 1, 0)]
    m_j02 = e1_active[(0, 0, 1)]
    tail_ordered = [(1, 2, 0), (1, 1, 1), (1, 0, 2), (0, 2, 1), (0, 1, 2)]
    check(set(tail) == set(tail_ordered), "ERR_S4_TAIL_MONOMIALS")

    h1 = p18_mon(m_j01[0], m_j01[1], m_j01[2])
    h2 = p18_mon(m_j02[0], m_j02[1], m_j02[2])
    h3 = {}
    for idx, (ex, ey, ez) in enumerate(tail_ordered):
        h1 = p18_add_sub(h1, p18_mon(ex, ey, ez, idx), 1)
        h2 = p18_add_sub(h2, p18_mon(ex, ey, ez, 5 + idx), 1)
        h3 = p18_add_sub(h3, p18_mon(ex, ey, ez, 10 + idx), 1)
    h_vec = [h1, h2, h3]
    j_mat = [[p18_deriv_xyz(h_vec[r], c) for c in range(3)] for r in range(3)]

    tr_j = p18_add_sub(j_mat[0][0], p18_add_sub(j_mat[1][1], j_mat[2][2], 1), 1)
    s2_j = p18_add_sub(
        p18_add_sub(p18_mul(j_mat[0][0], j_mat[1][1]), p18_mul(j_mat[0][1], j_mat[1][0]), -1),
        p18_add_sub(
            p18_add_sub(p18_mul(j_mat[0][0], j_mat[2][2]), p18_mul(j_mat[0][2], j_mat[2][0]), -1),
            p18_add_sub(p18_mul(j_mat[1][1], j_mat[2][2]), p18_mul(j_mat[1][2], j_mat[2][1]), -1),
            1,
        ),
        1,
    )
    e_1 = p18_xyz_coeff(tr_j, 1, 1, 0)
    e_2 = p18_xyz_coeff(s2_j, 3, 1, 0)
    e_3 = p18_xyz_coeff(s2_j, 3, 0, 1)
    e_4 = p18_xyz_coeff(s2_j, 2, 2, 0)

    # Autonomously solve over F_3 for linear multipliers Q_1, Q_2, Q_3 in span{1, b_2, c_2}
    # such that E_4 + Q_1*E_1 + Q_2*E_2 + Q_3*E_3 == 2 mod 3!
    z18 = tuple([0] * 18)
    b2_p = p18_mon(0, 0, 0, 6)
    c2_p = p18_mon(0, 0, 0, 11)
    ansatz = [{z18: 1}, b2_p, c2_p]
    cols = []
    mon_set = {z18} | set(e_4.keys())
    for er in (e_1, e_2, e_3):
        for ab in ansatz:
            pr = p18_mul(ab, er)
            cols.append(pr)
            mon_set.update(pr.keys())
    rhs = p18_add_sub({z18: 2}, e_4, -1)
    mon_list = sorted(mon_set | set(rhs.keys()))
    aug = [[cols[c].get(m, 0) for c in range(9)] + [rhs.get(m, 0)] for m in mon_list]
    ech, pivs = rref_rows_fp(aug, 10, 3)
    check(9 not in pivs and len(pivs) == 9, "ERR_S4_NULLSTELLENSATZ_SOLVER_RANK")
    sol = [0] * 9
    for r_idx, pc in enumerate(pivs):
        sol[pc] = ech[r_idx][9]
    qs = [{}, {}, {}]
    for r in range(3):
        for b_i in range(3):
            if sol[r * 3 + b_i] != 0:
                sc = {k: (v * sol[r * 3 + b_i]) % 3 for k, v in ansatz[b_i].items()}
                qs[r] = p18_add_sub(qs[r], sc, 1)
    cert = p18_add_sub(
        e_4,
        p18_add_sub(p18_mul(qs[0], e_1), p18_add_sub(p18_mul(qs[1], e_2), p18_mul(qs[2], e_3), 1), 1),
        1,
    )
    target_const = 2
    check(cert == {z18: target_const}, "ERR_S4_NULLSTELLENSATZ_RESIDUAL")
    return {"nullstellensatz_residual": target_const, "multipliers_discovered": len(pivs)}


def verify_s4_char3_cubic_gl3_orbits():
    ns_info = rederive_char3_nullstellensatz_18var()
    clean7 = [pack_exp(a, b, c) for a in range(3) for b in range(3) for c in range(3) if a + b + c == 3]
    mons2 = [pack_exp(a, b, c) for a in range(3) for b in range(3) for c in range(3) if a + b + c == 2]
    id3 = [P_X, P_Y, P_Z]

    # 1. Exhaustive sweep on the single canonical 2D plane W_0 = span(y, z), where clean cubics
    # have basis {y^2 z, y z^2} (size 3^6 = 729), proving completeness without brute-forcing 3^21!
    m_y2z = pack_exp(0, 2, 1)
    m_yz2 = pack_exp(0, 1, 2)
    plane_kellers = set()
    for code in range(729):
        tmp = code
        coeffs = []
        for _ in range(6):
            coeffs.append(tmp % 3)
            tmp //= 3
        h_cand = []
        for comp in range(3):
            d_c = {}
            if coeffs[2 * comp]:
                d_c[m_y2z] = coeffs[2 * comp]
            if coeffs[2 * comp + 1]:
                d_c[m_yz2] = coeffs[2 * comp + 1]
            h_cand.append(d_c)
        f_cand = [poly_add_sub(id3[i], h_cand[i], 1, 3) for i in range(3)]
        if det3_symbolic(jacobian_3d(f_cand, 3), 3) == P_ONE:
            plane_kellers.add(tuple(h_cand[c].get(m, 0) for c in range(3) for m in clean7))
    check(len(plane_kellers) == 27, "ERR_S4_CANONICAL_PLANE_27")

    # 2. GL_3(F_3) (|G| = 11,232) orbit-stabilizer enumeration on V_clean = (F_3[x,y,z]_3^clean)^3
    gl3_pairs = generate_gl3_f3()

    def conj_clean_cubic(h_polys, a_m, a_inv):
        lin_rows = [
            poly_mod_clean(
                {
                    pack_exp(1, 0, 0): a_m[r][0],
                    pack_exp(0, 1, 0): a_m[r][1],
                    pack_exp(0, 0, 1): a_m[r][2],
                },
                3,
            )
            for r in range(3)
        ]
        rpows = [[P_ONE, lin_rows[r], poly_mul_mod(lin_rows[r], lin_rows[r], 3)] for r in range(3)]
        sub = []
        for comp in range(3):
            acc = {}
            for m, coeff in h_polys[comp].items():
                e0, e1, e2 = unpack_exp(m)
                term = poly_mul_mod(poly_mul_mod(rpows[0][e0], rpows[1][e1], 3), rpows[2][e2], 3)
                acc = poly_add_sub(acc, poly_scale_mod(term, coeff, 3), 1, 3)
            sub.append({m: v for m, v in acc.items() if max(unpack_exp(m)) < 3})
        out_p = []
        for r in range(3):
            rp = {}
            for c in range(3):
                if a_inv[r][c] != 0 and sub[c]:
                    rp = poly_add_sub(rp, poly_scale_mod(sub[c], a_inv[r][c], 3), 1, 3)
            out_p.append(rp)
        vec = tuple(out_p[c].get(m, 0) for c in range(3) for m in clean7)
        return vec, out_p

    seeds_clean = [
        ([{}, {}, {}], 1, 11232),
        ([{m_y2z: 1}, {}, {}], 104, 108),
        ([{}, {m_y2z: 1}, {m_yz2: 2}], 234, 48),
    ]
    clean_union = {}
    for sd_h, exp_orb, exp_stab in seeds_clean:
        sd_v = tuple(sd_h[c].get(m, 0) for c in range(3) for m in clean7)
        orb = {}
        stab = 0
        for a_m, a_inv in gl3_pairs:
            v_im, p_im = conj_clean_cubic(sd_h, a_m, a_inv)
            orb[v_im] = p_im
            if v_im == sd_v:
                stab += 1
        ok_orb = (len(orb) == exp_orb) and (stab == exp_stab) and (len(orb) * stab == 11232)
        check(ok_orb, "ERR_S4_CLEAN_ORBIT_STAB")
        check(not (set(clean_union.keys()) & set(orb.keys())), "ERR_S4_CLEAN_ORBIT_OVERLAP")
        clean_union.update(orb)

    clean_total = len(clean_union)
    plane_in_c3 = plane_kellers.issubset(set(clean_union.keys()))
    check(clean_total == 339 and plane_in_c3, "ERR_S4_CLEAN_TOTAL_339")

    # 3. Stratify all 339 Frobenius-clean Keller representatives by component-span rank,
    # explicit inverse X - H(X), direct F_3^3 image sizes, and full F_9^3 fiber histograms.
    cnt_id = 0
    cnt_rk1_aut = 0
    cnt_rk1_bij_f3 = 0
    cnt_rk1_im9 = 0
    cnt_rk2 = 0
    rk2_im_hist = {}
    bij_hidden_maps = []

    for vec in sorted(clean_union.keys()):
        h_p = clean_union[vec]
        f_p = [poly_add_sub(id3[i], h_p[i], 1, 3) for i in range(3)]
        jh = jacobian_3d(h_p, 3)
        check(det3_symbolic(jacobian_3d(f_p, 3), 3) == P_ONE, "ERR_S4_NOT_KELLER")
        jh2_nz = any(
            bool(
                poly_add_sub(
                    poly_add_sub(
                        poly_mul_mod(jh[r][0], jh[0][c], 3),
                        poly_mul_mod(jh[r][1], jh[1][c], 3),
                        1,
                        3,
                    ),
                    poly_mul_mod(jh[r][2], jh[2][c], 3),
                    1,
                    3,
                )
            )
            for r in range(3)
            for c in range(3)
        )
        check(not jh2_nz, "ERR_S4_JH_SQUARE_NONZERO")

        span_rows = [[h_p[r].get(m, 0) for m in clean7] for r in range(3)]
        _, pivs_h = rref_rows_fp(span_rows, 7, 3)
        rk_h = len(pivs_h)

        # Check candidate inverse X - H(X) via two-sided Horner composition; non-automorphisms
        # are separated by direct F_3^3 non-injectivity (234 span-rank-2 and 12 span-rank-1
        # image-9 maps) or F_9^3 3-to-1 fiber collapse + Cartier core dim 1 (12 maps).
        cand_inv = [poly_add_sub(id3[i], h_p[i], -1, 3) for i in range(3)]
        gf_ok = horner_compose_3d(cand_inv, f_p, 3) == id3
        is_aut = gf_ok and (horner_compose_3d(f_p, cand_inv, 3) == id3)

        im_f3 = {
            (
                poly_eval_fp(f_p[0], (x0, y0, z0), 3),
                poly_eval_fp(f_p[1], (x0, y0, z0), 3),
                poly_eval_fp(f_p[2], (x0, y0, z0), 3),
            )
            for x0 in range(3)
            for y0 in range(3)
            for z0 in range(3)
        }
        if rk_h == 0:
            check(is_aut and len(im_f3) == 27, "ERR_S4_ID_CLASS")
            cnt_id += 1
        elif rk_h == 1:
            if is_aut:
                check(len(im_f3) == 27, "ERR_S4_RK1_AUT_IM")
                cnt_rk1_aut += 1
            elif len(im_f3) == 27:
                cnt_rk1_bij_f3 += 1
                bij_hidden_maps.append(f_p)
            else:
                check(len(im_f3) == 9, "ERR_S4_RK1_IM9")
                cnt_rk1_im9 += 1
        else:
            check(rk_h == 2 and (not is_aut) and len(im_f3) < 27, "ERR_S4_RK2_NONINV")
            rk2_im_hist[len(im_f3)] = rk2_im_hist.get(len(im_f3), 0) + 1
            cnt_rk2 += 1

    check(cnt_id == 1 and cnt_rk1_aut == 80, "ERR_S4_81_AUTOMORPHISMS")
    check(cnt_rk1_bij_f3 == 12 and cnt_rk1_im9 == 12 and cnt_rk2 == 234, "ERR_S4_258_NONINVERTIBLE_SPLIT")
    check(rk2_im_hist == {15: 210, 21: 24}, "ERR_S4_RK2_IM_HIST")

    # Verify all 12 F_3^3-bijective hidden-Frobenius maps have chain [4, 1, 1] (dim K_Cart == 1)
    # and full F_9^3 fiber histogram: exactly 243 attained image points, each of multiplicity 3.
    f9_pts = [(a, b) for a in range(3) for b in range(3)]
    expected_f9_fiber = 3
    for f_hid in bij_hidden_maps:
        ch_hid, core_hid = dual_krylov_cartier_core(f_hid, 3)
        check(ch_hid == [4, 1, 1] and len(core_hid) == 1, "ERR_S4_HIDDEN_FROB_CARTIER_DIM1")
        fib_hist = {}
        for x9 in f9_pts:
            for y9 in f9_pts:
                for z9 in f9_pts:
                    pt9 = (x9, y9, z9)
                    img9 = (
                        fp2_eval_poly3(f_hid[0], pt9, 3, 2),
                        fp2_eval_poly3(f_hid[1], pt9, 3, 2),
                        fp2_eval_poly3(f_hid[2], pt9, 3, 2),
                    )
                    fib_hist[img9] = fib_hist.get(img9, 0) + 1
        ok_hist = (len(fib_hist) == 243) and (set(fib_hist.values()) == {expected_f9_fiber})
        check(ok_hist, "ERR_S4_F9_3TO1_COLLAPSE")

    return {
        "nullstellensatz": ns_info,
        "gl3_clean_orbits": [1, 104, 234],
        "clean_total": clean_total,
        "full_keller_cubics_F3": clean_total * 19683,
        "clean_automorphisms": cnt_id + cnt_rk1_aut,
        "clean_non_invertible_span_rk2": cnt_rk2,
        "clean_span_rk2_F3_image_hist": {"15": rk2_im_hist[15], "21": rk2_im_hist[21]},
        "clean_hidden_frob_bij_F3": cnt_rk1_bij_f3,
        "clean_hidden_frob_im9_F3": cnt_rk1_im9,
        "clean_hidden_frob_F9_attained_targets_and_multiplicity": [243, expected_f9_fiber],
    }


# ---------------------------------------------------------------------------
# Suite S5: Theorem 3C Finite-Field Images & 2026 Alpoge / Huq-Kuruvilla Controls
# ---------------------------------------------------------------------------

def verify_s5_nagata_anick_and_2026_controls():
    d3 = poly_add_sub(poly_mul_mod(P_X, P_Z, 3), poly_mul_mod(P_Y, P_Y, 3), 1, 3)
    nag3 = build_nagata_endomorphism(d3, 3)
    nag3_z3 = build_nagata_endomorphism(poly_add_sub(d3, {pack_exp(0, 0, 3): 1}, 1, 3), 3)
    nag3_x3 = build_nagata_endomorphism(poly_add_sub(d3, {pack_exp(3, 0, 0): 1}, 1, 3), 3)

    def f3_im_card(f_m):
        return len(
            {
                (
                    poly_eval_fp(f_m[0], (x, y, z), 3),
                    poly_eval_fp(f_m[1], (x, y, z), 3),
                    poly_eval_fp(f_m[2], (x, y, z), 3),
                )
                for x in range(3)
                for y in range(3)
                for z in range(3)
            }
        )

    im_nag = f3_im_card(nag3)
    im_z3 = f3_im_card(nag3_z3)
    im_x3 = f3_im_card(nag3_x3)
    exp_im_x3 = 19
    check(im_nag == 27 and im_z3 == 27 and im_x3 == exp_im_x3, "ERR_S5_NAGATA_ANICK_F3_IMAGE")

    # Direct rational-fiber witness check over (0, 0, 1) on F_3^3 and F_5^3 (Theorem 3C)
    fib_001_p3 = sorted(
        (x, y, z)
        for x in range(3)
        for y in range(3)
        for z in range(3)
        if tuple(poly_eval_fp(nag3_x3[c], (x, y, z), 3) for c in range(3)) == (0, 0, 1)
    )
    exp_fib_001_p3 = [(0, 0, 1), (2, 1, 1)]
    check(fib_001_p3 == exp_fib_001_p3, "ERR_S5_NAGATA_ANICK_F3_FIBER_001")
    img_221_p3 = tuple(poly_eval_fp(nag3_x3[c], (2, 2, 1), 3) for c in range(3))
    check(img_221_p3 == (2, 1, 1), "ERR_S5_NAGATA_ANICK_221_IMAGE")

    d5 = poly_add_sub(poly_mul_mod(P_X, P_Z, 5), poly_mul_mod(P_Y, P_Y, 5), 1, 5)
    nag5_x5 = build_nagata_endomorphism(poly_add_sub(d5, {pack_exp(5, 0, 0): 1}, 1, 5), 5)
    fib_001_p5 = sorted(
        (x, y, z)
        for x in range(5)
        for y in range(5)
        for z in range(5)
        if tuple(poly_eval_fp(nag5_x5[c], (x, y, z), 5) for c in range(3)) == (0, 0, 1)
    )
    check(fib_001_p5 == [(0, 0, 1), (4, 1, 1)], "ERR_S5_NAGATA_ANICK_F5_FIBER_001")

    alp_z = build_alpoge_2026_z()
    exp_alp_det = -2
    check(det3_symbolic(jacobian_3d(alp_z, None), None) == {0: exp_alp_det}, "ERR_S5_ALPOGE_Z_DET")

    alp5 = [
        poly_mod_clean(alp_z[0], 5),
        poly_mod_clean(alp_z[1], 5),
        poly_scale_mod(poly_mod_clean(alp_z[2], 5), 2, 5),
    ]
    fib5 = [(0, 0, 1), (1, 1, 4), (4, 4, 4)]
    vals5 = [[poly_eval_fp(alp5[c], pt, 5) for c in range(3)] for pt in fib5]
    check(vals5 == [[1, 0, 0], [1, 0, 0], [1, 0, 0]], "ERR_S5_ALPOGE_F5_COLLISION")

    # Huq-Kuruvilla (July 2026, arXiv:2607.20968) char-2 separable counterexample:
    # (x + x^2 y, y + x z + x^2 y z, z + x^2 z^2) is Keller in char 2, NOT Keller in p = 3, 5!
    hk_map = [
        {pack_exp(1, 0, 0): 1, pack_exp(2, 1, 0): 1},
        {pack_exp(0, 1, 0): 1, pack_exp(1, 0, 1): 1, pack_exp(2, 1, 1): 1},
        {pack_exp(0, 0, 1): 1, pack_exp(2, 0, 2): 1},
    ]
    check(det3_symbolic(jacobian_3d(hk_map, 2), 2) == P_ONE, "ERR_S5_HK_CHAR2_KELLER")
    check(det3_symbolic(jacobian_3d(hk_map, 3), 3) != P_ONE, "ERR_S5_HK_CHAR3_NONKELLER")
    check(det3_symbolic(jacobian_3d(hk_map, 5), 5) != P_ONE, "ERR_S5_HK_CHAR5_NONKELLER")

    return {
        "nagata_F3_images": [im_nag, im_z3, im_x3],
        "nagata_anick_fiber_001_F3": [list(pt) for pt in fib_001_p3],
        "nagata_anick_fiber_001_F5": [list(pt) for pt in fib_001_p5],
        "alpoge_2026_Z_det": exp_alp_det,
        "huq_kuruvilla_2026_char2_vs_p3_p5_checked": True,
    }


def run_routed_suite(route=None):
    if route == "S1":
        return {"S1": verify_s1_cartier_determinant_and_blindness()}
    if route == "S2":
        return {"S2": verify_s2_dual_krylov_and_depth_law()}
    if route == "S3":
        return {"S3": verify_s3_quartic_hessian_orbits()}
    if route == "S4":
        return {"S4": verify_s4_char3_cubic_gl3_orbits()}
    if route == "S5":
        return {"S5": verify_s5_nagata_anick_and_2026_controls()}
    return {
        "S1": verify_s1_cartier_determinant_and_blindness(),
        "S2": verify_s2_dual_krylov_and_depth_law(),
        "S3": verify_s3_quartic_hessian_orbits(),
        "S4": verify_s4_char3_cubic_gl3_orbits(),
        "S5": verify_s5_nagata_anick_and_2026_controls(),
    }


# ---------------------------------------------------------------------------
# Static AST / Format Self-Audit & 49 On-Disk AST-Locked Physical Mutations
# ---------------------------------------------------------------------------

ALLOWED_STDLIB = {
    "ast",
    "concurrent",
    "concurrent.futures",
    "hashlib",
    "json",
    "os",
    "subprocess",
    "sys",
    "tempfile",
}

MUTATION_SPEC = [
    (
        'SM01_poly_add_sub_sign',
        'algorithm',
        'poly_add_sub',
        'S1',
        '        nv_sum = out.get(k, 0) + sign_b * v',
        '        nv_sum = out.get(k, 0) + v',
        'ERR_S1_1D_BAREISS_DET',
    ),
    (
        'SM02_poly_add_sub_drop_unit',
        'algorithm',
        'poly_add_sub',
        'S1',
        '        if nv_sum != 0:',
        '        if nv_sum > 1:',
        'ERR_S1_1D_BAREISS_DET',
    ),
    (
        'SM03_poly_mul_mod_xor_exp',
        'algorithm',
        'poly_mul_mod',
        'S1',
        '            k = ka + kb',
        '            k = ka ^ kb',
        'ERR_S1_1D_BAREISS_DET',
    ),
    (
        'SM04_poly_mul_mod_add_coeff',
        'algorithm',
        'poly_mul_mod',
        'S1',
        '            nv = out.get(k, 0) + va * vb',
        '            nv = out.get(k, 0) + va + vb',
        'ERR_S1_1D_BAREISS_DET',
    ),
    (
        'SM05_poly_deriv_drop_exp_factor',
        'algorithm',
        'poly_deriv_packed',
        'S1',
        '            nv = (v * exp_v) % p if (p is not None) else (v * exp_v)',
        '            nv = v % p if (p is not None) else v',
        'ERR_S1_1D_BAREISS_DET',
    ),
    (
        'SM06_poly_deriv_wrong_shift',
        'algorithm',
        'poly_deriv_packed',
        'S1',
        '                out[k - step] = nv',
        '                out[k] = nv',
        'ERR_S1_1D_BAREISS_DET',
    ),
    (
        'SM07_poly_exact_div_wrong_qexp',
        'algorithm',
        'poly_exact_div',
        'S1',
        '        q_exp = lead_r - lead_d',
        '        q_exp = lead_r + lead_d',
        'ERR_EXACT_DIV_STALL',
    ),
    (
        'SM08_poly_exact_div_rem_sign',
        'algorithm',
        'poly_exact_div',
        'S1',
        '            nv = (rem.get(ke, 0) - q_coeff * vd) % p',
        '            nv = (rem.get(ke, 0) + q_coeff * vd) % p',
        'ERR_EXACT_DIV_STALL',
    ),
    (
        'SM09_bareiss_missing_swap_sign',
        'algorithm',
        'poly_bareiss_det',
        'S1',
        '            b_sign = -b_sign',
        '            b_sign = b_sign',
        'ERR_S1_1D_BAREISS_DET',
    ),
    (
        'SM10_bareiss_cross_sign',
        'algorithm',
        'poly_bareiss_det',
        'S1',
        '                    num = poly_add_sub(left, right, -1, p)',
        '                    num = poly_add_sub(left, right, 1, p)',
        'ERR_S1_1D_BAREISS_DET',
    ),
    (
        'SM11_fp2_mul_norm_sign',
        'algorithm',
        'fp2_mul',
        'S1',
        '    re = (u[0] * v[0] + nonres * u[1] * v[1]) % p',
        '    re = (u[0] * v[0] - nonres * u[1] * v[1]) % p',
        'ERR_FP2_ZERO_INV',
    ),
    (
        'SM12_fp2_mul_imag_sign',
        'algorithm',
        'fp2_mul',
        'S1',
        '    im = (u0_v1 := (u[0] * v[1] + u[1] * v[0]) % p)',
        '    im = (u0_v1 := (u[0] * v[1] - u[1] * v[0]) % p)',
        'ERR_FP2_ZERO_INV',
    ),
    (
        'SM13_fp2_mat_det_overwrite',
        'algorithm',
        'fp2_mat_det',
        'S1',
        '        det_val = fp2_mul(det_val, pv, p, nonres)',
        '        det_val = pv',
        'ERR_S1_F9_LAGRANGE_INTERP',
    ),
    (
        'SM14_fp2_mat_det_elim_sign',
        'algorithm',
        'fp2_mat_det',
        'S1',
        '                    a_mat[r][c] = fp2_sub(a_mat[r][c], prod, p)',
        '                    a_mat[r][c] = fp2_add(a_mat[r][c], prod, p)',
        'ERR_S1_F9_LAGRANGE_INTERP',
    ),
    (
        'SM15_fp2_lagrange_denom_sign',
        'algorithm',
        'fp2_lagrange_interp',
        'S1',
        '                denom = fp2_mul(denom, fp2_sub(xi, xj, p), p, nonres)',
        '                denom = fp2_mul(denom, fp2_add(xi, xj, p), p, nonres)',
        'ERR_FP2_ZERO_INV',
    ),
    (
        'SM16_fp2_lagrange_root_sign',
        'algorithm',
        'fp2_lagrange_interp',
        'S1',
        '                basis = fp2_poly1d_mul(basis, [fp2_neg(xj, p), (1, 0)], p, nonres)',
        '                basis = fp2_poly1d_mul(basis, [xj, (1, 0)], p, nonres)',
        'ERR_S1_F9_VANDERMONDE_MATCH',
    ),
    (
        'SM17_cartier_top_residue',
        'algorithm',
        'cartier_top_n',
        'S1',
        '    c_res = p - 1',
        '    c_res = 0',
        'ERR_S1_1D_BAREISS_DET',
    ),
    (
        'SM18_cartier_top_shift',
        'algorithm',
        'cartier_top_n',
        'S1',
        '            ni = (i - c_res) // p',
        '            ni = (i + c_res) // p',
        'ERR_S1_1D_BAREISS_DET',
    ),
    (
        'SM19_cartier_omega1_pad',
        'algorithm',
        'cartier_omega1_3d',
        'S1',
        '    pads = [pack_exp(0, pm1, pm1), pack_exp(pm1, 0, pm1), pack_exp(pm1, pm1, 0)]',
        '    pads = [pack_exp(pm1, pm1, 0), pack_exp(0, pm1, pm1), pack_exp(pm1, 0, pm1)]',
        'ERR_S1_3D_KAHLER_LOG_INVARIANCE',
    ),
    (
        'SM20_cartier_omega1_wrong_dim',
        'algorithm',
        'cartier_omega1_3d',
        'S1',
        '        out.append(cartier_top_n(padded, 3, p))',
        '        out.append(cartier_top_n(padded, 2, p))',
        'ERR_S1_3D_KAHLER_LOG_INVARIANCE',
    ),
    (
        'SM21_horner_compose_z_sign',
        'algorithm',
        'horner_compose_3d',
        'S2',
        '                                acc_z = poly_add_sub(acc_z, {0: by_z[k]}, 1, p)',
        '                                acc_z = poly_add_sub(acc_z, {0: by_z[k]}, -1, p)',
        'ERR_S2_HORNER_GF:nagata_p3',
    ),
    (
        'SM22_horner_compose_swap_fy',
        'algorithm',
        'horner_compose_3d',
        'S2',
        '                    acc_y = poly_mul_mod(acc_y, fy, p)',
        '                    acc_y = poly_mul_mod(acc_y, fz, p)',
        'ERR_S2_HORNER_GF:nagata_p3',
    ),
    (
        'SM23_mf_solver_wrong_residue',
        'algorithm',
        'build_direct_mf_solver',
        'S2',
        '            a0 = (pm1 - (i % p)) % p',
        '            a0 = i % p',
        'ERR_MAT_INV_SINGULAR',
    ),
    (
        'SM24_mf_solver_wrong_deg',
        'algorithm',
        'build_direct_mf_solver',
        'S2',
        '                d = qi + qj + qk',
        '                d = qi + qj',
        'ERR_REL_CARTIER_DEGREE_OVERFLOW',
    ),
    (
        'SM25_apply_mf_recurrence_sign',
        'algorithm',
        'apply_mf_rel_cartier',
        'S2',
        '                        cur_rhs[r] = poly_add_sub(cur_rhs[r], prod_mc, -1, p)',
        '                        cur_rhs[r] = poly_add_sub(cur_rhs[r], prod_mc, 1, p)',
        'ERR_S2_DUAL_KRYLOV_CHAIN:nagata_p3',
    ),
    (
        'SM26_apply_mf_keep_scalar_leak',
        'algorithm',
        'apply_mf_rel_cartier',
        'S2',
        '            if 0 in out[b]:',
        '            if -1 in out[b]:',
        'ERR_DUAL_KRYLOV_UNCLOSED_BASIS',
    ),
    (
        'SM27_dual_krylov_quotient_sign',
        'algorithm',
        'dual_krylov_cartier_core',
        'S2',
        '                prow[pc] = (-k_ech[r_idx][q]) % p',
        '                prow[pc] = k_ech[r_idx][q] % p',
        'ERR_S2_DUAL_KRYLOV_CHAIN:quartic_hess_idx3_inv_p5',
    ),
    (
        'SM28_dual_krylov_missing_transpose',
        'algorithm',
        'dual_krylov_cartier_core',
        'S2',
        '            t_tr = [[cols[i][j] for j in range(m)] for i in range(m)]',
        '            t_tr = [[cols[j][i] for j in range(m)] for i in range(m)]',
        'ERR_S2_DUAL_KRYLOV_CHAIN:nagata_p3',
    ),
    (
        'SM29_s1_wrong_3d_p3_exp',
        'oracle_or_hygiene',
        'verify_s1_cartier_determinant_and_blindness',
        'S1',
        '    exp_3d_p3 = 9',
        '    exp_3d_p3 = 3',
        'ERR_S1_3D_BAREISS_DET',
    ),
    (
        'SM30_s1_wrong_2d_p5_exp',
        'oracle_or_hygiene',
        'verify_s1_cartier_determinant_and_blindness',
        'S1',
        '    exp_2d_p5 = 10',
        '    exp_2d_p5 = 2',
        'ERR_S1_F25_LAGRANGE_INTERP',
    ),
    (
        'SM31_s2_depth_law_shift',
        'oracle_or_hygiene',
        'verify_s2_dual_krylov_and_depth_law',
        'S2',
        '            r_expected = int_log_p(deg_inf, p) + 1',
        '            r_expected = int_log_p(deg_inf, p) + 2',
        'ERR_S2_DEPTH_LAW:nagata_p3',
    ),
    (
        'SM32_s2_odd_degree_trap_floor',
        'oracle_or_hygiene',
        'verify_s2_dual_krylov_and_depth_law',
        'S2',
        '    d_star_x3 = (p3 * sigma_x3) // 2',
        '    d_star_x3 = (p3 * sigma_x3) // 2 - 1',
        'ERR_S2_ODD_DEGREE_TRAP_FLOOR',
    ),
    (
        'SM33_s3_f3_nilpotent_count',
        'oracle_or_hygiene',
        'verify_s3_quartic_hessian_orbits',
        'S3',
        '    check(nilp_total_f3 == 729 and non_nilp_f3 == 18954, "ERR_S3_F3_729_18954_SPLIT")',
        '    check(nilp_total_f3 == 243 and non_nilp_f3 == 19440, "ERR_S3_F3_729_18954_SPLIT")',
        'ERR_S3_F3_729_18954_SPLIT',
    ),
    (
        'SM34_s3_f5_quartic_total',
        'oracle_or_hygiene',
        'verify_s3_quartic_hessian_orbits',
        'S3',
        '    check(f5_total == 145 and plane_in_u5, "ERR_S3_F5_TOTAL_145")',
        '    check(f5_total == 125 and plane_in_u5, "ERR_S3_F5_TOTAL_145")',
        'ERR_S3_F5_TOTAL_145',
    ),
    (
        'SM35_s4_nullstellensatz_const',
        'oracle_or_hygiene',
        'rederive_char3_nullstellensatz_18var',
        'S4',
        '    target_const = 2',
        '    target_const = 0',
        'ERR_S4_NULLSTELLENSATZ_RESIDUAL',
    ),
    (
        'SM36_s4_nullstellensatz_e4_monom',
        'algorithm',
        'rederive_char3_nullstellensatz_18var',
        'S4',
        '    e_4 = p18_xyz_coeff(s2_j, 2, 2, 0)',
        '    e_4 = p18_xyz_coeff(s2_j, 1, 2, 1)',
        'ERR_S4_NULLSTELLENSATZ_SOLVER_RANK',
    ),
    (
        'SM37_s4_clean_cubic_339',
        'oracle_or_hygiene',
        'verify_s4_char3_cubic_gl3_orbits',
        'S4',
        '    check(clean_total == 339 and plane_in_c3, "ERR_S4_CLEAN_TOTAL_339")',
        '    check(clean_total == 338 and plane_in_c3, "ERR_S4_CLEAN_TOTAL_339")',
        'ERR_S4_CLEAN_TOTAL_339',
    ),
    (
        'SM38_s4_f9_fiber_size',
        'oracle_or_hygiene',
        'verify_s4_char3_cubic_gl3_orbits',
        'S4',
        '    expected_f9_fiber = 3',
        '    expected_f9_fiber = 1',
        'ERR_S4_F9_3TO1_COLLAPSE',
    ),
    (
        'SM39_s5_nagata_anick_im19',
        'oracle_or_hygiene',
        'verify_s5_nagata_anick_and_2026_controls',
        'S5',
        '    exp_im_x3 = 19',
        '    exp_im_x3 = 27',
        'ERR_S5_NAGATA_ANICK_F3_IMAGE',
    ),
    (
        'SM40_s5_alpoge_z_det',
        'oracle_or_hygiene',
        'verify_s5_nagata_anick_and_2026_controls',
        'S5',
        '    exp_alp_det = -2',
        '    exp_alp_det = 1',
        'ERR_S5_ALPOGE_Z_DET',
    ),
    (
        'SM41_s1_wrong_3d_p5_exp_50_to_2',
        'oracle_or_hygiene',
        'verify_s1_cartier_determinant_and_blindness',
        'S1',
        '    exp_3d_p5 = 50',
        '    exp_3d_p5 = 2',
        'ERR_S1_3D_P5_SYM_EXP50_LOCK',
    ),
    (
        'SM42_s5_nagata_fake_witness_221',
        'oracle_or_hygiene',
        'verify_s5_nagata_anick_and_2026_controls',
        'S5',
        '    exp_fib_001_p3 = [(0, 0, 1), (2, 1, 1)]',
        '    exp_fib_001_p3 = [(0, 0, 1), (2, 1, 1), (2, 2, 1)]',
        'ERR_S5_NAGATA_ANICK_F3_FIBER_001',
    ),
    (
        'SM43_direct_complement_exp',
        'algorithm',
        'direct_complement_rel_cartier',
        'S2',
        '        c0 = pm1 - b0',
        '        c0 = b0',
        'ERR_S2_DIRECT_COMPLEMENT_FORMULA',
    ),
    (
        'SM44_s2_ambient_dim_309944_typo',
        'oracle_or_hygiene',
        'verify_s2_dual_krylov_and_depth_law',
        'S2',
        '    exp_dim_v_d_star_x3 = 310123',
        '    exp_dim_v_d_star_x3 = 309944',
        'ERR_S2_AMBIENT_DIM_BINOM_LOCK',
    ),
    (
        'SM45_s2_p2_n1_dstar_eq_sigma',
        'oracle_or_hygiene',
        'verify_s2_dual_krylov_and_depth_law',
        'S2',
        '    exp_d_star_p2_n1 = 1',
        '    exp_d_star_p2_n1 = 2',
        'ERR_S2_P2_N1_BOUNDARY_EQUALITY',
    ),
    (
        'SM46_s2_tuple_21_radius_zero',
        'oracle_or_hygiene',
        'verify_s2_dual_krylov_and_depth_law',
        'S2',
        '    exp_tuple21_radius = 0',
        '    exp_tuple21_radius = 1',
        'ERR_S2_TUPLE_21_RADIUS_ZERO',
    ),
    (
        'SM47_s3_f5_iso_no_o3_triang',
        'oracle_or_hygiene',
        'verify_s3_quartic_hessian_orbits',
        'S3',
        '    exp_o3_fixed_hits = 0',
        '    exp_o3_fixed_hits = 1',
        'ERR_S3_F5_ISO_NO_O3_TRIANG',
    ),
    (
        'SM48_s2_restricted_t0_fixed_alg',
        'algorithm',
        'verify_s2_dual_krylov_and_depth_law',
        'S2',
        '        t0_fixed_nz = sum(1 for c_u in range(1, p_att) if (t0_scalar * c_u) % p_att == c_u)',
        '        t0_fixed_nz = sum(1 for c_u in range(1, p_att) if ((t0_scalar + 2) * c_u) % p_att == c_u)',
        'ERR_S2_RESTRICTED_T0_NO_FIXED_ODD_P',
    ),
    (
        'SM49_s2_p5_all_1920_coverage_alg',
        'algorithm',
        'verify_s2_dual_krylov_and_depth_law',
        'S2',
        '            q_scale_list = [1, 2, 3, 4]',
        '            q_scale_list = [1, 2, 3]',
        'ERR_S2_TUPLE_21_RADIUS_ZERO',
    ),
]


def static_source_audit(raw_bytes):
    check(b"\r" not in raw_bytes, "ERR_AUDIT_CRLF_DETECTED")
    check(all(b < 128 for b in raw_bytes), "ERR_AUDIT_NON_ASCII")
    src_text = raw_bytes.decode("ascii")
    check(not src_text.startswith("#!"), "ERR_AUDIT_SHEBANG_FORBIDDEN")
    lines = src_text.splitlines()
    max_w = max((len(ln) for ln in lines), default=0)
    check(max_w <= 108, "ERR_AUDIT_LINE_WIDTH_EXCEEDED:" + str(max_w))

    tree = ast.parse(src_text, feature_version=(3, 9))
    fn_map = {}
    for top in tree.body:
        if isinstance(top, ast.FunctionDef):
            fn_map[top.name] = (top.lineno, top.end_lineno, ast.dump(top))

    for node in ast.walk(tree):
        check(not isinstance(node, ast.Div), "ERR_AUDIT_AST_DIV_FORBIDDEN")
        check(not isinstance(node, ast.Assert), "ERR_AUDIT_ASSERT_FORBIDDEN")
        if isinstance(node, ast.Constant):
            ok_c = (node.value is None) or isinstance(node.value, (int, str, bool, bytes))
            check(ok_c, "ERR_AUDIT_NON_INT_CONSTANT")
        if isinstance(node, ast.Name):
            check(node.id != ("fl" + "oat"), "ERR_AUDIT_FLOAT_NAME_FORBIDDEN")
        if isinstance(node, ast.Import):
            for alias in node.names:
                check(alias.name in ALLOWED_STDLIB, "ERR_AUDIT_FORBIDDEN_IMPORT:" + alias.name)
        if isinstance(node, ast.ImportFrom):
            mod = node.module or ""
            check(mod in ALLOWED_STDLIB, "ERR_AUDIT_FORBIDDEN_FROM_IMPORT:" + mod)
    return src_text, lines, fn_map, max_w


def run_disk_mutation_audit(orig_bytes, orig_lines, orig_fn_map):
    check(len(MUTATION_SPEC) >= 36, "ERR_MUTATION_COUNT_BELOW_36")
    distinct_fns = {entry[2] for entry in MUTATION_SPEC}
    check(len(distinct_fns) >= 15, "ERR_MUTATION_DISTINCT_FNS_BELOW_15")
    algo_count = sum(1 for entry in MUTATION_SPEC if entry[1] == "algorithm")
    oracle_count = sum(1 for entry in MUTATION_SPEC if entry[1] == "oracle_or_hygiene")
    check(algo_count + oracle_count == len(MUTATION_SPEC), "ERR_MUTATION_CATEGORY_SPLIT")

    used_lines = set()
    prepared = []

    with tempfile.TemporaryDirectory(prefix="char_p_cartier_mut_") as tmp_dir:
        # 1. Verify bad-CLI contract on disk: rc == 2, stdout == b"CLI_USAGE\n", stderr == b""
        opt_flags = ["-O"] if sys.flags.optimize else []
        cli_probe = subprocess.run(
            [sys.executable, "-B", "-S"] + opt_flags + [os.path.abspath(__file__), "--bad-arg"],
            capture_output=True,
            check=False,
        )
        check(
            cli_probe.returncode == 2 and cli_probe.stdout == b"CLI_USAGE\n" and cli_probe.stderr == b"",
            "ERR_CLI_CONTRACT_SELF_TEST",
        )

        # 2. Materialize & AST-lock every physical mutant file on disk
        for mut_id, _, fn_name, sec_tag, orig_ln, mut_ln, exp_diag in MUTATION_SPEC:
            check(fn_name in orig_fn_map, "ERR_MUT_UNKNOWN_FN:" + fn_name)
            matches = [idx for idx, ln in enumerate(orig_lines) if ln == orig_ln]
            check(len(matches) == 1, "ERR_MUT_NONUNIQUE_LINE:" + mut_id)
            l_idx = matches[0]
            check(l_idx not in used_lines, "ERR_MUT_DUPLICATE_LINE:" + mut_id)
            used_lines.add(l_idx)

            f_start, f_end, f_dump = orig_fn_map[fn_name]
            check(f_start <= (l_idx + 1) <= f_end, "ERR_MUT_OUTSIDE_FN_SPAN:" + mut_id)

            mut_lines = list(orig_lines)
            mut_lines[l_idx] = mut_ln
            mut_path = os.path.join(tmp_dir, mut_id + ".py")
            with open(mut_path, "wb") as fh:
                fh.write(("\n".join(mut_lines) + "\n").encode("ascii"))

            with open(mut_path, "rb") as fh:
                disk_bytes = fh.read()
            _, disk_lines, disk_fn_map, _ = static_source_audit(disk_bytes)
            diffs = sum(1 for a, b in zip(orig_lines, disk_lines) if a != b)
            check(diffs == 1 and len(disk_lines) == len(orig_lines), "ERR_MUT_DISK_DIFF:" + mut_id)
            check(disk_fn_map[fn_name][2] != f_dump, "ERR_MUT_NO_AST_CHANGE:" + mut_id)
            for other_fn, (_, _, o_dump) in orig_fn_map.items():
                if other_fn != fn_name:
                    check(disk_fn_map[other_fn][2] == o_dump, "ERR_MUT_AST_LEAK:" + mut_id)
            prepared.append((mut_id, fn_name, sec_tag, mut_path, exp_diag))

        drv_src = (
            "import importlib.util, sys\n"
            "sys.stdout.reconfigure(encoding='utf-8', newline='\\n')\n"
            "sys.stderr.reconfigure(encoding='utf-8', newline='\\n')\n"
            "p, tag, exp_opt = sys.argv[1], sys.argv[2], int(sys.argv[3])\n"
            "if sys.flags.optimize != exp_opt:\n"
            "    sys.stdout.write('OPT_FLAG_MISMATCH\\n')\n"
            "    sys.exit(3)\n"
            "sp = importlib.util.spec_from_file_location('mut_cartier_mod', p)\n"
            "mod = importlib.util.module_from_spec(sp)\n"
            "sp.loader.exec_module(mod)\n"
            "try:\n"
            "    mod.run_routed_suite(tag)\n"
            "except mod.VerificationError as exc:\n"
            "    sys.stdout.write('MUTANT_KILLED:' + str(exc) + '\\n')\n"
            "    sys.exit(1)\n"
            "sys.stdout.write('MUTANT_SURVIVED\\n')\n"
            "sys.exit(0)\n"
        )
        drv_path = os.path.join(tmp_dir, "_run_mutant_drv.py")
        with open(drv_path, "wb") as fh:
            fh.write(drv_src.encode("ascii"))

        exp_opt_s = str(int(sys.flags.optimize))

        def exec_one_mutant(item):
            mut_id, fn_name, sec_tag, mut_path, exp_diag = item
            proc = subprocess.run(
                [sys.executable, "-B", "-S"] + opt_flags + [drv_path, mut_path, sec_tag, exp_opt_s],
                capture_output=True,
                timeout=25,
                check=False,
            )
            exp_bytes = ("MUTANT_KILLED:" + exp_diag + "\n").encode("utf-8")
            ok_kill = (proc.returncode == 1) and (proc.stderr == b"") and (proc.stdout == exp_bytes)
            raw_out = proc.stdout.decode("utf-8", errors="replace")
            got_repr = raw_out.replace("\r", "\\r").replace("\n", "\\n")
            return mut_id, fn_name, ok_kill, proc.returncode, got_repr

        with concurrent.futures.ThreadPoolExecutor(max_workers=8) as pool:
            outcomes = list(pool.map(exec_one_mutant, prepared))

    for mut_id, _, ok_kill, rc_val, diag_txt in outcomes:
        err_m = "ERR_MUTANT_SURVIVED_OR_WRONG_DIAG:" + mut_id + ":" + diag_txt
        check(ok_kill, err_m)

    return {
        "total_mutations": len(MUTATION_SPEC),
        "killed_mutations": len(outcomes),
        "algorithm_mutations": algo_count,
        "oracle_or_hygiene_mutations": oracle_count,
        "distinct_top_level_functions": len(distinct_fns),
        "distinct_physical_lines": len(used_lines),
        "exact_byte_diagnostic_match": True,
        "bad_cli_contract_verified": True,
    }


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    if len(sys.argv) != 1:
        sys.stdout.write("CLI_USAGE\n")
        sys.exit(2)

    src_path = os.path.abspath(__file__)
    with open(src_path, "rb") as fh:
        raw_bytes = fh.read()

    _, lines, fn_map, max_w = static_source_audit(raw_bytes)
    suite_results = run_routed_suite(None)
    mut_summary = run_disk_mutation_audit(raw_bytes, lines, fn_map)
    sha256_hex = hashlib.sha256(raw_bytes).hexdigest()

    payload = {
        "scope": "odd_char_3d_keller_cartier",
        "verifier": "verify_f01_char_p_cartier_second.py",
        "status": "ALL_CHECKS_PASSED",
        "static_audit": {
            "ascii_only": True,
            "no_shebang": True,
            "lf_only": True,
            "max_line_width": max_w,
            "max_line_width_limit": 108,
            "zero_float": True,
            "zero_ast_div": True,
            "zero_assert": True,
            "stdlib_only": sorted(ALLOWED_STDLIB),
            "top_level_functions": len(fn_map),
        },
        "suites": suite_results,
        "mutation_audit": mut_summary,
        "verifier_sha256": sha256_hex,
    }
    sys.stdout.write(json.dumps(payload, sort_keys=True, indent=2) + "\n")


if __name__ == "__main__":
    main()
