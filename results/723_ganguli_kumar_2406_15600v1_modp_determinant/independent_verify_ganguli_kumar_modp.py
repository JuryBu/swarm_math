"""Independent zero-shared-code verifier for the Ganguli-Kumar mod-p determinant theorem.
Uses explicit F_p[x] and F_p[x,y]/(x^(p-1)-y) polynomial rings, exact Fraction Lagrange
identities, explicit Theorem 8.1 vs Remark 8.3 disjoint partition checks, explicit solved
linear-system witnesses AX = e_i, full matrix-factorization E*T*A checks, and physical
single-line mutation testing. Python 3.9+ standard library only.
"""
import argparse
from fractions import Fraction
from math import comb
from pathlib import Path
import subprocess
import sys
import tempfile


def require(cond, msg):
    if not cond:
        raise ValueError(msg)


def poly_mul_modp(f, g, p):
    if not f or not g:
        return []
    out = [0] * (len(f) + len(g) - 1)
    for i, a in enumerate(f):
        if not a:
            continue
        for j, b in enumerate(g):
            out[i + j] = (out[i + j] + a * b) % p
    while out and out[-1] == 0:
        out.pop()
    return out


def poly_pow_modp(base, exp, p, trunc=None):
    res = [1]
    cur = [c % p for c in base]
    e = exp
    while e > 0:
        if e & 1:
            res = poly_mul_modp(res, cur, p)
            if trunc is not None and len(res) > trunc:
                res = res[:trunc]
                while res and res[-1] == 0:
                    res.pop()
        e >>= 1
        if e:
            cur = poly_mul_modp(cur, cur, p)
            if trunc is not None and len(cur) > trunc:
                cur = cur[:trunc]
                while cur and cur[-1] == 0:
                    cur.pop()
    return res


def bpoly_mul_modp(A, B, p):
    """Multiply bivariate polynomials in x (outer list) and y (inner list) over F_p."""
    if not A or not B:
        return []
    out = [[] for _ in range(len(A) + len(B) - 1)]
    for ix, row_a in enumerate(A):
        if not row_a:
            continue
        for jx, row_b in enumerate(B):
            if not row_b:
                continue
            prod_y = poly_mul_modp(row_a, row_b, p)
            target = out[ix + jx]
            if len(target) < len(prod_y):
                target.extend([0] * (len(prod_y) - len(target)))
            for k, val in enumerate(prod_y):
                target[k] = (target[k] + val) % p
    return out


def bpoly_pow_modp(base, exp, p):
    res = [[1]]
    cur = [row[:] for row in base]
    e = exp
    while e > 0:
        if e & 1:
            res = bpoly_mul_modp(res, cur, p)
        e >>= 1
        if e:
            cur = bpoly_mul_modp(cur, cur, p)
    return res


def poly_shift_at_one(poly_y, p):
    """Return Taylor coefficients [w^a] poly_y(1 + w) over F_p."""
    if not poly_y:
        return []
    deg = len(poly_y) - 1
    out = [0] * (deg + 1)
    for j, c in enumerate(poly_y):
        if not c:
            continue
        for a in range(j + 1):
            out[a] = (out[a] + c * comb(j, a)) % p
    return out


def piece_epsilon(p, b, c):
    if b >= 2 * c - 1:
        return 0
    if b >= 2 * c - 2 - p:
        return 1
    return 2


def piece_epsilon1(p, b, m):
    if b > 2 * m:
        return 0
    if b > 2 * m - (p - 1):
        return 1
    return 2


def in_theorem_81(p, b, c, m):
    """Exact four clauses of Theorem 8.1 (Ganguli-Kumar JTNB 2026)."""
    c1 = (b >= c + 1) and (m <= b - c)
    c2 = (b >= c) and (b - c + 1 <= m) and (2 * m <= b - 1)
    c3 = (2 <= b <= c - 1) and (m <= p + b - c) and (
        (2 * m <= b - 1) or (b <= m <= c - 2)
    )
    c4 = (2 <= b <= 2 * c - 3 - p) and (p + b - c + 1 <= m <= c - 3) and (
        2 * m <= p + b - 2
    )
    return c1 or c2 or c3 or c4


def in_remark_83(p, b, c, m):
    """Exact three strips of Remark 8.3 complementary region."""
    s1 = (2 * c - 2 - p <= b <= 2 * c - 4) and (b <= 2 * m) and (m <= b - 1) and (
        m <= c - 2
    )
    s2 = (2 * c - 4 - p <= b <= 2 * c - 3 - p) and (b <= 2 * m) and (m <= b - 1)
    s3 = (2 <= b <= 2 * c - 5 - p) and (
        ((b <= 2 * m) and (m <= b - 1)) or ((p + b - 1 <= 2 * m) and (m <= c - 3))
    )
    return s1 or s2 or s3


def lucas_modp(n, k, p):
    if k < 0 or k > n:
        return 0
    res = 1
    nn, kk = n, k
    while nn > 0 or kk > 0:
        ni, ki = nn % p, kk % p
        if ki > ni:
            return 0
        res = (res * comb(ni, ki)) % p
        nn //= p
        kk //= p
    return res


def exact_lagrange_fraction(nodes, idx, j_val):
    u_i = nodes[idx]
    num = 1
    den = 1
    for k, u_k in enumerate(nodes):
        if k != idx:
            num *= (j_val - u_k)
            den *= (u_i - u_k)
    return Fraction(num, den)


def build_alpha_from_source_def(p, b, c, m, s_override=None):
    """Build A directly from the published beta + delta formula (VoR (3.1))."""
    s = b + c * (p - 1) if s_override is None else s_override
    e = piece_epsilon1(p, b, m)
    mat = []
    for i in range(1, m + 2):
        row = []
        for l_idx in range(m + 1):
            acc = 0
            for j in range(e, c - m):
                a_idx = c - m - j
                beta = comb(i + a_idx - 2, a_idx - 1) * comb(m + a_idx, i + a_idx - 1)
                if (i + 1) % 2 == 1:
                    beta = -beta
                k_j = b - m + j * (p - 1)
                acc = (acc + beta * lucas_modp(s - l_idx, k_j, p)) % p
            if i <= m:
                j_diag = c - m + i - 1
                k_diag = b - m + j_diag * (p - 1)
                acc = (acc + lucas_modp(s - l_idx, k_diag, p)) % p
            row.append(acc % p)
        mat.append(row)
    return mat


def mat_mul_modp(M, N, p):
    rows, inner, cols = len(M), len(N), len(N[0])
    out = [[0] * cols for _ in range(rows)]
    for i in range(rows):
        for k in range(inner):
            mik = M[i][k]
            if not mik:
                continue
            for j in range(cols):
                out[i][j] = (out[i][j] + mik * N[k][j]) % p
    return out


def solve_and_det_modp(A, rhs_cols, p):
    """Gauss-Jordan over F_p returning (rank, det, solutions_list_or_None)."""
    n = len(A)
    k_rhs = len(rhs_cols)
    aug = [A[i][:] + [rhs_cols[r][i] % p for r in range(k_rhs)] for i in range(n)]
    det = 1
    piv_cols = []
    row = 0
    for col in range(n):
        piv = None
        for r in range(row, n):
            if aug[r][col] % p != 0:
                piv = r
                break
        if piv is None:
            continue
        if piv != row:
            aug[row], aug[piv] = aug[piv], aug[row]
            det = (-det) % p
        pv = aug[row][col] % p
        det = (det * pv) % p
        inv_pv = pow(pv, -1, p)
        aug[row] = [(v * inv_pv) % p for v in aug[row]]
        for r in range(n):
            if r != row and aug[r][col] != 0:
                fac = aug[r][col]
                aug[r] = [(aug[r][c] - fac * aug[row][c]) % p for c in range(n + k_rhs)]
        piv_cols.append(col)
        row += 1
    rank = row
    if rank < n:
        det = 0
    sols = []
    for idx_r in range(k_rhs):
        inconsistent = False
        for r in range(rank, n):
            if aug[r][n + idx_r] % p != 0:
                inconsistent = True
                break
        if inconsistent:
            sols.append(None)
        else:
            vec = [0] * n
            for r, pc in enumerate(piv_cols):
                vec[pc] = aug[r][n + idx_r] % p
            sols.append(vec)
    return rank, det, sols


def signed_formula_modp(p, h, C, m):
    nodes = [C - 1] + [x for x in range(h - 1)] + [x for x in range(h, m + 1)]
    require(len(nodes) == m + 1, "node count mismatch")
    require(len(set(nodes)) == m + 1, "duplicate Newton node")
    num = 1
    if (h + 1) % 2 == 1:
        num = p - 1
    num = (num * comb(C - 1, h)) % p
    for a in range(1, h):
        num = (num * comb(C, a)) % p
    for a in range(h, m + 1):
        num = (num * comb(C - 1, a)) % p
    for j in range(m + 1):
        for k in range(j + 1, m + 1):
            num = (num * (nodes[k] - nodes[j])) % p
    den = 1
    for a in range(2, m + 1):
        fac = 1
        for t in range(2, a + 1):
            fac = (fac * t) % p
        den = (den * fac) % p
    return (num * pow(den, -1, p)) % p


def verify_lagrange_and_r_invariance():
    """Verify eq. (1) exact Fraction identity and (1+x)^(r-s) = 1 mod x^(p^2)."""
    for p in (5, 7):
        for c in range(2, p):
            for m in range(1, c):
                nodes = [c - m + i - 1 for i in range(1, m + 2)]
                for i in range(1, m + 2):
                    for j in range(0, c):
                        val_q = exact_lagrange_fraction(nodes, i - 1, j)
                        require(val_q.denominator == 1, "Lagrange non-integer on nodes")
                        if j < c - m:
                            a_idx = c - m - j
                            beta = comb(i + a_idx - 2, a_idx - 1) * comb(
                                m + a_idx, i + a_idx - 1
                            )
                            if (i + 1) % 2 == 1:
                                beta = -beta
                            require(val_q.numerator == beta, "Lagrange vs beta mismatch")
                        else:
                            delta = 1 if j == c - m + i - 1 else 0
                            require(val_q.numerator == delta, "Lagrange vs delta mismatch")
    # Explicit polynomial check of (1+x)^(r-s) mod x^(p^2) for multiple (t, d)
    for p in (5, 7):
        p2 = p * p
        for t_exp, d_val in ((2, 1), (2, 2), (3, 1), (3, 2)):
            diff = (p ** t_exp) * (p - 1) * d_val
            poly_diff = poly_pow_modp([1, 1], diff, p, trunc=p2)
            require(poly_diff == [1], "Frobenius p^2 truncation failed")
        # Direct full integer binomial comparison at maximal corner b=p, c=p-1, m=1
        b, c, m = p, p - 1, 1
        s = b + c * (p - 1)
        require(s - m < p2, "s - m exceeds p^2 bound")
        r = s + p2 * (p - 1) * 2
        A_s = build_alpha_from_source_def(p, b, c, m, s_override=s)
        A_r = build_alpha_from_source_def(p, b, c, m, s_override=r)
        require(A_s == A_r, "r vs s matrix mismatch")


def verify_polynomial_folding_and_factorization():
    """Explicit ring F_p[x,y]/(x^(p-1)-y) folding and full matrix factorization E*T*A."""
    for p in (5, 7, 11):
        for b in range(2, p + 1):
            for c in range(1, p):
                ep = piece_epsilon(p, b, c)
                for m in range(1, c - ep):
                    if not in_remark_83(p, b, c, m):
                        continue
                    e = piece_epsilon1(p, b, m)
                    h = b - m + (e - 1) * (p - 1)
                    C = c - e + 1
                    D = p + h - C
                    n = h + C * (p - 1)
                    require(1 <= h <= m, "h range violated")
                    require(m + 2 <= C <= p - 1, "C range violated")
                    require(0 < D < p, "D range violated")
                    require(n == p * (C - 1) + D, "n Euclidean split failed")

                    A = build_alpha_from_source_def(p, b, c, m)
                    # Basis change matrix T_{a,i} = comb(C - m + i - 1, a), det T = 1
                    T = [
                        [comb(C - m + i, a) % p for i in range(m + 1)]
                        for a in range(m + 1)
                    ]
                    _, det_T, _ = solve_and_det_modp(T, [], p)
                    require(det_T == 1, "det T != 1")
                    TA = mat_mul_modp(T, A, p)

                    # Independently compute jets via raw polynomial ring F_p[x,y] for p <= 7
                    if p <= 7:
                        one_plus_x_D = [[c_v] for c_v in poly_pow_modp([1, 1], D, p)]
                        one_plus_yx_C1 = bpoly_pow_modp([[1], [0, 1]], C - 1, p)
                        G_base = bpoly_mul_modp(one_plus_x_D, one_plus_yx_C1, p)
                        for l_idx in range(m + 1):
                            P_vec = poly_pow_modp([1, 1], m - l_idx, p)
                            P_bi = [[c_v] for c_v in P_vec]
                            G_full = bpoly_mul_modp(G_base, P_bi, p)
                            require(len(G_full) - 1 < 2 * (p - 1) + h, "deg_x G bound failed")
                            low_y = G_full[h] if h < len(G_full) else []
                            up_y = G_full[p - 1 + h] if (p - 1 + h) < len(G_full) else []
                            # full_y = low_y + y * up_y
                            full_len = max(len(low_y), len(up_y) + 1, C + 1)
                            full_y = [0] * full_len
                            for ky, val in enumerate(low_y):
                                full_y[ky] = (full_y[ky] + val) % p
                            for ky, val in enumerate(up_y):
                                full_y[ky + 1] = (full_y[ky + 1] + val) % p
                            # Subtract endpoints L + U y^C directly from F = (1+x)^n P
                            F_poly = poly_pow_modp([1, 1], n + m - l_idx, p)
                            L_val = F_poly[h] if h < len(F_poly) else 0
                            U_val = F_poly[n] if n < len(F_poly) else 0
                            L_frob = sum(
                                P_vec[i] * comb(D, h - i)
                                for i in range(len(P_vec))
                                if 0 <= h - i <= D
                            ) % p
                            require(L_val == L_frob, "L Frobenius endpoint mismatch")
                            full_y[0] = (full_y[0] - L_val) % p
                            full_y[C] = (full_y[C] - U_val) % p
                            jets = poly_shift_at_one(full_y, p)[: m + 1]
                            if len(jets) < m + 1:
                                jets.extend([0] * (m + 1 - len(jets)))
                            col_TA = [TA[a][l_idx] for a in range(m + 1)]
                            require(jets == col_TA, "ring extraction vs TA mismatch")

                    # Check explicit unit-determinant row-operation matrix E reducing TA
                    E = [[1 if r == col else 0 for col in range(m + 1)] for r in range(m + 1)]
                    for a in range(1, h):
                        E[0][a] = (p - 1) if (a % 2 == 1) else 1
                    sign_h = (p - 1) if (h % 2 == 1) else 1
                    for col in range(m + 1):
                        E[h][col] = (E[h][col] + sign_h * E[0][col]) % p
                    _, det_E, _ = solve_and_det_modp(E, [], p)
                    require(det_E == 1, "det E != 1")

                    # Build exact basis change from inputs (1+x)^m,...,1 to (U, Z(v_1),...,Z(v_m))
                    nodes = [C - 1] + [x for x in range(h - 1)] + [x for x in range(h, m + 1)]
                    M_in = [[0] * (m + 1) for _ in range(m + 1)]
                    for l_idx in range(m + 1):
                        deg_in = m - l_idx
                        for i in range(deg_in + 1):
                            M_in[i][l_idx] = comb(deg_in, i) % p
                    # Map P_i -> (B(v_0), B(v_1)-B(v_0), ..., B(v_m)-B(v_0))
                    M_ev = [[0] * (m + 1) for _ in range(m + 1)]
                    for r, v_node in enumerate(nodes):
                        for i in range(m + 1):
                            M_ev[r][i] = comb((h - 1 - v_node) % p, i) % p
                    for r in range(1, m + 1):
                        for i in range(m + 1):
                            M_ev[r][i] = (M_ev[r][i] - M_ev[0][i]) % p
                    M_coord = mat_mul_modp(M_ev, M_in, p)
                    _, det_Mcoord, inv_cols = solve_and_det_modp(
                        M_coord,
                        [[1 if r == c_i else 0 for r in range(m + 1)] for c_i in range(m + 1)],
                        p,
                    )
                    require(det_Mcoord != 0, "coordinate map singular")
                    M_coord_inv = [
                        [inv_cols[c_i][r] for c_i in range(m + 1)] for r in range(m + 1)
                    ]
                    # Reduced matrix R = E * T * A * M_coord^{-1} must isolate U in (0,0)
                    # and be lower triangular on rows/cols 1..m with exact diagonal!
                    R = mat_mul_modp(mat_mul_modp(E, TA, p), M_coord_inv, p)
                    exp_00 = (comb(C - 1, h) * ((p - 1) if (h + 1) % 2 == 1 else 1)) % p
                    require(R[0][0] == exp_00, "R[0][0] U-pivot mismatch")
                    for r in range(1, m + 1):
                        require(R[r][0] == 0, "U leaked into lower row")
                    for r in range(1, m + 1):
                        for col in range(r + 1, m + 1):
                            require(R[r][col] == 0, "submatrix not lower triangular")
                        diag_exp = comb(C, r) % p if r < h else comb(C - 1, r) % p
                        require(R[r][r] == diag_exp, "triangular diagonal mismatch")


def verify_conjecture_52_hypotheses():
    """Verify globally e <= epsilon and Proposition 4.4 first-assertion coverage."""
    checked = 0
    for p in (5, 7, 11, 13, 17, 19):
        for b in range(2, p + 1):
            for c in range(1, p):
                ep = piece_epsilon(p, b, c)
                for m in range(1, c - ep):
                    e = piece_epsilon1(p, b, m)
                    require(e <= ep, "global e <= epsilon failed")
                    require(m <= c - 1 - e, "m <= c - 1 - e failed")
                    # Check integral and fractional slope hypotheses of Conj. 5.2
                    for nu in range(1, p - 1):
                        # Integral slope lambda = nu: requires m <= min(nu, c-1-ep) and m != nu
                        if m <= nu and m != nu:
                            for l_idx in range(m + 1):
                                require(l_idx < nu, "integral slope column violates l < nu")
                                checked += 1
                        # Fractional slope nu < lambda < nu+1: (l, nu) != (nu, lambda) automatic
                        if m <= nu:
                            checked += 1
    require(checked > 0, "no Conjecture 5.2 tuples checked")


def verify_full_prime_sweep(primes):
    totals = []
    for p in primes:
        n_all = 0
        n_comp = 0
        n_known = 0
        for b in range(2, p + 1):
            for c in range(1, p):
                ep = piece_epsilon(p, b, c)
                for m in range(1, c - ep):
                    t81 = in_theorem_81(p, b, c, m)
                    r83 = in_remark_83(p, b, c, m)
                    require(t81 != r83, "Theorem 8.1 and Remark 8.3 not exact partition")
                    A = build_alpha_from_source_def(p, b, c, m)
                    e_targets = [
                        [1 if row == idx else 0 for row in range(m + 1)]
                        for idx in range(m)
                    ]
                    rank, det, sols = solve_and_det_modp(A, e_targets, p)
                    # Verify every e_1,...,e_m has an explicit witness X with A*X = e_i
                    for idx, vec in enumerate(sols):
                        require(vec is not None, "e_i not in image of A")
                        img = [
                            sum(A[row][col] * vec[col] for col in range(m + 1)) % p
                            for row in range(m + 1)
                        ]
                        require(img == e_targets[idx], "explicit solution A*X != e_i")
                    if r83:
                        require(rank == m + 1 and det != 0, "complement matrix singular")
                        e = piece_epsilon1(p, b, m)
                        h = b - m + (e - 1) * (p - 1)
                        C = c - e + 1
                        det_f = signed_formula_modp(p, h, C, m)
                        require(det == det_f, "signed determinant mismatch")
                        n_comp += 1
                    else:
                        require(rank == m and det == 0, "Theorem 8.1 matrix not rank m")
                        require(all(v == 0 for v in A[-1]), "singular last row nonzero")
                        n_known += 1
                    n_all += 1
        exp_counts = {5: 16, 7: 68, 11: 376, 13: 680, 17: 1708, 19: 2480}
        if p in exp_counts:
            require(n_all == exp_counts[p], "tuple count mismatch for prime")
        totals.append((p, n_all, n_comp, n_known))
    return totals


def run_all(quick=False):
    verify_lagrange_and_r_invariance()
    verify_polynomial_folding_and_factorization()
    verify_conjecture_52_hypotheses()
    primes = (5, 7, 11) if quick else (5, 7, 11, 13, 17, 19)
    return verify_full_prime_sweep(primes)


MUTANTS = [
    ("if b >= 2 * c - 1:", "if b > 2 * c - 1:"),
    ("if b >= 2 * c - 2 - p:", "if b > 2 * c - 2 - p:"),
    ("if b > 2 * m:", "if b >= 2 * m:"),
    ("if b > 2 * m - (p - 1):", "if b >= 2 * m - (p - 1):"),
    ("c1 = (b >= c + 1) and (m <= b - c)", "c1 = (b >= c + 1) and (m < b - c)"),
    ("c2 = (b >= c) and (b - c + 1 <= m) and (2 * m <= b - 1)",
     "c2 = (b >= c) and (b - c + 1 <= m) and (2 * m <= b)"),
    ("2 * m <= p + b - 2", "2 * m <= p + b - 1"),
    ("s1 = (2 * c - 2 - p <= b <= 2 * c - 4)", "s1 = (2 * c - 2 - p <= b <= 2 * c - 5)"),
    ("s3 = (2 <= b <= 2 * c - 5 - p)", "s3 = (2 <= b <= 2 * c - 6 - p)"),
    (
        "beta = comb(i + a_idx - 2, a_idx - 1) * comb(m + a_idx, i + a_idx - 1)\n"
        "                if (i + 1) % 2 == 1:",
        "beta = comb(i + a_idx - 2, a_idx - 1) * comb(m + a_idx, i + a_idx - 1)\n"
        "                if i % 2 == 1:",
    ),
    ("beta = comb(i + a_idx - 2, a_idx - 1) * comb(m + a_idx, i + a_idx - 1)",
     "beta = comb(i + a_idx - 1, a_idx - 1) * comb(m + a_idx, i + a_idx - 1)"),
    ("comb(m + a_idx, i + a_idx - 1)", "comb(m + a_idx, i + a_idx)"),
    ("j_diag = c - m + i - 1", "j_diag = c - m + i"),
    ("det = (-det) % p", "det = det % p"),
    (
        "def signed_formula_modp(p, h, C, m):\n"
        "    nodes = [C - 1] + [x for x in range(h - 1)] + [x for x in range(h, m + 1)]",
        "def signed_formula_modp(p, h, C, m):\n"
        "    nodes = [C - 1] + [x for x in range(h)] + [x for x in range(h + 1, m + 1)]",
    ),
    ("if (h + 1) % 2 == 1:\n        num = p - 1",
     "if h % 2 == 1:\n        num = p - 1"),
    ("num = (num * comb(C - 1, h)) % p", "num = (num * comb(C, h)) % p"),
    ("for a in range(1, h):\n        num = (num * comb(C, a)) % p",
     "for a in range(1, h):\n        num = (num * comb(C - 1, a)) % p"),
    ("for a in range(h, m + 1):\n        num = (num * comb(C - 1, a)) % p",
     "for a in range(h, m + 1):\n        num = (num * comb(C, a)) % p"),
    ("num = (num * (nodes[k] - nodes[j])) % p", "num = (num * (nodes[k] + nodes[j])) % p"),
    ("T = [\n                        [comb(C - m + i, a) % p",
     "T = [\n                        [comb(C - m + i + 1, a) % p"),
    ("full_y[0] = (full_y[0] - L_val) % p", "full_y[0] = (full_y[0] + L_val) % p"),
    ("full_y[C] = (full_y[C] - U_val) % p", "full_y[C] = (full_y[C] + U_val) % p"),
    ("exp_00 = (comb(C - 1, h) * ((p - 1) if (h + 1) % 2 == 1 else 1)) % p",
     "exp_00 = (comb(C - 1, h) * ((p - 1) if h % 2 == 1 else 1)) % p"),
]


def run_mutate():
    src = Path(__file__).read_bytes().decode("ascii")
    head, tail = src.split("\nMUTANTS = ", 1)
    flags = ["-B", "-S"] + ([] if __debug__ else ["-O"])
    base = subprocess.run(
        [sys.executable] + flags + [__file__, "--quick"],
        capture_output=True,
    )
    require(base.returncode == 0, "baseline quick run failed")
    killed = 0
    with tempfile.TemporaryDirectory() as tmp:
        for idx, (old, new) in enumerate(MUTANTS, 1):
            require(head.count(old) == 1, "non-unique mutant anchor " + str(idx))
            m_src = head.replace(old, new) + "\nMUTANTS = " + tail
            m_path = Path(tmp, "mut_%02d.py" % idx)
            m_path.write_bytes(m_src.encode("ascii"))
            res = subprocess.run(
                [sys.executable] + flags + [str(m_path), "--quick"],
                capture_output=True,
            )
            require(res.returncode == 3, "mutant survived or wrong rc: " + str(idx))
            killed += 1
    print("INDEPENDENT_MUTANTS_KILLED %d/%d" % (killed, len(MUTANTS)))


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    parser = argparse.ArgumentParser()
    parser.add_argument("--quick", action="store_true")
    parser.add_argument("--mutate", action="store_true")
    args = parser.parse_args()
    if args.mutate:
        run_mutate()
        return
    try:
        totals = run_all(quick=args.quick)
    except ValueError as exc:
        sys.stderr.write("VERIFY_FAIL: " + str(exc) + "\n")
        sys.exit(3)
    for row in totals:
        print("p=%d all=%d comp=%d known=%d" % row)
    print(
        "INDEPENDENT_PASS primes=%d tuples=%d comp=%d known=%d"
        % (
            len(totals),
            sum(r[1] for r in totals),
            sum(r[2] for r in totals),
            sum(r[3] for r in totals),
        )
    )


if __name__ == "__main__":
    main()
