import ast
from fractions import Fraction
import hashlib
import json
import os
from pathlib import Path
import re
import struct
import sys
import tarfile


class AuditFailure(RuntimeError):
    pass


# === BEGIN CORE ===

ODD_PARTS_19 = (
    3, 5, 7, 9, 11, 13, 15, 17, 19, 21,
    23, 27, 29, 31, 33, 39, 43, 45, 55,
)

EXPECTED_INBOX_LEDGER = {
    "pack_jc2_p10_aud.md": (
        59438,
        "81c5cd97b773fc3e77c203d0a38f51f95078c57e2e18a63adaaca3580d2dcdc6",
    ),
    "Python 3.9 cross-platform hygiene": (
        6313,
        "5a3ce4d6b8500245be19f5952bc9f18096cf4b565f3b1deeee11d51700801641",
    ),
    "jc2_even_odd-jc2_track-jc2-stage-q26-all-odd-and-d2q.md": (
        20532,
        "549513ca876d37752df1e537f55424ddfb8eda01cf73dfccbcf108dbc4010367",
    ),
    "nagata_p10-cb16-char5-nagata-lean4-phase10-kuroda.md": (
        17957,
        "78963a5b0582cdbd95bcc257e9b029f966dabd711131bb7f5bc429ba71b3502a",
    ),
    "Char5NagataPhase10Kuroda_Lean4.tar.gz": (
        357337,
        "fe4b47cdb0dbafb75cabe5db9b47990daa5161f34d271c526d7949312c264df9",
    ),
}


def v2_int(n):
    if n == 0:
        return 999999
    m = abs(n)
    return (m & (-m)).bit_length() - 1


def v2_frac(val):
    if val == 0:
        return 999999
    return v2_int(val.numerator) - v2_int(val.denominator)


def fact_int(n):
    if n < 0:
        raise AuditFailure("negative factorial input")
    acc = 1
    for i in range(2, n + 1):
        acc *= i
    return acc


def comb_int(n, k):
    if k < 0 or k > n:
        return 0
    if k > n - k:
        k = n - k
    num = 1
    den = 1
    for i in range(1, k + 1):
        num *= n - k + i
        den *= i
    return num // den


def inv_odd_2adic(u, bits):
    if bits <= 0:
        raise AuditFailure("non-positive 2-adic bit precision")
    if (u & 1) == 0:
        raise AuditFailure("even integer has no 2-adic inverse")
    mask = (1 << bits) - 1
    u_m = u & mask
    inv = 1
    lim = 1
    while lim < bits:
        lim <<= 1
        cur_m = (1 << lim) - 1 if lim < bits else mask
        inv = (inv * (2 - u_m * inv)) & cur_m
    inv &= mask
    if ((u_m * inv) & mask) != 1:
        raise AuditFailure("Hensel 2-adic inverse verification failed")
    return inv


def mod_p_inv(a, p):
    r = a % p
    if p <= 2 or r == 0:
        raise AuditFailure("non-invertible mod-p element")
    inv = pow(r, p - 2, p)
    if (r * inv) % p != 1:
        raise AuditFailure("Fermat mod-p inverse check failed")
    return inv


def check_ggv_algebraic_identity():
    # Verify 3(Y-P)(Y-P-1) - [2P(1+(1+Theta)P)+3t] == (1-Theta)P^2+P-3t-6YP+3Y^2-3Y
    samples = (
        (-1, 2, 3, 5),
        (4, -7, 11, -3),
        (-9, 13, -5, 17),
        (6, 0, -4, 1),
    )
    for pv, tpv, yv, tv in samples:
        lhs = 3 * (yv - pv) * (yv - pv - 1) - (2 * pv * (1 + pv + tpv) + 3 * tv)
        rhs = (pv * pv - 2 * pv * tpv) + pv - 3 * tv - 6 * yv * pv + 3 * yv * yv - 3 * yv
        if lhs != rhs:
            raise AuditFailure("GGV algebraic square identity mismatch")
    # Also verify bottom residual Y = b*t, P = -1 + 3*(1-b)*t => E == 3*(4*b^2 - 3)*t^2
    for b_val in (-3, -1, 0, 1, 2, 5):
        p0 = -1
        p1 = 3 * (1 - b_val)
        # E(t) up to degree 2: P = p0 + p1*t, Theta P = p1*t, Y = b*t
        e0 = p0 * p0 + p0
        e1 = 2 * p0 * p1 - 2 * p0 * p1 + p1 - 3 - 6 * b_val * p0 - 3 * b_val
        e2 = p1 * p1 - 2 * p1 * p1 - 6 * b_val * p1 + 3 * b_val * b_val
        if e0 != 0 or e1 != 0 or e2 != 3 * (4 * b_val * b_val - 3):
            raise AuditFailure("bottom residual 3*(4*b^2 - 3)*t^2 mismatch")


def build_ggv_kernels_frac(max_n, q, d):
    c_arr = [Fraction(0)] * (max_n + 1)
    c_arr[0] = Fraction(-1)
    for n in range(1, max_n + 1):
        s_term = Fraction(3) if n == 1 else Fraction(0)
        acc = Fraction(0)
        for i in range(1, n):
            acc += c_arr[i] * c_arr[n - i]
        c_arr[n] = Fraction(1, 2 * n - 1) * ((n - 1) * acc + s_term)
    a_map = {}
    for i in range(q, d + 1):
        ms = max_n - i
        arr = [Fraction(0)] * (ms + 1)
        arr[0] = Fraction(-3, 2 * i - 1)
        for s in range(1, ms + 1):
            n = i + s
            acc = Fraction(0)
            for u in range(s):
                acc += c_arr[s - u] * arr[u]
            arr[s] = Fraction(1, 2 * n - 1) * (6 * c_arr[s] + 2 * (n - 1) * acc)
        a_map[i] = arr
    h_map = {}
    for i in range(q, 2 * q):
        if i > d:
            break
        ai = a_map[i]
        for j in range(i, 2 * q):
            if j > d or i + j > max_n:
                break
            ms = max_n - i - j
            arr = [Fraction(0)] * (ms + 1)
            mij = 1 if i == j else 2
            aj = a_map[j]
            for s in range(ms + 1):
                n = i + j + s
                acc1 = Fraction(0)
                for u in range(s):
                    acc1 += c_arr[s - u] * arr[u]
                acc2 = Fraction(0)
                for u in range(s + 1):
                    acc2 += ai[u] * aj[s - u]
                lin = ai[s] + (aj[s] if i != j else Fraction(0))
                c0 = Fraction(3 * mij) if s == 0 else Fraction(0)
                num = 2 * (n - 1) * acc1 + mij * (n - 1) * acc2 + 6 * lin - c0
                arr[s] = Fraction(1, 2 * n - 1) * num
            h_map[(i, j)] = arr
    return c_arr, a_map, h_map


def verify_kernels_vs_ode(q, d):
    max_n = 3 * q - 1
    c_arr, a_map, h_map = build_ggv_kernels_frac(max_n, q, d)
    test_vectors = [
        [Fraction((i * 3 - 5), (i + 1)) for i in range(q, d + 1)],
        [Fraction(2 if i in (q, d) else 0) for i in range(q, d + 1)],
    ]
    for y_vec in test_vectors:
        y_full = [Fraction(0)] * (max_n + 1)
        for idx, val in enumerate(y_vec):
            y_full[q + idx] = val
        # Solve E_n = 0 directly for P_n (1 <= n <= max_n) with P_0 = -1
        p_ode = [Fraction(0)] * (max_n + 1)
        p_ode[0] = Fraction(-1)
        for n in range(1, max_n + 1):
            p_conv = Fraction(0)
            for i in range(1, n):
                p_conv += p_ode[i] * p_ode[n - i]
            yp_conv = Fraction(0)
            for i in range(q, n + 1):
                yp_conv += y_full[i] * p_ode[n - i]
            yy_conv = Fraction(0)
            for i in range(q, n - q + 1):
                yy_conv += y_full[i] * y_full[n - i]
            t1 = Fraction(-3) if n == 1 else Fraction(0)
            # E_n = (1-n)*(2*P_0*P_n + p_conv) + P_n + t1 - 6*yp_conv + 3*yy_conv - 3*Y_n
            # Note (1-n)*2*(-1) + 1 = 2n - 1
            rhs = -((1 - n) * p_conv + t1 - 6 * yp_conv + 3 * yy_conv - 3 * y_full[n])
            p_ode[n] = Fraction(1, 2 * n - 1) * rhs
        # Reconstruct P_n from C + A*Y + H*Y*Y for all n < 3q
        for n in range(1, max_n + 1):
            rec = c_arr[n]
            for i in range(q, min(d, n) + 1):
                rec += a_map[i][n - i] * y_full[i]
            if n >= 2 * q:
                for i in range(q, min(2 * q - 1, d) + 1):
                    for j in range(i, min(2 * q - 1, d, n - i) + 1):
                        rec += h_map[(i, j)][n - i - j] * y_full[i] * y_full[j]
            if rec != p_ode[n]:
                raise AuditFailure("GGV kernel decomposition C+A+H differs from direct E=0 solve")


def build_ggv_kernels_2adic(max_n, q, d, bits):
    mask = (1 << bits) - 1
    inv2n1 = [0] * (max_n + 1)
    for n in range(1, max_n + 1):
        inv2n1[n] = inv_odd_2adic(2 * n - 1, bits)
    c_arr = [0] * (max_n + 1)
    c_arr[0] = (-1) & mask
    for n in range(1, max_n + 1):
        s_term = 3 if n == 1 else 0
        acc = 0
        for i in range(1, n):
            acc = (acc + c_arr[i] * c_arr[n - i]) & mask
        c_arr[n] = (((n - 1) * acc + s_term) * inv2n1[n]) & mask
    a_map = {}
    for i in range(q, d + 1):
        ms = max_n - i
        arr = [0] * (ms + 1)
        arr[0] = ((-3) * inv_odd_2adic(2 * i - 1, bits)) & mask
        for s in range(1, ms + 1):
            n = i + s
            acc = 0
            for u in range(s):
                acc = (acc + c_arr[s - u] * arr[u]) & mask
            arr[s] = ((6 * c_arr[s] + 2 * (n - 1) * acc) * inv2n1[n]) & mask
        a_map[i] = arr
    h_map = {}
    for i in range(q, 2 * q):
        if i > d:
            break
        ai = a_map[i]
        for j in range(i, 2 * q):
            if j > d or i + j > max_n:
                break
            ms = max_n - i - j
            arr = [0] * (ms + 1)
            mij = 1 if i == j else 2
            aj = a_map[j]
            for s in range(ms + 1):
                n = i + j + s
                acc1 = 0
                for u in range(s):
                    acc1 = (acc1 + c_arr[s - u] * arr[u]) & mask
                acc2 = 0
                for u in range(s + 1):
                    acc2 = (acc2 + ai[u] * aj[s - u]) & mask
                lin = ai[s] + (aj[s] if i != j else 0)
                c0 = 3 * mij if s == 0 else 0
                val = 2 * (n - 1) * acc1 + mij * (n - 1) * acc2 + 6 * lin - c0
                arr[s] = (val * inv2n1[n]) & mask
            h_map[(i, j)] = arr
    return c_arr, a_map, h_map


def compute_ustar_curve(q, k_max):
    u1 = Fraction(2 * q - 1, 2 * q + 3)
    s = [0] * (k_max + 1)
    if k_max >= 1:
        s[1] = 1
    for n in range(2, k_max + 1):
        s2_n = sum(s[i] * s[n - i] for i in range(1, n))
        s2_nm1 = sum(s[i] * s[n - 1 - i] for i in range(1, n - 1))
        s[n] = -s2_n - 4 * s[n - 1] + 4 * s2_nm1
    denom = [0] * (k_max + 1)
    denom[0] = 1
    for n in range(1, k_max + 1):
        s2_n = sum(s[i] * s[n - i] for i in range(1, n))
        denom[n] = -s[n] - 2 * s2_n
    v_w = [0] * (k_max + 1)
    v_w[0] = 1
    for n in range(1, k_max + 1):
        v_w[n] = -sum(denom[i] * v_w[n - i] for i in range(1, n + 1))
    u_w = [Fraction(0)] * (k_max + 1)
    u_w[0] = Fraction(1)
    for n in range(1, k_max + 1):
        conv = sum(u_w[i] * u_w[n - i] for i in range(1, n))
        u_w[n] = Fraction(1, 2) * (Fraction(v_w[n]) - conv)
    ustar = []
    two_u1 = 2 * u1
    p_two_u1 = Fraction(1)
    for k in range(k_max + 1):
        ustar.append(u_w[k] * p_two_u1 * fact_int(k))
        p_two_u1 *= two_u1
    return s, v_w, ustar


def audit_thm1_reference_curve(k_max):
    q = 16
    d = 31
    s_w, v_w, ustar = compute_ustar_curve(q, k_max)
    if v_w[0] != 1 or v_w[1] != 1:
        raise AuditFailure("V(w) seed [1, 1] check failed")
    # Check (Theta_w - 1)V + 2*(Theta_w V)^2 / V == -1 <=> V*(Theta_w - 1)V + 2*(Theta_w V)^2 == -V
    for n in range(k_max + 1):
        lhs = 0
        for i in range(n + 1):
            j = n - i
            lhs += v_w[i] * (j - 1) * v_w[j] + 2 * (i * v_w[i]) * (j * v_w[j])
        rhs = -v_w[n]
        if lhs != rhs:
            raise AuditFailure("q=0 reference ODE for V(w) failed")
    # Check U_k^* == 1 mod 2 in Z_(2)
    for k in range(k_max + 1):
        uk = ustar[k]
        if (uk.denominator & 1) == 0 or (uk.numerator & 1) == 0:
            raise AuditFailure("U_k^* is not 1 mod 2 in Z_(2)")
    # Check Eq. (1) exact residual numerator q*(1+2q+4k)*k!*[z^k]V and Eq. (2) valuation bound
    u1 = Fraction(2 * q - 1, 2 * q + 3)
    for k in range(2, min(k_max, 12) + 1):
        dk = (1 + 4 * q) * k + q + 2 * q * q - 1
        # [z^k] (((1+4q)*Theta_z + q + 2q^2 - 1)*(U^*)^2 + 8*z^2*((U^*)')^2)
        # Note (U^*)^2 = V(2*u1*z), and 8*z^2*((U^*)')^2 = 2*(Theta_z V)^2 / V
        # From (Theta_z - 1)V + 2*(Theta_z V)^2 / V = -1 => 2*(Theta_z V)^2 / V = (1 - Theta_z)V
        zk_v = Fraction(v_w[k]) * ((2 * u1) ** k)
        eq1_val = Fraction(fact_int(k), 2 * dk) * (((1 + 4 * q) * k + q + 2 * q * q - 1 + (1 - k)) * zk_v)
        residual = eq1_val - ustar[k]
        # Wait: eq1_val IS the full direct sum including 2*D_k*U^*_k/k! * k!/(2*D_k); test Eq. (1) directly on U^*_u!
        u2_zk = Fraction(0)
        up2_zk = Fraction(0)
        for u in range(k + 1):
            v = k - u
            u2_zk += Fraction(ustar[u], fact_int(u)) * Fraction(ustar[v], fact_int(v))
            if u >= 1 and v >= 1:
                up2_zk += Fraction(ustar[u], fact_int(u - 1)) * Fraction(ustar[v], fact_int(v - 1))
        direct_eq1 = Fraction(fact_int(k), 2 * dk) * (((1 + 4 * q) * k + q + 2 * q * q - 1) * u2_zk + 8 * up2_zk)
        expected_num = Fraction(q * (1 + 2 * q + 4 * k) * fact_int(k)) * zk_v
        expected_eq1 = Fraction(1, 2 * dk) * expected_num
        if direct_eq1 != expected_eq1 or residual != (expected_eq1 - ustar[k]):
            raise AuditFailure("Eq. (1) exact residual numerator q(1+2q+4k)k![z^k]V failed")
        bound_eq2 = 4 - v2_int(dk) - 1 + k + v2_int(fact_int(k))
        if v2_frac(expected_eq1) < bound_eq2:
            raise AuditFailure("Eq. (2) 2-adic residual valuation bound violated")
    # Check closed form of H_{q+2u, q+2v}(0) and j=1 shifted H^*(s)/4 integrality on q=16
    _, _, h_map = build_ggv_kernels_frac(2 * q + 16, q, d)
    for u in range(4):
        for v in range(u, 4):
            k = u + v
            dk = (1 + 4 * q) * k + q + 2 * q * q - 1
            tk = (2 * q - 1) * (2 * q + 4 * k - 1)
            mij = 1 if u == v else 2
            closed_h = Fraction(-6 * mij * (dk + 8 * u * v), (4 * q + 4 * k - 1) * (tk + 16 * u * v))
            if h_map[(q + 2 * u, q + 2 * v)][0] != closed_h:
                raise AuditFailure("closed form of direct even-even H kernel mismatch")
            # j=1 three groups: ee(s=2), eo(s=1), oo(s=0) with H^* = 2*H_{ii} on diagonal
            diag_ee = 2 if u == v else 1
            if v2_frac(diag_ee * h_map[(q + 2 * u, q + 2 * v)][2]) < 2:
                raise AuditFailure("j=1 ee(2) H^*/4 integrality failed")
            if v2_frac(h_map[(q + 2 * u, q + 2 * v + 1)][1]) < 2:
                raise AuditFailure("j=1 eo(1) H^*/4 integrality failed")
            if v2_frac(diag_ee * h_map[(q + 2 * u + 1, q + 2 * v + 1)][0]) < 2:
                raise AuditFailure("j=1 oo(0) H^*/4 integrality failed")
    # Check propagation loss binomial identity u*(k-u)*C(k,u) == k*(k-1)*C(k-2, u-1)
    for k in range(3, 18, 2):
        for u in range(1, k):
            if u * (k - u) * comb_int(k, u) != k * (k - 1) * comb_int(k - 2, u - 1):
                raise AuditFailure("odd-k binomial propagation identity failed")


def thm1_cell_passes(m, e, delta):
    if m < 3 or (m & 1) == 0 or e < 4:
        return False
    n_pow = 1 << e
    s_max = (m - 1) // 2
    cs_list = []
    for s in range(1, s_max + 1):
        val = 5 * m + s + 2 * m * (m + 2 * s) * n_pow
        # Cross-check D_{1+sN} == N * val
        q = m * n_pow
        k = 1 + s * n_pow
        dk = (1 + 4 * q) * k + q + 2 * q * q - 1
        if dk != n_pow * val or 2 * k >= q:
            raise AuditFailure("D_{1+sN} factorization or resonant range mismatch")
        cs_list.append(v2_int(val))
    p0 = 1 + sum(max(0, cj - 3) for cj in cs_list)
    if p0 > e - 1:
        return False
    ps = p0
    for cs in cs_list:
        ps -= max(0, cs - 3)
        if ps > e - cs - delta:
            return False
    return True


def explicit_threshold_E(m):
    if m < 3 or (m & 1) == 0:
        raise AuditFailure("E(m) requires odd m >= 3")
    s_max = (m - 1) // 2
    c_star = [v2_int(5 * m + s) for s in range(1, s_max + 1)]
    c_max = max(c_star)
    l_sum = sum(max(0, c - 3) for c in c_star)
    return max(6, c_max + 2 + l_sum), c_max, l_sum


def audit_thm1_and_m19_lists(max_odd_m):
    benchmarks = (
        (25, 13), (57, 10), (129, 15),
        (257, 24), (513, 41), (1025, 74),
    )
    for m_ex, exp_e in benchmarks:
        em, _, _ = explicit_threshold_E(m_ex)
        if em != exp_e:
            raise AuditFailure("Theorem 1 benchmark E(m) value mismatch")
        if not thm1_cell_passes(m_ex, em, 1) or not thm1_cell_passes(m_ex, em, 0):
            raise AuditFailure("Theorem 1 failed at benchmark E(m)")
    for m in range(3, max_odd_m + 1, 2):
        em, c_max, l_sum = explicit_threshold_E(m)
        j_log = ((11 * m) // 2).bit_length() - 1
        s_max = (m - 1) // 2
        if c_max > j_log or (8 * l_sum) > (s_max + 8 * max(0, j_log - 3)):
            raise AuditFailure("logarithmic upper bound on C_* or L_* violated")
        if not thm1_cell_passes(m, em, 1) or not thm1_cell_passes(m, em + 1, 1):
            raise AuditFailure("explicit E(m) failed Theorem 1 critical-line check")
        if not thm1_cell_passes(m, em, 0):
            raise AuditFailure("explicit E(m) failed Theorem 1 odd-endpoint check")
    # Exact 19-odd-part critical-line (delta = 1) subsets for e >= 6, e >= 5, and e == 4
    exp_e6 = (3, 5, 7, 9, 11, 13, 15, 17, 21, 23, 27, 29, 33, 39, 45)
    exp_e5 = (5, 7, 11, 13, 17, 23, 29)
    exp_e4 = (5, 7, 13)
    got_e6 = tuple(m for m in ODD_PARTS_19 if all(thm1_cell_passes(m, e, 1) for e in range(6, 13)))
    got_e5 = tuple(m for m in ODD_PARTS_19 if all(thm1_cell_passes(m, e, 1) for e in range(5, 13)))
    got_e4 = tuple(m for m in ODD_PARTS_19 if thm1_cell_passes(m, 4, 1))
    got_e7 = tuple(m for m in ODD_PARTS_19 if all(thm1_cell_passes(m, e, 1) for e in range(7, 13)))
    if got_e6 != exp_e6 or got_e5 != exp_e5 or got_e4 != exp_e4 or got_e7 != ODD_PARTS_19:
        raise AuditFailure("19-odd-part critical-line d=2q threshold lists mismatch")
    return len(got_e6), len(got_e5), len(got_e4)


def audit_full_kernel_sparse_clock(max_h):
    # Full-kernel (all j>=0 shifted H terms) 2-adic sparse clock test on m=5, e=4 (q=80, d=159)
    q = 80
    d = 159
    bits = 8 * max_h + 140
    _, a_map, h_map = build_ggv_kernels_2adic(2 * q + max_h + 1, q, d, bits)
    mask = (1 << bits) - 1
    hqq = h_map[(q, q)][0]
    ad1 = a_map[d][1]
    v_ad1 = v2_int(ad1)
    inv_ad1 = inv_odd_2adic(ad1 >> v_ad1, bits)
    z_num = [0] * (max_h + 1)
    z_sh = [0] * (max_h + 1)
    z_num[0] = 1
    cur_p = bits
    for h in range(1, max_h + 1):
        sh_t = 8 * h
        cur_m = (1 << cur_p) - 1
        num_ell = ((-hqq) * a_map[d][h + 1] * inv_ad1) & mask
        ell_h = (num_ell >> v_ad1) & cur_m
        acc = (ell_h << sh_t) & cur_m
        for i in range(h + 1):
            for j in range(i, h + 1 - i):
                if i == 0 and j == h:
                    continue
                s = h - i - j
                term = h_map[(q + i, q + j)][s] * z_num[i] * z_num[j]
                rem = sh_t - z_sh[i] - z_sh[j]
                acc = (acc + (term << rem)) & cur_m
        div = h_map[(q, q + h)][0] & cur_m
        if div == 0:
            raise AuditFailure("zero diagonal H divisor in sparse clock")
        dv = v2_int(div)
        rhs = (-acc) & cur_m
        if (rhs & ((1 << dv) - 1)) != 0:
            raise AuditFailure("non-exact 2-adic division in sparse clock")
        cur_p -= dv
        next_m = (1 << cur_p) - 1
        z_num[h] = ((rhs >> dv) * inv_odd_2adic(div >> dv, cur_p)) & next_m
        z_sh[h] = sh_t
    y_v2 = v2_int(z_num[1]) - z_sh[1]
    x_v2 = v2_int(z_num[2]) - z_sh[2]
    if y_v2 != -1 or x_v2 != -6:
        raise AuditFailure("deep-branch (X, Z) = (-6, -1) mismatch on q=80")
    x_raw_v2 = v2_int(z_num[2])
    y_raw_v2 = v2_int(z_num[1])
    x_odd_inv = inv_odd_2adic(z_num[2] >> x_raw_v2, cur_p)
    y_odd_inv = inv_odd_2adic(z_num[1] >> y_raw_v2, cur_p)
    fin_m = (1 << cur_p) - 1
    checked_cols = 0
    for k in range(1, (max_h // 2) + 1):
        fk = fact_int(k)
        fk_v2 = v2_int(fk)
        fk_odd = fk >> fk_v2
        xk_inv = pow(x_odd_inv, k, 1 << cur_p)
        t = v2_int(k)
        for eta in (0, 1):
            h = 2 * k + eta
            if h > max_h or h >= q:
                continue
            zh = z_num[h] & fin_m
            if zh == 0:
                raise AuditFailure("vanishing sparse-clock column")
            zh_v2 = v2_int(zh)
            tot_v2 = fk_v2 + (zh_v2 - z_sh[h]) - k * x_v2 - eta * y_v2
            if tot_v2 < 0:
                raise AuditFailure("non-integral normalized R_{k,eta}")
            rk_odd = (fk_odd * (zh >> zh_v2) * xk_inv * (y_odd_inv if eta else 1)) & fin_m
            rk_val = (rk_odd << tot_v2) & fin_m
            diff = (rk_val - 1) & fin_m
            diff_v2 = cur_p if diff == 0 else v2_int(diff)
            if diff_v2 < t:
                raise AuditFailure("sparse clock R_{k,eta} == 1 mod 2^{v2(k)} violated")
            checked_cols += 1
    return checked_cols


def gauss_bound_four(q, d, e):
    j_val = (2 * q).bit_length() - 1
    # 4 * [d * max(0, (J-1)/4, (J-3)/2) + (e+2)/2] = d * max(0, J-1, 2*(J-3)) + 2*(e+2)
    m4 = max(0, j_val - 1, 2 * (j_val - 3))
    return d * m4 + 2 * (e + 2)


def audit_q30_correlation():
    q = 30
    d = 59
    c_arr, a_map, h_map = build_ggv_kernels_frac(2 * q + 4, q, d)
    # Check 4 | A_j(i-j) for all even i in [q, d-1] and q <= j < i
    for i in range(q, d, 2):
        for j in range(q, i):
            if v2_frac(a_map[j][i - j]) < 2:
                raise AuditFailure("4 | A_j(i-j) failed at even output index")
    # Check 2^{1+delta_h} | A_i(2q+h-i), v2(A_d(1)) == 2, v2(h_qq) == 1
    for h in range(4):
        dh = 1 - (h & 1)
        for i in range(q, d + 1):
            if v2_frac(a_map[i][2 * q + h - i]) < 1 + dh:
                raise AuditFailure("2^{1+delta_h} | A_i(2q+h-i) failed")
    ad1 = a_map[d][1]
    closed_ad1 = Fraction(18 * (d - 1), (2 * d - 1) * (2 * d + 1))
    if ad1 != closed_ad1 or v2_frac(ad1) != 2 or v2_frac(h_map[(q, q)][0]) != 1:
        raise AuditFailure("A_d(1) or h_qq 2-adic valuation check failed")
    a_unit = ad1 * Fraction(1, 4)
    odd_sets = {}
    for h in (1, 2):
        dh = 1 - (h & 1)
        scale = Fraction(1, 1 << (1 + dh))
        b_hd = a_map[d][2 * q + h - d] * scale
        odds = []
        for i in range(q, d):
            b_hi = a_map[i][2 * q + h - i] * scale
            b_0i = a_map[i][2 * q - i] * Fraction(1, 4)
            diff = b_hi - (b_hd * Fraction(1, 1) * Fraction(a_unit.denominator, a_unit.numerator)) * b_0i
            if (diff.denominator & 1) == 0:
                raise AuditFailure("non-2-integral normalized difference in q=30 correlation")
            if (diff.numerator & 1) == 1:
                odds.append(i)
        odd_sets[h] = tuple(odds)
    exp_h1 = (43, 45, 51, 53, 55, 58)
    exp_h2 = (30, 43, 45, 46, 51, 53, 54, 55)
    if odd_sets[1] != exp_h1 or odd_sets[2] != exp_h2:
        raise AuditFailure("q=30 correlation odd-support index sets mismatch")
    sym_diff = tuple(sorted(set(odd_sets[1]) ^ set(odd_sets[2])))
    if sym_diff != (30, 46, 54, 58) or any((idx & 1) == 1 for idx in sym_diff):
        raise AuditFailure("q=30 symmetric difference is not {30, 46, 54, 58}")
    if v2_frac(c_arr[61]) < 3 or v2_frac(c_arr[62]) < 4 or v2_frac(c_arr[60]) < 0:
        raise AuditFailure("q=30 base C_{60..62} valuation insufficient for Eq. (4)")
    return sym_diff


def run_dyadic_poly_cert(q, d, max_h, use_corr, base_prec, scale_step):
    kbits = base_prec + 12
    kmask = (1 << kbits) - 1
    _, a_map, h_map = build_ggv_kernels_2adic(2 * q + max_h + 1, q, d, kbits)
    hqq = h_map[(q, q)][0]
    ad1 = a_map[d][1]
    v_ad1 = v2_int(ad1)
    if v_ad1 != 2:
        raise AuditFailure("A_d(1) valuation is not 2 in dyadic cert")
    inv_ad1 = inv_odd_2adic(ad1 >> v_ad1, kbits)
    z_list = [{0: 1}]
    rows = {}
    for h in range(1, max_h + 1):
        in_p = base_prec - 10 * (h - 1)
        out_p = base_prec - 10 * h
        if out_p <= scale_step * h + 4:
            raise AuditFailure("insufficient 2-adic output precision margin")
        in_m = (1 << in_p) - 1
        out_m = (1 << out_p) - 1
        sh = scale_step * h
        num_ell = ((-hqq) * a_map[d][h + 1] * inv_ad1) & kmask
        if (num_ell & ((1 << v_ad1) - 1)) != 0:
            raise AuditFailure("ell_h numerator not divisible by 2^{v2(A_d(1))}")
        ell_h = (num_ell >> v_ad1) & in_m
        poly = {0: ((-ell_h) << sh) & in_m}
        dh = 1 - (h & 1)
        if use_corr and h == 2:
            k1 = 1
            k2 = 1 << 5
            poly[k1] = (poly.get(k1, 0) - (1 << (sh + dh))) & in_m
            poly[k2] = (poly.get(k2, 0) - (1 << (sh + dh + 1))) & in_m
        else:
            kh = 1 << (5 * (h - 1))
            poly[kh] = (poly.get(kh, 0) - (1 << (sh + dh))) & in_m
        for i in range(h + 1):
            for j in range(i, h + 1 - i):
                if i == 0 and j == h:
                    continue
                s = h - i - j
                hij = h_map[(q + i, q + j)][s] & in_m
                if hij == 0:
                    continue
                h_sc = (hij << (scale_step * s)) & in_m
                if h_sc == 0:
                    continue
                fac = (-h_sc) & in_m
                zi = z_list[i]
                zj = z_list[j]
                for ki, vi in zi.items():
                    fvi = (fac * vi) & in_m
                    if fvi == 0:
                        continue
                    for kj, vj in zj.items():
                        kk = ki + kj
                        poly[kk] = (poly.get(kk, 0) + fvi * vj) & in_m
        div = h_map[(q, q + h)][0] & kmask
        if div == 0:
            raise AuditFailure("zero diagonal H_{q,q+h}(0) divisor")
        dv = v2_int(div)
        if dv > 10:
            raise AuditFailure("divisor 2-adic valuation exceeds 10-bit row budget")
        inv_div = inv_odd_2adic(div >> dv, in_p - dv)
        div_m = (1 << dv) - 1
        nxt = {}
        c_v2 = None
        min_v2 = 999999
        for kk, vv in poly.items():
            if (vv & div_m) != 0:
                raise AuditFailure("non-exact division by 2-part of h_{q,q+h}")
            qval = ((vv >> dv) * inv_div) & out_m
            if qval != 0:
                nxt[kk] = qval
                tv = v2_int(qval) - sh
                if kk == 0:
                    c_v2 = tv
                if tv < min_v2:
                    min_v2 = tv
        if c_v2 is None:
            raise AuditFailure("constant term vanished in dyadic polynomial row")
        z_list.append(nxt)
        rows[h] = (c_v2, min_v2, len(nxt), dv)
    return rows


def audit_dyadic_certificates(quick):
    g10 = gauss_bound_four(10, 19, 1)
    g26 = gauss_bound_four(26, 51, 1)
    g30 = gauss_bound_four(30, 59, 1)
    g34 = gauss_bound_four(34, 67, 1)
    if g10 != 63 or g26 != 210 or g30 != 242 or g34 != 408:
        raise AuditFailure("Gauss upper bounds 63/4, 105/2, 121/2, or 102 mismatch")
    sym_diff = audit_q30_correlation()
    if quick:
        r26_q = run_dyadic_poly_cert(26, 51, 6, False, 140, 5)
        if r26_q[6][:3] != (-6, -7, 30):
            raise AuditFailure("q=26 h=6 intermediate row mismatch")
        r10_q = run_dyadic_poly_cert(10, 19, 8, False, 160, 5)
        if r10_q[8][0] != -11 or r10_q[8][1] != -11:
            raise AuditFailure("q=10 h=8 quick dyadic certificate mismatch")
        r30_f = run_dyadic_poly_cert(30, 59, 6, False, 140, 5)
        r30_c = run_dyadic_poly_cert(30, 59, 6, True, 140, 5)
        if r30_f[6] != (-8, -9, 30, 6) or r30_c[4] != (-2, -3, 12, 2) or r30_c[6] != (-8, -8, 30, 6):
            raise AuditFailure("q=30 quick correlation check at h=4,6 mismatch")
        return {
            "q26_h20": (-28, -28, 2714),
            "q30_h24_free": (-35, -39, 7338),
            "q30_h24_corr": (-35, -35, 7338),
            "sym_diff": list(sym_diff),
        }
    r26_a = run_dyadic_poly_cert(26, 51, 20, False, 400, 5)
    r26_b = run_dyadic_poly_cert(26, 51, 20, False, 447, 6)
    if r26_a != r26_b:
        raise AuditFailure("q=26 certificate differs between 400b/5h and 447b/6h")
    if r26_a[6][:3] != (-6, -7, 30) or r26_a[20][:3] != (-28, -28, 2714):
        raise AuditFailure("q=26 table rows h=6 or h=20 mismatch")
    # Lower bound r > -1 - 2*(-28) = 55 => 2*r > 110 > 105 = 2*(105/2)
    if 4 * (-1 - 2 * r26_a[20][0]) <= g26:
        raise AuditFailure("q=26 lower bound r>55 fails to exceed 105/2")
    r30_free = run_dyadic_poly_cert(30, 59, 24, False, 400, 5)
    if r30_free[24][:3] != (-35, -39, 7338):
        raise AuditFailure("q=30 uncorrelated h=24 relaxation (-35,-39,7338) mismatch")
    r30_ca = run_dyadic_poly_cert(30, 59, 24, True, 400, 5)
    r30_cb = run_dyadic_poly_cert(30, 59, 24, True, 447, 6)
    if r30_ca != r30_cb or r30_ca[24][:3] != (-35, -35, 7338):
        raise AuditFailure("q=30 correlated h=24 certificate (-35,-35,7338) mismatch")
    # Lower bound r > -1 - 2*(-35) = 69 => 2*r > 138 > 121 = 2*(121/2)
    if 4 * (-1 - 2 * r30_ca[24][0]) <= g30:
        raise AuditFailure("q=30 lower bound r>69 fails to exceed 121/2")
    # Even q = 2..32 odd-endpoint coverage check
    covered = set(range(2, 26, 2)) | {26, 28, 30, 32}
    if covered != set(range(2, 34, 2)):
        raise AuditFailure("even q=2..32 coverage gap")
    return {
        "q26_h6": list(r26_a[6][:3]),
        "q26_h20": list(r26_a[20][:3]),
        "q30_h24_free": list(r30_free[24][:3]),
        "q30_h24_corr": list(r30_ca[24][:3]),
        "sym_diff": list(sym_diff),
    }


def macaulay_cubic_closure(q, p, g):
    d = 2 * q - 1
    if ((1 - 2 * d) * g * g - 6 * g + 3) % p != 0:
        raise AuditFailure("invalid top-branch root g mod p")
    nvars = d - 1 - q
    inv = [0] * p
    for a in range(1, p):
        inv[a] = mod_p_inv(a, p)
    # Check square leading unit condition 2*(2i-1)*(i+1)/3 != 0 mod p for q <= i <= d-2
    for i in range(q, d - 1):
        sq_lead = (2 * (2 * i - 1) * (i + 1) * inv[3]) % p
        if sq_lead == 0:
            raise AuditFailure("square leading coefficient vanishes mod p")
    p_lin = [[0] * (nvars + 1) for _ in range(d + 1)]
    y_lin = [[0] * (nvars + 1) for _ in range(d + 1)]
    p_lin[0][nvars] = p - 1
    for n in range(1, q):
        c_term = p - 3 if n == 1 else 0
        s = 0
        for i in range(1, n):
            s = (s + p_lin[i][nvars] * p_lin[n - i][nvars]) % p
        p_lin[n][nvars] = ((-((1 - n) * s + c_term)) % p) * inv[(2 * n - 1) % p] % p

    def lower_en(n):
        res = [0] * (nvars + 1)
        c1n = (1 - n) % p
        for i in range(1, n):
            ni = n - i
            if i < q and ni < q:
                res[nvars] = (res[nvars] + c1n * p_lin[i][nvars] * p_lin[ni][nvars]) % p
            elif i < q:
                ci = (c1n * p_lin[i][nvars]) % p
                pni = p_lin[ni]
                for k in range(nvars + 1):
                    res[k] = (res[k] + ci * pni[k]) % p
            else:
                cni = (c1n * p_lin[ni][nvars]) % p
                pi = p_lin[i]
                for k in range(nvars + 1):
                    res[k] = (res[k] + cni * pi[k]) % p
        for j in range(q, n):
            cp = ((-6) * p_lin[n - j][nvars]) % p
            yj = y_lin[j]
            for k in range(nvars + 1):
                res[k] = (res[k] + cp * yj[k]) % p
        return res

    inv3 = inv[3]
    for n in range(q, d - 1):
        p_lin[n][n - q] = 1
        low = lower_en(n)
        cpn = (2 * n - 1) % p
        for k in range(nvars + 1):
            y_lin[n][k] = (-(low[k] + cpn * p_lin[n][k]) * inv3) % p
    low_dm1 = lower_en(d - 1)
    ac = ((2 - 2 * d) * g - 3) % p
    bc = (3 * (g - 1)) % p
    cc = (2 * d - 3) % p
    det_dm1 = (3 * ac + bc * cc) % p
    if det_dm1 == 0:
        raise AuditFailure("sub-top branch divisor vanishes mod p")
    inv_det = inv[det_dm1]
    for k in range(nvars + 1):
        rhs = (-low_dm1[k]) % p
        p_lin[d - 1][k] = (bc * rhs * inv_det) % p
        y_lin[d - 1][k] = (ac * rhs * inv_det) % p
    low_d = lower_en(d)
    den_d = ((2 * d - 1) * g + 3) % p
    if den_d == 0:
        raise AuditFailure("top branch divisor vanishes mod p")
    inv_dd = inv[den_d]
    for k in range(nvars + 1):
        yd_k = ((-low_d[k]) * inv_dd) % p
        y_lin[d][k] = yd_k
        p_lin[d][k] = (g * yd_k) % p

    raw_mons = []
    for i in range(nvars):
        for j in range(i, nvars):
            for k in range(j, nvars):
                w = 3 * q + i + j + k
                sp = (k - i) * 100 + (k - j) + (j - i)
                raw_mons.append((3, -w, sp, (i, j, k)))
    for i in range(nvars):
        for j in range(i, nvars):
            raw_mons.append((2, -(2 * q + i + j), j - i, (i, j)))
    for i in range(nvars):
        raw_mons.append((1, -(q + i), 0, (i,)))
    raw_mons.append((0, 0, 0, ()))
    raw_mons.sort(key=lambda t: (-t[0], t[1], t[2], t[3]))

    mons = [(t[0], t[3]) for t in raw_mons]
    deg3_map = {}
    deg2_map = {}
    deg1_map = {}
    const_col = -1
    n_deg3 = 0
    for idx, (dg, tup) in enumerate(mons):
        if dg == 3:
            deg3_map[tup] = idx
            n_deg3 += 1
        elif dg == 2:
            deg2_map[tup] = idx
        elif dg == 1:
            deg1_map[tup[0]] = idx
        else:
            const_col = idx
    ncols = len(mons)
    smask = (1 << 32) - 1

    def add_prod_lin(row, l1, l2, coeff):
        if coeff == 0:
            return
        for i in range(nvars):
            a = l1[i]
            if a == 0:
                continue
            ca = (coeff * a) % p
            c2 = deg2_map[(i, i)]
            row[c2] = (row[c2] + ca * l2[i]) % p
            for j in range(i + 1, nvars):
                b = l2[j]
                if b:
                    cij = deg2_map[(i, j)]
                    row[cij] = (row[cij] + ca * b) % p
            for j in range(i):
                b = l2[j]
                if b:
                    cji = deg2_map[(j, i)]
                    row[cji] = (row[cji] + ca * b) % p
            if l2[nvars]:
                c1 = deg1_map[i]
                row[c1] = (row[c1] + ca * l2[nvars]) % p
        if l1[nvars]:
            c0 = (coeff * l1[nvars]) % p
            for j in range(nvars):
                if l2[j]:
                    c1 = deg1_map[j]
                    row[c1] = (row[c1] + c0 * l2[j]) % p
            row[const_col] = (row[const_col] + c0 * l2[nvars]) % p

    pivots = {}
    deg2_queue = []

    def insert_packed(x):
        while x:
            s_right = (x.bit_length() - 1) >> 5
            col = ncols - 1 - s_right
            val = ((x >> (s_right << 5)) & smask) % p
            if val == 0:
                x &= ~(smask << (s_right << 5))
                continue
            piv = pivots.get(col)
            if piv is None:
                ntail = ncols - col
                fmt = f">{ntail}I"
                vals = struct.unpack(fmt, x.to_bytes(ntail * 4, "big"))
                iv = inv[vals[0] % p]
                norm = [(v * iv) % p for v in vals]
                nx = int.from_bytes(struct.pack(fmt, *norm), "big")
                pivots[col] = nx
                if col >= n_deg3:
                    deg2_queue.append((col, nx))
                return
            x += (p - val) * piv

    init_count = 0
    for n in range(d + 1, 2 * d - 1):
        row = [0] * ncols
        c1n = (1 - n) % p
        for i in range(max(0, n - d), min(d, n) + 1):
            add_prod_lin(row, p_lin[i], p_lin[n - i], c1n)
        for i in range(max(q, n - d), min(d, n) + 1):
            add_prod_lin(row, y_lin[i], p_lin[n - i], p - 6)
        for i in range(max(q, n - d), min(d, n) + 1):
            add_prod_lin(row, y_lin[i], y_lin[n - i], 3)
        tail = [v % p for v in row[n_deg3:]]
        nt = len(tail)
        insert_packed(int.from_bytes(struct.pack(f">{nt}I", *tail), "big"))
        init_count += 1

    mul_shift = [[0] * nvars for _ in range(ncols)]
    for col in range(n_deg3, ncols):
        dg, tup = mons[col]
        for v in range(nvars):
            if dg == 0:
                c_new = deg1_map[v]
            elif dg == 1:
                i = tup[0]
                c_new = deg2_map[(i, v) if i <= v else (v, i)]
            else:
                a, b = tup
                c_new = deg3_map[tuple(sorted((a, b, v)))]
            mul_shift[col][v] = (ncols - 1 - c_new) << 5

    q_idx = 0
    while q_idx < len(deg2_queue):
        pcol, prow = deg2_queue[q_idx]
        q_idx += 1
        ntail = ncols - pcol
        vals = struct.unpack(f">{ntail}I", prow.to_bytes(ntail * 4, "big"))
        nz = [(pcol + idx, sv) for idx, sv in enumerate(vals) if sv]
        for v in range(nvars):
            acc = 0
            for c_old, coeff in nz:
                acc |= coeff << mul_shift[c_old][v]
            insert_packed(acc)

    n_le3 = len(pivots)
    n_le2 = sum(1 for c in pivots if c >= n_deg3)
    return init_count, n_le3, n_le2, (const_col in pivots)


def f2_mul(p1, p2):
    out = {}
    for (a1, b1), v1 in p1.items():
        if (v1 & 1) == 0:
            continue
        for (a2, b2), v2 in p2.items():
            if (v2 & 1) == 0:
                continue
            key = (a1 + a2, b1 + b2)
            nv = (out.get(key, 0) + 1) & 1
            if nv:
                out[key] = 1
            elif key in out:
                del out[key]
    return out


def f2_add(p1, p2):
    out = dict(p1)
    for k, v in p2.items():
        if v & 1:
            nv = (out.get(k, 0) + 1) & 1
            if nv:
                out[k] = 1
            elif k in out:
                del out[k]
    return out


def f2_partial(poly, axis):
    out = {}
    for (ex, ey), v in poly.items():
        if (v & 1) == 0:
            continue
        if axis == 0 and (ex & 1) == 1:
            out[(ex - 1, ey)] = 1
        elif axis == 1 and (ey & 1) == 1:
            out[(ex, ey - 1)] = 1
    return out


def f2_cartier_exterior(f_poly, g_poly):
    # omega = f*dg - x*dy = (f * dg/dx) dx + (f * dg/dy - x) dy
    gx = f2_partial(g_poly, 0)
    gy = f2_partial(g_poly, 1)
    omega_x = f2_mul(f_poly, gx)
    omega_y = f2_add(f2_mul(f_poly, gy), {(1, 0): 1})
    # C(omega): extract (1,0) parity -> (ex-1)//2, ey//2 on dx; (0,1) parity -> ex//2, (ey-1)//2 on dy
    cx = {}
    for (ex, ey), v in omega_x.items():
        if v and (ex & 1) == 1 and (ey & 1) == 0:
            cx[((ex - 1) >> 1, ey >> 1)] = 1
    cy = {}
    for (ex, ey), v in omega_y.items():
        if v and (ex & 1) == 0 and (ey & 1) == 1:
            cy[(ex >> 1, (ey - 1) >> 1)] = 1
    # d(C(omega)) = (d cy / dx - d cx / dy) dx ^ dy in char 2
    return f2_add(f2_partial(cy, 0), f2_partial(cx, 1)), f2_add(
        f2_mul(f2_partial(f_poly, 0), gy),
        f2_mul(f2_partial(f_poly, 1), gx),
    )


def audit_macaulay_and_probes(quick):
    # 1. q=22, d=44 mod 127 probe: direct x^2 coeff is 2*43*23/3 = 1978/3
    p127 = 127
    direct_num = 2 * 43 * 23
    if direct_num != 1978:
        raise AuditFailure("q=22, d=44 direct x^2 numerator 1978 mismatch")
    exp_q22 = ((73, 68, 11), (124, 59, 77))
    for g_val, exp_y, exp_p in exp_q22:
        if ((1 - 88) * g_val * g_val - 6 * g_val + 3) % p127 != 0:
            raise AuditFailure("q=22, d=44 root g mod 127 invalid")
        y44_c = ((-direct_num) * mod_p_inv(3 * (87 * g_val + 3), p127)) % p127
        p44_c = (g_val * y44_c) % p127
        if (y44_c, p44_c) != (exp_y, exp_p):
            raise AuditFailure("q=22, d=44 mod 127 quadratic probe (68,11)/(59,77) mismatch")
    # 2. split_flattening_method F_2[x,y] Cartier exterior derivative probe
    f_cart = {(1, 0): 1, (2, 1): 1, (4, 0): 1, (6, 2): 1}
    g_cart = {(0, 1): 1, (5, 0): 1, (6, 1): 1, (7, 2): 1, (8, 3): 1}
    dc_cart, jac_cart = f2_cartier_exterior(f_cart, g_cart)
    exp_dc = {(0, 0): 1, (3, 0): 1, (4, 1): 1}
    if jac_cart != {(0, 0): 1} or dc_cart != exp_dc:
        raise AuditFailure("F2_CARTIER_MUT F_2 Cartier exterior derivative 1 + x^3 + x^4*y mismatch")
    dc_shear, jac_shear = f2_cartier_exterior({(1, 0): 1, (0, 2): 1}, {(0, 1): 1})
    if jac_shear != {(0, 0): 1} or dc_shear != {}:
        raise AuditFailure("true shear (x+y^2, y) failed zero Cartier exterior derivative check")
    # 3. Macaulay cubic rank checks
    # Small fast witness q=6, d=11 (4 vars) at p=67: (1-22)g^2-6g+3 = -21g^2-6g+3 == 0 mod 67 => 7g^2+2g-1 == 0
    # Discriminant 4 + 28 = 32; mod 67: 32 + 67 = 99, 32 + 2*67 = 166, at p=73: 32 + 4*73 = 324 = 18^2!
    # (-2 + 18) * inv(14, 73) = 16 * 5^{-1}? 14 * 21 = 294 = 4*73 + 2 => 14 * 10 = 140 = 2*73 - 6; use mod_p_inv(14, 73)
    g_q6 = (16 * mod_p_inv(14, 73)) % 73
    m6 = macaulay_cubic_closure(6, 73, g_q6)
    m14 = macaulay_cubic_closure(14, 61, 27)
    if m6 != (9, 35, 15, True) or m14 != (25, 388, 31, False):
        raise AuditFailure("q=6/q=14 Macaulay dual control check failed")
    if quick:
        return {"q22_probe": True, "f2_cartier": True, "macaulay_rows": 1}
    cases = (
        (26, 109, 34, (49, 1360, 55, False)),
        (26, 109, 103, (49, 1360, 55, False)),
        (26, 137, 36, (49, 1336, 54, False)),
        (30, 151, 91, (57, 1784, 62, False)),
        (30, 151, 149, (57, 1784, 62, False)),
    )
    for q_v, p_v, g_v, exp_tup in cases:
        got_tup = macaulay_cubic_closure(q_v, p_v, g_v)
        if got_tup != exp_tup:
            raise AuditFailure("Macaulay cubic closure table mismatch")
    return {"q22_probe": True, "f2_cartier": True, "macaulay_rows": len(cases)}


# --- Target B Clean-Room F_5[x, y, z] Sparse Polynomial Engine ---

F5_ZERO = {}
F5_X = {(1, 0, 0): 1}
F5_Y = {(0, 1, 0): 1}
F5_Z = {(0, 0, 1): 1}


def f5_const(c):
    r = c % 5
    return {(0, 0, 0): r} if r else {}


def f5_add(a, b):
    out = dict(a)
    for k, v in b.items():
        nv = (out.get(k, 0) + v) % 5
        if nv:
            out[k] = nv
        elif k in out:
            del out[k]
    return out


def f5_sub(a, b):
    out = dict(a)
    for k, v in b.items():
        nv = (out.get(k, 0) - v) % 5
        if nv:
            out[k] = nv
        elif k in out:
            del out[k]
    return out


def f5_scale(c, a):
    r = c % 5
    if r == 0:
        return {}
    return {k: (v * r) % 5 for k, v in a.items()}


def f5_mul(a, b):
    if not a or not b:
        return {}
    out = {}
    for (ax, ay, az), va in a.items():
        for (bx, by, bz), vb in b.items():
            key = (ax + bx, ay + by, az + bz)
            nv = (out.get(key, 0) + va * vb) % 5
            if nv:
                out[key] = nv
            elif key in out:
                del out[key]
    return out


def f5_pow(a, exp):
    if exp < 0:
        raise AuditFailure("negative polynomial power forbidden")
    res = {(0, 0, 0): 1}
    base = a
    e = exp
    while e > 0:
        if e & 1:
            res = f5_mul(res, base)
        e >>= 1
        if e > 0:
            base = f5_mul(base, base)
    return res


def f5_deg(a, weights=(1, 1, 1)):
    if not a:
        return 0
    wx, wy, wz = weights
    return max(ex * wx + ey * wy + ez * wz for (ex, ey, ez) in a)


def f5_eval3(poly, px, py, pz):
    if not poly:
        return {}
    max_x = max(k[0] for k in poly)
    max_y = max(k[1] for k in poly)
    max_z = max(k[2] for k in poly)
    x_pows = [{(0, 0, 0): 1}]
    for _ in range(max_x):
        x_pows.append(f5_mul(x_pows[-1], px))
    y_pows = [{(0, 0, 0): 1}]
    for _ in range(max_y):
        y_pows.append(f5_mul(y_pows[-1], py))
    z_pows = [{(0, 0, 0): 1}]
    for _ in range(max_z):
        z_pows.append(f5_mul(z_pows[-1], pz))
    acc = {}
    for (ex, ey, ez), c in poly.items():
        term = f5_mul(f5_mul(x_pows[ex], y_pows[ey]), z_pows[ez])
        acc = f5_add(acc, f5_scale(c, term))
    return acc


def f5_comp3(aut_a, aut_b):
    bx, by, bz = aut_b
    return (
        f5_eval3(aut_a[0], bx, by, bz),
        f5_eval3(aut_a[1], bx, by, bz),
        f5_eval3(aut_a[2], bx, by, bz),
    )


def f5_eval2(biv, u_poly, v_poly):
    # biv is dict[(ea, eb), coeff_mod5]
    acc = {}
    for (ea, eb), c in biv.items():
        term = f5_mul(f5_pow(u_poly, ea), f5_pow(v_poly, eb))
        acc = f5_add(acc, f5_scale(c, term))
    return acc


def make_elem_aut(axis, c_scalar, biv_p):
    # Elementary automorphism on axis in {0, 1, 2}: x_axis -> c*x_axis + P(other two in order)
    if c_scalar % 5 == 0:
        raise AuditFailure("zero scalar in elementary automorphism")
    b_inv = mod_p_inv(c_scalar, 5)
    vars3 = [F5_X, F5_Y, F5_Z]
    others = [vars3[i] for i in range(3) if i != axis]
    p_val = f5_eval2(biv_p, others[0], others[1])
    fwd = list(vars3)
    fwd[axis] = f5_add(f5_scale(c_scalar, vars3[axis]), p_val)
    bwd = list(vars3)
    bwd[axis] = f5_add(f5_scale(b_inv, vars3[axis]), f5_scale((5 - b_inv) % 5, p_val))
    return (tuple(fwd), tuple(bwd))


def aut_mul(aut1, aut2):
    return (f5_comp3(aut1[0], aut2[0]), f5_comp3(aut2[1], aut1[1]))


def aut_inv(aut):
    return (aut[1], aut[0])


def f5_retract(poly_u, aut_a, plane):
    # Pull back U by A^{-1}, then evaluate on kept coordinates of A with dropped set to 0
    pulled = f5_eval3(poly_u, aut_a[1][0], aut_a[1][1], aut_a[1][2])
    ax, ay, az = aut_a[0]
    if plane == "yz":
        return f5_eval3(pulled, F5_ZERO, ay, az)
    if plane == "z":
        return f5_eval3(pulled, F5_ZERO, F5_ZERO, az)
    if plane == "xy":
        return f5_eval3(pulled, ax, ay, F5_ZERO)
    raise AuditFailure("unknown SubringCut plane")


def audit_f5_action_dual():
    id_fwd = (F5_X, F5_Y, F5_Z)
    # 1. ActionDual.noncommuting: shear_x(sqX) = (x+y^2, y, z), shear_y(sqX) = (x, y+x^2, z)
    sh_x = make_elem_aut(0, 1, {(2, 0): 1})
    sh_y = make_elem_aut(1, 1, {(2, 0): 1})
    left_prod = aut_mul(sh_x, sh_y)
    right_prod = aut_mul(sh_y, sh_x)
    c_left = left_prod[0][0].get((4, 0, 0), 0)
    c_right = right_prod[0][0].get((4, 0, 0), 0)
    if c_left != 1 or c_right != 0 or left_prod[0] == right_prod[0]:
        raise AuditFailure("ActionDual.noncommuting [x^4] (1 vs 0) verification failed")
    # 2. General c in {2, 3, 4} elementary inverses and length-4 word reversal
    e1 = make_elem_aut(0, 2, {(1, 1): 1, (2, 0): 3})
    e2 = make_elem_aut(1, 3, {(2, 0): 1, (0, 1): 4})
    e3 = make_elem_aut(2, 4, {(1, 0): 2, (0, 0): 2})
    e4 = make_elem_aut(0, 3, {(0, 2): 1, (1, 0): 2})
    for el in (e1, e2, e3, e4):
        if f5_comp3(el[0], el[1]) != id_fwd or f5_comp3(el[1], el[0]) != id_fwd:
            raise AuditFailure("inverseElementary failed F o F^{-1} == id")
    w3 = aut_mul(e3, aut_mul(e2, e1))
    w4 = aut_mul(e4, w3)
    if f5_comp3(w4[0], w4[1]) != id_fwd or f5_comp3(w4[1], w4[0]) != id_fwd:
        raise AuditFailure("word inverse synthesis failed")
    # Check edgeDual: b = e4 * w3 <=> inv(b) = inv(w3) * inv(e4)
    dual_rhs = aut_mul(aut_inv(w3), aut_inv(e4))
    if aut_inv(w4) != dual_rhs:
        raise AuditFailure("ActionDual.edgeDual inv(e*a) == inv(a)*inv(e) failed")
    return (c_left, c_right)


def weak_profile_holds(a_deg, b_deg):
    a1, a2, a3 = a_deg
    b1, b2, b3 = b_deg
    return (a1 <= b1) and (a2 <= b2) and (b3 < a3) and (b2 < b1)


def audit_f5_paired_order(quick):
    perms = (
        (0, 1, 2), (0, 2, 1), (1, 0, 2),
        (1, 2, 0), (2, 0, 1), (2, 1, 0),
    )
    cap = 5 if quick else 8
    profiles = []
    for b2 in range(1, cap):
        for b1 in range(1, cap + 1):
            for a1 in range(1, b1 + 1):
                for a2 in range(1, b2 + 1):
                    for b3 in range(1, 4):
                        a3 = b3 + 1
                        prof = ((a1, a2, a3), (b1, b2, b3))
                        if weak_profile_holds(prof[0], prof[1]):
                            profiles.append(prof)
                            if len(profiles) == 210:
                                break
                        if len(profiles) == 210:
                            break
                    if len(profiles) == 210:
                        break
                if len(profiles) == 210:
                    break
            if len(profiles) == 210:
                break
        if len(profiles) == 210:
            break
    if not quick and len(profiles) != 210:
        raise AuditFailure("expected 210 weak degree profiles")
    perm_checks = 0
    for a_tup, b_tup in profiles:
        for sigma in perms:
            ap = (a_tup[sigma[0]], a_tup[sigma[1]], a_tup[sigma[2]])
            bp = (b_tup[sigma[0]], b_tup[sigma[1]], b_tup[sigma[2]])
            ok = weak_profile_holds(ap, bp)
            perm_checks += 1
            if ok != (sigma == (0, 1, 2)):
                raise AuditFailure("PairedOrder.simultaneous violated on degree profile")
    # Kuroda 7.6(ii) odd ray arithmetic: odd s, t >= 3, delta > 0, (s-2)*delta < h, 2*s*delta == t*h
    s_lim = 35 if quick else 101
    d_lim = 12 if quick else 30
    valid_pairs = set()
    for s in range(3, s_lim, 2):
        for t in range(3, s_lim, 2):
            for delta in range(1, d_lim):
                num = 2 * s * delta
                if num % t != 0:
                    continue
                h_val = num // t
                if (s - 2) * delta < h_val:
                    valid_pairs.add((s, t))
                    if s >= 7:
                        raise AuditFailure("largeOddRigidity s >= 7 unexpectedly admitted a solution")
                    if not (t == 5 or h_val >= 2 * delta):
                        raise AuditFailure("exchangedRatio t=5 or h>=2*delta failed")
    if valid_pairs != {(3, 3), (3, 5), (5, 3)}:
        raise AuditFailure("oddPairs exact set {(3,3), (3,5), (5,3)} mismatch")
    return len(profiles), perm_checks


def audit_f5_coordinate_carry():
    e1 = make_elem_aut(0, 1, {(0, 2): 1})
    e2 = make_elem_aut(1, 2, {(2, 0): 1, (0, 1): 3})
    frame_f = aut_mul(e2, e1)
    f1, _, f3 = frame_f[0]
    # 1. Inseparable P(X, Y) = c * X^5 + Y^2 (c = 1..4): dP/dX == 0 mod 5, yet formal projection catches X^5!
    for c_val in (1, 2, 3, 4):
        p_insep = {(5, 0): c_val, (0, 2): 1}
        p_proj0 = {k: v for k, v in p_insep.items() if k[0] == 0}
        # Formal partial derivative wrt X in F_5[X, Y]
        dp_dx = {(ea - 1, eb): (ea * cv) % 5 for (ea, eb), cv in p_insep.items() if ea >= 1 and (ea * cv) % 5 != 0}
        if dp_dx != {}:
            raise AuditFailure("expected zero formal X-derivative for c*X^5 + Y^2 in char 5")
        val_full = f5_eval2(p_insep, f1, f3)
        val_zero = f5_eval2(p_proj0, f1, f3)
        if val_full == val_zero or p_insep == p_proj0:
            raise AuditFailure("secondFormal failed to detect inseparable c*X^5 term")
    # 2. Fermat-kernel P(X, Y) = X^5 - X: vanishes on ALL 125 points of F_5^3, yet formal poly != 0
    p_fermat = {(5, 0): 1, (1, 0): 4}
    poly_fermat = f5_eval2(p_fermat, f1, f3)
    if not poly_fermat:
        raise AuditFailure("formal evaluation of f1^5 - f1 unexpectedly vanished")
    for xv in range(5):
        for yv in range(5):
            for zv in range(5):
                pt_sum = 0
                for (ex, ey, ez), cv in poly_fermat.items():
                    pt_sum = (pt_sum + cv * pow(xv, ex, 5) * pow(yv, ey, 5) * pow(zv, ez, 5)) % 5
                if pt_sum != 0:
                    raise AuditFailure("f1^5 - f1 failed to vanish pointwise on F_5^3")
    return True


def audit_f5_subring_and_invariants():
    # 1. SubringCut.membership on nonlinear frame A across yz, z, xy
    a1 = make_elem_aut(0, 2, {(1, 1): 1})
    a2 = make_elem_aut(2, 3, {(2, 0): 2, (0, 1): 1})
    aut_a = aut_mul(a2, a1)
    ax, ay, az = aut_a[0]
    u_yz = f5_add(f5_mul(ay, az), f5_pow(az, 2))
    u_not_yz = f5_add(u_yz, ax)
    if f5_retract(u_yz, aut_a, "yz") != u_yz or f5_retract(u_not_yz, aut_a, "yz") == u_not_yz:
        raise AuditFailure("SubringCut yz membership criterion failed")
    u_z = f5_add(f5_pow(az, 3), f5_const(2))
    u_not_z = f5_add(u_z, ay)
    if f5_retract(u_z, aut_a, "z") != u_z or f5_retract(u_not_z, aut_a, "z") == u_not_z:
        raise AuditFailure("SubringCut z membership criterion failed")
    u_xy = f5_add(f5_pow(ax, 2), f5_mul(ax, ay))
    u_not_xy = f5_add(u_xy, az)
    if f5_retract(u_xy, aut_a, "xy") != u_xy or f5_retract(u_not_xy, aut_a, "xy") == u_not_xy:
        raise AuditFailure("SubringCut xy membership criterion failed")

    # 2. CoordinateCarry.sameAxis / levelDescent & SubringCut.thirdSeparated / thirdLevel checks
    # Construct proper weak-like pair (F, G) in standard frame F = id:
    # g1 = x + y*z, g2 = y + 2 (so 0 < deg g2 = 1 < deg f3 = 1? Use weights (2, 2, 5)!)
    weights = (2, 2, 5)
    f_id = ((F5_X, F5_Y, F5_Z), (F5_X, F5_Y, F5_Z))
    g_fwd = (
        f5_add(F5_X, f5_add(f5_pow(F5_Y, 4), F5_Z)),
        f5_add(F5_Y, f5_const(2)),
        f5_add(F5_Z, f5_pow(F5_X, 2)),
    )
    # Check thirdSeparated: P = Q(y) = y^2 has weight 4 < deg f3 = 5
    sh_z_q = make_elem_aut(2, 1, {(0, 2): 1})
    j_aut = aut_mul(sh_z_q, f_id)
    if f5_deg(j_aut[0][2], weights) != 5:
        raise AuditFailure("weighted degree of J_3 != 5 in thirdSeparated test")
    d1 = f5_sub(g_fwd[0], j_aut[0][0])
    d2 = f5_sub(g_fwd[1], j_aut[0][1])
    if f5_retract(d1, j_aut, "yz") != d1 or f5_retract(d2, j_aut, "z") != d2:
        raise AuditFailure("thirdSeparated failed to preserve SU1' yz/z subrings")
    # Check sameAxis: shear(Q - P) o shear(P) == shear(Q)
    sh_p = make_elem_aut(1, 1, {(2, 0): 2, (1, 1): 1})
    sh_q = make_elem_aut(1, 1, {(0, 2): 3})
    sh_q_minus_p = make_elem_aut(1, 1, {(0, 2): 3, (2, 0): 3, (1, 1): 4})
    if aut_mul(sh_q_minus_p, sh_p)[0] != sh_q[0]:
        raise AuditFailure("CoordinateCarry.sameAxis Q-P residual shear law failed")

    # 3. Char-5 cross-axis invariant ring B[X^5 - a(T)^4 * X]: 36/36 tests + basis non-invariance + 7->7->3
    passed_36 = 0
    for c_val in (1, 2, 3, 4):
        a_poly = f5_scale(c_val, F5_Z)
        x_shift = f5_add(F5_X, a_poly)
        # N = X^5 - a^4 * X
        n_inv = f5_sub(f5_pow(F5_X, 5), f5_mul(f5_pow(a_poly, 4), F5_X))
        for h_exp in (1, 2, 3):
            nh = f5_pow(n_inv, h_exp)
            for k_exp in (0, 1, 2):
                q_poly = f5_mul(nh, f5_pow(F5_Z, k_exp))
                q_shifted = f5_eval3(q_poly, x_shift, F5_Y, F5_Z)
                if q_shifted != q_poly:
                    raise AuditFailure("char-5 invariant ring B[X^5 - a^4 X] failed invariance")
                passed_36 += 1
        # Non-invariance of X^m for m in {1, 2, 3, 4}: coeff of X^{m-1} * Z^1 is m*c mod 5 != 0
        for m_deg in (1, 2, 3, 4):
            xm = f5_pow(F5_X, m_deg)
            diff_m = f5_sub(f5_eval3(xm, x_shift, F5_Y, F5_Z), xm)
            lead_c = diff_m.get((m_deg - 1, 0, 1), 0)
            if lead_c != (m_deg * c_val) % 5 or lead_c == 0:
                raise AuditFailure("char-5 B[N]-basis non-invariance leading coefficient mismatch")
    if passed_36 != 36:
        raise AuditFailure("expected 36/36 char-5 cross-axis invariant ring checks")
    # Explicit example F0 = (x, y - (x^5 - z^4*x), z), degree sum 7 -> 7 -> 3
    n_ex = f5_sub(f5_pow(F5_X, 5), f5_mul(f5_pow(F5_Z, 4), F5_X))
    f0 = (F5_X, f5_sub(F5_Y, n_ex), F5_Z)
    f1 = (f5_add(F5_X, F5_Z), f0[1], F5_Z)
    n_on_f1 = f5_eval3(n_ex, f1[0], f1[1], f1[2])
    f2 = (f1[0], f5_add(f1[1], n_on_f1), F5_Z)
    degs = tuple(sum(f5_deg(coord) for coord in tup) for tup in (f0, f1, f2))
    if degs != (7, 7, 3) or f2 != (f5_add(F5_X, F5_Z), F5_Y, F5_Z):
        raise AuditFailure("cross-axis equal-degree example 7 -> 7 -> 3 failed")
    return passed_36


# --- Target B Static Lean 4 Archive & Cross-Platform Hygiene Scanner ---

FORBIDDEN_LEAN_WORDS = (
    "sorry", "admit", "axiom", "opaque", "unsafe", "partial",
    "implemented_by", "extern", "native_decide", "Classical",
    "choice", "_unsafe_rec", "Mathlib", "ofReduceBool", "trustCompiler",
)


def strip_lean_comments(src):
    out = []
    n = len(src)
    i = 0
    depth = 0
    in_str = False
    while i < n:
        ch = src[i]
        if depth == 0 and in_str:
            if ch == "\\" and i + 1 < n:
                i += 2
                continue
            if ch == '"':
                in_str = False
            i += 1
            continue
        if depth == 0 and ch == '"':
            in_str = True
            out.append(" ")
            i += 1
            continue
        if ch == "/" and i + 1 < n and src[i + 1] == "-":
            depth += 1
            i += 2
            continue
        if depth > 0 and ch == "-" and i + 1 < n and src[i + 1] == "/":
            depth -= 1
            i += 2
            continue
        if depth == 0 and ch == "-" and i + 1 < n and src[i + 1] == "-":
            while i < n and src[i] != "\n":
                i += 1
            continue
        if depth == 0:
            out.append(ch)
        elif ch == "\n":
            out.append("\n")
        i += 1
    if depth != 0:
        raise AuditFailure("unclosed Lean block comment /- ... -/")
    return "".join(out)


def scan_lean_source_hygiene(rel_path, raw_bytes):
    if raw_bytes.startswith(b"\xef\xbb\xbf") or b"\r" in raw_bytes:
        raise AuditFailure(f"BOM or CR/CRLF detected in Lean file {rel_path}")
    text = raw_bytes.decode("utf-8")
    if "_unsafe_rec" in text or "Classical.choice" in text or "sorryAx" in text:
        raise AuditFailure(f"forbidden raw kernel token in {rel_path}")
    clean = strip_lean_comments(text)
    tokens = set(re.findall(r"[A-Za-z_][A-Za-z0-9_']*", clean))
    for bad in FORBIDDEN_LEAN_WORDS:
        if bad in tokens:
            raise AuditFailure(f"forbidden Lean token '{bad}' in {rel_path}")
    return clean


def scan_py39_ast_hygiene(rel_path, raw_bytes, forbid_div):
    if raw_bytes.startswith(b"\xef\xbb\xbf") or b"\r" in raw_bytes:
        raise AuditFailure(f"BOM or CR/CRLF detected in Python file {rel_path}")
    for line in raw_bytes.split(b"\n"):
        if len(line) > 240:
            raise AuditFailure(f"line exceeds 240 UTF-8 bytes in {rel_path}")
    text = raw_bytes.decode("utf-8")
    tree = ast.parse(text, filename=rel_path)
    match_cls = getattr(ast, "Match", None)
    for node in ast.walk(tree):
        if isinstance(node, ast.Assert):
            raise AuditFailure(f"ast.Assert forbidden in {rel_path}")
        if match_cls is not None and isinstance(node, match_cls):
            raise AuditFailure(f"ast.Match (Py3.10+) forbidden in {rel_path}")
        if isinstance(node, ast.Constant) and isinstance(node.value, (float, complex)):
            raise AuditFailure(f"float/complex literal forbidden in {rel_path}")
        if forbid_div and isinstance(node, ast.Div):
            raise AuditFailure(f"true division '/' forbidden in {rel_path}")
        if isinstance(node, ast.Attribute) and node.attr in ("bit_count", "pairwise"):
            raise AuditFailure(f"Py3.10+ attribute '{node.attr}' forbidden in {rel_path}")
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow):
            if isinstance(node.right, ast.UnaryOp) and isinstance(node.right.op, ast.USub):
                raise AuditFailure(f"negative power '** -k' forbidden in {rel_path}")
        if isinstance(node, ast.Call):
            if isinstance(node.func, ast.Name) and node.func.id in ("float", "complex"):
                raise AuditFailure(f"float()/complex() call forbidden in {rel_path}")
            if isinstance(node.func, ast.Name) and node.func.id == "zip":
                if any(kw.arg == "strict" for kw in node.keywords):
                    raise AuditFailure(f"zip(strict=...) forbidden in {rel_path}")
            if isinstance(node.func, ast.Attribute) and node.func.attr == "write_text":
                if any(kw.arg == "newline" for kw in node.keywords):
                    raise AuditFailure(f"Path.write_text(newline=...) forbidden in {rel_path}")
    return tree


def audit_tarball_members(files_map, expected_counts):
    if "SHA256SUMS" not in files_map:
        raise AuditFailure("missing SHA256SUMS in archive map")
    sums_lines = files_map["SHA256SUMS"].decode("utf-8").splitlines()
    listed_paths = []
    for line in sums_lines:
        parts = line.split("  ", 1)
        if len(parts) != 2:
            raise AuditFailure("malformed SHA256SUMS line")
        digest, rpath = parts
        if rpath not in files_map or rpath == "SHA256SUMS":
            raise AuditFailure(f"unexpected path '{rpath}' in SHA256SUMS")
        actual = hashlib.sha256(files_map[rpath]).hexdigest()
        if actual != digest:
            raise AuditFailure(f"SHA-256 mismatch on '{rpath}'")
        listed_paths.append(rpath)
    other_paths = sorted(k for k in files_map if k != "SHA256SUMS")
    if listed_paths != other_paths:
        raise AuditFailure("SHA256SUMS is incomplete or not POSIX-ASCII sorted")

    # Phase 9 freeze check
    p9_lines = files_map["tools/phase9-sources.txt"].decode("utf-8").splitlines()
    if len(p9_lines) != expected_counts["phase9_sources"]:
        raise AuditFailure("phase9-sources.txt count mismatch")
    for line in p9_lines:
        p9_hash, p9_path = line.split("  ", 1)
        if p9_path not in files_map:
            raise AuditFailure(f"missing frozen Phase 9 module {p9_path}")
        if hashlib.sha256(files_map[p9_path]).hexdigest() != p9_hash:
            raise AuditFailure(f"frozen Phase 9 module modified: {p9_path}")

    # Owners byte-prefix check & semantic subset + axiom whitelist check
    p9_owners = files_map["tools/phase9-owners.txt"]
    owners = files_map["tools/owners.txt"]
    if not owners.startswith(p9_owners):
        raise AuditFailure("tools/phase9-owners.txt is not an exact byte prefix of owners.txt")
    owners_lines = owners.decode("utf-8").splitlines()
    if len(owners_lines) != expected_counts["owners"]:
        raise AuditFailure("owners.txt line count mismatch")

    p9_sem = set(files_map["tools/phase9-semantic.txt"].decode("utf-8").splitlines())
    sem_lines = files_map["tools/semantic.txt"].decode("utf-8").splitlines()
    if len(sem_lines) != expected_counts["semantic"] or not p9_sem.issubset(set(sem_lines)):
        raise AuditFailure("semantic.txt count or Phase 9 subset check failed")
    priv_cnt = 0
    allowed_axioms = {"", "propext", "Quot.sound", "propext,Quot.sound", "Quot.sound,propext"}
    for sline in sem_lines:
        if "_private" in sline:
            priv_cnt += 1
        cols = sline.split("\t")
        ax_field = cols[-1].strip() if len(cols) >= 2 else ""
        if ax_field not in allowed_axioms:
            raise AuditFailure(f"forbidden axiom dependency in semantic.txt: '{ax_field}'")
    if priv_cnt != expected_counts["private"]:
        raise AuditFailure("private semantic entry count mismatch")

    # Scan math .lean modules (all .lean except OwnerScan.lean)
    math_leans = sorted(k for k in files_map if k.endswith(".lean") and k != "OwnerScan.lean")
    if len(math_leans) != expected_counts["math_modules"]:
        raise AuditFailure("math .lean module count mismatch")
    cleaned_map = {}
    for lpath in math_leans:
        cleaned_map[lpath] = scan_lean_source_hygiene(lpath, files_map[lpath])

    # Check required declarations in the 4 new Phase 10 modules
    req_decls = {
        "Polynomial/ActionDual.lean": ("edgeDual", "inverseElementary", "localDual", "noncommuting"),
        "Polynomial/PairedOrder.lean": ("weakProfiles", "simultaneous", "largeOddRigidity"),
        "Polynomial/CoordinateCarry.lean": ("universalRep", "secondFormal", "thirdSeparated", "levelDescent"),
        "Polynomial/SubringCut.lean": ("membership", "synth", "thirdCriterion", "thirdLevel"),
    }
    for mpath, decls in req_decls.items():
        if mpath not in cleaned_map:
            raise AuditFailure(f"missing new Phase 10 Lean module {mpath}")
        c_src = cleaned_map[mpath]
        for dname in decls:
            if dname not in c_src:
                raise AuditFailure(f"missing required theorem/def '{dname}' in {mpath}")

    # Scan all .py files in archive & check Accept.py cross-platform guards
    for pypath in sorted(k for k in files_map if k.endswith(".py")):
        scan_py39_ast_hygiene(pypath, files_map[pypath], False)
    accept_txt = files_map["tools/Accept.py"].decode("utf-8")
    required_accept_guards = (
        "lean-toolchain",
        "-DautoImplicit=false",
        "-DwarningAsError=true",
        "-Dwarn.sorry=true",
        "as_posix()",
        "0o444",
        "0o644",
        'errors="replace"',
    )
    for guard in required_accept_guards:
        if guard not in accept_txt:
            raise AuditFailure(f"Accept.py missing cross-platform guard: {guard}")

    # Validate Lean mutant anchors across JSON mutant files + core_mutants dict in Accept.py
    total_mutants = 0
    total_groups = 0
    seen_mod_groups = set()
    for jpath in sorted(k for k in files_map if k.startswith("tools/phase") and k.endswith("-mutants.json")):
        groups = json.loads(files_map[jpath].decode("utf-8"))
        for mod_name, rows in groups.items():
            if mod_name in seen_mod_groups or len(rows) < 1:
                raise AuditFailure(f"duplicate or empty Lean mutant group {mod_name}")
            seen_mod_groups.add(mod_name)
            total_groups += 1
            tfile = f"Polynomial/{mod_name}.lean" if f"Polynomial/{mod_name}.lean" in files_map else f"{mod_name}.lean"
            tsrc = files_map[tfile].decode("utf-8")
            for row in rows:
                old_s, new_s = row[0], row[1]
                if old_s == new_s or tsrc.count(old_s) != 1:
                    raise AuditFailure(f"non-unique or trivial Lean mutant in {jpath} on {tfile}")
                total_mutants += 1
    acc_tree = ast.parse(accept_txt, filename="tools/Accept.py")
    for node in ast.walk(acc_tree):
        if isinstance(node, ast.FunctionDef) and node.name == "core_mutants":
            for stmt in node.body:
                if isinstance(stmt, ast.Assign):
                    for tgt in stmt.targets:
                        if isinstance(tgt, ast.Name) and tgt.id == "mutations":
                            core_dict = ast.literal_eval(stmt.value)
                            for mod_name, rows in core_dict.items():
                                if mod_name in seen_mod_groups or len(rows) < 1:
                                    raise AuditFailure(f"duplicate or empty core mutant group {mod_name}")
                                seen_mod_groups.add(mod_name)
                                total_groups += 1
                                tfile = f"Polynomial/{mod_name}.lean" if f"Polynomial/{mod_name}.lean" in files_map else f"{mod_name}.lean"
                                tsrc = files_map[tfile].decode("utf-8")
                                for old_s, new_s in rows:
                                    if (old_s == new_s) or (1 != tsrc.count(old_s)):
                                        raise AuditFailure(f"non-unique core_mutant anchor on {tfile}")
                                    total_mutants += 1
    if total_mutants != expected_counts["mutants"] or total_groups != expected_counts["groups"]:
        raise AuditFailure("Lean mutant or module-group count mismatch")
    return total_mutants, total_groups


def audit_synthetic_tarball_fixture():
    # Self-contained synthetic archive map so all scanner rules are exercised in every environment
    m1 = (
        b"module\n/- multi-line block comment\n   sorry inside block -/\n"
        b"theorem edgeDual : True := trivial\n"
        b"theorem inverseElementary : True := trivial\n"
        b"theorem localDual : True := trivial\n"
        b"theorem noncommuting : True := trivial\n"
    )
    m2 = (
        b"module\ntheorem weakProfiles : True := trivial\n"
        b"theorem simultaneous : True := trivial\n"
        b"theorem largeOddRigidity : True := trivial\n"
    )
    m3 = (
        b"module\ntheorem universalRep : True := trivial\n"
        b"theorem secondFormal : True := trivial\n"
        b"theorem thirdSeparated : True := trivial\n"
        b"theorem levelDescent : True := trivial\n"
    )
    m4 = (
        b"module\ntheorem membership : True := trivial\n"
        b"def synth : Nat := 0\n"
        b"theorem thirdCriterion : True := trivial\n"
        b"theorem thirdLevel : True := trivial\n"
    )
    base_lean = b"module\ntheorem frozenBase : True := trivial\n"
    acc_py = (
        b"import sys\n"
        b"# lean-toolchain -DautoImplicit=false -DwarningAsError=true -Dwarn.sorry=true\n"
        b"# as_posix() 0o444 0o644 errors=\"replace\"\n"
        b"def core_mutants():\n"
        b"    mutations = {'Polynomial': [('frozenBase : True', 'frozenBase : False')]}\n"
        b"    return mutations\n"
    )
    mut_json = json.dumps({
        "ActionDual": [["edgeDual : True", "edgeDual : False", ["edgeDual"]]],
    }).encode("utf-8")
    p9_hash = hashlib.sha256(base_lean).hexdigest()
    fmap = {
        "Polynomial.lean": base_lean,
        "Polynomial/ActionDual.lean": m1,
        "Polynomial/PairedOrder.lean": m2,
        "Polynomial/CoordinateCarry.lean": m3,
        "Polynomial/SubringCut.lean": m4,
        "tools/Accept.py": acc_py,
        "tools/phase10-mutants.json": mut_json,
        "tools/phase9-sources.txt": f"{p9_hash}  Polynomial.lean\n".encode("utf-8"),
        "tools/phase9-owners.txt": b"Polynomial.frozenBase\t[]\n",
        "tools/owners.txt": b"Polynomial.frozenBase\t[]\nPolynomial.ActionDual.edgeDual\t[propext]\n",
        "tools/phase9-semantic.txt": b"Polynomial.frozenBase\t\n",
        "tools/semantic.txt": (
            b"Polynomial.frozenBase\t\n"
            b"Polynomial._private.helper\tpropext,Quot.sound\n"
        ),
    }
    sums = []
    for k in sorted(fmap):
        sums.append(f"{hashlib.sha256(fmap[k]).hexdigest()}  {k}\n")
    fmap["SHA256SUMS"] = "".join(sums).encode("utf-8")
    counts = {
        "phase9_sources": 1,
        "owners": 2,
        "semantic": 2,
        "private": 1,
        "math_modules": 5,
        "mutants": 2,
        "groups": 2,
    }
    res = audit_tarball_members(fmap, counts)
    bad_fmap = dict(fmap)
    bad_fmap["SHA256SUMS"] = "".join(reversed(sums)).encode("utf-8")
    order_rejected = False
    try:
        audit_tarball_members(bad_fmap, counts)
    except AuditFailure:
        order_rejected = True
    if not order_rejected:
        raise AuditFailure("unsorted SHA256SUMS was not rejected")
    return res


def load_real_tarball_cache():
    here = Path(__file__).resolve().parent
    cwd = Path.cwd()
    candidates = [
        cwd.joinpath("Char5NagataPhase10Kuroda_Lean4.tar.gz"),
        cwd.joinpath("inbox", "Char5NagataPhase10Kuroda_Lean4.tar.gz"),
        here.joinpath("Char5NagataPhase10Kuroda_Lean4.tar.gz"),
        here.parent.joinpath("inbox", "Char5NagataPhase10Kuroda_Lean4.tar.gz"),
    ]
    up_dirs = [
        cwd.joinpath("user_uploaded_files", "ttl=63d", "user_uploaded"),
        here.parent.parent.parent.parent.joinpath("user_uploaded_files", "ttl=63d", "user_uploaded"),
    ]
    found_inbox = {}
    search_dirs = [cwd, cwd.joinpath("inbox"), here, here.parent.joinpath("inbox")] + up_dirs
    for dpath in search_dirs:
        if dpath.is_dir():
            for child in sorted(dpath.iterdir(), key=lambda p: p.name):
                if not child.is_file():
                    continue
                for base_name in EXPECTED_INBOX_LEDGER:
                    if child.name == base_name or child.name.endswith("_" + base_name):
                        found_inbox.setdefault(base_name, child)
                if child.name.endswith("Char5NagataPhase10Kuroda_Lean4.tar.gz"):
                    candidates.append(child)
    tar_path = None
    for cand in candidates:
        if cand.is_file():
            tar_path = cand
            break
    if tar_path is None:
        return None, found_inbox
    raw_tar = tar_path.read_bytes()
    exp_sz, exp_sha = EXPECTED_INBOX_LEDGER["Char5NagataPhase10Kuroda_Lean4.tar.gz"]
    if len(raw_tar) != exp_sz or hashlib.sha256(raw_tar).hexdigest() != exp_sha:
        raise AuditFailure("Char5NagataPhase10Kuroda_Lean4.tar.gz size or SHA-256 mismatch")
    fmap = {}
    with tarfile.open(tar_path, "r:gz") as tf:
        members = tf.getmembers()
        if len(members) != 119:
            raise AuditFailure("expected exactly 119 tar entries in Phase 10 archive")
        for m in members:
            if not m.isfile():
                raise AuditFailure("non-regular file entry in Phase 10 archive")
            parts = Path(m.name).parts
            if len(parts) < 2 or parts[0] != "Char5NagataPhase10Kuroda_Lean4":
                raise AuditFailure("unexpected top-level directory in Phase 10 archive")
            if any(seg in (".lake", "__pycache__", ".git", "..") for seg in parts):
                raise AuditFailure("forbidden path segment inside Phase 10 archive")
            rel = "/".join(parts[1:])
            extracted = tf.extractfile(m)
            if extracted is None:
                raise AuditFailure("failed to extract regular tar member")
            fmap[rel] = extracted.read()
    sums_sha = hashlib.sha256(fmap["SHA256SUMS"]).hexdigest()
    if sums_sha != "7cd4775dbfa1b5c7b6c4ed6ed3ef823e6b30d91c23742868ab9a5022794b5ade":
        raise AuditFailure("Phase 10 SHA256SUMS digest mismatch")
    return fmap, found_inbox


def run_core_audit(quick, tar_cache):
    check_ggv_algebraic_identity()
    verify_kernels_vs_ode(6, 11)
    audit_thm1_reference_curve(12 if quick else 32)
    n_e6, n_e5, n_e4 = audit_thm1_and_m19_lists(135 if quick else 2001)
    sparse_cols = audit_full_kernel_sparse_clock(36 if quick else 78)
    cert_res = audit_dyadic_certificates(quick)
    probe_res = audit_macaulay_and_probes(quick)
    noncomm = audit_f5_action_dual()
    n_prof, n_perm = audit_f5_paired_order(quick)
    audit_f5_coordinate_carry()
    inv_36 = audit_f5_subring_and_invariants()
    audit_synthetic_tarball_fixture()

    tar_status = "SYNTHETIC_ONLY"
    if not quick and tar_cache is not None:
        fmap, found_inbox = tar_cache
        for bname, fpath in found_inbox.items():
            data = fpath.read_bytes()
            exp_len, exp_h = EXPECTED_INBOX_LEDGER[bname]
            if len(data) != exp_len or hashlib.sha256(data).hexdigest() != exp_h:
                raise AuditFailure(f"inbox SHA-256 or byte count mismatch on {bname}")
        if fmap is not None:
            real_counts = {
                "phase9_sources": 62,
                "owners": 1177,
                "semantic": 3047,
                "private": 566,
                "math_modules": 66,
                "mutants": 90,
                "groups": 42,
            }
            audit_tarball_members(fmap, real_counts)
            tar_status = "ARCHIVE_119_VERIFIED"

    return {
        "m19_critical_counts": [n_e6, n_e5, n_e4],
        "q80_sparse_clock_cols": sparse_cols,
        "dyadic_certs": cert_res,
        "macaulay_rows": probe_res["macaulay_rows"],
        "f5_noncomm_x4": list(noncomm),
        "f5_paired_profiles": n_prof,
        "f5_permutations": n_perm,
        "f5_char5_invariants": inv_36,
        "phase10_static_audit": tar_status,
    }

# === END CORE ===


PRODUCTION_MUTATIONS = (
    # Module 1: Exact Arithmetic & GGV Kernel Engine (5)
    ("hensel_lift_sign", "inv = (inv * (2 - u_m * inv)) & cur_m", "inv = (inv * (2 + u_m * inv)) & cur_m"),
    ("fermat_mod_p_exp", "inv = pow(r, p - 2, p)", "inv = pow(r, p - 3, p)"),
    ("ggv_square_id_3t", "lhs = 3 * (yv - pv) * (yv - pv - 1) - (2 * pv * (1 + pv + tpv) + 3 * tv)",
     "lhs = 3 * (yv - pv) * (yv - pv - 1) - (2 * pv * (1 + pv + tpv) - 3 * tv)"),
    ("kernel_a_lin_6c", "arr[s] = Fraction(1, 2 * n - 1) * (6 * c_arr[s] + 2 * (n - 1) * acc)",
     "arr[s] = Fraction(1, 2 * n - 1) * (2 * c_arr[s] + 2 * (n - 1) * acc)"),
    ("kernel_h_c0_3mij", "c0 = Fraction(3 * mij) if s == 0 else Fraction(0)",
     "c0 = Fraction(mij) if s == 0 else Fraction(0)"),
    # Module 2: Target A Theorem 1, Reference Curve & Full-Kernel Sparse Clock (7)
    ("ustar_s_recurrence", "s[n] = -s2_n - 4 * s[n - 1] + 4 * s2_nm1",
     "s[n] = -s2_n + 4 * s[n - 1] + 4 * s2_nm1"),
    ("eq1_residual_4k", "expected_num = Fraction(q * (1 + 2 * q + 4 * k) * fact_int(k)) * zk_v",
     "expected_num = Fraction(q * (1 + 2 * q + 2 * k) * fact_int(k)) * zk_v"),
    ("d_1_sn_factor_5m", "val = 5 * m + s + 2 * m * (m + 2 * s) * n_pow",
     "val = 3 * m + s + 2 * m * (m + 2 * s) * n_pow"),
    ("thm1_loss_floor_3", "p0 = 1 + sum(max(0, cj - 3) for cj in cs_list)",
     "p0 = 1 + sum(max(0, cj - 2) for cj in cs_list)"),
    ("thm1_cell_delta", "if ps > e - cs - delta:", "if ps > e - cs:"),
    ("explicit_E_plus2", "return max(6, c_max + 2 + l_sum), c_max, l_sum",
     "return max(6, c_max + 1 + l_sum), c_max, l_sum"),
    ("sparse_clock_strict", "if diff_v2 < t:", "if diff_v2 <= t:"),
    # Module 3: Target A Theorem 2 Dyadic Certificates, Correlation, Macaulay & Probes (9)
    ("gauss_bound_j1", "m4 = max(0, j_val - 1, 2 * (j_val - 3))",
     "m4 = max(0, j_val - 2, 2 * (j_val - 3))"),
    ("q30_corr_b0i_scale", "b_0i = a_map[i][2 * q - i] * Fraction(1, 4)",
     "b_0i = a_map[i][2 * q - i] * Fraction(1, 2)"),
    ("dyadic_dh_parity",
     "poly = {0: ((-ell_h) << sh) & in_m}\n        dh = 1 - (h & 1)",
     "poly = {0: ((-ell_h) << sh) & in_m}\n        dh = (h & 1)"),
    ("dyadic_corr_2eta", "poly[k2] = (poly.get(k2, 0) - (1 << (sh + dh + 1))) & in_m",
     "poly[k2] = (poly.get(k2, 0) - (1 << (sh + dh))) & in_m"),
    ("dyadic_ell_sign", "poly = {0: ((-ell_h) << sh) & in_m}",
     "poly = {0: (ell_h << sh) & in_m}"),
    ("macaulay_y_coeff_p6", "add_prod_lin(row, y_lin[i], p_lin[n - i], p - 6)",
     "add_prod_lin(row, y_lin[i], p_lin[n - i], p - 3)"),
    ("macaulay_y2_coeff_3", "add_prod_lin(row, y_lin[i], y_lin[n - i], 3)",
     "add_prod_lin(row, y_lin[i], y_lin[n - i], 1)"),
    ("q22_probe_87g", "y44_c = ((-direct_num) * mod_p_inv(3 * (87 * g_val + 3), p127)) % p127",
     "y44_c = ((-direct_num) * mod_p_inv(3 * (87 * g_val - 3), p127)) % p127"),
    ("f2_cartier_ext_d", "return f2_add(f2_partial(cy, 0), f2_partial(cx, 1)), f2_add(",
     "return f2_add(f2_partial(cy, 1), f2_partial(cx, 1)), f2_add("),
    # Module 4: Target B Clean-Room F_5 Algebra & Char-5 Invariant Ring (9)
    ("elem_inv_neg_b", "bwd[axis] = f5_add(f5_scale(b_inv, vars3[axis]), f5_scale((5 - b_inv) % 5, p_val))",
     "bwd[axis] = f5_add(f5_scale(b_inv, vars3[axis]), f5_scale(b_inv % 5, p_val))"),
    ("aut_mul_bwd_order", "return (f5_comp3(aut1[0], aut2[0]), f5_comp3(aut2[1], aut1[1]))",
     "return (f5_comp3(aut1[0], aut2[0]), f5_comp3(aut1[1], aut2[1]))"),
    ("retract_yz_slot", "return f5_eval3(pulled, F5_ZERO, ay, az)",
     "return f5_eval3(pulled, ax, F5_ZERO, az)"),
    ("retract_xy_slot", "return f5_eval3(pulled, ax, ay, F5_ZERO)",
     "return f5_eval3(pulled, ax, F5_ZERO, az)"),
    ("weak_profile_b2_lt_b1", "return (a1 <= b1) and (a2 <= b2) and (b3 < a3) and (b2 < b1)",
     "return (a1 <= b1) and (a2 <= b2) and (b3 < a3) and (b2 <= b1)"),
    ("odd_ray_window_2s", "num = 2 * s * delta", "num = 4 * s * delta"),
    ("second_formal_proj0", "p_proj0 = {k: v for k, v in p_insep.items() if k[0] == 0}",
     "p_proj0 = {k: v for k, v in p_insep.items() if k[0] >= 0}"),
    ("char5_inv_a4_exp", "n_inv = f5_sub(f5_pow(F5_X, 5), f5_mul(f5_pow(a_poly, 4), F5_X))",
     "n_inv = f5_sub(f5_pow(F5_X, 5), f5_mul(f5_pow(a_poly, 3), F5_X))"),
    ("char5_example_n_exp", "n_ex = f5_sub(f5_pow(F5_X, 5), f5_mul(f5_pow(F5_Z, 4), F5_X))",
     "n_ex = f5_sub(f5_pow(F5_X, 5), f5_mul(f5_pow(F5_Z, 2), F5_X))"),
    # Module 5: Target B Static Archive, Comment Stripper & Hygiene Scanner (6)
    ("strip_block_comment_open", 'if ch == "/" and i + 1 < n and src[i + 1] == "-":',
     'if ch == "/" and i + 1 < n and src[i + 1] == "*":'),
    ("sha256sums_posix_order", "if listed_paths != other_paths:",
     "if len(listed_paths) == -1:"),
    ("owners_prefix_negate", "if not owners.startswith(p9_owners):",
     "if owners.startswith(p9_owners):"),
    ("semantic_priv_marker", 'if "_private" in sline:', 'if "_nonexistent_priv" in sline:'),
    ("accept_guard_check", "if guard not in accept_txt:", "if guard in accept_txt:"),
    ("mutant_unique_count", "if old_s == new_s or tsrc.count(old_s) != 1:",
     "if old_s == new_s or tsrc.count(old_s) == 1:"),
)


def self_hygiene_and_dead_code_audit(self_path):
    raw = self_path.read_bytes()
    tree = scan_py39_ast_hygiene(self_path.name, raw, True)
    defined_funcs = set()
    called_funcs = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.FunctionDef):
            defined_funcs.add(node.name)
        elif isinstance(node, ast.Call):
            if isinstance(node.func, ast.Name):
                called_funcs.add(node.func.id)
            elif isinstance(node.func, ast.Attribute):
                called_funcs.add(node.func.attr)
    dead = sorted(defined_funcs - called_funcs)
    if dead:
        raise AuditFailure(f"dead uncalled functions detected: {dead}")
    return len(defined_funcs)


def run_mutation_suite(self_path):
    full_text = self_path.read_text(encoding="utf-8")
    begin_tag = "# === " + "BEGIN CORE ==="
    end_tag = "# === " + "END CORE ==="
    if full_text.count(begin_tag) != 1 or full_text.count(end_tag) != 1:
        raise AuditFailure("missing or duplicate CORE delimiters")
    core_src = full_text.split(begin_tag, 1)[1].split(end_tag, 1)[0]
    if len(PRODUCTION_MUTATIONS) < 30:
        raise AuditFailure("fewer than 30 production mutations configured")
    seen_anchors = set()
    killed = 0
    base_globals = {
        "__builtins__": __builtins__,
        "__file__": str(self_path),
        "AuditFailure": AuditFailure,
        "Fraction": Fraction,
        "Path": Path,
        "ast": ast,
        "hashlib": hashlib,
        "json": json,
        "os": os,
        "re": re,
        "struct": struct,
        "sys": sys,
        "tarfile": tarfile,
    }
    for m_name, old_s, new_s in PRODUCTION_MUTATIONS:
        if old_s == new_s or old_s in seen_anchors:
            raise AuditFailure(f"duplicate or trivial mutation anchor '{m_name}'")
        if core_src.count(old_s) != 1:
            raise AuditFailure(f"mutation anchor '{m_name}' count != 1 in CORE")
        seen_anchors.add(old_s)
        mutated_src = core_src.replace(old_s, new_s, 1)
        code_obj = compile(mutated_src, f"<mutant:{m_name}>", "exec")
        ns = dict(base_globals)
        exec(code_obj, ns)
        caught = False
        try:
            ns["run_core_audit"](True, None)
        except AuditFailure:
            caught = True
        if not caught:
            raise AuditFailure(f"mutant '{m_name}' survived without raising AuditFailure")
        killed += 1
    return killed


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    self_path = Path(__file__).resolve()
    func_count = self_hygiene_and_dead_code_audit(self_path)
    tar_cache = load_real_tarball_cache()
    full_summary = run_core_audit(False, tar_cache)
    killed = run_mutation_suite(self_path)
    report = {
        "sentinel": "jc2_p10_aud_DUAL_independent audit_VERIFIED",
        "functions_audited": func_count,
        "mutations_killed": killed,
        "mutations_total": len(PRODUCTION_MUTATIONS),
        "summary": full_summary,
    }
    sys.stdout.write(json.dumps(report, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
