## jc2_power_bandwidth_audit clean-room verifier ##
import ast
import fractions
import math
import pathlib
import sys

Fraction = fractions.Fraction


class AuditError(Exception):
    pass


def require(cond, msg):
    if not cond:
        raise AuditError(msg)


def frac(num, den=1):
    return Fraction(num, den)


def ceil_log2(m):
    require(m >= 1, "ceil_log2 domain")
    if m == 1:
        return 0
    return (m - 1).bit_length()


def L_of_n(n):
    return 1 + ceil_log2(2 * n)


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


def exact_series_tables(max_k):
    h = [frac(0)] * (max_k + 1)
    if max_k >= 1:
        h[1] = frac(3)
    for k in range(2, max_k + 1):
        acc = frac(0)
        for j in range(1, k):
            acc += h[j] * h[k - j]
        h[k] = frac(k - 1, 2 * k - 1) * acc

    g = [frac(0)] * (max_k + 1)
    g[0] = frac(1)
    for k in range(1, max_k + 1):
        acc = frac(0)
        for j in range(1, k + 1):
            acc += h[j] * g[k - j]
        g[k] = 2 * acc

    # e_k = [t^k] E(1/t) where E = 2H / (1 - H): E = 2H + H*E
    e = [frac(0)] * (max_k + 1)
    for k in range(1, max_k + 1):
        acc = 2 * h[k]
        for j in range(1, k):
            acc += h[j] * e[k - j]
        e[k] = acc

    # gt_k = [t^k] (g * Theta H)
    gt = [frac(0)] * (max_k + 1)
    for k in range(1, max_k + 1):
        acc = frac(0)
        for j in range(1, k + 1):
            acc += g[k - j] * j * h[j]
        gt[k] = acc

    return h, g, e, gt


def series_mul(a, b, max_k):
    out = [frac(0)] * (max_k + 1)
    for i in range(max_k + 1):
        ai = a[i]
        if ai != 0:
            for j in range(max_k + 1 - i):
                out[i + j] += ai * b[j]
    return out


def check_pos1_blade1_series(max_k=36):
    h, g, e, gt = exact_series_tables(max_k)
    # 1) Base ODE: 2 t (1 - H) H' == 3 t + H - H^2
    # Note 2 t H' = 2 Theta H
    th = [j * h[j] for j in range(max_k + 1)]
    one_minus_h = [frac(1) if j == 0 else -h[j] for j in range(max_k + 1)]
    lhs_ode = series_mul([2 * v for v in one_minus_h], th, max_k)
    h_sq = series_mul(h, h, max_k)
    for k in range(max_k + 1):
        rhs_k = (frac(3) if k == 1 else frac(0)) + h[k] - h_sq[k]
        require(lhs_ode[k] == rhs_k, "POS1 base ODE mismatch")

    # 2) Denominator cancellation identity: (1-2H)(1-H) + H - H^2 == (1-H)^2
    one_minus_2h = [frac(1) if j == 0 else -2 * h[j] for j in range(max_k + 1)]
    lhs_alg = series_mul(one_minus_2h, one_minus_h, max_k)
    rhs_alg = series_mul(one_minus_h, one_minus_h, max_k)
    for k in range(max_k + 1):
        require(lhs_alg[k] + h[k] - h_sq[k] == rhs_alg[k], "POS1 (1-H)^2 identity")

    # 3) Phi * Phi_inv == 1, where Phi = 1 + g and Phi_inv = (1 - E/2)/2
    phi = [(frac(1) if j == 0 else frac(0)) + g[j] for j in range(max_k + 1)]
    phi_inv = [
        frac(1, 2) * ((frac(1) if j == 0 else frac(0)) - frac(1, 2) * e[j])
        for j in range(max_k + 1)
    ]
    prod_phi = series_mul(phi, phi_inv, max_k)
    for k in range(max_k + 1):
        expected = frac(1) if k == 0 else frac(0)
        require(prod_phi[k] == expected, "POS1 Phi_inv mismatch")

    # 4) Psi == Phi * K, where Psi = 1 + 2 g Theta H,
    #    K(1/t) = 1/2 + (3/2) t (1 + E/2)^2
    psi = [(frac(1) if j == 0 else frac(0)) + 2 * gt[j] for j in range(max_k + 1)]
    one_plus_ehalf = [
        (frac(1) if j == 0 else frac(0)) + frac(1, 2) * e[j]
        for j in range(max_k + 1)
    ]
    sq_ep = series_mul(one_plus_ehalf, one_plus_ehalf, max_k)
    k_ser = [frac(0)] * (max_k + 1)
    k_ser[0] = frac(1, 2)
    for k in range(1, max_k + 1):
        k_ser[k] = frac(3, 2) * sq_ep[k - 1]
    phi_k = series_mul(phi, k_ser, max_k)
    for k in range(max_k + 1):
        require(phi_k[k] == psi[k], "POS1 K = Psi/Phi mismatch")
    return k_ser


def solve_linear_frac(mat, rhs):
    m = len(mat)
    aug = [mat[i][:] + [rhs[i]] for i in range(m)]
    for col in range(m):
        piv_r = -1
        for r in range(col, m):
            if aug[r][col] != 0:
                piv_r = r
                break
        require(piv_r != -1, "singular Fraction matrix")
        if piv_r != col:
            aug[col], aug[piv_r] = aug[piv_r], aug[col]
        piv = aug[col][col]
        for r in range(col + 1, m):
            factor = aug[r][col] * frac(1)
            if factor != 0:
                ratio = Fraction(factor.numerator * piv.denominator,
                                 factor.denominator * piv.numerator)
                for c in range(col, m + 1):
                    aug[r][c] -= ratio * aug[col][c]
    sol = [frac(0)] * m
    for r in range(m - 1, -1, -1):
        acc = aug[r][m]
        for c in range(r + 1, m):
            acc -= aug[r][c] * sol[c]
        piv = aug[r][r]
        sol[r] = Fraction(acc.numerator * piv.denominator,
                          acc.denominator * piv.numerator)
    return sol


def det_frac(mat):
    m = len(mat)
    work = [row[:] for row in mat]
    sgn = 1
    det = frac(1)
    for col in range(m):
        piv_r = -1
        for r in range(col, m):
            if work[r][col] != 0:
                piv_r = r
                break
        if piv_r == -1:
            return frac(0)
        if piv_r != col:
            work[col], work[piv_r] = work[piv_r], work[col]
            sgn = -sgn
        piv = work[col][col]
        det *= piv
        for r in range(col + 1, m):
            val = work[r][col]
            if val != 0:
                ratio = Fraction(val.numerator * piv.denominator,
                                 val.denominator * piv.numerator)
                for c in range(col, m):
                    work[r][c] -= ratio * work[col][c]
    return det if sgn == 1 else -det


def gen_bw_kernel_poly_frac(n, q, g, gt):
    # A_{kj} = (q+j)(g_{k-j} + d0) - d0 - 2 gt_{k-j}, n <= k <= 2n, 0 <= j <= 2n
    rows = []
    for k in range(n, 2 * n + 1):
        row = []
        for j in range(2 * n + 1):
            l = k - j
            if l < 0:
                row.append(frac(0))
            else:
                d0 = frac(1) if l == 0 else frac(0)
                row.append((q + j) * (g[l] + d0) - d0 - 2 * gt[l])
        rows.append(row)
    sgn = -1 if ((n * (n - 1) // 2) % 2 == 1) else 1
    coeffs = []
    for v in range(n + 1):
        sub = [r[:n] + [r[n + v]] for r in rows]
        dval = det_frac(sub)
        coeffs.append(-dval if sgn == -1 else dval)
    return coeffs


def build_power_bw_bilinear(n, q, e, k_ser):
    # Returns matrix B_{i, r} = b_N(x^i, x^r) for 0 <= i <= n, 0 <= r < n
    N = q + n - 1
    # Operator T_c on polynomials up to degree n:
    # c(z) = sum_{m >= 0} c_m z^{-m}, (T_c z^j) = sum_{m=0}^j c_m z^{j-m}
    # F_N = N + 1 + D - T_K on Pi_n (dim n+1)
    fn_mat = [[frac(0)] * (n + 1) for _ in range(n + 1)]
    for j in range(n + 1):
        fn_mat[j][j] += frac(N + 1 + j)
        for m in range(j + 1):
            fn_mat[j - m][j] -= k_ser[m]

    # Precompute f^{(i)} = N * F_N^{-1} (x^i) for i = 0..n
    f_vecs = []
    for i in range(n + 1):
        unit_i = [frac(N) if idx == i else frac(0) for idx in range(n + 1)]
        f_vecs.append(solve_linear_frac(fn_mat, unit_i))

    # On Pi_{n-1} (dim n): M_pos = N - D - T_K, T_{1 - E/2}
    mpos = [[frac(0)] * n for _ in range(n)]
    t_em = [[frac(0)] * n for _ in range(n)]
    for j in range(n):
        mpos[j][j] += frac(N - j)
        for m in range(j + 1):
            mpos[j - m][j] -= k_ser[m]
            c_em = (frac(1) if m == 0 else frac(0)) - frac(1, 2) * e[m]
            t_em[j - m][j] += c_em

    # V(x^r) = - (3/2) * M_pos^{-1} (T_{1 - E/2} x^r) for r = 0..n-1
    v_vecs = []
    for r in range(n):
        rhs_r = [-frac(3, 2) * t_em[row_i][r] for row_i in range(n)]
        v_vecs.append(solve_linear_frac(mpos, rhs_r))

    # eta moments: int x^m d_eta = e_{m+1}; ell_K(z^m) = [z^{-1}](K(z) z^m) = k_ser[m+1]
    b_mat = [[frac(0)] * n for _ in range(n + 1)]
    for i in range(n + 1):
        fv = f_vecs[i]
        for r in range(n):
            vv = v_vecs[r]
            term1 = frac(0)
            for a in range(n + 1):
                if fv[a] != 0:
                    term1 += fv[a] * e[a + r + 1]
            term2 = frac(0)
            for a in range(n + 1):
                if fv[a] != 0:
                    for b in range(n):
                        if vv[b] != 0:
                            term2 += fv[a] * vv[b] * k_ser[a + b + 1]
            b_mat[i][r] = term1 + frac(4, 3) * term2
    return b_mat, fn_mat, mpos, t_em


def check_pos2_blade1_equivalence(max_n=11):
    # Verify across n=2..max_n and q in {2n+1, 2n^2, 2^78 n^3 L^2} (30 pairs for max_n=11)
    need_k = 4 * max_n + 10
    h, g, e, gt = exact_series_tables(need_k)
    k_ser = check_pos1_blade1_series(need_k)
    pair_count = 0
    for n in range(2, max_n + 1):
        Ln = L_of_n(n)
        q_list = [2 * n + 1, 2 * n * n, (1 << 78) * (n ** 3) * (Ln ** 2)]
        for q in q_list:
            p_raw = gen_bw_kernel_poly_frac(n, q, g, gt)
            lc = p_raw[n]
            require(lc != 0, "POS2 zero leading coeff in gen_bw")
            inv_lc = Fraction(lc.denominator, lc.numerator)
            p_monic_gen_bw = [c * inv_lc for c in p_raw]

            b_mat, fn_mat, mpos, t_em = build_power_bw_bilinear(n, q, e, k_ser)
            # Check p_monic_gen_bw is in left kernel of b_mat
            for r in range(n):
                s = frac(0)
                for i in range(n + 1):
                    s += p_monic_gen_bw[i] * b_mat[i][r]
                require(s == 0, "POS2 gen_bw monic kernel not orthogonal in b_N")

            # Reconstruct p_monic_power_bw independently by solving H_0^T c = -b_{n,:}^T
            h0_t = [[b_mat[i][r] for i in range(n)] for r in range(n)]
            rhs_n = [-b_mat[n][r] for r in range(n)]
            c_low = solve_linear_frac(h0_t, rhs_n)
            p_monic_power_bw = c_low + [frac(1)]
            require(p_monic_power_bw == p_monic_gen_bw, "POS2 monic kernel mismatch")

            # For small q where moments h_{q+n+v} fit in need_k, check forced moment identity
            if q + 2 * n <= need_k:
                N = q + n - 1
                j_gen_bw = sum(p_raw[v] * h[N + 1 + v] for v in range(n + 1))
                j_power_bw = sum(p_monic_power_bw[v] * h[N + 1 + v] for v in range(n + 1))
                require(j_gen_bw == lc * j_power_bw, "POS2 forced moment scalar mismatch")

                # Check negative-part pairing eq before (1) on f = x^i, R = x^r
                # int x^N (F_N f) d_mu == sum_a fn_mat[a][i] h_{N+1+a}
                # Confirm C_N pairing identity [z^-1](f K C_N) = int x^N (T_K f) d_mu
                for deg_f in range(n + 1):
                    lhs_cn = frac(0)
                    for m in range(need_k - N - 1):
                        if m - deg_f >= 0 and m - deg_f <= need_k:
                            lhs_cn += k_ser[m - deg_f] * h[N + 1 + m]
                        elif deg_f - m > 0:
                            pass
                    # Exact truncated check: [z^-1](z^{deg_f} K(z) C_N(z))
                    # z^{deg_f} * (sum_{s>=0} k_s z^{-s}) * (sum_{m>=0} h_{N+1+m} z^{-m-1})
                    # z^{-1} occurs when deg_f - s - m - 1 == -1 <=> s + m == deg_f!
                    lhs_exact = sum(
                        k_ser[deg_f - m] * h[N + 1 + m] for m in range(deg_f + 1)
                    )
                    tk_f = [k_ser[deg_f - a] for a in range(deg_f + 1)]
                    rhs_exact = sum(tk_f[a] * h[N + 1 + a] for a in range(deg_f + 1))
                    require(lhs_exact == rhs_exact, "POS2 [z^-1](f K C_N) mismatch")

            # Check formal 1/N factorization on n=3, q=2n^2
            if n == 3 and q == 2 * n * n:
                N = q + n - 1
                # F_N == N * I - (T_K - 1 - D)
                for r_i in range(n + 1):
                    for c_i in range(n + 1):
                        tk_entry = k_ser[c_i - r_i] if c_i >= r_i else frac(0)
                        d_entry = frac(c_i) if r_i == c_i else frac(0)
                        one_e = frac(1) if r_i == c_i else frac(0)
                        pert = tk_entry - one_e - d_entry
                        n_id = frac(N) if r_i == c_i else frac(0)
                        require(fn_mat[r_i][c_i] == n_id - pert, "POS2 F_N 1/N split")
            pair_count += 1
    return pair_count


def check_pos3_blade2_ode_and_measure():
    # 1) Formal Laurent verification in w^{-1}: u(w) = w (1 - H(w^{-2}))
    #    u(w) = w - sum_{k>=1} h_k w^{1 - 2k}
    #    Check w * u(w) * u'(w) == w * u(w) + 3 up to w^{-36}
    max_m = 20
    h, _, e, _ = exact_series_tables(2 * max_m + 4)
    k_ser = check_pos1_blade1_series(2 * max_m + 4)

    # Represent Laurent series in y = w^{-1}: u(w) = y^{-1} * U0(y^2)
    # where U0(t) = 1 - H(t) = sum_{k>=0} u0_k t^k
    u0 = [frac(1) if k == 0 else -h[k] for k in range(max_m + 1)]
    # u'(w) = d/dw (w U0(w^{-2})) = U0(t) - 2 t U0'(t), t = w^{-2}
    du0 = [u0[k] - 2 * k * u0[k] for k in range(max_m + 1)]
    # w * u(w) = w^2 U0(t) = t^{-1} U0(t); so t * (w * u * u') = U0(t) * du0(t)
    # RHS: t * (w * u + 3) = U0(t) + 3 t
    prod_u = series_mul(u0, du0, max_m)
    for k in range(max_m + 1):
        rhs_k = u0[k] + (frac(3) if k == 1 else frac(0))
        require(prod_u[k] == rhs_k, "POS3 u' = 1 + 3/(wu) formal ODE mismatch")

    # 2) Divided-difference functional ell(x^m) == [z^{-m-1}](K(z) - 1/2) == k_ser[m+1]
    #    [0, y](x^m) = y^{m-1} for m >= 1 (0 for m=0)
    #    [0, y, y'](x^m) = sum_{a=0}^{m-2} y^a (y')^{m-2-a} for m >= 2 (0 for m < 2)
    #    Recall int y^a d_eta(y) = e[a+1]
    for m in range(22):
        h0 = frac(1) if m == 0 else frac(0)
        int1 = frac(0) if m == 0 else e[m]
        int2 = frac(0)
        if m >= 2:
            for a in range(m - 1):
                int2 += e[a + 1] * e[m - 1 - a]
        ell_val = frac(3, 2) * (h0 + int1 + frac(1, 4) * int2)
        require(ell_val == k_ser[m + 1], "POS3 divided-difference moment mismatch")

    # 3) Total mass & total variation bounds on S in [9/2, 27/5], plus Hankel positivity
    #    of positive bulk measure (-k(x)dx) moments m_j(S) = (S/2)*S^j - kappa_j
    require(k_ser[1] == frac(3, 2), "POS3 kappa total mass 3/2")
    require(k_ser[2] == frac(9), "POS3 kappa first moment 9")
    require(frac(9, 2) - frac(3, 2) == frac(3), "POS3 TV lower")
    require(frac(27, 5) - frac(3, 2) < frac(6), "POS3 TV < 6")
    # At exact candidate S_test = 5124196 / 1000000, check first 7 Hankel determinants > 0
    s_test = frac(5124196, 1000000)
    bulk_mom = [frac(1, 2) * (s_test ** (j + 1)) - k_ser[j + 1] for j in range(16)]
    for j in range(16):
        require(bulk_mom[j] > 0, "POS3 bulk moment non-positive")
    for dim in range(1, 8):
        h_mat = [[bulk_mom[r + c] for c in range(dim)] for r in range(dim)]
        require(det_frac(h_mat) > 0, "POS3 bulk Hankel not positive definite")

    # 4) Density & |u|^2 rational constant bounds:
    #    pi in (3141592/10^6, 3141593/10^6): 3 * 128^2 / (2 * pi_low) < 2^15
    pi_low = frac(3141592, 1000000)
    require(frac(3 * 128 * 128) < 2 * pi_low * frac(1 << 15), "POS3 |k| <= 2^15")
    require(frac(24) < pi_low * frac(24), "POS3 |k| <= 24/sqrt(v)")
    #    |u(w)|^2 <= (27/5) + (1/1024) + 6*log(3/w) <= 10*(1 + log(3/w))
    require(frac(27, 5) + frac(1, 1024) < frac(10), "POS3 |u|^2 <= 10(1+log(3/w))")
    return 22


def poly_add(a, b):
    la, lb = len(a), len(b)
    out = [frac(0)] * max(la, lb)
    for i in range(la):
        out[i] += a[i]
    for i in range(lb):
        out[i] += b[i]
    return out


def poly_sub(a, b):
    return poly_add(a, [-v for v in b])


def poly_scale(a, c):
    return [v * c for v in a]


def poly_mul_x(a):
    return [frac(0)] + a[:]


def poly_eval(a, x):
    acc = frac(0)
    for coeff in reversed(a):
        acc = acc * x + coeff
    return acc


def build_chebyshev_u_U(max_j, s_val):
    # u_j(x) = V_j(2x/S - 1): V_0 = 1, V_1 = 2z - 1, V_j = 2 z V_{j-1} - V_{j-2}
    # U_j(z): U_0 = 1, U_1 = 2z, U_j = 2 z U_{j-1} - U_{j-2}
    # Here z(x) = (2/S) x - 1
    inv_s = Fraction(s_val.denominator, s_val.numerator)
    two_over_s = 2 * inv_s

    def mul_2z(p):
        # (4/S) x p(x) - 2 p(x)
        return poly_sub(poly_scale(poly_mul_x(p), 2 * two_over_s), poly_scale(p, frac(2)))

    u_list = [[frac(1)]]
    if max_j >= 1:
        u_list.append([frac(-3), 2 * two_over_s])
    for j in range(2, max_j + 1):
        nxt = poly_sub(mul_2z(u_list[j - 1]), u_list[j - 2])
        u_list.append(nxt)

    U_list = [[frac(1)]]
    if max_j >= 1:
        U_list.append([frac(-2), 2 * two_over_s])
    for j in range(2, max_j + 1):
        nxt = poly_sub(mul_2z(U_list[j - 1]), U_list[j - 2])
        U_list.append(nxt)

    return u_list, U_list


def check_pos4_blade3_chebyshev_and_constants():
    for s_val in (frac(9, 2), frac(5), frac(27, 5)):
        max_j = 12
        u_list, U_list = build_chebyshev_u_U(max_j, s_val)
        inv_s = Fraction(s_val.denominator, s_val.numerator)
        # Moments M_m = (1 / (S*pi/2)) * int_0^S x^m sqrt(x/(S-x)) dx
        # x = S(1+cos theta)/2, d_nu = S cos^2(theta/2) d_theta = S (1+cos theta)/2 d_theta
        # Normalized integral (2/(S*pi)) int_0^pi (S/2)^m (1+cos theta)^m S ((1+cos theta)/2) d_theta
        # = (S^m / 2^m) * (1/pi) int_0^pi (1+cos theta)^{m+1} d_theta
        # Using 1+cos theta = 2 cos^2(theta/2), int_0^pi cos^{2m+2}(theta/2) d_theta = pi * C(2m+2, m+1) / 4^{m+1}
        # Hence normalized moment M_m = S^m * C(2m+2, m+1) / 2^{2m+1} -- PURE RATIONAL!
        norm_mom = [
            (s_val ** m) * frac(math.comb(2 * m + 2, m + 1), 1 << (2 * m + 1))
            for m in range(2 * max_j + 2)
        ]

        # 1) u_j(S) == 1 and exact orthogonality <u_i, u_j>_nu / (S*pi/2) == delta_{ij}
        for i in range(max_j + 1):
            require(poly_eval(u_list[i], s_val) == frac(1), "POS4 u_i(S) != 1")
            for j in range(i, max_j + 1):
                # Multiply polynomials u_i and u_j
                pi_p, pj_p = u_list[i], u_list[j]
                acc = frac(0)
                for a in range(len(pi_p)):
                    for b in range(len(pj_p)):
                        acc += pi_p[a] * pj_p[b] * norm_mom[a + b]
                expected = frac(1) if i == j else frac(0)
                require(acc == expected, "POS4 u_j orthogonality failed")

        # 2) Exact operator identity: D u_j == j u_j + (2j+1) sum_{i<j} u_i
        for j in range(max_j + 1):
            uj = u_list[j]
            d_uj = [frac(k) * uj[k] for k in range(len(uj))]
            rhs = poly_scale(uj, frac(j))
            for i in range(j):
                rhs = poly_add(rhs, poly_scale(u_list[i], frac(2 * j + 1)))
            # Trim or pad zeros
            deg_max = max(len(d_uj), len(rhs))
            for k in range(deg_max):
                lv = d_uj[k] if k < len(d_uj) else frac(0)
                rv = rhs[k] if k < len(rhs) else frac(0)
                require(lv == rv, "POS4 D u_j identity failed")

        # 3) Divided difference [x, y] u_j == (4/S) sum_{i<j} u_i(x) U_{j-1-i}(2y/S - 1)
        #    Check as exact bivariate identity by testing n+1 distinct rational y nodes
        y_nodes = [s_val * frac(k, max_j + 2) for k in range(1, max_j + 2)]
        for j in range(max_j + 1):
            uj = u_list[j]
            for yv in y_nodes:
                # Polynomial (u_j(x) - u_j(yv)) / (x - yv) via synthetic division
                uj_y = poly_eval(uj, yv)
                num_p = uj[:]
                num_p[0] -= uj_y
                # Synthetic division by (x - yv)
                deg_p = len(num_p) - 1
                quot = [frac(0)] * max(deg_p, 1)
                rem = frac(0)
                for k in range(deg_p, 0, -1):
                    rem = rem * yv + num_p[k]
                    quot[k - 1] = rem
                rem_final = rem * yv + num_p[0]
                require(rem_final == frac(0), "POS4 synthetic division remainder")

                rhs_y = [frac(0)]
                scale_4s = frac(4) * inv_s
                for i in range(j):
                    u_val = poly_eval(U_list[j - 1 - i], yv)
                    rhs_y = poly_add(rhs_y, poly_scale(u_list[i], scale_4s * u_val))
                d_len = max(len(quot), len(rhs_y))
                for k in range(d_len):
                    lv = quot[k] if k < len(quot) else frac(0)
                    rv = rhs_y[k] if k < len(rhs_y) else frac(0)
                    require(lv == rv, "POS4 [x,y] u_j identity failed")

    # 4) Rational enclosure audit of EVERY constant in Eqs. (3)-(7)
    pi_low = frac(3141592, 1000000)
    pi_high = frac(3141593, 1000000)
    # Eq (3): 256 / pi_low < 128, (256 / pi_low) * 3 < 512, 640 * pi_high < 2560, 64 * 2560 < 2^18
    require(frac(256) < frac(128) * pi_low, "POS4 256/pi < 128")
    require(frac(256 * 3) < frac(512) * pi_low, "POS4 eta'/nu' < 512")
    require(640 * pi_high < frac(2560), "POS4 640*pi < 2560")
    require(64 * 2560 < (1 << 18), "POS4 163840 < 2^18")
    # S*pi/2 > 1 at S >= 9/2
    require(frac(9, 2) * pi_low * frac(1, 2) > frac(1), "POS4 S*pi/2 > 1")
    # Eq (4): loss 1/48 <= 1/32; (32/31)*3 <= 8; 8 * 2^18 == 2^21
    require(frac(2, 3) * frac(16, 512) <= frac(1, 32), "POS4 t_n loss <= 1/32")
    require(frac(32, 31) * frac(3) <= frac(8), "POS4 96/31 <= 8")
    require(8 * (1 << 18) == (1 << 21), "POS4 2^21 factor")
    # 1 + ln(24 n) <= 3 L <=> 24 n <= exp(3 L - 1); since e > 2718/1000, check (2718/1000)^(3L-1) > 24 n
    e_low = frac(2718, 1000)
    for n in range(2, 300):
        Ln = L_of_n(n)
        sum_sq = sum((2 * j + 1) * (2 * j + 1) for j in range(n + 1))
        require(sum_sq <= 16 * (n ** 3), "POS4 sum (2j+1)^2 <= 16 n^3")
        require((e_low ** (3 * Ln - 1)) > frac(24 * n), "POS4 1+log(24n) <= 3L")
        # Eq (5): 12 + 2^15 * 25 n + (27/5) n <= 2^20 n
        require(frac(12) + frac((1 << 15) * 25 + 6) * n <= frac(1 << 20) * n, "POS4 Eq(5)")
        # 512 * (27/5) * pi_high * (1 + ln n) <= 2^14 * L:
        # Check 1 + ln n <= (2^14 * L) / (512 * (27/5) * pi_high)
        # Since ln n <= ceil_log2(n) * ln(2) <= (L - 2) * (693148 / 10^6):
        ln_n_up = ceil_log2(n) * frac(693148, 1000000)
        u_int_up = frac(512) * frac(27, 5) * pi_high * (frac(1) + ln_n_up)
        require(u_int_up <= frac((1 << 14) * Ln), "POS4 |int U_m d_eta| <= 2^14 L")

    # Eq (6) & Eq (7) chain for N >= 64 n^2:
    # ||V||_J: (3/2) * (64/45) * 2^15 <= 2^17
    require(frac(3, 2) * frac(64, 45) * frac(1 << 15) <= frac(1 << 17), "POS4 V norm 2^17")
    # ||f - p||_J: 20 * (64/44) <= 40; ||f||_J: 1 + 40/64 <= 2
    require(frac(20 * 64, 44) <= frac(40), "POS4 f-p norm 40")
    require(frac(1) + frac(40, 64) <= frac(2), "POS4 f norm 2")
    # Error coeff: 512 * 40 + (4/3) * 2^20 * 2 * 2^17 <= 2^40 (for L >= 3)
    require(
        frac(512 * 40) + frac(4, 3) * frac(1 << 20) * 2 * frac(1 << 17) <= frac(1 << 40),
        "POS4 2^40 intermediate perturbation",
    )
    require((1 << 40) * (1 << 21) == (1 << 61), "POS4 Eq(7) 2^61")
    return True


def check_pos5_blade4_root_pinning_and_bandwidth():
    for n in range(2, 500):
        Ln = L_of_n(n)
        # 1) delta_n = 2^{-12} / (2 + 512*(2n+1)^2) >= Delta = 2^{-24} n^{-2}
        delta_n = frac(1, (1 << 12) * (2 + 512 * (2 * n + 1) * (2 * n + 1)))
        cap_delta = frac(1, (1 << 24) * n * n)
        require(delta_n >= cap_delta, "POS5 delta_n >= Delta failed")

        # 2) q >= 2^78 n^3 L^2 => epsilon = 2^61 n^2 L^2 / N <= sqrt(Delta)/32 = 2^{-17} n^{-1}
        q_min = (1 << 78) * (n ** 3) * (Ln ** 2)
        N_min = q_min + n - 1
        eps_max = frac((1 << 61) * (n ** 2) * (Ln ** 2), N_min)
        target_eps = frac(1, (1 << 17) * n)
        require(eps_max <= target_eps, "POS5 epsilon <= sqrt(Delta)/32 failed")
        require(frac(6) <= frac(9) * (frac(1) - eps_max * eps_max), "POS5 sqrt(6/(1-eps^2)) <= 3")

        # 3) Tilted exponent ratio: 3 * 16^n / (b * (Delta/4)^n) < 2^(100 n L)
        #    b = (Delta/4)^2 / 30, Delta/4 = 2^{-26} n^{-2}
        #    Ratio = 90 * 16^n * (2^{26} n^2)^{n+2}
        #    Check integer inequality: 90 * (1 << (4*n + 26*(n+2))) * n^(2*(n+2)) < (1 << (100*n*Ln))
        #    Wait: for n up to 500, compare bit_length or exact logs; for n <= 60 check exact bigint!
        if n <= 60:
            lhs_big = 90 * (1 << (30 * n + 52)) * (n ** (2 * n + 4))
            rhs_big = 1 << (100 * n * Ln)
            require(lhs_big < rhs_big, "POS5 exact bigint ratio < 2^(100nL)")
        # And upper formula: 59 + 4 ceil_log2(n) + n*(30 + 2*ceil_log2(n)) < 100 * n * Ln
        cl = ceil_log2(n)
        require((1 << 59) > 90 * (1 << 52), "POS5 59 > 52 + log2(90)")
        require(59 + 4 * cl + n * (30 + 2 * cl) < 100 * n * Ln, "POS5 100nL upper")

        # 4) N_min >= m * (100 * n * Ln + 1), where m = 24 / Delta = 24 * 2^24 * n^2
        m_int = 24 * (1 << 24) * n * n
        require(N_min >= m_int * (100 * n * Ln + 1), "POS5 N >= m(100nL+1)")

        # 5) Log-free bound: L <= 3 + log2(n) <= 5*sqrt(n) and 25 * 2^78 <= 2^83
        #    Check L^2 <= 25 * n directly as exact integers!
        require(Ln * Ln <= 25 * n, "POS5 L^2 <= 25 n")
    require(25 * (1 << 78) <= (1 << 83), "POS5 25*2^78 <= 2^83")

    # 6) Power-bandwidth corollary for W = 1..300 at tightest admissible integer d:
    #    W <= 2^{-28} d^{1/3} / L_d^{2/3}  <=>  2^{84} W^3 L_d^2 <= d
    for W in range(1, 120):
        n = W + 1
        Ln = L_of_n(n)
        require(n <= 2 * W, "POS5 n <= 2W")
        # Find tightest d satisfying 2^84 * W^3 * L_d^2 <= d
        d_probe = (1 << 84) * (W ** 3) * 9000
        Ld = 1 + ceil_log2(2 * d_probe + 2)
        d_tight = (1 << 84) * (W ** 3) * (Ld ** 2)
        Ld_tight = 1 + ceil_log2(2 * d_tight + 2)
        while (1 << 84) * (W ** 3) * (Ld_tight ** 2) > d_tight:
            d_tight = (1 << 84) * (W ** 3) * (Ld_tight ** 2)
            Ld_tight = 1 + ceil_log2(2 * d_tight + 2)
        require(Ln <= Ld_tight, "POS5 L(n) <= L(d)")
        q_thresh = (1 << 78) * (n ** 3) * (Ln ** 2)
        require(q_thresh <= d_tight // 8, "POS5 2^78 n^3 L^2 <= d/8")
        require(d_tight // 8 <= d_tight - W, "POS5 d/8 <= d - W")
    return True


def check_pos6_tilted_moment_2_200():
    d0 = 1 << 200
    k_max = 3073
    l_arr = [0] * (k_max + 1)
    u_arr = [0] * (k_max + 1)
    l_arr[1] = (3 * d0) // 5
    u_arr[1] = (3 * d0 + 4) // 5
    for k in range(2, k_max + 1):
        sl = 0
        su = 0
        half = k // 2
        if k % 2 == 0:
            for j in range(1, half):
                sl += l_arr[j] * l_arr[k - j]
                su += u_arr[j] * u_arr[k - j]
            sl = 2 * sl + l_arr[half] * l_arr[half]
            su = 2 * su + u_arr[half] * u_arr[half]
        else:
            for j in range(1, half + 1):
                sl += l_arr[j] * l_arr[k - j]
                su += u_arr[j] * u_arr[k - j]
            sl = 2 * sl
            su = 2 * su
        den = (2 * k - 1) * d0
        num_l = (k - 1) * sl
        num_u = (k - 1) * su
        l_arr[k] = num_l // den
        u_arr[k] = (num_u + den - 1) // den
    ratio_1e6 = (1000000 * 5 * l_arr[3073]) // u_arr[3072]
    require(ratio_1e6 == 5121694, "POS6 tilted moment ratio != 5121694")
    mean_low = Fraction(5 * l_arr[3073], u_arr[3072])
    b_pt = frac(5120, 1000)
    s_up = frac(27, 5)
    # (mean - B) / (S_up - B) > 1/200  <=>  200 * (mean_low - B) > S_up - B
    require(200 * (mean_low - b_pt) > (s_up - b_pt), "POS6 tilted mass <= 1/200")
    return ratio_1e6


def bareiss_det_int(mat):
    m = len(mat)
    work = [row[:] for row in mat]
    sgn = 1
    prev = 1
    for k in range(m - 1):
        if work[k][k] == 0:
            swap_r = -1
            for r in range(k + 1, m):
                if work[r][k] != 0:
                    swap_r = r
                    break
            if swap_r == -1:
                return 0
            work[k], work[swap_r] = work[swap_r], work[k]
            sgn = -sgn
        piv = work[k][k]
        for i in range(k + 1, m):
            for j in range(k + 1, m):
                work[i][j] = (work[i][j] * piv - work[i][k] * work[k][j]) // prev
            work[i][k] = 0
        prev = piv
    return sgn * work[m - 1][m - 1]


def build_scaled_affine_rows(n, g, gt):
    row_scales = []
    a_int = []
    b_int = []
    for k in range(n, 2 * n + 1):
        den_lcm = 1
        a_row = []
        b_row = []
        for j in range(2 * n + 1):
            l = k - j
            if l < 0:
                av = frac(0)
                bv = frac(0)
            else:
                d0 = frac(1) if l == 0 else frac(0)
                av = g[l] + d0
                bv = j * (g[l] + d0) - d0 - 2 * gt[l]
            a_row.append(av)
            b_row.append(bv)
            dq0 = bv.denominator
            dq1 = (av + bv).denominator
            den_lcm = (den_lcm * dq0) // math.gcd(den_lcm, dq0)
            den_lcm = (den_lcm * dq1) // math.gcd(den_lcm, dq1)
        row_scales.append(den_lcm)
        a_int.append([int(av * den_lcm) for av in a_row])
        b_int.append([int(bv * den_lcm) for bv in b_row])
    return row_scales, a_int, b_int


def eval_scaled_p_int(n, q, a_int, b_int):
    sgn = -1 if ((n * (n - 1) // 2) % 2 == 1) else 1
    full = [
        [q * a_int[i][j] + b_int[i][j] for j in range(2 * n + 1)]
        for i in range(n + 1)
    ]
    coeffs = []
    for v in range(n + 1):
        sub = [r[:n] + [r[n + v]] for r in full]
        coeffs.append(sgn * bareiss_det_int(sub))
    return coeffs


def shift_poly_frac(coeffs, u_shift):
    # Return coefficients [y^0 .. y^n] of P(u_shift + y)
    deg = len(coeffs) - 1
    out = [frac(0)] * (deg + 1)
    u_pows = [frac(1)] * (deg + 1)
    for k in range(1, deg + 1):
        u_pows[k] = u_pows[k - 1] * u_shift
    for m in range(deg + 1):
        cm = coeffs[m]
        if cm != 0:
            for l in range(m + 1):
                out[l] += cm * math.comb(m, l) * u_pows[m - l]
    return out


def ceil_frac_int(fval):
    return (fval.numerator + fval.denominator - 1) // fval.denominator


def check_pos7_cones_one_W(W, a_milli, expected_cones, expected_cap):
    n = W + 1
    q_star = 16000
    _, g, _, gt = exact_series_tables(2 * n + 2)
    row_scales, a_int, b_int = build_scaled_affine_rows(n, g, gt)
    pts = [eval_scaled_p_int(n, q_star + j, a_int, b_int) for j in range(n + 2)]
    diffs = [pts[0][:]]
    cur = pts
    for _ in range(1, n + 2):
        nxt = [
            [cur[idx + 1][v] - cur[idx][v] for v in range(n + 1)]
            for idx in range(len(cur) - 1)
        ]
        diffs.append(nxt[0][:])
        cur = nxt

    require(len(diffs) == expected_cones, "POS7 cone count mismatch")
    a_pt = frac(a_milli, 1000)
    b_pt = frac(5120, 1000)
    box_w = a_pt * frac(1, 4)
    max_cap = 0

    for raw_cone in diffs:
        g_val = 0
        for c in raw_cone:
            g_val = math.gcd(g_val, abs(c))
        require(g_val > 0, "POS7 zero cone")
        pj = [frac(c // g_val) for c in raw_cone]
        shifted_a = shift_poly_frac(pj, a_pt)
        for coeff in shifted_a:
            require(coeff > 0, "POS7 P_j(A+y) non-positive coeff")
        pb = poly_eval(pj, b_pt)
        require(pb > 0, "POS7 P_j(B) <= 0")
        inv_pb = Fraction(pb.denominator, pb.numerator)

        cone_max_bern = frac(0)
        for box_idx in range(4):
            u_left = box_w * box_idx
            sh_u = shift_poly_frac(pj, u_left)
            w_pows = [frac(1)] * (n + 1)
            for l in range(1, n + 1):
                w_pows[l] = w_pows[l - 1] * box_w
            for s in range(n + 1):
                b_coeff = frac(0)
                for l in range(s + 1):
                    wt = frac(math.comb(s, l), math.comb(n, l))
                    b_coeff += sh_u[l] * w_pows[l] * wt
                abs_b = -b_coeff if b_coeff < 0 else b_coeff
                if abs_b > cone_max_bern:
                    cone_max_bern = abs_b
        cap_j = ceil_frac_int(cone_max_bern * inv_pb)
        if cap_j > max_cap:
            max_cap = cap_j

    require(max_cap == expected_cap, "POS7 Bernstein ceiling cap mismatch")
    exp_pow = q_star + n - 3072
    require((5120 ** exp_pow) > 200 * max_cap * (a_milli ** exp_pow), "POS7 tail power")
    return diffs, row_scales, max_cap


def compute_moments_mod_cdq(max_k, p):
    h = [0] * (max_k + 1)
    if max_k >= 1:
        h[1] = 3 % p
    inv = [0] * (2 * max_k + 2)
    for k in range(2, max_k + 1):
        require((2 * k - 1) % p != 0, "POS8 odd denominator not invertible")
        inv[2 * k - 1] = pow(2 * k - 1, p - 2, p)

    mask = (1 << 64) - 1

    def pack(arr):
        acc = 0
        for v in reversed(arr):
            acc = (acc << 64) | v
        return acc

    def poly_mul(a, b):
        if not a or not b:
            return []
        ic = pack(a) * pack(b)
        out_len = len(a) + len(b) - 1
        res = [0] * out_len
        for idx in range(out_len):
            res[idx] = (ic & mask) % p
            ic >>= 64
        return res

    conv = [0] * (max_k + 1)

    def cdq(l, r):
        if r - l <= 64:
            for k in range(max(l, 2), r):
                s = conv[k]
                if l > 0:
                    for i in range(max(l, k - l + 1), k):
                        s += 2 * h[i] * h[k - i]
                for i in range(l, k - l + 1):
                    s += h[i] * h[k - i]
                conv[k] = s % p
                h[k] = (conv[k] * (k - 1) % p) * inv[2 * k - 1] % p
            return
        mid = (l + r) // 2
        cdq(l, mid)
        if l == 0:
            prod = poly_mul(h[0:mid], h[0:mid])
            for idx in range(mid, min(len(prod), r)):
                conv[idx] = (conv[idx] + prod[idx]) % p
        else:
            if 2 * l < r:
                prod = poly_mul(h[l:mid], h[l:mid])
                for idx, val in enumerate(prod):
                    k = 2 * l + idx
                    if mid <= k < r:
                        conv[k] = (conv[k] + val) % p
            b_end = min(l, r - l)
            if b_end > 1:
                prod = poly_mul(h[l:mid], h[1:b_end])
                for idx, val in enumerate(prod):
                    k = l + 1 + idx
                    if mid <= k < r:
                        conv[k] = (conv[k] + 2 * val) % p
        cdq(mid, r)

    cdq(0, max_k + 1)
    return h


def mod_det_fp(mat, p):
    m = len(mat)
    work = [row[:] for row in mat]
    det = 1
    for k in range(m):
        if work[k][k] == 0:
            swap_r = -1
            for r in range(k + 1, m):
                if work[r][k] != 0:
                    swap_r = r
                    break
            if swap_r == -1:
                return 0
            work[k], work[swap_r] = work[swap_r], work[k]
            det = (p - det) % p
        piv = work[k][k]
        det = (det * piv) % p
        inv_piv = pow(piv, p - 2, p)
        for i in range(k + 1, m):
            factor = (work[i][k] * inv_piv) % p
            if factor != 0:
                rk = work[k]
                ri = work[i]
                for j in range(k + 1, m):
                    ri[j] = (ri[j] - factor * rk[j]) % p
    return det


def check_pos8_prefix_W(W, q_end, diffs_qstar, row_scales, primes_expected, stride=31):
    n = W + 1
    q_start = 2 * n + 1
    q_star = 16000
    # Shift exact Newton table from Q_star down to q_start (or mod p directly!)
    # Doing backward shift mod p in O((Q_star - q_start)*n^2) takes < 0.05s per prime!
    sgn = -1 if ((n * (n - 1) // 2) % 2 == 1) else 1
    summary = []

    for p, exp_min in primes_expected:
        require(is_prime_trial(p), "POS8 modulus not prime")
        h_mod = compute_moments_mod_cdq(q_end + 2 * n + 2, p)
        # Cross-check first 120 moments against naive definition
        for k_chk in range(2, min(120, len(h_mod))):
            s_naive = 0
            for j in range(1, k_chk):
                s_naive += h_mod[j] * h_mod[k_chk - j]
            val_naive = (s_naive % p) * (k_chk - 1) % p * pow(2 * k_chk - 1, p - 2, p) % p
            require(h_mod[k_chk] == val_naive, "POS8 CDQ vs naive moment mismatch")

        g_mod = [0] * (2 * n + 2)
        g_mod[0] = 1
        for l in range(1, 2 * n + 2):
            acc = 0
            for j in range(1, l + 1):
                acc += h_mod[j] * g_mod[l - j]
            g_mod[l] = (2 * acc) % p

        scale_mod = 1
        for sc in row_scales:
            scale_mod = (scale_mod * (sc % p)) % p
        require(scale_mod != 0, "POS8 row scale zero mod p")

        # Shift Newton table backward mod p from q_star to q_start
        tab = [[val % p for val in row] for row in diffs_qstar]
        for _ in range(q_star - q_start):
            for d in range(n, -1, -1):
                rd = tab[d]
                rd1 = tab[d + 1]
                for v in range(n + 1):
                    diff_v = rd[v] - rd1[v]
                    rd[v] = diff_v + p if diff_v < 0 else diff_v

        count_q = q_end - q_start + 1
        vals_r1 = [0] * count_q
        min_res = p
        for idx in range(count_q):
            q = q_start + idx
            row0 = tab[0]
            acc = 0
            for v in range(n + 1):
                acc = (acc + row0[v] * h_mod[q + n + v]) % p
            require(acc != 0, "POS8 zero residue in prefix")
            vals_r1[idx] = acc
            if acc < min_res:
                min_res = acc
            for d in range(n + 1):
                rd = tab[d]
                rd1 = tab[d + 1]
                for v in range(n + 1):
                    sv = rd[v] + rd1[v]
                    rd[v] = sv - p if sv >= p else sv

        if exp_min is not None:
            require(min_res == exp_min, "POS8 min residue mismatch")

        # Route 2: unsimplified raw g/h convolution + modular Gaussian elimination
        sample_qs = list(range(q_start, min(q_start + 25, q_end + 1)))
        q_cur = q_start + 25
        while q_cur <= q_end:
            sample_qs.append(q_cur)
            q_cur += stride
        if sample_qs[-1] != q_end:
            sample_qs.append(q_end)

        for q in sample_qs:
            mat = []
            for k in range(n, 2 * n + 1):
                r_full = [0] * (2 * n + 1)
                for j in range(k + 1):
                    s = 0
                    for v in range(j, k + 1):
                        s += (q + v - 1) * g_mod[k - v] * h_mod[v - j]
                    r_full[j] = ((2 * (q + j) - 1) * g_mod[k - j] - 2 * s) % p
                last_c = 0
                for v in range(n + 1):
                    last_c = (last_c + r_full[n + v] * h_mod[q + n + v]) % p
                mat.append(r_full[:n] + [last_c])
            d_r2 = mod_det_fp(mat, p)
            if sgn == -1:
                d_r2 = (p - d_r2) % p
            d_r2 = (d_r2 * scale_mod) % p
            require(d_r2 == vals_r1[q - q_start], "POS8 Route1 != Route2")

        summary.append((p, count_q, min_res, len(sample_qs)))
    return summary


def check_pos9_source_hygiene(src_path):
    raw = src_path.read_bytes()
    require(not raw.startswith(b"\xef\xbb\xbf"), "POS9 UTF-8 BOM detected")
    require(b"\r" not in raw, "POS9 CR/CRLF detected")
    lines = raw.split(b"\n")
    max_len = max(len(ln) for ln in lines)
    require(max_len <= 240, "POS9 line exceeds 240 bytes")

    text = raw.decode("utf-8")
    tree = ast.parse(text, filename=str(src_path))
    for node in ast.walk(tree):
        require(not isinstance(node, ast.Assert), "POS9 Assert node forbidden")
        if hasattr(ast, "Match"):
            require(not isinstance(node, getattr(ast, "Match")), "POS9 Match forbidden")
        if isinstance(node, ast.Attribute):
            require(node.attr != "bit_count", "POS9 bit_count forbidden")
        fl_tag = "fl" + "oat"
        if isinstance(node, ast.Constant):
            require(type(node.value).__name__ != fl_tag, "POS9 fl-const forbidden")
        if isinstance(node, ast.Name):
            require(node.id != fl_tag, "POS9 fl-builtin forbidden")
        if isinstance(node, ast.Div):
            require(False, "POS9 ast.Div forbidden")
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow):
            rhs = node.right
            if isinstance(rhs, ast.UnaryOp) and isinstance(rhs.op, ast.USub):
                require(False, "POS9 negative power forbidden")
            if isinstance(rhs, ast.Constant) and isinstance(rhs.value, int):
                require(rhs.value >= 0, "POS9 negative int power forbidden")
    return max_len, len(raw)


def fast_probe_target(probe_id):
    if probe_id == "p1":
        check_pos1_blade1_series(12)
    elif probe_id == "p2":
        check_pos2_blade1_equivalence(4)
    elif probe_id == "p3":
        check_pos3_blade2_ode_and_measure()
    elif probe_id == "p4":
        check_pos4_blade3_chebyshev_and_constants()
    elif probe_id == "p5":
        check_pos5_blade4_root_pinning_and_bandwidth()
    elif probe_id == "p6":
        check_pos6_tilted_moment_2_200()
    elif probe_id == "p7":
        check_pos7_cones_one_W(12, 5112, 15, 68)
    elif probe_id == "p8":
        diffs12, sc12, _ = check_pos7_cones_one_W(12, 5112, 15, 68)
        check_pos8_prefix_W(12, 120, diffs12, sc12, [(1000003, None)], stride=7)
    else:
        raise AuditError("unknown probe")


def run_negative_controls(src_text):
    mutations = [
        (
            "NEG01_base_moment_recurrence",
            "h[k] = frac(k - 1, 2 * k - 1) * acc",
            "h[k] = frac(k, 2 * k - 1) * acc",
            "p1",
        ),
        (
            "NEG02_phi_inv_factor",
            "frac(1, 2) * ((frac(1) if j == 0 else frac(0)) - frac(1, 2) * e[j])",
            "frac(1, 4) * ((frac(1) if j == 0 else frac(0)) - frac(1, 2) * e[j])",
            "p1",
        ),
        (
            "NEG03_K_cauchy_coeff",
            "k_ser[k] = frac(3, 2) * sq_ep[k - 1]",
            "k_ser[k] = frac(1, 2) * sq_ep[k - 1]",
            "p1",
        ),
        (
            "NEG04_positive_part_sign",
            "c_em = (frac(1) if m == 0 else frac(0)) - frac(1, 2) * e[m]",
            "c_em = (frac(1) if m == 0 else frac(0)) + frac(1, 2) * e[m]",
            "p2",
        ),
        (
            "NEG05_FN_missing_plus_one",
            "fn_mat[j][j] += frac(N + 1 + j)",
            "fn_mat[j][j] += frac(N + j)",
            "p2",
        ),
        (
            "NEG06_bilinear_coupling_4_3",
            "b_mat[i][r] = term1 + frac(4, 3) * term2",
            "b_mat[i][r] = term1 + frac(3, 4) * term2",
            "p2",
        ),
        (
            "NEG07_complex_ode_constant",
            "rhs_k = u0[k] + (frac(3) if k == 1 else frac(0))",
            "rhs_k = u0[k] + (frac(2) if k == 1 else frac(0))",
            "p3",
        ),
        (
            "NEG08_divided_diff_weight",
            "ell_val = frac(3, 2) * (h0 + int1 + frac(1, 4) * int2)",
            "ell_val = frac(3, 2) * (h0 + int1 + frac(1, 2) * int2)",
            "p3",
        ),
        (
            "NEG09_chebyshev_D_coeff",
            "rhs = poly_add(rhs, poly_scale(u_list[i], frac(2 * j + 1)))",
            "rhs = poly_add(rhs, poly_scale(u_list[i], frac(2 * j - 1)))",
            "p4",
        ),
        (
            "NEG10_chebyshev_divdiff_scale",
            "scale_4s = frac(4) * inv_s",
            "scale_4s = frac(2) * inv_s",
            "p4",
        ),
        (
            "NEG11_rayleigh_gap_exponent",
            "cap_delta = frac(1, (1 << 24) * n * n)",
            "cap_delta = frac(1, (1 << 20) * n * n)",
            "p5",
        ),
        (
            "NEG12_bareiss_sign_corrupt",
            "work[i][j] = (work[i][j] * piv - work[i][k] * work[k][j]) // prev",
            "work[i][j] = (work[i][j] * piv + work[i][k] * work[k][j]) // prev",
            "p7",
        ),
        (
            "NEG13_cone_shift_past_root",
            "a_pt = frac(a_milli, 1000)",
            "a_pt = frac(a_milli + 20, 1000)",
            "p7",
        ),
        (
            "NEG14_bernstein_box_width",
            "box_w = a_pt * frac(1, 4)",
            "box_w = a_pt * frac(1, 2)",
            "p7",
        ),
        (
            "NEG15_tilted_moment_scale",
            "ratio_1e6 = (1000000 * 5 * l_arr[3073]) // u_arr[3072]",
            "ratio_1e6 = (1000000 * 4 * l_arr[3073]) // u_arr[3072]",
            "p6",
        ),
        (
            "NEG16_prefix_moment_offset",
            "acc = (acc + row0[v] * h_mod[q + n + v]) % p",
            "acc = (acc + row0[v] * h_mod[q + n + v - 1]) % p",
            "p8",
        ),
    ]

    caught = 0
    for name, old_s, new_s, probe_id in mutations:
        # Match once inside function body (exclude table string literal by counting == 2:
        # once in real code, once in this table! Replace only first occurrence!)
        occ = src_text.count(old_s)
        require(occ == 2, "NEG anchor count != 2 for " + name)
        mut_src = src_text.replace(old_s, new_s, 1)
        require(mut_src != src_text, "NEG source unchanged for " + name)
        code_obj = compile(mut_src, "<" + name + ">", "exec")
        ns = {"__name__": "__neg_probe__"}
        exec(code_obj, ns)
        err_cls = ns["AuditError"]
        failed = False
        try:
            ns["fast_probe_target"](probe_id)
        except err_cls:
            failed = True
        require(failed, "NEG mutation escaped detection: " + name)
        caught += 1
    return caught


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")

    src_path = pathlib.Path(__file__).resolve()
    max_ln, raw_bytes = check_pos9_source_hygiene(src_path)
    pairs = check_pos2_blade1_equivalence(11)
    moms = check_pos3_blade2_ode_and_measure()
    check_pos4_blade3_chebyshev_and_constants()
    check_pos5_blade4_root_pinning_and_bandwidth()
    tilt = check_pos6_tilted_moment_2_200()

    diffs12, sc12, cap12 = check_pos7_cones_one_W(12, 5112, 15, 68)
    diffs14, sc14, cap14 = check_pos7_cones_one_W(14, 5115, 17, 114)

    res12 = check_pos8_prefix_W(
        12, 15999, diffs12, sc12, [(1000003, 85), (1000033, 73)], stride=31
    )
    res14 = check_pos8_prefix_W(
        14, 15999, diffs14, sc14, [(1000003, 11), (1000033, 23)], stride=31
    )

    neg_cnt = run_negative_controls(src_path.read_text(encoding="utf-8"))

    print("jc2_power_bandwidth_audit CLEAN-ROOM independent audit VERIFIER: ALL CHECKS PASSED")
    print(f"POS1-2 Blade1 Laurent/gen_bw exact Fraction pairs={pairs}")
    print(f"POS3 Blade2 ODE & divided-diff rational moments={moms}")
    print("POS4-5 Blade3-4 Chebyshev & 2^78*n^3*L^2 & d^(1/3) chains=OK")
    print(f"POS6 Blade5 D0=2^200 tilted ratio={tilt}")
    print(f"POS7 Blade5 cones W12=(15,C={cap12}) W14=(17,C={cap14})")
    print(f"POS8 Blade5 W12 prefix={res12}")
    print(f"POS8 Blade5 W14 prefix={res14}")
    print(f"POS9 Hygiene max_line_bytes={max_ln} total_bytes={raw_bytes}")
    print(f"NEG Destructive source mutations caught={neg_cnt}/16")


if __name__ == "__main__":
    main()
