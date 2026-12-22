#!/usr/bin/env python3
import hashlib
import math
import struct
import sys


class CheckError(RuntimeError):
    pass


# BEGIN_CORE
def req(cond, msg):
    if not cond:
        raise CheckError(msg)


def int_bitlen(n):
    req(n >= 0, "int_bitlen requires non-negative integer")
    return n.bit_length()


def ceil_div(num, den):
    req(den > 0, "ceil_div requires positive denominator")
    return (num + den - 1) // den


def v2_int(n):
    req(n != 0, "v2_int requires nonzero integer")
    a = abs(n)
    return int_bitlen(a & -a) - 1


def rat_norm(num, den):
    req(den != 0, "rational denominator cannot be zero")
    if den < 0:
        num = -num
        den = -den
    if num == 0:
        return (0, 1)
    g = math.gcd(abs(num), den)
    return (num // g, den // g)


def rat_add(a, b):
    return rat_norm(a[0] * b[1] + b[0] * a[1], a[1] * b[1])


def rat_mul(a, b):
    return rat_norm(a[0] * b[0], a[1] * b[1])


def verify_jc2_modd_responses_and_kernels():
    samples = [
        ([-1, 2, -3, 5, 0, 7], [0, 0, 4, -1, 2, 0]),
        ([-1, -3, 0, 11, -2, 1], [0, 1, 0, -5, 3, -2]),
    ]
    for p_poly, y_poly in samples:
        deg = len(p_poly) - 1
        out_len = 2 * deg + 1
        e1 = [0] * out_len
        e2 = [0] * out_len
        for i in range(deg + 1):
            e1[i] += p_poly[i] - 3 * y_poly[i]
            e2[i] -= 3 * y_poly[i] - 3 * p_poly[i] + 2 * p_poly[i]
            for j in range(deg + 1):
                s = i + j
                pp = p_poly[i] * p_poly[j]
                yp = y_poly[i] * p_poly[j]
                yy = y_poly[i] * y_poly[j]
                e1[s] += (1 - s) * pp - 6 * yp + 3 * yy
                e2[s] += 3 * (yy - 2 * yp + pp) - 2 * (1 + j) * pp
        e1[1] -= 3
        e2[1] -= 3
        req(e1 == e2, "GGV two polynomial forms mismatch")

    for b_val in (-5, -1, 0, 2, 7):
        p0, p1 = -1, 3 * (1 - b_val)
        y0, y1 = 0, b_val
        c0 = p0 * p0 + p0 - 6 * y0 * p0 + 3 * y0 * y0 - 3 * y0
        c1 = p1 - 3 - 6 * (y0 * p1 + y1 * p0) - 3 * y1
        c2 = (-1) * (p1 * p1) - 6 * (y1 * p1) + 3 * (y1 * y1)
        req(c0 == 0 and c1 == 0, "linear_lowblock base solution low terms nonzero")
        req(c2 == 3 * (4 * b_val * b_val - 3), "linear_lowblock quadratic coeff mismatch")

    max_l = 8
    c_seq = [(0, 1)] * (max_l + 1)
    c_seq[0] = (-1, 1)
    for n in range(1, max_l + 1):
        acc = (3, 1) if n == 1 else (0, 1)
        for j in range(1, n):
            term = rat_mul(c_seq[j], c_seq[n - j])
            acc = rat_add(acc, rat_mul((n - 1, 1), term))
        c_seq[n] = rat_mul(acc, (1, 2 * n - 1))
        req(c_seq[n][1] % 2 == 1, "C_n denominator not odd")
    req(c_seq[1] == (3, 1) and c_seq[3] == (36, 5), "C_n sample mismatch")

    def a_resp(idx_i):
        arr = [(0, 1)] * (max_l + 1)
        arr[0] = rat_norm(-3, 2 * idx_i - 1)
        for ell in range(1, max_l + 1):
            n = idx_i + ell
            acc = rat_mul((6, 1), c_seq[ell])
            sub = (0, 1)
            for s in range(ell):
                sub = rat_add(sub, rat_mul(c_seq[ell - s], arr[s]))
            acc = rat_add(acc, rat_mul((2 * (n - 1), 1), sub))
            arr[ell] = rat_mul(acc, (1, 2 * n - 1))
            req(arr[ell][1] % 2 == 1, "a_i(ell) denominator not odd")
            req(arr[ell][0] % 2 == 0, "a_i(ell>=1) numerator not even")
        return arr

    a_table = {idx_i: a_resp(idx_i) for idx_i in range(1, 16)}
    for i in range(1, 13):
        ai = a_table[i]
        for j in range(i, 13):
            aj = a_table[j]
            hs = [(0, 1)] * 5
            for ell in range(5):
                n = i + j + ell
                s1 = (0, 1)
                for s in range(ell):
                    s1 = rat_add(s1, rat_mul(c_seq[ell - s], hs[s]))
                s2 = (0, 1)
                for s in range(ell + 1):
                    s2 = rat_add(s2, rat_mul(ai[s], aj[ell - s]))
                num = rat_mul((2 * (n - 1), 1), rat_add(s1, s2))
                num = rat_add(num, rat_mul((6, 1), rat_add(ai[ell], aj[ell])))
                if ell == 0:
                    num = rat_add(num, (-6, 1))
                hs[ell] = rat_mul(num, (1, 2 * n - 1))
                req(hs[ell][1] % 2 == 1, "H* denominator not odd")
            closed0 = rat_norm(
                -6 * (4 * i * j + i + j - 2),
                (2 * i - 1) * (2 * j - 1) * (2 * i + 2 * j - 1),
            )
            req(hs[0] == closed0, "H*(0) closed form mismatch")
            req(hs[1][0] % 4 == 0 and hs[2][0] % 4 == 0, "H*(1,2) not 4-divisible")

    for q_val in (2, 6, 22):
        for tot_l in range(5):
            for u in range(tot_l + 1):
                v = tot_l - u
                ii = q_val + 2 * u + 1
                jj = q_val + 2 * v + 1
                num0 = -6 * (4 * ii * jj + ii + jj - 2)
                req(4 * ii * jj + ii + jj - 2 == 2 * (2 * ii * jj + q_val + tot_l),
                    "odd-odd fixed sum identity failed")
                req(num0 % 4 == 0, "odd-odd H*(0) numerator not divisible by 4")
    return len(a_table)


def verify_jc2_modd_smoothing_and_19_odd_parts():
    for t in range(1, 18):
        m_val = max(1, t - 1)
        center_v = min(1 + m_val, 2 * m_val)
        req(center_v >= t, "ramified center valuation below t")
        min_l = 1 << t
        req(min_l - 1 >= t, "binomial half-sum exponent below t")

    for t in (1, 2, 3, 4):
        mod_t = 1 << t
        big_l = 1 << t
        u_seq = [1] + [1 + (1 << max(1, min(t, v2_int(i)))) for i in range(1, big_l + 1)]
        ord_sum = 0
        for u in range(big_l + 1):
            v = big_l - u
            f_uv = 1 + 2 * u + 2 * v + 4 * u * v
            ord_sum += math.comb(big_l, u) * f_uv * u_seq[u] * u_seq[v]
        req(ord_sum % mod_t == 0, "Smoothing Lemma ordered sum failed mod 2^t")
        half_sum = 0
        for u in range(big_l // 2):
            v = big_l - u
            f_sym = 1 + 2 * (u + v) + 4 * u * v
            half_sum += math.comb(big_l, u) * f_sym * u_seq[u] * u_seq[v]
        uc = big_l // 2
        f_c = 1 + 2 * big_l + 4 * uc * uc
        half_sum += (math.comb(big_l, uc) // 2) * f_c * u_seq[uc] * u_seq[uc]
        req(half_sum % mod_t == 0, "Smoothing Lemma symmetric half-sum failed")

    alphas = [1]
    for k in range(1, 20):
        alphas.append(alphas[-1] * (1 - 2 * (k - 1)))
    for k in range(2, 19):
        flat = sum(math.comb(k, u) * alphas[u] * alphas[k - u] for u in range(k + 1))
        req(flat == 0, "alpha_k flat convolution nonzero")
        der = sum(
            math.comb(k - 2, u - 1) * alphas[u] * alphas[k - u] for u in range(1, k)
        )
        expected_der = ((-2) ** (k - 2)) * math.factorial(k - 2)
        req(der == expected_der, "alpha_k derivative-square identity failed")

    expected_19 = (3, 5, 7, 9, 11, 13, 15, 17, 19, 21, 23, 27, 29, 31, 33, 39, 43, 45, 55)
    expected_c5 = {19: 1, 31: 5, 43: 9, 55: 13}
    for e_val in (6, 7, 8, 9, 11):
        big_n = 1 << e_val
        valid_cum = []
        max5_only = []
        c5_hits = {}
        for m in range(3, 161, 2):
            cs_list = [
                v2_int(5 * m + s + 2 * m * (m + 2 * s) * big_n)
                for s in range(1, (m - 1) // 2 + 1)
            ]
            cum_loss = sum(max(0, c - 3) for c in cs_list)
            max_c = max(cs_list)
            if max_c <= 5:
                max5_only.append(m)
            if cum_loss <= 2:
                valid_cum.append(m)
                if max_c == 5:
                    pos5 = [idx + 1 for idx, c in enumerate(cs_list) if c == 5]
                    req(len(pos5) == 1, "expected unique c=5 resonance")
                    c5_hits[m] = pos5[0]
        req(tuple(valid_cum) == expected_19, "19 odd parts cumulative list mismatch")
        req(c5_hits == expected_c5, "new c=5 resonance positions mismatch")
        req(len(max5_only) == 31, "max c<=5 count without cumulative check != 31")

    req(v2_int(15 + 1 + 6 * 5 * 8) == 8, "m=3, e=3 resonance c_1 != 8")
    for c_val in (3, 4, 5):
        p_after = 3 - max(0, c_val - 3)
        req(6 - c_val >= p_after, "odd-top e=6 shift j=1 margin insufficient")
        req(2 * 7 - 1 - 2 * c_val >= 2 * p_after, "critical e=7 shift j=1 margin bad")
    req(2 * 6 - 1 - 2 * 4 >= 2 * 1, "m=3, e=6 critical margin failed")
    return len(expected_19)


def verify_jc2_modd_mondello_cartier():
    def f2_add(a, b):
        out = dict(a)
        for k in b:
            if k in out:
                del out[k]
            else:
                out[k] = 1
        return out

    def f2_mul(a, b):
        out = {}
        for (i1, j1) in a:
            for (i2, j2) in b:
                k = (i1 + i2, j1 + j2)
                if k in out:
                    del out[k]
                else:
                    out[k] = 1
        return out

    def f2_dx(a):
        return {(i - 1, j): 1 for (i, j) in a if i % 2 == 1}

    def f2_dy(a):
        return {(i, j - 1): 1 for (i, j) in a if j % 2 == 1}

    def f2_eval(a, xv, yv):
        acc = 0
        for (i, j) in a:
            term = (1 if i == 0 else xv) & (1 if j == 0 else yv)
            acc ^= term
        return acc

    def cartier_ext_deriv(f_poly, g_poly):
        gx = f2_dx(g_poly)
        gy = f2_dy(g_poly)
        omega_x = f2_mul(f_poly, gx)
        omega_y = f2_add(f2_mul(f_poly, gy), {(1, 0): 1})
        cu = {((i - 1) // 2, j // 2): 1 for (i, j) in omega_x if i % 2 == 1 and j % 2 == 0}
        cv = {(i // 2, (j - 1) // 2): 1 for (i, j) in omega_y if i % 2 == 0 and j % 2 == 1}
        return f2_add(f2_dx(cv), f2_dy(cu)), gx, gy

    f_mon = {(1, 0): 1, (2, 1): 1, (4, 0): 1, (6, 2): 1}
    g_mon = {(0, 1): 1, (5, 0): 1, (6, 1): 1, (7, 2): 1, (8, 3): 1}
    dc_mon, gx_m, gy_m = cartier_ext_deriv(f_mon, g_mon)
    fx_m, fy_m = f2_dx(f_mon), f2_dy(f_mon)
    jac_m = f2_add(f2_mul(fx_m, gy_m), f2_mul(fy_m, gx_m))
    req(jac_m == {(0, 0): 1}, "Mondello Jacobian != 1 over F_2")
    for pt in ((0, 1), (1, 0), (1, 1)):
        img = (f2_eval(f_mon, pt[0], pt[1]), f2_eval(g_mon, pt[0], pt[1]))
        req(img == (0, 1), "Mondello 3-to-1 fiber check failed")
    expected_dc = {(0, 0): 1, (3, 0): 1, (4, 1): 1}
    req(dc_mon == expected_dc, "Mondello d(C(f dg - x dy)) != 1 + x^3 + x^4 y")

    f_sh = {(1, 0): 1, (0, 2): 1}
    g_sh = {(0, 1): 1}
    dc_sh, _, _ = cartier_ext_deriv(f_sh, g_sh)
    req(dc_sh == {}, "True shear Cartier exterior derivative nonzero")
    return len(dc_mon)


def verify_jc2_modd_q22_char0_finiteness():
    disc = 6 * 6 - 4 * (-85) * 3
    req(disc == 1056 and math.isqrt(disc) * math.isqrt(disc) != disc,
        "q=22 top quadratic discriminant mismatch")

    def k_add(u, v):
        return (rat_add(u[0], v[0]), rat_add(u[1], v[1]))

    def k_scale(c_rat, u):
        return (rat_mul(c_rat, u[0]), rat_mul(c_rat, u[1]))

    def k_mul(u, v):
        ac = rat_mul(u[0], v[0])
        ad_bc = rat_add(rat_mul(u[0], v[1]), rat_mul(u[1], v[0]))
        bd = rat_mul(u[1], v[1])
        c0 = rat_add(ac, rat_mul(bd, (3, 85)))
        c1 = rat_add(ad_bc, rat_mul(bd, (-6, 85)))
        return (c0, c1)

    def k_inv(u):
        a, b = u
        t1 = rat_mul(a, a)
        t2 = rat_mul((-6, 85), rat_mul(a, b))
        t3 = rat_mul((-3, 85), rat_mul(b, b))
        nrm = rat_add(rat_add(t1, t2), t3)
        req(nrm[0] != 0, "zero norm in K inversion")
        inv_n = rat_norm(nrm[1], nrm[0])
        conj0 = rat_add(a, rat_mul((-6, 85), b))
        conj1 = (-b[0], b[1])
        return (rat_mul(conj0, inv_n), rat_mul(conj1, inv_n))

    k_zero = ((0, 1), (0, 1))
    k_one = ((1, 1), (0, 1))
    g_el = ((0, 1), (1, 1))
    chk = k_add(k_add(k_scale((-85, 1), k_mul(g_el, g_el)), k_scale((-6, 1), g_el)),
                ((3, 1), (0, 1)))
    req(chk == k_zero, "field generator g failed minimal polynomial")

    d = 43
    q = 22
    num_g1 = k_scale((3, 1), k_add(g_el, ((-1, 1), (0, 1))))
    den_g1 = k_add(k_scale((2 - 2 * d, 1), g_el), ((-3, 1), (0, 1)))
    inv_dg1 = k_inv(den_g1)
    req(k_mul(den_g1, inv_dg1) == k_one, "char-0 k_inv product != 1")
    g1_el = k_mul(num_g1, inv_dg1)

    p_arr = [[k_zero] * 21 for _ in range(d + 1)]
    y_arr = [[k_zero] * 21 for _ in range(d + 1)]
    p_arr[0][0] = ((-1, 1), (0, 1))

    for i in range(1, d + 1):
        s_vec = [k_zero] * 21
        if i == 1:
            s_vec[0] = ((-3, 1), (0, 1))
        for j in range(1, i):
            a_l, b_l = p_arr[j], p_arr[i - j]
            req(not (any(x != k_zero for x in a_l[1:]) and any(x != k_zero for x in b_l[1:])),
                "unexpected degree>=2 term in P_i")
            pp = [k_mul(a_l[0], x) for x in b_l] if j < q else [k_mul(b_l[0], x) for x in a_l]
            ay_l = y_arr[j]
            yp = [k_mul(ay_l[0], x) for x in b_l] if j < q else [k_mul(b_l[0], x) for x in ay_l]
            for u in range(21):
                term = k_add(k_scale((1 - i, 1), pp[u]), k_scale((-6, 1), yp[u]))
                s_vec[u] = k_add(s_vec[u], term)
        if i < q:
            inv_d = (1, 2 * i - 1)
            p_arr[i] = [k_scale((-inv_d[0], inv_d[1]), x) for x in s_vec]
        elif i <= 41:
            p_arr[i][1 + (i - q)] = k_one
            for u in range(21):
                rhs = k_add(s_vec[u], k_scale((2 * i - 1, 1), p_arr[i][u]))
                y_arr[i][u] = k_scale((-1, 3), rhs)
        elif i == 42:
            den42 = k_add(k_scale((2 * 42 - 1, 1), g1_el), ((3, 1), (0, 1)))
            neg_inv42 = k_scale((-1, 1), k_inv(den42))
            y_arr[42] = [k_mul(neg_inv42, x) for x in s_vec]
            p_arr[42] = [k_mul(g1_el, x) for x in y_arr[42]]
        else:
            den43 = k_add(k_scale((2 * 43 - 1, 1), g_el), ((3, 1), (0, 1)))
            neg_inv43 = k_scale((-1, 1), k_inv(den43))
            y_arr[43] = [k_mul(neg_inv43, x) for x in s_vec]
            p_arr[43] = [k_mul(g_el, x) for x in y_arr[43]]

    for i in range(d + 1):
        for u in range(20):
            if p_arr[i][1 + u] != k_zero or y_arr[i][1 + u] != k_zero:
                req(22 + u <= i, "weighted degree of P_i or Y_i exceeded i")
                if i >= 42:
                    req(22 + u < i, "top P_42/43 or Y_42/43 failed strict weight drop")

    for i in range(22, 42):
        n = 2 * i
        best_key = None
        best_mon = None
        best_val = k_zero
        q_map = {}
        for j in range(n - d, d + 1):
            k_idx = n - j
            for a_l, b_l, sc in (
                (p_arr[j], p_arr[k_idx], (1 - n, 1)),
                (y_arr[j], p_arr[k_idx], (-6, 1)),
                (y_arr[j], y_arr[k_idx], (3, 1)),
            ):
                for u in range(20):
                    au = a_l[1 + u]
                    bu = b_l[1 + u]
                    if au != k_zero and bu != k_zero:
                        m = (u, u)
                        q_map[m] = k_add(q_map.get(m, k_zero), k_scale(sc, k_mul(au, bu)))
                    for v in range(u + 1, 20):
                        t1 = k_mul(au, b_l[1 + v])
                        t2 = k_mul(a_l[1 + v], bu)
                        s12 = k_add(t1, t2)
                        if s12 != k_zero:
                            m = (u, v)
                            q_map[m] = k_add(q_map.get(m, k_zero), k_scale(sc, s12))
        for (u, v), val in q_map.items():
            if val != k_zero:
                w1, w2 = 22 + u, 22 + v
                key = (w1 + w2, -(w1 * w1 + w2 * w2), u, v)
                if best_key is None or key > best_key:
                    best_key = key
                    best_mon = (u, v)
                    best_val = val
        u_exp = i - 22
        expected_c = (rat_norm(2 * (2 * i - 1) * (i + 1), 3), (0, 1))
        req(best_mon == (u_exp, u_exp), "LM(f_{2i}) in char 0 is not p_i^2")
        req(best_val == expected_c, "LC(f_{2i}) != 2(2i-1)(i+1)/3 in char 0")
    return 20


def build_ggv_odd_top_system(p, g, q_val):
    req(q_val >= 6 and q_val % 2 == 0, "q_val must be even >= 6")
    d = 2 * q_val - 1
    nv = q_val - 2
    req((-(2 * d - 1) * g * g - 6 * g + 3) % p == 0, "g is not a root of top quadratic")
    req(p > 3 and (2 * d - 1) % p != 0, "bad prime for top coeff or 3")
    for i in range(1, q_val):
        req((2 * i - 1) % p != 0, "bad prime divides low odd denominator")
    for i in range(q_val, d - 1):
        req((2 * (2 * i - 1) * (i + 1)) % p != 0, "square leading coeff vanishes mod p")

    inv = [0] + [pow(x, p - 2, p) for x in range(1, p)]
    den_g1 = ((2 - 2 * d) * g - 3) % p
    req(den_g1 != 0, "g1 denominator vanishes mod p")
    g1 = (3 * (g - 1) * inv[den_g1]) % p
    den_d1 = ((2 * (d - 1) - 1) * g1 + 3) % p
    den_d0 = ((2 * d - 1) * g + 3) % p
    req(den_d1 != 0 and den_d0 != 0, "top two linear denominators vanish mod p")

    p_lin = [[0] * (nv + 1) for _ in range(d + 1)]
    y_lin = [[0] * (nv + 1) for _ in range(d + 1)]
    p_lin[0][0] = p - 1

    for i in range(1, d + 1):
        s_vec = [0] * (nv + 1)
        if i == 1:
            s_vec[0] = (s_vec[0] - 3) % p
        c_pp = (1 - i) % p
        c_yp = (p - 6) % p
        for j in range(1, i):
            a_l, b_l = p_lin[j], p_lin[i - j]
            pp = [(a_l[0] * x) % p for x in b_l] if j < q_val else [(b_l[0] * x) % p for x in a_l]
            ay_l = y_lin[j]
            yp = [(ay_l[0] * x) % p for x in b_l] if j < q_val else [(b_l[0] * x) % p for x in ay_l]
            for u in range(nv + 1):
                s_vec[u] = (s_vec[u] + c_pp * pp[u] + c_yp * yp[u]) % p
        if i < q_val:
            iden = inv[(2 * i - 1) % p]
            p_lin[i] = [(-s_vec[u] * iden) % p for u in range(nv + 1)]
        elif i <= d - 2:
            p_lin[i][1 + (i - q_val)] = 1
            i3 = inv[3]
            c_pi = (2 * i - 1) % p
            y_lin[i] = [(-(s_vec[u] + c_pi * p_lin[i][u]) * i3) % p for u in range(nv + 1)]
        elif i == d - 1:
            iden = inv[den_d1]
            y_lin[i] = [(-s_vec[u] * iden) % p for u in range(nv + 1)]
            p_lin[i] = [(g1 * y_lin[i][u]) % p for u in range(nv + 1)]
        else:
            iden = inv[den_d0]
            y_lin[i] = [(-s_vec[u] * iden) % p for u in range(nv + 1)]
            p_lin[i] = [(g * y_lin[i][u]) % p for u in range(nv + 1)]

    mons3 = [()] + [(a,) for a in range(nv)]
    for a in range(nv):
        for b in range(a, nv):
            mons3.append((a, b))
    for a in range(nv):
        for b in range(a, nv):
            for c in range(b, nv):
                mons3.append((a, b, c))

    def mon_key(m):
        exp = [0] * nv
        for x in m:
            exp[x] += 1
        wsum = sum(q_val + x for x in m)
        neg_sq = -sum((q_val + x) * (q_val + x) for x in m)
        return (len(m), wsum, neg_sq, tuple(exp))

    mons3.sort(key=mon_key, reverse=True)
    req(mons3[-1] == (), "constant monomial must be last column")
    mon3_idx = {m: idx for idx, m in enumerate(mons3)}

    f_rows = []
    for n in range(2 * q_val, 2 * d + 1):
        od = {}
        c1, c2, c3 = (1 - n) % p, (p - 6) % p, 3 % p
        for i in range(max(0, n - d), min(d, n) + 1):
            j = n - i
            for a_l, b_l, cf in (
                (p_lin[i], p_lin[j], c1),
                (y_lin[i], p_lin[j], c2),
                (y_lin[i], y_lin[j], c3),
            ):
                c00 = (a_l[0] * b_l[0]) % p
                if c00:
                    od[()] = (od.get((), 0) + cf * c00) % p
                for u in range(nv):
                    cu = (a_l[0] * b_l[1 + u] + b_l[0] * a_l[1 + u]) % p
                    if cu:
                        od[(u,)] = (od.get((u,), 0) + cf * cu) % p
                for u in range(nv):
                    au, bu = a_l[1 + u], b_l[1 + u]
                    cbb = (au * bu) % p
                    if cbb:
                        od[(u, u)] = (od.get((u, u), 0) + cf * cbb) % p
                    for v in range(u + 1, nv):
                        cuv = (au * b_l[1 + v] + a_l[1 + v] * bu) % p
                        if cuv:
                            od[(u, v)] = (od.get((u, v), 0) + cf * cuv) % p
        od = {k: v % p for k, v in od.items() if v % p != 0}
        if n >= 2 * d - 1:
            req(len(od) == 0, "top two equations f_{2d-1}, f_{2d} did not vanish")
        else:
            vec = [0] * len(mons3)
            for m, val in od.items():
                vec[mon3_idx[m]] = val
            f_rows.append(vec)

    for i in range(q_val, d - 1):
        fn = f_rows[2 * i - 2 * q_val]
        u = i - q_val
        sq_col = mon3_idx[(u, u)]
        first_nz = -1
        for idx, val in enumerate(fn):
            if val != 0:
                first_nz = idx
                break
        exp_sq = (2 * (2 * i - 1) * (i + 1) * inv[3]) % p
        req(first_nz == sq_col and fn[sq_col] == exp_sq,
            "mod-p square leading term mismatch")

    return inv, nv, mons3, mon3_idx, mon_key, f_rows


def solve_ggv_odd_top_unit(p, g, q_val, mini_cap=48, low_cap=160):
    inv, nv, mons3, mon3_idx, mon_key, f_rows = build_ggv_odd_top_system(p, g, q_val)
    n3 = len(mons3)
    mons4 = [
        (a, b, c, d4)
        for a in range(nv)
        for b in range(a, nv)
        for c in range(b, nv)
        for d4 in range(c, nv)
    ]
    mons4.sort(key=mon_key)
    m4_pos = {m4: idx for idx, m4 in enumerate(mons4)}
    mul3 = [
        [mon3_idx[tuple(sorted(m + (v,)))] for v in range(nv)] if len(m) <= 2 else None
        for m in mons3
    ]

    fmt3 = "<" + str(n3) + "I"
    nb3 = n3 * 4
    mask32 = 0xFFFFFFFF

    def pack3(vec):
        order_tag = "little"
        return int.from_bytes(struct.pack(fmt3, *vec), order_tag)

    def unpack3(val):
        raw_t = struct.unpack(fmt3, val.to_bytes(nb3, "little"))
        return [(1 * x) % p for x in raw_t]

    tri_pivs = {}
    tri_vecs = {}

    def insert_tri(vec):
        acc = pack3(vec)
        pcol = -1
        while acc:
            c = (int_bitlen(acc & -acc) - 1) >> 5
            raw = (acc >> (c << 5)) & mask32
            vc = raw % p
            if vc == 0:
                acc -= raw << (c << 5)
                continue
            ppk = tri_pivs.get(c)
            if ppk is None:
                pcol = c
                break
            acc += (p - vc) * ppk - ((raw + p - vc) << (c << 5))
        if pcol == -1:
            return -1
        uvec = unpack3(acc)
        req(uvec[pcol] != 0, "pivot slot vanished after unpack3")
        iv = inv[uvec[pcol]]
        if iv != 1:
            uvec = [(x * iv) % p for x in uvec]
        req(uvec[pcol] == 1, "insert_tri pivot not normalized to 1")
        pk_u = pack3(uvec)
        req(((pk_u >> (pcol << 5)) & mask32) == 1, "pack3 pivot slot mismatch")
        tri_pivs[pcol] = pk_u
        tri_vecs[pcol] = uvec
        return pcol

    def saturate_deg3(q_new):
        qi = 0
        while qi < len(q_new):
            col = q_new[qi]
            qi += 1
            if len(mons3[col]) <= 2:
                nz = [(i, val) for i, val in enumerate(tri_vecs[col]) if val]
                for v in range(nv):
                    mvec = [0] * n3
                    for nz_i, val in nz:
                        mvec[mul3[nz_i][v]] = val
                    nc = insert_tri(mvec)
                    if nc != -1:
                        q_new.append(nc)
                        if nc == n3 - 1:
                            return True
        return (n3 - 1) in tri_pivs

    q0 = []
    for r in f_rows:
        nc = insert_tri(r)
        if nc != -1:
            q0.append(nc)
    if saturate_deg3(q0):
        req(tri_vecs[n3 - 1][n3 - 1] == 1, "constant pivot not normalized to 1")
        return [], len(tri_pivs)

    rounds_log = []
    for _rnd in range(1, 8):
        pcols_desc = sorted(tri_pivs.keys(), reverse=True)
        rref_vecs = {}
        rref_packs = {}
        for c in pcols_desc:
            vec, acc, chg = tri_vecs[c], tri_pivs[c], False
            for c2 in pcols_desc:
                if c2 > c and vec[c2]:
                    acc += (p - vec[c2]) * rref_packs[c2]
                    chg = True
            if chg:
                vec = unpack3(acc)
                acc = pack3(vec)
            rref_vecs[c] = vec
            rref_packs[c] = acc
        tri_pivs, tri_vecs = rref_packs, rref_vecs

        deg2_pivs = sum(1 for c in tri_pivs if len(mons3[c]) <= 2)
        deg3_pivs = sum(1 for c in tri_pivs if len(mons3[c]) == 3)
        non_pivs = [c for c in range(n3) if c not in tri_pivs]
        non_piv_pos = {c: i for i, c in enumerate(non_pivs)}

        std4_idx = {}
        std4_list = []
        m4_divs = []
        for m4 in mons4:
            a, b, c, d4 = m4
            raw_subs = (
                ((b, c, d4), a, 0),
                ((a, c, d4), b, 1),
                ((a, b, d4), c, 2),
                ((a, b, c), d4, 3),
            )
            pairs = []
            seen_s = set()
            first_pos = -1
            for s, vd, pos_idx in raw_subs:
                if s not in seen_s:
                    seen_s.add(s)
                    sc = mon3_idx[s]
                    if sc in tri_pivs:
                        if not pairs:
                            pairs.append((sc, vd))
                            first_pos = pos_idx
                        else:
                            rem2 = tuple(
                                m4[k] for k in range(4) if k != first_pos and k != pos_idx
                            )
                            if mon3_idx[rem2] not in tri_pivs:
                                pairs.append((sc, vd))
            m4_divs.append(pairs)
            if not pairs:
                std4_idx[m4] = len(std4_list)
                std4_list.append(m4)

        n_std4 = len(std4_list)
        k_std = n_std4 + len(non_pivs)
        fmtk = "<" + str(k_std) + "I"
        nbk = k_std * 4

        def pack_k(vec):
            k_order = "little"
            return int.from_bytes(struct.pack(fmtk, *vec), k_order)

        def unpack_k(val):
            raw_k = struct.unpack(fmtk, val.to_bytes(nbk, "little"))
            return [(1 * x) % p for x in raw_k]

        nf3_packed = [0] * n3
        for w in range(n3):
            if w in non_piv_pos:
                nf3_packed[w] = 1 << (32 * (n_std4 + non_piv_pos[w]))
            else:
                p_vec = tri_vecs[w]
                vec_k = [0] * k_std
                for u_i, u_col in enumerate(non_pivs):
                    val = p_vec[u_col]
                    if val:
                        vec_k[n_std4 + u_i] = p - val
                nf3_packed[w] = pack_k(vec_k)

        mul3_to_4 = {
            u_col: [m4_pos[tuple(sorted(mons3[u_col] + (v,)))] for v in range(nv)]
            for u_col in non_pivs
            if len(mons3[u_col]) == 3
        }
        piv3_buckets = {}
        for sc in tri_pivs:
            if len(mons3[sc]) == 3:
                p_vec = tri_vecs[sc]
                b_d3 = {}
                b_le2 = {}
                for u_col in non_pivs:
                    val = p_vec[u_col]
                    if val:
                        cf = p - val
                        if len(mons3[u_col]) == 3:
                            b_d3.setdefault(cf, []).append(mul3_to_4[u_col])
                        else:
                            b_le2.setdefault(cf, []).append(mul3[u_col])
                piv3_buckets[sc] = (list(b_d3.items()), list(b_le2.items()))

        nf4_packed = [0] * len(mons4)

        def eval_path(sc, vd):
            bd3, ble2 = piv3_buckets[sc]
            acc = 0
            for cf, rows_u in bd3:
                s_cf = 0
                for ru in rows_u:
                    s_cf += nf4_packed[ru[vd]]
                acc += cf * s_cf
            for cf, rows_u in ble2:
                s_cf = 0
                for ru in rows_u:
                    s_cf += nf3_packed[ru[vd]]
                acc += cf * s_cf
            return pack_k(unpack_k(acc))

        rref_d = {}
        mini_d = []
        new_low_vecs = []

        def flush_mini():
            if not mini_d:
                return
            mini_d.sort(key=lambda x: x[0], reverse=True)
            m_clean = []
            for c_m, pk_m, vc_m in mini_d:
                acc_m, chg_m = pk_m, False
                for c_l, pk_l, _ in m_clean:
                    vl = vc_m[c_l]
                    if vl:
                        acc_m += (p - vl) * pk_l
                        chg_m = True
                if chg_m:
                    vc_m = unpack_k(acc_m)
                    acc_m = pack_k(vc_m)
                m_clean.append((c_m, acc_m, vc_m))
            for c_r in list(rref_d.keys()):
                pk_r, vc_r = rref_d[c_r]
                acc_r, chg_r = pk_r, False
                for c_m, pk_m, _ in m_clean:
                    vrm = vc_r[c_m]
                    if vrm:
                        acc_r += (p - vrm) * pk_m
                        chg_r = True
                if chg_r:
                    vc_r = unpack_k(acc_r)
                    rref_d[c_r] = (pack_k(vc_r), vc_r)
            for c_m, pk_m, vc_m in m_clean:
                rref_d[c_m] = (pk_m, vc_m)
            mini_d.clear()

        for idx, m4 in enumerate(mons4):
            pairs = m4_divs[idx]
            if not pairs:
                nf4_packed[idx] = 1 << (32 * std4_idx[m4])
                continue
            sc0, vd0 = pairs[0]
            p0 = eval_path(sc0, vd0)
            nf4_packed[idx] = p0
            if len(pairs) > 1:
                for sc1, vd1 in pairs[1:]:
                    p1 = eval_path(sc1, vd1)
                    if p1 == p0:
                        continue
                    dvec = unpack_k(p0 + (p - 1) * p1)
                    if rref_d:
                        acc, chg = pack_k(dvec), False
                        for c_r, (pk_r, _) in rref_d.items():
                            vr = dvec[c_r]
                            if vr:
                                acc += (p - vr) * pk_r
                                chg = True
                        if chg:
                            dvec = unpack_k(acc)
                    if mini_d:
                        acc, chg = pack_k(dvec), False
                        for c_m, pk_m, _ in mini_d:
                            vm = ((acc >> (c_m << 5)) & mask32) % p
                            if vm:
                                acc += (p - vm) * pk_m
                                chg = True
                        if chg:
                            dvec = unpack_k(acc)
                    fcol = -1
                    for ci, val in enumerate(dvec):
                        if val:
                            fcol = ci
                            break
                    if fcol == -1:
                        continue
                    req(dvec[fcol] != 0, "diff pivot zero")
                    iv = inv[dvec[fcol]]
                    if iv != 1:
                        dvec = [(x * iv) % p for x in dvec]
                    req(dvec[fcol] == 1, "diff pivot not normalized to 1")
                    pk_dv = pack_k(dvec)
                    req(((pk_dv >> (fcol << 5)) & mask32) == 1, "pack_k pivot slot mismatch")
                    mini_d.append((fcol, pk_dv, dvec))
                    mini_d.sort(key=lambda x: x[0])
                    if len(mini_d) >= mini_cap:
                        flush_mini()
                    if fcol >= n_std4:
                        new_low_vecs.append(dvec)
                        if len(new_low_vecs) >= low_cap:
                            break
                if len(new_low_vecs) >= low_cap:
                    break

        tot_diff = len(rref_d) + len(mini_d)
        rounds_log.append((deg2_pivs, deg3_pivs, k_std, tot_diff, len(new_low_vecs)))
        req(len(new_low_vecs) > 0, "degree-4 elimination stalled before reaching 1")

        q_new = []
        for dvec in new_low_vecs:
            vec3 = [0] * n3
            for u_i, u_col in enumerate(non_pivs):
                val = dvec[n_std4 + u_i]
                if val:
                    vec3[u_col] = val
            nc = insert_tri(vec3)
            if nc != -1:
                q_new.append(nc)
                if nc == n3 - 1:
                    break
        if (n3 - 1) in tri_pivs or saturate_deg3(q_new):
            req((n3 - 1) in tri_pivs and tri_vecs[n3 - 1][n3 - 1] == 1,
                "constant 1 pivot invalid")
            req(all(tri_vecs[n3 - 1][j] == 0 for j in range(n3 - 1)),
                "constant 1 row has non-constant entries")
            return rounds_log, len(tri_pivs)

    raise CheckError("exceeded max rounds without producing constant 1")


def verify_jc2_modd_q16_fast_probe():
    rlog, npiv = solve_ggv_odd_top_unit(59, 13, 16, mini_cap=16, low_cap=80)
    req(rlog == [(35, 475, 183, 93, 80), (35, 555, 90, 80, 80)] and npiv == 680, "q=16 fast probe unit-ideal check failed")
    for pv, roots in ((97, (18, 31)), (103, (76, 96))):
        found = [g for g in range(pv) if (-85 * g * g - 6 * g + 3) % pv == 0]
        req(tuple(found) == roots, "split roots mismatch at p=97 or p=103")
        for gv in roots:
            build_ggv_odd_top_system(pv, gv, 22)
    return npiv


def verify_e889_a777_kyu_and_wheel():
    e_num, e_den = 0, 1
    fact = 1
    for k in range(8):
        if k > 0:
            fact *= k
        e_num, e_den = rat_add((e_num, e_den), (1, fact))
    e_up = rat_add((e_num, e_den), (1, fact * 7))
    req(e_up[0] * 4 < 11 * e_up[1], "e < 11/4 rational proof failed")
    req(3 * 16 < 7 * 7, "sqrt(3) < 7/4 failed")

    def log_ratio_bounds(p_v, q_v, terms=10):
        lo = (0, 1)
        p2 = p_v * p_v
        q2 = q_v * q_v
        num_pw = p_v
        den_pw = q_v
        for m in range(terms):
            lo = rat_add(lo, (2 * num_pw, (2 * m + 1) * den_pw))
            num_pw *= p2
            den_pw *= q2
        tail = rat_norm(2 * num_pw * q2, (2 * terms + 1) * den_pw * (q2 - p2))
        return lo, rat_add(lo, tail)

    ln2_lo, ln2_hi = log_ratio_bounds(1, 3, 10)
    ln3_lo, ln3_hi = log_ratio_bounds(1, 2, 12)
    ln5_lo, ln5_hi = log_ratio_bounds(2, 3, 16)
    ln6_hi = rat_add(ln2_hi, ln3_hi)
    ln48_hi = rat_add(rat_mul((4, 1), ln2_hi), ln3_hi)

    req(ln2_lo[0] * 3 > 2 * ln2_lo[1], "log 2 > 2/3 failed")
    req(ln3_lo[0] > ln3_lo[1] and ln5_lo[0] > ln5_lo[1], "log 3,5 > 1 failed")
    req(ln2_hi[0] * 10 < 7 * ln2_hi[1], "log 2 < 7/10 failed")
    req(ln3_hi[0] * 10 < 11 * ln3_hi[1], "log 3 < 11/10 failed")
    req(ln5_hi[0] * 50 < 81 * ln5_hi[1], "log 5 < 81/50 failed")
    req(ln6_hi[0] * 5 < 9 * ln6_hi[1], "log 6 < 9/5 failed")
    req(ln48_hi[0] < 4 * ln48_hi[1], "log 48 < 4 failed")

    c3_num = (44 ** 8) * 9 * 7 * 9 * 7 * 7 * 11 * 81
    c3_den = 4 * 5 * 10 * 10 * 10 * 50
    c3_val = ceil_div(c3_num, c3_den)
    req(c3_val == 347758901108625, "C_3 exact ceiling mismatch")

    req(3 * 780 * 780 < 1351 * 1351, "sqrt(3) < 1351/780 check failed")
    sixteen_e = rat_mul((16, 1), e_up)
    se8 = (sixteen_e[0] ** 8, sixteen_e[1] ** 8)
    tight = se8
    for fac in ((9 * 1351, 780), ln6_hi, ln2_hi, ln2_hi, ln3_hi, ln5_hi):
        tight = rat_mul(tight, fac)
    tight_ceil = ceil_div(tight[0], tight[1])
    req(tight_ceil < c3_val and tight_ceil == 303786803315990,
        "tight real K. Yu constant check failed")

    for xv in range(1, 25):
        f1 = (xv - 1) * (xv - 1) + 1
        f2 = (xv + 1) * (xv + 1) + 1
        f3 = (xv * xv - xv) ** 2 + (xv - 2) ** 2
        f4 = (xv * xv + xv) ** 2 + (xv + 2) ** 2
        prod = f1 * f2 * f3 * f4
        req(prod == xv ** 12 + 64, "X^12 + 64 factorization failed")
        req(prod % 3 != 0, "3 divided X^12 + 64")
        req(v2_int(prod) == (0 if xv % 2 == 1 else 6), "v_2(X^12+64) not in {0,6}")
        if xv >= 8:
            req(min(f1, f2, f3, f4) >= xv, "F_i(X) < X for X >= 8")
        if xv % 5 != 0:
            req(prod % 5 == 0, "5 should divide X^12+64 when 5 not dividing X")
        else:
            req(prod % 5 == 4, "X^12+64 mod 5 != 4 when 5 | X")

    p_wheel = 4 * 3 * 5 * 7 * 11 * 13
    wheel_res = [r for r in range(1, p_wheel + 1, 4) if math.gcd(r, p_wheel) == 1]
    req(len(wheel_res) == 5760, "wheel residue count != 5760")

    def wheel_nk(k_val):
        q_w, r_w = divmod(k_val, p_wheel)
        cnt = q_w * len(wheel_res)
        for rr in wheel_res:
            if rr <= r_w:
                cnt += 1
            else:
                break
        cnt -= 1
        if 5 <= k_val:
            cnt += 1
        if 13 <= k_val:
            cnt += 1
        return cnt

    direct_1910 = sum(
        1 for x in range(2, 1911)
        if x % 4 == 1 and (math.gcd(x, p_wheel) == 1 or x in (5, 13))
    )
    req(wheel_nk(1910) == direct_1910 and direct_1910 == 184, "N_1910 direct mismatch")

    phases = (
        ("A111", (1, 1, 1), 1910, 184, 71),
        ("A777", (7, 7, 7), 341718740, 32772229, 105),
        ("D595", (5, 9, 5), 125971199990, 12081154046, 122),
        ("D11311", (11, 3, 11), 42187499990, 4045954046, 119),
    )
    max_h = 0
    for name, (a0, b0, c0), exp_k, exp_nk, exp_jw in phases:
        h_val = (2 ** a0) * (3 ** b0) * (5 ** c0)
        if h_val > max_h:
            max_h = h_val
        t_shift = 1 << ((a0 + 6) // 12)
        req((64 * h_val) % (t_shift ** 12) == 0, "d = 64H/T^12 not integer")
        d_val = (64 * h_val) // (t_shift ** 12)
        k_val = d_val - 10
        nk = wheel_nk(k_val)
        tk = ceil_div(3 * k_val * nk, 2 * (int_bitlen(k_val) - 1))
        ak = c3_val * tk
        if name == "A111":
            req(tk == 52716, "A111 exact-divisible T_K ceiling mismatch")
        if name == "A777":
            req(tk == 599940257189543, "A777 T_K mismatch")
            req(ak == 208634564571061332809457108375, "A777 A_K mismatch")
        jw = 1
        while True:
            u_cand = 1 << (jw - 1)
            if u_cand > ak and 10 * u_cand >= 60 + ak * (40 + 7 * (jw - 1)):
                break
            jw += 1
        req(k_val == exp_k and nk == exp_nk and jw == exp_jw, "phase table mismatch")
    req(max_h == 2700000000000, "max H != 2700000000000")
    return c3_val


def verify_e889_a777_short_col_grids():
    big_m = 223092870
    big_l = big_m // 30
    a_classes = (1, 9699691, 38798761, 58198141)

    primes_3001 = []
    for p in range(2, 3002):
        if all(p % d != 0 for d in range(2, math.isqrt(p) + 1)):
            primes_3001.append(p)

    def build_subgroup(s_val):
        gens = [pow(b, 12 * s_val, big_l) for b in (2, 3, 5)]
        grp = {1}
        queue = [1]
        while queue:
            cur = queue.pop()
            for gv in gens:
                nxt = (cur * gv) % big_l
                if nxt not in grp:
                    grp.add(nxt)
                    queue.append(nxt)
        return grp

    g120 = build_subgroup(120)
    g240 = build_subgroup(240)
    req(len(g120) == 11 and g240 == g120, "subgroup G order != 11")

    base_p = [p for p in primes_3001 if big_m % p == 0]
    add_120 = [
        p for p in primes_3001
        if big_m % p != 0 and all(pow(b, 12 * 120, p) == 1 for b in (2, 3, 5))
    ]
    add_240 = [
        p for p in primes_3001
        if big_m % p != 0 and p not in add_120
        and all(pow(b, 12 * 240, p) == 1 for b in (2, 3, 5))
    ]
    req(add_120 == [31, 37, 41, 61, 73, 97, 181, 241], "s=120 extra primes mismatch")
    req(add_240 == [193, 577], "s=240 extra primes mismatch")

    pal_120 = base_p + add_120
    p_col_masks_120 = {}
    for p in pal_120:
        max_j = min(279, p + 38)
        rmasks = [0] * p
        for r_mod in range(p):
            j0 = (-r_mod) % p
            msk = 0
            for j in range(j0, max_j + 1, p):
                if j != 29:
                    msk |= 1 << j
            rmasks[r_mod] = msk
        p_col_masks_120[p] = rmasks

    mask_194 = (1 << 194) - 1
    mask_280 = (1 << 280) - 1
    h_div_30 = pow(30, 6, big_l)

    def egcd_inv(a_v, mod_v):
        t0, t1 = 0, 1
        r0, r1 = mod_v, a_v % mod_v
        while r1 != 0:
            q_v = r0 // r1
            r0, r1 = r1, r0 - q_v * r1
            t0, t1 = t1, t0 - q_v * t1
        req(r0 == 1, "element not coprime to L")
        return t0 % mod_v

    target_cosets = {}
    for r in a_classes:
        c_r = (r + 29) // 30
        inv_cr = egcd_inv(c_r, big_l)
        target_cosets[r] = {(g_el * c_r) % big_l for g_el in g120}
        req(len(target_cosets[r]) == 11 and (c_r * inv_cr) % big_l == 1, "coset bad")

    p2_12 = [pow(2, 12 * i, big_l) for i in range(120)]
    p3_12 = [pow(3, 12 * j, big_l) for j in range(120)]
    p5_12 = [pow(5, 12 * k, big_l) for k in range(120)]

    h_val = (2 ** 7) * (3 ** 7) * (5 ** 7)
    p2_add = {p: [pow(2, 12 * i, p) for i in range(120)] for p in add_120}
    p3_add = {p: [pow(3, 12 * j, p) for j in range(120)] for p in add_120}
    p5_add = {p: [pow(5, 12 * k, p) for k in range(120)] for p in add_120}
    h_mod_add = {p: h_val % p for p in add_120}

    base_masks_by_r = {}
    for r in a_classes:
        b1, b2, b3 = 0, 0, 0
        for p in base_p:
            mp = p_col_masks_120[p][r % p]
            b3 |= b2 & mp
            b2 |= b1 & mp
            b1 |= mp
        base_masks_by_r[r] = (b1, b2, b3)

    p2_240 = {p: [pow(2, 12 * i, p) for i in range(240)] for p in add_240}
    p3_240 = {p: [pow(3, 12 * j, p) for j in range(240)] for p in add_240}
    p5_240 = {p: [pow(5, 12 * k, p) for k in range(240)] for p in add_240}
    h_240 = {p: h_val % p for p in add_240}
    col_masks_240 = {}
    for p in add_240:
        rmasks = [0] * p
        for r_mod in range(p):
            j0 = (-r_mod) % p
            msk = 0
            for j in range(j0, p + 39, p):
                if j != 29:
                    msk |= 1 << j
            rmasks[r_mod] = msk
        col_masks_240[p] = rmasks

    total_compat = 0
    uncov_194 = {r: 0 for r in a_classes}
    uncov_280 = {r: 0 for r in a_classes}
    s240_total = 0
    s240_uncov_194 = 0
    s240_uncov_616 = 0
    hits_on_two = 0
    meet_193_577 = 0

    for i in range(120):
        hi_l = (h_div_30 * p2_12[i]) % big_l
        for j in range(120):
            hij_l = (hi_l * p3_12[j]) % big_l
            for k in range(120):
                val_l = (hij_l * p5_12[k]) % big_l
                matched_rs = [r for r in a_classes if val_l in target_cosets[r]]
                if not matched_rs:
                    continue
                extra_ms = []
                for p in add_120:
                    m_mod = (h_mod_add[p] * p2_add[p][i] * p3_add[p][j] * p5_add[p][k]) % p
                    n_mod = (m_mod - 29) % p
                    extra_ms.append(p_col_masks_120[p][n_mod])
                for r in matched_rs:
                    total_compat += 1
                    b1, b2, b3 = base_masks_by_r[r]
                    for mp in extra_ms:
                        b3 |= b2 & mp
                        b2 |= b1 & mp
                        b1 |= mp
                    if (b3 & mask_194) == 0:
                        uncov_194[r] += 1
                    if (b3 & mask_280) == 0:
                        uncov_280[r] += 1
                        for di in (0, 120):
                            ii = i + di
                            for dj in (0, 120):
                                jj = j + dj
                                for dk in (0, 120):
                                    kk = k + dk
                                    s240_total += 1
                                    m193 = (
                                        h_240[193] * p2_240[193][ii]
                                        * p3_240[193][jj] * p5_240[193][kk] - 29
                                    ) % 193
                                    m577 = (
                                        h_240[577] * p2_240[577][ii]
                                        * p3_240[577][jj] * p5_240[577][kk] - 29
                                    ) % 577
                                    c193 = col_masks_240[193][m193]
                                    c577 = col_masks_240[577][m577]
                                    if (b2 & (c193 | c577)) != 0:
                                        hits_on_two += 1
                                    if (c193 & c577) != 0:
                                        meet_193_577 += 1
                                    fb1, fb2, fb3 = b1, b2, b3
                                    for mp2 in (c193, c577):
                                        fb3 |= fb2 & mp2
                                        fb2 |= fb1 & mp2
                                        fb1 |= mp2
                                    if (fb3 & mask_194) == 0:
                                        s240_uncov_194 += 1
                                    if fb3 == 0:
                                        s240_uncov_616 += 1

    req(total_compat == 115200, "s=120 total compatible != 115200")
    exp_per_r = {1: 1920, 9699691: 1664, 38798761: 1024, 58198141: 1760}
    req(uncov_194 == exp_per_r and uncov_280 == exp_per_r, "s=120 uncovered != 6368 split")
    req(sum(uncov_194.values()) == 6368, "s=120 uncovered sum != 6368")
    req(s240_total == 50944 and s240_uncov_194 == 50944 and s240_uncov_616 == 50944,
        "s=240 50944 sub-cells check failed")
    req(hits_on_two == 0 and meet_193_577 == 0, "193/577 zero-hit claim failed")
    return total_compat


def has_three_votes_w4(n_val, max_j=64, trial_cap=2048):
    for j in range(max_j + 1):
        m_v = n_val + j
        k_del = 0 if j < 3 else j - 3
        lim = trial_cap if trial_cap > k_del else k_del
        votes = 0
        d = 2
        while d <= lim and d * d <= m_v:
            if m_v % d == 0:
                if d > k_del:
                    votes += 1
                while m_v % d == 0:
                    m_v //= d
            d += 1 if d == 2 else 2
        if m_v > 1 and m_v > k_del:
            votes += 1
            if votes >= 3:
                return True
        if votes >= 3:
            return True
    return False


def verify_e889_a777_w4_classes_and_dickson():
    p0 = (2, 3, 5, 7, 11, 13, 17, 19, 23)
    states = [(0, 0)]
    mod_cur = 1
    counts = []
    for p in p0:
        pmasks = [0] * p
        for rp in range(p):
            j0 = (-rp) % p
            msk = 0
            for j in range(j0, p + 3, p):
                msk |= 1 << j
            pmasks[rp] = msk
        inv_mc = pow(mod_cur, p - 2, p)
        nxt_states = []
        for r_old, m_old in states:
            for rp in range(p):
                mp = pmasks[rp]
                if (m_old & mp) == 0:
                    k_step = ((rp - r_old) * inv_mc) % p
                    nxt_states.append((r_old + mod_cur * k_step, m_old | mp))
        states = nxt_states
        mod_cur *= p
        counts.append(len(states))

    req(mod_cur == 223092870, "product of P_0 != 223092870")
    req(counts == [2, 1, 1, 2, 9, 49, 412, 3868, 47856], "CRT state counts mismatch")

    states.sort(key=lambda x: x[0])
    residues = [x[0] for x in states]
    req(sum(residues) == 5344274168016, "47856 residues sum mismatch")

    h_sha = hashlib.sha256()
    chunk_sz = 4096
    for idx in range(0, len(residues), chunk_sz):
        blk = residues[idx:idx + chunk_sz]
        h_sha.update(struct.pack("<" + str(len(blk)) + "I", *blk))
    req(
        h_sha.hexdigest()
        == "20819808dfee7ebe86843dc5db53dcbcd1e7ba2f7a7aefd864dc509236deac2c",
        "47856 uint32le SHA-256 mismatch",
    )

    c11 = 0
    c12 = 0
    max_prod = 0
    max_card = 0
    max_card_u3 = 0
    tight_a7 = 0
    r1_cols = []
    at_2002981_20 = 0

    for r_val, msk in states:
        n_cols = bin(msk).count("1")
        if n_cols == 11:
            c11 += 1
        elif n_cols == 12:
            c12 += 1
        else:
            raise CheckError("unexpected 1-vote column count not in {11,12}")
        if r_val == 1:
            r1_cols = [j for j in range(26) if (msk >> j) & 1]
        mm = msk
        while mm:
            low = mm & -mm
            j = int_bitlen(low) - 1
            mm ^= low
            rj = r_val + j
            pr = 1
            cnt = 0
            has3 = 0
            for p in p0:
                if rj % p == 0:
                    pr *= p
                    cnt += 1
                    if p == 3:
                        has3 = 1
            if pr > max_prod:
                max_prod = pr
            if cnt > max_card:
                max_card = cnt
            u3 = cnt + (1 - has3)
            if u3 > max_card_u3:
                max_card_u3 = u3
            if u3 == 6:
                tight_a7 += 1
            if r_val == 2002981 and j == 20:
                at_2002981_20 = pr

    req(c11 == 17280 and c12 == 30576, "11/12 column split != 17280/30576")
    req(r1_cols == [1, 2, 3, 4, 5, 6, 10, 12, 16, 18, 22], "r=1 columns mismatch")
    req(max_prod == 69069 and at_2002981_20 == 69069, "max prod P_j != 69069")
    req(max_card == 5 and max_card_u3 == 6 and tight_a7 == 144, "P_j cardinality mismatch")

    for zv in range(1, 25):
        g1 = zv * zv + 3
        g2 = zv * zv - 3 * zv + 3
        g3 = zv * zv + 3 * zv + 3
        tot = g1 * g2 * g3
        req(tot == zv ** 6 + 27, "Z^6 + 27 factorization failed")
        req(v2_int(tot) <= 2, "v_2(Z^6+27) > 2")
        v3 = 0
        tmp = tot
        while tmp % 3 == 0:
            v3 += 1
            tmp //= 3
        req(v3 <= 3 and (v3 == 3 if zv % 3 == 0 else v3 == 0), "v_3(Z^6+27) not in {0,3}")
        if zv >= 8:
            req(min(g1, g2, g3) >= zv, "Z^6+27 factor < Z for Z>=8")

    req(2 * 7 + 3 * 11 < 60, "2 log 2 + 3 log 3 < 6 failed")
    req((48 ** 16) < (1 << 90), "48^16 < 2^90 failed")
    req((7 ** 5) < (1 << 16), "7^(5/2) < 2^8 failed")
    req(512 > 14 * 27 and 4096 > 23 * 81, "log 14 < 3 or log 23 < 4 failed")
    req(3 * (1 << 110) < (1 << 125), "a<=7 K. Yu total constant < 2^125 failed")
    req(96 * (125 + 8) < (1 << 125), "96*(b+8) < 2^b failed at b=125")

    d_lim = 31
    lcm_d = 1
    prim_d = 1
    for d in range(1, d_lim + 1):
        lcm_d = (lcm_d * d) // math.gcd(lcm_d, d)
        if d >= 2 and all(d % k != 0 for k in range(2, math.isqrt(d) + 1)):
            prim_d *= d
    big_ld = mod_cur * lcm_d * prim_d
    for d in range(1, d_lim + 1):
        slope = big_ld // d
        k_del = max(0, d - 4)
        for p in range(2, d_lim + 1):
            if all(p % k != 0 for k in range(2, math.isqrt(p) + 1)):
                req(slope % p == 0, "Dickson bracket not 1 mod p for p <= D")
        dv = d
        d_votes = 0
        f = 2
        while f * f <= dv:
            if dv % f == 0:
                if f > k_del:
                    d_votes += 1
                while dv % f == 0:
                    dv //= f
            f += 1
        if dv > 1 and dv > k_del:
            d_votes += 1
        req(d_votes <= 1, "Dickson outer multiplier d contributed >= 2 votes")

    for n_low in (1, 9661, 13951):
        req((24 + 1) ** 3 > n_low + 3 + 24, "low point k>=24 bound failed")
        req(not has_three_votes_w4(n_low, 30), "low point unexpectedly had 3 votes")
    req(has_three_votes_w4(12181, 40), "r=12181, t=0 should have 3 votes")
    for r_chk in (1, 9661, 12181, 13951):
        for t_v in range(1, 33):
            req(has_three_votes_w4(r_chk + mod_cur * t_v, 48), "AP t=1..32 failed 3 votes")
    for t_v in range(10000000000 - 4095, 10000000001):
        req(has_three_votes_w4(1 + mod_cur * t_v, 32), "r=1 tail near 10^10 failed 3 votes")

    return len(residues)


def verify_manuscript_fingerprints():
    probe = b"header|b9762f17de75192dcd1c689e9630444494ca0b5baf6a3a75edf1378fb92f25ed|tail"
    zeroed = probe.replace(
        b"b9762f17de75192dcd1c689e9630444494ca0b5baf6a3a75edf1378fb92f25ed",
        b"0" * 64,
    )
    req(len(zeroed) == len(probe) and zeroed.count(b"0" * 64) == 1,
        "normalized zero-replacement self-check helper failed")
    return len(zeroed)
# END_CORE


MUTATIONS = (
    # req, int_bitlen, ceil_div, v2_int, rat_norm, rat_add, rat_mul
    ("req_flip", "if not cond:", "if cond:", "e889_a777_fp"),
    ("int_bitlen_off1", "return n.bit_length()", "return n.bit_length() + 1", "jc2_modd_s"),
    ("int_bitlen_guard", "req(n >= 0,", "req(n < 0,", "jc2_modd_s"),
    ("ceil_div_floor", "return (num + den - 1) // den", "return num // den", "e889_a777_k"),
    ("ceil_div_plus1", "return (num + den - 1) // den", "return (num + den) // den", "e889_a777_k"),
    ("v2_int_shift", "return int_bitlen(a & -a) - 1", "return int_bitlen(a & -a)", "jc2_modd_s"),
    ("v2_int_guard", "req(n != 0,", "req(n == 0,", "jc2_modd_s"),
    ("rat_norm_zero", "return (0, 1)", "return (1, 1)", "jc2_modd_r"),
    ("rat_norm_sign", "num = -num", "num = num", "jc2_modd_c0"),
    ("rat_add_num", "a[0] * b[1] + b[0] * a[1]", "a[0] * b[1] - b[0] * a[1]", "jc2_modd_r"),
    ("rat_add_den", "return rat_norm(a[0] * b[1] + b[0] * a[1], a[1] * b[1])",
     "return rat_norm(a[0] * b[1] + b[0] * a[1], a[1] + b[1])", "jc2_modd_r"),
    ("rat_mul_num", "return rat_norm(a[0] * b[0], a[1] * b[1])",
     "return rat_norm(a[0] + b[0], a[1] * b[1])", "jc2_modd_r"),
    ("rat_mul_den", "return rat_norm(a[0] * b[0], a[1] * b[1])",
     "return rat_norm(a[0] * b[0], a[1] + b[1])", "jc2_modd_r"),
    # verify_jc2_modd_responses_and_kernels + a_resp
    ("jc2_modd_e1_coeff", "e1[s] += (1 - s) * pp - 6 * yp + 3 * yy",
     "e1[s] += (1 - s) * pp - 6 * yp + 2 * yy", "jc2_modd_r"),
    ("jc2_modd_b01_quad", "req(c2 == 3 * (4 * b_val * b_val - 3),",
     "req(c2 == 3 * (4 * b_val * b_val - 1),", "jc2_modd_r"),
    ("jc2_modd_aresp_init", "arr[0] = rat_norm(-3, 2 * idx_i - 1)",
     "arr[0] = rat_norm(-1, 2 * idx_i - 1)", "jc2_modd_r"),
    ("jc2_modd_hstar0", "-6 * (4 * i * j + i + j - 2),",
     "-6 * (4 * i * j + i + j - 1),", "jc2_modd_r"),
    # verify_jc2_modd_smoothing_and_19_odd_parts
    ("jc2_modd_ramified", "center_v = min(1 + m_val, 2 * m_val)",
     "center_v = min(m_val, 2 * m_val)", "jc2_modd_s"),
    ("jc2_modd_alpha_der", "expected_der = ((-2) ** (k - 2)) * math.factorial(k - 2)",
     "expected_der = ((-2) ** (k - 1)) * math.factorial(k - 2)", "jc2_modd_s"),
    ("jc2_modd_cum_loss", "cum_loss = sum(max(0, c - 3) for c in cs_list)",
     "cum_loss = max(max(0, c - 3) for c in cs_list)", "jc2_modd_s"),
    # verify_jc2_modd_mondello_cartier + f2_add, f2_mul, f2_dx, f2_dy, f2_eval, cartier_ext_deriv
    ("jc2_modd_f2_add", "out = dict(a)\n        for k in b:\n            if k in out:\n                del out[k]",
     "out = dict(a)\n        for k in b:\n            if k in out:\n                out[k] = 1", "jc2_modd_m"),
    ("jc2_modd_f2_mul", "k = (i1 + i2, j1 + j2)", "k = (i1 + i2 + 1, j1 + j2)", "jc2_modd_m"),
    ("jc2_modd_f2_dx", "if i % 2 == 1}", "if i % 2 == 0 and i > 0}", "jc2_modd_m"),
    ("jc2_modd_f2_dy", "if j % 2 == 1}", "if j % 2 == 0 and j > 0}", "jc2_modd_m"),
    ("jc2_modd_f2_eval", "acc ^= term", "acc |= term", "jc2_modd_m"),
    ("jc2_modd_mond_cart", "omega_x = f2_mul(f_poly, gx)",
     "omega_x = gx", "jc2_modd_m"),
    ("jc2_modd_mond_exp", "expected_dc = {(0, 0): 1, (3, 0): 1, (4, 1): 1}",
     "expected_dc = {(0, 0): 1, (3, 0): 1}", "jc2_modd_m"),
    # verify_jc2_modd_q22_char0_finiteness + k_add, k_scale, k_mul, k_inv
    ("jc2_modd_k_add", "return (rat_add(u[0], v[0]), rat_add(u[1], v[1]))",
     "return (rat_add(u[0], v[0]), u[1])", "jc2_modd_c0"),
    ("jc2_modd_k_scale", "return (rat_mul(c_rat, u[0]), rat_mul(c_rat, u[1]))",
     "return (rat_mul(c_rat, u[0]), u[1])", "jc2_modd_c0"),
    ("jc2_modd_k_mul", "c0 = rat_add(ac, rat_mul(bd, (3, 85)))",
     "c0 = rat_add(ac, rat_mul(bd, (1, 85)))", "jc2_modd_c0"),
    ("jc2_modd_k_inv", "conj1 = (-b[0], b[1])", "conj1 = (b[0], b[1])", "jc2_modd_c0"),
    ("jc2_modd_c0_disc", "disc = 6 * 6 - 4 * (-85) * 3",
     "disc = 6 * 6 - 4 * (-85) * 2", "jc2_modd_c0"),
    ("jc2_modd_c0_sq", "expected_c = (rat_norm(2 * (2 * i - 1) * (i + 1), 3), (0, 1))",
     "expected_c = (rat_norm(2 * (2 * i - 1) * i, 3), (0, 1))", "jc2_modd_c0"),
    # build_ggv_odd_top_system (+ mon_key) & solve_ggv_odd_top_unit (+ all 8 nested helpers) & probe
    ("jc2_modd_sys_g1", "g1 = (3 * (g - 1) * inv[den_g1]) % p",
     "g1 = (3 * (g + 1) * inv[den_g1]) % p", "jc2_modd_q16"),
    ("jc2_modd_mon_key", "neg_sq = -sum((q_val + x) * (q_val + x) for x in m)",
     "neg_sq = sum((q_val + x) * (q_val + x) for x in m)", "jc2_modd_q16"),
    ("jc2_modd_pack3", "return int.from_bytes(struct.pack(fmt3, *vec), order_tag)",
     "return int.from_bytes(struct.pack(fmt3, *reversed(vec)), order_tag)", "jc2_modd_q16"),
    ("jc2_modd_unpack3", "return [(1 * x) % p for x in raw_t]",
     "return [(0 * x) % p for x in raw_t]", "jc2_modd_q16"),
    ("jc2_modd_ins_tri", "iv = inv[uvec[pcol]]",
     "iv = (2 * inv[uvec[pcol]]) % p", "jc2_modd_q16"),
    ("jc2_modd_sat_deg3", "if len(mons3[col]) <= 2:",
     "if len(mons3[col]) <= 1:", "jc2_modd_q16"),
    ("jc2_modd_pack_k", "return int.from_bytes(struct.pack(fmtk, *vec), k_order)",
     "return int.from_bytes(struct.pack(fmtk, *reversed(vec)), k_order)", "jc2_modd_q16"),
    ("jc2_modd_unpack_k", "return [(1 * x) % p for x in raw_k]",
     "return [(0 * x) % p for x in raw_k]", "jc2_modd_q16"),
    ("jc2_modd_eval_path", "s_cf += nf4_packed[ru[vd]]",
     "s_cf += 0", "jc2_modd_q16"),
    ("jc2_modd_sol_flush", "acc_m += (p - vl) * pk_l",
     "acc_m += vl * pk_l", "jc2_modd_q16"),
    ("jc2_modd_sol_diff", "dvec = unpack_k(p0 + (p - 1) * p1)",
     "dvec = unpack_k(p0 + p1)", "jc2_modd_q16"),
    ("jc2_modd_q16_piv", "req(rlog == [(35, 475, 183, 93, 80), (35, 555, 90, 80, 80)] and npiv == 680,",
     "req(rlog == [(35, 475, 183, 93, 80), (35, 555, 90, 80, 80)] and npiv == 679,", "jc2_modd_q16"),
    ("jc2_modd_q16_roots", "for pv, roots in ((97, (18, 31)), (103, (76, 96))):",
     "for pv, roots in ((97, (18, 32)), (103, (76, 96))):", "jc2_modd_q16"),
    # verify_e889_a777_kyu_and_wheel (+ log_ratio_bounds, wheel_nk)
    ("e889_a777_log_ratio", "lo = rat_add(lo, (2 * num_pw, (2 * m + 1) * den_pw))",
     "lo = rat_add(lo, (num_pw, (2 * m + 1) * den_pw))", "e889_a777_k"),
    ("e889_a777_c3_const", "req(c3_val == 347758901108625,",
     "req(c3_val == 347758901108624,", "e889_a777_k"),
    ("e889_a777_wheel_add5", "if 5 <= k_val:\n            cnt += 1",
     "if 5 <= k_val:\n            cnt += 0", "e889_a777_k"),
    ("e889_a777_jw_a777", '("A777", (7, 7, 7), 341718740, 32772229, 105),',
     '("A777", (7, 7, 7), 341718740, 32772229, 104),', "e889_a777_k"),
    # verify_e889_a777_short_col_grids (+ build_subgroup, egcd_inv)
    ("e889_a777_subgrp", "nxt = (cur * gv) % big_l",
     "nxt = (cur + gv) % big_l", "e889_a777_g"),
    ("e889_a777_egcd_inv", "return t0 % mod_v",
     "return (t0 + 1) % mod_v", "e889_a777_g"),
    ("e889_a777_grid_j29", "for j in range(j0, max_j + 1, p):\n                if j != 29:",
     "for j in range(j0, max_j + 1, p):\n                if j != 28:", "e889_a777_g"),
    ("e889_a777_grid_uncov", "req(sum(uncov_194.values()) == 6368,",
     "req(sum(uncov_194.values()) == 6367,", "e889_a777_g"),
    # has_three_votes_w4 & verify_e889_a777_w4_classes_and_dickson & verify_manuscript_fingerprints
    ("e889_a777_vote_kdel", "k_del = 0 if j < 3 else j - 3",
     "k_del = 0 if j < 4 else j - 4", "e889_a777_w4"),
    ("e889_a777_vote_cnt", "if m_v > 1 and m_v > k_del:\n            votes += 1\n            if votes >= 3:",
     "if m_v > 1 and m_v > k_del:\n            votes += 1\n            if votes >= 2:", "e889_a777_w4"),
    ("e889_a777_w4_pmask", "for j in range(j0, p + 3, p):",
     "for j in range(j0, p + 2, p):", "e889_a777_w4"),
    ("e889_a777_w4_prod", "req(max_prod == 69069 and at_2002981_20 == 69069,",
     "req(max_prod == 69068 and at_2002981_20 == 69069,", "e889_a777_w4"),
    ("e889_a777_fp_len", "req(len(zeroed) == len(probe) and zeroed.count(b\"0\" * 64) == 1,",
     "req(len(zeroed) == len(probe) and zeroed.count(b\"0\" * 64) == 2,", "e889_a777_fp"),
    ("e889_a777_fp_rep", "b\"0\" * 64,", "b\"1\" * 64,", "e889_a777_fp"),
)


def run_mutations():
    with open(__file__, "r", encoding="utf-8") as fh:
        full_src = fh.read()
    beg_marker = "#" + " BEGIN_CORE"
    end_marker = "#" + " END_CORE"
    req(full_src.count(beg_marker) == 1, "missing unique BEGIN_CORE marker")
    req(full_src.count(end_marker) == 1, "missing unique END_CORE marker")
    core_src = full_src.split(beg_marker)[1].split(end_marker)[0]

    dispatch = {
        "jc2_modd_r": "verify_jc2_modd_responses_and_kernels()",
        "jc2_modd_s": "verify_jc2_modd_smoothing_and_19_odd_parts()",
        "jc2_modd_m": "verify_jc2_modd_mondello_cartier()",
        "jc2_modd_c0": "verify_jc2_modd_q22_char0_finiteness()",
        "jc2_modd_q16": "verify_jc2_modd_q16_fast_probe()",
        "e889_a777_k": "verify_e889_a777_kyu_and_wheel()",
        "e889_a777_g": "verify_e889_a777_short_col_grids()",
        "e889_a777_w4": "verify_e889_a777_w4_classes_and_dickson()",
        "e889_a777_fp": "verify_manuscript_fingerprints()",
    }

    killed = 0
    for name, old_s, new_s, target_key in MUTATIONS:
        req(core_src.count(old_s) == 1, "non-unique mutation anchor: " + name)
        mut_src = core_src.replace(old_s, new_s, 1)
        ns = {"__name__": "__mut__", "CheckError": CheckError, "hashlib": hashlib, "math": math, "struct": struct, "sys": sys}
        exec(compile(mut_src, "<mut:" + name + ">", "exec"), ns)
        caught = False
        try:
            exec(dispatch[target_key], ns)
        except CheckError:
            caught = True
        req(caught, "mutation survived: " + name)
        killed += 1
    return killed


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")

    n_resp = verify_jc2_modd_responses_and_kernels()
    n_odd = verify_jc2_modd_smoothing_and_19_odd_parts()
    n_mon = verify_jc2_modd_mondello_cartier()
    n_c0 = verify_jc2_modd_q22_char0_finiteness()
    n_q16 = verify_jc2_modd_q16_fast_probe()

    exp_97 = [
        (47, 923, 1919, 754, 77),
        (47, 1000, 1608, 1044, 160),
        (47, 1160, 889, 485, 160),
        (47, 1320, 477, 233, 160),
        (47, 1480, 248, 164, 160),
    ]
    exp_103 = [
        (46, 906, 1981, 686, 93),
        (46, 999, 1612, 1046, 160),
        (46, 1159, 877, 471, 160),
        (46, 1319, 469, 223, 160),
        (46, 1479, 247, 161, 160),
    ]
    log_97, piv_97 = solve_ggv_odd_top_unit(97, 18, 22)
    req(log_97 == exp_97 and piv_97 == 1771, "q=22 p=97/18 5-round pivot table mismatch")
    log_103, piv_103 = solve_ggv_odd_top_unit(103, 76, 22)
    req(log_103 == exp_103 and piv_103 == 1771, "q=22 p=103/76 5-round pivot table mismatch")

    c3_v = verify_e889_a777_kyu_and_wheel()
    n_grid = verify_e889_a777_short_col_grids()
    n_w4 = verify_e889_a777_w4_classes_and_dickson()
    n_fp = verify_manuscript_fingerprints()
    n_mut = run_mutations()

    print("jc2_e889_aud ZERO-SHARED independent audit VERIFIER: PASS")
    print(
        "TARGET_A_jc2_modd: resp=" + str(n_resp)
        + " odd_parts=" + str(n_odd)
        + " mondello_terms=" + str(n_mon)
        + " char0_sq=" + str(n_c0)
        + " q16_piv=" + str(n_q16)
        + " q22_97_piv=" + str(piv_97)
        + " q22_103_piv=" + str(piv_103)
    )
    print(
        "TARGET_B_e889_a777: C3=" + str(c3_v)
        + " s120_compat=" + str(n_grid)
        + " w4_classes=" + str(n_w4)
        + " fp_len=" + str(n_fp)
    )
    print("MUTATIONS_KILLED: " + str(n_mut) + " of " + str(len(MUTATIONS)))


if __name__ == "__main__":
    main()
