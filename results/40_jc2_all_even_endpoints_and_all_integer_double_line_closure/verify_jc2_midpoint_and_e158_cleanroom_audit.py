#!/usr/bin/env python3
"""Zero-code-sharing INDEPENDENT VERIFIER for JC2_E158_AUD (auditing jc2_midpoint & e158_dyadic).

Pure Python 3.9+ stdlib, zero float/complex/assert/ast.Div/neg-pow/Py3.10+ syntax,
100% AST walk production-function coverage (>=2 unique-anchor AuditError-only kills/func),
and byte-identical stdout under `-B -S` and `-B -S -O`.
"""

import ast
from collections import Counter, defaultdict
from fractions import Fraction
import hashlib
from pathlib import Path
import sys

INF_VAL = 1000000000


def qdiv(num_f, den_f):
    require(den_f.numerator != 0, "qdiv: division by zero Fraction")
    return Fraction(
        num_f.numerator * den_f.denominator,
        num_f.denominator * den_f.numerator,
    )


def v2_int(n):
    require(isinstance(n, int), "v2_int: expected int")
    if n == 0:
        return INF_VAL
    val = abs(n)
    cnt = 0
    while (val & 1) == 0:
        val >>= 1
        cnt += 1
    return cnt


def v2_frac(x):
    require(isinstance(x, Fraction), "v2_frac: expected Fraction")
    if x.numerator == 0:
        return INF_VAL
    return v2_int(x.numerator) - v2_int(x.denominator)


def v2_qpi(a_part, b_part):
    va = INF_VAL if a_part.numerator == 0 else v2_frac(a_part)
    vb_twice = INF_VAL if b_part.numerator == 0 else (2 * v2_frac(b_part) + 1)
    if va == INF_VAL and vb_twice == INF_VAL:
        return Fraction(INF_VAL, 1)
    if va == INF_VAL:
        return Fraction(vb_twice, 2)
    if vb_twice == INF_VAL:
        return Fraction(va, 1)
    va_twice = 2 * va
    require(va_twice != vb_twice, "v2_qpi: impossible Z vs Z+1/2 valuation tie")
    best_twice = va_twice if va_twice < vb_twice else vb_twice
    return Fraction(best_twice, 2)


def lb_op(kind, lhs, rhs):
    if kind == "add":
        return (lhs[0] + rhs[0], bool(lhs[1] or rhs[1]))
    if kind == "min":
        if lhs[0] != rhs[0]:
            return lhs if lhs[0] < rhs[0] else rhs
        return (lhs[0], bool(lhs[1] and rhs[1]))
    if kind == "gt":
        is_gt = (lhs[0] > rhs[0]) or (lhs[0] == rhs[0] and bool(lhs[1]) and not bool(rhs[1]))
        return (Fraction(1 if is_gt else 0, 1), is_gt)
    raise AuditError("lb_op: unknown kind")


def jc2mp_coeff_and_error_val(mode, q, d, sig_val, ga, gb, i_idx, j_idx):
    if mode == "e_lb":
        base = (Fraction(1, 2) + Fraction(i_idx, 1) * sig_val, True)
        if i_idx <= q:
            return base
        shift = (Fraction(1 + (1 if (i_idx % 2 == 0) else 0), 1) + sig_val, True)
        return lb_op("min", base, shift)
    if mode == "c_val":
        if i_idx == j_idx:
            return Fraction(v2_frac(Fraction(6 * (i_idx + 1), 2 * i_idx - 1)), 1)
        num_c = 6 * (4 * i_idx * j_idx + i_idx + j_idx - 2)
        den_c = (2 * i_idx - 1) * (2 * j_idx - 1)
        return Fraction(v2_frac(Fraction(num_c, den_c)), 1)
    if mode == "k_val":
        fac = Fraction(6, 2 * i_idx - 1)
        ka = fac * (Fraction(d - i_idx, 1) * ga + Fraction(2 * (i_idx + 1), 1))
        kb = fac * Fraction(d - i_idx, 1) * gb
        return v2_qpi(ka, kb)
    if mode == "k_err":
        ea = Fraction(2, 1) * (Fraction(1 - d - i_idx, 1) * ga - Fraction(3, 1))
        eb = Fraction(2 * (1 - d - i_idx), 1) * gb
        return v2_qpi(ea, eb)
    raise AuditError("jc2mp_coeff_and_error_val: unknown mode")


def macaulay_add_term(row_map, mon_dict, b_deg, coeff):
    if coeff == 0:
        return
    key = tuple(sorted((k, v) for k, v in mon_dict.items() if v > 0))
    poly_b = row_map.setdefault(key, Counter())
    poly_b[b_deg] += coeff
    if poly_b[b_deg] == 0:
        del poly_b[b_deg]
    if not poly_b:
        del row_map[key]


def q3_arith(kind, u, v):
    if kind == "add":
        return (u[0] + v[0], u[1] + v[1])
    if kind == "sub":
        return (u[0] - v[0], u[1] - v[1])
    if kind == "mul":
        return (u[0] * v[0] + Fraction(3, 1) * u[1] * v[1], u[0] * v[1] + u[1] * v[0])
    if kind == "scale":
        return (u[0] * v[0], u[0] * v[1])
    raise AuditError("q3_arith: unknown kind")


def audit_jc2mp_base_and_linear_response(max_n, max_i, max_s):
    c_seq = [Fraction(0, 1)] * (max_n + 1)
    c_seq[0] = Fraction(-1, 1)
    for n in range(1, max_n + 1):
        conv = Fraction(0, 1)
        for j in range(1, n):
            conv += c_seq[j] * c_seq[n - j]
        force = Fraction(3, 1) if n == 1 else Fraction(0, 1)
        c_seq[n] = qdiv(force + Fraction(n - 1, 1) * conv, Fraction(2 * n - 1, 1))
        vc = v2_frac(c_seq[n])
        require(vc >= 0, "C_n must be 2-integral")
        is_pow2 = (n & (n - 1)) == 0
        require((vc == 0) == is_pow2, "C_n unit iff n is power of 2")

    checked_shifts = 0
    for i in range(1, max_i + 1):
        a_resp = [Fraction(0, 1)] * (max_s + 1)
        a_resp[0] = Fraction(-3, 2 * i - 1)
        for s in range(1, max_s + 1):
            acc = Fraction(6, 1) * c_seq[s]
            inner = Fraction(0, 1)
            for h in range(s):
                inner += c_seq[s - h] * a_resp[h]
            acc += Fraction(2 * (i + s - 1), 1) * inner
            a_resp[s] = qdiv(acc, Fraction(2 * i + 2 * s - 1, 1))
            va = v2_frac(a_resp[s])
            min_v = 2 if ((i + s) % 2 == 0) else 1
            require(va >= min_v, "A_i(s) parity valuation law violated")
            checked_shifts += 1

    d_probe = 12
    p_probe = [Fraction(-1, 1)] + [Fraction(k + 2, 2 * k + 1) for k in range(1, d_probe + 1)]
    t_probe = [Fraction(0, 1)] * 6 + [Fraction(k - 3, 2 * k - 1) for k in range(6, d_probe + 1)]
    for n in range(2 * d_probe + 1):
        p2 = Fraction(0, 1)
        tp = Fraction(0, 1)
        t2 = Fraction(0, 1)
        u_g = Fraction(0, 1)
        u2 = Fraction(0, 1)
        for i in range(n + 1):
            j = n - i
            if i <= d_probe and j <= d_probe:
                p2 += p_probe[i] * p_probe[j]
                tp += t_probe[i] * p_probe[j]
                t2 += t_probe[i] * t_probe[j]
                ui = t_probe[i] - p_probe[i]
                uj = t_probe[j] - p_probe[j]
                u2 += ui * uj
                gj = (Fraction(1, 1) if j == 0 else Fraction(0, 1)) + Fraction(1 + j, 1) * p_probe[j]
                u_g += p_probe[i] * gj
        ggv_n = Fraction(1 - n, 1) * p2 - Fraction(6, 1) * tp + Fraction(3, 1) * t2
        u_lhs_n = Fraction(3, 1) * u2 - Fraction(2, 1) * u_g
        if n <= d_probe:
            ggv_n += p_probe[n] - Fraction(3, 1) * t_probe[n]
            u_lhs_n -= Fraction(3, 1) * (t_probe[n] - p_probe[n])
        if n == 1:
            ggv_n -= Fraction(3, 1)
            u_lhs_n -= Fraction(3, 1)
        require(ggv_n == u_lhs_n, "3U(U-1) - 2PG - 3t must identically equal GGV LHS")

    for i in range(2, 14):
        ai = Fraction(-3, 2 * i - 1)
        n_diag = 2 * i
        diag_main = Fraction(1 - n_diag, 1) * ai * ai - Fraction(6, 1) * ai + Fraction(3, 1)
        require(diag_main == Fraction(6 * (i + 1), 2 * i - 1), "C(i,i) formula mismatch")
        diag_lin_err = Fraction(2 * (1 - n_diag), 1) * ai - Fraction(6, 1)
        require(diag_lin_err == Fraction(0, 1), "Diagonal linear error must vanish identically")
        for j in range(i + 1, 15):
            aj = Fraction(-3, 2 * j - 1)
            n_off = i + j
            off_main = (
                Fraction(2 * (1 - n_off), 1) * ai * aj
                - Fraction(6, 1) * (aj + ai)
                + Fraction(6, 1)
            )
            expected_cij = Fraction(6 * (4 * i * j + i + j - 2), (2 * i - 1) * (2 * j - 1))
            require(off_main == expected_cij, "C(i,j) formula mismatch")
            off_err_ij = Fraction(2 * (1 - n_off), 1) * ai - Fraction(6, 1)
            require(off_err_ij == Fraction(6 * (j - i), 2 * i - 1), "Off-diagonal linear error mismatch")

    return checked_shifts


def audit_jc2mp_upstream_and_midpoint_chain(q_limit):
    non_pow2_cnt = 0
    c2_val = Fraction(1, 3)
    for q in range(6, q_limit + 1, 2):
        if (q & (q - 1)) == 0:
            continue
        non_pow2_cnt += 1
        d = 2 * q
        e = v2_int(q)
        m_odd = q >> e
        require(e >= 1 and m_odd >= 3 and (m_odd & 1) == 1, "Invalid non-pow2 even q decomposition")
        d_rad = 6 * (d + 1)
        require(v2_int(d_rad) == 1, "6(d+1) must have 2-adic valuation 1")

        c_qq = Fraction(6 * (q + 1), 2 * q - 1)
        aq1 = Fraction(6 * (q - 1), (2 * q - 1) * (2 * q + 1))
        c_q_q2 = Fraction(12 * q * (2 * q + 5), (2 * q - 1) * (2 * q + 3))
        require(v2_frac(c_q_q2) == 2 + e, "v2(C(q,q+2)) must equal 2+e")

        for sign in (1, -1):
            ga = Fraction(-3, 2 * d - 1)
            gb = Fraction(sign, 2 * d - 1)
            g2a = ga * ga + gb * gb * Fraction(d_rad, 1)
            g2b = Fraction(2, 1) * ga * gb
            require(
                Fraction(1 - 2 * d, 1) * g2a - Fraction(6, 1) * ga + Fraction(3, 1) == 0,
                "Top quadratic rational part nonzero",
            )
            require(
                Fraction(1 - 2 * d, 1) * g2b - Fraction(6, 1) * gb == 0,
                "Top quadratic pi part nonzero",
            )
            require(v2_qpi(ga, gb) == Fraction(0, 1), "v2(g) must be 0")
            require(v2_qpi(ga - Fraction(1, 1), gb) == Fraction(1, 2), "v2(g-1) must be 1/2")

            if q <= 120:
                yq2_yd_b = qdiv(Fraction(-sign, 1), c_qq)
                t1a = Fraction(2, 1) * (Fraction(1 - d - 2, 1) * ga - Fraction(3, 1)) * c2_val
                t1b = Fraction(2, 1) * (Fraction(1 - d - 2, 1) * gb) * c2_val
                t2b = Fraction(1 - (2 * q + 2), 1) * aq1 * aq1 * yq2_yd_b
                v_sum = v2_qpi(t1a, t1b + t2b)
                require(v_sum == Fraction(2, 1), "Row 2q+2 pi-cancellation must leave exact val 2")
                nu_yq2_yq = 2 * (v_sum - Fraction(2 + e, 1) + Fraction(1, 2))
                require(nu_yq2_yq == Fraction(1 - 2 * e, 1), "Upstream nu(Y_{q+2}/Y_q) != 1-2e")

            for k in range(e):
                jk = d - (q >> k)
                j_next = (d + jk) // 2
                require(j_next == d - (q >> (k + 1)), "Midpoint step mismatch")
                vk = jc2mp_coeff_and_error_val("k_val", q, d, Fraction(0, 1), ga, gb, jk, 0)
                if k < e - 1:
                    require((jk % 4) == 0 and vk == Fraction(2, 1), "Intermediate K(d,j_k) val != 2")
                else:
                    require((jk % 4) == 2 and (j_next & 1) == 1, "Terminal midpoint parity error")
                    require(vk == Fraction(5, 2), "Terminal K(d,j_{e-1}) val != 5/2")
                ve = jc2mp_coeff_and_error_val("k_err", q, d, Fraction(0, 1), ga, gb, jk, 0)
                require(ve >= Fraction(3, 2), "Top error coeff val < 3/2")

    for e_pow in (2, 3, 4):
        q_p = 1 << e_pow
        d_p = 2 * q_p
        for kappa in (0, 1):
            w_supp = {0} | {1 << b for b in range(e_pow + 1)}
            if kappa == 1:
                w_supp.add(d_p)
            rhs_poly = Counter()
            for deg_w in w_supp:
                rhs_poly[2 * deg_w] ^= 1
                rhs_poly[deg_w] ^= 1
            rhs_poly[1] ^= 1
            nonzero_degs = {deg for deg, coef in rhs_poly.items() if coef == 1}
            expected_degs = set()
            if kappa == 1:
                expected_degs.add(2 * d_p)
            if (1 ^ kappa) == 1:
                expected_degs.add(d_p)
            require(nonzero_degs == expected_degs, "Power-of-2 r=1/2 initial form mismatch")

    return non_pow2_cnt


def audit_jc2mp_small_window_valuations(q_list):
    audited_rows = 0
    for q in q_list:
        d = 2 * q
        e = v2_int(q)
        sig_val = Fraction(2 * e - 1, 4)
        ga = Fraction(-3, 2 * d - 1)
        gb = Fraction(1, 2 * d - 1)

        for i_odd in range(q + 1, d, 2):
            n = d + i_odd
            delta_thr = Fraction(1, 2) + sig_val
            kv = jc2mp_coeff_and_error_val("k_val", q, d, sig_val, ga, gb, i_odd, 0)
            ke = jc2mp_coeff_and_error_val("k_err", q, d, sig_val, ga, gb, i_odd, 0)
            ei = jc2mp_coeff_and_error_val("e_lb", q, d, sig_val, ga, gb, i_odd, 0)
            top_v = (kv + delta_thr, False)
            best = lb_op("add", (ke, False), ei)
            for a in range(1, n // 2 + 1):
                b = n - a
                if b >= d:
                    continue
                ea_lb = jc2mp_coeff_and_error_val("e_lb", q, d, sig_val, ga, gb, a, 0)
                eb_lb = jc2mp_coeff_and_error_val("e_lb", q, d, sig_val, ga, gb, b, 0)
                if a >= q and b >= q:
                    ya = (delta_thr, False) if (a & 1) else (Fraction(0, 1), True)
                    yb = (delta_thr, False) if (b & 1) else (Fraction(0, 1), True)
                    cv = jc2mp_coeff_and_error_val("c_val", q, d, sig_val, ga, gb, a, b)
                    best = lb_op("min", best, lb_op("add", (cv, False), lb_op("add", ya, yb)))
                if a >= q:
                    ya = (delta_thr, False) if (a & 1) else (Fraction(0, 1), True)
                    cl = Fraction(v2_frac(Fraction(6 * (b - a), 2 * a - 1)), 1)
                    best = lb_op("min", best, lb_op("add", (cl, False), lb_op("add", ya, eb_lb)))
                if b >= q:
                    yb = (delta_thr, False) if (b & 1) else (Fraction(0, 1), True)
                    cl = Fraction(v2_frac(Fraction(6 * (a - b), 2 * b - 1)), 1)
                    best = lb_op("min", best, lb_op("add", (cl, False), lb_op("add", yb, ea_lb)))
                cq = Fraction(v2_int(2 * (1 - n)), 1)
                best = lb_op("min", best, lb_op("add", (cq, False), lb_op("add", ea_lb, eb_lb)))
            require(lb_op("gt", best, top_v)[1], "Lemma 1 strict domination failed")
            audited_rows += 1

        if e >= 2:
            y_init = {}
            for idx in range(q, d):
                if idx == q:
                    y_init[idx] = (Fraction(0, 1), False)
                elif idx & 1:
                    y_init[idx] = (Fraction(1, 2) + sig_val, True)
                else:
                    y_init[idx] = (Fraction(0, 1), True)
            for i_ev in range(q + 2, d, 2):
                n = 2 * i_ev
                best = None
                for a in range(1, n // 2 + 1):
                    b = n - a
                    if b > d:
                        continue
                    ea_lb = jc2mp_coeff_and_error_val("e_lb", q, d, sig_val, ga, gb, a, 0)
                    cands = []
                    if b == d:
                        if a >= q:
                            kv_a = jc2mp_coeff_and_error_val("k_val", q, d, sig_val, ga, gb, a, 0)
                            cands.append(lb_op("add", (kv_a, False), y_init[a]))
                        ke_a = jc2mp_coeff_and_error_val("k_err", q, d, sig_val, ga, gb, a, 0)
                        cands.append(lb_op("add", (ke_a, False), ea_lb))
                    elif a == b:
                        cands.append(
                            lb_op("add", (Fraction(v2_int(1 - n), 1), False), lb_op("add", ea_lb, ea_lb))
                        )
                    else:
                        eb_lb = jc2mp_coeff_and_error_val("e_lb", q, d, sig_val, ga, gb, b, 0)
                        if a >= q and b >= q:
                            cv = jc2mp_coeff_and_error_val("c_val", q, d, sig_val, ga, gb, a, b)
                            cands.append(lb_op("add", (cv, False), lb_op("add", y_init[a], y_init[b])))
                        if a >= q:
                            cl = Fraction(v2_frac(Fraction(6 * (b - a), 2 * a - 1)), 1)
                            cands.append(lb_op("add", (cl, False), lb_op("add", y_init[a], eb_lb)))
                        if b >= q:
                            cl = Fraction(v2_frac(Fraction(6 * (a - b), 2 * b - 1)), 1)
                            cands.append(lb_op("add", (cl, False), lb_op("add", y_init[b], ea_lb)))
                        cq = Fraction(v2_int(2 * (1 - n)), 1)
                        cands.append(lb_op("add", (cq, False), lb_op("add", ea_lb, eb_lb)))
                    for cd in cands:
                        best = cd if best is None else lb_op("min", best, cd)
                require(best is not None and best[0] >= Fraction(2, 1), "Lemma 2 floor >= 2 failed")
                audited_rows += 1

        y_chain = {}
        for idx in range(q, d):
            if idx == q:
                y_chain[idx] = (Fraction(0, 1), False)
            elif idx & 1:
                y_chain[idx] = (Fraction(1, 2) + sig_val, True)
            else:
                y_chain[idx] = (Fraction(1, 2), False) if e >= 2 else (Fraction(0, 1), True)
        for k in range(e):
            jk = d - (q >> k)
            j_next = (d + jk) // 2
            n = d + jk
            kv_j = jc2mp_coeff_and_error_val("k_val", q, d, sig_val, ga, gb, jk, 0)
            ke_j = jc2mp_coeff_and_error_val("k_err", q, d, sig_val, ga, gb, jk, 0)
            ej_lb = jc2mp_coeff_and_error_val("e_lb", q, d, sig_val, ga, gb, jk, 0)
            top_exact = (kv_j + (Fraction(1, 1) - Fraction(1, 1 << k)), False)
            best = lb_op("add", (ke_j, False), ej_lb)
            for a in range(1, n // 2 + 1):
                b = n - a
                if b >= d:
                    continue
                ea_lb = jc2mp_coeff_and_error_val("e_lb", q, d, sig_val, ga, gb, a, 0)
                if a == b:
                    if k == e - 1:
                        caa = jc2mp_coeff_and_error_val("c_val", q, d, sig_val, ga, gb, a, a)
                        best = lb_op(
                            "min",
                            best,
                            lb_op("add", (caa, False), lb_op("add", y_chain[a], y_chain[a])),
                        )
                    best = lb_op(
                        "min",
                        best,
                        lb_op("add", (Fraction(v2_int(1 - n), 1), False), lb_op("add", ea_lb, ea_lb)),
                    )
                else:
                    eb_lb = jc2mp_coeff_and_error_val("e_lb", q, d, sig_val, ga, gb, b, 0)
                    if a >= q and b >= q:
                        cv = jc2mp_coeff_and_error_val("c_val", q, d, sig_val, ga, gb, a, b)
                        best = lb_op(
                            "min", best, lb_op("add", (cv, False), lb_op("add", y_chain[a], y_chain[b]))
                        )
                    if a >= q:
                        cl = Fraction(v2_frac(Fraction(6 * (b - a), 2 * a - 1)), 1)
                        best = lb_op("min", best, lb_op("add", (cl, False), lb_op("add", y_chain[a], eb_lb)))
                    if b >= q:
                        cl = Fraction(v2_frac(Fraction(6 * (a - b), 2 * b - 1)), 1)
                        best = lb_op("min", best, lb_op("add", (cl, False), lb_op("add", y_chain[b], ea_lb)))
                    cq = Fraction(v2_int(2 * (1 - n)), 1)
                    best = lb_op("min", best, lb_op("add", (cq, False), lb_op("add", ea_lb, eb_lb)))
            require(lb_op("gt", best, top_exact)[1], "Theorem A midpoint domination failed")
            if k < e - 1:
                y_chain[j_next] = (Fraction(1, 1) - Fraction(1, 1 << (k + 1)), False)
            audited_rows += 1

    return audited_rows


def audit_jc2mp_macaulay_theorem_b(qd_pairs):
    max_obs_l1 = 0
    for q, d in qd_pairs:
        require(q >= 3 and q <= d <= 2 * q, "Invalid (q, d) in Theorem B test")
        for n in range(1, 2 * d + 1):
            row_map = {}
            for i in range(n + 1):
                j = n - i
                if i <= d and j <= d:
                    mon = Counter()
                    sgn = 1
                    if i == 0:
                        sgn *= -1
                    else:
                        mon[f"U_{i}"] += i
                    if j == 0:
                        sgn *= -1
                    else:
                        mon[f"U_{j}"] += j
                    macaulay_add_term(row_map, mon, 0, (1 - n) * sgn)
            if n <= d:
                macaulay_add_term(row_map, {f"U_{n}": n}, 0, 1)
                if n == 1:
                    macaulay_add_term(row_map, {"z": 1}, 1, -3)
                    macaulay_add_term(row_map, {"z": 1}, 0, -3)
                elif n >= q:
                    macaulay_add_term(row_map, {f"V_{n}": n}, 0, -3)
            for i in range(1, n + 1):
                j = n - i
                if i > d or (i != 1 and i < q):
                    continue
                t_i_var = "z" if i == 1 else f"V_{i}"
                t_i_b = 1 if i == 1 else 0
                if j <= d:
                    mon_tp = Counter({t_i_var: i})
                    p_sgn = -1 if j == 0 else 1
                    if j > 0:
                        mon_tp[f"U_{j}"] += j
                    macaulay_add_term(row_map, mon_tp, t_i_b, -6 * p_sgn)
                if 1 <= j <= d and (j == 1 or j >= q):
                    t_j_var = "z" if j == 1 else f"V_{j}"
                    t_j_b = 1 if j == 1 else 0
                    mon_tt = Counter({t_i_var: i})
                    mon_tt[t_j_var] += j
                    macaulay_add_term(row_map, mon_tt, t_i_b + t_j_b, 3)

            row_total_l1 = 0
            for mon_key, poly_b in row_map.items():
                tot_deg = sum(exp for _, exp in mon_key)
                require(tot_deg == n, "f_n is not ordinary homogeneous of degree n")
                for b_deg in poly_b:
                    require(0 <= b_deg <= 2, "deg_b(entry) exceeded 2")
                entry_l1 = sum(abs(c) for c in poly_b.values())
                require(entry_l1 <= 100 * d * d, "Macaulay entry l1 exceeded 100*d^2")
                if entry_l1 > max_obs_l1:
                    max_obs_l1 = entry_l1
                row_total_l1 += entry_l1
            require(row_total_l1 <= 100 * d * d, "Full row l1 sum exceeded 100*d^2")

        g_crit_num = -2 * (q + 1)
        crit_poly = (1 - 4 * q) * g_crit_num * g_crit_num - 6 * g_crit_num * q + 3 * q * q
        expected_crit = -16 * (q ** 3) - 13 * (q ** 2) + 4 * q + 4
        require(crit_poly == expected_crit and crit_poly < 0, "z=0 critical obstruction failed")

    for n_vars, d0 in ((2, 3), (3, 3), (3, 4), (4, 3)):
        l_deg = n_vars * (d0 - 1) + 1
        hilb = [1]
        base_factor = [1] * d0
        for _ in range(n_vars):
            nxt = [0] * (len(hilb) + d0 - 1)
            for i1, v1 in enumerate(hilb):
                for i2, v2 in enumerate(base_factor):
                    nxt[i1 + i2] += v1 * v2
            hilb = nxt
        require(len(hilb) == l_deg and hilb[-1] == 1, "Regular sequence top Hilbert degree != L-1")

    return max_obs_l1


def audit_jc2mp_special_base_theorem_c(q_list):
    zero3 = (Fraction(0, 1), Fraction(0, 1))
    one3 = (Fraction(1, 1), Fraction(0, 1))
    checked_branches = 0
    for q in q_list:
        m = q - 1
        delta = Fraction(2 * (q + 1), 2 * q - 1)
        q0_val = Fraction(3, 1) * delta
        for sign_b in (1, -1):
            b_val = (Fraction(0, 1), Fraction(sign_b, 2))
            c_val = q3_arith("scale", (Fraction(3, 1), Fraction(0, 1)), q3_arith("sub", one3, b_val))
            b_minus_c = q3_arith("sub", b_val, c_val)
            require(b_minus_c != zero3, "b - c must be nonzero")

            d_t0 = (Fraction(9, 1), Fraction(0, 1))
            d_t1 = q3_arith(
                "add",
                q3_arith("scale", (Fraction(36, 1), Fraction(0, 1)), b_minus_c),
                q3_arith("scale", (Fraction(48, 1), Fraction(0, 1)), c_val),
            )
            d_t2 = q3_arith(
                "sub",
                q3_arith("scale", (Fraction(36, 1), Fraction(0, 1)), q3_arith("mul", b_minus_c, b_minus_c)),
                q3_arith("scale", (Fraction(48, 1), Fraction(0, 1)), q3_arith("mul", c_val, c_val)),
            )
            require(d_t0 == (Fraction(9, 1), Fraction(0, 1)), "Discriminant constant term != 9")
            require(d_t1 == (Fraction(36, 1), Fraction(0, 1)), "Discriminant linear term != 36")
            require(d_t2 == zero3, "Discriminant quadratic term must vanish")

            x_arr = [zero3] * (m + 1)
            y_arr = [zero3] * (m + 1)
            x_arr[0] = (Fraction(-3, 2 * q - 1), Fraction(0, 1))
            y_arr[0] = one3
            for h in range(1, m + 1):
                c_lin = q3_arith(
                    "add",
                    q3_arith("scale", (Fraction(2 * (q + h - 1), 1), Fraction(0, 1)), c_val),
                    q3_arith("scale", (Fraction(6, 1), Fraction(0, 1)), b_val),
                )
                rhs1 = q3_arith(
                    "add",
                    q3_arith("mul", c_lin, x_arr[h - 1]),
                    q3_arith(
                        "mul",
                        q3_arith("scale", (Fraction(6, 1), Fraction(0, 1)), q3_arith("sub", c_val, b_val)),
                        y_arr[h - 1],
                    ),
                )
                acc = zero3
                for i in range(1, h):
                    t1 = q3_arith(
                        "scale",
                        (Fraction(1 - 2 * q - h, 1), Fraction(0, 1)),
                        q3_arith("mul", x_arr[i], x_arr[h - i]),
                    )
                    t2 = q3_arith(
                        "scale",
                        (Fraction(-6, 1), Fraction(0, 1)),
                        q3_arith("mul", x_arr[i], y_arr[h - i]),
                    )
                    t3 = q3_arith(
                        "scale",
                        (Fraction(3, 1), Fraction(0, 1)),
                        q3_arith("mul", y_arr[i], y_arr[h - i]),
                    )
                    acc = q3_arith("add", acc, q3_arith("add", t1, q3_arith("add", t2, t3)))
                rhs2 = q3_arith("scale", (Fraction(-(2 * q - 1), 6), Fraction(0, 1)), acc)
                det = Fraction((2 * q - 1) * (2 * q + 2) + (4 * q + 1) * h, 1)
                require(det > 0, "Coupled recurrence determinant must be positive")
                inv_d = (qdiv(Fraction(1, 1), det), Fraction(0, 1))
                x_num = q3_arith(
                    "sub",
                    q3_arith("scale", (Fraction(2 * q + 2, 1), Fraction(0, 1)), rhs1),
                    q3_arith("scale", (Fraction(3, 1), Fraction(0, 1)), rhs2),
                )
                y_num = q3_arith(
                    "sub",
                    q3_arith("scale", (Fraction(2 * q + 2 * h - 1, 1), Fraction(0, 1)), rhs2),
                    q3_arith("scale", (Fraction(h, 1), Fraction(0, 1)), rhs1),
                )
                x_arr[h] = q3_arith("scale", inv_d, x_num)
                y_arr[h] = q3_arith("scale", inv_d, y_num)

            w_arr = [q3_arith("sub", y_arr[h], x_arr[h]) for h in range(m + 1)]
            lhs_q = q3_arith(
                "add",
                q3_arith(
                    "scale",
                    (Fraction(-2 * m - 2 * (q + 3), 1), Fraction(0, 1)),
                    q3_arith("mul", c_val, x_arr[m]),
                ),
                q3_arith(
                    "mul",
                    q3_arith("scale", (Fraction(6, 1), Fraction(0, 1)), b_minus_c),
                    w_arr[m],
                ),
            )
            z_val = q3_arith("scale", (qdiv(Fraction(-1, 1), q0_val), Fraction(0, 1)), lhs_q)

            d_deg = 2 * q - 1
            p_poly = [zero3] * (d_deg + 1)
            t_poly = [zero3] * (d_deg + 1)
            p_poly[0] = (Fraction(-1, 1), Fraction(0, 1))
            p_poly[1] = c_val
            t_poly[1] = b_val
            for h in range(m + 1):
                p_poly[q + h] = q3_arith("mul", z_val, x_arr[h])
                t_poly[q + h] = q3_arith("mul", z_val, y_arr[h])

            high_obstruction_nonzero = False
            for n in range(2 * d_deg + 1):
                p2_n = zero3
                tp_n = zero3
                t2_n = zero3
                lo = 0 if n <= d_deg else (n - d_deg)
                hi = n if n <= d_deg else d_deg
                for i in range(lo, hi + 1):
                    p2_n = q3_arith("add", p2_n, q3_arith("mul", p_poly[i], p_poly[n - i]))
                    tp_n = q3_arith("add", tp_n, q3_arith("mul", t_poly[i], p_poly[n - i]))
                    t2_n = q3_arith("add", t2_n, q3_arith("mul", t_poly[i], t_poly[n - i]))
                res = q3_arith("scale", (Fraction(1 - n, 1), Fraction(0, 1)), p2_n)
                if n <= d_deg:
                    lin_pt = q3_arith(
                        "sub",
                        p_poly[n],
                        q3_arith("scale", (Fraction(3, 1), Fraction(0, 1)), t_poly[n]),
                    )
                    res = q3_arith("add", res, lin_pt)
                if n == 1:
                    res = q3_arith("sub", res, (Fraction(3, 1), Fraction(0, 1)))
                quad_pt = q3_arith(
                    "sub",
                    q3_arith("scale", (Fraction(3, 1), Fraction(0, 1)), t2_n),
                    q3_arith("scale", (Fraction(6, 1), Fraction(0, 1)), tp_n),
                )
                res = q3_arith("add", res, quad_pt)
                if n <= 3 * q - 1:
                    require(res == zero3, "Special base low/mixed residual must vanish <= 3q-1")
                elif res != zero3:
                    high_obstruction_nonzero = True
            require(high_obstruction_nonzero, "Expected overdetermined nonzero high residual")

            one_plus_2bca = Fraction(1, 1) - Fraction(q, q - 1)
            require(one_plus_2bca == Fraction(-1, q - 1) and one_plus_2bca != 0, "k=3 factor vanished")
            checked_branches += 1

    for h_val in range(3, 25, 2):
        for q_cand in (h_val * h_val, 3 * h_val * h_val):
            del_q = Fraction(2 * (q_cand + 1), 2 * q_cand - 1)
            for mult in (1, 3):
                val_q = Fraction(mult, 1) * del_q
                num_r = val_q.numerator
                den_r = val_q.denominator
                is_sq = False
                lo_s, hi_s = 0, num_r
                while lo_s <= hi_s:
                    mid_s = (lo_s + hi_s) // 2
                    sq = mid_s * mid_s
                    if sq == num_r:
                        is_sq = True
                        break
                    if sq < num_r:
                        lo_s = mid_s + 1
                    else:
                        hi_s = mid_s - 1
                if is_sq:
                    lo_d, hi_d = 0, den_r
                    is_den_sq = False
                    while lo_d <= hi_d:
                        mid_d = (lo_d + hi_d) // 2
                        sqd = mid_d * mid_d
                        if sqd == den_r:
                            is_den_sq = True
                            break
                        if sqd < den_r:
                            lo_d = mid_d + 1
                        else:
                            hi_d = mid_d - 1
                    require(not is_den_sq, "delta unexpectedly square in Q(sqrt(3))")

    p_mod = 17
    lhs_f17 = (2 * 1 - 2 * (1 - 5)) % p_mod
    inv_2x_at_1 = pow((2 * (1 - 5)) % p_mod, p_mod - 2, p_mod)
    rhs_f17 = (3 * 2 * 1 + 3 * (1 - 5) * inv_2x_at_1) % p_mod
    require(lhs_f17 == 10 and rhs_f17 == 16 and lhs_f17 != rhs_f17, "F_17 negative control mismatch")

    return checked_branches


def audit_e158dy_exhaustive_b22_ledger(n_univ):
    total_subsets = 1 << n_univ
    b22_cnt = 0
    tot_root_pairs = 0
    nonempty_star_pairs = 0
    rep_closed_corners = 0
    max_l_with_r = 0
    tot_d4 = 0
    tot_bad_b = 0

    for mask in range(total_subsets):
        a_list = [i for i in range(n_univ) if (mask >> i) & 1]
        n = len(a_list)
        sum_mult = Counter()
        sum_pairs = defaultdict(list)
        valid = True
        for i in range(n):
            ai = a_list[i]
            for j in range(i, n):
                s = ai + a_list[j]
                c_new = sum_mult[s] + 1
                if c_new > 2:
                    valid = False
                    break
                sum_mult[s] = c_new
                sum_pairs[s].append((ai, a_list[j]))
            if not valid:
                break
        if not valid:
            continue

        b22_cnt += 1
        tot_root_pairs += (n * (n - 1)) // 2
        a_set = set(a_list)

        m_d = {}
        b_d = {}
        for d in range(1, n_univ):
            md = 0
            bd = 0
            for x in a_list:
                if (x + d) in a_set:
                    md += 1
                    if (x + 2 * d) in a_set:
                        bd += 1
            if md > 0:
                m_d[d] = md
            if bd > 0:
                require(bd <= 2, "b_d exceeded 2")
                b_d[d] = bd
        a_ap_tot = sum(b_d.values())
        require(a_ap_tot <= n, "sum b_d exceeded n")

        ord_energy = 0
        for s, prs in sum_pairs.items():
            r_ord = 0
            for p0, p1 in prs:
                r_ord += 1 if p0 == p1 else 2
            require(r_ord <= 4, "Ordered representation count exceeded 4")
            ord_energy += r_ord * r_ord
        lhs_energy = n * n + 2 * sum(v * v for v in m_d.values())
        require(lhs_energy == ord_energy and ord_energy <= 4 * n * n, "Energy identity/bound failed")

        v_dirs = {x: {p - x for p in a_list if p != x} for x in a_list}
        local_nonempty_pairs = 0
        c_star_sum = 0
        for ix in range(n):
            x = a_list[ix]
            for iy in range(ix + 1, n):
                y = a_list[iy]
                common_v = sorted(v_dirs[x] & v_dirs[y])
                any_side = False
                for src, dst in ((x, y), (y, x)):
                    d_step = dst - src
                    proj_edges = 0
                    for u_i in range(len(common_v)):
                        h = common_v[u_i]
                        for v_i in range(u_i + 1, len(common_v)):
                            k = common_v[v_i]
                            if (src + h + k) in a_set:
                                proj_edges += 1
                                require(
                                    h == d_step or k == d_step,
                                    "Projected star edge missing d=dst-src",
                                )
                    if (2 * dst - src) not in a_set:
                        require(proj_edges == 0, "Projected star nonempty without 2y-x in A")
                    else:
                        expected_deg = m_d[abs(d_step)] - 2
                        require(proj_edges == expected_deg, "Projected star degree != m_|d| - 2")
                    if proj_edges > 0:
                        any_side = True
                        c_star_sum += proj_edges
                if any_side:
                    local_nonempty_pairs += 1

        require(local_nonempty_pairs <= 2 * a_ap_tot, "Nonempty star pairs > 2 sum b_d")
        nonempty_star_pairs += local_nonempty_pairs

        all_d = sorted({p - q for p in a_list for q in a_list if p != q})
        c_lhs = 0
        for i1 in range(len(all_d)):
            h = all_d[i1]
            for i2 in range(i1 + 1, len(all_d)):
                k = all_d[i2]
                l_hk = [x for x in a_list if (x + h) in a_set and (x + k) in a_set]
                if not l_hk:
                    continue
                r_hk = [x for x in l_hk if (x + h + k) in a_set]
                if r_hk:
                    if len(l_hk) > max_l_with_r:
                        max_l_with_r = len(l_hk)
                    require(len(l_hk) <= 3, "|L_hk| > 3 when R_hk nonempty")
                    if h + k != 0:
                        require(len(r_hk) == 1, "|R_hk| != 1 for non-folded h+k != 0")
                    c_lhs += len(r_hk) * (len(l_hk) - 1)
                    if len(l_hk) > 1:
                        rep_closed_corners += len(r_hk)

        c_rhs = 2 * sum(bd * (m_d[d] - 2) for d, bd in b_d.items())
        require(c_lhs == c_rhs and c_lhs == c_star_sum, "Synchronous charge C identity failed")
        require(c_lhs * c_lhs <= 12 * n * n * n, "C <= 2*sqrt(3)*n^(3/2) failed")

        t_uv = Counter()
        for i1 in range(n):
            for i2 in range(i1 + 1, n):
                u = a_list[i2] - a_list[i1]
                for i3 in range(i2 + 1, n):
                    t_uv[(u, a_list[i3] - a_list[i2])] += 1

        shapes = set(t_uv.keys()) | {(v, u) for (u, v) in t_uv.keys()}
        p_prod = 0
        w_bi = 0
        i_def = 0
        for u, v in shapes:
            if u < v:
                t1 = t_uv[(u, v)]
                t2 = t_uv[(v, u)]
                if t1 > 0 and t2 > 0:
                    mn = t1 if t1 < t2 else t2
                    require(mn == 1 and t1 * t2 <= 3, "Mirror 1xt bound failed")
                    w_bi += 1
                p_prod += t1 * t2
                i_def += abs(t1 - t2)
            elif u == v:
                require(t_uv[(u, u)] == b_d.get(u, 0), "t_uu != b_u")

        d4_cnt = 0
        bad_b = set()
        for s, prs in sum_pairs.items():
            if len(prs) == 2:
                pts = sorted({prs[0][0], prs[0][1], prs[1][0], prs[1][1]})
                if len(pts) == 3:
                    bad_b.add(s)
                else:
                    require(len(pts) == 4, "2-rep sum must span 3 or 4 distinct points")
                    d4_cnt += 1
                    p0, p1, p2, p3 = pts
                    corners = (
                        (p0, p1 - p0, p2 - p0),
                        (p1, p0 - p1, p3 - p1),
                        (p2, p0 - p2, p3 - p2),
                        (p3, p1 - p3, p2 - p3),
                    )
                    for cx, ch, ck in corners:
                        if any(y != cx and (y + ch) in a_set and (y + ck) in a_set for y in a_list):
                            bad_b.add(s)
                            break

        tot_d4 += d4_cnt
        tot_bad_b += len(bad_b)
        require(len(bad_b) <= a_ap_tot + c_lhs, "|B| <= sum b_d + C failed")

        sum_c2_bu = sum((bd * (bd - 1)) // 2 for bd in b_d.values())
        require(p_prod + sum_c2_bu == 2 * d4_cnt, "P + sum binom(b_u,2) == 2*D4 failed")
        sum_bd_md = sum(bd * m_d[d] for d, bd in b_d.items())
        require(0 <= p_prod - w_bi <= sum_bd_md, "0 <= P - W <= sum b_d m_d failed")
        binom_n3 = (n * (n - 1) * (n - 2)) // 6
        require(i_def == binom_n3 - a_ap_tot - 2 * w_bi, "I == binom(n,3) - a - 2W failed")
        err_i = i_def - (binom_n3 - 4 * d4_cnt)
        require(err_i >= -n and (err_i <= 0 or err_i * err_i <= 12 * n * n * n), "I error bound failed")

        if n >= 2:
            a_pos = [x + 1 for x in a_list]
            a_pos_set = set(a_pos)
            x_cut = 6
            a_2x_set = {x for x in a_pos if x <= 2 * x_cut}
            b_trunc = set()
            for h in range(1, x_cut):
                p_h = [x for x in a_pos if x <= x_cut and (x + h) <= x_cut and (x + h) in a_pos_set]
                for i1 in range(len(p_h)):
                    for i2 in range(i1 + 1, len(p_h)):
                        u0, v0 = p_h[i1], p_h[i2]
                        s_lbl = u0 + v0 + h
                        if v0 == u0 + h:
                            b_trunc.add(s_lbl)
                        else:
                            pts4 = sorted((u0, u0 + h, v0, v0 + h))
                            q0, q1, q2, q3 = pts4
                            crs = (
                                (q0, q1 - q0, q2 - q0),
                                (q1, q0 - q1, q3 - q1),
                                (q2, q0 - q2, q3 - q2),
                                (q3, q1 - q3, q2 - q3),
                            )
                            bad_full = any(
                                any(y != cx and (y + ch) in a_pos_set and (y + ck) in a_pos_set for y in a_pos)
                                for cx, ch, ck in crs
                            )
                            bad_2x = any(
                                any(y != cx and (y + ch) in a_2x_set and (y + ck) in a_2x_set for y in a_2x_set)
                                for cx, ch, ck in crs
                            )
                            require(bad_full == bad_2x, "A_{2X} truncation missed full-A non-private corner")
                            if bad_2x:
                                b_trunc.add(s_lbl)

            v_orig = Fraction(0, 1)
            v_kept_old = Fraction(0, 1)
            v_kept_new = Fraction(0, 1)
            for h in range(1, x_cut):
                p_h = [x for x in a_pos if x <= x_cut and (x + h) <= x_cut and (x + h) in a_pos_set]
                if len(p_h) < 2:
                    continue
                e_h = sorted(p_h[i1] + p_h[i2] + h for i1 in range(len(p_h)) for i2 in range(i1 + 1, len(p_h)))
                eh_len = len(e_h)
                d_all = sum(e_h[j1] - e_h[i1] for i1 in range(eh_len) for j1 in range(i1 + 1, eh_len))
                v_orig += Fraction(d_all, x_cut * eh_len)
                e_cl = [s for s in e_h if s not in b_trunc]
                ec_len = len(e_cl)
                d_cl = sum(e_cl[j1] - e_cl[i1] for i1 in range(ec_len) for j1 in range(i1 + 1, ec_len))
                v_kept_old += Fraction(d_cl, x_cut * eh_len)
                if ec_len >= 2:
                    v_kept_new += Fraction(d_cl, x_cut * ec_len)
            require(v_orig - v_kept_old <= Fraction(4 * len(b_trunc), 1), "Row deletion loss > 4|B|")
            require(v_kept_new >= v_kept_old, "Clean denominator reduced V_private")

    a_neg = (-25, -5, -1, 1, 5, 25)
    a_neg_set = set(a_neg)
    neg_sums = Counter(a_neg[i] + a_neg[j] for i in range(6) for j in range(i, 6))
    require(neg_sums[0] == 3 and max(v for k, v in neg_sums.items() if k != 0) == 1, "Neg control sum mult wrong")
    for x in a_neg:
        vx = sorted(p - x for p in a_neg if p != x)
        deg = Counter()
        for i in range(len(vx)):
            for j in range(i + 1, len(vx)):
                if (x + vx[i] + vx[j]) in a_neg_set:
                    deg[vx[i]] += 1
                    deg[vx[j]] += 1
        require(max(deg.values(), default=0) <= 1, "Neg control H_x is not a triangle-free matching")

    return (
        total_subsets,
        b22_cnt,
        tot_root_pairs,
        nonempty_star_pairs,
        rep_closed_corners,
        max_l_with_r,
        tot_d4,
        tot_bad_b,
    )


def audit_e158dy_dyadic_counterexample_model(primes_list):
    uniq_cross_list = []
    quad_slots_list = []
    disp_list = []
    raw_blocks = []

    for j_layer, p in enumerate(primes_list, start=1):
        s_base = [2 * p * i + ((i * i) % p) for i in range(p)]
        s_sums = Counter(s_base[i] + s_base[k] for i in range(p) for k in range(i, p))
        require(max(s_sums.values()) == 1, "S is not Sidon")
        l_stride = 4 * p * p + 1
        require(l_stride > 2 * max(s_base), "L <= 2 max S carry violation")
        g_p = sorted(s1 + l_stride * s2 for s1 in s_base for s2 in s_base)
        require(len(g_p) == p * p and max(g_p) < 8 * (p ** 4), "G_p size or upper bound failed")

        if p <= 5:
            gp_set = set(g_p)
            gp_sums = Counter(g_p[i] + g_p[k] for i in range(len(g_p)) for k in range(i, len(g_p)))
            require(max(gp_sums.values()) == 2, "G_p exceeded B_2[2]")
            for i in range(len(g_p)):
                for k in range(i + 1, len(g_p)):
                    require((2 * g_p[k] - g_p[i]) not in gp_set, "3-AP found in G_p")
            for x in g_p:
                vx = sorted(q - x for q in g_p if q != x)
                ecnt = sum(
                    1
                    for a in range(len(vx))
                    for b in range(a + 1, len(vx))
                    if (x + vx[a] + vx[b]) in gp_set
                )
                require(ecnt == (p - 1) * (p - 1), "H_x in G_p is not K_{p-1,p-1}")

        n_odd = [10 * (p ** 4) + g for g in g_p]
        n_even = [30 * (p ** 4) + g for g in g_p]
        raw_blocks.append(n_odd)
        raw_blocks.append(n_even)

        e_prev = 0
        twins_q = []
        for idx_m, blk in ((2 * j_layer - 1, n_odd), (2 * j_layer, n_even)):
            w_m = (2 * max(blk)).bit_length()
            e_m = (e_prev if e_prev > (idx_m + 2) else (idx_m + 2)) + w_m
            require(e_m - w_m + 1 > e_prev, "Fractional bit windows overlapped")
            e_prev = e_m
            lam = Fraction((1 << e_m) + 1, 1 << e_m)
            require(v2_frac(lam - Fraction(1, 1)) == -e_m, "Dyadic perturbation 2-adic valuation != -e_m")
            max_disp = Fraction(max(blk), 1 << e_m)
            require(max_disp < Fraction(1, 1 << (idx_m + 2)), "Absolute displacement >= 2^{-(m+2)}")
            twins_q.append([lam * Fraction(val, 1) for val in blk])

        cross = [u + v for u in twins_q[0] for v in twins_q[1]]
        uniq_cross_list.append(len(set(cross)))
        slots = Counter(z.numerator // z.denominator for z in cross)
        require(all(c in (1, 2, 4) for c in slots.values()), "Unexpected cross-block slot multiplicity")
        quad_slots_list.append(sum(1 for c in slots.values() if c == 4))

        x_scale = 20 * (p ** 4)
        e_hor = (p * (p - 1)) // 2
        keep_hor = e_hor - (e_hor // 2)
        u_vals = sorted(s_base[i] + s_base[k] for i in range(p) for k in range(i + 1, p))
        require(len(u_vals) == e_hor, "|U| != binom(p,2)")
        diff_u = sum(u_vals[b] - u_vals[a] for a in range(e_hor) for b in range(a + 1, e_hor))
        disp_val = Fraction(keep_hor * l_stride * diff_u, x_scale * e_hor)
        if p <= 5:
            n_odd_set = set(n_odd)
            h_dirs = sorted(s_base[b] - s_base[a] for a in range(p) for b in range(a + 1, p))
            row_vals = []
            for h in h_dirs:
                p_h = [x for x in n_odd if (x + h) in n_odd_set]
                require(len(p_h) == p, "Horizontal fiber size != p")
                e_h = sorted(p_h[a] + p_h[b] + h for a in range(p) for b in range(a + 1, p))
                d_row = sum(e_h[b] - e_h[a] for a in range(len(e_h)) for b in range(a + 1, len(e_h)))
                row_vals.append(Fraction(d_row, x_scale * len(e_h)))
            require(sum(row_vals[:keep_hor]) == disp_val, "Direct row dispersion != closed form")
        disp_list.append(disp_val)

    union_pts = []
    e_run = 0
    for m_idx, blk in enumerate(raw_blocks[:4], start=1):
        w_m = (2 * max(blk)).bit_length()
        e_m = (e_run if e_run > (m_idx + 2) else (m_idx + 2)) + w_m
        require(e_m - w_m + 1 > e_run, "Union bit window overlap")
        e_run = e_m
        lam = Fraction((1 << e_m) + 1, 1 << e_m)
        for val in blk:
            union_pts.append(lam * Fraction(val, 1))
    union_pts.sort()
    require(len(union_pts) == 68, "4-block union size != 68")
    for idx in range(len(union_pts) - 1):
        require(union_pts[idx + 1] - union_pts[idx] >= Fraction(1, 1), "Unit spacing < 1 violated")
    u_sums = Counter(
        union_pts[i] + union_pts[k]
        for i in range(len(union_pts))
        for k in range(i, len(union_pts))
    )
    require(max(u_sums.values()) == 2, "4-block dyadic union violated B_2[2]")
    u_set = set(union_pts)
    for i in range(len(union_pts)):
        for k in range(i + 1, len(union_pts)):
            require((Fraction(2, 1) * union_pts[k] - union_pts[i]) not in u_set, "3-AP in 4-block union")

    return (tuple(uniq_cross_list), tuple(quad_slots_list), tuple(disp_list))


def run_production_suite():
    require(qdiv(Fraction(3, 4), Fraction(9, 2)) == Fraction(1, 6), "qdiv probe failed")
    require(v2_int(0) == INF_VAL and v2_int(-24) == 3, "v2_int probe failed")
    require(v2_frac(Fraction(0, 1)) == INF_VAL and v2_frac(Fraction(12, 8)) == -1, "v2_frac probe failed")
    require(v2_qpi(Fraction(0, 1), Fraction(0, 1)) == Fraction(INF_VAL, 1), "v2_qpi zero probe failed")
    require(
        lb_op("min", (Fraction(2, 1), False), (Fraction(2, 1), True)) == (Fraction(2, 1), False),
        "lb_op tie-break probe failed",
    )
    require(
        not lb_op("gt", (Fraction(2, 1), False), (Fraction(2, 1), False))[1],
        "lb_op strictness probe failed",
    )

    shifts = audit_jc2mp_base_and_linear_response(34, 18, 20)
    require(shifts == 360, "Unexpected A_i(s) shift audit count")

    non_pow2_cnt = audit_jc2mp_upstream_and_midpoint_chain(8192)
    require(non_pow2_cnt == 4083, "Expected exactly 4,083 non-pow2 even q in [6, 8192]")

    rows_cnt = audit_jc2mp_small_window_valuations((6, 10, 12, 14, 18, 20, 22, 24, 28, 36, 40))
    require(rows_cnt == 208, "Unexpected small-window audited row count")

    max_l1 = audit_jc2mp_macaulay_theorem_b(((3, 3), (3, 6), (4, 7), (4, 8), (6, 11), (6, 12)))
    require(0 < max_l1 <= 14400, "Unexpected Macaulay entry l1 max")

    branches_c = audit_jc2mp_special_base_theorem_c((3, 4, 5, 7, 9, 12))
    require(branches_c == 12, "Unexpected Theorem C audited branch count")

    ledger_b = audit_e158dy_exhaustive_b22_ledger(13)
    require(
        ledger_b == (8192, 3857, 42494, 5352, 6840, 3, 5647, 9518),
        "Target B [0..12] exhaustive ledger tuple mismatch",
    )

    uniq_c, quad_s, disps = audit_e158dy_dyadic_counterexample_model((3, 5, 7, 11))
    require(uniq_c == (81, 625, 2401, 14641), "Dyadic cross-block distinct sum counts mismatch")
    require(quad_s == (9, 100, 441, 3025), "Dyadic quadruple integer slot counts mismatch")
    expected_disps = (
        Fraction(481, 1215),
        Fraction(52419, 12500),
        Fraction(5023106, 252105),
        Fraction(110651198, 805255),
    )
    require(disps == expected_disps, "Dyadic horizontal dispersion fractions mismatch")

    return (non_pow2_cnt, rows_cnt, branches_c, ledger_b, quad_s, disps)


# === END PRODUCTION CORE ===


class AuditError(RuntimeError):
    pass


def require(cond, msg):
    if not cond:
        raise AuditError(msg)


MUTATION_SPECS = (
    ("qdiv", "num_f.numerator * den_f.denominator", "num_f.numerator + den_f.denominator"),
    ("qdiv", "num_f.denominator * den_f.numerator", "num_f.denominator + den_f.numerator"),
    ("v2_int", "while (val & 1) == 0:", "while (val & 3) == 0:"),
    ("v2_int", "val >>= 1\n        cnt += 1", "val >>= 1\n        cnt += 2"),
    (
        "v2_frac",
        "return v2_int(x.numerator) - v2_int(x.denominator)",
        "return v2_int(x.numerator) + v2_int(x.denominator)",
    ),
    ("v2_frac", "if x.numerator == 0:\n        return INF_VAL", "if x.numerator == 0:\n        return 0"),
    ("v2_qpi", "2 * v2_frac(b_part) + 1", "2 * v2_frac(b_part) + 3"),
    (
        "v2_qpi",
        "best_twice = va_twice if va_twice < vb_twice else vb_twice",
        "best_twice = va_twice if va_twice > vb_twice else vb_twice",
    ),
    (
        "lb_op",
        "return (lhs[0] + rhs[0], bool(lhs[1] or rhs[1]))",
        "return (lhs[0] + rhs[0], bool(lhs[1] and rhs[1]))",
    ),
    ("lb_op", "return (lhs[0], bool(lhs[1] and rhs[1]))", "return (lhs[0], bool(lhs[1] or rhs[1]))"),
    (
        "jc2mp_coeff_and_error_val",
        "num_c = 6 * (4 * i_idx * j_idx + i_idx + j_idx - 2)",
        "num_c = 3 * (4 * i_idx * j_idx + i_idx + j_idx - 2)",
    ),
    (
        "jc2mp_coeff_and_error_val",
        "ka = fac * (Fraction(d - i_idx, 1) * ga + Fraction(2 * (i_idx + 1), 1))",
        "ka = fac * (Fraction(d - i_idx, 1) * ga + Fraction(4 * (i_idx + 1), 1))",
    ),
    ("macaulay_add_term", "poly_b[b_deg] += coeff", "poly_b[b_deg + 1] += coeff"),
    (
        "macaulay_add_term",
        "key = tuple(sorted((k, v) for k, v in mon_dict.items() if v > 0))",
        "key = tuple(sorted((k, v + 1) for k, v in mon_dict.items() if v > 0))",
    ),
    (
        "q3_arith",
        "return (u[0] * v[0] + Fraction(3, 1) * u[1] * v[1], u[0] * v[1] + u[1] * v[0])",
        "return (u[0] * v[0] - Fraction(3, 1) * u[1] * v[1], u[0] * v[1] + u[1] * v[0])",
    ),
    ("q3_arith", "return (u[0] - v[0], u[1] - v[1])", "return (u[0] + v[0], u[1] - v[1])"),
    (
        "audit_jc2mp_base_and_linear_response",
        "min_v = 2 if ((i + s) % 2 == 0) else 1",
        "min_v = 2 if (s % 2 == 0) else 1",
    ),
    (
        "audit_jc2mp_base_and_linear_response",
        "diag_lin_err == Fraction(0, 1)",
        "diag_lin_err == Fraction(1, 1)",
    ),
    (
        "audit_jc2mp_upstream_and_midpoint_chain",
        'require(vk == Fraction(5, 2), "Terminal K(d,j_{e-1}) val != 5/2")',
        'require(vk == Fraction(2, 1), "Terminal K(d,j_{e-1}) val != 5/2")',
    ),
    (
        "audit_jc2mp_upstream_and_midpoint_chain",
        'require(nu_yq2_yq == Fraction(1 - 2 * e, 1), "Upstream nu(Y_{q+2}/Y_q) != 1-2e")',
        'require(nu_yq2_yq == Fraction(1 - e, 1), "Upstream nu(Y_{q+2}/Y_q) != 1-2e")',
    ),
    (
        "audit_jc2mp_small_window_valuations",
        "delta_thr = Fraction(1, 2) + sig_val",
        "delta_thr = Fraction(5, 2) + sig_val",
    ),
    (
        "audit_jc2mp_small_window_valuations",
        'require(best is not None and best[0] >= Fraction(2, 1), "Lemma 2 floor >= 2 failed")',
        'require(best is not None and best[0] >= Fraction(3, 1), "Lemma 2 floor >= 2 failed")',
    ),
    (
        "audit_jc2mp_macaulay_theorem_b",
        'require(tot_deg == n, "f_n is not ordinary homogeneous of degree n")',
        'require(tot_deg == n + 1, "f_n is not ordinary homogeneous of degree n")',
    ),
    (
        "audit_jc2mp_macaulay_theorem_b",
        "expected_crit = -16 * (q ** 3) - 13 * (q ** 2) + 4 * q + 4",
        "expected_crit = -16 * (q ** 3) + 13 * (q ** 2) + 4 * q + 4",
    ),
    (
        "audit_jc2mp_special_base_theorem_c",
        "d_t1 == (Fraction(36, 1), Fraction(0, 1))",
        "d_t1 == (Fraction(12, 1), Fraction(0, 1))",
    ),
    (
        "audit_jc2mp_special_base_theorem_c",
        "one_plus_2bca == Fraction(-1, q - 1)",
        "one_plus_2bca == Fraction(1, q - 1)",
    ),
    (
        "audit_e158dy_exhaustive_b22_ledger",
        "c_rhs = 2 * sum(bd * (m_d[d] - 2) for d, bd in b_d.items())",
        "c_rhs = 2 * sum(bd * (m_d[d] - 1) for d, bd in b_d.items())",
    ),
    (
        "audit_e158dy_exhaustive_b22_ledger",
        'require(p_prod + sum_c2_bu == 2 * d4_cnt, "P + sum binom(b_u,2) == 2*D4 failed")',
        'require(p_prod + sum_c2_bu == d4_cnt, "P + sum binom(b_u,2) == 2*D4 failed")',
    ),
    (
        "audit_e158dy_dyadic_counterexample_model",
        'require(e_m - w_m + 1 > e_prev, "Fractional bit windows overlapped")',
        'require(e_m - w_m > e_prev + 5, "Fractional bit windows overlapped")',
    ),
    (
        "audit_e158dy_dyadic_counterexample_model",
        "disp_val = Fraction(keep_hor * l_stride * diff_u, x_scale * e_hor)",
        "disp_val = Fraction(keep_hor * l_stride * diff_u, x_scale * keep_hor)",
    ),
    (
        "run_production_suite",
        'require(non_pow2_cnt == 4083, "Expected exactly 4,083 non-pow2 even q in [6, 8192]")',
        'require(non_pow2_cnt == 4084, "Expected exactly 4,083 non-pow2 even q in [6, 8192]")',
    ),
    (
        "run_production_suite",
        'require(quad_s == (9, 100, 441, 3025), "Dyadic quadruple integer slot counts mismatch")',
        'require(quad_s == (9, 100, 441, 3024), "Dyadic quadruple integer slot counts mismatch")',
    ),
)


def audit_self_hygiene_and_mutations():
    src_path = Path(__file__).resolve()
    raw = src_path.read_bytes()
    require(not raw.startswith(b"\xef\xbb\xbf"), "BOM detected")
    require(b"\r" not in raw, "CR/CRLF detected")
    lines = raw.split(b"\n")
    max_line_bytes = max(len(ln) for ln in lines)
    require(max_line_bytes <= 240, f"Line length {max_line_bytes} > 240 B")

    src_text = raw.decode("utf-8")
    tree = ast.parse(src_text, filename=str(src_path))
    for node in ast.walk(tree):
        require(not isinstance(node, ast.Assert), "Forbidden ast.Assert")
        require(not isinstance(node, ast.Div), "Forbidden ast.Div")
        require(not hasattr(ast, "Match") or not isinstance(node, ast.Match), "Forbidden ast.Match")
        if isinstance(node, ast.Attribute):
            require(node.attr != "bit_count", "Forbidden int.bit_count()")
        if isinstance(node, ast.Constant):
            require(not isinstance(node.value, (float, complex)), "Forbidden float/complex literal")
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
            require(node.func.id not in ("float", "complex"), "Forbidden float/complex call")
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow):
            if isinstance(node.right, ast.UnaryOp):
                require(not isinstance(node.right.op, ast.USub), "Forbidden negative power")

    marker = "# === " + "END PRODUCTION CORE ==="
    require(src_text.count(marker) == 1, "Missing unique END PRODUCTION CORE marker")
    core_text, _ = src_text.split(marker, 1)
    core_tree = ast.parse(core_text, filename="<production_core>")

    walk_funcs = [
        nd for nd in ast.walk(core_tree) if isinstance(nd, (ast.FunctionDef, ast.AsyncFunctionDef))
    ]
    top_funcs = [
        nd for nd in core_tree.body if isinstance(nd, (ast.FunctionDef, ast.AsyncFunctionDef))
    ]
    require(len(walk_funcs) == len(top_funcs), "Nested functions forbidden in production core")
    prod_funcs = {nd.name: (nd.lineno, nd.end_lineno) for nd in top_funcs}
    require(len(prod_funcs) == 16, f"Expected 16 production functions, found {len(prod_funcs)}")

    per_func_kills = Counter()
    seen_anchors = set()
    exec_suffix = (
        "\nclass AuditError(RuntimeError):\n    pass\n\n"
        "def require(cond, msg):\n"
        "    if not cond:\n        raise AuditError(msg)\n"
    )

    for fn_name, old_s, new_s in MUTATION_SPECS:
        require(fn_name in prod_funcs, f"Unknown production function {fn_name}")
        require(old_s != new_s, f"Identity mutation on {fn_name}")
        require(old_s not in seen_anchors, f"Duplicate mutation anchor on {fn_name}")
        seen_anchors.add(old_s)
        require(core_text.count(old_s) == 1, f"Non-unique anchor in core for {fn_name}")

        idx = core_text.index(old_s)
        anchor_line = core_text[:idx].count("\n") + 1
        fn_start, fn_end = prod_funcs[fn_name]
        require(fn_start <= anchor_line <= fn_end, f"Anchor for {fn_name} outside AST span")

        mut_code = core_text.replace(old_s, new_s, 1) + exec_suffix
        ns = {"__name__": "__mut_audit__"}
        exec(compile(mut_code, "<mutated_core>", "exec"), ns)
        mut_err_cls = ns["AuditError"]
        killed = False
        try:
            ns["run_production_suite"]()
        except Exception as exc:
            if type(exc) is mut_err_cls:
                killed = True
            else:
                raise AuditError(
                    f"Mutation on {fn_name} raised non-AuditError {type(exc).__name__}: {exc}"
                ) from exc
        require(killed, f"Mutation survived on {fn_name}: {old_s}")
        per_func_kills[fn_name] += 1

    for fn_name in prod_funcs:
        require(per_func_kills[fn_name] >= 2, f"Function {fn_name} has <2 mutation kills")

    src_sha = hashlib.sha256(raw).hexdigest()
    return (len(prod_funcs), len(MUTATION_SPECS), max_line_bytes, len(raw), src_sha)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")

    prod_res = run_production_suite()
    non_pow2_cnt, rows_cnt, branches_c, ledger_b, quad_s, disps = prod_res
    n_funcs, n_muts, max_lb, n_bytes, _ = audit_self_hygiene_and_mutations()

    disp_str = ",".join(f"{f.numerator}/{f.denominator}" for f in disps)
    print("JC2_E158_AUD INDEPENDENT VERIFIER: PASS")
    print(f"jc2mp_JC2_JC2MP: non_pow2_q={non_pow2_cnt} window_rows={rows_cnt} thm_c_branches={branches_c}")
    print(
        "e158dy_ERDOS158_SHORE15: "
        f"subsets={ledger_b[0]} b22={ledger_b[1]} root_pairs={ledger_b[2]} "
        f"stars={ledger_b[3]} rep_closed={ledger_b[4]} max_L={ledger_b[5]} "
        f"D4={ledger_b[6]} bad_B={ledger_b[7]}"
    )
    print(f"e158dy_DYADIC_WALL: quad_slots={list(quad_s)} disps=[{disp_str}]")
    print(
        f"HYGIENE_AND_MUTATIONS: funcs={n_funcs}/{n_funcs} "
        f"audit_error_kills={n_muts}/{n_muts} max_line_bytes={max_lb} bytes={n_bytes}"
    )


if __name__ == "__main__":
    main()
