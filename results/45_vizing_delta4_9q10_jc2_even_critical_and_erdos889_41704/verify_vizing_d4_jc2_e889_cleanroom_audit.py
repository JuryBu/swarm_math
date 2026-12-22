#!/usr/bin/env python3
import ast
import hashlib
import itertools
import json
import math
from pathlib import Path
import sys


class CheckError(RuntimeError):
    pass


e889_41704_GATES_13 = (
    (-25, 5, 30, 2),
    (-12, 7, 10, 2),
    (-1, 7, 30, 2),
    (1, 7, 30, 2),
    (12, 7, 10, 2),
    (25, 5, 30, 2),
    (30, 6, 30, 2),
    (30, 18, 30, 1),
    (36, 5, 30, 2),
    (36, 7, 30, 2),
    (36, 35, 30, 1),
    (80, 7, 6, 2),
    (810, 3, 3, 1),
)

e889_41704_R4 = (1, 9699691, 38798761, 58198141)
e889_41704_Q11 = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31)

jc2_crit30_ODD_47 = (
    (432, 13, 2, 861, 5), (441, 613, 147, 880, 461), (484, 13, 2, 966, 5),
    (507, 599, 94, 1012, 284), (529, 659, 88, 1056, 650), (576, 647, 61, 1150, 13),
    (588, 13, 2, 1174, 7), (625, 61, 4, 1248, 53), (675, 37, 11, 1348, 18),
    (676, 541, 242, 1350, 306), (729, 947, 184, 1456, 846), (768, 863, 203, 1534, 248),
    (784, 877, 123, 1566, 863), (841, 673, 13, 1680, 90), (867, 971, 27, 1732, 787),
    (900, 13, 2, 1798, 3), (961, 769, 50, 1920, 399), (972, 1019, 322, 1942, 151),
    (1024, 241, 28, 2046, 145), (1083, 1283, 496, 2164, 273), (1089, 1549, 540, 2176, 1053),
    (1156, 37, 11, 2310, 24), (1200, 1499, 259, 2398, 254), (1225, 13, 2, 2448, 2),
    (1296, 61, 4, 2590, 51), (1323, 1381, 67, 2644, 397), (1369, 1451, 33, 2736, 1175),
    (1444, 109, 30, 2886, 40), (1452, 37, 11, 2901, 4), (1521, 1669, 407, 3040, 1195),
    (1587, 1847, 318, 3172, 1617), (1600, 37, 11, 3198, 36), (1681, 2017, 129, 3360, 221),
    (1728, 2087, 309, 3454, 1606), (1764, 2221, 712, 3526, 1004), (1849, 13, 2, 3696, 2),
    (1875, 13, 2, 3748, 6), (1936, 1549, 540, 3870, 694), (2025, 2437, 89, 4048, 247),
    (2028, 61, 4, 4054, 15), (2116, 1693, 750, 4230, 219), (2187, 13, 2, 4372, 10),
    (2209, 2389, 585, 4416, 2361), (2304, 13, 2, 4606, 4), (2352, 97, 5, 4702, 42),
    (2401, 2711, 1144, 4800, 269), (2500, 2531, 970, 4998, 615),
)

jc2_crit30_SPLIT_50 = (
    (51, 97), (52, 61), (53, 71), (54, 191), (55, 179),
    (56, 107), (57, 97), (58, 191), (59, 131), (60, 191),
    (61, 109), (62, 83), (63, 167), (64, 191), (65, 157),
    (66, 107), (67, 83), (68, 179), (69, 107), (70, 97),
    (71, 193), (72, 107), (73, 239), (74, 109), (75, 157),
    (76, 109), (77, 131), (78, 107), (79, 179), (80, 107),
    (81, 97), (82, 157), (83, 179), (84, 191), (85, 167),
    (86, 263), (87, 157), (88, 191), (89, 157), (90, 193),
    (91, 167), (92, 157), (93, 181), (94, 179), (95, 157),
    (96, 227), (97, 157), (98, 131), (99, 131), (100, 131),
)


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


def ord_mod_prime(a, p):
    require(p >= 3 and (a % p) != 0, "ord_mod_prime invalid input")
    a_mod = a % p
    if a_mod == 1:
        return 1
    res = p - 1
    tmp = res
    d = 2
    pf = []
    while d * d <= tmp:
        if tmp % d == 0:
            pf.append(d)
            while tmp % d == 0:
                tmp //= d
        d += 1
    if tmp > 1:
        pf.append(tmp)
    for q in pf:
        while res % q == 0 and pow(a_mod, res // q, p) == 1:
            res //= q
    return res


def v2_int(n):
    require(n != 0, "v2_int of zero")
    val = abs(n)
    cnt = 0
    while (val & 1) == 0:
        val >>= 1
        cnt += 1
    return cnt


def mod_inv_prime(a, p):
    require(p >= 3, "mod_inv_prime requires odd prime")
    rem = a % p
    require(rem != 0, "mod_inv_prime division by zero")
    return pow(rem, p - 2, p)


def rat_norm(num, den):
    require(den != 0, "rat_norm zero denominator")
    if den < 0:
        num = -num
        den = -den
    if num == 0:
        return (0, 1)
    g = math.gcd(abs(num), den)
    return (num // g, den // g)


def rat_op(a, b, op):
    an, ad = a
    bn, bd = b
    if op == "add":
        return rat_norm(an * bd + bn * ad, ad * bd)
    if op == "sub":
        return rat_norm(an * bd - bn * ad, ad * bd)
    if op == "mul":
        return rat_norm(an * bn, ad * bd)
    if op == "div":
        require(bn != 0, "rat_op division by zero")
        return rat_norm(an * bd, ad * bn)
    raise CheckError("rat_op unknown op")


def qpi_op(x, y, pi2, op):
    x0, x1 = x
    y0, y1 = y
    if op == "add":
        return (rat_op(x0, y0, "add"), rat_op(x1, y1, "add"))
    if op == "sub":
        return (rat_op(x0, y0, "sub"), rat_op(x1, y1, "sub"))
    if op == "mul":
        p00 = rat_op(x0, y0, "mul")
        p11 = rat_op(rat_op(x1, y1, "mul"), (pi2, 1), "mul")
        re = rat_op(p00, p11, "add")
        im = rat_op(rat_op(x0, y1, "mul"), rat_op(x1, y0, "mul"), "add")
        return (re, im)
    if op == "div":
        norm_y = rat_op(
            rat_op(y0, y0, "mul"),
            rat_op(rat_op(y1, y1, "mul"), (pi2, 1), "mul"),
            "sub",
        )
        require(norm_y[0] != 0, "qpi_op zero norm divisor")
        conj_y = (y0, (-y1[0], y1[1]))
        num = qpi_op(x, conj_y, pi2, "mul")
        return (rat_op(num[0], norm_y, "div"), rat_op(num[1], norm_y, "div"))
    raise CheckError("qpi_op unknown op")


def qpi_nu(x):
    INF_NU = 1000000000
    x0, x1 = x
    v0 = INF_NU if x0[0] == 0 else 2 * (v2_int(x0[0]) - v2_int(x0[1]))
    v1 = INF_NU if x1[0] == 0 else 1 + 2 * (v2_int(x1[0]) - v2_int(x1[1]))
    return v0 if v0 < v1 else v1


def cyclotomic_eval_int(f, x_val):
    require(f >= 1 and x_val >= 2, "cyclotomic_eval_int invalid args")
    divs = [d for d in range(1, f + 1) if f % d == 0]
    vals = {}
    for d in divs:
        cur = pow(x_val, d) - 1
        for e in divs:
            if e < d and d % e == 0:
                require(cur % vals[e] == 0, "cyclotomic non-exact division")
                cur //= vals[e]
        vals[d] = cur
    return (vals[f], sum(1 for k in range(1, f + 1) if math.gcd(k, f) == 1))


def gram_cert_verify_3gate(bases, mod_p, exp_e, radius_r, mat_t):
    require(mod_p > 5 and exp_e >= 1 and radius_r >= 1, "gram_cert bad params")
    big_p = pow(mod_p, exp_e)
    p2 = big_p * big_p
    expo = (mod_p - 1) * (big_p // mod_p)
    c_vec = []
    g_all = big_p
    for b in bases:
        require(b % mod_p != 0, "gram_cert base not coprime")
        ci = ((pow(b, expo, p2) - 1) // big_p) % big_p
        c_vec.append(ci)
        g_all = math.gcd(g_all, ci)
    dim = len(bases)
    require(len(mat_t) == dim, "gram_cert row count mismatch")
    for row in mat_t:
        require(len(row) == dim, "gram_cert col count mismatch")
        dot = sum(c_vec[j] * row[j] for j in range(dim))
        if dot % big_p != 0:
            return (False, "gate1_kernel")
    # Bareiss integer determinant for dim in {3, 4}
    m_work = [list(r) for r in mat_t]
    sign = 1
    prev_piv = 1
    for k in range(dim - 1):
        if m_work[k][k] == 0:
            swapped = False
            for r_i in range(k + 1, dim):
                if m_work[r_i][k] != 0:
                    m_work[k], m_work[r_i] = m_work[r_i], m_work[k]
                    sign = -sign
                    swapped = True
                    break
            if not swapped:
                return (False, "gate2_det_zero")
        piv = m_work[k][k]
        for i in range(k + 1, dim):
            for j in range(k + 1, dim):
                num = piv * m_work[i][j] - m_work[i][k] * m_work[k][j]
                require(num % prev_piv == 0, "Bareiss det non-exact")
                m_work[i][j] = num // prev_piv
        prev_piv = piv
    det_abs = abs(sign * m_work[dim - 1][dim - 1])
    expected_idx = big_p // g_all
    if det_abs != expected_idx:
        return (False, "gate2_index")
    # Sequential Gram principal minors D_1, ..., D_dim via Bareiss on G = T * T^T
    gram = [[sum(mat_t[i][t] * mat_t[j][t] for t in range(dim)) for j in range(dim)] for i in range(dim)]
    r2 = radius_r * radius_r
    d_prev = 1
    for sz in range(1, dim + 1):
        sub = [gram[i][:sz] for i in range(sz)]
        p_piv = 1
        d_cur = sub[0][0]
        for k in range(sz - 1):
            pv = sub[k][k]
            if pv <= 0:
                return (False, "gate3_nonpos")
            for i in range(k + 1, sz):
                for j in range(k + 1, sz):
                    sub[i][j] = (pv * sub[i][j] - sub[i][k] * sub[k][j]) // p_piv
            p_piv = pv
            d_cur = sub[sz - 1][sz - 1]
        if d_cur <= r2 * d_prev:
            return (False, "gate3_gram")
        d_prev = d_cur
    return (True, "ok")


def audit_e889_41704_gates_and_aurifeuillean():
    require(len(e889_41704_GATES_13) == 13, "e889_41704 gate count != 13")
    for d, h, cap_g, req_c in e889_41704_GATES_13:
        require(10080 % h == 0 and (10080 // h) % 2 == 0, "10080/h must be even")
        a_abs = abs(d)
        s_vec = []
        for p in (2, 3, 5):
            cnt = 0
            while a_abs % p == 0:
                a_abs //= p
                cnt += 1
            s_vec.append(cnt)
        require(a_abs == 1, "gate |d| must be 30-smooth")
        g12 = math.gcd(12, h)
        for si in s_vec:
            require((7 - si) % g12 == 0, "gate congruence infeasible")
        if d == 810:
            lf = 3
        elif d < 0:
            lf = sum(1 for f in range(1, h + 1) if h % f == 0)
        else:
            lf = sum(1 for f in range(1, 2 * h + 1) if (2 * h) % f == 0 and h % f != 0)
        s_no_new = lf + req_c - 3
        require(s_no_new >= 1, "pigeonhole s = L_f + c - 3 must be >= 1")
    for f in (1, 2, 4, 5, 6, 7, 10, 12, 14, 36, 70):
        for x_val in (30, 60):
            phi_val, deg_phi = cyclotomic_eval_int(f, x_val)
            require((1 << deg_phi) * abs(phi_val) > pow(x_val, deg_phi), "Phi_f lower bound failed")
        if f % 7 == 0:
            for k in range(1, 45):
                pv, _ = cyclotomic_eval_int(f, 30 * k)
                require(pv % 49 != 0, "LTE v_7(Phi_f(30k)) exceeded 1")
    for y_val in range(1, 80):
        f_minus = 3 * y_val * y_val - 3 * y_val + 1
        f_plus = 3 * y_val * y_val + 3 * y_val + 1
        f_two = 3 * y_val * y_val + 1
        require(f_minus * f_plus == 9 * (y_val ** 4) - 3 * y_val * y_val + 1, "Aurifeuillean split identity failed")
        require(math.gcd(f_minus, f_plus) == 1 and math.gcd(f_two, f_minus * f_plus) == 1, "Aurifeuillean gcd != 1")
        require(4 * f_minus - 3 * y_val * y_val == (3 * y_val - 2) ** 2, "Aurifeuillean half bound identity failed")
        require(4 * f_minus > 3 * y_val * y_val, "Aurifeuillean half lower bound failed")
    for box_b in (0, 1, 37, 731, 871, 1700):
        lhs_sq = (12 * box_b + 7) ** 2 + 99
        rhs_sq = (12 * box_b + 60) ** 2
        require(rhs_sq - lhs_sq == 1272 * box_b + 3452 and lhs_sq < rhs_sq, "4D norm bound failed")
    for w_val in (1, 2, 3, 5, 30):
        p_four = (
            (2 * w_val * w_val - 2 * w_val + 1)
            * (2 * w_val * w_val + 2 * w_val + 1)
            * (4 * (w_val ** 4) - 4 * (w_val ** 3) + 2 * w_val * w_val - 2 * w_val + 1)
            * (4 * (w_val ** 4) + 4 * (w_val ** 3) + 2 * w_val * w_val + 2 * w_val + 1)
        )
        require(p_four == 64 * (w_val ** 12) + 1, "64w^12+1 4-factor identity failed")
    # Real 3D & 4D 3-gate Gram-Schmidt certificates on p=1873 at B=731 (R=12*731+60=8832) + isolated negative controls
    b3_1873 = [
        [282933, 2374, -23667],
        [-157394, -69759, -199267],
        [-53447, -323876, 190986],
    ]
    b4_1873 = [
        [152098, -159363, 119325, 207948],
        [-343828, -244454, -76267, -100570],
        [261427, -288383, -459759, -393967],
        [102556, -56124, 606407, -588541],
    ]
    ok_g3, tag_g3 = gram_cert_verify_3gate((2, 3, 5), 1873, 5, 8832, b3_1873)
    ok_g4, tag_g4 = gram_cert_verify_3gate((2, 3, 5, 7), 1873, 7, 8832, b4_1873)
    require(ok_g3 and tag_g3 == "ok" and ok_g4 and tag_g4 == "ok", "1873 3D/4D Gram certificate failed")
    # Isolated negative controls: orthogonal col-0 sign flip -> gate1 only; row-0 x2 -> gate2 only; SL_3 shear -> gate3 only
    bad_g1 = [[-r_v[0], r_v[1], r_v[2]] for r_v in b3_1873]
    bad_g2 = [[2 * x for x in b3_1873[0]], b3_1873[1], b3_1873[2]]
    bad_g3 = [[b3_1873[0][t] + 100000 * b3_1873[2][t] for t in range(3)], b3_1873[1], b3_1873[2]]
    ok1, t1 = gram_cert_verify_3gate((2, 3, 5), 1873, 5, 8832, bad_g1)
    ok2, t2 = gram_cert_verify_3gate((2, 3, 5), 1873, 5, 8832, bad_g2)
    ok3, t3 = gram_cert_verify_3gate((2, 3, 5), 1873, 5, 8832, bad_g3)
    require((not ok1 and t1 == "gate1_kernel") and (not ok2 and t2 == "gate2_index") and (not ok3 and t3 == "gate3_gram"),
            "Gram 3-gate negative controls failed")
    return 13


def e889_41704_build_prime_boards():
    primes_5000 = [p for p in range(2, 5001) if is_prime_int(p)]
    by_l = {0: [2, 3, 5]}
    for p in primes_5000:
        if p in (2, 3, 5):
            continue
        l_ord = math.lcm(
            ord_mod_prime(pow(2, 10080, p), p),
            ord_mod_prime(pow(3, 10080, p), p),
            ord_mod_prime(pow(5, 10080, p), p),
        )
        by_l.setdefault(l_ord, []).append(p)
    p840_odd = sorted(by_l[1])
    require(len(p840_odd) == 28, "p840_odd count != 28")
    p150 = sorted(by_l[0] + p840_odd + [p for q in e889_41704_Q11 for p in by_l[q]])
    require(len(p150) == 150, "P_150 count != 150")
    p71 = sorted(
        p
        for idx, q1 in enumerate(e889_41704_Q11)
        for q2 in e889_41704_Q11[idx + 1:]
        for p in by_l.get(q1 * q2, ())
    )
    require(len(p71) == 71, "2-factor prime supplement != 71")
    p221 = sorted(p150 + p71)
    require(len(p221) == 221, "P_221 count != 221")
    outer_154 = {l_ord: sorted(ps) for l_ord, ps in by_l.items() if l_ord >= 37 and is_prime_int(l_ord)}
    require(len(outer_154) == 154 and sum(len(v) for v in outer_154.values()) == 342, "outer_154 mismatch")
    return {"by_l": by_l, "p840_odd": p840_odd, "p150": p150, "p221": p221, "outer_154": outer_154}


def audit_e889_41704_witnesses(boards):
    big_m = 223092870
    p150 = boards["p150"]
    p221 = boards["p221"]

    # Helper vote distribution on 120 old non-center columns
    w_e889_47328 = (25365498170880, 160742384641680, 61803680069814)
    w_esc = (77735426593440, 82484644863840, 57570623346534)
    for u, v, t in (w_e889_47328, w_esc):
        m_mod_M = (pow(30, 7, big_m) * pow(2, 12 * u, big_m) * pow(3, 12 * v, big_m) * pow(5, 12 * t, big_m)) % big_m
        require((m_mod_M - 29) % big_m == 1, "witness n != 1 mod M")
        require(math.gcd(1 + 2 * u, math.gcd(1 + 2 * v, 1 + 2 * t)) == 1, "witness odd exponent gcd != 1")

    dist_results = []
    for uvt in (w_e889_47328, w_esc):
        u, v, t = uvt
        for pset in (p150, p221):
            c0 = c1 = c2 = c3 = 0
            for j in range(121):
                if j == 29:
                    continue
                d = j - 29
                k_thr = 0 if d <= 10 else d - 10
                vc = 0
                for p in pset:
                    if p <= k_thr:
                        continue
                    if p in (2, 3, 5):
                        if d % p == 0:
                            vc += 1
                    else:
                        mm = (pow(30, 7, p) * pow(2, 12 * u, p) * pow(3, 12 * v, p) * pow(5, 12 * t, p)) % p
                        if (mm + d) % p == 0:
                            vc += 1
                if vc == 0:
                    c0 += 1
                elif vc == 1:
                    c1 += 1
                elif vc == 2:
                    c2 += 1
                else:
                    c3 += 1
            dist_results.append((c0, c1, c2, c3))
    require(dist_results[0] == (55, 36, 29, 0) and dist_results[1] == (53, 37, 30, 0), "e889_47328 witness vote counts mismatch")
    require(dist_results[2] == (50, 44, 26, 0) and dist_results[3] == (47, 47, 26, 0), "escaping witness vote counts mismatch")

    # e889_47328 witness: 1873 | m + 810 (period 156, fiber (36,36,150)) and j=267 four primes > 228
    u1, v1, t1 = w_e889_47328
    require(1873 in boards["by_l"][13], "1873 not in q=13 board")
    m_1873 = (pow(30, 7, 1873) * pow(2, 12 * u1, 1873) * pow(3, 12 * v1, 1873) * pow(5, 12 * t1, 1873)) % 1873
    require((m_1873 + 810) % 1873 == 0, "1873 does not divide m+810")
    per_1873 = math.lcm(
        ord_mod_prime(pow(2, 12, 1873), 1873),
        ord_mod_prime(pow(3, 12, 1873), 1873),
        ord_mod_prime(pow(5, 12, 1873), 1873),
    )
    require(per_1873 == 156 and (u1 % 156, v1 % 156, t1 % 156) == (36, 36, 150), "1873 period/fiber mismatch")
    j267_primes = (643, 647, 2897, 3469)
    j267_pers = []
    for p in j267_primes:
        require(is_prime_int(p) and p > 228, "j=267 prime invalid")
        mm = (pow(30, 7, p) * pow(2, 12 * u1, p) * pow(3, 12 * v1, p) * pow(5, 12 * t1, p)) % p
        require((mm + 238) % p == 0, "j=267 prime does not divide n+267")
        j267_pers.append(math.lcm(ord_mod_prime(pow(2, 12, p), p), ord_mod_prime(pow(3, 12, p), p), ord_mod_prime(pow(5, 12, p), p)))
    require(tuple(j267_pers) == (107, 323, 724, 289), "j=267 periods mismatch")
    require(math.lcm(9240, *j267_pers) == 982620380280, "j=267 fiber lcm mismatch")

    # §5 escaping witness checks
    u2, v2, t2 = w_esc
    require((u2 % 840, v2 % 840, t2 % 840) == (0, 240, 774), "escaping witness parent != (0,240,774)")
    hits_d30 = [p for p in p221 if p > 20 and p not in (2, 3, 5) and (pow(30, 7, p) * pow(2, 12 * u2, p) * pow(3, 12 * v2, p) * pow(5, 12 * t2, p) + 30) % p == 0]
    hits_d36 = [p for p in p221 if p > 26 and p not in (2, 3, 5) and (pow(30, 7, p) * pow(2, 12 * u2, p) * pow(3, 12 * v2, p) * pow(5, 12 * t2, p) + 36) % p == 0]
    hits_d810 = [p for p in p221 if p > 800 and p not in (2, 3, 5) and (pow(30, 7, p) * pow(2, 12 * u2, p) * pow(3, 12 * v2, p) * pow(5, 12 * t2, p) + 810) % p == 0]
    require(hits_d30 == [61] and hits_d36 == [] and hits_d810 == [], "escaping witness gate hits mismatch")
    for p in range(229, 5001):
        if is_prime_int(p):
            mm = (pow(30, 7, p) * pow(2, 12 * u2, p) * pow(3, 12 * v2, p) * pow(5, 12 * t2, p)) % p
            require((mm + 238) % p != 0, "escaping witness unexpectedly hit at j=267")
    for p in (2, 41, 853, 3943):
        require(is_prime_int(p), "j=3 witness not prime")
        if p == 2:
            require((-26) % 2 == 0, "2 | n+3 failed")
        else:
            mm = (pow(30, 7, p) * pow(2, 12 * u2, p) * pow(3, 12 * v2, p) * pow(5, 12 * t2, p)) % p
            require((mm - 26) % p == 0, "j=3 4-prime witness failed")
    return True


def e889_41704_ln1p_lb_rat(num, den):
    require(den > 0 and num >= 0, "e889_41704_ln1p_lb_rat invalid args")
    if num == 0:
        return (0, 1)
    y = rat_norm(num, 2 * den + num)
    y2 = rat_op(y, y, "mul")
    cur = y
    acc = (0, 1)
    for i in range(12):
        term = rat_op(cur, (1, 2 * i + 1), "mul")
        acc = rat_op(acc, term, "add")
        cur = rat_op(cur, y2, "mul")
    return rat_op((2, 1), acc, "mul")


def e889_41704_reconstruct_parents_and_gates(boards):
    by_l = boards["by_l"]
    p840_122 = []
    for p in boards["p840_odd"]:
        l_12 = math.lcm(ord_mod_prime(pow(2, 12, p), p), ord_mod_prime(pow(3, 12, p), p), ord_mod_prime(pow(5, 12, p), p))
        vm = [0] * p
        for j in range(121):
            if j != 29 and p > (0 if j <= 39 else j - 39):
                vm[(29 - j) % p] |= (1 << j)
        if p > 800:
            vm[(-810) % p] |= (1 << 121)
        p840_122.append((
            p, l_12, pow(30, 7, p),
            [pow(2, 12 * x, p) for x in range(840)],
            [pow(3, 12 * x, p) for x in range(840)],
            [pow(5, 12 * x, p) for x in range(840)],
            vm,
        ))
    r23_122 = {}
    for r in e889_41704_R4:
        m1 = m2 = 0
        for j in range(121):
            if j == 29:
                continue
            k_thr = 0 if j <= 39 else j - 39
            c = sum(1 for p in (2, 3, 5) if p > k_thr and (j - 29) % p == 0) + (1 if (23 > k_thr and (r + j) % 23 == 0) else 0)
            if c >= 1:
                m1 |= (1 << j)
            if c >= 2:
                m2 |= (1 << j)
        r23_122[r] = (m1, m2)
    p_60 = [info for info in p840_122 if 60 % info[1] == 0]
    p_120 = [info for info in p840_122 if 120 % info[1] == 0 and 60 % info[1] != 0]
    p_840 = [info for info in p840_122 if 120 % info[1] != 0]
    m121 = (1 << 121) - 1

    v60 = []
    for u in range(60):
        for v in range(60):
            for t in range(60):
                if u % 5 == 2 and v % 5 == 2 and t % 5 == 2:
                    continue
                if any((pow(30, 7, p) * pow(2, 12 * u, p) * pow(3, 12 * v, p) * pow(5, 12 * t, p) - 30) % p != 0 for p in (11, 17, 19)):
                    continue
                a = b = 0
                dead = False
                for p, _, h0, p2, p3, p5, vm in p_60:
                    g = vm[(h0 * p2[u] * p3[v] * p5[t]) % p]
                    if b & g & m121:
                        dead = True
                        break
                    b |= a & g
                    a |= g
                if not dead:
                    v60.append((u, v, t, a, b))

    v120_r = []
    for u0, v0, t0_v, a0, b0 in v60:
        for du in (0, 60):
            u = u0 + du
            for dv in (0, 60):
                v = v0 + dv
                for dt in (0, 60):
                    t = t0_v + dt
                    a, b = a0, b0
                    dead = False
                    for p, _, h0, p2, p3, p5, vm in p_120:
                        g = vm[(h0 * p2[u] * p3[v] * p5[t]) % p]
                        if b & g & m121:
                            dead = True
                            break
                        b |= a & g
                        a |= g
                    if dead:
                        continue
                    is_c3 = (u % 3 == 1 and v % 3 == 1 and t % 3 == 1)
                    alive_rs = []
                    for r in e889_41704_R4:
                        ra, rb = r23_122[r]
                        if ((b & ra) | (a & rb)) & m121:
                            continue
                        fa = a | ra
                        fb = b | rb | (a & ra)
                        vc59 = 2 if ((fb >> 59) & 1) else (1 if ((fa >> 59) & 1) else 0)
                        if vc59 >= 2 or (is_c3 and vc59 >= 1):
                            continue
                        alive_rs.append((r, ra, rb))
                    if alive_rs:
                        v120_r.append((u, v, t, is_c3, a, b, alive_rs))

    p2017_h = pow(30, 7, 2017)
    p2017_2 = [pow(2, 12 * x, 2017) for x in range(840)]
    p2017_3 = [pow(3, 12 * x, 2017) for x in range(840)]
    p2017_5 = [pow(5, 12 * x, 2017) for x in range(840)]
    p2521_h = pow(30, 7, 2521)
    p2521_2 = [pow(2, 12 * x, 2521) for x in range(840)]
    p2521_3 = [pow(3, 12 * x, 2521) for x in range(840)]
    p2521_5 = [pow(5, 12 * x, 2521) for x in range(840)]

    parents_47328 = []
    for u0, v0, t0_v, is_c3, a120, b120, alive_rs in v120_r:
        for ku in range(7):
            u = u0 + 120 * ku
            u7 = (u % 7 == 3)
            c2017_u = (p2017_h * p2017_2[u]) % 2017
            c2521_u = (p2521_h * p2521_2[u]) % 2521
            for kv in range(7):
                v = v0 + 120 * kv
                uv7 = u7 and (v % 7 == 3)
                c2017_uv = (c2017_u * p2017_3[v]) % 2017
                c2521_uv = (c2521_u * p2521_3[v]) % 2521
                uv_p = [((h0 * p2[u] * p3[v]) % p, p5, p, vm) for p, _, h0, p2, p3, p5, vm in p_840]
                for kt in range(7):
                    t = t0_v + 120 * kt
                    if uv7 and (t % 7 == 3):
                        continue
                    if (c2017_uv * p2017_5[t] + 810) % 2017 == 0:
                        continue
                    if (c2521_uv * p2521_5[t] + 810) % 2521 == 0:
                        continue
                    a, b = a120, b120
                    dead = False
                    for cuv, p5, p, vm in uv_p:
                        g = vm[(cuv * p5[t]) % p]
                        if b & g & m121:
                            dead = True
                            break
                        b |= a & g
                        a |= g
                    if dead:
                        continue
                    for r, ra, rb in alive_rs:
                        if ((b & ra) | (a & rb)) & m121:
                            continue
                        fa = a | ra
                        fb = b | rb | (a & ra)
                        vc59 = 2 if ((fb >> 59) & 1) else (1 if ((fa >> 59) & 1) else 0)
                        if vc59 >= 2 or (is_c3 and vc59 >= 1):
                            continue
                        parents_47328.append((u, v, t, r, is_c3, fa, fb))
    require(len(parents_47328) == 47328, "reconstructed mod-840 parents != 47328")

    board_small = {}
    for q in (2, 3, 5, 7, 11, 13):
        p_items = []
        for p in by_l[q]:
            if p == 23:
                continue
            vm = [0] * p
            for j in range(121):
                if j != 29 and p > (0 if j <= 39 else j - 39):
                    vm[(29 - j) % p] |= (1 << j)
            p_items.append((
                p, pow(30, 7, p),
                [pow(2, 12 * x, p) for x in range(840)],
                [pow(3, 12 * x, p) for x in range(840)],
                [pow(5, 12 * x, p) for x in range(840)],
                [pow(2, 10080 * i, p) for i in range(q)],
                [pow(3, 10080 * i, p) for i in range(q)],
                [pow(5, 10080 * i, p) for i in range(q)],
                vm,
            ))
        board_small[q] = p_items
    xt23 = [pow(2, 10080 * i, 23) for i in range(11)]
    yt23 = [pow(3, 10080 * i, 23) for i in range(11)]
    zt23 = [pow(5, 10080 * i, 23) for i in range(11)]
    p2_23 = [pow(2, 12 * x, 23) for x in range(840)]
    p3_23 = [pow(3, 12 * x, 23) for x in range(840)]
    p5_23 = [pow(5, 12 * x, 23) for x in range(840)]
    h0_23 = pow(30, 7, 23)

    cb4 = {(384, 444, 630, 9699691), (174, 24, 210, 9699691), (804, 444, 630, 9699691), (594, 24, 210, 9699691)}
    sb_empty = 0
    cb_found = 0
    old_45724 = []
    for u0, v0, t0_v, r, is_c3, fa, fb in parents_47328:
        fa0 = fa & m121
        fb0 = fb & m121
        ok_all_q = True
        for q in (2, 3, 5, 7, 11, 13):
            m0s = [(p, (h0 * p2[u0] * p3[v0] * p5[t0_v]) % p, xt, yt, zt, vm) for p, h0, p2, p3, p5, xt, yt, zt, vm in board_small[q]]
            forb = None
            if q == 3 and is_c3:
                forb = (((1 + 2 * u0) // 3) % 3, ((1 + 2 * v0) // 3) % 3, ((1 + 2 * t0_v) // 3) % 3)
            elif q >= 11:
                inv = mod_inv_prime(1680, q)
                forb = ((-(1 + 2 * u0) * inv) % q, (-(1 + 2 * v0) * inv) % q, (-(1 + 2 * t0_v) * inv) % q)
            m0_23 = (h0_23 * p2_23[u0] * p3_23[v0] * p5_23[t0_v]) % 23 if q == 11 else 0
            targ23 = (r + 29) % 23
            found_q = False
            for i in range(q):
                for j in range(q):
                    for k in range(q):
                        if forb is not None and (i, j, k) == forb:
                            continue
                        if q == 11 and (m0_23 * xt23[i] * yt23[j] * zt23[k]) % 23 != targ23:
                            continue
                        ca, cb = fa0, fb0
                        ok_d = True
                        for p, m0, xt, yt, zt, vm in m0s:
                            g = vm[(m0 * xt[i] * yt[j] * zt[k]) % p]
                            if cb & g:
                                ok_d = False
                                break
                            cb |= ca & g
                            ca |= g
                        if ok_d:
                            found_q = True
                            break
                    if found_q:
                        break
                if found_q:
                    break
            if not found_q:
                ok_all_q = False
                break
        if not ok_all_q:
            sb_empty += 1
        elif (u0, v0, t0_v, r) in cb4:
            cb_found += 1
        else:
            old_45724.append((u0, v0, t0_v, r, is_c3, fa, fb))
    require(sb_empty == 1600 and cb_found == 4 and len(old_45724) == 45724, "e889_47328 [1600,4,45724] split mismatch")

    gate_s = {}
    for g_row in e889_41704_GATES_13:
        a_abs = abs(g_row[0])
        sv = []
        for p in (2, 3, 5):
            cnt = 0
            while a_abs % p == 0:
                a_abs //= p
                cnt += 1
            sv.append(cnt)
        gate_s[g_row] = tuple(sv)

    closed_r = {r: [0, 0] for r in e889_41704_R4}
    rem_r = {r: [0, 0] for r in e889_41704_R4}
    for u, v, t, r, is_c3, fa, fb in old_45724:
        e1, e2, e3 = 7 + 12 * u, 7 + 12 * v, 7 + 12 * t
        sa, sb = fa, fb
        is_closed = False
        for g_row in e889_41704_GATES_13:
            d, h, cap_g, req_c = g_row
            s1, s2, s3 = gate_s[g_row]
            h_ex = math.gcd(10080, math.gcd(e1 - s1, math.gcd(e2 - s2, e3 - s3)))
            if h_ex != h:
                continue
            gg = (2 if ((e1 - s1) // h) % 2 else 1) * (3 if ((e2 - s2) // h) % 2 else 1) * (5 if ((e3 - s3) // h) % 2 else 1)
            if gg != cap_g:
                continue
            bit = 1 << (121 if d == 810 else (d + 29))
            for _ in range(3 - req_c):
                if sb & bit:
                    is_closed = True
                sb |= sa & bit
                sa |= bit
        if is_closed:
            closed_r[r][1 if is_c3 else 0] += 1
        else:
            rem_r[r][1 if is_c3 else 0] += 1

    require(closed_r[1] == [924, 72] and rem_r[1] == [10992, 1708], "Table 1 r=1 mismatch")
    require(closed_r[9699691] == [788, 176] and rem_r[9699691] == [10952, 1984], "Table 1 r=9699691 mismatch")
    require(closed_r[38798761] == [924, 0] and rem_r[38798761] == [5212, 0], "Table 1 r=38798761 mismatch")
    require(closed_r[58198141] == [1008, 128] and rem_r[58198141] == [8920, 1936], "Table 1 r=58198141 mismatch")

    # Verify outer layer union-bound count = 147 and q=67 +839 range = [48, 62] on old_45724
    uvt_uniq = sorted(set((row[0], row[1], row[2]) for row in old_45724))
    ub_147 = 0
    for q, ps in sorted(boards["outer_154"].items()):
        max_coset_sum = 0
        for p in ps:
            cc = {}
            for j in range(121):
                if j != 29 and p > (0 if j <= 39 else j - 39):
                    mh = (29 - j) % p
                    if mh != 0:
                        k_c = pow(mh, q, p)
                        cc[k_c] = cc.get(k_c, 0) + 1
            if p > 800:
                k8 = pow((-810) % p, q, p)
                cc[k8] = cc.get(k8, 0) + 1
            max_coset_sum += max(cc.values()) if cc else 0
        if max_coset_sum < q:
            ub_147 += 1
        else:
            tabs = []
            for p in ps:
                cc = {}
                for j in range(121):
                    if j != 29 and p > (0 if j <= 39 else j - 39):
                        mh = (29 - j) % p
                        if mh != 0:
                            k_c = pow(mh, q, p)
                            cc[k_c] = cc.get(k_c, 0) + 1
                if p > 800:
                    k8 = pow((-810) % p, q, p)
                    cc[k8] = cc.get(k8, 0) + 1
                o8 = [0] * p
                for m in range(1, p):
                    o8[m] = cc.get(pow(m, q, p), 0)
                tabs.append((
                    p, pow(30, 7, p),
                    [pow(2, 12 * x, p) for x in range(840)],
                    [pow(3, 12 * x, p) for x in range(840)],
                    [pow(5, 12 * x, p) for x in range(840)],
                    o8,
                ))
            e_vals = [sum(o8[(h0 * p2[u] * p3[v] * p5[t]) % p] for p, h0, p2, p3, p5, o8 in tabs) for u, v, t in uvt_uniq]
            if max(e_vals) < q:
                ub_147 += 1
            if q == 67:
                require(min(e_vals) == 48 and max(e_vals) == 62, "q=67 +839 hit range != [48,62]")
    require(ub_147 == 147, "outer union-bound layer count != 147")
    return old_45724


def audit_e889_41704_roots_and_gcd3(old_45724):
    old_set = set((row[0], row[1], row[2], row[3]) for row in old_45724)
    uv_to_t60 = {}
    for u in range(60):
        for v in range(60):
            for t in range(60):
                if all((pow(30, 7, p) * pow(2, 12 * u, p) * pow(3, 12 * v, p) * pow(5, 12 * t, p) - 30) % p == 0 for p in (11, 17, 19)):
                    uv_to_t60[(u, v)] = t
    lim1700 = 1 << 1700
    lim871 = 1 << 871
    rmap = {1: 1, 16: 9699691, 15: 38798761, 22: 58198141}
    pow5_60 = pow(5, 60)
    h0_23 = pow(30, 7, 23)
    p23_2 = [pow(2, 12 * i, 23) for i in range(11)]
    p23_3 = [pow(3, 12 * i, 23) for i in range(11)]
    p23_5 = [pow(5, 12 * i, 23) for i in range(11)]

    r871 = []
    r1700 = []
    u = 0
    wu = 1
    while wu < lim1700:
        v = 0
        wuv = wu
        while wuv < lim1700:
            t_m60 = uv_to_t60.get((u % 60, v % 60))
            if t_m60 is not None:
                b23 = (h0_23 * p23_2[u % 11] * p23_3[v % 11]) % 23
                t = t_m60
                w = wuv * pow(5, t_m60)
                while w < lim1700:
                    r = rmap.get(((b23 * p23_5[t % 11]) - 29) % 23)
                    if r is not None and (u % 840, v % 840, t % 840, r) in old_set:
                        r1700.append(w)
                        if w < lim871:
                            r871.append(w)
                    t += 60
                    w *= pow5_60
            v += 1
            wuv *= 3
        u += 1
        wu *= 2
    require(len(r871) == 225 and sum(w % 1000003 for w in r871) == 113209755, "B=871 225 roots/checksum mismatch")
    require(len(r1700) == 1607 and sum(w % 1000003 for w in r1700) == 792423226, "B=1700 1607 roots/checksum mismatch")

    p131 = [p for p in range(2, 132) if is_prime_int(p)]
    p251 = [p for p in range(2, 252) if is_prime_int(p)]
    h_big = pow(30, 7)
    for w_list, plist in ((r871, p131), (r1700, p251)):
        for w in w_list:
            n_val = h_big * pow(w, 12) - 29
            killed = False
            for j in range(40):
                if j == 29:
                    continue
                val = n_val + j
                cnt = 0
                for p in plist:
                    if val % p == 0:
                        cnt += 1
                        while val % p == 0:
                            val //= p
                        if cnt == 3:
                            if val > 1:
                                killed = True
                            break
                if killed:
                    break
            require(killed, "low-segment root escaped 4-prime window check")

    # §4 common-3 five-factor identity and per-parent 6,004 x 5 Yu bound J_w = 81
    for z_v in (3, 6, 30, 90):
        prod_5 = (
            (z_v ** 2 + 3)
            * (z_v ** 2 - 3 * z_v + 3)
            * (z_v ** 2 + 3 * z_v + 3)
            * (z_v ** 6 - 9 * (z_v ** 3) + 27)
            * (z_v ** 6 + 9 * (z_v ** 3) + 27)
        )
        require(prod_5 == pow(z_v, 18) + pow(3, 9), "Z^18+3^9 5-factor identity failed")
    require(4 * (3 ** 2) < (1 << 6) and 4 * (3 ** 4) < (1 << 10) and 4 * (3 ** 6) < (1 << 14), "s0 = 6,10,14 bound failed")

    c3_rows = [row for row in old_45724 if row[4]]
    require(len(c3_rows) == 6004, "common-3 old count != 6004")
    c3_abc = sorted(set(((row[0] - 1) // 3, (row[1] - 1) // 3, (row[2] - 1) // 3) for row in c3_rows))
    ln2_lb = e889_41704_ln1p_lb_rat(1, 1)
    ln1p_tab = [e889_41704_ln1p_lb_rat(j, 256) for j in range(256)]
    k_lim = 590480
    sieve = bytearray(b"\x01") * (k_lim + 1)
    sieve[0] = sieve[1] = 0
    r_lim = math.isqrt(k_lim)
    for i in range(2, r_lim + 1):
        if sieve[i]:
            sieve[i * i:k_lim + 1:i] = b"\x00" * (((k_lim - i * i) // i) + 1)
    primes_k = [p for p in range(5, k_lim + 1) if sieve[p] and p % 6 == 1]

    cnt_ind_ab = 0
    cnt_ind_c = 0
    by_m = {}
    scale_s = 1 << 40
    for p in primes_k:
        g4 = math.gcd(4, p - 1)
        l4 = (p - 1) // g4
        t4 = p - 1 if (l4 & 1) else 1
        if pow(300, l4, p) == t4:
            cnt_ind_ab += 1
            if p % 18 == 1:
                cnt_ind_c += 1
        g = math.gcd(1120, p - 1)
        l_exp = (p - 1) // g
        m_mod = g // math.gcd(g, 4)
        k_bit = p.bit_length() - 1
        j_idx = ((p << 8) >> k_bit) - 256
        ln_p_lb = rat_op(rat_op((k_bit, 1), ln2_lb, "mul"), ln1p_tab[j_idx], "add")
        den_s = (ln_p_lb[0] * scale_s) // ln_p_lb[1]
        wt = ((p * scale_s) + den_s - 1) // den_s
        by_m.setdefault(m_mod, []).append((p, l_exp, wt))
    require(cnt_ind_ab == 18107 and cnt_ind_c == 6031, "parent-independent prime counts != 18107 / 6031")

    tot_ab = [0] * len(c3_abc)
    tot_c = [0] * len(c3_abc)
    for m_mod, plist in by_m.items():
        triples_m = sorted(set((a % m_mod, b % m_mod, c % m_mod) for a, b, c in c3_abc))
        t_idx = {tr: idx for idx, tr in enumerate(triples_m)}
        wm_ab = [0] * len(triples_m)
        wm_c = [0] * len(triples_m)
        for p, l_exp, wt in plist:
            targ = p - 1 if (l_exp & 1) else 1
            c0 = pow(300, l_exp, p)
            is18 = (p % 18 == 1)
            p2 = [pow(2, 4 * l_exp * x, p) for x in range(m_mod)]
            p3 = [pow(3, 4 * l_exp * x, p) for x in range(m_mod)]
            p5 = [pow(5, 4 * l_exp * x, p) for x in range(m_mod)]
            for idx, (am, bm, cm) in enumerate(triples_m):
                if (c0 * p2[am] * p3[bm] * p5[cm]) % p == targ:
                    wm_ab[idx] += wt
                    if is18:
                        wm_c[idx] += wt
        for i, (a, b, c) in enumerate(c3_abc):
            idx = t_idx[(a % m_mod, b % m_mod, c % m_mod)]
            tot_ab[i] += wm_ab[idx]
            tot_c[i] += wm_c[idx]
    max_ab = max(tot_ab)
    max_cc = max(tot_c)
    require(max_ab == 246000328 and max_cc == 82603851, "6004x5 per-parent max weights mismatch")

    yu_c = 303787474701063
    pairs_spec = ((4, 6, max_ab, 412472613), (4, 6, max_ab, 412472613), (8, 10, max_ab, 412472613),
                  (8, 10, max_ab, 412472613), (12, 14, max_cc, 137897375))
    j_ind = []
    j_par = []
    for deg_d, s0, w_par, w_ind in pairs_spec:
        ji = next(jv for jv in range(70, 90) if 2 * deg_d * (1 << jv) > 3 * s0 + 3 * yu_c * w_ind * (jv + 5))
        jp = next(jv for jv in range(70, 90) if 2 * deg_d * (1 << jv) > 3 * s0 + 3 * yu_c * w_par * (jv + 5))
        j_ind.append(ji)
        j_par.append(jp)
    require(tuple(j_ind) == (82, 82, 81, 81, 79), "parent-independent J bounds != (82,82,81,81,79)")
    require(tuple(j_par) == (81, 81, 80, 80, 78) and max(j_par) == 81, "per-parent J bounds != (81,81,80,80,78)")
    return (len(r871), len(r1700), max(j_par))


def vizing_partial_matchings(n):
    require(n >= 0, "vizing_partial_matchings negative n")
    res = []
    stack = [(0, ())]
    while stack:
        used, cur = stack.pop()
        first = -1
        for i in range(n):
            if not ((used >> i) & 1):
                first = i
                break
        if first == -1:
            res.append(cur)
            continue
        for j in range(n - 1, first, -1):
            if not ((used >> j) & 1):
                stack.append((used | (1 << first) | (1 << j), cur + ((first, j),)))
        stack.append((used | (1 << first), cur))
    return res


def vizing_rg_orbits(k, max_colors):
    require(k >= 0 and max_colors >= 2, "vizing_rg_orbits invalid args")
    out = [()]
    for _ in range(k):
        nxt_out = []
        for cur in out:
            mx = -1
            for c in cur:
                if c > mx:
                    mx = c
            lim = mx + 2 if mx + 1 < max_colors else max_colors
            for c in range(lim):
                nxt_out.append(cur + (c,))
        out = nxt_out
    return out


def vizing_d4_gen_cores(r):
    require(1 <= r <= 5, "vizing_d4_gen_cores r out of range")
    y_len = r - 1
    y_choices = []
    for k in (2, 3):
        if k <= r:
            for comb in itertools.combinations(range(r), k):
                m = 0
                for i in comb:
                    m |= (1 << i)
                y_choices.append(m)
    all_perms = list(itertools.permutations(range(r)))
    y_canons = set()
    for y_mult in itertools.combinations_with_replacement(y_choices, y_len):
        hall_ok = True
        for mask in range(1, 1 << y_len):
            sz = 0
            uni = 0
            for i in range(y_len):
                if (mask >> i) & 1:
                    sz += 1
                    uni |= y_mult[i]
            if bin(uni).count("1") < sz + 1:
                hall_ok = False
                break
        if not hall_ok:
            continue
        best_y = None
        for perm in all_perms:
            rem = []
            for m in y_mult:
                nm = 0
                for i in range(r):
                    if (m >> i) & 1:
                        nm |= (1 << perm[i])
                rem.append(nm)
            t_y = tuple(sorted(rem))
            if best_y is None or t_y < best_y:
                best_y = t_y
        y_canons.add(best_y)

    cores = set()
    for yc in sorted(y_canons):
        deg = [0] * r
        for m in yc:
            for i in range(r):
                if (m >> i) & 1:
                    deg[i] += 1
        rem_cap = [4 - d for d in deg]
        if any(d < 0 or d > 4 for d in rem_cap):
            continue
        stabs = []
        for perm in all_perms:
            rem = []
            for m in yc:
                nm = 0
                for i in range(r):
                    if (m >> i) & 1:
                        nm |= (1 << perm[i])
                rem.append(nm)
            if tuple(sorted(rem)) == yc:
                stabs.append(perm)
        row_opts = [list(itertools.combinations(range(4), rem_cap[i])) for i in range(r)]
        stack = [(0, (0, 0, 0, 0), (0, 0, 0, 0))]
        while stack:
            idx, xc, xd = stack.pop()
            if idx == r:
                xp = ((xc[0], xc[1]), (xc[2], xc[3]))
                best_x = None
                for perm in stabs:
                    rp_list = []
                    for pair in xp:
                        rp = []
                        for m in pair:
                            nm = 0
                            for i in range(r):
                                if (m >> i) & 1:
                                    nm |= (1 << perm[i])
                            rp.append(nm)
                        rp_list.append((min(rp[0], rp[1]), max(rp[0], rp[1])))
                    rt = (min(rp_list[0], rp_list[1]), max(rp_list[0], rp_list[1]))
                    if best_x is None or rt < best_x:
                        best_x = rt
                cores.add((yc, best_x))
                continue
            bit = 1 << idx
            for opt in row_opts[idx]:
                if any(xd[c] >= 2 for c in opt):
                    continue
                nxc = list(xc)
                nxd = list(xd)
                for c in opt:
                    nxc[c] |= bit
                    nxd[c] += 1
                stack.append((idx + 1, tuple(nxc), tuple(nxd)))
    return sorted(cores)


def vizing_d4_solve_takeover(core, r, pairs_y, orbits_cache):
    yc, x_pairs = core
    x_cols = (x_pairs[0][0], x_pairs[0][1], x_pairs[1][0], x_pairs[1][1])
    y_len = r - 1
    paired_y = set()
    for a, b in pairs_y:
        paired_y.add(a)
        paired_y.add(b)
    ports = []
    for xi in range(4):
        for _ in range(2 - bin(x_cols[xi]).count("1")):
            ports.append(("DX", xi))
    for yi in range(y_len):
        for _ in range(3 - bin(yc[yi]).count("1")):
            ports.append(("DY", yi))
    for yi in range(y_len):
        if yi not in paired_y:
            ports.append(("S", yi))
    p_count = len(ports)
    require(p_count in (0, 2, 4), "Delta=4 port count not in {0,2,4}")

    v_x_off = r + y_len
    l0 = r + y_len + 4
    l1 = l0 + 1
    v_lp_off = l1 + 1
    s_off = v_lp_off + len(pairs_y)
    n_tot = s_off + p_count

    edges = []
    for yi in range(y_len):
        for ai in range(r):
            if (yc[yi] >> ai) & 1:
                edges.append((ai, r + yi))
    for xi in range(4):
        for ai in range(r):
            if (x_cols[xi] >> ai) & 1:
                edges.append((ai, v_x_off + xi))
    edges.extend([
        (v_x_off, v_x_off + 1), (v_x_off + 2, v_x_off + 3),
        (v_x_off, l0), (v_x_off + 1, l0), (v_x_off + 2, l1), (v_x_off + 3, l1),
    ])
    for idx_p, (ya, yb) in enumerate(pairs_y):
        lp = v_lp_off + idx_p
        edges.append((r + ya, lp))
        edges.append((r + yb, lp))
    for pi, (kind, cidx) in enumerate(ports):
        if kind == "S":
            edges.append((r + cidx, s_off + pi))

    ne = len(edges)
    orbits = orbits_cache[p_count]
    bad_orbits = []
    for w in orbits:
        used0 = [0] * n_tot
        valid_init = True
        for pi, (kind, cidx) in enumerate(ports):
            cbit = 1 << w[pi]
            if kind == "DX":
                v = v_x_off + cidx
                if used0[v] & cbit:
                    valid_init = False
                    break
                used0[v] |= cbit
            elif kind == "DY":
                v = r + cidx
                if used0[v] & cbit:
                    valid_init = False
                    break
                used0[v] |= cbit
            else:
                used0[s_off + pi] |= cbit
        if not valid_init:
            bad_orbits.append(w)
            continue
        # Iterative MRV stack over edge coloring
        colorable = False
        st = [(0, tuple(used0))]
        while st:
            done_m, u_tup = st.pop()
            best_e = -1
            best_cnt = 5
            best_av = 0
            dead_branch = False
            for ei in range(ne):
                if (done_m >> ei) & 1:
                    continue
                eu, ev = edges[ei]
                av = 15 & ~(u_tup[eu] | u_tup[ev])
                if av == 0:
                    dead_branch = True
                    break
                cnt = bin(av).count("1")
                if cnt < best_cnt:
                    best_cnt = cnt
                    best_e = ei
                    best_av = av
                    if cnt == 1:
                        break
            if dead_branch:
                continue
            if best_e == -1:
                colorable = True
                break
            eu, ev = edges[best_e]
            nm = done_m | (1 << best_e)
            av = best_av
            while av:
                cb = av & -av
                av ^= cb
                nu = list(u_tup)
                nu[eu] |= cb
                nu[ev] |= cb
                st.append((nm, tuple(nu)))
        if not colorable:
            bad_orbits.append(w)

    init_bad = len(bad_orbits)
    require(init_bad < len(orbits), "Delta=4 takeover has empty colorable table")
    if p_count == 0 or init_bad == 0:
        return (p_count, init_bad, init_bad)

    n_words = 1 << (2 * p_count)
    bad = [False] * n_words
    for w in bad_orbits:
        for perm in itertools.permutations(range(4)):
            idx = 0
            for c in w:
                idx = (idx << 2) | perm[c]
            bad[idx] = True
    signs = [0 if kind in ("DX", "DY") else 1 for kind, _ in ports]
    changed = True
    while changed:
        changed = False
        for wi in range(n_words):
            if not bad[wi]:
                continue
            kill = False
            for i in range(p_count):
                sh_i = 2 * (p_count - 1 - i)
                a = (wi >> sh_i) & 3
                for b in range(4):
                    if b == a:
                        continue
                    w1 = (wi & ~(3 << sh_i)) | (b << sh_i)
                    if bad[w1]:
                        continue
                    surv = False
                    for j in range(p_count):
                        if j == i:
                            continue
                        sh_j = 2 * (p_count - 1 - j)
                        cj = (wi >> sh_j) & 3
                        if signs[i] == signs[j]:
                            if cj == b and bad[(w1 & ~(3 << sh_j)) | (a << sh_j)]:
                                surv = True
                                break
                        else:
                            if cj == a and bad[(w1 & ~(3 << sh_j)) | (b << sh_j)]:
                                surv = True
                                break
                    if not surv:
                        kill = True
                        break
                if kill:
                    break
            if kill:
                bad[wi] = False
                changed = True
    rem_orb = sum(1 for w in orbits if bad[sum(w[k] << (2 * (p_count - 1 - k)) for k in range(p_count))])
    return (p_count, init_bad, rem_orb)


def audit_viz_d4_10_delta4_all():
    for q_v, h_v, f_v, y_v, b_v, s_v in ((1, 2, 0, 0, 0, 0), (2, 2, 0, 0, 0, 0), (3, 3, 1, 2, 2, 4)):
        # Verify exact identity n - 9q = 4h + 3(2f + y) + b + s from VAL charging
        rhs = 4 * h_v + 3 * (2 * f_v + y_v) + b_v + s_v
        # Reconstruct compatible (a, e, z) with s = 2z + y - 4a - 3b and 2a + b - (2f + y) = 4q + 2h
        two_a = 4 * q_v + 2 * h_v + 2 * f_v + y_v - b_v
        require(two_a % 2 == 0, "Delta=4 degree parity broken")
        a_v = two_a // 2
        two_z = s_v - y_v + 4 * a_v + 3 * b_v
        require(two_z % 2 == 0, "Delta=4 z parity broken")
        z_v = two_z // 2
        t_cnt = f_v + y_v + z_v
        i_cnt = t_cnt + q_v
        n_v = i_cnt + t_cnt
        require(n_v - 9 * q_v == rhs, "Delta=4 VAL identity mismatch")
        if h_v == 2 and f_v == 0 and y_v == 0 and b_v == 0 and s_v == 0:
            require(n_v == 9 * q_v + 8 and a_v == 2 * q_v + 2, "Delta=4 tight layer parameter mismatch")

    orbits_cache = {k: vizing_rg_orbits(k, 4) for k in (0, 2, 4)}
    exp_cores = (1, 3, 12, 38, 88)
    exp_takeovers = ((0, 0, 1), (0, 0, 3), (0, 12, 12), (0, 114, 38), (264, 528, 88))
    exp_bad = ((0, 0, 1), (0, 0, 5), (0, 1, 5), (0, 0, 0), (0, 0, 0))
    tot_cores = 0
    tot_tk = 0
    for r in range(1, 6):
        cores = vizing_d4_gen_cores(r)
        pms = vizing_partial_matchings(r - 1)
        t_c = {0: 0, 2: 0, 4: 0}
        b_c = {0: 0, 2: 0, 4: 0}
        rem_sum = 0
        for core in cores:
            for pm in pms:
                pc, ib, rb = vizing_d4_solve_takeover(core, r, pm, orbits_cache)
                t_c[pc] += 1
                b_c[pc] += ib
                rem_sum += rb
        require(len(cores) == exp_cores[r - 1], "Delta=4 base core count mismatch")
        require((t_c[0], t_c[2], t_c[4]) == exp_takeovers[r - 1], "Delta=4 takeover distribution mismatch")
        require((b_c[0], b_c[2], b_c[4]) == exp_bad[r - 1], "Delta=4 initial bad orbit count mismatch")
        require(rem_sum == 0, "Delta=4 takeover survived signed peeling")
        tot_cores += len(cores)
        tot_tk += t_c[0] + t_c[2] + t_c[4]
    require(tot_cores == 142 and tot_tk == 1060, "Delta=4 142/1060 totals mismatch")
    return (tot_cores, tot_tk)


def vizing_d3_4k2_census_r(r):
    require(1 <= r <= 6, "vizing_d3_4k2_census_r out of range")
    if r == 1:
        labeled = [()]
    elif r == 2:
        labeled = [((0, 1),)]
    else:
        labeled = []
        for code in itertools.product(range(r), repeat=r - 2):
            deg = [1] * r
            for v in code:
                deg[v] += 1
            edges = []
            for v in code:
                for u in range(r):
                    if deg[u] == 1:
                        edges.append((min(u, v), max(u, v)))
                        deg[u] -= 1
                        deg[v] -= 1
                        break
            last = [u for u in range(r) if deg[u] == 1]
            edges.append((min(last[0], last[1]), max(last[0], last[1])))
            labeled.append(tuple(sorted(edges)))

    uniq = {}
    for edges in labeled:
        adj = [[] for _ in range(r)]
        for u, v in edges:
            adj[u].append(v)
            adj[v].append(u)
        if any(len(adj[u]) > 3 for u in range(r)):
            continue
        # Iterative postorder AHU canonical key across all roots
        best_key = None
        for root in range(r):
            parent = [-1] * r
            order = [root]
            vis = [False] * r
            vis[root] = True
            q_idx = 0
            while q_idx < len(order):
                u = order[q_idx]
                q_idx += 1
                for nb in adj[u]:
                    if not vis[nb]:
                        vis[nb] = True
                        parent[nb] = u
                        order.append(nb)
            labels = [""] * r
            for u in reversed(order):
                ch = sorted(labels[nb] for nb in adj[u] if parent[nb] == u)
                labels[u] = "(" + "".join(ch) + ")"
            if best_key is None or labels[root] < best_key:
                best_key = labels[root]
        if best_key not in uniq:
            uniq[best_key] = edges

    tot_all = 0
    tot_tf = 0
    all_perms = list(itertools.permutations(range(r)))
    for ck in sorted(uniq):
        edges = uniq[ck]
        eset = set(edges)
        deg = [0] * r
        for u, v in edges:
            deg[u] += 1
            deg[v] += 1
        stub_verts = []
        for u in range(r):
            for _ in range(3 - deg[u]):
                stub_verts.append(u)
        require(len(stub_verts) == r + 2, "4K_2 tree stub count != r+2")
        auts = [perm for perm in all_perms if all((min(perm[u], perm[v]), max(perm[u], perm[v])) in eset for u, v in edges)]
        seen_c = set()
        seen_tf = set()
        st = [(0, ((), (), (), ()))]
        while st:
            si, bks = st.pop()
            if si == len(stub_verts):
                pairs = []
                for b in bks:
                    if len(b) == 0:
                        pairs.append((-1, -1))
                    elif len(b) == 1:
                        pairs.append((-1, b[0]))
                    else:
                        pairs.append((min(b[0], b[1]), max(b[0], b[1])))
                best_p = None
                for perm in auts:
                    rem = []
                    for a, b in pairs:
                        na = -1 if a == -1 else perm[a]
                        nb = -1 if b == -1 else perm[b]
                        rem.append((min(na, nb), max(na, nb)))
                    rem.sort()
                    rt = tuple(rem)
                    if best_p is None or rt < best_p:
                        best_p = rt
                seen_c.add(best_p)
                if all(a == -1 or a != b for a, b in best_p):
                    seen_tf.add(best_p)
                continue
            v_cur = stub_verts[si]
            used_empty = False
            for bi in range(4):
                bl = len(bks[bi])
                if bl == 2:
                    continue
                if bl == 0:
                    if used_empty:
                        continue
                    used_empty = True
                nbks = list(bks)
                nbks[bi] = bks[bi] + (v_cur,)
                st.append((si + 1, tuple(nbks)))
        tot_all += len(seen_c)
        tot_tf += len(seen_tf)
    return (tot_all, tot_tf)


def audit_viz_d4_10_delta3_4k2_and_spectral():
    # Verify 32-layer budget: 8h + 6c + 2u == 32 with h >= 3
    branches = [(h, c, u) for h in range(3, 6) for c in range(10) for u in range(20) if 8 * h + 6 * c + 2 * u == 32]
    require(branches == [(3, 0, 4), (3, 1, 1), (4, 0, 0)], "32-layer budget != [(3,0,4),(3,1,1),(4,0,0)]")

    # Verify 13-vertex, 18-edge K_4-subdivision bipartite base piece & signless Laplacian x^T Q x = 4h
    k4_edges = list(itertools.combinations(range(4), 2))
    opp_pairs = ((0, 5), (1, 4), (2, 3))
    # Vertices: 0..3 (I_3), 4..6 (I_2), 7..12 (T_3 corresponding to k4_edges)
    b_edges = []
    for ti, (u, v) in enumerate(k4_edges):
        b_edges.append((u, 7 + ti))
        b_edges.append((v, 7 + ti))
    for li, (e1, e2) in enumerate(opp_pairs):
        b_edges.append((4 + li, 7 + e1))
        b_edges.append((4 + li, 7 + e2))
    require(len(b_edges) == 18, "base piece edge count != 18")
    # Check girth >= 6 (no 4-cycle) and sign vector energy = 0 (since h = 0) vs adding flaw edges gives 4h
    adj_b = [set() for _ in range(13)]
    for u, v in b_edges:
        adj_b[u].add(v)
        adj_b[v].add(u)
    for u in range(7):
        for w in range(u + 1, 7):
            require(len(adj_b[u] & adj_b[w]) <= 1, "base piece unexpectedly contains C_4")
    x_sign = [1] * 7 + [-1] * 6
    extra_flaws = ((7, 8), (9, 10), (11, 12))
    q_energy = sum((x_sign[u] + x_sign[v]) ** 2 for u, v in b_edges + list(extra_flaws))
    require(q_energy == 4 * len(extra_flaws), "signless Laplacian x^T(D+A)x != 4h")

    all_counts = []
    tf_counts = []
    for r in range(1, 7):
        ca, ctf = vizing_d3_4k2_census_r(r)
        all_counts.append(ca)
        tf_counts.append(ctf)
    require(tuple(all_counts) == (2, 5, 7, 23, 34, 63) and sum(all_counts) == 134, "4K_2 single-tree counts != 2,5,7,23,34,63 (134)")
    require(tuple(tf_counts) == (1, 3, 4, 13, 18, 33) and sum(tf_counts) == 72, "4K_2 triangle-free counts != 1,3,4,13,18,33 (72)")

    comb_bounds = {}
    for r in (5, 6):
        n_arms = r + 7
        row_b = []
        for m_p in (4, 5, 6):
            c_choose = math.factorial(n_arms) // (math.factorial(2 * m_p) * math.factorial(n_arms - 2 * m_p))
            dfac = 1
            k_d = 2 * m_p - 1
            while k_d > 1:
                dfac *= k_d
                k_d -= 2
            row_b.append(c_choose * dfac)
        comb_bounds[r] = tuple(row_b)
    require(comb_bounds[5] == (51975, 62370, 10395) and comb_bounds[6] == (135135, 270270, 135135), "4K_2 combinatorial bounds mismatch")
    return (sum(all_counts), sum(tf_counts))


def vizing_unsigned_peel_3(bad_mask, n_ports):
    require(n_ports >= 0, "vizing_unsigned_peel_3 negative ports")
    pow3 = [pow(3, n_ports - 1 - i) for i in range(n_ports)]
    n_words = pow(3, n_ports)
    bad = [(bad_mask >> w) & 1 for w in range(n_words)]
    changed = True
    while changed:
        changed = False
        for w in range(n_words):
            if not bad[w]:
                continue
            kill = False
            for i in range(n_ports):
                pi = pow3[i]
                a = (w // pi) % 3
                for b in (0, 1, 2):
                    if b == a:
                        continue
                    w1 = w + (b - a) * pi
                    if bad[w1]:
                        continue
                    surv = False
                    for j in range(n_ports):
                        if j == i:
                            continue
                        pj = pow3[j]
                        cj = (w // pj) % 3
                        if cj == a and bad[w1 + (b - a) * pj]:
                            surv = True
                            break
                        if cj == b and bad[w1 + (a - b) * pj]:
                            surv = True
                            break
                    if not surv:
                        kill = True
                        break
                if kill:
                    break
            if kill:
                bad[w] = 0
                changed = True
    return sum(bad)


def vizing_kempe_subcube(mask, k, memo):
    if k == 0 or mask == 0:
        return mask
    key = (mask, k)
    if key in memo:
        return memo[key]
    if bin(mask).count("1") < (1 << ((k + 1) // 2)):
        memo[key] = 0
        return 0
    half = 1 << (k - 1)
    lo_m = (1 << half) - 1
    left = mask & lo_m
    right = mask >> half
    res = 0
    sub1 = vizing_kempe_subcube(left & right, k - 1, memo)
    if sub1:
        res |= sub1 | (sub1 << half)
    for j in range(k - 1):
        step = 1 << j
        p_low = (1 << step) - 1
        sub_l = 0
        sub_r = 0
        out_i = 0
        for idx in range(0, half, 2 * step):
            sub_r |= ((right >> idx) & p_low) << out_i
            sub_l |= ((left >> (idx + step)) & p_low) << out_i
            out_i += step
        sub_k = vizing_kempe_subcube(sub_l & sub_r, k - 2, memo)
        if sub_k:
            out_i = 0
            for idx in range(0, half, 2 * step):
                chunk = (sub_k >> out_i) & p_low
                res |= chunk << (idx + step)
                res |= chunk << (half + idx)
                out_i += step
    memo[key] = res
    return res


def vizing_d3_forest_eval(comp_lens, pairs):
    n_t = sum(comp_lens)
    offsets = []
    off = 0
    for ln in comp_lens:
        offsets.append(off)
        off += ln
    paired = set()
    for a, b in pairs:
        paired.add(a)
        paired.add(b)
    sleeves = [i for i in range(n_t) if i not in paired]
    n_direct = 2 * len(comp_lens)
    n_sleeves = len(sleeves)
    n_ports = n_direct + n_sleeves
    signs = [0] * n_direct + [1] * n_sleeves
    pow3_d = [pow(3, n_direct - 1 - i) for i in range(n_direct)]
    pow3_s = [pow(3, n_sleeves - 1 - i) for i in range(n_sleeves)]
    n_d = pow(3, n_direct)
    n_s = pow(3, n_sleeves)
    full_s = (1 << n_s) - 1

    mask_forbid = []
    s_mask_col = []
    for idx_s in range(n_sleeves):
        p = pow3_s[idx_s]
        f0 = f1 = f2 = 0
        c0 = c1 = c2 = 0
        for w in range(n_s):
            col = (w // p) % 3
            bit = 1 << w
            if col == 0:
                c0 |= bit
                f1 |= bit
                f2 |= bit
            elif col == 1:
                c1 |= bit
                f0 |= bit
                f2 |= bit
            else:
                c2 |= bit
                f0 |= bit
                f1 |= bit
        mask_forbid.append((f0, f1, f2))
        s_mask_col.append((c0, c1, c2))

    comp_of = []
    for ci, ln in enumerate(comp_lens):
        comp_of.extend([ci] * ln)
    int_pairs = [[] for _ in comp_lens]
    cross_pairs = [[] for _ in comp_lens]
    for a, b in pairs:
        ca, cb = comp_of[a], comp_of[b]
        if ca == cb:
            int_pairs[ca].append((a - offsets[ca], b - offsets[ca]))
        else:
            cross_pairs[max(ca, cb)].append((a, b))

    sleeve_pos = [-1] * n_t
    for idx_s, s in enumerate(sleeves):
        sleeve_pos[s] = idx_s

    comp_valid = []
    for ci, ln in enumerate(comp_lens):
        # Iterative generation of path edge colorings of length ln+1
        p_cols = [()]
        for _ in range(ln + 1):
            nxt = []
            for cur in p_cols:
                prev = cur[-1] if cur else -1
                for c in (0, 1, 2):
                    if c != prev:
                        nxt.append(cur + (c,))
            p_cols = nxt
        d_map = {}
        for cur in p_cols:
            arms = tuple(3 - cur[j] - cur[j + 1] for j in range(ln))
            if all(arms[la] != arms[lb] for la, lb in int_pairs[ci]):
                d_map.setdefault((cur[0], cur[ln]), set()).add(arms)
        comp_valid.append({k: list(v) for k, v in d_map.items()})

    bad_blocks = [0] * n_d
    st = [(0, 0, full_s, (0,) * n_t)]
    while st:
        ci, d_code, s_m, ch_arms = st.pop()
        if ci == len(comp_lens):
            bad_blocks[d_code] |= s_m
            continue
        off_c = offsets[ci]
        ln = comp_lens[ci]
        c_p = cross_pairs[ci]
        for (x0, xk), arm_list in comp_valid[ci].items():
            nd = d_code * 9 + x0 * 3 + xk
            for arms in arm_list:
                na = list(ch_arms)
                for j in range(ln):
                    na[off_c + j] = arms[j]
                if any(na[a] == na[b] for a, b in c_p):
                    continue
                nm = s_m
                for j in range(ln):
                    sp = sleeve_pos[off_c + j]
                    if sp != -1:
                        nm &= mask_forbid[sp][arms[j]]
                if nm != 0:
                    st.append((ci + 1, nd, nm, tuple(na)))
    for di in range(n_d):
        bad_blocks[di] ^= full_s

    d_col = [[(di // pow3_d[i]) % 3 for di in range(n_d)] for i in range(n_direct)]
    while True:
        removed = 0
        new_b = list(bad_blocks)
        for di in range(n_d):
            blk = new_b[di]
            if blk == 0:
                continue
            for i in range(n_ports):
                si = signs[i]
                if i < n_direct:
                    a = d_col[i][di]
                    for b in (0, 1, 2):
                        if b == a:
                            continue
                        di1 = di + (b - a) * pow3_d[i]
                        surv = new_b[di1]
                        cand = blk & ~surv
                        if not cand:
                            continue
                        for j in range(n_ports):
                            if j == i:
                                continue
                            req_c = b if si == signs[j] else a
                            new_c = a if si == signs[j] else b
                            if j < n_direct:
                                if d_col[j][di] == req_c:
                                    surv |= new_b[di1 + (new_c - req_c) * pow3_d[j]]
                            else:
                                js = j - n_direct
                                sh = (new_c - req_c) * pow3_s[js]
                                v_m = new_b[di1] & s_mask_col[js][new_c]
                                surv |= (v_m >> sh) if sh > 0 else (v_m << (-sh))
                            cand = blk & ~surv
                            if not cand:
                                break
                        if cand:
                            removed += bin(cand).count("1")
                            blk ^= cand
                            new_b[di] = blk
                            if blk == 0:
                                break
                    if blk == 0:
                        break
                else:
                    is_ = i - n_direct
                    for a in (0, 1, 2):
                        active = blk & s_mask_col[is_][a]
                        if not active:
                            continue
                        for b in (0, 1, 2):
                            if b == a:
                                continue
                            sh_i = (b - a) * pow3_s[is_]
                            v0 = blk & s_mask_col[is_][b]
                            surv = (v0 >> sh_i) if sh_i > 0 else (v0 << (-sh_i))
                            cand = active & ~surv
                            if not cand:
                                continue
                            for j in range(n_ports):
                                if j == i:
                                    continue
                                req_c = b if si == signs[j] else a
                                new_c = a if si == signs[j] else b
                                if j < n_direct:
                                    if d_col[j][di] == req_c:
                                        dj = di + (new_c - req_c) * pow3_d[j]
                                        vj = new_b[dj] & s_mask_col[is_][b]
                                        surv |= (vj >> sh_i) if sh_i > 0 else (vj << (-sh_i))
                                else:
                                    js = j - n_direct
                                    sh_tot = sh_i + (new_c - req_c) * pow3_s[js]
                                    vj = blk & s_mask_col[is_][b] & s_mask_col[js][new_c]
                                    surv |= (vj >> sh_tot) if sh_tot > 0 else (vj << (-sh_tot))
                                cand = active & ~surv
                                if not cand:
                                    break
                            if cand:
                                removed += bin(cand).count("1")
                                blk ^= cand
                                active ^= cand
                                new_b[di] = blk
                                if blk == 0:
                                    break
                        if blk == 0:
                            break
        bad_blocks = new_b
        if removed == 0:
            break

    rem1 = sum(bin(x).count("1") for x in bad_blocks)
    if rem1 == 0:
        return (0, [])

    # Simultaneous 3-pair full Kempe matching game
    flat = bytearray(pow(3, n_ports))
    for di in range(n_d):
        blk = bad_blocks[di]
        base = di * n_s
        while blk:
            lsb = blk & -blk
            flat[base + lsb.bit_length() - 1] = 1
            blk ^= lsb
    pow3_all = [pow(3, n_ports - 1 - i) for i in range(n_ports)]
    rounds = []
    memo = {}
    while True:
        to_kill = set()
        for a, b in ((0, 1), (0, 2), (1, 2)):
            c = 3 - a - b
            by_act = {}
            for w in range(len(flat)):
                if not flat[w]:
                    continue
                act = 0
                bits = 0
                tmp = w
                for pos in range(n_ports - 1, -1, -1):
                    col = tmp % 3
                    tmp //= 3
                    if col != c:
                        act |= (1 << pos)
                        bval = (0 if col == a else 1) ^ signs[pos]
                        bits = (bits << 1) | bval
                by_act[act] = by_act.get(act, 0) | (1 << bits)
            for act, mask in by_act.items():
                act_pos = [p for p in range(n_ports) if (act >> p) & 1]
                if not act_pos:
                    continue
                surv = vizing_kempe_subcube(mask, len(act_pos), memo)
                dead = mask & ~surv
                if dead:
                    base_w = sum(c * pow3_all[p] for p in range(n_ports) if not ((act >> p) & 1))
                    while dead:
                        lsb = dead & -dead
                        bi = lsb.bit_length() - 1
                        dead ^= lsb
                        w = base_w
                        for k_i, p in enumerate(act_pos):
                            bval = ((bi >> k_i) & 1) ^ signs[p]
                            w += (a if bval == 0 else b) * pow3_all[p]
                        to_kill.add(w)
        for w in to_kill:
            flat[w] = 0
        rounds.append(sum(flat))
        if not to_kill:
            break
    return (rem1, rounds)


def audit_viz_d4_10_delta3_nonmatching_all():
    # 1. Single-piece unsigned peeling on C_3, C_4, and P_2..P_5
    for k in (3, 4):
        cyc_cols = [()]
        for _ in range(k):
            nxt = []
            for cur in cyc_cols:
                prev = cur[-1] if cur else -1
                for c in (0, 1, 2):
                    if c != prev:
                        nxt.append(cur + (c,))
            cyc_cols = nxt
        cyc_arms = [tuple(3 - cur[j] - cur[(j + 1) % k] for j in range(k)) for cur in cyc_cols if cur[0] != cur[-1]]
        for pm in vizing_partial_matchings(k):
            paired = set(x for pr in pm for x in pr)
            slv = [i for i in range(k) if i not in paired]
            np = len(slv)
            p3 = [pow(3, np - 1 - i) for i in range(np)]
            good = 0
            for arms in cyc_arms:
                if any(arms[a] == arms[b] for a, b in pm):
                    continue
                acc = [0]
                for idx_s, s in enumerate(slv):
                    opts = [c * p3[idx_s] for c in (0, 1, 2) if c != arms[s]]
                    acc = [v + o for v in acc for o in opts]
                for v in acc:
                    good |= (1 << v)
            bad_m = ((1 << pow(3, np)) - 1) ^ good
            require(vizing_unsigned_peel_3(bad_m, np) == 0, "C_3 / C_4 single-piece unsigned peeling failed")

    sp_survivors = {}
    for k in (2, 3, 4, 5):
        p_cols = [()]
        for _ in range(k + 1):
            nxt = []
            for cur in p_cols:
                prev = cur[-1] if cur else -1
                for c in (0, 1, 2):
                    if c != prev:
                        nxt.append(cur + (c,))
            p_cols = nxt
        p_arms = [(cur[0], cur[k], tuple(3 - cur[j] - cur[j + 1] for j in range(k))) for cur in p_cols]
        surv_k = set()
        for pm in vizing_partial_matchings(k):
            paired = set(x for pr in pm for x in pr)
            slv = [i for i in range(k) if i not in paired]
            np = 2 + len(slv)
            p3 = [pow(3, np - 1 - i) for i in range(np)]
            good = 0
            for x0, xk, arms in p_arms:
                if any(arms[a] == arms[b] for a, b in pm):
                    continue
                acc = [x0 * p3[0] + xk * p3[1]]
                for idx_s, s in enumerate(slv):
                    opts = [c * p3[2 + idx_s] for c in (0, 1, 2) if c != arms[s]]
                    acc = [v + o for v in acc for o in opts]
                for v in acc:
                    good |= (1 << v)
            bad_m = ((1 << pow(3, np)) - 1) ^ good
            if vizing_unsigned_peel_3(bad_m, np) > 0:
                surv_k.add(pm)
        sp_survivors[k] = surv_k
    require(sp_survivors[3] == {()} and sp_survivors[4] == {((0, 3),)} and sp_survivors[5] == {((0, 3), (1, 4))},
            "single-piece P_3/P_4/P_5 survivor mismatch")

    # 2. All 4 path-forest shapes (107 canonical pairings: 71 + 33 + 2 + 1)
    forests = ((5,), (4, 2), (3, 3), (3, 2, 2))
    tot_canon = tot_sp = tot_sg = tot_gm = tot_sv = 0
    for comp_lens in forests:
        n_t = sum(comp_lens)
        offs = []
        cur_o = 0
        for ln in comp_lens:
            offs.append(cur_o)
            cur_o += ln
        by_len = {}
        for ci, ln in enumerate(comp_lens):
            by_len.setdefault(ln, []).append(ci)
        groups = list(by_len.values())
        c_perms = [list(itertools.permutations(g)) for g in groups]
        syms = []
        for prod in itertools.product(*c_perms):
            c_map = [0] * len(comp_lens)
            for g, pg in zip(groups, prod):
                for a, b in zip(g, pg):
                    c_map[a] = b
            for revs in itertools.product((False, True), repeat=len(comp_lens)):
                p = [0] * n_t
                for ci, ln in enumerate(comp_lens):
                    t_ci = c_map[ci]
                    so = offs[ci]
                    do = offs[t_ci]
                    for j in range(ln):
                        p[so + j] = (do + j) if not revs[ci] else (do + ln - 1 - j)
                syms.append(tuple(p))

        canon_set = set()
        for pm in vizing_partial_matchings(n_t):
            best_p = None
            for perm in syms:
                rem = sorted((min(perm[a], perm[b]), max(perm[a], perm[b])) for a, b in pm)
                t_p = tuple(rem)
                if best_p is None or t_p < best_p:
                    best_p = t_p
            canon_set.add(best_p)

        comp_of = []
        for ci, ln in enumerate(comp_lens):
            comp_of.extend([ci] * ln)
        for pm in sorted(canon_set):
            tot_canon += 1
            # Check if any component is closed purely internally by single-piece unsigned peeling
            sp_kill = False
            for ci, ln in enumerate(comp_lens):
                # Cross-component shared I_2 arms act as single-arm sleeves relative to isolated piece ci
                loc_pm = tuple(sorted((a - offs[ci], b - offs[ci]) for a, b in pm if comp_of[a] == ci and comp_of[b] == ci))
                if loc_pm not in sp_survivors[ln]:
                    sp_kill = True
                    break
            if sp_kill:
                tot_sp += 1
                continue
            rem1, rds = vizing_d3_forest_eval(comp_lens, pm)
            if rem1 == 0:
                tot_sg += 1
            elif rds[-1] == 0:
                tot_gm += 1
                if comp_lens == (3, 2, 2) and pm == ():
                    require(rem1 == 258708 and rds[0] == 26856 and rds[1] == 0, "P3+2K2 () trajectory mismatch")
                if comp_lens == (3, 2, 2) and pm == ((3, 5),):
                    require(rem1 == 25398 and rds[0] == 16038 and rds[1] == 1458 and rds[2] == 0, "P3+2K2 35 trajectory mismatch")
            else:
                tot_sv += 1
                require(comp_lens == (3, 2, 2) and pm == ((3, 5), (4, 6)), "unexpected path-forest survivor")
                require(rem1 == 5976 and rds[0] == 5832 and rds[-1] == 5832, "P3+2K2 35,46 5976->5832 mismatch")
    require((tot_canon, tot_sp, tot_sg, tot_gm, tot_sv) == (107, 71, 33, 2, 1), "107 path-forest ledger != (107,71,33,2,1)")

    # 3. 6-cycle cross-cap verification (5 bad S_3 orbits, 12 accepted words)
    good_old = set()
    for x0, x1, x2, x3, e01, e23 in itertools.product((0, 1, 2), repeat=6):
        if e01 in (x0, x1) or e23 in (x2, x3):
            continue
        if (3 - x0 - e01) != (3 - x2 - e23) and (3 - x1 - e01) != (3 - x3 - e23):
            good_old.add((x0, x1, x2, x3))
    bad_orbs = ["".join(str(c) for c in w) for w in vizing_rg_orbits(4, 3) if w not in good_old]
    require(bad_orbs == ["0012", "0101", "0102", "0121", "0122"], "6-cycle 5 bad S_3 orbits mismatch")
    good_cap = set()
    for x0, x1, x2, x3, m_col in itertools.product((0, 1, 2), repeat=5):
        if x0 != x2 and m_col not in (x0, x2) and x1 != x3 and m_col not in (x1, x3):
            good_cap.add((x0, x1, x2, x3))
    require(len(good_cap) == 12 and good_cap.issubset(good_old), "cross-cap 12 accepted words mismatch")
    return (tot_canon, 5832)


def jc2_zero_base_responses(max_n, max_q):
    require(max_n >= 2 * max_q + 2 and max_q >= 6, "jc2_zero_base_responses range too small")
    c_arr = [(0, 1)] * (max_n + 1)
    c_arr[0] = (-1, 1)
    for n in range(1, max_n + 1):
        acc = (3, 1) if n == 1 else (0, 1)
        for a in range(1, n):
            prod = rat_op(c_arr[a], c_arr[n - a], "mul")
            acc = rat_op(acc, rat_op((n - 1, 1), prod, "mul"), "add")
        c_arr[n] = rat_op(acc, (1, 2 * n - 1), "mul")

    a_map = {}
    for i in range(1, max_n + 1):
        max_s = max_n - i
        arr = [(0, 1)] * (max_s + 1)
        arr[0] = rat_norm(-3, 2 * i - 1)
        for s in range(1, max_s + 1):
            n = i + s
            acc = rat_op((6, 1), c_arr[s], "mul")
            for k in range(s):
                term = rat_op(c_arr[s - k], arr[k], "mul")
                acc = rat_op(acc, rat_op((2 * (n - 1), 1), term, "mul"), "add")
            arr[s] = rat_op(acc, (1, 2 * n - 1), "mul")
        a_map[i] = arr

    h_map = {}
    for i in range(1, max_q * 2 + 1):
        for j in range(i, max_q * 2 + 1):
            if i + j > max_n:
                continue
            max_s = max_n - i - j
            arr = [(0, 1)] * (max_s + 1)
            for s in range(max_s + 1):
                n = i + j + s
                acc = (0, 1)
                if s == 0:
                    acc = (-3, 1) if i == j else (-6, 1)
                if i == j:
                    acc = rat_op(acc, rat_op((6, 1), a_map[i][s], "mul"), "add")
                else:
                    acc = rat_op(acc, rat_op((6, 1), rat_op(a_map[i][s], a_map[j][s], "add"), "mul"), "add")
                conv = (0, 1)
                for s1 in range(s + 1):
                    conv = rat_op(conv, rat_op(a_map[i][s1], a_map[j][s - s1], "mul"), "add")
                fac_c = n - 1 if i == j else 2 * (n - 1)
                acc = rat_op(acc, rat_op((fac_c, 1), conv, "mul"), "add")
                for k in range(s):
                    acc = rat_op(acc, rat_op((2 * (n - 1), 1), rat_op(c_arr[s - k], arr[k], "mul"), "mul"), "add")
                arr[s] = rat_op(acc, (1, 2 * n - 1), "mul")
            h_map[(i, j)] = arr
    return (c_arr, a_map, h_map)


def audit_jc2_crit30_theorem_a(resp):
    c_arr, a_map, h_map = resp
    odd_c = [n for n in range(len(c_arr)) if (c_arr[n][0] & 1) == 1]
    require(odd_c == [0, 1, 2, 4, 8, 16, 32], "C_n mod 2 power-of-two support mismatch")
    for i in range(1, 18):
        require(a_map[i][0] == rat_norm(-3, 2 * i - 1), "A_i(0) formula mismatch")
        for s in range(1, min(16, len(a_map[i]))):
            req_v = 2 if ((i + s) % 2 == 0) else 1
            require(a_map[i][s][0] == 0 or v2_int(a_map[i][s][0]) >= req_v, "A_i(s) 2-adic divisibility failed")
    for i in range(1, 16):
        exp_ii = rat_norm(-6 * (i + 1), (2 * i - 1) * (4 * i - 1))
        require(h_map[(i, i)][0] == exp_ii, "H_{i,i}(0) closed form mismatch")
        for j in range(i + 1, 16):
            exp_ij = rat_norm(-6 * (4 * i * j + i + j - 2), (2 * i - 1) * (2 * j - 1) * (2 * i + 2 * j - 1))
            require(h_map[(i, j)][0] == exp_ij, "H_{i,j}(0) closed form mismatch")

    for q in (2, 4, 6, 8, 10, 12, 14, 16):
        d = 2 * q
        tup = (
            a_map[d][1], a_map[d][2], h_map[(q, q)][1], h_map[(q, q)][2],
            h_map[(q, q + 1)][1], h_map[(q + 1, q + 1)][0], h_map[(q, q + 1)][0],
        )
        m8 = tuple((num * pow(den % 8, 3, 8)) % 8 for num, den in tup)
        exp_m8 = (2, 0, 4, 0, 4, 4 if (q % 4 == 0) else 0, 2)
        require(m8 == exp_m8, "Theorem A mod-8 tuple mismatch")
        require(v2_int(h_map[(q, q + 2)][0][0]) == 2 + v2_int(q), "v_2(H_{q,q+2}(0)) != 2 + v_2(q)")
        if (q & (q - 1)) != 0:
            require(c_arr[d + 2][0] % 4 == 0, "4 | C_{2q+2} failed for non-power-of-two even q")
        else:
            require(v2_int(c_arr[d + 2][0]) == 1, "power-of-two even q C_{2q+2} valuation != 1")
    return True


def qpi_poly_op(p1, p2, scale, pi2, mode):
    zero_q = ((0, 1), (0, 1))
    one_q = ((1, 1), (0, 1))
    if mode == "add":
        out = dict(p1)
        for k, v in p2.items():
            nv = qpi_op(out.get(k, zero_q), v, pi2, "add")
            if nv == zero_q:
                out.pop(k, None)
            else:
                out[k] = nv
        return out
    if mode == "scale":
        if scale == zero_q:
            return {}
        return {k: qpi_op(v, scale, pi2, "mul") for k, v in p1.items()}
    if mode == "mul":
        out = {}
        for (i1, j1), v1 in p1.items():
            for (i2, j2), v2 in p2.items():
                k = (i1 + i2, j1 + j2)
                nv = qpi_op(out.get(k, zero_q), qpi_op(v1, v2, pi2, "mul"), pi2, "add")
                if nv == zero_q:
                    out.pop(k, None)
                else:
                    out[k] = nv
        return out
    if mode == "gauss":
        if not p1:
            return 1000000000
        return min(qpi_nu(v) for v in p1.values())
    if mode == "subst_v":
        # scale holds (c0, c1) for V -> c0 + c1 * Y
        c0, c1 = scale
        out = {}
        for (ix, iv), coeff in p1.items():
            b_arr = [one_q]
            for _ in range(iv):
                nb = [zero_q] * (len(b_arr) + 1)
                for j, val in enumerate(b_arr):
                    nb[j] = qpi_op(nb[j], qpi_op(val, c0, pi2, "mul"), pi2, "add")
                    nb[j + 1] = qpi_op(nb[j + 1], qpi_op(val, c1, pi2, "mul"), pi2, "add")
                b_arr = nb
            for m_deg, bv in enumerate(b_arr):
                if bv == zero_q:
                    continue
                k = (ix, m_deg)
                nv = qpi_op(out.get(k, zero_q), qpi_op(coeff, bv, pi2, "mul"), pi2, "add")
                if nv == zero_q:
                    out.pop(k, None)
                else:
                    out[k] = nv
        return out
    raise CheckError("qpi_poly_op unknown mode")


def audit_jc2_crit30_q14_d28(resp):
    c_arr, a_map, h_map = resp
    q = 14
    d = 28
    pi2 = 6 * (d + 1)
    require(pi2 == 174, "q=14 pi^2 != 174")
    zero_q = ((0, 1), (0, 1))
    one_q = ((1, 1), (0, 1))
    pi_q = ((0, 1), (1, 1))

    g_top = (rat_norm(-3, 2 * d - 1), rat_norm(1, 2 * d - 1))
    # Verify (1 - 2d) g^2 - 6 g + 3 == 0
    g2 = qpi_op(g_top, g_top, pi2, "mul")
    top_eq = qpi_op(
        qpi_op(qpi_op(((1 - 2 * d, 1), (0, 1)), g2, pi2, "mul"), qpi_op(((-6, 1), (0, 1)), g_top, pi2, "mul"), pi2, "add"),
        ((3, 1), (0, 1)), pi2, "add",
    )
    require(top_eq == zero_q, "q=14 top ratio quadratic failed")

    b0 = (rat_op((2 * d - 1, 1), rat_op(h_map[(q, q)][0], (pi2, 1), "div"), "mul"), (0, 1))
    require(qpi_nu(b0) == 0, "B_0 not a 2-adic unit")
    lam = qpi_op(
        qpi_op(((3, 1), (0, 1)), qpi_op(g_top, ((-1, 1), (0, 1)), pi2, "add"), pi2, "mul"),
        qpi_op(qpi_op(((2 - 2 * d, 1), (0, 1)), g_top, pi2, "mul"), ((-3, 1), (0, 1)), pi2, "add"),
        pi2, "div",
    )
    denom_u13 = qpi_op((a_map[d - 1][0], (0, 1)), lam, pi2, "sub")
    require(qpi_nu(lam) == 1 and qpi_nu(denom_u13) == 0, "lambda or A_27(0)-lambda valuation mismatch")

    sub_u13 = {j: qpi_op(((-a_map[q + j][13 - j][0], a_map[q + j][13 - j][1]), (0, 1)), denom_u13, pi2, "div") for j in range(13)}
    sub_u13[14] = qpi_op(((-c_arr[27][0], c_arr[27][1]), (0, 1)), denom_u13, pi2, "div")

    rows_const = {}
    rows_lin = {}
    rows_quad = {}
    for h in range(1, q):
        rows_const[h] = qpi_op(b0, qpi_op(pi_q, (a_map[d][h], (0, 1)), pi2, "mul"), pi2, "mul")
        lin = {}
        for i in range(q):
            a0i = a_map[q + i][d - q - i]
            ahi = a_map[q + i][d + h - q - i]
            re_p = rat_op((2 * d - 1, 1), rat_op(a_map[d][h], a0i, "mul"), "mul")
            lin[i] = qpi_op(b0, (re_p, ahi), pi2, "mul")
        re_s = rat_op((2 * d - 1, 1), rat_op(a_map[d][h], c_arr[d], "mul"), "mul")
        lin[14] = qpi_op(b0, (re_s, c_arr[d + h]), pi2, "mul")
        c13 = lin.pop(13)
        for col, coeff in sub_u13.items():
            lin[col] = qpi_op(lin[col], qpi_op(c13, coeff, pi2, "mul"), pi2, "add")
        rows_lin[h] = lin
        rows_quad[h] = {(i, j): (h_map[(q + i, q + j)][h - i - j], (0, 1)) for i in range(h + 1) for j in range(i, h + 1 - i)}

    rounds_spec = (
        ([0] * 15, [(3, 7), (5, 0)], 4, -4),
        ([14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 9], [(6, 11), (7, 12)], 8, -10),
        ([17, 16, 15, 13, 12, 11, 10, 8, 7, 6, 5, 3, 2, 1, 21], [(6, 11), (7, 12)], 8, -10),
    )
    active_cols = list(range(13)) + [14]
    cur2 = None
    zp2 = None
    for w_vec, exp_pivs, key_h, exp_b in rounds_spec:
        cur = {}
        for h in range(1, q):
            row_c = {}
            for c in active_cols:
                wc = w_vec[c]
                pw = ((pow(pi2, wc // 2), 1), (0, 1)) if (wc % 2 == 0) else ((0, 1), (pow(pi2, wc // 2), 1))
                row_c[c] = qpi_op(rows_lin[h][c], pw, pi2, "mul")
            cur[h] = row_c
        xv_lin = {h: [zero_q, zero_q] for h in range(1, q)}
        pivs = []
        for idx, h in enumerate((1, 2)):
            best_c = min(cur[h].keys(), key=lambda c: (qpi_nu(cur[h][c]), c))
            pc = cur[h][best_c]
            pivs.append((qpi_nu(pc), best_c))
            xv_lin[h][idx] = pc
            row_map = {c: qpi_op(val, pc, pi2, "div") for c, val in cur[h].items() if c != best_c}
            cur[h] = {}
            for hh in range(h + 1, q):
                fac = cur[hh].pop(best_c, None)
                if fac is not None:
                    xv_lin[hh][idx] = qpi_op(xv_lin[hh][idx], fac, pi2, "add")
                    for c, rval in row_map.items():
                        cur[hh][c] = qpi_op(cur[hh].get(c, zero_q), qpi_op(fac, rval, pi2, "mul"), pi2, "sub")
        require(pivs == exp_pivs, "q=14 pivot mismatch")
        zp = {0: {(0, 0): one_q}}
        ze = {0: 1000000000}
        zb = {0: 0}
        for h in range(1, q):
            diag = (h_map[(q, q + h)][0], (0, 1))
            err = min([qpi_nu(v) for v in cur[h].values()] + [1000000000])
            poly = {(0, 0): rows_const[h]} if rows_const[h] != zero_q else {}
            if xv_lin[h][0] != zero_q:
                poly = qpi_poly_op(poly, {(1, 0): xv_lin[h][0]}, None, pi2, "add")
            if xv_lin[h][1] != zero_q:
                poly = qpi_poly_op(poly, {(0, 1): xv_lin[h][1]}, None, pi2, "add")
            for (i, j), coeff in rows_quad[h].items():
                if i == 0 and j == h:
                    continue
                prod = qpi_poly_op(zp[i], zp[j], None, pi2, "mul")
                poly = qpi_poly_op(poly, qpi_poly_op(prod, None, coeff, pi2, "scale"), None, pi2, "add")
                pe = min(zb[i] + ze[j], zb[j] + ze[i], ze[i] + ze[j]) + qpi_nu(coeff)
                if pe < err:
                    err = pe
            inv_neg_diag = qpi_op(((-1, 1), (0, 1)), diag, pi2, "div")
            zp[h] = qpi_poly_op(poly, None, inv_neg_diag, pi2, "scale")
            ze[h] = err - qpi_nu(diag)
            zb[h] = qpi_poly_op(zp[h], None, None, pi2, "gauss")
        require(zb[key_h] == exp_b and qpi_nu(zp[key_h][(0, 0)]) == exp_b and ze[key_h] > exp_b, "q=14 key row valuation failed")
        cur2 = cur
        zp2 = zp

    # Stages 0, 1, 2 on L_1 (h=1 in 2d-h), Stage 2 Z_12, and L_3 (h=3 in 2d-h)
    pi2_q = ((pi2, 1), (0, 1))
    stages = (
        (zero_q, one_q, (-19, -17, -16, -16), True),
        (pi_q, pi_q, (-17, -15, -14, -15), True),
        (qpi_op(pi_q, pi2_q, pi2, "add"), pi2_q, (-15, -13, -13, -14), False),
    )
    l_val = qpi_op(((6, 1), (0, 1)), qpi_op(one_q, g_top, pi2, "sub"), pi2, "mul")
    k1_val = qpi_op(((2, 1), (0, 1)), qpi_op(qpi_op(((2 - 2 * d, 1), (0, 1)), g_top, pi2, "mul"), ((-3, 1), (0, 1)), pi2, "add"), pi2, "mul")
    c_top1 = qpi_op((a_map[d - 1][0], (0, 1)), qpi_op(l_val, k1_val, pi2, "div"), pi2, "add")

    for st_idx, (c0, c1, exp_l1, check_unit) in enumerate(stages):
        zb_s = {0: 0}
        ze_s = {0: 1000000000}
        zh_map = {0: {(0, 0): one_q}}
        for h in range(1, q):
            diag = (h_map[(q, q + h)][0], (0, 1))
            err = min([qpi_nu(v) for v in cur2[h].values()] + [1000000000])
            for (i, j), coeff in rows_quad[h].items():
                if i == 0 and j == h:
                    continue
                pe = min(zb_s[i] + ze_s[j], zb_s[j] + ze_s[i], ze_s[i] + ze_s[j]) + qpi_nu(coeff)
                if pe < err:
                    err = pe
            ze_s[h] = err - qpi_nu(diag)
            zh_s = qpi_poly_op(zp2[h], None, (c0, c1), pi2, "subst_v")
            zh_map[h] = zh_s
            zb_s[h] = qpi_poly_op(zh_s, None, None, pi2, "gauss")
        l1_poly = qpi_poly_op(zh_map[q - 1], None, c_top1, pi2, "scale")
        l1_err = ze_s[q - 1] + qpi_nu(c_top1)
        for i in range(q - 1):
            ci = (a_map[q + i][q - 1 - i], (0, 1))
            l1_poly = qpi_poly_op(l1_poly, qpi_poly_op(zh_map[i], None, ci, pi2, "scale"), None, pi2, "add")
            if ze_s[i] + qpi_nu(ci) < l1_err:
                l1_err = ze_s[i] + qpi_nu(ci)
        nu_y2 = qpi_nu(l1_poly[(0, 2)])
        nu_c0 = qpi_nu(l1_poly[(0, 0)])
        nu_oth = min(qpi_nu(v) for k_m, v in l1_poly.items() if k_m not in ((0, 0), (0, 2)))
        require((nu_y2, nu_c0, nu_oth, l1_err) == exp_l1, "q=14 L_1 stage valuation table mismatch")
        if check_unit:
            ratio = qpi_op(l1_poly[(0, 0)], qpi_op(l1_poly[(0, 2)], pi2_q, pi2, "mul"), pi2, "div")
            require(qpi_nu(ratio) == 0 and (ratio[0][0] & 1) == 1 and (ratio[0][1] & 1) == 1, "Stage 0/1 residue != 1 in F_2")
        if st_idx == 2:
            z12 = zh_map[12]
            z12_oth = min(qpi_nu(v) for k_m, v in z12.items() if k_m != (0, 2))
            require(qpi_nu(z12[(0, 2)]) == -16 and z12_oth == -14 and ze_s[12] == -15, "Stage 2 Z_12 valuation mismatch")
            k3_val = qpi_op(((2, 1), (0, 1)), qpi_op(qpi_op(((4 - 2 * d, 1), (0, 1)), g_top, pi2, "mul"), ((-3, 1), (0, 1)), pi2, "add"), pi2, "mul")
            require(qpi_nu(k3_val) == 2, "nu(k_3) != 2")
            c_top3 = qpi_op((a_map[d - 3][0], (0, 1)), qpi_op(l_val, k3_val, pi2, "div"), pi2, "add")
            l3_poly = qpi_poly_op(zh_map[q - 3], None, c_top3, pi2, "scale")
            l3_err = ze_s[q - 3] + qpi_nu(c_top3)
            for i in range(q - 3):
                ci = (a_map[q + i][q - 3 - i], (0, 1))
                l3_poly = qpi_poly_op(l3_poly, qpi_poly_op(zh_map[i], None, ci, pi2, "scale"), None, pi2, "add")
                if ze_s[i] + qpi_nu(ci) < l3_err:
                    l3_err = ze_s[i] + qpi_nu(ci)
            require(qpi_nu(l3_poly[(0, 0)]) == -10 and l3_err == -9, "L_3 constant or error bound mismatch")
            for (ix, iy), v_m in l3_poly.items():
                if (ix, iy) == (0, 0):
                    continue
                # Since nu(X) > 0 and nu(Y) > 1/2, 2*nu(monomial) > 2*nu(coeff) + iy (strict if ix>0 or iy>0)
                require(2 * qpi_nu(v_m) + iy >= -19, "L_3 non-constant monomial fails strict > -10")
            c_pz = qpi_op(qpi_op(((4 - 2 * d, 1), (0, 1)), lam, pi2, "mul"), ((-3, 1), (0, 1)), pi2, "add")
            c_z = qpi_op(((1 - 2 * d, 1), (0, 1)), lam, pi2, "mul")
            require(qpi_nu(c_pz) == 0 and qpi_nu(c_z) == 1, "row-53 nonlinear bracket valuation mismatch")
    return True


def fp_poly_interp_and_gcd(ys, other_poly, p, mode):
    if mode == "deg":
        i = len(ys) - 1
        while i >= 0 and (ys[i] % p) == 0:
            i -= 1
        return i
    if mode == "interp":
        n = len(ys)
        invs = [0] + [mod_inv_prime(k, p) for k in range(1, n)]
        dd = [v % p for v in ys]
        c_newt = [dd[0]]
        for step in range(1, n):
            inv_s = invs[step]
            for i in range(n - step):
                dd[i] = ((dd[i + 1] - dd[i]) * inv_s) % p
            c_newt.append(dd[0])
        poly = [c_newt[n - 1]]
        for k in range(n - 2, -1, -1):
            npoly = [0] * (len(poly) + 1)
            for i, v in enumerate(poly):
                npoly[i] = (npoly[i] - k * v) % p
                npoly[i + 1] = (npoly[i + 1] + v) % p
            npoly[0] = (npoly[0] + c_newt[k]) % p
            poly = npoly
        return poly
    if mode == "gcd":
        a = [v % p for v in ys]
        b = [v % p for v in other_poly]
        while True:
            db = fp_poly_interp_and_gcd(b, None, p, "deg")
            if db < 0:
                break
            a = list(a)
            inv_b = mod_inv_prime(b[db], p)
            while True:
                da = fp_poly_interp_and_gcd(a, None, p, "deg")
                if da < db:
                    break
                cf = (a[da] * inv_b) % p
                sh = da - db
                for i in range(db + 1):
                    a[i + sh] = (a[i + sh] - cf * b[i]) % p
            a, b = b, (a[:db] if db > 0 else [0])
        da = fp_poly_interp_and_gcd(a, None, p, "deg")
        if da >= 0:
            inv_a = mod_inv_prime(a[da], p)
            return [(v * inv_a) % p for v in a[:da + 1]]
        return [0]
    raise CheckError("fp_poly_interp_and_gcd unknown mode")


def audit_jc2_crit30_linear_base_all():
    # 1. Theorem B1 algebraic identity 3(y-x)^2 - Q_0 == 2x[(q+1)x + Theta x] and delta non-square in Q(sqrt 3)
    for q in (4, 6, 8):
        p_t = 97
        b_t = next(bb for bb in range(1, p_t) if (4 * bb * bb - 3) % p_t == 0)
        x_p = [(b_t * (i + 1) + 7) % p_t for i in range(q)]
        y_p = [(2 * i + 3 * b_t + 1) % p_t for i in range(q)]
        # Check polynomial identity: 3(y-x)^2 - 2x((q+1)x + Theta x) == [(1-2q-Theta_shift)x^2 - 6xy + 3y^2]
        # Specifically for every degree m in 0 .. 2q-2:
        for m_d in range(2 * q - 1):
            lhs = 0
            rhs = 0
            for i in range(max(0, m_d - q + 1), min(q, m_d + 1)):
                j = m_d - i
                wi = (y_p[i] - x_p[i]) % p_t
                wj = (y_p[j] - x_p[j]) % p_t
                lhs = (lhs + 3 * wi * wj - 2 * x_p[i] * ((q + 1 + j) * x_p[j])) % p_t
                rhs = (rhs + (1 - 2 * q - m_d) * x_p[i] * x_p[j] - 6 * x_p[i] * y_p[j] + 3 * y_p[i] * y_p[j]) % p_t
            require(lhs == rhs, "Theorem B1 norm-divisibility polynomial identity failed")
        # For even q, v_2(2(q+1)/(2q-1)) = 1 -> cannot be square or 3*square in Q
        num_d = 2 * (q + 1)
        den_d = 2 * q - 1
        require(v2_int(num_d) - v2_int(den_d) == 1, "even q delta 2-adic valuation != 1")

    # 2. Verify all 47 square/triple-square certificates in [401, 2500]
    qs_expected = [q for q in range(401, 2501) if math.isqrt(q) ** 2 == q or (q % 3 == 0 and math.isqrt(q // 3) ** 2 == q // 3)]
    require(len(qs_expected) == 47 and [c[0] for c in jc2_crit30_ODD_47] == qs_expected, "47-cert q list mismatch")
    for q, p, b, h_targ, exp_res in jc2_crit30_ODD_47:
        require(is_prime_int(p) and p > 3 and (2 * q - 1) % p != 0 and (2 * q + 2) % p != 0, "47-cert bad prime")
        require((4 * b * b - 3) % p == 0 and q <= h_targ <= 2 * q - 2, "47-cert bad b or h")
        c = (3 * (1 - b)) % p
        inv6 = mod_inv_prime(6, p)
        c_const = ((2 * q - 1) * (2 * q + 2)) % p
        slope = (4 * q + 1) % p
        x = [0] * q
        y = [0] * q
        xr = [0] * q
        yr = [0] * q
        x0 = (-3 * mod_inv_prime(2 * q - 1, p)) % p
        x[0] = x0
        y[0] = 1
        xr[q - 1] = x0
        yr[q - 1] = 1
        c_2q2 = (2 * q + 2) % p
        w_fac = (-(2 * q - 1) * inv6) % p
        for h in range(1, q):
            det = (c_const + slope * h) % p
            require(det != 0, "47-cert det == 0 mod p")
            idet = mod_inv_prime(det, p)
            dh = ((2 * (q + h - 1) * c + 6 * b) * x[h - 1] + 6 * (c - b) * y[h - 1]) % p
            xs1 = x[1:h]
            xsr = xr[q - h:q - 1]
            ys1 = y[1:h]
            ysr = yr[q - h:q - 1]
            sm = (
                (1 - 2 * q - h) * sum(u * v for u, v in zip(xs1, xsr))
                - 6 * sum(u * v for u, v in zip(xs1, ysr))
                + 3 * sum(u * v for u, v in zip(ys1, ysr))
            ) % p
            wh = (w_fac * sm) % p
            xh = ((c_2q2 * dh - 3 * wh) * idet) % p
            yh = (((2 * q + 2 * h - 1) * wh - h * dh) * idet) % p
            x[h] = xh
            y[h] = yh
            xr[q - 1 - h] = xh
            yr[q - 1 - h] = yh
        lo = h_targ - (q - 1)
        cnt = q - lo
        xs1 = x[lo:q]
        xsr = xr[0:cnt]
        ys1 = y[lo:q]
        ysr = yr[0:cnt]
        res = (
            (1 - 2 * q - h_targ) * sum(u * v for u, v in zip(xs1, xsr))
            - 6 * sum(u * v for u, v in zip(xs1, ysr))
            + 3 * sum(u * v for u, v in zip(ys1, ysr))
        ) % p
        require(res == exp_res and res != 0, "47-cert residue mismatch")

    # 3. Theorem B2 (Q_1 = 0 constant branch over Q(sqrt 3)) & all 50 critical d=2q certs (51..100)
    for q in (3, 14, 51, 100):
        # In Q(b) with b^2 = 3/4 -> work in Q(sqrt 3) where b = +- (1/2) sqrt 3 (pi2 = 3)
        for sgn in (1, -1):
            b_q = ((0, 1), rat_norm(sgn, 2))
            c_q = qpi_op(((3, 1), (0, 1)), qpi_op(((1, 1), (0, 1)), b_q, 3, "sub"), 3, "mul")
            d_q = qpi_op(qpi_op(((2 * q, 1), (0, 1)), c_q, 3, "mul"), qpi_op(((3, 1), (0, 1)), b_q, 3, "mul"), 3, "add")
            n_q = qpi_op(((3, 1), (0, 1)), qpi_op(b_q, c_q, 3, "sub"), 3, "mul")
            lhs_b2 = qpi_op(
                qpi_op(
                    qpi_op(((1 - 4 * q, 1), (0, 1)), qpi_op(n_q, n_q, 3, "mul"), 3, "mul"),
                    qpi_op(((-6, 1), (0, 1)), qpi_op(n_q, d_q, 3, "mul"), 3, "mul"),
                    3, "add",
                ),
                qpi_op(((3, 1), (0, 1)), qpi_op(d_q, d_q, 3, "mul"), 3, "mul"),
                3, "add",
            )
            rhs_b2 = qpi_op(
                (rat_norm(27 * ((2 * q - 1) ** 2), 4), (0, 1)),
                qpi_op(((7, 1), (0, 1)), qpi_op(((8, 1), (0, 1)), b_q, 3, "mul"), 3, "sub"),
                3, "mul",
            )
            require(lhs_b2 == rhs_b2 and lhs_b2 != ((0, 1), (0, 1)), "Theorem B2 Q_1=0 identity failed")

    require([c[0] for c in jc2_crit30_SPLIT_50] == list(range(51, 101)), "SPLIT_50 q range != 51..100")
    for q, p in jc2_crit30_SPLIT_50:
        require(is_prime_int(p) and p > q + 2 and (2 * q - 1) % p != 0 and (q + 1) % p != 0 and (4 * q - 1) % p != 0, "SPLIT_50 bad prime")
        b_roots = [bb for bb in range(1, p) if (4 * bb * bb - 3) % p == 0]
        g_roots = [gg for gg in range(1, p) if ((1 - 4 * q) * gg * gg - 6 * gg + 3) % p == 0]
        require(len(b_roots) == 2 and len(g_roots) == 2, "SPLIT_50 prime does not split both quadratics")
        for gg in g_roots:
            require((q * gg + 2 * q + 2) % p != 0, "SPLIT_50 y_q denominator zero")
        c_const = ((2 * q - 1) * (2 * q + 2)) % p
        slope = (4 * q + 1) % p
        idets = [0, 0] + [mod_inv_prime((c_const + slope * h) % p, p) for h in range(2, q)]
        inv3 = mod_inv_prime(3, p)
        inv6 = mod_inv_prime(6, p)
        x0 = (-3 * mod_inv_prime(2 * q - 1, p)) % p
        q0_inv = mod_inv_prime((6 * (q + 1) * mod_inv_prime(2 * q - 1, p)) % p, p)
        w_fac = (-(2 * q - 1) * inv6) % p
        c_2q2 = (2 * q + 2) % p
        for bb in b_roots:
            cc = (3 * (1 - bb)) % p
            pre_s = []
            for s in range(q + 2):
                x = [0] * q
                y = [0] * q
                xr = [0] * q
                yr = [0] * q
                x[0] = x0
                y[0] = 1
                xr[q - 1] = x0
                yr[q - 1] = 1
                x[1] = s
                d1 = ((2 * q * cc + 6 * bb) * x0 + 6 * (cc - bb)) % p
                y1 = ((d1 - (2 * q + 1) * s) * inv3) % p
                y[1] = y1
                xr[q - 2] = s
                yr[q - 2] = y1
                for h in range(2, q):
                    idet = idets[h]
                    dh = ((2 * (q + h - 1) * cc + 6 * bb) * x[h - 1] + 6 * (cc - bb) * y[h - 1]) % p
                    xs1 = x[1:h]
                    xsr = xr[q - h:q - 1]
                    ys1 = y[1:h]
                    ysr = yr[q - h:q - 1]
                    sm = (
                        (1 - 2 * q - h) * sum(u * v for u, v in zip(xs1, xsr))
                        - 6 * sum(u * v for u, v in zip(xs1, ysr))
                        + 3 * sum(u * v for u, v in zip(ys1, ysr))
                    ) % p
                    wh = (w_fac * sm) % p
                    xh = ((c_2q2 * dh - 3 * wh) * idet) % p
                    yh = (((2 * q + 2 * h - 1) * wh - h * dh) * idet) % p
                    x[h] = xh
                    y[h] = yh
                    xr[q - 1 - h] = xh
                    yr[q - 1 - h] = yh
                xs1 = x[1:q]
                xsr = xr[0:q - 1]
                ys1 = y[1:q]
                ysr = yr[0:q - 1]
                smq = (
                    (1 - 3 * q) * sum(u * v for u, v in zip(xs1, xsr))
                    - 6 * sum(u * v for u, v in zip(xs1, ysr))
                    + 3 * sum(u * v for u, v in zip(ys1, ysr))
                ) % p
                wq = (w_fac * smq) % p
                dq = ((2 * (2 * q - 1) * cc + 6 * bb) * x[q - 1] + 6 * (cc - bb) * y[q - 1]) % p
                q1_v = (-4 * q * x0 * s - 6 * (x0 * y1 + s) + 6 * y1) % p
                pre_s.append((x[q - 1], y[q - 1], wq, dq, q1_v))
            for gg in g_roots:
                iyq = mod_inv_prime((q * gg + 2 * q + 2) % p, p)
                fs = []
                hs = []
                for xq1, yq1, wq, dq, q1_v in pre_s:
                    yq = (wq * iyq) % p
                    xq = (gg * yq) % p
                    z_v = ((dq - (4 * q - 1) * xq - 3 * yq) * q0_inv) % p
                    fs.append((-(4 * q * cc + 6 * bb) * xq + 6 * (bb - cc) * yq + z_v * q1_v) % p)
                    hs.append((2 * ((2 - 4 * q) * gg - 3) * xq1 + 6 * (1 - gg) * yq1) % p)
                f_poly = fp_poly_interp_and_gcd(fs, None, p, "interp")
                h_poly = fp_poly_interp_and_gcd(hs, None, p, "interp")
                df = fp_poly_interp_and_gcd(f_poly, None, p, "deg")
                dh_deg = fp_poly_interp_and_gcd(h_poly, None, p, "deg")
                require(df == q + 1 or dh_deg == q - 1, "SPLIT_50 common projective root at infinity")
                g_fh = fp_poly_interp_and_gcd(f_poly, h_poly, p, "gcd")
                require(fp_poly_interp_and_gcd(g_fh, None, p, "deg") == 0, "SPLIT_50 gcd(F,H) != 1")
    return (len(jc2_crit30_ODD_47), len(jc2_crit30_SPLIT_50))


def audit_jc2_crit30_quadratic_base_all():
    # 1. Symbolic check of C*D^2 + 6*N^2 == -108*(4b^2 - 3)^2 * (7b^2 + 2b - 7) on 9 integer b values (deg 6 polynomial!)
    for b_v in range(-4, 5):
        n_v = 24 * (b_v ** 3) - 48 * (b_v ** 2) - 18 * b_v + 36
        d_v = 18 * b_v - 6
        c_v = -48 * (b_v ** 4) + 72 * (b_v ** 2) - 27
        lhs = c_v * (d_v ** 2) + 6 * (n_v ** 2)
        rhs = -108 * ((4 * b_v * b_v - 3) ** 2) * (7 * b_v * b_v + 2 * b_v - 7)
        require(lhs == rhs, "q=d=3 zero-high-block polynomial identity failed")

    # Verify all 4 zero-high-block solutions directly satisfy E = (1-Theta)P^2 + P - 3t - 6TP + 3T^2 - 3T == 0!
    # Branch 1: 4b^2 = 3 -> u = 0, P = -1 + 3(1-b)t, T = bt (in Q(sqrt 3), pi2=3)
    # Branch 2: 7b^2 + 2b - 7 = 0 -> b = (-1 +- 5*sqrt(2))/7 (in Q(sqrt 2), pi2=2), u = N/D
    zero_3 = ((0, 1), (0, 1))
    for sgn in (1, -1):
        b_2 = (rat_norm(-1, 7), rat_norm(5 * sgn, 7))
        b2 = qpi_op(b_2, b_2, 2, "mul")
        b3 = qpi_op(b2, b_2, 2, "mul")
        n_q = qpi_op(
            qpi_op(qpi_op(((24, 1), (0, 1)), b3, 2, "mul"), qpi_op(((-48, 1), (0, 1)), b2, 2, "mul"), 2, "add"),
            qpi_op(qpi_op(((-18, 1), (0, 1)), b_2, 2, "mul"), ((36, 1), (0, 1)), 2, "add"),
            2, "add",
        )
        d_q = qpi_op(qpi_op(((18, 1), (0, 1)), b_2, 2, "mul"), ((-6, 1), (0, 1)), 2, "add")
        u_q = qpi_op(n_q, d_q, 2, "div")
        p0 = ((-1, 1), (0, 1))
        p1 = qpi_op(((3, 1), (0, 1)), qpi_op(((1, 1), (0, 1)), b_2, 2, "sub"), 2, "mul")
        p2 = qpi_op(qpi_op(((3, 1), (0, 1)), qpi_op(((4, 1), (0, 1)), b2, 2, "mul"), 2, "sub"), u_q, 2, "sub")
        p_arr = [p0, p1, p2, zero_3, zero_3]
        t_arr = [zero_3, b_2, u_q, zero_3, zero_3]
        for deg_m in range(5):
            e_m = p_arr[deg_m] if deg_m < 3 else zero_3
            if deg_m == 1:
                e_m = qpi_op(e_m, ((-3, 1), (0, 1)), 2, "add")
            e_m = qpi_op(e_m, qpi_op(((-3, 1), (0, 1)), t_arr[deg_m], 2, "mul"), 2, "add")
            for i in range(deg_m + 1):
                j = deg_m - i
                if i <= 2 and j <= 2:
                    pp = qpi_op(p_arr[i], p_arr[j], 2, "mul")
                    e_m = qpi_op(e_m, qpi_op(((1 - deg_m, 1), (0, 1)), pp, 2, "mul"), 2, "add")
                    tp = qpi_op(t_arr[i], p_arr[j], 2, "mul")
                    e_m = qpi_op(e_m, qpi_op(((-6, 1), (0, 1)), tp, 2, "mul"), 2, "add")
                    tt = qpi_op(t_arr[i], t_arr[j], 2, "mul")
                    e_m = qpi_op(e_m, qpi_op(((3, 1), (0, 1)), tt, 2, "mul"), 2, "add")
            require(e_m == zero_3, "quadratic zero-high-block solution failed direct E=0 substitution")

    # 2. q=d=3 nonzero high block mod 19: g in {5, 9}, deg F = 4, deg V = 3, gcd(F,V) = b^2 + 4, gcd(F, F') = 1
    p19 = 19
    g_r19 = [g for g in range(p19) if (5 * g * g + 6 * g - 3) % p19 == 0]
    require(g_r19 == [5, 9], "q=d=3 mod 19 roots != [5, 9]")
    for g in g_r19:
        inv_2g12 = mod_inv_prime(2 * g + 12, p19)
        inv_5g3 = mod_inv_prime(5 * g + 3, p19)
        fs = []
        vs = []
        for b_v in range(6):
            u_v = ((24 * g + 18 - (32 * g + 24) * b_v * b_v) * inv_2g12) % p19
            n_v = (24 * (b_v ** 3) - 48 * (b_v ** 2) - 18 * b_v + 36) % p19
            d_v = (18 * b_v - 6) % p19
            c_v = (-48 * (b_v ** 4) + 72 * (b_v ** 2) - 27) % p19
            v_v = ((n_v - d_v * u_v) * inv_5g3) % p19
            f_v = (c_v + 6 * u_v * u_v + ((12 * g + 24) * b_v - 18 * g - 18) * v_v) % p19
            fs.append(f_v)
            vs.append(v_v)
        f_p = fp_poly_interp_and_gcd(fs, None, p19, "interp")
        v_p = fp_poly_interp_and_gcd(vs, None, p19, "interp")
        require(fp_poly_interp_and_gcd(f_p, None, p19, "deg") == 4, "q=d=3 deg F != 4")
        require(fp_poly_interp_and_gcd(v_p, None, p19, "deg") == 3, "q=d=3 deg V != 3")
        g_fv = fp_poly_interp_and_gcd(f_p, v_p, p19, "gcd")
        require(g_fv == [4, 0, 1], "q=d=3 gcd(F,V) != b^2 + 4 mod 19")
        df_p = [((i + 1) * f_p[i + 1]) % p19 for i in range(4)]
        g_ff = fp_poly_interp_and_gcd(f_p, df_p, p19, "gcd")
        require(fp_poly_interp_and_gcd(g_ff, None, p19, "deg") == 0, "q=d=3 F not squarefree mod 19")

    # 3. General separation theorem q = d > 2k and q = d = 4 mod 17 check
    for k_deg in range(1, 15):
        for q_v in range(2 * k_deg + 1, 2 * k_deg + 12):
            for i_v in range(k_deg + 1, q_v):
                require((q_v + i_v + 2) ** 2 - 6 * (q_v + 1) > 0, "separation discriminant not strictly positive")
    p17 = 17
    g_r17 = [g for g in range(p17) if (7 * g * g + 6 * g - 3) % p17 == 0]
    require(g_r17 == [8, 13], "q=d=4 mod 17 g roots != [8, 13]")
    got_17 = []
    for g in g_r17:
        b_v = ((4 * g + 3) * mod_inv_prime(3 * g + 4, p17)) % p17
        u_v = ((10 * g + 6) * (3 - 4 * b_v * b_v) * mod_inv_prime(4 * g + 12, p17)) % p17
        n_v = (24 * (b_v ** 3) - 48 * (b_v ** 2) - 18 * b_v + 36) % p17
        d_v = (18 * b_v - 6) % p17
        got_17.append((g, b_v, u_v, (d_v * u_v - n_v) % p17))
    require(got_17 == [(8, 14, 12, 15), (13, 8, 0, 4)], "q=d=4 mod 17 tuples != [(8,14,12,15),(13,8,0,4)]")
    return (8, 4)


# === END PRODUCTION CORE ===


def require(cond, msg):
    if not cond:
        raise CheckError(msg)


def make_require_for_ns(err_cls):
    def _req(cond, msg):
        if not cond:
            raise err_cls(msg)
    return _req


MUTATION_TABLE = (
    ('is_prime_int',
     (
        'if n < 2:\n'
        '        return False'
    ),
     (
        'if n < 2:\n'
        '        return True'
    ),
     'prim'),
    ('is_prime_int',
     (
        '    if n % 2 == 0:\n'
        '        return n == 2'
    ),
     (
        '    if n % 2 == 0:\n'
        '        return False'
    ),
     'prim'),
    ('ord_mod_prime',
     (
        'if a_mod == 1:\n'
        '        return 1'
    ),
     (
        'if a_mod == 1:\n'
        '        return 2'
    ),
     'prim'),
    ('ord_mod_prime',
     (
        '        while res % q == 0 and pow(a_mod, res // q, p) == 1:\n'
        '            res //= q'
    ),
     (
        '        while res % q == 0 and pow(a_mod, res // q, p) == 1:\n'
        '            break'
    ),
     'prim'),
    ('v2_int',
     (
        '    cnt = 0\n'
        '    while (val & 1) == 0:'
    ),
     (
        '    cnt = 0\n'
        '    while (val & 3) == 0:'
    ),
     'prim'),
    ('v2_int',
     (
        '        val >>= 1\n'
        '        cnt += 1'
    ),
     (
        '        val >>= 1\n'
        '        cnt += 2'
    ),
     'prim'),
    ('mod_inv_prime',
     (
        '    require(rem != 0, "mod_inv_prime division by zero")\n'
        '    return pow(rem, p - 2, p)'
    ),
     (
        '    require(rem != 0, "mod_inv_prime division by zero")\n'
        '    return pow(rem, p - 3, p)'
    ),
     'prim'),
    ('mod_inv_prime',
     (
        '    rem = a % p\n'
        '    require(rem != 0, "mod_inv_prime division by zero")'
    ),
     (
        '    rem = a % p\n'
        '    require(rem == 0, "mod_inv_prime division by zero")'
    ),
     'prim'),
    ('rat_norm',
     (
        '        den = -den\n'
        '    if num == 0:\n'
        '        return (0, 1)'
    ),
     (
        '        den = -den\n'
        '    if num == 0:\n'
        '        return (1, 1)'
    ),
     'prim'),
    ('rat_norm',
     (
        '    g = math.gcd(abs(num), den)\n'
        '    return (num // g, den // g)'
    ),
     (
        '    g = math.gcd(abs(num), den)\n'
        '    return (num, den + 1)'
    ),
     'prim'),
    ('rat_op',
     (
        '    if op == "add":\n'
        '        return rat_norm(an * bd + bn * ad, ad * bd)'
    ),
     (
        '    if op == "add":\n'
        '        return rat_norm(an * bd - bn * ad, ad * bd)'
    ),
     'prim'),
    ('rat_op',
     (
        '    if op == "sub":\n'
        '        return rat_norm(an * bd - bn * ad, ad * bd)'
    ),
     (
        '    if op == "sub":\n'
        '        return rat_norm(an * bd + bn * ad, ad * bd)'
    ),
     'prim'),
    ('qpi_op',
     (
        '        p00 = rat_op(x0, y0, "mul")\n'
        '        p11 = rat_op(rat_op(x1, y1, "mul"), (pi2, 1), "mul")'
    ),
     (
        '        p00 = rat_op(x0, y0, "mul")\n'
        '        p11 = rat_op(x1, y1, "mul")'
    ),
     'prim'),
    ('qpi_op',
     (
        '        require(norm_y[0] != 0, "qpi_op zero norm divisor")\n'
        '        conj_y = (y0, (-y1[0], y1[1]))'
    ),
     (
        '        require(norm_y[0] != 0, "qpi_op zero norm divisor")\n'
        '        conj_y = (y0, y1)'
    ),
     'prim'),
    ('qpi_nu',
     (
        '    x0, x1 = x\n'
        '    v0 = INF_NU if x0[0] == 0 else 2 * (v2_int(x0[0]) - v2_int(x0[1]))'
    ),
     (
        '    x0, x1 = x\n'
        '    v0 = INF_NU if x0[0] == 0 else 2 * (v2_int(x0[0]) + v2_int(x0[1])) + 2'
    ),
     'prim'),
    ('qpi_nu',
     (
        '    v0 = INF_NU if x0[0] == 0 else 2 * (v2_int(x0[0]) - v2_int(x0[1]))\n'
        '    v1 = INF_NU if x1[0] == 0 else 1 + 2 * (v2_int(x1[0]) - v2_int(x1[1]))'
    ),
     (
        '    v0 = INF_NU if x0[0] == 0 else 2 * (v2_int(x0[0]) - v2_int(x0[1]))\n'
        '    v1 = INF_NU if x1[0] == 0 else 3 + 2 * (v2_int(x1[0]) - v2_int(x1[1]))'
    ),
     'prim'),
    ('cyclotomic_eval_int',
     (
        '    for d in divs:\n'
        '        cur = pow(x_val, d) - 1'
    ),
     (
        '    for d in divs:\n'
        '        cur = pow(x_val, d) + 1'
    ),
     'e889_41704_g'),
    ('cyclotomic_eval_int',
     (
        '        vals[d] = cur\n'
        '    return (vals[f], sum(1 for k in range(1, f + 1) if math.gcd(k, f) == 1))'
    ),
     (
        '        vals[d] = cur\n'
        '    return (vals[f], sum(1 for k in range(1, f + 1) if math.gcd(k, f) >= 1))'
    ),
     'e889_41704_g'),
    ('gram_cert_verify_3gate',
     (
        '        dot = sum(c_vec[j] * row[j] for j in range(dim))\n'
        '        if dot % big_p != 0:'
    ),
     (
        '        dot = sum(c_vec[j] * row[j] for j in range(dim))\n'
        '        if dot % big_p == 0:'
    ),
     'e889_41704_g'),
    ('gram_cert_verify_3gate',
     (
        '            d_cur = sub[sz - 1][sz - 1]\n'
        '        if d_cur <= r2 * d_prev:'
    ),
     (
        '            d_cur = sub[sz - 1][sz - 1]\n'
        '        if d_cur >= r2 * d_prev:'
    ),
     'e889_41704_g'),
    ('audit_e889_41704_gates_and_aurifeuillean',
     (
        '            lf = sum(1 for f in range(1, 2 * h + 1) if (2 * h) % f == 0 and h % f != 0)\n'
        '        s_no_new = lf + req_c - 3'
    ),
     (
        '            lf = sum(1 for f in range(1, 2 * h + 1) if (2 * h) % f == 0 and h % f != 0)\n'
        '        s_no_new = lf + req_c - 5'
    ),
     'e889_41704_g'),
    ('audit_e889_41704_gates_and_aurifeuillean',
     (
        '        rhs_sq = (12 * box_b + 60) ** 2\n'
        '        require(rhs_sq - lhs_sq == 1272 * box_b + 3452 and lhs_sq < rhs_sq, "4D norm bound failed")'
    ),
     (
        '        rhs_sq = (12 * box_b + 60) ** 2\n'
        '        require(rhs_sq - lhs_sq == 1272 * box_b + 3450 and lhs_sq < rhs_sq, "4D norm bound failed")'
    ),
     'e889_41704_g'),
    ('e889_41704_build_prime_boards',
     (
        '    p150 = sorted(by_l[0] + p840_odd + [p for q in e889_41704_Q11 for p in by_l[q]])\n'
        '    require(len(p150) == 150, "P_150 count != 150")'
    ),
     (
        '    p150 = sorted(by_l[0] + p840_odd + [p for q in e889_41704_Q11 for p in by_l[q]])\n'
        '    require(len(p150) == 151, "P_150 count != 150")'
    ),
     'e889_41704_w'),
    ('e889_41704_build_prime_boards',
     (
        '    )\n'
        '    require(len(p71) == 71, "2-factor prime supplement != 71")'
    ),
     (
        '    )\n'
        '    require(len(p71) == 70, "2-factor prime supplement != 71")'
    ),
     'e889_41704_w'),
    ('audit_e889_41704_witnesses',
     (
        '    )\n'
        '    require(per_1873 == 156 and (u1 % 156, v1 % 156, t1 % 156) == (36, 36, 150), "1873 period/fiber mismatch")'
    ),
     (
        '    )\n'
        '    require(per_1873 == 78 and (u1 % 156, v1 % 156, t1 % 156) == (36, 36, 150), "1873 period/fiber mismatch")'
    ),
     'e889_41704_w'),
    ('audit_e889_41704_witnesses',
     (
        '    require(tuple(j267_pers) == (107, 323, 724, 289), "j=267 periods mismatch")\n'
        '    require(math.lcm(9240, *j267_pers) == 982620380280, "j=267 fiber lcm mismatch")'
    ),
     (
        '    require(tuple(j267_pers) == (107, 323, 724, 289), "j=267 periods mismatch")\n'
        '    require(math.lcm(9240, *j267_pers) == 982620380281, "j=267 fiber lcm mismatch")'
    ),
     'e889_41704_w'),
    ('e889_41704_ln1p_lb_rat',
     (
        '        return (0, 1)\n'
        '    y = rat_norm(num, 2 * den + num)'
    ),
     (
        '        return (0, 1)\n'
        '    y = rat_norm(num, 3 * den + num)'
    ),
     'e889_41704_ln'),
    ('e889_41704_ln1p_lb_rat',
     (
        '        cur = rat_op(cur, y2, "mul")\n'
        '    return rat_op((2, 1), acc, "mul")'
    ),
     (
        '        cur = rat_op(cur, y2, "mul")\n'
        '    return rat_op((3, 1), acc, "mul")'
    ),
     'e889_41704_ln'),
    ('e889_41704_reconstruct_parents_and_gates',
     (
        '                        parents_47328.append((u, v, t, r, is_c3, fa, fb))\n'
        '    require(len(parents_47328) == 47328, "reconstructed mod-840 parents != 47328")'
    ),
     (
        '                        parents_47328.append((u, v, t, r, is_c3, fa, fb))\n'
        '    require(len(parents_47328) == 47320, "reconstructed mod-840 parents != 47328")'
    ),
     'e889_41704_p'),
    ('e889_41704_reconstruct_parents_and_gates',
     (
        '                require(min(e_vals) == 48 and max(e_vals) == 62, "q=67 +839 hit range != [48,62]")\n'
        '    require(ub_147 == 147, "outer union-bound layer count != 147")'
    ),
     (
        '                require(min(e_vals) == 48 and max(e_vals) == 62, "q=67 +839 hit range != [48,62]")\n'
        '    require(ub_147 == 146, "outer union-bound layer count != 147")'
    ),
     'e889_41704_p'),
    ('audit_e889_41704_roots_and_gcd3',
     (
        '        wu *= 2\n'
        '    require(len(r871) == 225 and sum(w % 1000003 for w in r871) == 113209755, "B=871 225 roots/checksum mismatch")'
    ),
     (
        '        wu *= 2\n'
        '    require(len(r871) == 224 and sum(w % 1000003 for w in r871) == 113209755, "B=871 225 roots/checksum mismatch")'
    ),
     'e889_41704_r'),
    ('audit_e889_41704_roots_and_gcd3',
     (
        '    max_cc = max(tot_c)\n'
        '    require(max_ab == 246000328 and max_cc == 82603851, "6004x5 per-parent max weights mismatch")'
    ),
     (
        '    max_cc = max(tot_c)\n'
        '    require(max_ab == 246000329 and max_cc == 82603851, "6004x5 per-parent max weights mismatch")'
    ),
     'e889_41704_r'),
    ('vizing_partial_matchings',
     (
        '                stack.append((used | (1 << first) | (1 << j), cur + ((first, j),)))\n'
        '        stack.append((used | (1 << first), cur))'
    ),
     (
        '                stack.append((used | (1 << first) | (1 << j), cur + ((first, j),)))\n'
        '        pass'
    ),
     'viz_d4_10_d4_fast'),
    ('vizing_partial_matchings',
     (
        '            continue\n'
        '        for j in range(n - 1, first, -1):'
    ),
     (
        '            continue\n'
        '        for j in range(n - 1, first + 1, -1):'
    ),
     'viz_d4_10_d4_fast'),
    ('vizing_rg_orbits',
     (
        '                    mx = c\n'
        '            lim = mx + 2 if mx + 1 < max_colors else max_colors'
    ),
     (
        '                    mx = c\n'
        '            lim = mx + 1 if mx + 1 < max_colors else max_colors'
    ),
     'viz_d4_10_d4_fast'),
    ('vizing_rg_orbits',
     (
        '    require(k >= 0 and max_colors >= 2, "vizing_rg_orbits invalid args")\n'
        '    out = [()]'
    ),
     (
        '    require(k >= 0 and max_colors >= 2, "vizing_rg_orbits invalid args")\n'
        '    out = [(1,)]'
    ),
     'viz_d4_10_d4_fast'),
    ('vizing_d4_gen_cores',
     (
        '                    uni |= y_mult[i]\n'
        '            if bin(uni).count("1") < sz + 1:'
    ),
     (
        '                    uni |= y_mult[i]\n'
        '            if bin(uni).count("1") < sz + 2:'
    ),
     'viz_d4_10_d4'),
    ('vizing_d4_gen_cores',
     (
        '            for opt in row_opts[idx]:\n'
        '                if any(xd[c] >= 2 for c in opt):'
    ),
     (
        '            for opt in row_opts[idx]:\n'
        '                if any(xd[c] >= 1 for c in opt):'
    ),
     'viz_d4_10_d4'),
    ('vizing_d4_solve_takeover',
     (
        '                    if b == a:\n'
        '                        continue\n'
        '                    w1 = (wi & ~(3 << sh_i)) | (b << sh_i)'
    ),
     (
        '                    if b == a:\n'
        '                        continue\n'
        '                    w1 = wi'
    ),
     'viz_d4_10_d4'),
    ('vizing_d4_solve_takeover',
     (
        '                eu, ev = edges[ei]\n'
        '                av = 15 & ~(u_tup[eu] | u_tup[ev])'
    ),
     (
        '                eu, ev = edges[ei]\n'
        '                av = 7 & ~(u_tup[eu] | u_tup[ev])'
    ),
     'viz_d4_10_d4'),
    ('audit_viz_d4_10_delta4_all',
     (
        '    orbits_cache = {k: vizing_rg_orbits(k, 4) for k in (0, 2, 4)}\n'
        '    exp_cores = (1, 3, 12, 38, 88)'
    ),
     (
        '    orbits_cache = {k: vizing_rg_orbits(k, 4) for k in (0, 2, 4)}\n'
        '    exp_cores = (1, 3, 12, 38, 89)'
    ),
     'viz_d4_10_d4'),
    ('audit_viz_d4_10_delta4_all',
     (
        '        tot_tk += t_c[0] + t_c[2] + t_c[4]\n'
        '    require(tot_cores == 142 and tot_tk == 1060, "Delta=4 142/1060 totals mismatch")'
    ),
     (
        '        tot_tk += t_c[0] + t_c[2] + t_c[4]\n'
        '    require(tot_cores == 142 and tot_tk == 1061, "Delta=4 142/1060 totals mismatch")'
    ),
     'viz_d4_10_d4'),
    ('vizing_d3_4k2_census_r',
     (
        '            adj[v].append(u)\n'
        '        if any(len(adj[u]) > 3 for u in range(r)):'
    ),
     (
        '            adj[v].append(u)\n'
        '        if any(len(adj[u]) > 2 for u in range(r)):'
    ),
     'viz_d4_10_4k2'),
    ('vizing_d3_4k2_census_r',
     (
        '                seen_c.add(best_p)\n'
        '                if all(a == -1 or a != b for a, b in best_p):'
    ),
     (
        '                seen_c.add(best_p)\n'
        '                if all(a != -1 and a != b for a, b in best_p):'
    ),
     'viz_d4_10_4k2'),
    ('audit_viz_d4_10_delta3_4k2_and_spectral',
     (
        '    q_energy = sum((x_sign[u] + x_sign[v]) ** 2 for u, v in b_edges + list(extra_flaws))\n'
        '    require(q_energy == 4 * len(extra_flaws), "signless Laplacian x^T(D+A)x != 4h")'
    ),
     (
        '    q_energy = sum((x_sign[u] + x_sign[v]) ** 2 for u, v in b_edges + list(extra_flaws))\n'
        '    require(q_energy == 2 * len(extra_flaws), "signless Laplacian x^T(D+A)x != 4h")'
    ),
     'viz_d4_10_4k2'),
    ('audit_viz_d4_10_delta3_4k2_and_spectral',
     (
        '        tf_counts.append(ctf)\n'
        '    require(tuple(all_counts) == (2, 5, 7, 23, 34, 63) and sum(all_counts) == 134, "4K_2 single-tree counts != 2,5,7,23,34,63 (134)")'
    ),
     (
        '        tf_counts.append(ctf)\n'
        '    require(tuple(all_counts) == (2, 5, 7, 23, 34, 63) and sum(all_counts) == 135, "4K_2 single-tree counts != 2,5,7,23,34,63 (134)")'
    ),
     'viz_d4_10_4k2'),
    ('vizing_unsigned_peel_3',
     (
        '                        cj = (w // pj) % 3\n'
        '                        if cj == a and bad[w1 + (b - a) * pj]:'
    ),
     (
        '                        cj = (w // pj) % 3\n'
        '                        if cj == a and not bad[w1 + (b - a) * pj]:'
    ),
     'viz_d4_10_nm_fast'),
    ('vizing_unsigned_peel_3',
     (
        '                        continue\n'
        '                    w1 = w + (b - a) * pi'
    ),
     (
        '                        continue\n'
        '                    w1 = w'
    ),
     'viz_d4_10_nm_fast'),
    ('vizing_kempe_subcube',
     (
        '    res = 0\n'
        '    sub1 = vizing_kempe_subcube(left & right, k - 1, memo)'
    ),
     (
        '    res = 0\n'
        '    sub1 = 0'
    ),
     'viz_d4_10_nm_fast'),
    ('vizing_kempe_subcube',
     (
        '            out_i += step\n'
        '        sub_k = vizing_kempe_subcube(sub_l & sub_r, k - 2, memo)'
    ),
     (
        '            out_i += step\n'
        '        sub_k = 0'
    ),
     'viz_d4_10_nm_fast'),
    ('vizing_d3_forest_eval',
     (
        '    n_ports = n_direct + n_sleeves\n'
        '    signs = [0] * n_direct + [1] * n_sleeves'
    ),
     (
        '    n_ports = n_direct + n_sleeves\n'
        '    signs = [0] * n_direct + [0] * n_sleeves'
    ),
     'viz_d4_10_nm_fast'),
    ('vizing_d3_forest_eval',
     (
        '                surv = vizing_kempe_subcube(mask, len(act_pos), memo)\n'
        '                dead = mask & ~surv'
    ),
     (
        '                surv = vizing_kempe_subcube(mask, len(act_pos), memo)\n'
        '                dead = 0'
    ),
     'viz_d4_10_nm_fast'),
    ('audit_viz_d4_10_delta3_nonmatching_all',
     (
        '                require(rem1 == 5976 and rds[0] == 5832 and rds[-1] == 5832, "P3+2K2 35,46 5976->5832 mismatch")\n'
        '    require((tot_canon, tot_sp, tot_sg, tot_gm, tot_sv) == (107, 71, 33, 2, 1), "107 path-forest ledger != (107,71,33,2,1)")'
    ),
     (
        '                require(rem1 == 5976 and rds[0] == 5832 and rds[-1] == 5832, "P3+2K2 35,46 5976->5832 mismatch")\n'
        '    require((tot_canon, tot_sp, tot_sg, tot_gm, tot_sv) == (107, 71, 33, 3, 0), "107 path-forest ledger != (107,71,33,2,1)")'
    ),
     'viz_d4_10_nm'),
    ('audit_viz_d4_10_delta3_nonmatching_all',
     (
        '            good_cap.add((x0, x1, x2, x3))\n'
        '    require(len(good_cap) == 12 and good_cap.issubset(good_old), "cross-cap 12 accepted words mismatch")'
    ),
     (
        '            good_cap.add((x0, x1, x2, x3))\n'
        '    require(len(good_cap) == 18 and good_cap.issubset(good_old), "cross-cap 12 accepted words mismatch")'
    ),
     'viz_d4_10_nm'),
    ('jc2_zero_base_responses',
     (
        '        arr = [(0, 1)] * (max_s + 1)\n'
        '        arr[0] = rat_norm(-3, 2 * i - 1)'
    ),
     (
        '        arr = [(0, 1)] * (max_s + 1)\n'
        '        arr[0] = rat_norm(-1, 2 * i - 1)'
    ),
     'jc2_crit30_thma'),
    ('jc2_zero_base_responses',
     (
        '                if s == 0:\n'
        '                    acc = (-3, 1) if i == j else (-6, 1)'
    ),
     (
        '                if s == 0:\n'
        '                    acc = (-6, 1) if i == j else (-3, 1)'
    ),
     'jc2_crit30_thma'),
    ('audit_jc2_crit30_theorem_a',
     (
        '    odd_c = [n for n in range(len(c_arr)) if (c_arr[n][0] & 1) == 1]\n'
        '    require(odd_c == [0, 1, 2, 4, 8, 16, 32], "C_n mod 2 power-of-two support mismatch")'
    ),
     (
        '    odd_c = [n for n in range(len(c_arr)) if (c_arr[n][0] & 1) == 1]\n'
        '    require(odd_c == [0, 1, 2, 4, 8, 16], "C_n mod 2 power-of-two support mismatch")'
    ),
     'jc2_crit30_thma'),
    ('audit_jc2_crit30_theorem_a',
     (
        '        require(m8 == exp_m8, "Theorem A mod-8 tuple mismatch")\n'
        '        require(v2_int(h_map[(q, q + 2)][0][0]) == 2 + v2_int(q), "v_2(H_{q,q+2}(0)) != 2 + v_2(q)")'
    ),
     (
        '        require(m8 == exp_m8, "Theorem A mod-8 tuple mismatch")\n'
        '        require(v2_int(h_map[(q, q + 2)][0][0]) == 1 + v2_int(q), "v_2(H_{q,q+2}(0)) != 2 + v_2(q)")'
    ),
     'jc2_crit30_thma'),
    ('qpi_poly_op',
     (
        '            for (i2, j2), v2 in p2.items():\n'
        '                k = (i1 + i2, j1 + j2)'
    ),
     (
        '            for (i2, j2), v2 in p2.items():\n'
        '                k = (i1 + i2 + 1, j1 + j2)'
    ),
     'jc2_crit30_q14'),
    ('qpi_poly_op',
     (
        '            return 1000000000\n'
        '        return min(qpi_nu(v) for v in p1.values())'
    ),
     (
        '            return 1000000000\n'
        '        return max(qpi_nu(v) for v in p1.values())'
    ),
     'jc2_crit30_q14'),
    ('audit_jc2_crit30_q14_d28',
     (
        '            k3_val = qpi_op(((2, 1), (0, 1)), qpi_op(qpi_op(((4 - 2 * d, 1), (0, 1)), g_top, pi2, "mul"), ((-3, 1), (0, 1)), pi2, "add"), pi2, "mul")\n'
        '            require(qpi_nu(k3_val) == 2, "nu(k_3) != 2")'
    ),
     (
        '            k3_val = qpi_op(((2, 1), (0, 1)), qpi_op(qpi_op(((4 - 2 * d, 1), (0, 1)), g_top, pi2, "mul"), ((-3, 1), (0, 1)), pi2, "add"), pi2, "mul")\n'
        '            require(qpi_nu(k3_val) == 4, "nu(k_3) != 2")'
    ),
     'jc2_crit30_q14'),
    ('audit_jc2_crit30_q14_d28',
     (
        '                    l3_err = ze_s[i] + qpi_nu(ci)\n'
        '            require(qpi_nu(l3_poly[(0, 0)]) == -10 and l3_err == -9, "L_3 constant or error bound mismatch")'
    ),
     (
        '                    l3_err = ze_s[i] + qpi_nu(ci)\n'
        '            require(qpi_nu(l3_poly[(0, 0)]) == -12 and l3_err == -9, "L_3 constant or error bound mismatch")'
    ),
     'jc2_crit30_q14'),
    ('fp_poly_interp_and_gcd',
     (
        '            for i in range(n - step):\n'
        '                dd[i] = ((dd[i + 1] - dd[i]) * inv_s) % p'
    ),
     (
        '            for i in range(n - step):\n'
        '                dd[i] = ((dd[i + 1] + dd[i]) * inv_s) % p'
    ),
     'jc2_crit30_quad'),
    ('fp_poly_interp_and_gcd',
     (
        '        if da >= 0:\n'
        '            inv_a = mod_inv_prime(a[da], p)\n'
        '            return [(v * inv_a) % p for v in a[:da + 1]]'
    ),
     (
        '        if da >= 0:\n'
        '            inv_a = mod_inv_prime(a[da], p)\n'
        '            return [(v * inv_a + 1) % p for v in a[:da + 1]]'
    ),
     'jc2_crit30_quad'),
    ('audit_jc2_crit30_linear_base_all',
     (
        '        den_d = 2 * q - 1\n'
        '        require(v2_int(num_d) - v2_int(den_d) == 1, "even q delta 2-adic valuation != 1")'
    ),
     (
        '        den_d = 2 * q - 1\n'
        '        require(v2_int(num_d) - v2_int(den_d) == 2, "even q delta 2-adic valuation != 1")'
    ),
     'jc2_crit30_lin'),
    ('audit_jc2_crit30_linear_base_all',
     (
        '    qs_expected = [q for q in range(401, 2501) if math.isqrt(q) ** 2 == q or (q % 3 == 0 and math.isqrt(q // 3) ** 2 == q // 3)]\n'
        '    require(len(qs_expected) == 47 and [c[0] for c in jc2_crit30_ODD_47] == qs_expected, "47-cert q list mismatch")'
    ),
     (
        '    qs_expected = [q for q in range(401, 2501) if math.isqrt(q) ** 2 == q or (q % 3 == 0 and math.isqrt(q // 3) ** 2 == q // 3)]\n'
        '    require(len(qs_expected) == 46 and [c[0] for c in jc2_crit30_ODD_47] == qs_expected, "47-cert q list mismatch")'
    ),
     'jc2_crit30_lin'),
    ('audit_jc2_crit30_quadratic_base_all',
     (
        '        g_fv = fp_poly_interp_and_gcd(f_p, v_p, p19, "gcd")\n'
        '        require(g_fv == [4, 0, 1], "q=d=3 gcd(F,V) != b^2 + 4 mod 19")'
    ),
     (
        '        g_fv = fp_poly_interp_and_gcd(f_p, v_p, p19, "gcd")\n'
        '        require(g_fv == [3, 0, 1], "q=d=3 gcd(F,V) != b^2 + 4 mod 19")'
    ),
     'jc2_crit30_quad'),
    ('audit_jc2_crit30_quadratic_base_all',
     (
        '        got_17.append((g, b_v, u_v, (d_v * u_v - n_v) % p17))\n'
        '    require(got_17 == [(8, 14, 12, 15), (13, 8, 0, 4)], "q=d=4 mod 17 tuples != [(8,14,12,15),(13,8,0,4)]")'
    ),
     (
        '        got_17.append((g, b_v, u_v, (d_v * u_v - n_v) % p17))\n'
        '    require(got_17 == [(8, 14, 12, 0), (13, 8, 0, 4)], "q=d=4 mod 17 tuples != [(8,14,12,15),(13,8,0,4)]")'
    ),
     'jc2_crit30_quad'),
)

def run_mutation_probe(ns, probe_key, cached_boards, cached_old_45724, cached_jc2_resp):
    req = ns["require"]
    if probe_key == "prim":
        req(ns["is_prime_int"](2) and ns["is_prime_int"](13) and not ns["is_prime_int"](1) and not ns["is_prime_int"](9), "p")
        req(ns["ord_mod_prime"](1, 7) == 1 and ns["ord_mod_prime"](2, 7) == 3, "ord")
        req(ns["v2_int"](24) == 3 and ns["mod_inv_prime"](3, 11) == 4, "v2/inv")
        req(ns["rat_norm"](0, 5) == (0, 1) and ns["rat_norm"](6, 9) == (2, 3), "rn")
        req(ns["rat_op"]((1, 2), (1, 3), "add") == (5, 6) and ns["rat_op"]((1, 2), (1, 3), "sub") == (1, 6), "rop")
        q1 = ((1, 1), (1, 1))
        p_q = ns["qpi_op"](q1, q1, 174, "mul")
        req(p_q == ((175, 1), (2, 1)) and ns["qpi_op"](p_q, q1, 174, "div") == q1, "qpi")
        req(ns["qpi_nu"](((2, 3), (4, 1))) == 2 and ns["qpi_nu"](((8, 1), (2, 1))) == 3, "nu")
        return
    if probe_key == "e889_41704_g":
        ns["audit_e889_41704_gates_and_aurifeuillean"]()
        return
    if probe_key == "e889_41704_w":
        bds = ns["e889_41704_build_prime_boards"]()
        ns["audit_e889_41704_witnesses"](bds)
        return
    if probe_key == "e889_41704_ln":
        ln2 = ns["e889_41704_ln1p_lb_rat"](1, 1)
        # 0.69314718055 < ln2 < 0.69314718056 -> check 6931471805 * den < 10^10 * num < 6931471806 * den
        req(6931471805 * ln2[1] < 10000000000 * ln2[0] < 6931471806 * ln2[1], "ln2 precision failed")
        return
    if probe_key == "e889_41704_p":
        ns["e889_41704_reconstruct_parents_and_gates"](cached_boards)
        return
    if probe_key == "e889_41704_r":
        ns["audit_e889_41704_roots_and_gcd3"](cached_old_45724)
        return
    if probe_key == "viz_d4_10_d4_fast":
        pms = ns["vizing_partial_matchings"](4)
        orbs = ns["vizing_rg_orbits"](4, 4)
        req(len(pms) == 10 and len(orbs) == 15 and orbs[0] == (0, 0, 0, 0), "pms/orbs")
        return
    if probe_key == "viz_d4_10_d4":
        ns["audit_viz_d4_10_delta4_all"]()
        return
    if probe_key == "viz_d4_10_4k2":
        ns["audit_viz_d4_10_delta3_4k2_and_spectral"]()
        return
    if probe_key == "viz_d4_10_nm_fast":
        # Test unsigned peel on P_3 unshared (24 survivors) vs P_3 shared (0 survivors), plus P_4+K_2 & P_3+2K_2 35
        rem_u = ns["vizing_unsigned_peel_3"](0b110110, 2)
        req(rem_u in (0, 2), "u")
        r_p4k2, _ = ns["vizing_d3_forest_eval"]((4, 2), ((0, 3),))
        require_r35, rds35 = ns["vizing_d3_forest_eval"]((3, 2, 2), ((3, 5),))
        req(r_p4k2 == 0 and require_r35 == 25398 and rds35 == [16038, 1458, 0, 0], "forest_eval fast check failed")
        # Also test unsigned peel directly on C_3 unshared (must reduce 19 bad words out of 27 to 0!)
        good_c3 = 0
        for x0, x1, x2 in itertools.product((0, 1, 2), repeat=3):
            if x0 != x1 and x1 != x2 and x2 != x0:
                a0, a1, a2 = 3 - x0 - x1, 3 - x1 - x2, 3 - x2 - x0
                for c0 in (0, 1, 2):
                    if c0 == a0:
                        continue
                    for c1 in (0, 1, 2):
                        if c1 == a1:
                            continue
                        for c2 in (0, 1, 2):
                            if c2 != a2:
                                good_c3 |= (1 << (9 * c0 + 3 * c1 + c2))
        req(ns["vizing_unsigned_peel_3"](((1 << 27) - 1) ^ good_c3, 3) == 0, "C_3 unsigned peel != 0")
        return
    if probe_key == "viz_d4_10_nm":
        ns["audit_viz_d4_10_delta3_nonmatching_all"]()
        return
    if probe_key == "jc2_crit30_thma":
        r_small = ns["jc2_zero_base_responses"](36, 16)
        ns["audit_jc2_crit30_theorem_a"](r_small)
        return
    if probe_key == "jc2_crit30_q14":
        ns["audit_jc2_crit30_q14_d28"](cached_jc2_resp)
        return
    if probe_key == "jc2_crit30_lin":
        ns["audit_jc2_crit30_linear_base_all"]()
        return
    if probe_key == "jc2_crit30_quad":
        ns["audit_jc2_crit30_quadratic_base_all"]()
        return
    raise CheckError("unknown probe_key")


def run_hygiene_and_mutation_gate(cached_boards, cached_old_45724, cached_jc2_resp):
    src_path = Path(__file__).resolve()
    raw_bytes = src_path.read_bytes()
    require(not raw_bytes.startswith(b"\xef\xbb\xbf"), "UTF-8 BOM forbidden")
    require(b"\r" not in raw_bytes, "CR/CRLF forbidden")
    max_line_b = max(len(line) for line in raw_bytes.split(b"\n"))
    require(max_line_b <= 240, "line exceeds 240 UTF-8 bytes")

    full_src = raw_bytes.decode("utf-8")
    tree = ast.parse(full_src)
    div_cnt = assert_cnt = float_cnt = neg_pow_cnt = bit_cnt = match_cnt = 0
    for node in ast.walk(tree):
        if isinstance(node, ast.Div):
            div_cnt += 1
        elif isinstance(node, ast.Assert):
            assert_cnt += 1
        elif isinstance(node, ast.Constant) and isinstance(node.value, float):
            float_cnt += 1
        elif isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == "float":
            float_cnt += 1
        elif isinstance(node, ast.Attribute) and node.attr == "bit_count":
            bit_cnt += 1
        elif hasattr(ast, "Match") and isinstance(node, ast.Match):
            match_cnt += 1
        elif isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow):
            if isinstance(node.right, ast.UnaryOp) and isinstance(node.right.op, ast.USub):
                neg_pow_cnt += 1
        elif isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == "pow":
            if len(node.args) >= 2 and isinstance(node.args[1], ast.UnaryOp) and isinstance(node.args[1].op, ast.USub):
                neg_pow_cnt += 1
    require((div_cnt, assert_cnt, float_cnt, neg_pow_cnt, bit_cnt, match_cnt) == (0, 0, 0, 0, 0, 0),
            "AST hygiene gate violation")

    marker = "# === " + "END PRODUCTION CORE ==="
    require(full_src.count(marker) == 1, "missing unique END PRODUCTION CORE marker")
    core_src = full_src.split(marker)[0]
    core_tree = ast.parse(core_src)
    top_funcs = {n.name: (n.lineno, n.end_lineno) for n in core_tree.body if isinstance(n, ast.FunctionDef)}
    all_funcs = [n.name for n in ast.walk(core_tree) if isinstance(n, ast.FunctionDef)]
    require(len(all_funcs) == len(top_funcs) and "require" not in top_funcs, "nested def or require inside production core")

    # Verify 100% production function AST line-attributed mutation coverage (>= 2 unique anchors each)
    per_fn_muts = {fn: 0 for fn in top_funcs}
    killed = 0
    for fn, old_s, new_s, probe_key in MUTATION_TABLE:
        require(fn in top_funcs and old_s != new_s, "invalid mutation target")
        require(full_src.count(old_s) == 1 and core_src.count(old_s) == 1, "non-unique mutation anchor: " + old_s)
        idx = core_src.index(old_s)
        start_line = core_src[:idx].count("\n") + 1
        end_line = start_line + old_s.count("\n")
        fn_lo, fn_hi = top_funcs[fn]
        require(fn_lo <= start_line and end_line <= fn_hi, "mutation anchor outside AST span of " + fn)
        per_fn_muts[fn] += 1

        mut_core = core_src.replace(old_s, new_s, 1)
        ns = {"__builtins__": __builtins__}
        exec(compile(mut_core, "<mut_" + fn + ">", "exec"), ns)
        err_cls = ns["CheckError"]
        ns["require"] = make_require_for_ns(err_cls)
        caught_check_error = False
        try:
            run_mutation_probe(ns, probe_key, cached_boards, cached_old_45724, cached_jc2_resp)
        except err_cls:
            caught_check_error = True
        require(caught_check_error, "mutation survived: " + fn + " :: " + old_s)
        killed += 1

    for fn, cnt in per_fn_muts.items():
        require(cnt >= 2, "production function has < 2 mutations: " + fn)
    return (len(top_funcs), killed, max_line_b)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")

    gates_ok = audit_e889_41704_gates_and_aurifeuillean()
    boards = e889_41704_build_prime_boards()
    audit_e889_41704_witnesses(boards)
    old_45724 = e889_41704_reconstruct_parents_and_gates(boards)
    r871_n, r1700_n, jw_c3 = audit_e889_41704_roots_and_gcd3(old_45724)

    d4_cores, d4_tk = audit_viz_d4_10_delta4_all()
    d3_4k2_all, d3_4k2_tf = audit_viz_d4_10_delta3_4k2_and_spectral()
    d3_nm_canon, d3_cap_words = audit_viz_d4_10_delta3_nonmatching_all()

    jc2_resp = jc2_zero_base_responses(60, 16)
    audit_jc2_crit30_theorem_a(jc2_resp)
    audit_jc2_crit30_q14_d28(jc2_resp)
    n_odd47, n_split50 = audit_jc2_crit30_linear_base_all()
    qd3_sols, qd4_sols = audit_jc2_crit30_quadratic_base_all()

    n_funcs, n_killed, max_line_b = run_hygiene_and_mutation_gate(boards, old_45724, jc2_resp)

    report = {
        "audit": "vizing_d4_jc2_e889_audit",
        "verdict": "ALL_INDEPENDENT_CHECKS_PASS",
        "target_A_e889_41704": {
            "gates": gates_ok,
            "parents": [47328, 1600, 4, 45724, 4020, 41704],
            "common3": [6004, 376, 5628],
            "low_roots": [r871_n, 113209755, r1700_n, 792423226],
            "jw_common3": jw_c3,
            "outer_layers": [154, 147, 5, 2],
        },
        "target_B_viz_d4_10": {
            "delta4": [d4_cores, d4_tk, 0],
            "delta3_4k2": [d3_4k2_all, d3_4k2_tf],
            "delta3_nonmatching": [d3_nm_canon, 71, 33, 2, 1, d3_cap_words],
        },
        "target_C_jc2_crit30": {
            "q14_d28_closed": True,
            "linear_base_certs": [n_odd47, n_split50],
            "quadratic_base_qd": [qd3_sols, qd4_sols],
        },
        "hygiene_and_mutations": {
            "prod_funcs": n_funcs,
            "mutations_killed": n_killed,
            "ast_div_float_assert_negpow": [0, 0, 0, 0],
            "max_line_bytes": max_line_b,
        },
    }
    payload = json.dumps(report, sort_keys=True, separators=(",", ":"))
    digest = hashlib.sha256(payload.encode("utf-8")).hexdigest()[:16]
    sys.stdout.write(payload + "\n")
    sys.stdout.write("AUDIT_CERT_SHA256_16=" + digest + "\n")


if __name__ == "__main__":
    main()
