import ast
import hashlib
import math
import os
import subprocess
import sys
import tempfile


def fail(msg):
    sys.stderr.write("FAIL: " + msg + chr(10))
    sys.exit(1)


def require(cond, msg):
    if not cond:
        fail(msg)


def qdiv(a, b):
    q, r = divmod(a, b)
    require(r == 0, "exact_div:" + str(a) + ":" + str(b))
    return q


def mod_rem(a, m):
    _, r = divmod(a, m)
    return r


def ipow(base, exp):
    require(exp >= 0, "neg_exp")
    res = 1
    i = 0
    while i < exp:
        res = res * base
        i = i + 1
    return res


def rat_norm(n, d):
    require(d != 0, "zero_den")
    if d < 0:
        n = -n
        d = -d
    g = math.gcd(abs(n), d)
    return (qdiv(n, g), qdiv(d, g))


def rat_add(a, b):
    return rat_norm(a[0] * b[1] + b[0] * a[1], a[1] * b[1])


def rat_sub(a, b):
    return rat_norm(a[0] * b[1] - b[0] * a[1], a[1] * b[1])


def rat_mul(a, b):
    return rat_norm(a[0] * b[0], a[1] * b[1])


def rat_lt(a, b):
    return a[0] * b[1] < b[0] * a[1]


def rat_le(a, b):
    return a[0] * b[1] <= b[0] * a[1]


def cf_eval(seq):
    require(len(seq) >= 1, "empty_cf")
    val = (seq[len(seq) - 1], 1)
    idx = len(seq) - 2
    while idx >= 0:
        require(val[0] > 0, "nonpos_tail")
        val = rat_add((seq[idx], 1), (val[1], val[0]))
        idx = idx - 1
    return val


def probe_t1_cf_intervals():
    c_m01_o_meas_num = 3
    c_m02_oe_left_num = 2
    c_m03_r2_wit_num = 7
    c_m04_o0e_wit_num = 19
    c_m05_prod_gap_r2 = 9

    for r in (2, 3, 4, 5, 6, 8, 10):
        cov_bound = rat_norm(c_m01_o_meas_num, r * (r + 1))
        require(rat_le(cov_bound, (1, 2)), "m01_o_meas")
        miss_bound = rat_sub((1, 1), cov_bound)
        require(rat_le((1, 2), miss_bound), "m01_o_miss")

        a_max = cf_eval([-1, r])
        b_max = cf_eval([0, 1, r, 1])
        left_ep = rat_add(a_max, b_max)
        exp_left = rat_norm(c_m02_oe_left_num, r * (r + 2))
        require(left_ep == exp_left, "m02_oe_left")
        right_ep = rat_norm(1, r + 1)
        require(rat_lt(left_ep, right_ep), "m02_gap_pos")
        width = rat_sub(right_ep, left_ep)
        exp_w = rat_norm(r * r - 2, r * (r + 1) * (r + 2))
        require(width == exp_w, "m02_gap_width")

    r1_left = rat_add(cf_eval([-1, 1]), cf_eval([0, 1, 1, 1]))
    require(not rat_lt(r1_left, (1, 2)), "r1_overlap")

    z_oe = rat_norm(c_m03_r2_wit_num, 24)
    require(rat_lt((1, 4), z_oe) and rat_lt(z_oe, (1, 3)), "m03_r2_wit")
    for s in (-1, 0):
        for b1 in range(1, 15):
            lo = rat_add((s, 1), rat_add((1, 3), cf_eval([0, b1, 2])))
            hi = rat_add((s, 1), rat_add((1, 2), cf_eval([0, b1, 2, 1])))
            inside = rat_le(lo, z_oe) and rat_le(z_oe, hi)
            require(not inside, "m03_cyl_hit")

    require(cf_eval([0, 3, 2, 3]) == (7, 24), "o0_deg_hit")
    z_o0e = rat_norm(c_m04_o0e_wit_num, 60)
    require(rat_lt((3, 10), z_o0e) and rat_lt(z_o0e, (1, 3)), "m04_o0e_wit")
    for b1 in range(1, 25):
        lo0 = cf_eval([0, b1, 2])
        hi0 = cf_eval([0, b1, 2, 1])
        require(not (rat_le(lo0, z_o0e) and rat_le(z_o0e, hi0)), "m04_b_hit")

    min_abs_r2 = (100, 1)
    for a0 in (-3, -2, -1, 0, 1, 2, 3):
        lo_a = rat_add((a0, 1), (1, 3))
        hi_a = rat_add((a0, 1), (1, 2))
        require(lo_a[0] * hi_a[0] > 0, "o2_same_sign")
        cand1 = (abs(lo_a[0]), lo_a[1])
        cand2 = (abs(hi_a[0]), hi_a[1])
        cur = cand1 if rat_lt(cand1, cand2) else cand2
        if rat_lt(cur, min_abs_r2):
            min_abs_r2 = cur
    min_prod = rat_mul(min_abs_r2, min_abs_r2)
    require(min_prod == (1, c_m05_prod_gap_r2), "m05_prod_gap")
    return "T1_CF_INTERVALS_OK"


def q5_norm(a, b, d):
    require(d != 0, "q5_zero_den")
    if d < 0:
        a = -a
        b = -b
        d = -d
    g = math.gcd(math.gcd(abs(a), abs(b)), d)
    return (qdiv(a, g), qdiv(b, g), qdiv(d, g))


def q5_add(x, y):
    return q5_norm(
        x[0] * y[2] + y[0] * x[2],
        x[1] * y[2] + y[1] * x[2],
        x[2] * y[2],
    )


def q5_mul(x, y):
    na = x[0] * y[0] + 5 * x[1] * y[1]
    nb = x[0] * y[1] + x[1] * y[0]
    return q5_norm(na, nb, x[2] * y[2])


def probe_t1_even_even_and_r1():
    c_m06_ee2_wit_num = 13
    c_m07_newhouse_lhs = 400

    z_ee = rat_norm(c_m06_ee2_wit_num, 21)
    require(rat_lt((69, 112), z_ee) and rat_lt(z_ee, (28, 45)), "m06_ee2_wit")
    for s in (-1, 0):
        for k in range(1, 22):
            jk_lo = cf_eval([0, k, 2])
            jk_hi = cf_eval([0, k, 2, 1])
            for ell in range(k, 22):
                jl_lo = cf_eval([0, ell, 2])
                jl_hi = cf_eval([0, ell, 2, 1])
                sum_lo = rat_add((s, 1), rat_add(jk_lo, jl_lo))
                sum_hi = rat_add((s, 1), rat_add(jk_hi, jl_hi))
                hit = rat_le(sum_lo, z_ee) and rat_le(z_ee, sum_hi)
                require(not hit, "m06_ee2_cyl")

    z_ee3 = (7, 10)
    require(rat_lt((104, 153), z_ee3) and rat_lt(z_ee3, (51, 70)), "ee3_gap")
    for r in (8, 9, 10, 12):
        require(rat_lt((r, r + 2), (r, r + 1)), "eer_large_gap")
        c23 = rat_add((r + 1, 2 * r + 3), (r + 1, 3 * r + 4))
        require(rat_le(c23, (r, r + 2)), "eer_c23_bound")

    phi = (1, 1, 2)
    phi_m1 = (-1, 1, 2)
    two_m_phi = (3, -1, 2)
    for m in (-2, 0, 1, 5):
        term_a = q5_add((m - 2, 0, 1), phi_m1)
        term_b = q5_add((1, 0, 1), two_m_phi)
        require(q5_add(term_a, term_b) == (m, 0, 1), "r1_int_sum")
    require(q5_mul(phi, two_m_phi) == phi_m1, "r1_prod_phi")

    tau_sa = (-5, 3, 2)
    tau_t_sub = (-1, 1, 3)
    tau_prod = q5_mul(tau_sa, tau_t_sub)
    require(tau_prod == (10, -4, 3), "newhouse_exact_prod")
    require(9 * 5 < 7 * 7, "newhouse_sa_lt1")
    require(7 * 7 < 16 * 5, "newhouse_prod_lt1")
    require(c_m07_newhouse_lhs == 20 * 20, "m07_sq")
    require(c_m07_newhouse_lhs < 9 * 9 * 5, "m07_newhouse")
    return "T1_EVEN_AND_R1_OK"


def perm_compose(p, q):
    return tuple(p[q[i]] for i in range(len(p)))


def all_perms(seq):
    if len(seq) <= 1:
        return [tuple(seq)]
    out = []
    i = 0
    while i < len(seq):
        head = seq[i]
        rest = seq[:i] + seq[i + 1:]
        for sub in all_perms(rest):
            out.append((head,) + sub)
        i = i + 1
    return out


def perm_parity(p):
    inv = 0
    n = len(p)
    i = 0
    while i < n:
        j = i + 1
        while j < n:
            if p[i] > p[j]:
                inv = inv + 1
            j = j + 1
        i = i + 1
    return mod_rem(inv, 2)


def generate_subgroup(gens, id_el):
    grp = set([id_el])
    queue = [id_el]
    while len(queue) > 0:
        cur = queue.pop()
        for g in gens:
            nxt = perm_compose(cur, g)
            if nxt not in grp:
                grp.add(nxt)
                queue.append(nxt)
    return grp


def left_cosets(group_elems, subgrp):
    cosets = []
    seen = set()
    for g in group_elems:
        if g not in seen:
            c = frozenset(perm_compose(g, h) for h in subgrp)
            cosets.append(c)
            for x in c:
                seen.add(x)
    return cosets


def probe_t2_ppl_bounties():
    c_m08_a5_order = 60
    c_m09_mod9_sums = 7

    s5 = all_perms((0, 1, 2, 3, 4))
    a5 = [p for p in s5 if perm_parity(p) == 0]
    require(len(a5) == c_m08_a5_order, "m08_a5_ord")
    id5 = (0, 1, 2, 3, 4)

    h12 = [p for p in a5 if p[4] == 4]
    require(len(h12) == 12, "h12_ord")
    g5 = (1, 2, 3, 4, 0)
    r2 = (4, 3, 2, 1, 0)
    k5 = generate_subgroup([g5], id5)
    k10 = generate_subgroup([g5, r2], id5)
    require(len(k5) == 5 and len(k10) == 10, "k5_k10_ord")

    cos_h12 = left_cosets(a5, h12)
    cos_k5 = left_cosets(a5, k5)
    cos_k10 = left_cosets(a5, k10)
    require(len(cos_h12) == 5 and len(cos_k5) == 12 and len(cos_k10) == 6, "cos_cnt")
    for ch in cos_h12:
        for ck in cos_k5:
            require(len(ch.intersection(ck)) == 1, "frob_5_12")
        for cd in cos_k10:
            require(len(ch.intersection(cd)) == 2, "frob_5_6")

    cubes_mod9 = set(mod_rem(ipow(x, 3), 9) for x in range(9))
    require(cubes_mod9 == set([0, 1, 8]), "cubes_mod9")
    row_sums = set()
    for a in cubes_mod9:
        for b in cubes_mod9:
            for c in cubes_mod9:
                row_sums.add(mod_rem(a + b + c, 9))
    require(len(row_sums) == c_m09_mod9_sums, "m09_mod9")
    require((4 not in row_sums) and (5 not in row_sums), "mod9_4_5_excluded")
    return "T2_PPL_PROBES_OK"


def set_partitions(elems):
    if len(elems) == 0:
        return [()]
    first = elems[0]
    rest_parts = set_partitions(elems[1:])
    res = []
    for part in rest_parts:
        res.append(tuple(sorted(part + ((first,),))))
        i = 0
        while i < len(part):
            merged = tuple(sorted(part[i] + (first,)))
            new_p = part[:i] + (merged,) + part[i + 1:]
            res.append(tuple(sorted(new_p)))
            i = i + 1
    return res


def poly_add_term(d, key, coeff):
    if coeff == 0:
        return
    nv = d.get(key, 0) + coeff
    if nv == 0:
        if key in d:
            del d[key]
    else:
        d[key] = nv


def poly_sub(p, q):
    out = dict(p)
    for k, v in q.items():
        poly_add_term(out, k, -v)
    return out


def delta4_poly(rows_4, cols_4):
    res = {}
    for p in all_perms((0, 1, 2, 3)):
        sgn = 1 if perm_parity(p) == 0 else -1
        blks = []
        i = 0
        while i < 4:
            b = tuple(sorted(rows_4[i] + cols_4[p[i]]))
            if len(b) > 0:
                blks.append(b)
            i = i + 1
        key = tuple(sorted(blks))
        poly_add_term(res, key, sgn)
    return res


def chi3_eval(poly_dict, alphas, u_vals):
    tr1 = alphas[0] + alphas[1] + alphas[2]
    total = 0
    for pi, coeff in poly_dict.items():
        term = ipow(tr1, 4 - len(pi))
        for blk in pi:
            b_tr = 0
            j = 0
            while j < 3:
                prod_j = alphas[j]
                for v in blk:
                    prod_j = prod_j * u_vals[v][j]
                b_tr = b_tr + prod_j
                j = j + 1
            term = term * b_tr
        total = total + coeff * term
    return total


def probe_t2_2612_39616():
    c_m10_pt64_dim = 187
    c_m11_s00_pi_a = -1

    parts6 = set_partitions((1, 2, 3, 4, 5, 6))
    require(len(parts6) == 203, "bell6")
    pt64_basis = [p for p in parts6 if len(p) <= 4]
    require(len(pt64_basis) == c_m10_pt64_dim, "m10_pt64")

    mu2 = ((), (3,), (4,))
    mu3 = ((), (5,), (6,))
    s00 = {}
    for p in (0, 1, 2):
        rem_cols = [c for c in (0, 1, 2) if c != p]
        c0, c1 = rem_cols[0], rem_cols[1]
        for q in (0, 1, 2):
            rem_rows = [r for r in (0, 1, 2) if r != q]
            r0, r1 = rem_rows[0], rem_rows[1]
            csgn = 1 if mod_rem(p + q, 2) == 0 else -1

            d_pos = (tuple(sorted(mu2[r0] + mu3[c0])), tuple(sorted(mu2[r1] + mu3[c1])))
            d_neg = (tuple(sorted(mu2[r0] + mu3[c1])), tuple(sorted(mu2[r1] + mu3[c0])))
            for d_pair, dsgn in ((d_pos, 1), (d_neg, -1)):
                b_inner = [b for b in d_pair if len(b) > 0]
                b1 = tuple(sorted((1,) + mu3[p]))
                b2 = tuple(sorted((2,) + mu2[q]))
                k_ab = tuple(sorted([b1, b2] + b_inner))
                poly_add_term(s00, k_ab, csgn * dsgn)

                b1_sw = tuple(sorted((2,) + mu3[p]))
                b2_sw = tuple(sorted((1,) + mu2[q]))
                k_ba = tuple(sorted([b1_sw, b2_sw] + b_inner))
                poly_add_term(s00, k_ba, -csgn * dsgn)

    h13 = poly_sub(
        delta4_poly(((), (1,), (2,), (3,)), ((), (4,), (5,), (6,))),
        delta4_poly(((), (1,), (2,), (4,)), ((), (3,), (5,), (6,))),
    )
    h12 = poly_sub(
        delta4_poly(((), (1,), (2,), (6,)), ((), (5,), (3,), (4,))),
        delta4_poly(((), (1,), (2,), (5,)), ((), (6,), (3,), (4,))),
    )
    h23 = poly_sub(
        delta4_poly(((), (3,), (4,), (2,)), ((), (1,), (5,), (6,))),
        delta4_poly(((), (3,), (4,), (1,)), ((), (2,), (5,), (6,))),
    )

    pi_a = ((1,), (2, 3), (4, 6), (5,))
    require(s00.get(pi_a, 0) == c_m11_s00_pi_a, "m11_s00_coeff")
    require(s00 == h13 and s00 == h12 and s00 == h23, "strassen_collapse_eq")

    u_map = {
        1: (2, 3, 5),
        2: (7, -1, 4),
        3: (-2, 5, 3),
        4: (3, 2, -4),
        5: (5, -3, 2),
        6: (-1, 4, 7),
    }
    require(chi3_eval(s00, (2, -3, 5), u_map) == 0, "chi3_zero")
    return "T2_2612_39616_OK"


def contextual_rank(word, q):
    prev = q
    out = []
    for ch in word:
        pref = (2, 3, 0, 1) if prev in (0, 1) else (0, 1, 2, 3)
        idx = 0
        while pref[idx] != ch:
            idx = idx + 1
        out.append(idx)
        prev = ch
    return tuple(out)


def build_facets_gs(s):
    words = [()]
    step = 0
    while step < s:
        nxt = []
        for w in words:
            for c in (0, 1, 2, 3):
                if len(w) == 0 or w[len(w) - 1] != c:
                    nxt.append(w + (c,))
        words = nxt
        step = step + 1
    facets = [w for w in words if w[0] != mod_rem(w[s - 1] + 1, 4)]
    return facets


def is_available_facet(f, placed_list, placed_set, s):
    if len(placed_list) == 0:
        return True
    ridge_pos = []
    pos = 0
    while pos < s:
        found_w = False
        for c in (0, 1, 2, 3):
            if c != f[pos]:
                cand = f[:pos] + (c,) + f[pos + 1:]
                if cand in placed_set:
                    found_w = True
                    break
        if found_w:
            ridge_pos.append(pos)
        pos = pos + 1
    if len(ridge_pos) == 0:
        return False
    for u in placed_list:
        ok_u = False
        for pos in ridge_pos:
            if u[pos] != f[pos]:
                ok_u = True
                break
        if not ok_u:
            return False
    return True


def run_greedy_and_div(s):
    facets = build_facets_gs(s)
    exp_cnt = ipow(3, s) - (1 if mod_rem(s, 2) == 0 else -1)
    require(len(facets) == exp_cnt, "facet_count")
    sorted_f = sorted(
        facets,
        key=lambda w: contextual_rank(w[:s - 1], 0) + (mod_rem(w[s - 1] + 1, 4),),
    )
    b0_list = [
        w for w in sorted_f if not ((w[0] in (0, 1)) and (w[s - 1] in (1, 2)))
    ]

    placed_list = []
    placed_set = set()
    rem = list(sorted_f)
    while len(rem) > 0:
        picked_idx = -1
        i = 0
        while i < len(rem):
            if is_available_facet(rem[i], placed_list, placed_set, s):
                picked_idx = i
                break
            i = i + 1
        require(picked_idx >= 0, "greedy_stuck")
        chosen = rem.pop(picked_idx)
        placed_list.append(chosen)
        placed_set.add(chosen)

    half_n = qdiv(exp_cnt, 2)
    require(placed_list[:half_n] == b0_list[:half_n], "first_half_match")
    div_idx = -1
    i = 0
    while i < len(b0_list):
        if placed_list[i] != b0_list[i]:
            div_idx = i + 1
            break
        i = i + 1
    require(div_idx > 0, "div_exists")
    return (div_idx, placed_list[div_idx - 1], b0_list[div_idx - 1])


def probe_t2_2612_39649():
    c_m12_div_s3 = 16
    c_m13_div_s4 = 41

    require(contextual_rank((2, 3, 1, 0), 3) == (2, 3, 1, 2), "paper_ex_rank")
    div3, g3, b3 = run_greedy_and_div(3)
    require(div3 == c_m12_div_s3, "m12_div_s3")
    require(g3 == (0, 2, 1) and b3 == (0, 3, 0), "s3_witness_pair")

    div4, g4, b4 = run_greedy_and_div(4)
    require(div4 == c_m13_div_s4, "m13_div_s4")
    require(g4 == (0, 2, 0, 1) and b4 == (0, 2, 1, 0), "s4_witness_pair")
    return "T2_2612_39649_OK"


def verify_divdiff_farkas(nodes, weights, deg):
    require(len(nodes) == len(weights), "dd_len")
    r = 0
    while r <= deg:
        s_mom = 0
        i = 0
        while i < len(nodes):
            s_mom = s_mom + weights[i] * ipow(nodes[i], r)
            i = i + 1
        require(s_mom == 0, "dd_moment_fail:" + str(r))
        r = r + 1
    require(nodes[0] == 0 and nodes[1] == 1 and weights[1] < 0, "dd_norm")
    lhs = -weights[1]
    rhs_ub = 0
    i = 2
    while i < len(nodes):
        if weights[i] > 0:
            rhs_ub = rhs_ub + weights[i]
        i = i + 1
    return lhs - rhs_ub


def probe_t3_source20():
    c_m14_d5_deficit = 147
    c_m15_biv_num = 14

    require(6 * 1 + 1 * (-6) == 0 and -(6 * (-1) + 1 * 4) == 2, "d2_s4_farkas")
    require(28 * 1 + 7 * (-10) + 2 * 21 == 0, "d3_s7_c2")
    require(7 * (-10) + 2 * 35 == 0, "d3_s7_c3")
    require(-(28 * (-1) + 7 * 5 + 2 * (-6)) == 5, "d3_s7_def")

    def_d4 = verify_divdiff_farkas(
        (0, 1, 2, 5, 8, 11),
        (567, -1782, 1540, -462, 165, -28),
        4,
    )
    require(def_d4 == 77, "d4_s11_def")

    def_d5 = verify_divdiff_farkas(
        (0, 1, 2, 5, 9, 14, 16),
        (3003, -9702, 8580, -2548, 858, -308, 117),
        5,
    )
    require(def_d5 == c_m14_d5_deficit, "m14_d5_def")

    for k in range(11):
        q_num = k * ipow(k - 5, 2) * (10 - k)
        lc = rat_mul((math.comb(10, k), 1), rat_norm(q_num, 144))
        require(lc[1] == 1, "d4_s10_univ_int")
    q3 = rat_norm(3 * ipow(3 - 5, 2) * (10 - 3), 144)
    biv_r1 = rat_mul((math.comb(8, 1), 1), q3)
    require(biv_r1 == (c_m15_biv_num, 3), "m15_biv")
    return "T3_SOURCE20_OK"


def kummer_fiber(n, k, p, e):
    x = n - k
    y = k
    carry = 0
    tc = 0
    while x > 0 or y > 0 or carry > 0:
        x, dx = divmod(x, p)
        y, dy = divmod(y, p)
        s = dx + dy + carry
        if s >= p:
            carry = 1
            tc = tc + 1
        else:
            carry = 0
    val = math.comb(n, k)
    u = qdiv(val, ipow(p, tc))
    require(mod_rem(u, p) != 0, "kummer_val_mismatch")
    return (tc, mod_rem(u, ipow(p, e)))


def probe_t3_erdos849():
    c_m16_ls_k1 = 39

    cls_120 = ((120, 1), (16, 2), (10, 3))
    cls_3003 = ((3003, 1), (78, 2), (15, 5), (14, 6))
    a_ls = math.comb(104, c_m16_ls_k1)
    require(a_ls == math.comb(103, 40), "m16_ls_eq")
    sq_test = 8 * a_ls + 1
    root = math.isqrt(sq_test)
    require(root * root != sq_test, "ls_no_k2")

    for p in (2, 3, 5, 7, 11, 13):
        f120 = kummer_fiber(120, 1, p, 3)
        for n, k in cls_120:
            require(kummer_fiber(n, k, p, 3) == f120, "f120_cons")
        f3003 = kummer_fiber(3003, 1, p, 3)
        for n, k in cls_3003:
            require(kummer_fiber(n, k, p, 3) == f3003, "f3003_cons")
        require(
            kummer_fiber(104, 39, p, 3) == kummer_fiber(103, 40, p, 3),
            "fls_cons",
        )
    return "T3_ERDOS849_OK"


def mod_inv(a, m):
    r0 = mod_rem(a, m)
    r1 = m
    s0 = 1
    s1 = 0
    while r1 != 0:
        q, r2 = divmod(r0, r1)
        r0 = r1
        r1 = r2
        s2 = s0 - q * s1
        s0 = s1
        s1 = s2
    require(r0 == 1, "not_coprime")
    return mod_rem(s0, m)


def sun_fn(n, x_val):
    s = 0
    k = 0
    while k <= n:
        c = math.comb(n, k) * math.comb(n + 2 * k, 2 * k) * math.comb(2 * k, k)
        s = s + c * ipow(x_val, n - k)
        k = k + 1
    return s


def probe_t3_sun_a44():
    c_m17_sun_s7_mod49 = 14

    for p in (7, 11, 13, 17):
        half_hi = qdiv(p + 1, 2)
        n = half_hi
        while n < p:
            tc, _ = kummer_fiber(2 * n, n, p, 1)
            require(tc == 1, "sun_upper_vp1")
            k = 1
            while k <= n:
                if 2 * k >= p - n:
                    term_c = (
                        math.comb(n, k)
                        * math.comb(n + 2 * k, 2 * k)
                        * math.comb(2 * k, k)
                    )
                    require(mod_rem(term_c, p) == 0, "lucas_annihil")
                k = k + 1
            n = n + 1

    p = 7
    p2 = 49
    inv2160 = mod_inv(2160, p2)
    s7_full = 0
    s7_red = 0
    n = 0
    while n < p:
        w = (357 * n + 103) * ipow(inv2160, n)
        c2n = math.comb(2 * n, n)
        fn_full = sun_fn(n, -324)
        s7_full = mod_rem(s7_full + w * c2n * fn_full, p2)
        if n <= 3:
            s7_red = mod_rem(s7_red + w * c2n * mod_rem(fn_full, p2), p2)
        else:
            fn_trunc = 0
            k = 0
            while 2 * k < p - n:
                c = math.comb(n, k) * math.comb(n + 2 * k, 2 * k) * math.comb(2 * k, k)
                fn_trunc = mod_rem(fn_trunc + c * ipow(mod_rem(-324, p), n - k), p)
                k = k + 1
            u_c2n = qdiv(c2n, p)
            s7_red = mod_rem(s7_red + p * mod_rem(w * u_c2n * fn_trunc, p), p2)
        n = n + 1
    require(s7_full == c_m17_sun_s7_mod49, "m17_sun_s7")
    require(s7_red == s7_full, "sun_s7_reduced_match")
    return "T3_SUN_A44_OK"


def mobius_mu(d):
    require(d >= 1, "mu_pos")
    if d == 1:
        return 1
    temp = d
    p = 2
    cnt = 0
    while p * p <= temp:
        q, r = divmod(temp, p)
        if r == 0:
            temp = q
            cnt = cnt + 1
            if mod_rem(temp, p) == 0:
                return 0
        p = p + 1
    if temp > 1:
        cnt = cnt + 1
    return 1 if mod_rem(cnt, 2) == 0 else -1


def q_nm_mobius(n, m):
    g = math.gcd(n, m)
    total = 0
    d = 1
    while d <= g:
        if mod_rem(g, d) == 0:
            total = total + mobius_mu(d) * math.comb(qdiv(n, d), qdiv(m, d))
        d = d + 1
    return total


def bonferroni_b1(n, m):
    g = math.gcd(n, m)
    res = math.comb(n, m)
    d = 2
    while d <= g:
        if mod_rem(g, d) == 0 and mobius_mu(d) == -1:
            is_prime = True
            t = 2
            while t * t <= d:
                if mod_rem(d, t) == 0:
                    is_prime = False
                    break
                t = t + 1
            if is_prime:
                res = res - math.comb(qdiv(n, d), qdiv(m, d))
        d = d + 1
    return res


def is_primitive_tuple(w):
    n = len(w)
    d = 1
    while d < n:
        rep, rem = divmod(n, d)
        if rem == 0 and (w[:d] * rep == w):
            return False
        d = d + 1
    return True


def probe_t3_shallit7():
    c_m18_bonf_12_6 = 2

    words = [()]
    n = 1
    while n <= 9:
        nxt = []
        for w in words:
            nxt.append(w + (0,))
            nxt.append(w + (1,))
        words = nxt
        counts = [0] * (n + 1)
        for w in words:
            if is_primitive_tuple(w):
                wt = sum(w)
                counts[wt] = counts[wt] + 1
        m = 0
        while m <= n:
            require(counts[m] == q_nm_mobius(n, m), "qnm_brute_mismatch")
            m = m + 1
        n = n + 1

    require(q_nm_mobius(4, 2) - bonferroni_b1(4, 2) == 0, "bonf_4_2")
    delta_12_6 = q_nm_mobius(12, 6) - bonferroni_b1(12, 6)
    require(q_nm_mobius(12, 6) == 900, "q_12_6_val")
    require(delta_12_6 == c_m18_bonf_12_6, "m18_bonf")

    b2_60_30 = (
        bonferroni_b1(60, 30)
        + math.comb(10, 5)
        + math.comb(6, 3)
        + math.comb(4, 2)
    )
    require(q_nm_mobius(60, 30) - b2_60_30 == -2, "bonf_60_30_neg")
    return "T3_SHALLIT7_OK"


def audit_self_source(src):
    for ch in src:
        code = ord(ch)
        require(code < 128, "non_ascii_char")
        require(code != 47, "forbidden_slash")
        require(code != 92, "forbidden_backslash")
    for line in src.split(chr(10)):
        require(len(line) <= 200, "line_exceeds_200")
    tree = ast.parse(src)
    main_found = False
    for node in ast.walk(tree):
        require(not isinstance(node, ast.Div), "ast_div")
        require(not isinstance(node, ast.FloorDiv), "ast_floordiv")
        require(not isinstance(node, ast.Pow), "ast_pow")
        require(not isinstance(node, ast.Assert), "ast_assert")
        if isinstance(node, ast.Constant):
            require(not isinstance(node.value, float), "ast_float")
            require(not isinstance(node.value, bytes), "ast_bytes")
        if isinstance(node, ast.FunctionDef) and node.name == "main":
            main_found = True
            require(len(node.body) >= 2, "main_body_short")
            s0 = node.body[0]
            s1 = node.body[1]
            require(isinstance(s0, ast.Expr) and isinstance(s0.value, ast.Call), "m_s0")
            require(isinstance(s1, ast.Expr) and isinstance(s1.value, ast.Call), "m_s1")
            f0 = s0.value.func
            f1 = s1.value.func
            require(isinstance(f0, ast.Attribute) and f0.attr == "reconfigure", "m_r0")
            require(isinstance(f1, ast.Attribute) and f1.attr == "reconfigure", "m_r1")
    require(main_found, "main_missing")


def run_all_probes():
    results = [
        probe_t1_cf_intervals(),
        probe_t1_even_even_and_r1(),
        probe_t2_ppl_bounties(),
        probe_t2_2612_39616(),
        probe_t2_2612_39649(),
        probe_t3_source20(),
        probe_t3_erdos849(),
        probe_t3_sun_a44(),
        probe_t3_shallit7(),
    ]
    return results


MUTATIONS = (
    ("m01_o_meas", "c_m01_" + "o_meas_num = 3", "c_m01_" + "o_meas_num = 4"),
    ("m02_oe_left", "c_m02_" + "oe_left_num = 2", "c_m02_" + "oe_left_num = 3"),
    ("m03_r2_wit", "c_m03_" + "r2_wit_num = 7", "c_m03_" + "r2_wit_num = 5"),
    ("m04_o0e_wit", "c_m04_" + "o0e_wit_num = 19", "c_m04_" + "o0e_wit_num = 18"),
    ("m05_prod_gap", "c_m05_" + "prod_gap_r2 = 9", "c_m05_" + "prod_gap_r2 = 8"),
    ("m06_ee2_wit", "c_m06_" + "ee2_wit_num = 13", "c_m06_" + "ee2_wit_num = 12"),
    ("m07_newhouse", "c_m07_" + "newhouse_lhs = 400", "c_m07_" + "newhouse_lhs = 406"),
    ("m08_a5_ord", "c_m08_" + "a5_order = 60", "c_m08_" + "a5_order = 59"),
    ("m09_mod9", "c_m09_" + "mod9_sums = 7", "c_m09_" + "mod9_sums = 9"),
    ("m10_pt64", "c_m10_" + "pt64_dim = 187", "c_m10_" + "pt64_dim = 186"),
    ("m11_s00", "c_m11_" + "s00_pi_a = -1", "c_m11_" + "s00_pi_a = 1"),
    ("m12_div_s3", "c_m12_" + "div_s3 = 16", "c_m12_" + "div_s3 = 17"),
    ("m13_div_s4", "c_m13_" + "div_s4 = 41", "c_m13_" + "div_s4 = 42"),
    ("m14_d5_def", "c_m14_" + "d5_deficit = 147", "c_m14_" + "d5_deficit = 148"),
    ("m15_biv", "c_m15_" + "biv_num = 14", "c_m15_" + "biv_num = 15"),
    ("m16_ls_k1", "c_m16_" + "ls_k1 = 39", "c_m16_" + "ls_k1 = 38"),
    ("m17_sun_s7", "c_m17_" + "sun_s7_mod49 = 14", "c_m17_" + "sun_s7_mod49 = 15"),
    ("m18_bonf", "c_m18_" + "bonf_12_6 = 2", "c_m18_" + "bonf_12_6 = 3"),
)


def run_mutation_suite(src):
    require(len(MUTATIONS) >= 18, "min_18_mutations")
    killed = 0
    with tempfile.TemporaryDirectory() as tmp_dir:
        idx = 0
        while idx < len(MUTATIONS):
            m_name, old_s, new_s = MUTATIONS[idx]
            require(src.count(old_s) == 1, "anchor_not_unique:" + m_name)
            mut_src = src.replace(old_s, new_s, 1)
            mut_path = os.path.join(tmp_dir, "mut_" + str(idx) + ".py")
            with open(mut_path, "w", encoding="utf-8", newline=chr(10)) as fh:
                fh.write(mut_src)
            cmd = [sys.executable, "-B", "-S"]
            if sys.flags.optimize > 0:
                cmd.append("-O")
            cmd.extend([mut_path, "--child"])
            proc = subprocess.run(
                cmd,
                capture_output=True,
                text=True,
                encoding="utf-8",
            )
            require(proc.returncode != 0, "mutant_survived:" + m_name)
            killed = killed + 1
            idx = idx + 1
    return killed


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))

    if "--child" in sys.argv:
        run_all_probes()
        return

    self_path = os.path.abspath(__file__)
    with open(self_path, "r", encoding="utf-8") as fh:
        raw_src = fh.read()
    norm_src = raw_src.replace(chr(13) + chr(10), chr(10))

    audit_self_source(norm_src)
    suite_tags = run_all_probes()
    killed = run_mutation_suite(norm_src)
    digest = hashlib.sha256(norm_src.encode("utf-8")).hexdigest()[:16]

    sys.stdout.write("SKARKA_TUREK_COLD_AUDIT_VERIFY: PASS" + chr(10))
    sys.stdout.write("SUITES_PASSED: " + str(len(suite_tags)) + chr(10))
    sys.stdout.write("SUITE_LIST: " + ",".join(suite_tags) + chr(10))
    sys.stdout.write("MUTATIONS_KILLED: " + str(killed) + chr(10))
    sys.stdout.write("NORM_SRC_SHA256_16: " + digest + chr(10))


if __name__ == "__main__":
    main()
