"""Independent cold-audit pure-stdlib exact integer verifier (7-bit ASCII, zero slash)."""

import ast
import sys


def igcd(a_val, b_val):
    if a_val < 0:
        a_val = -a_val
    if b_val < 0:
        b_val = -b_val
    while b_val != 0:
        a_val, b_val = b_val, divmod(a_val, b_val)[1]
    return a_val


def ceil_div(num_val, den_val):
    if den_val <= 0:
        raise RuntimeError("den_val must be positive")
    q_val, r_val = divmod(num_val, den_val)
    return q_val + (1 if r_val > 0 else 0)


def binom_int(n_val, k_val):
    if k_val < 0 or k_val > n_val:
        return 0
    if k_val == 0 or k_val == n_val:
        return 1
    num_acc = 1
    den_acc = 1
    idx = 0
    while idx < k_val:
        num_acc = num_acc * (n_val - idx)
        den_acc = den_acc * (idx + 1)
        idx = idx + 1
    return divmod(num_acc, den_acc)[0]


def check_t1_gg_and_m0():
    m0 = [(4, 1), (12, 1), (20, 1), (28, 1), (44, 1)]
    for p_val in [2, 3, 5, 7, 11]:
        vp = []
        for d_val, c_val in m0:
            if divmod(d_val, p_val)[1] == 0:
                vp.append((d_val, c_val))
                if ceil_div(p_val * c_val, d_val) != 1:
                    raise RuntimeError("unexpected prime weight on M0")
        p_edges_m0 = 0
        i_idx = 0
        while i_idx < len(vp):
            j_idx = i_idx + 1
            while j_idx < len(vp):
                if igcd(vp[i_idx][0], vp[j_idx][0]) == p_val:
                    p_edges_m0 = p_edges_m0 + 1
                j_idx = j_idx + 1
            i_idx = i_idx + 1
        if p_edges_m0 != 0:
            raise RuntimeError("M0 must have zero prime-graph edges")

    v4 = [pair for pair in m0 if divmod(pair[0], 4)[1] == 0]
    if len(v4) != 5:
        raise RuntimeError("V4 size mismatch on M0")
    e4_m0 = 0
    i_idx = 0
    while i_idx < len(v4):
        j_idx = i_idx + 1
        while j_idx < len(v4):
            if igcd(v4[i_idx][0], v4[j_idx][0]) == 4:
                e4_m0 = e4_m0 + 1
            j_idx = j_idx + 1
        i_idx = i_idx + 1
    if e4_m0 != 10:
        raise RuntimeError("G4(M0) must be K5")
    sum_w4_m0 = sum(ceil_div(4 * c_val, d_val) for d_val, c_val in v4)
    if sum_w4_m0 != 5:
        raise RuntimeError("G4(M0) clique weight must equal 5")

    m_bnd = [(6, 2), (12, 3), (18, 7)]
    w6_sum = sum(ceil_div(6 * c_val, d_val) for d_val, c_val in m_bnd)
    if w6_sum != 7:
        raise RuntimeError("d=g=6 boundary weight sum mismatch")


def check_t1_mcrt_and_3supp():
    mcrt = [(10, 1), (12, 1), (28, 1), (44, 1)]
    divs = [2, 3, 4, 5, 6, 7, 10, 11, 12, 14, 22, 28, 44]
    for g_val in divs:
        vg = [(d_val, c_val) for d_val, c_val in mcrt if divmod(d_val, g_val)[1] == 0]
        ec = 0
        i_idx = 0
        while i_idx < len(vg):
            j_idx = i_idx + 1
            while j_idx < len(vg):
                if igcd(vg[i_idx][0], vg[j_idx][0]) == g_val:
                    ec = ec + 1
                j_idx = j_idx + 1
            i_idx = i_idx + 1
        if g_val == 2 and (len(vg) != 4 or ec != 3):
            raise RuntimeError("G2(M_CRT) must be K_{1,3}")
        if g_val == 4 and (len(vg) != 3 or ec != 3):
            raise RuntimeError("G4(M_CRT) must be K3")
        if g_val not in (2, 4) and (len(vg) != 1 or ec != 0):
            raise RuntimeError("other G_g(M_CRT) must be singletons")

    g1_val = 2
    g2_val = 4
    u_val = 10
    k_clique = [12, 28, 44]
    for d_val in k_clique:
        if igcd(u_val, d_val) != g1_val:
            raise RuntimeError("cross-layer gcd(u, d) mismatch")
    w_u = ceil_div(g1_val * 1, u_val)
    g2_over_g1 = divmod(g2_val, g1_val)[0]
    fiber_rhs = g2_val - g2_over_g1 * w_u
    sum_k_w4 = sum(ceil_div(g2_val * 1, d_val) for d_val in k_clique)
    if fiber_rhs != 2 or sum_k_w4 != 3 or sum_k_w4 <= fiber_rhs:
        raise RuntimeError("Theorem 1.3 fiber obstruction check failed")

    valid_mcrt = 0
    for a1 in [0, 1]:
        for a2 in range(4):
            for a3 in range(4):
                for a4 in range(4):
                    if (
                        divmod(a1 - a2, 2)[1] != 0
                        and divmod(a1 - a3, 2)[1] != 0
                        and divmod(a1 - a4, 2)[1] != 0
                        and divmod(a2 - a3, 4)[1] != 0
                        and divmod(a2 - a4, 4)[1] != 0
                        and divmod(a3 - a4, 4)[1] != 0
                    ):
                        valid_mcrt = valid_mcrt + 1
    if valid_mcrt != 0:
        raise RuntimeError("M_CRT cannot be Z-harmonic")

    num_3supp = 1 * 42 + 4 * 35 + 1 * 15
    if num_3supp != 197:
        raise RuntimeError("M_3supp density numerator mismatch")
    w4_12 = ceil_div(4 * 4, 12)
    w4_28 = ceil_div(4 * 1, 28)
    if w4_12 != 2 or w4_12 + w4_28 <= fiber_rhs:
        raise RuntimeError("M_3supp cross-layer obstruction failed")


def passes_single_mod_3(m1, m2, m3):
    counts = {}
    for m_val in (m1, m2, m3):
        counts[m_val] = counts.get(m_val, 0) + 1
    supp = sorted(counts.keys())
    max_m = m3
    g_val = 2
    while g_val <= max_m:
        if (
            divmod(m1, g_val)[1] == 0
            or divmod(m2, g_val)[1] == 0
            or divmod(m3, g_val)[1] == 0
        ):
            vg = [d_val for d_val in supp if divmod(d_val, g_val)[1] == 0]
            ws = [ceil_div(g_val * counts[d_val], d_val) for d_val in vg]
            if len(vg) == 1:
                if ws[0] > g_val:
                    return False
            elif len(vg) == 2:
                if igcd(vg[0], vg[1]) == g_val:
                    if ws[0] + ws[1] > g_val:
                        return False
                else:
                    if ws[0] > g_val or ws[1] > g_val:
                        return False
            else:
                ec = 0
                if igcd(vg[0], vg[1]) == g_val:
                    ec = ec + 1
                if igcd(vg[0], vg[2]) == g_val:
                    ec = ec + 1
                if igcd(vg[1], vg[2]) == g_val:
                    ec = ec + 1
                if g_val == 2 and ec == 3:
                    return False
        g_val = g_val + 1
    return True


def is_z_harm_3(m2, m3, g12, g13, g23):
    a2 = 0
    while a2 < m2:
        if divmod(a2, g12)[1] != 0:
            a3 = 0
            while a3 < m3:
                if divmod(a3, g13)[1] != 0 and divmod(a3 - a2, g23)[1] != 0:
                    return True
                a3 = a3 + 1
        a2 = a2 + 1
    return False


def check_t1_three_elem_minimality():
    mismatch_3elem = 0
    pass_cnt = 0
    fail_cnt = 0
    m1 = 2
    while m1 <= 18:
        m2 = m1
        while m2 <= 18:
            g12 = igcd(m1, m2)
            if g12 > 1:
                m3 = m2
                while m3 <= 18:
                    g13 = igcd(m1, m3)
                    g23 = igcd(m2, m3)
                    if g13 > 1 and g23 > 1:
                        s_ok = passes_single_mod_3(m1, m2, m3)
                        h_ok = is_z_harm_3(m2, m3, g12, g13, g23)
                        if s_ok != h_ok:
                            mismatch_3elem = mismatch_3elem + 1
                        if s_ok:
                            pass_cnt = pass_cnt + 1
                        else:
                            fail_cnt = fail_cnt + 1
                    m3 = m3 + 1
            m2 = m2 + 1
        m1 = m1 + 1
    if mismatch_3elem != 0:
        raise RuntimeError("3-element universal Z-harmonicity failed")
    if pass_cnt < 100 or fail_cnt < 20:
        raise RuntimeError("3-element sweep coverage too small")

    valid_msmall = 0
    for a2 in range(4):
        if divmod(a2, 2)[1] != 0:
            for a3 in range(4):
                if divmod(a3, 2)[1] != 0 and divmod(a3 - a2, 4)[1] != 0:
                    for a4 in range(12):
                        if (
                            divmod(a4, 2)[1] != 0
                            and divmod(a4 - a2, 4)[1] != 0
                            and divmod(a4 - a3, 4)[1] != 0
                        ):
                            valid_msmall = valid_msmall + 1
    if valid_msmall != 0:
        raise RuntimeError("M_small={2,4,4,12} must be non-Z-harmonic")


def mod3(val):
    return divmod(val, 3)[1]


def sub_f9(lhs, rhs):
    return (mod3(lhs[0] - rhs[0]), mod3(lhs[1] - rhs[1]))


def mul_f9(lhs, rhs):
    return (
        mod3(lhs[0] * rhs[0] - lhs[1] * rhs[1]),
        mod3(lhs[0] * rhs[1] + lhs[1] * rhs[0]),
    )


def inv_f9(elem):
    nrm = mod3(elem[0] * elem[0] + elem[1] * elem[1])
    if nrm == 0:
        raise RuntimeError("zero inverse in F9")
    return (mod3(elem[0] * nrm), mod3(-elem[1] * nrm))


def frob_f9(elem):
    a0, a1 = elem
    return (a0, mod3(2 * a1))


def pow_f9(base, exp_val):
    res = (1, 0)
    idx = 0
    while idx < exp_val:
        res = mul_f9(res, base)
        idx = idx + 1
    return res


def hasse_entry_f9(a_exp, i_ord, pt):
    coeff = mod3(binom_int(a_exp, i_ord))
    if coeff == 0:
        return (0, 0)
    return mul_f9((coeff, 0), pow_f9(pt, a_exp - i_ord))


def rank_f9(rows):
    mat = [list(row) for row in rows]
    if not mat or not mat[0]:
        return 0
    nr = len(mat)
    nc = len(mat[0])
    rk = 0
    col = 0
    while col < nc and rk < nr:
        piv = -1
        r_idx = rk
        while r_idx < nr:
            if mat[r_idx][col] != (0, 0):
                piv = r_idx
                break
            r_idx = r_idx + 1
        if piv != -1:
            mat[rk], mat[piv] = mat[piv], mat[rk]
            inv_p = inv_f9(mat[rk][col])
            c_idx = col
            while c_idx < nc:
                mat[rk][c_idx] = mul_f9(mat[rk][c_idx], inv_p)
                c_idx = c_idx + 1
            r_idx = 0
            while r_idx < nr:
                if r_idx != rk and mat[r_idx][col] != (0, 0):
                    fac = mat[r_idx][col]
                    c_idx = col
                    while c_idx < nc:
                        mat[r_idx][c_idx] = sub_f9(
                            mat[r_idx][c_idx],
                            mul_f9(fac, mat[rk][c_idx]),
                        )
                        c_idx = c_idx + 1
                r_idx = r_idx + 1
            rk = rk + 1
        col = col + 1
    return rk


def check_t2_pascal_hasse_rank():
    pt_u = (0, 1)
    pt_v = (1, 1)
    if frob_f9(pt_u) != (0, 2) or pow_f9(pt_v, 3) != frob_f9(pt_v):
        raise RuntimeError("F9 Frobenius twist check failed")

    for pt in [pt_u, pt_v]:
        for a_val in range(9):
            a1, a0 = divmod(a_val, 3)
            for i_val in range(9):
                i1, i0 = divmod(i_val, 3)
                ent = hasse_entry_f9(a_val, i_val, pt)
                if a0 < i0 and ent != (0, 0):
                    raise RuntimeError("Lucas upper block must vanish")
                if a0 == i0 and ent != hasse_entry_f9(a1, i1, frob_f9(pt)):
                    raise RuntimeError("Diagonal Frobenius isomorphism failed")

    a_rows = [0, 1, 2, 4, 5, 7]
    cols = [
        (pt_u, 0), (pt_u, 1), (pt_u, 3), (pt_u, 4),
        (pt_v, 0), (pt_v, 2), (pt_v, 3),
    ]
    full_mat = [[hasse_entry_f9(a_v, i_v, pt) for pt, i_v in cols] for a_v in a_rows]
    rk_full = rank_f9(full_mat)
    sum_diag = 0
    for d_dig in [0, 1, 2]:
        a_sub = [divmod(a_v, 3)[0] for a_v in a_rows if divmod(a_v, 3)[1] == d_dig]
        c_sub = [(pt, divmod(i_v, 3)[0]) for pt, i_v in cols if divmod(i_v, 3)[1] == d_dig]
        d_tw = [[hasse_entry_f9(a1, i1, frob_f9(pt)) for pt, i1 in c_sub] for a1 in a_sub]
        d_un = [[hasse_entry_f9(a1, i1, pt) for pt, i1 in c_sub] for a1 in a_sub]
        rk_tw = rank_f9(d_tw)
        if rk_tw != rank_f9(d_un):
            raise RuntimeError("Frobenius twist changed submatrix rank")
        sum_diag = sum_diag + rk_tw
    if rk_full < sum_diag:
        raise RuntimeError("Lucas block rank lower bound violated")

    offdiag_rank = rank_f9([[hasse_entry_f9(1, 0, pt_u)]])
    if offdiag_rank != 1:
        raise RuntimeError("strict inequality witness rank mismatch")

    pt1 = (1, 0)
    a0_s = [0, 1, 2]
    b0_s = [0, 1, 2]
    a1_s = [1, 2]
    b1_s = [0, 2]
    r_d0 = rank_f9([[hasse_entry_f9(a_v, i_v, pt1) for i_v in b0_s] for a_v in a0_s])
    r_d1 = rank_f9([[hasse_entry_f9(a_v, i_v, pt1) for i_v in b1_s] for a_v in a1_s])
    a_kr = [a0 + 3 * a1 for a1 in a1_s for a0 in a0_s]
    b_kr = [i0 + 3 * i1 for i1 in b1_s for i0 in b0_s]
    kron_rank = rank_f9([[hasse_entry_f9(a_v, i_v, pt1) for i_v in b_kr] for a_v in a_kr])
    if kron_rank != r_d0 * r_d1:
        raise RuntimeError("Kronecker digit-product rank equality failed")


def eval_groth_all(xs):
    n_vars = len(xs)
    total_masks = 1
    idx = 0
    while idx < n_vars:
        total_masks = total_masks * 2
        idx = idx + 1
    boxes = []
    mask = 1
    while mask < total_masks:
        tmp = mask
        bit_idx = 0
        min_b = -1
        max_b = -1
        prod_x = 1
        sz = 0
        while bit_idx < n_vars:
            tmp, bit = divmod(tmp, 2)
            if bit == 1:
                if min_b == -1:
                    min_b = bit_idx
                max_b = bit_idx
                prod_x = prod_x * xs[bit_idx]
                sz = sz + 1
            bit_idx = bit_idx + 1
        wt = prod_x if divmod(sz - 1, 2)[1] == 0 else -prod_x
        boxes.append((min_b, max_b, wt))
        mask = mask + 1

    g1 = sum(b_item[2] for b_item in boxes)
    g2 = 0
    g11 = 0
    row_pairs = []
    for min_a, max_a, wt_a in boxes:
        for min_b, max_b, wt_b in boxes:
            w_ab = wt_a * wt_b
            if max_a <= min_b:
                g2 = g2 + w_ab
                row_pairs.append((min_a, max_a, min_b, max_b, w_ab))
            if max_a < min_b:
                g11 = g11 + w_ab

    g22 = 0
    for _min_a, max_a, _min_b, max_b, w_ab in row_pairs:
        for min_c, _max_c, min_d, _max_d, w_cd in row_pairs:
            if max_a < min_c and max_b < min_d:
                g22 = g22 + w_ab * w_cd
    return (g1, g2, g11, g22)


def check_t2_g22_identity():
    pts = [
        [2], [-3], [2, 3], [-1, 4], [2, 3, 4], [-1, 2, -2],
        [-1, -1, -1, -1], [2, 2, 2, 2], [2, 3, 4, 5], [-1, 2, 3, -2],
    ]
    for xs in pts:
        g1, g2, g11, g22 = eval_groth_all(xs)
        t_val = 1
        for x_v in xs:
            t_val = t_val * (1 - x_v)
        if t_val != 1 - g1:
            raise RuntimeError("t != 1 - G1 mismatch")
        t_cube = t_val * t_val * t_val
        lhs_val = t_val * g22
        rhs_val = (
            -(g2 - 1) * (g11 - 1)
            + t_val * (3 - g2 - g11)
            - 3 * t_val * t_val + t_cube
        )
        if lhs_val != rhs_val:
            raise RuntimeError("G22 Laurent closed-form mismatch")

    g22_neg1 = eval_groth_all([-1, -1, -1, -1])[3]
    if g22_neg1 != 97:
        raise RuntimeError("N=4 SVT count at (-1,-1,-1,-1) must be 97")
    g22_2345 = eval_groth_all([2, 3, 4, 5])[3]
    if g22_2345 != 2573:
        raise RuntimeError("N=4 G22(2,3,4,5) must equal 2573")


def check_t2_schaller_g9_cliff():
    max_n_g9 = 0
    triples_72_73 = 0
    triples_925 = 0
    for r_val in range(4, 18):
        for t_val in range(1, 82):
            if divmod(t_val - r_val, 2)[1] == 0 and 3 * t_val < r_val * (18 - r_val):
                n_top = 3 * t_val + r_val - 11
                if n_top > max_n_g9:
                    max_n_g9 = n_top
                half_tr = divmod(t_val - r_val, 2)[0]
                for c_val in range(t_val + r_val - 19, t_val + r_val - 9):
                    n_ord = c_val + 2 * t_val - 1
                    a_dom = c_val + half_tr
                    j_idx = c_val + t_val
                    if (
                        a_dom >= 2
                        and c_val >= 3
                        and 2 * a_dom + 9 <= n_ord <= 2 * (a_dom + 9)
                        and a_dom + 2 <= j_idx < n_ord
                    ):
                        if n_ord in (72, 73):
                            triples_72_73 = triples_72_73 + 1
                            if r_val == 9 and t_val == 25:
                                triples_925 = triples_925 + 1
    if max_n_g9 != 77:
        raise RuntimeError("Schaller 2612.35698v1 g=9 order ceiling must be 77")
    if triples_72_73 != 8 or triples_925 != 2:
        raise RuntimeError("g=9 n in {72,73} must have 8 total and 2 at (9,25)")

    b0_scaled_925 = 9 * 11 * 16 - 204 * 9
    b1_scaled_925 = 9 * 10 * 17 - 204 * 8
    b2_scaled_925 = 9 * 9 * 18 - 204 * 7
    if b0_scaled_925 != -252 or b2_scaled_925 != 30:
        raise RuntimeError("Schaller Prop 4.1 B0 or B2 mismatch at (9,25)")
    if b1_scaled_925 != -102:
        raise RuntimeError("Schaller Prop 4.1 9*B1 at (9,25) must be -102 < 0")


def check_t3_cf_r_ge_2_obstructions():
    for r_val in range(2, 60):
        f_lo = r_val + r_val * (r_val + 1) - (r_val + 1) * (r_val + 1)
        f_hi = r_val + r_val * r_val - r_val * r_val
        if f_lo != -1 or f_hi != r_val:
            raise RuntimeError("u_r quadratic sandwich check failed")
        if r_val * (r_val + 1) < 6:
            raise RuntimeError("O_r + O_r missing measure bound failed")
        gap_diff = r_val * (r_val + 2) - 2 * (r_val + 1)
        if gap_diff != r_val * r_val - 2:
            raise RuntimeError("O_r + E_r gap width identity failed")
        if gap_diff <= 0:
            raise RuntimeError("O_r + E_r gap must be positive for r >= 2")
        if (r_val - 1) * (r_val + 1) - r_val < 1:
            raise RuntimeError("O_r * O_r lower bound failed")

    r1_gap = 1 * (1 + 2) - 2 * (1 + 1)
    if r1_gap != -1:
        raise RuntimeError("r=1 phase transition check failed")
    if not (1 * 24 < 7 * 4 and 7 * 3 < 1 * 24):
        raise RuntimeError("r=2 rational witness 7 div 24 check failed")


def z5_add(lhs, rhs):
    return (lhs[0] + rhs[0], lhs[1] + rhs[1])


def z5_mul(lhs, rhs):
    return (
        lhs[0] * rhs[0] + 5 * lhs[1] * rhs[1],
        lhs[0] * rhs[1] + lhs[1] * rhs[0],
    )


def check_t3_cf_r1_zsqrt5():
    two_phi = (1, 1)
    phi_sq4 = z5_mul(two_phi, two_phi)
    if phi_sq4 != (6, 2):
        raise RuntimeError("golden ratio square in Z[sqrt5] failed")
    if z5_mul((3, 1), (3, -1)) != (4, 0):
        raise RuntimeError("reciprocal 1 div (phi+1) == 2-phi failed")
    for m_val in range(-10, 11):
        if z5_add((2 * m_val - 5, 1), (5, -1)) != (2 * m_val, 0):
            raise RuntimeError("integer representation in eq (11) failed")
    if z5_mul((1, 1), (3, -1)) != (-2, 2):
        raise RuntimeError("product witness for phi - 1 failed")

    lhs_nh = 20 * 20
    rhs_nh = 9 * 9 * 5
    if lhs_nh >= rhs_nh:
        raise RuntimeError("Newhouse level-1 thickness failure check broken")
    if 72 * 72 * 5 >= 163 * 163 or 3 * 3 * 5 >= 7 * 7:
        raise RuntimeError("I3 + J3 gap bridging inequality failed")


def run_all_checks():
    check_t1_gg_and_m0()
    check_t1_mcrt_and_3supp()
    check_t1_three_elem_minimality()
    check_t2_pascal_hasse_rank()
    check_t2_g22_identity()
    check_t2_schaller_g9_cliff()
    check_t3_cf_r_ge_2_obstructions()
    check_t3_cf_r1_zsqrt5()


MUTATIONS = [
    (
        "M01_T1_CEIL_WEIGHT",
        "return q_val + (1 if r_val ",
        "> 0 else 0)",
        "return q_val + (0 if r_val > 0 else 0)",
    ),
    (
        "M02_T1_M0_G4_CLIQUE",
        "if sum_w4_m0 != ",
        "5:",
        "if sum_w4_m0 != 4:",
    ),
    (
        "M03_T1_M0_PRIME_EDGES",
        "if p_edges_m0 != ",
        "0:",
        "if p_edges_m0 != 1:",
    ),
    (
        "M04_T1_MCRT_FIBER_BOUND",
        "fiber_rhs = g2_val - ",
        "g2_over_g1 * w_u",
        "fiber_rhs = g2_val + g2_over_g1 * w_u",
    ),
    (
        "M05_T1_MCRT_ZERO_SOL",
        "if valid_mcrt != ",
        "0:",
        "if valid_mcrt != 1:",
    ),
    (
        "M06_T1_3SUPP_DENSITY",
        "if num_3supp != ",
        "197:",
        "if num_3supp != 199:",
    ),
    (
        "M07_T1_3ELEM_MISMATCH",
        "if mismatch_3elem != ",
        "0:",
        "if mismatch_3elem != 1:",
    ),
    (
        "M08_T1_MSMALL_NONHARM",
        "if valid_msmall != ",
        "0:",
        "if valid_msmall != 1:",
    ),
    (
        "M09_T2_F9_FROB_TWIST",
        "return (a0, mod3(2 * ",
        "a1))",
        "return (a0, mod3(1 * a1))",
    ),
    (
        "M10_T2_HASSE_STRICT_INEQ",
        "if offdiag_rank != ",
        "1:",
        "if offdiag_rank != 0:",
    ),
    (
        "M11_T2_KRONECKER_PROD",
        "if kron_rank != r_d0 * ",
        "r_d1:",
        "if kron_rank != r_d0 + r_d1:",
    ),
    (
        "M12_T2_G22_SIGN_TERM",
        "- 3 * t_val * t_val + ",
        "t_cube",
        "+ 3 * t_val * t_val + t_cube",
    ),
    (
        "M13_T2_G22_N4_COUNT",
        "if g22_neg1 != ",
        "97:",
        "if g22_neg1 != 96:",
    ),
    (
        "M14_T2_G22_N4_2345",
        "if g22_2345 != ",
        "2573:",
        "if g22_2345 != 2572:",
    ),
    (
        "M15_T2_SCHALLER_TOP77",
        "if max_n_g9 != ",
        "77:",
        "if max_n_g9 != 73:",
    ),
    (
        "M16_T2_SCHALLER_B1_925",
        "if b1_scaled_925 != ",
        "-102:",
        "if b1_scaled_925 != 102:",
    ),
    (
        "M17_T3_CF_GAP_PHASE",
        "if gap_diff != r_val * r_val - ",
        "2:",
        "if gap_diff != r_val * r_val + 2:",
    ),
    (
        "M18_T3_NEWHOUSE_400_405",
        "if lhs_nh >= ",
        "rhs_nh:",
        "if lhs_nh <= rhs_nh:",
    ),
]


def run_self_audit(src_text):
    for ch in src_text:
        code_pt = ord(ch)
        if code_pt > 127:
            raise RuntimeError("non-ASCII character detected")
        if code_pt == 47:
            raise RuntimeError("forbidden slash character detected")
    for line in src_text.splitlines():
        if len(line) > 200:
            raise RuntimeError("line exceeds 200 bytes")
    tree = ast.parse(src_text)
    for node in ast.walk(tree):
        if isinstance(node, (ast.Assert, ast.Div, ast.FloorDiv, ast.Pow)):
            raise RuntimeError("forbidden AST operator or assert detected")
        if isinstance(node, ast.Constant):
            val_type = type(node.value).__name__
            if val_type in ("float", "bytes"):
                raise RuntimeError("forbidden float or bytes literal detected")


def run_mutation_suite(src_text):
    if len(MUTATIONS) < 16:
        raise RuntimeError("fewer than 16 mutations configured")
    killed = 0
    for tag, lh, rh, rep in MUTATIONS:
        target = lh + rh
        if src_text.count(target) != 1:
            raise RuntimeError("split anchor count != 1 for " + tag)
        mut_src = src_text.replace(target, rep, 1)
        ns = {"__name__": "__mut__", "__file__": __file__}
        exec(compile(mut_src, "<mut:" + tag + ">", "exec"), ns)
        caught = False
        try:
            ns["run_all_checks"]()
        except Exception:
            caught = True
        if not caught:
            raise RuntimeError("mutation survived: " + tag)
        killed = killed + 1
    return killed


def main():
    sys.stdout.reconfigure(encoding='utf-8', newline=chr(10))
    sys.stderr.reconfigure(encoding='utf-8', newline=chr(10))
    with open(__file__, "r", encoding="utf-8") as handle:
        src_text = handle.read()
    run_self_audit(src_text)
    run_all_checks()
    killed = run_mutation_suite(src_text)
    print("INDEPENDENT_COLD_AUDIT_SCHNABEL_PASS | suites=8 | mutations_killed=" + str(killed))


if __name__ == "__main__":
    main()
