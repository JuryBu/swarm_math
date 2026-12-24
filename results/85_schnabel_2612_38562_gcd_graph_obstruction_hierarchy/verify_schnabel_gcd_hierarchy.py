import ast
from itertools import combinations
import math
import subprocess
import sys


class CheckError(Exception):
    pass


def require(cond, msg):
    if not cond:
        raise CheckError(msg)


def q_div(a, b):
    require(b != 0, "zero_divisor")
    return divmod(a, b)[0]


def ceil_div(num, den):
    require(num >= 0 and den > 0, "invalid_ceil_div_args")
    return divmod(num + den - 1, den)[0]


def binom(n, k):
    if k < 0 or k > n:
        return 0
    if k == 0 or k == n:
        return 1
    if k > n - k:
        k = n - k
    num = 1
    den = 1
    for i in range(1, k + 1):
        num *= (n - k + i)
        den *= i
    q, rem = divmod(num, den)
    require(rem == 0, "binom_non_exact")
    return q


def factorial_int(n):
    require(n >= 0, "negative_factorial")
    res = 1
    for i in range(2, n + 1):
        res *= i
    return res


def is_prime(n):
    if n < 2:
        return False
    d = 2
    while d * d <= n:
        if n % d == 0:
            return False
        d += 1
    return True


def rat_norm(num, den):
    require(den != 0, "rat_zero_den")
    if den < 0:
        num = -num
        den = -den
    g = math.gcd(abs(num), den)
    return (q_div(num, g), q_div(den, g))


def rat_add(a, b):
    return rat_norm(a[0] * b[1] + b[0] * a[1], a[1] * b[1])


def rat_sub(a, b):
    return rat_norm(a[0] * b[1] - b[0] * a[1], a[1] * b[1])


def rat_mul(a, b):
    return rat_norm(a[0] * b[0], a[1] * b[1])


def upoly_trim(p):
    out = list(p)
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out if out else [0]


def upoly_add(a, b):
    n = max(len(a), len(b))
    out = [0] * n
    for i in range(len(a)):
        out[i] += a[i]
    for i in range(len(b)):
        out[i] += b[i]
    return upoly_trim(out)


def upoly_sub(a, b):
    n = max(len(a), len(b))
    out = [0] * n
    for i in range(len(a)):
        out[i] += a[i]
    for i in range(len(b)):
        out[i] -= b[i]
    return upoly_trim(out)


def upoly_mul(a, b):
    a = upoly_trim(a)
    b = upoly_trim(b)
    if (len(a) == 1 and a[0] == 0) or (len(b) == 1 and b[0] == 0):
        return [0]
    out = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai == 0:
            continue
        for j, bj in enumerate(b):
            if bj != 0:
                out[i + j] += ai * bj
    return upoly_trim(out)


def upoly_rem_monic_int(a, b_monic):
    r = upoly_trim(a)
    b = upoly_trim(b_monic)
    require(b[-1] == 1, "divisor_not_monic")
    db = len(b) - 1
    while len(r) - 1 >= db and not (len(r) == 1 and r[0] == 0):
        dr = len(r) - 1
        shift = dr - db
        coef = r[-1]
        for j in range(db + 1):
            r[shift + j] -= coef * b[j]
        r = upoly_trim(r)
    return r


def upoly_norm_mod(a, p):
    out = [c % p for c in a]
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out if out else [0]


def upoly_rem_mod(a, b, p):
    r = upoly_norm_mod(a, p)
    b = upoly_norm_mod(b, p)
    require(not (len(b) == 1 and b[0] == 0), "mod_zero_poly_div")
    inv_lb = pow(b[-1], p - 2, p)
    db = len(b) - 1
    while len(r) - 1 >= db and not (len(r) == 1 and r[0] == 0):
        dr = len(r) - 1
        shift = dr - db
        coef = (r[-1] * inv_lb) % p
        for j in range(db + 1):
            r[shift + j] = (r[shift + j] - coef * b[j]) % p
        r = upoly_norm_mod(r, p)
    return r


def upoly_gcd_mod(a, b, p):
    x = upoly_norm_mod(a, p)
    y = upoly_norm_mod(b, p)
    while not (len(y) == 1 and y[0] == 0):
        x, y = y, upoly_rem_mod(x, y, p)
    if not (len(x) == 1 and x[0] == 0):
        inv_lx = pow(x[-1], p - 2, p)
        x = [(c * inv_lx) % p for c in x]
    return upoly_norm_mod(x, p)


def build_g_graph(multiset, g):
    counts = {}
    for x in multiset:
        counts[x] = counts.get(x, 0) + 1
    verts = sorted(d for d in counts if d % g == 0)
    edges = []
    for i in range(len(verts)):
        for j in range(i + 1, len(verts)):
            if math.gcd(verts[i], verts[j]) == g:
                edges.append((verts[i], verts[j]))
    weights = {d: ceil_div(g * counts[d], d) for d in verts}
    return verts, edges, weights


def check_t1_schnabel_m0_and_family():
    ex21 = (9, 30, 78, 105, 231, 429)
    v3_ex, e3_ex, w3_ex = build_g_graph(ex21, 3)
    require(len(v3_ex) == 6, "ex21_verts")
    require(len(e3_ex) == 10, "ex21_wheel_edges")
    require(all(w3_ex[d] == 1 for d in v3_ex), "ex21_unit_weights")

    m0 = (4, 12, 20, 28, 44)
    require(len(set(m0)) == 5, "m0_distinct")
    for i in range(len(m0)):
        for j in range(i + 1, len(m0)):
            require(math.gcd(m0[i], m0[j]) == 4, "m0_pairwise_gcd_4")
    lcm_m0 = 1
    for x in m0:
        lcm_m0 = lcm_m0 * q_div(x, math.gcd(lcm_m0, x))
    num_m0 = sum(q_div(lcm_m0, x) for x in m0)
    require(lcm_m0 == 4620, "m0_lcm")
    require(num_m0 == 2041, "m0_density_num")
    require(num_m0 * 2 < lcm_m0, "m0_density_lt_half")

    for p in range(2, max(m0) + 1):
        if is_prime(p):
            vp, ep, wp = build_g_graph(m0, p)
            require(len(ep) == 0, "m0_prime_edgeless")
            require(all(wp[d] <= p for d in vp), "m0_prime_weight_ok")

    v4_m0, e4_m0, w4_m0 = build_g_graph(m0, 4)
    wsum_m0_g4 = sum(w4_m0[d] for d in v4_m0)
    require(len(v4_m0) == 5 and len(e4_m0) == 10, "m0_g4_k5")
    require(wsum_m0_g4 == 5, "m0_g4_clique_weight")
    require(wsum_m0_g4 > 4, "m0_g4_obstruction")

    for g in (4, 6, 8, 9, 10, 12):
        qs = []
        cand = 2
        while len(qs) < g:
            if is_prime(cand) and g % cand != 0:
                qs.append(cand)
            cand += 1
        mg = tuple([g] + [g * q for q in qs])
        for p in range(2, max(mg) + 1):
            if is_prime(p):
                vp, ep, wp = build_g_graph(mg, p)
                require(len(ep) == 0, "mg_prime_edgeless")
                require(all(wp[d] <= p for d in vp), "mg_prime_weight_ok")
        vg, eg, wg = build_g_graph(mg, g)
        require(len(vg) == g + 1, "mg_complete_verts")
        require(len(eg) == q_div(g * (g + 1), 2), "mg_complete_edges")
        require(sum(wg[d] for d in vg) == g + 1, "mg_weight_sum")


def check_t1_schnabel_crt_beyond_all_q():
    mcrt = (10, 12, 28, 44)
    lcm_crt = 1
    for x in mcrt:
        lcm_crt = lcm_crt * q_div(x, math.gcd(lcm_crt, x))
    num_crt = sum(q_div(lcm_crt, x) for x in mcrt)
    require(lcm_crt == 4620, "mcrt_lcm")
    require(num_crt == 1117, "mcrt_density_num")
    require(num_crt * 4 < lcm_crt, "mcrt_density_lt_quarter")

    for q in range(2, max(mcrt) + 1):
        vq, eq, wq = build_g_graph(mcrt, q)
        require(all(wq[d] == 1 for d in vq), "mcrt_unit_weights")
        if q == 2:
            require(vq == [10, 12, 28, 44] and len(eq) == 3, "mcrt_q2_star")
            col2 = {10: 0, 12: 1, 28: 1, 44: 1}
            require(all(col2[u] != col2[v] for u, v in eq), "mcrt_q2_2colorable")
        elif q == 4:
            require(vq == [12, 28, 44] and len(eq) == 3, "mcrt_q4_k3")
            col4 = {12: 0, 28: 1, 44: 2}
            require(all(col4[u] != col4[v] for u, v in eq), "mcrt_q4_4colorable")
        else:
            require(len(vq) <= 1 and len(eq) == 0, "mcrt_other_q_trivial")

    gcds = [[math.gcd(mcrt[i], mcrt[j]) for j in range(4)] for i in range(4)]
    disjoint_crt = 0
    for a0 in range(4):
        for a1 in range(4):
            for a2 in range(4):
                for a3 in range(4):
                    arr = (a0, a1, a2, a3)
                    ok = True
                    for i in range(4):
                        for j in range(i + 1, 4):
                            if (arr[i] - arr[j]) % gcds[i][j] == 0:
                                ok = False
                                break
                        if not ok:
                            break
                    if ok:
                        disjoint_crt += 1
    require(disjoint_crt == 0, "mcrt_disjoint_tuples")


def q5_pos(da, db):
    if da >= 0 and db >= 0:
        return (da > 0 or db > 0)
    if da <= 0 and db <= 0:
        return False
    if da > 0 and db < 0:
        return (da * da > 5 * db * db)
    return (5 * db * db > da * da)


def q5_lt(x, y):
    a1, b1, d1 = x
    a2, b2, d2 = y
    require(d1 > 0 and d2 > 0, "q5_pos_den")
    return q5_pos(a2 * d1 - a1 * d2, b2 * d1 - b1 * d2)


def check_t1_skarka_cf_pinch():
    two_minus_phi = (3, -1, 2)
    half = (1, 0, 2)
    two_thirds = (2, 0, 3)
    inv_3_minus_phi = (5, 1, 10)
    j_left = (13, -3, 6)
    j_right = (0, 1, 2)
    b4_low = (10, 1, 10)

    require(q5_lt(two_minus_phi, half), "skarka_b_gap")
    require(q5_lt(two_thirds, inv_3_minus_phi), "skarka_a_gap")
    require(q5_lt(j_left, j_right), "skarka_pinch_nonempty")
    require(q5_lt(j_right, b4_low), "skarka_block4_above_j")
    require(q5_pos(112, -50), "skarka_level2_gap_gt_bridge")


def sun_fn_exact(n, x_rat):
    total = (0, 1)
    for k in range(n + 1):
        c = binom(n, k) * binom(n + 2 * k, 2 * k) * binom(2 * k, k)
        p_num = x_rat[0] ** (n - k)
        p_den = x_rat[1] ** (n - k)
        term = rat_norm(c * p_num, p_den)
        total = rat_add(total, term)
    return total


def check_t2a_level30_curve_hits_and_primes():
    curve_c1_rows = [
        (-6, -324, 2160, 7, 5),
        (9, 486, 3645, 13, 15),
        (-12, -2160, 27648, 19, 16),
        (24, 12096, 276480, 37, 40),
    ]
    for r, x_exp, inv_t_exp, sq_num, sq_den in curve_c1_rows:
        x_val = r * r * (r - 3)
        inv_t_val = (r ** 3) * (r - 4)
        require(x_val == x_exp, "c1_x_hit")
        require(inv_t_val == inv_t_exp, "c1_inv_t_hit")
        u_rat = rat_norm(4 * x_val, inv_t_val)
        disc_rat = rat_add(rat_sub(rat_mul(u_rat, u_rat), u_rat), (1, 1))
        closed_sq = rat_norm((r * r - 6 * r + 12) ** 2, (r * (r - 4)) ** 2)
        require(disc_rat == closed_sq, "c1_disc_identity")
        require(disc_rat == rat_norm(sq_num * sq_num, sq_den * sq_den), "c1_disc_square")

    weight_prime_rows = [
        (-6, 6 * 17, 357, 119),
        (-12, 6 * 43, 1290, 215),
        (24, 6 * 67, 804, 67),
    ]
    for r, w_exp, alpha_c, pi_den in weight_prime_rows:
        w_val = r * r - 8 * r + 18
        require(w_val == w_exp, "c1_weight_denom_poly")
        p_fac = q_div(w_exp, 6)
        require(is_prime(p_fac), "c1_weight_prime_is_prime")
        require(alpha_c % p_fac == 0 and pi_den % p_fac == 0, "c1_weight_prime_divides")

    for x_int in (-324, 486, -2160, 12096):
        for n in range(6):
            lhs = binom(2 * n, n) * sun_fn_exact(n, (x_int, 1))[0]
            rhs = 0
            for k in range(n + 1):
                m = n - k
                num = factorial_int(2 * m + 2 * k) * factorial_int(m + 3 * k)
                den = (factorial_int(m + k) ** 2) * factorial_int(m) * (factorial_int(k) ** 3)
                coef = q_div(num, den)
                rhs += coef * (x_int ** m)
            require(lhs == rhs, "bivariate_hypergeom_coeff")


def check_t2a_level10_and_49_obstruction():
    a2_poly = [4, -8, 5]
    denom_c2 = upoly_mul([-2, 3], [-2, 3])
    lhs_u2 = upoly_sub(upoly_mul([0, 2], a2_poly), denom_c2)
    cubic_c2 = [-4, 20, -25, 10]
    require(lhs_u2 == cubic_c2, "c2_u_cubic")

    z_minus_1_cubed = upoly_mul(upoly_mul([-1, 1], [-1, 1]), [-1, 1])
    lhs_v2 = upoly_add(upoly_mul([0, 0, 40], z_minus_1_cubed), denom_c2)
    rhs_v2 = upoly_mul([-1, -2, 4], cubic_c2)
    require(lhs_v2 == rhs_v2, "c2_v_factorization")

    q1_c1 = [-60, 16, 1]
    q2_c1 = [27, 0, -24, 8]
    rem_c1 = upoly_rem_monic_int(q2_c1, q1_c1)
    require(rem_c1 == [-9093, 2912], "c1_49_remainder")
    res_c1 = 9093 * 9093 + 16 * 9093 * 2912 - 60 * 2912 * 2912
    require(res_c1 == -2440935 and res_c1 % 2 == 1, "c1_49_resultant_nonzero")

    p1_c2 = upoly_add(upoly_mul([0, 5], a2_poly), denom_c2)
    p2_c2 = upoly_add(upoly_mul([0, 27], z_minus_1_cubed), [32, -64, 40])
    require(p1_c2 == [4, 8, -31, 25], "c2_49_p1")
    require(p2_c2 == [32, -91, 121, -81, 27], "c2_49_p2")
    require(p1_c2[-1] % 3 != 0, "c2_49_lc_coprime_3")
    gcd_c2_mod3 = upoly_gcd_mod(p1_c2, p2_c2, 3)
    require(gcd_c2_mod3 == [1], "c2_49_coprime_mod3")


def rank_mod_p(mat, p):
    rows = [[v % p for v in row] for row in mat]
    nrows = len(rows)
    ncols = len(rows[0]) if nrows > 0 else 0
    r = 0
    for c in range(ncols):
        piv = None
        for i in range(r, nrows):
            if rows[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        inv = pow(rows[r][c], p - 2, p)
        rows[r] = [(v * inv) % p for v in rows[r]]
        for i in range(nrows):
            if i != r and rows[i][c] != 0:
                fac = rows[i][c]
                rows[i] = [(rows[i][j] - fac * rows[r][j]) % p for j in range(ncols)]
        r += 1
    return r


def kron_mod_p(a, b, p):
    ra, ca = len(a), len(a[0])
    rb, cb = len(b), len(b[0])
    out = [[0] * (ca * cb) for _ in range(ra * rb)]
    for i in range(ra):
        for j in range(ca):
            aij = a[i][j]
            for u in range(rb):
                for v in range(cb):
                    out[i * rb + u][j * cb + v] = (aij * b[u][v]) % p
    return out


def check_t2b_char_p_kronecker_pascal_peeling():
    for p, r in ((2, 3), (3, 2), (5, 2)):
        p1 = [[binom(a, i) % p for a in range(p)] for i in range(p)]
        pr_kron = p1
        for _ in range(r - 1):
            pr_kron = kron_mod_p(pr_kron, p1, p)
        n = p ** r
        pr_direct = [[binom(a, i) % p for a in range(n)] for i in range(n)]
        require(pr_kron == pr_direct, "lucas_kronecker_factorization")

    det_p5_ce = (binom(2, 0) * binom(4, 2) - binom(4, 0) * binom(2, 2)) % 5
    require(det_p5_ce == 0, "char5_gessel_viennot_drop")

    a0_3, b0_3 = [0, 1], [1, 2]
    a1_3, b1_3 = [0, 1], [0, 2]
    a_set_3 = sorted(x0 + 3 * x1 for x0 in a0_3 for x1 in a1_3)
    b_set_3 = sorted(y0 + 3 * y1 for y0 in b0_3 for y1 in b1_3)
    t_val = 2
    mat_3 = []
    for i in a_set_3:
        row = []
        for a in b_set_3:
            c = binom(a, i) % 3
            val = 0 if c == 0 else (c * pow(t_val, a - i, 3)) % 3
            row.append(val)
        mat_3.append(row)
    rk_p3_box = rank_mod_p(mat_3, 3)
    require(len(set(a_set_3) & set(b_set_3)) == 1, "char3_naive_intersection_1")
    require(rk_p3_box == 4, "char3_peel_exact_rank")

    for p in (2, 3, 5):
        for s0 in range(1, p + 1):
            a0 = list(range(s0))
            b0 = [p - 1 - j for j in range(s0)]
            b0.sort()
            a1 = [0, 1] if p >= 2 else [0]
            b1 = [0, p - 1]
            aa = sorted(x0 + p * x1 for x0 in a0 for x1 in a1)
            bb = sorted(y0 + p * y1 for y0 in b0 for y1 in b1)
            mat = []
            for i in aa:
                row = []
                for a in bb:
                    c = binom(a, i) % p
                    val = 0 if c == 0 else (c * pow(1, a - i, p)) % p
                    row.append(val)
                mat.append(row)
            exp_rk = min(len(a0), len(b0)) * min(len(a1), len(b1))
            require(rank_mod_p(mat, p) == exp_rk, "char_p_initial_box_mds")


def schaller_admissible_pairs(g):
    out = []
    for r in range(1, 2 * g):
        cap = r * (2 * g - r)
        for t in range(1, cap):
            if (t % 2 == r % 2) and (3 * t < cap):
                n_max = 3 * t + r - g - 2
                out.append((r, t, n_max, cap - 3 * t))
    return out


def schaller_tmax(g, r):
    cap = r * (2 * g - r)
    best = 0
    for t in range(1, cap):
        if (t % 2 == r % 2) and (3 * t < cap):
            best = t
    return best


def verify_forest_identity(n, edges):
    deg = [0] * n
    adj = [[] for _ in range(n)]
    for u, v in edges:
        deg[u] += 1
        deg[v] += 1
        adj[u].append(v)
        adj[v].append(u)
    vis = [False] * n
    c_plus = 0
    for i in range(n):
        if deg[i] > 0 and not vis[i]:
            c_plus += 1
            queue = [i]
            vis[i] = True
            for cur in queue:
                for nxt in adj[cur]:
                    if not vis[nxt]:
                        vis[nxt] = True
                        queue.append(nxt)
    v_plus = sum(1 for d in deg if d > 0)
    excess = sum(d - 1 for d in deg if d > 1)
    p_edges = len(edges)
    require(v_plus == p_edges + c_plus, "forest_vplus_identity")
    require(excess == p_edges - c_plus, "forest_excess_identity")
    require(2 * p_edges <= 2 * (n - 1), "forest_edge_cap")


def check_t3a_schaller_g9_spectrum_and_forest():
    g6_seq = [schaller_tmax(6, r) for r in range(4, 12)]
    g6_seq_exp = [10, 11, 10, 11, 10, 7, 6, 3]
    require(g6_seq == g6_seq_exp, "g6_tmax_benchmark")

    g6_top = sorted((r, t) for r, t, nm, _ in schaller_admissible_pairs(6) if nm >= 29)
    require(g6_top == [(5, 11), (7, 11), (8, 10)], "g6_three_pairs")

    g9_all = schaller_admissible_pairs(9)
    tier_74_77 = sorted((r, t) for r, t, nm, _ in g9_all if nm >= 74)
    require(tier_74_77 == [(8, 26), (10, 26), (11, 25)], "g9_top_three_pairs")
    triples_74_77 = sum(nm - 74 + 1 for r, t, nm, _ in g9_all if nm >= 74)
    require(triples_74_77 == 8, "g9_top_eight_triples")

    m204_killed = set(tier_74_77)
    rem_after_m204 = [(r, t, nm, p) for r, t, nm, p in g9_all if (r, t) not in m204_killed]
    tier_72_73 = sorted((r, t) for r, t, nm, _ in rem_after_m204 if nm >= 72)
    require(tier_72_73 == [(9, 25)], "g9_unique_72_73_pair")

    rem_after_9_25 = [ nm for r, t, nm, _ in rem_after_m204 if (r, t) != (9, 25) ]
    require(max(rem_after_9_25) == 71, "g9_drop_to_71")

    for d_layer in range(11):
        a_d_interior = 19 + 9 - 72 + 4 * d_layer
        require(a_d_interior < 0, "g9_interior_zero_edge_feasible")

    verify_forest_identity(5, [])
    verify_forest_identity(5, [(0, 1)])
    verify_forest_identity(6, [(0, 1), (1, 2), (3, 4)])
    verify_forest_identity(5, [(0, 1), (0, 2), (0, 3), (0, 4)])
    verify_forest_identity(6, [(0, 1), (0, 2), (0, 3), (3, 4), (3, 5)])


def mpoly_const(c, nvars):
    if c == 0:
        return {}
    return {(0,) * nvars: c}


def mpoly_var(idx, nvars):
    e = [0] * nvars
    e[idx] = 1
    return {tuple(e): 1}


def mpoly_add(p, q, sign=1):
    res = dict(p)
    for k, v in q.items():
        nv = res.get(k, 0) + sign * v
        if nv == 0:
            res.pop(k, None)
        else:
            res[k] = nv
    return res


def mpoly_sub(p, q):
    return mpoly_add(p, q, -1)


def mpoly_scale(p, c):
    if c == 0:
        return {}
    return {k: v * c for k, v in p.items()}


def mpoly_mul(p, q):
    res = {}
    for k1, v1 in p.items():
        for k2, v2 in q.items():
            k = tuple(a + b for a, b in zip(k1, k2))
            nv = res.get(k, 0) + v1 * v2
            if nv == 0:
                res.pop(k, None)
            else:
                res[k] = nv
    return res


def mpoly_eval(p, pt):
    total = 0
    for exp_t, coeff in p.items():
        term = coeff
        for base, pw in zip(pt, exp_t):
            if pw > 0:
                term *= (base ** pw)
        total += term
    return total


def mpoly_deriv(p, var_idx):
    out = {}
    for exp_t, coeff in p.items():
        pw = exp_t[var_idx]
        if pw > 0:
            ne = list(exp_t)
            ne[var_idx] = pw - 1
            k = tuple(ne)
            nv = out.get(k, 0) + coeff * pw
            if nv == 0:
                out.pop(k, None)
            else:
                out[k] = nv
    return out


def grothendieck_svt(shape, nvars):
    boxes = [(r, c) for r, w in enumerate(shape) for c in range(w)]
    nboxes = len(boxes)
    if nboxes == 0:
        return mpoly_const(1, nvars)
    subs = []
    for r in range(1, nvars + 1):
        for comb in combinations(range(nvars), r):
            subs.append(comb)
    res = {}

    def rec(idx, placed):
        if idx == nboxes:
            exp = [0] * nvars
            total = 0
            for s in placed.values():
                total += len(s)
                for i in s:
                    exp[i] += 1
            sign = 1 if ((total - nboxes) % 2 == 0) else -1
            k = tuple(exp)
            nv = res.get(k, 0) + sign
            if nv == 0:
                res.pop(k, None)
            else:
                res[k] = nv
            return
        r, c = boxes[idx]
        left = placed.get((r, c - 1))
        up = placed.get((r - 1, c))
        for s in subs:
            if left is not None and left[-1] > s[0]:
                continue
            if up is not None and up[-1] >= s[0]:
                continue
            placed[(r, c)] = s
            rec(idx + 1, placed)
        placed.pop((r, c), None)

    rec(0, {})
    return res


def elem_sym_poly(m, nvars):
    if m == 0:
        return mpoly_const(1, nvars)
    if m < 0 or m > nvars:
        return {}
    res = {}
    for comb in combinations(range(nvars), m):
        e = [0] * nvars
        for idx in comb:
            e[idx] = 1
        res[tuple(e)] = 1
    return res


def jt_f_poly(r, p_idx, nvars):
    res = {}
    for k in range(nvars + 1):
        em = elem_sym_poly(p_idx + k, nvars)
        if not em:
            continue
        coef = binom(r + k - 1, k)
        if k % 2 == 1:
            coef = -coef
        res = mpoly_add(res, mpoly_scale(em, coef))
    return res


def check_t3b_grothendieck_g22_pole_svt():
    c3_g22_const = 3
    for nvars in (1, 2, 3):
        one = mpoly_const(1, nvars)
        g1 = grothendieck_svt((1,), nvars)
        g2 = grothendieck_svt((2,), nvars)
        g11 = grothendieck_svt((1, 1), nvars)
        g21 = grothendieck_svt((2, 1), nvars)
        g22 = grothendieck_svt((2, 2), nvars)
        t_p = mpoly_sub(one, g1)

        g21_jt = mpoly_sub(
            mpoly_mul(jt_f_poly(2, 2, nvars), jt_f_poly(1, 1, nvars)),
            mpoly_mul(jt_f_poly(2, 3, nvars), jt_f_poly(1, 0, nvars)),
        )
        g22_jt = mpoly_sub(
            mpoly_mul(jt_f_poly(2, 2, nvars), jt_f_poly(2, 2, nvars)),
            mpoly_mul(jt_f_poly(2, 3, nvars), jt_f_poly(2, 1, nvars)),
        )
        require(g21 == g21_jt, "g21_svt_eq_jt")
        require(g22 == g22_jt, "g22_svt_eq_jt")

        one_minus_t_sq = mpoly_mul(mpoly_sub(one, t_p), mpoly_sub(one, t_p))
        g21_closed = mpoly_sub(mpoly_add(g2, g11), one_minus_t_sq)
        require(g21 == g21_closed, "g21_regular_closed_form")

        lhs_g22 = mpoly_mul(t_p, g22)
        res_term = mpoly_scale(mpoly_mul(mpoly_sub(g2, one), mpoly_sub(g11, one)), -1)
        lin_term = mpoly_mul(t_p, mpoly_sub(mpoly_sub(mpoly_const(c3_g22_const, nvars), g2), g11))
        t2_term = mpoly_scale(mpoly_mul(t_p, t_p), -3)
        t3_term = mpoly_mul(mpoly_mul(t_p, t_p), t_p)
        rhs_g22 = mpoly_add(mpoly_add(mpoly_add(res_term, lin_term), t2_term), t3_term)
        require(lhs_g22 == rhs_g22, "g22_exact_laurent_pole_identity")

        if nvars == 2:
            require(g22 == mpoly_mul(g11, g11), "g22_n2_blowdown")
        if nvars == 3:
            g111 = grothendieck_svt((1, 1, 1), nvars)
            g22_n3 = mpoly_add(mpoly_mul(g11, g11), mpoly_mul(g111, mpoly_sub(g11, g1)))
            require(g22 == g22_n3, "g22_n3_g111_lift")
            val_g22_235 = mpoly_eval(g22, (2, 3, 5))
            require(val_g22_235 == -299, "g22_svt_eval_235")
            require(mpoly_eval(lhs_g22, (2, 3, 5)) == 2392, "t_g22_eval_2392")

    e1 = mpoly_var(0, 3)
    e2 = mpoly_var(1, 3)
    e3 = mpoly_var(2, 3)
    one3 = mpoly_const(1, 3)
    t_e = mpoly_sub(mpoly_add(mpoly_sub(one3, e1), e2), e3)
    g2_e = mpoly_sub(one3, mpoly_mul(t_e, mpoly_add(one3, e1)))
    g11_e = mpoly_sub(e2, mpoly_scale(e3, 2))
    funcs = [t_e, g2_e, g11_e]
    jmat = [[mpoly_deriv(f, v) for v in range(3)] for f in funcs]
    term0 = mpoly_mul(jmat[0][0], mpoly_sub(mpoly_mul(jmat[1][1], jmat[2][2]), mpoly_mul(jmat[1][2], jmat[2][1])))
    term1 = mpoly_mul(jmat[0][1], mpoly_sub(mpoly_mul(jmat[1][0], jmat[2][2]), mpoly_mul(jmat[1][2], jmat[2][0])))
    term2 = mpoly_mul(jmat[0][2], mpoly_sub(mpoly_mul(jmat[1][0], jmat[2][1]), mpoly_mul(jmat[1][1], jmat[2][0])))
    det_jac = mpoly_add(mpoly_sub(term0, term1), term2)
    require(det_jac == mpoly_scale(t_e, -1), "jacobian_blowdown_minus_t")


def check_t3b_all_r_two_col_syzygy():
    nvars = 3
    one = mpoly_const(1, nvars)
    g1 = grothendieck_svt((1,), nvars)
    g2 = grothendieck_svt((2,), nvars)
    g11 = grothendieck_svt((1, 1), nvars)
    g111 = grothendieck_svt((1, 1, 1), nvars)
    g211 = grothendieck_svt((2, 1, 1), nvars)
    g221 = grothendieck_svt((2, 2, 1), nvars)
    g222 = grothendieck_svt((2, 2, 2), nvars)
    t_p = mpoly_sub(one, g1)

    lhs_r3 = mpoly_mul(mpoly_sub(g2, one), mpoly_sub(g111, one))
    inner_r3 = mpoly_sub(
        mpoly_sub(
            mpoly_sub(mpoly_add(mpoly_add(one, g1), g11), g211),
            g221,
        ),
        g222,
    )
    rhs_r3 = mpoly_mul(t_p, inner_r3)
    require(lhs_r3 == rhs_r3, "all_r_two_col_syzygy_r3")
    require(mpoly_eval(lhs_r3, (2, 3, 5)) == 2552, "syzygy_r3_eval_2552")


def run_all_math_checks():
    check_t1_schnabel_m0_and_family()
    check_t1_schnabel_crt_beyond_all_q()
    check_t1_skarka_cf_pinch()
    check_t2a_level30_curve_hits_and_primes()
    check_t2a_level10_and_49_obstruction()
    check_t2b_char_p_kronecker_pascal_peeling()
    check_t3a_schaller_g9_spectrum_and_forest()
    check_t3b_grothendieck_g22_pole_svt()
    check_t3b_all_r_two_col_syzygy()


def run_static_self_audit(src_bytes):
    for b in src_bytes:
        require(b < 128, "non_ascii_byte")
        require(b != 47, "forbidden_slash_byte")
    src_text = src_bytes.decode("ascii")
    tree = ast.parse(src_text)
    for node in ast.walk(tree):
        require(not isinstance(node, ast.Assert), "forbidden_ast_assert")
        require(not isinstance(node, (ast.Div, ast.FloorDiv)), "forbidden_ast_div")
        if isinstance(node, ast.Constant):
            val = node.value
            ok_type = isinstance(val, (int, str, bytes, bool)) or (val is None)
            require(ok_type, "forbidden_non_int_constant")


MUTATIONS = [
    ("MUT_01", "require(len(e3_ex) ==", " 10, \"ex21_wheel_edges\")", "require(len(e3_ex) == 9, \"ex21_wheel_edges\")"),
    ("MUT_02", "require(num_m0 ==", " 2041, \"m0_density_num\")", "require(num_m0 == 2043, \"m0_density_num\")"),
    ("MUT_03", "require(wsum_m0_g4 ==", " 5, \"m0_g4_clique_weight\")", "require(wsum_m0_g4 == 4, \"m0_g4_clique_weight\")"),
    ("MUT_04", "require(num_crt ==", " 1117, \"mcrt_density_num\")", "require(num_crt == 1119, \"mcrt_density_num\")"),
    ("MUT_05", "require(disjoint_crt ==", " 0, \"mcrt_disjoint_tuples\")", "require(disjoint_crt == 1, \"mcrt_disjoint_tuples\")"),
    ("MUT_06", "require(q5_pos(112,", " -50), \"skarka_level2_gap_gt_bridge\")", "require(q5_pos(-112, 50), \"skarka_level2_gap_gt_bridge\")"),
    ("MUT_07", "(-12, -2160,", " 27648, 19, 16),", "(-12, -2160, 27640, 19, 16),"),
    ("MUT_08", "(24, 12096,", " 276480, 37, 40),", "(24, 12090, 276480, 37, 40),"),
    ("MUT_09", "(-12, 6 *", " 43, 1290, 215),", "(-12, 6 * 41, 1290, 215),"),
    ("MUT_10", "(24, 6 *", " 67, 804, 67),", "(24, 6 * 61, 804, 67),"),
    ("MUT_11", "cubic_c2 = [-4, 20,", " -25, 10]", "cubic_c2 = [-3, 20, -25, 10]"),
    ("MUT_12", "require(gcd_c2_mod3 ==", " [1], \"c2_49_coprime_mod3\")", "require(gcd_c2_mod3 == [0, 1], \"c2_49_coprime_mod3\")"),
    ("MUT_13", "require(det_p5_ce ==", " 0, \"char5_gessel_viennot_drop\")", "require(det_p5_ce == 1, \"char5_gessel_viennot_drop\")"),
    ("MUT_14", "require(rk_p3_box ==", " 4, \"char3_peel_exact_rank\")", "require(rk_p3_box == 3, \"char3_peel_exact_rank\")"),
    ("MUT_15", "g6_seq_exp = [10, 11, 10,", " 11, 10, 7, 6, 3]", "g6_seq_exp = [10, 11, 12, 11, 10, 7, 6, 3]"),
    ("MUT_16", "require(tier_72_73 ==", " [(9, 25)], \"g9_unique_72_73_pair\")", "require(tier_72_73 == [(9, 26)], \"g9_unique_72_73_pair\")"),
    ("MUT_17", "c3_g22_const =", " 3", "c3_g22_const = 1"),
    ("MUT_18", "require(val_g22_235 ==", " -299, \"g22_svt_eval_235\")", "require(val_g22_235 == -59, \"g22_svt_eval_235\")"),
]


def run_split_anchor_mutations(src_bytes):
    src_text = src_bytes.decode("ascii")
    require(len(MUTATIONS) >= 16, "insufficient_mutation_count")
    flags = ["-B", "-S", "-O"] if sys.flags.optimize > 0 else ["-B", "-S"]
    for tag, left_half, right_half, repl in MUTATIONS:
        target = left_half + right_half
        cnt = src_text.count(target)
        require(cnt == 1, "anchor_count_not_one_" + tag)
        require(target != repl, "noop_mutation_" + tag)
        mut_src = src_text.replace(target, repl, 1)
        cmd = [sys.executable] + flags + ["-c", mut_src, "--mutant-child"]
        proc = subprocess.run(cmd, capture_output=True)
        require(proc.returncode == 37, "mutant_not_caught_cleanly_" + tag)
        require(len(proc.stderr) == 0, "mutant_unexpected_stderr_" + tag)
        require(proc.stdout.startswith(b"MUTANT_CAUGHT:"), "mutant_missing_tag_" + tag)


def main():
    if "--mutant-child" in sys.argv:
        try:
            run_all_math_checks()
        except CheckError as exc:
            sys.stdout.write("MUTANT_CAUGHT:" + str(exc) + "\n")
            sys.exit(37)
        sys.exit(0)

    run_all_math_checks()
    src_bytes = open(__file__, "rb").read()
    run_static_self_audit(src_bytes)
    run_split_anchor_mutations(src_bytes)
    sys.stdout.write("SCHNABEL_GCD_HIERARCHY_VERIFY_PASS suites=9 mutations=18\n")


if __name__ == "__main__":
    main()
