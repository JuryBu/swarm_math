import sys


def fail(msg):
    raise ValueError(msg)


def require(cond, msg):
    if not cond:
        raise ValueError(msg)


def exact_div(a, b):
    if b == 0:
        raise ValueError("zero divisor")
    q, r = divmod(a, b)
    if r != 0:
        raise ValueError("non-exact integer division")
    return q


def igcd(a, b):
    a = abs(a)
    b = abs(b)
    while b != 0:
        _, r = divmod(a, b)
        a = b
        b = r
    return a


def binom(n, k):
    if k < 0 or k > n:
        return 0
    if k > n - k:
        k = n - k
    res = 1
    for idx in range(1, k + 1):
        res = exact_div(res * (n - k + idx), idx)
    return res


def build_sierpinski(k, n):
    verts = [()]
    for _ in range(n):
        verts = [p + (d,) for p in verts for d in range(k)]
    v2i = {}
    for idx, v in enumerate(verts):
        v2i[v] = idx
    num_v = len(verts)
    adj = [set() for _ in range(num_v)]
    prefs_c = [()]
    for _ in range(n - 1):
        prefs_c = [p + (d,) for p in prefs_c for d in range(k)]
    for p in prefs_c:
        for a in range(k):
            for b in range(a + 1, k):
                u_idx = v2i[p + (a,)]
                w_idx = v2i[p + (b,)]
                adj[u_idx].add(w_idx)
                adj[w_idx].add(u_idx)
    for r in range(1, n):
        bridge_tail_len = r
        pref_len = n - 1 - bridge_tail_len
        if bridge_tail_len < 0 or pref_len < 0:
            continue
        prefs_b = [()]
        for _ in range(pref_len):
            prefs_b = [p + (d,) for p in prefs_b for d in range(k)]
        for p in prefs_b:
            for a in range(k):
                for b in range(a + 1, k):
                    u_v = p + (a,) + (b,) * bridge_tail_len
                    w_v = p + (b,) + (a,) * bridge_tail_len
                    u_idx = v2i[u_v]
                    w_idx = v2i[w_v]
                    adj[u_idx].add(w_idx)
                    adj[w_idx].add(u_idx)
    return verts, v2i, [sorted(s) for s in adj]


def all_pairs_td(verts, v2i, adj, k, n):
    num_v = len(verts)
    deg_sum = sum(len(nb) for nb in adj)
    require(deg_sum == k * (pow(k, n) - 1), "sierpinski edge count mismatch")
    extremes = [v2i[(j,) * n] for j in range(k)]
    bary_expected = (k - 1) * (pow(2, n) - 1)
    tds = [0] * num_v
    for s in range(num_v):
        dist = [-1] * num_v
        dist[s] = 0
        q = [s]
        head = 0
        while head < len(q):
            u = q[head]
            head += 1
            nxt = dist[u] + 1
            for nb in adj[u]:
                if dist[nb] < 0:
                    dist[nb] = nxt
                    q.append(nb)
        require(len(q) == num_v, "sierpinski graph disconnected")
        bary_sum = 0
        sv = verts[s]
        for j in range(k):
            d_bfs = dist[extremes[j]]
            d_bin = 0
            for pos in range(n):
                if sv[pos] != j:
                    d_bin += pow(2, n - 1 - pos)
            require(d_bfs == d_bin, "extreme binary distance mismatch")
            bary_sum += d_bfs
        require(bary_sum == bary_expected, "barycentric sum mismatch")
        tds[s] = sum(dist)
    return tds


def phi_detour_rec(k, m, a):
    if a <= 1:
        return 0
    if m == 1:
        return max(0, a - 3) + max(0, a - 1) + (k - 2) * max(0, a - 2)
    half = pow(2, m - 1)
    if a <= half:
        return phi_detour_rec(k, m - 1, a)
    b = a - half
    require(b <= half, "detour argument out of range")
    phi_lead = pow(k, m - 1) * b
    return phi_lead + phi_detour_rec(k, m - 1, half - b) + (k - 2) * phi_detour_rec(k, m - 1, b)


def phi_detour_direct(k, m, a):
    verts = [()]
    for _ in range(m):
        verts = [p + (d,) for p in verts for d in range(k)]
    full = pow(2, m)
    total = 0
    for w in verts:
        d0 = 0
        d1 = 0
        for pos in range(m):
            weight = pow(2, m - 1 - pos)
            if w[pos] != 0:
                d0 += weight
            if w[pos] != 1:
                d1 += weight
        val = a + d0 - d1 - full
        if val > 0:
            total += val
    return total


def check_track1_sierpinski():
    mu_c6 = 28
    mu_c3 = 5
    expected_s3_medians = 12
    expected_gaps = {3: 8, 4: 5}
    for n in (3, 4):
        verts, v2i, adj = build_sierpinski(3, n)
        tds = all_pairs_td(verts, v2i, adj, 3, n)
        mu_closed = exact_div(mu_c6 * pow(6, n - 1) - mu_c3 * pow(3, n - 1) - 3, 10)
        min_td = min(tds)
        require(min_td == mu_closed, "S3n closed-form mu mismatch")
        med_actual = {verts[idx] for idx, val in enumerate(tds) if val == min_td}
        med_formula = {
            (i, j) + (t,) * (n - 2)
            for i in range(3)
            for j in range(3)
            for t in range(3)
            if j != i and t != i
        }
        require(len(med_actual) == expected_s3_medians, "S3n median cardinality mismatch")
        require(med_actual == med_formula, "S3n median set mismatch")
        non_med = [val for val in tds if val > min_td]
        require(len(non_med) == pow(3, n) - expected_s3_medians, "S3n non-median count mismatch")
        require(min(non_med) - min_td == expected_gaps[n], "S3n second-minimum gap mismatch")
    for k, m in ((3, 2), (3, 3), (4, 2), (4, 3), (5, 2)):
        lim = pow(2, m)
        for a in range(0, lim + 1):
            require(phi_detour_rec(k, m, a) == phi_detour_direct(k, m, a), "Phi detour identity mismatch")
        end_rec = phi_detour_rec(k, m, lim - 1)
        term1 = exact_div(2 * k * (pow(2 * k, m - 1) - pow(k - 2, m - 1)), k + 2)
        term2 = exact_div(k * (pow(k, m - 1) - pow(k - 2, m - 1)), 2)
        require(end_rec == term1 - term2, "Phi endpoint closed form mismatch")
    return {"mu_3": 96, "mu_4": 591, "s3_medians": expected_s3_medians}


def check_track1_phase_k():
    out = {}
    for k in (4, 5):
        verts, v2i, adj = build_sierpinski(k, 3)
        tds = all_pairs_td(verts, v2i, adj, k, 3)
        td3_011_poly = 7 * pow(k, 3) - 11 * pow(k, 2) + 2 * k
        td3_012_poly = 7 * pow(k, 3) - 10 * pow(k, 2) - 2 * k + 3
        td3_010_poly = 7 * pow(k, 3) - 9 * pow(k, 2) - 2 * k + 2
        td3_001_poly = 7 * pow(k, 3) - 8 * pow(k, 2) - k
        td3_000_poly = 7 * pow(k, 2) * (k - 1)
        phase_gap_poly = (k - 1) * (k - 3)
        expected_sk_medians = k * (k - 1)
        require(tds[v2i[(0, 1, 1)]] == td3_011_poly, "Sk3 011 orbit mismatch")
        require(tds[v2i[(0, 1, 2)]] == td3_012_poly, "Sk3 012 orbit mismatch")
        require(tds[v2i[(0, 1, 0)]] == td3_010_poly, "Sk3 010 orbit mismatch")
        require(tds[v2i[(0, 0, 1)]] == td3_001_poly, "Sk3 001 orbit mismatch")
        require(tds[v2i[(0, 0, 0)]] == td3_000_poly, "Sk3 000 orbit mismatch")
        require(td3_012_poly - td3_011_poly == phase_gap_poly, "Sk3 phase gap polynomial mismatch")
        min_td = min(tds)
        mu_uni = (2 * k - 3) * pow(2 * k, 2) - (k - 2) * pow(k, 2) - (k - 2) * phi_detour_rec(k, 2, 3)
        require(min_td == td3_011_poly and min_td == mu_uni, "Sk3 universal mu mismatch")
        med_actual = {verts[idx] for idx, val in enumerate(tds) if val == min_td}
        med_expected = {(i, j, j) for i in range(k) for j in range(k) if i != j}
        require(len(med_actual) == expected_sk_medians, "Sk3 median collapse count mismatch")
        require(med_actual == med_expected, "Sk3 bridge median set mismatch")
        out[k] = min_td
    return out


def gen_balanced_trees(n, min_h, max_h):
    if n == 1:
        if min_h <= 0 and 0 <= max_h:
            return ["L"]
        return []
    if max_h <= 0:
        return []
    next_min = max(0, min_h - 1)
    next_max = max_h - 1
    trees = []
    for left_n in range(1, n):
        right_n = n - left_n
        left_list = gen_balanced_trees(left_n, next_min, next_max)
        if not left_list:
            continue
        right_list = gen_balanced_trees(right_n, next_min, next_max)
        for lt in left_list:
            for rt in right_list:
                trees.append((lt, rt))
    return trees


def realize_tree_1d(tree):
    if tree == "L":
        return [0]
    lt, rt = tree
    pts_a = realize_tree_1d(lt)
    pts_c_raw = realize_tree_1d(rt)
    diam_a = pts_a[-1] - pts_a[0]
    diam_c = pts_c_raw[-1] - pts_c_raw[0]
    scale_m = diam_a + 1
    gap_shift = scale_m * (diam_c + 1) + diam_a + 1
    pts_c = [scale_m * x + gap_shift for x in pts_c_raw]
    return pts_a + pts_c


def count_1d_balls_and_check_dists(xs):
    n = len(xs)
    for idx in range(n - 1):
        require(xs[idx] < xs[idx + 1], "non-strict 1d coordinates")
    dists = set()
    for i in range(n):
        for j in range(i + 1, n):
            d = xs[j] - xs[i]
            require(d not in dists, "duplicate pairwise distance in 1d realization")
            dists.add(d)
    require(len(dists) == exact_div(n * (n - 1), 2), "missing pairwise distance")
    balls = set()
    for x in xs:
        for z in xs:
            rad = abs(z - x)
            ball = tuple(y for y in xs if abs(y - x) <= rad)
            balls.add(ball)
    return len(balls)


def check_track1_petrov_potapov():
    total_trees = 0
    betas = []
    for n in range(1, 11):
        h = 0
        pow_two = 1
        while pow_two < n:
            pow_two = pow_two * 2
            h += 1
        beta_formula = n * (h + 1) - pow_two + 1
        betas.append(beta_formula)
        min_h = max(0, h - 1) if n < pow_two else h
        trees = gen_balanced_trees(n, min_h, h)
        expected_tree_cnt = 1 if n == 1 else binom(exact_div(pow_two, 2), n - exact_div(pow_two, 2))
        require(len(trees) == expected_tree_cnt, "balanced full binary tree count mismatch")
        for tr in trees:
            xs = realize_tree_1d(tr)
            require(len(xs) == n, "realized point count mismatch")
            b_cnt = count_1d_balls_and_check_dists(xs)
            require(b_cnt == beta_formula, "1d integer realization failed to hit beta(n)")
            total_trees += 1
    require(betas == [1, 3, 6, 9, 13, 17, 21, 25, 30, 35], "beta sequence mismatch")
    require(total_trees == 56, "total tested balanced trees mismatch")
    cat5 = ("L", ("L", ("L", ("L", "L"))))
    cat_balls = count_1d_balls_and_check_dists(realize_tree_1d(cat5))
    require(cat_balls == 15 and cat_balls > betas[4], "caterpillar non-minimality check failed")
    return {"tested_trees": total_trees, "beta_10": betas[-1]}


def check_track2_shallit_and_bounties():
    rem_cancel_mod = 7
    y1 = 8
    y2 = 3
    y_cat = y1 + 100 * y2
    require(divmod(y1, rem_cancel_mod)[1] != 0, "y1 unexpectedly divisible")
    require(divmod(y2, rem_cancel_mod)[1] != 0, "y2 unexpectedly divisible")
    require(divmod(y_cat, rem_cancel_mod)[1] == 0, "cross-block remainder cancellation failed")
    for x1 in range(1, 10):
        for x2 in range(1, 10):
            for q_mult in range(1, 11):
                y_sync = q_mult * (x1 + 100 * x2)
                y2_hi, y1_lo = divmod(y_sync, 100)
                require(y1_lo == q_mult * x1 and y2_hi == q_mult * x2, "carry-free sync failed")
    y2_sp, y1_sp = divmod(8 * (13 + 100 * 2), 100)
    require(divmod(y1_sp, 13)[1] != 0 and divmod(y2_sp, 2)[1] != 0, "carry spill witness failed")

    p11_const = 19

    def eval_p11(num, den):
        t4 = 9 * pow(num, 4)
        t3 = -90 * pow(num, 3) * den
        t2 = 132 * pow(num, 2) * pow(den, 2)
        t1 = -6 * num * pow(den, 3)
        t0 = p11_const * pow(den, 4)
        return t4 + t3 + t2 + t1 + t0

    require(eval_p11(0, 1) == 19, "Erdos 103 D(11)^2 constant term mismatch")
    require(eval_p11(8, 1) == -797 and eval_p11(9, 1) == 4096, "Erdos 103 D(11)^2 root bracket mismatch")
    for r_num in (-19, -1, 1, 19):
        for r_den in (1, 3, 9):
            require(eval_p11(r_num, r_den) != 0, "Erdos 103 D(11)^2 unexpected rational root")

    a280356_hits = set()
    for x in range(5):
        x4 = pow(x, 4)
        for y in range(7):
            y3 = pow(y, 3)
            for z in range(15):
                z2 = pow(z, 2)
                for k_exp in range(9):
                    val = x4 + y3 + z2 + pow(2, k_exp)
                    if val <= 200:
                        a280356_hits.add(val)
    for n in range(1, 201):
        require(n in a280356_hits, "OEIS A280356 missing small integer")

    def is_prime(m):
        if m < 2:
            return False
        d = 2
        while d * d <= m:
            if divmod(m, d)[1] == 0:
                return False
            d += 1
        return True

    ppl120_unique_exc = 216
    exc_i = []
    for n in range(301):
        ok = False
        x = 0
        while True:
            tri = exact_div(x * (x + 1), 2)
            if tri > n:
                break
            diff = n - tri
            if diff == 0 or is_prime(diff):
                ok = True
                break
            x += 1
        if not ok:
            exc_i.append(n)
    require(exc_i == [ppl120_unique_exc], "PPL 120 part (i) unique exception mismatch")
    for n in range(5, 300, 2):
        ok_odd = False
        x = 1
        while x * (x + 1) < n:
            if is_prime(n - x * (x + 1)):
                ok_odd = True
                break
            x += 1
        require(ok_odd, "PPL 120 part (ii) odd representation failed")

    sun_a44_linear = 357
    b_vals = []
    for n in range(26):
        acc = 0
        for k in range(n + 1):
            acc += binom(n, k) * binom(n + 2 * k, 2 * k) * binom(2 * k, k) * pow(-324, n - k)
        b_vals.append(acc)
    require(b_vals[:4] == [1, -318, 97290, -27916104], "Sun Conj A44 B_n prefix mismatch")
    den25 = pow(2160, 25)
    num25 = 0
    for n in range(26):
        num25 += (sun_a44_linear * n + 103) * binom(2 * n, n) * b_vals[n] * pow(2160, 25 - n)
    scaled_sum, _ = divmod(num25 * 10000, den25)
    require(286100 <= scaled_sum and scaled_sum <= 286900, "Sun Conj A44 90 over pi convergence mismatch")
    return {"ppl120_exc": exc_i[0], "a44_scaled": scaled_sum}


def sq_dist(u, v):
    return sum((u[idx] - v[idx]) * (u[idx] - v[idx]) for idx in range(len(u)))


def eval_fs_rational(a_pts, b_pts, qs):
    s = len(a_pts)
    num = 1
    for q_j in qs:
        num *= q_j
    for i in range(s):
        for k in range(i + 1, s):
            num *= sq_dist(a_pts[i], a_pts[k])
    for j in range(s):
        for k in range(j + 1, s):
            num *= sq_dist(b_pts[j], b_pts[k]) + qs[j] + qs[k]
    den = 1
    for i in range(s):
        for j in range(s):
            den *= sq_dist(a_pts[i], b_pts[j]) + qs[j]
    return num, den


def check_track3_lorentzian():
    for s in range(1, 7):
        apex_num_base = s + 1
        p00 = 4 * s
        p0i = 2 * s
        p_off = apex_num_base
        b_exp = exact_div(s * (s + 1), 2)
        r_num = pow(p00, b_exp) * pow(p_off, b_exp)
        r_den = pow(p0i, s * (s + 1))
        require(r_num * pow(s, b_exp) == r_den * pow(s + 1, b_exp), "Thm 3.1A sharp apex constant mismatch")
        if s == 1:
            require(pow(s + 1, b_exp) == pow(2, s) * pow(s, b_exp), "Thm 3.1A s=1 equality failed")
        else:
            require(pow(s + 1, b_exp) < pow(2, s) * pow(s, b_exp), "Thm 3.1B strict 2^s bound failed")

    point_families = [
        ([(0, 0), (3, 4)], [2, 5]),
        ([(0, 0, 0), (1, 2, 2), (4, 0, 3)], [1, 3, 7]),
        ([(0, 1), (2, 5), (5, 1), (3, 8)], [2, 4, 1, 6]),
    ]
    for pts, qs in point_families:
        s = len(pts)
        num_d, den_d = eval_fs_rational(pts, pts, qs)
        prod_num = 1
        prod_den = 1
        for i in range(s):
            for k in range(i + 1, s):
                d_ik = sq_dist(pts[i], pts[k])
                q_i = qs[i]
                q_k = qs[k]
                coinc_factor_num = d_ik * (d_ik + q_i + q_k)
                coinc_factor_den = (d_ik + q_i) * (d_ik + q_k)
                prod_num *= coinc_factor_num
                prod_den *= coinc_factor_den
        require(num_d * prod_den == den_d * prod_num, "Thm 3.1C coincident factorization mismatch")
        require(0 < prod_num and prod_num < prod_den, "Thm 3.1C coincident strict < 1 failed")

        b0 = (1,) * len(pts[0])
        q_eq = 3
        num_eq, den_eq = eval_fs_rational(pts, [b0] * s, [q_eq] * s)
        b_exp = exact_div(s * (s + 1), 2)
        lhs = num_eq * pow(2, s) * pow(s, b_exp)
        rhs = den_eq * pow(s + 1, b_exp)
        require(lhs <= rhs and num_eq < den_eq, "Thm 3.1B equiradial collapsed bound failed")
    return {"checked_families": len(point_families)}


def farey_l_shape_stats(a, b, i, j):
    c = a * j - b * i
    l_num, r_den = 0, 1
    h_num, s_den = 1, 1
    while True:
        p = l_num + h_num
        q = r_den + s_den
        if p * a < i * q:
            l_num, r_den = p, q
        elif j * q < p * b:
            h_num, s_den = p, q
        else:
            break
    r = r_den
    s = s_den
    cap_a = r * j - l_num * b
    cap_b = h_num * a - s * i
    cap_w = h_num * b - s * j
    cap_z = r * i - l_num * a
    require(cap_a > 0 and cap_b > 0 and cap_w > 0 and cap_z > 0, "non-positive L-shape parameter")
    require(cap_a * cap_b - cap_w * cap_z == c, "L-shape area identity AB - WZ != c")
    f_val = cap_a * a + cap_b * b - min(cap_w * a, cap_z * b) - a - b - c
    genus_qwz_term = q * cap_w * cap_z
    g_val = exact_div(cap_a * a + cap_b * b - genus_qwz_term - a - b - c + 1, 2)
    asym_branch_1 = s * cap_z * (cap_a - cap_w)
    asym_branch_2 = r * cap_w * (cap_b - cap_z)
    asym_val = asym_branch_1 if cap_z * b <= cap_w * a else asym_branch_2
    return c, p, q, r, s, f_val, g_val, asym_val


def check_track3_frobenius_genus():
    checked_gaps = 0
    for b in range(3, 14):
        for a in range(2, b):
            if igcd(a, b) != 1:
                continue
            f0 = a * b - a - b
            g0 = exact_div((a - 1) * (b - 1), 2)
            in_s = [0] * (f0 + 2)
            in_s[0] = 1
            for m in range(1, f0 + 2):
                if (m >= a and in_s[m - a] == 1) or (m >= b and in_s[m - b] == 1):
                    in_s[m] = 1
            require(sum(1 - x for x in in_s) == g0, "2-generator genus mismatch")
            for i in range(1, a):
                for j in range(1, b):
                    if i * b >= j * a:
                        continue
                    c, p, q, r, s, f_thm, g_thm, asym_thm = farey_l_shape_stats(a, b, i, j)
                    require(1 <= c and c <= f0 and in_s[c] == 0, "grid gap bijection failed")
                    in_sc = list(in_s)
                    for m in range(c, f0 + 2):
                        if in_sc[m - c] == 1:
                            in_sc[m] = 1
                    g_true = sum(1 - x for x in in_sc)
                    f_true = -1
                    for m in range(f0, -1, -1):
                        if in_sc[m] == 0:
                            f_true = m
                            break
                    require(f_thm == f_true, "Zhou L-shape Frobenius mismatch")
                    require(g_thm == g_true, "Thm 3.2(1) L-shape genus formula mismatch")
                    require(asym_thm == 2 * g_true - 1 - f_true, "Thm 3.2(2) Nari asymmetry mismatch")
                    is_sym_endpoint = (i * q == p * a) or (j * q == p * b)
                    require((asym_thm == 0) == is_sym_endpoint, "Thm 3.2(2) symmetry criterion mismatch")
                    if r == 1 and s == 1:
                        require(g0 - g_true == i * (b - j), "Thm 3.2(1) R11 genus collapse mismatch")
                    checked_gaps += 1

    a_t1, b_t1 = 31, 47
    f0_t1 = a_t1 * b_t1 - a_t1 - b_t1
    g0_t1 = exact_div((a_t1 - 1) * (b_t1 - 1), 2)
    quarter_hits = 0
    cnt_t1 = 0
    sum_f_dec = 0
    sum_g2_dec = 0
    for i in range(1, a_t1):
        for j in range(1, b_t1):
            if i * b_t1 >= j * a_t1:
                continue
            _, _, _, _, _, f_c, g_c, asym_c = farey_l_shape_stats(a_t1, b_t1, i, j)
            require(asym_c >= 0, "negative Nari asymmetry on (31, 47)")
            f_dec = f0_t1 - f_c
            if 4 * f_dec <= a_t1 * b_t1:
                quarter_hits += 1
            sum_f_dec += f_dec
            sum_g2_dec += 2 * (g0_t1 - g_c)
            cnt_t1 += 1
    zhou_t1_quarter_hits = 346
    require(cnt_t1 == 690 and quarter_hits == zhou_t1_quarter_hits, "Zhou Table 1 (31,47) quarter count mismatch")
    require(0 < sum_g2_dec and sum_g2_dec < sum_f_dec, "mean genus vs Frobenius ordering failed")
    return {"checked_gaps": checked_gaps, "t1_quarter_hits": quarter_hits}


def run_core_checks():
    r1 = check_track1_sierpinski()
    r2 = check_track1_phase_k()
    r3 = check_track1_petrov_potapov()
    r4 = check_track2_shallit_and_bounties()
    r5 = check_track3_lorentzian()
    r6 = check_track3_frobenius_genus()
    return {"t1a": r1, "t1b": r2, "t1c": r3, "t2": r4, "t3a": r5, "t3b": r6}


def run_extended_sierpinski_checks():
    verts5, v2i5, adj5 = build_sierpinski(3, 5)
    tds5 = all_pairs_td(verts5, v2i5, adj5, 3, 5)
    min5 = min(tds5)
    require(min5 == 3588, "S3^5 mu_5 == 3588 mismatch")
    med5 = {verts5[idx] for idx, val in enumerate(tds5) if val == min5}
    exp5 = {
        (i, j, t, t, t)
        for i in range(3)
        for j in range(3)
        for t in range(3)
        if j != i and t != i
    }
    require(len(med5) == 12 and med5 == exp5, "S3^5 12-median set mismatch")
    second5 = min(val for val in tds5 if val > min5)
    require(second5 == 3610, "S3^5 second minimum 3610 mismatch")

    verts44, v2i44, adj44 = build_sierpinski(4, 4)
    tds44 = all_pairs_td(verts44, v2i44, adj44, 4, 4)
    min44 = min(tds44)
    mu44 = 5 * pow(8, 3) - 2 * pow(4, 3) - 2 * phi_detour_rec(4, 3, 7)
    require(min44 == 2320 and min44 == mu44, "S4^4 mu == 2320 mismatch")
    med44 = {verts44[idx] for idx, val in enumerate(tds44) if val == min44}
    exp44 = {(i, j, j, j) for i in range(4) for j in range(4) if i != j}
    require(len(med44) == 12 and med44 == exp44, "S4^4 bridge median collapse mismatch")
    return {"s3_5_mu": min5, "s3_5_second": second5, "s4_4_mu": min44}


def check_source_hygiene(src):
    for ch in src:
        require(ord(ch) < 128, "non-ASCII character found in source")
    for line in src.split(chr(10)):
        require(len(line) <= 200, "line exceeds 200 ASCII characters")
    require(chr(47) not in src, "forbidden forward slash found")
    require(chr(92) not in src, "forbidden backslash found")
    require(("*" + "*") not in src, "forbidden power operator found")
    require(("ass" + "ert") not in src, "forbidden a_s_s_e_r_t token found")
    require(("flo" + "at") not in src, "forbidden f_l_o_a_t token found")
    require(("by" + "tes") not in src, "forbidden b_y_t_e_s token found")
    require(("bit_" + "count") not in src, "forbidden b_i_t_c_o_u_n_t token found")


def run_negative_controls(src):
    mutations = [
        ("M01_s3_mu_lead", "mu_c6" + " = 28", "mu_c6 = 38"),
        ("M02_s3_mu_sub", "mu_c3" + " = 5", "mu_c3 = 15"),
        ("M03_s3_median_cnt", "expected_s3_medians" + " = 12", "expected_s3_medians = 6"),
        ("M04_s3_bridge_tail", "bridge_tail_len" + " = r" + chr(10), "bridge_tail_len = r - 1" + chr(10)),
        ("M05_barycentric_sum", "bary_expected" + " = (k - 1) * (pow(2, n) - 1)", "bary_expected = (k - 1) * pow(2, n)"),
        ("M06_detour_lead", "phi_lead" + " = pow(k, m - 1) * b", "phi_lead = pow(k, m - 1) * (b + 1)"),
        ("M07_sk3_td011", "td3_011_poly" + " = 7 * pow(k, 3) - 11 * pow(k, 2) + 2 * k", "td3_011_poly = 7 * pow(k, 3) - 10 * pow(k, 2) + 2 * k"),
        ("M08_sk3_phase_gap", "phase_gap_poly" + " = (k - 1) * (k - 3)", "phase_gap_poly = (k - 1) * (k - 2)"),
        ("M09_sk3_collapse", "expected_sk_medians" + " = k * (k - 1)", "expected_sk_medians = 2 * k * (k - 1)"),
        ("M10_petrov_beta", "beta_formula" + " = n * (h + 1) - pow_two + 1", "beta_formula = n * (h + 1) - pow_two"),
        ("M11_petrov_gap", "gap_shift" + " = scale_m * (diam_c + 1) + diam_a + 1", "gap_shift = 0"),
        ("M12_shallit_cancel", "rem_cancel_mod" + " = 7", "rem_cancel_mod = 5"),
        ("M13_erdos103_poly", "p11_const" + " = 19", "p11_const = -99"),
        ("M14_ppl120_exc", "ppl120_unique_exc" + " = 216", "ppl120_unique_exc = 217"),
        ("M15_sun_a44_slope", "sun_a44_linear" + " = 357", "sun_a44_linear = 367"),
        ("M16_tang_wang_apex", "apex_num_base" + " = s + 1", "apex_num_base = s"),
        ("M17_tang_wang_coinc", "coinc_factor_num" + " = d_ik * (d_ik + q_i + q_k)", "coinc_factor_num = (d_ik + q_i) * (d_ik + q_k)"),
        ("M18_zhou_genus_qwz", "genus_qwz_term" + " = q * cap_w * cap_z", "genus_qwz_term = 0"),
        ("M19_zhou_nari_asym", "asym_branch_1" + " = s * cap_z * (cap_a - cap_w)", "asym_branch_1 = s * cap_z * (cap_a + cap_w)"),
        ("M20_zhou_t1_hits", "zhou_t1_quarter_hits" + " = 346", "zhou_t1_quarter_hits = 345"),
    ]
    require(len(mutations) >= 18, "fewer than 18 negative controls")
    caught = 0
    for name, anchor, repl in mutations:
        require(src.count(anchor) == 1, "non-unique mutation anchor: " + name)
        mut_src = src.replace(anchor, repl, 1)
        ns = {"__name__": "__mut__", "__file__": __file__}
        exec(compile(mut_src, "<mut:" + name + ">", "exec"), ns)
        survived = False
        try:
            ns["run_core_checks"]()
            survived = True
        except ValueError:
            caught += 1
        if survived:
            raise RuntimeError("physical source mutation survived: " + name)
    return caught


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    with open(__file__, "r", encoding="utf-8") as fh:
        src = fh.read()
    check_source_hygiene(src)
    core = run_core_checks()
    ext = run_extended_sierpinski_checks()
    caught = run_negative_controls(src)
    print("[PASS] Track 1A S_3^n 12-median audit: mu_3=96, mu_4=591, mu_5=" + str(ext["s3_5_mu"]) + " (2nd=" + str(ext["s3_5_second"]) + ")")
    print("[PASS] Track 1B S_k^n phase transition: S_4^3=280, S_5^3=610, S_4^4=" + str(ext["s4_4_mu"]))
    print("[PASS] Track 1.4 Petrov-Potapov 1D Z-realization: trees=" + str(core["t1c"]["tested_trees"]) + ", beta(10)=" + str(core["t1c"]["beta_10"]))
    print("[PASS] Track 2 Shallit #14 + Cash Bounties: PPL120_exc=" + str(core["t2"]["ppl120_exc"]) + ", A44_scaled=" + str(core["t2"]["a44_scaled"]))
    print("[PASS] Track 3A 2612.38194v1 Conj 1.6 Thms 3.1A-3.1C: families=" + str(core["t3a"]["checked_families"]))
    print("[PASS] Track 3B 2612.38981v1 Thm 3.2 Frobenius-Genus: gaps=" + str(core["t3b"]["checked_gaps"]) + ", T1_31_47=" + str(core["t3b"]["t1_quarter_hits"]))
    print("[PASS] MUT physical source-mutation negative controls caught: " + str(caught) + " of 20")
    print("ALL_SIERPINSKI_COLD_AUDIT_CHECKS_PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
