import sys


def require(cond, msg):
    if not cond:
        raise ValueError(msg)


def igcd(a, b):
    if a < 0:
        a = -a
    if b < 0:
        b = -b
    while b != 0:
        _, rem = divmod(a, b)
        a = b
        b = rem
    return a


def ilcm(a, b):
    g = igcd(a, b)
    q, _ = divmod(a, g)
    return q * b


def ipow(base, exp):
    res = 1
    for _ in range(exp):
        res = res * base
    return res


def iceil_div(num, den):
    q, _ = divmod(num + den - 1, den)
    return q


def popcount(x):
    c = 0
    while x > 0:
        x = x & (x - 1)
        c = c + 1
    return c


def binom(n, k):
    if k < 0 or k > n:
        return 0
    if k == 0 or k == n:
        return 1
    num = 1
    for i in range(k):
        num = num * (n - i)
        num, rem = divmod(num, i + 1)
        require(rem == 0, "binom remainder nonzero")
    return num


def all_divisors_ge2(nums):
    divs = set()
    for x in nums:
        d = 2
        while d * d <= x:
            q, rem = divmod(x, d)
            if rem == 0:
                divs.add(d)
                if q >= 2:
                    divs.add(q)
            d = d + 1
        if x >= 2:
            divs.add(x)
    return sorted(divs)


def is_prime(q):
    if q < 2:
        return False
    d = 2
    while d * d <= q:
        _, rem = divmod(q, d)
        if rem == 0:
            return False
        d = d + 1
    return True


def is_prime_power(q):
    if q < 2:
        return False
    d = 2
    p = 0
    while d * d <= q:
        _, rem = divmod(q, d)
        if rem == 0:
            p = d
            break
        d = d + 1
    if p == 0:
        return True
    cur = q
    while cur > 1:
        cur, rem = divmod(cur, p)
        if rem != 0:
            return False
    return True


def build_gcd_graph(multiset_pairs, q):
    verts = []
    weights = []
    for d, c in multiset_pairs:
        _, rem = divmod(d, q)
        if rem == 0:
            verts.append(d)
            weights.append(iceil_div(q * c, d))
    n = len(verts)
    adj_masks = [0] * n
    for i in range(n):
        for j in range(i + 1, n):
            if igcd(verts[i], verts[j]) == q:
                adj_masks[i] = adj_masks[i] | (1 << j)
                adj_masks[j] = adj_masks[j] | (1 << i)
    return n, adj_masks, weights


def max_weighted_clique(n, adj_masks, weights):
    best = 0
    for mask in range(1, 1 << n):
        ok = True
        w_sum = 0
        for i in range(n):
            if (mask & (1 << i)) != 0:
                rest = mask ^ (1 << i)
                if (adj_masks[i] & rest) != rest:
                    ok = False
                    break
                w_sum = w_sum + weights[i]
        if ok and w_sum > best:
            best = w_sum
    return best


def gen_k_masks(num_colors, k, start_bit, cur_mask, avail_mask, out):
    if k == 0:
        out.append(cur_mask)
        return
    for b in range(start_bit, num_colors - k + 1):
        bit = 1 << b
        if (avail_mask & bit) != 0:
            gen_k_masks(num_colors, k - 1, b + 1, cur_mask | bit, avail_mask, out)


def can_multicolor(n, adj_masks, weights, num_colors):
    for w in weights:
        if w <= 0 or w > num_colors:
            return False
    if n <= 1:
        return True
    has_edge = False
    for m in adj_masks:
        if m != 0:
            has_edge = True
    if not has_edge:
        return True
    total_w = 0
    for w in weights:
        total_w = total_w + w
    if num_colors > total_w:
        return True
    order = sorted(range(n), key=lambda idx: (-weights[idx], -popcount(adj_masks[idx])))
    assigned = [0] * n
    full_colors = (1 << num_colors) - 1

    def dfs(pos):
        if pos == n:
            return True
        v = order[pos]
        used_colors = 0
        for prev_pos in range(pos):
            u = order[prev_pos]
            if (adj_masks[v] & (1 << u)) != 0:
                used_colors = used_colors | assigned[u]
        candidates = []
        gen_k_masks(num_colors, weights[v], 0, 0, full_colors, candidates)
        for mask in candidates:
            if (used_colors & mask) == 0:
                if pos == 0 and mask != (1 << weights[v]) - 1:
                    continue
                assigned[v] = mask
                if dfs(pos + 1):
                    return True
                assigned[v] = 0
        return False

    return dfs(0)


def check_schnabel_ladder():
    m_wheel = [(9, 1), (30, 1), (78, 1), (105, 1), (231, 1), (429, 1)]
    for q in all_divisors_ge2([d for d, _ in m_wheel]):
        if is_prime(q):
            n, adj, w = build_gcd_graph(m_wheel, q)
            require(max_weighted_clique(n, adj, w) <= q, "M_wheel prime clique")
            if q == 3:
                require(not can_multicolor(n, adj, w, 3), "M_wheel q=3 must fail")
                require(can_multicolor(n, adj, w, 4), "M_wheel q=3 chi=4")
            else:
                require(can_multicolor(n, adj, w, q), "M_wheel other primes pass")

    m5_prime = [(12, 1), (20, 1), (28, 1), (44, 1), (52, 1)]
    for q in all_divisors_ge2([d for d, _ in m5_prime]):
        n, adj, w = build_gcd_graph(m5_prime, q)
        if is_prime(q):
            require(can_multicolor(n, adj, w, q), "M5_prime passes all primes")
        if q == 4:
            require(max_weighted_clique(n, adj, w) == 5, "M5_prime q=4 clique 5")
            require(not can_multicolor(n, adj, w, 4), "M5_prime q=4 fails")

    m7_comp = [(30, 1), (42, 1), (66, 1), (78, 1), (102, 1), (114, 1), (138, 1)]
    for q in all_divisors_ge2([d for d, _ in m7_comp]):
        n, adj, w = build_gcd_graph(m7_comp, q)
        if is_prime_power(q):
            require(can_multicolor(n, adj, w, q), "M7_comp passes prime powers")
        if q == 6:
            require(max_weighted_clique(n, adj, w) == 7, "M7_comp q=6 clique 7")
            require(not can_multicolor(n, adj, w, 6), "M7_comp q=6 fails")

    m9_star = [
        (30, 1), (42, 1), (66, 1), (78, 1),
        (2346, 1), (3306, 1), (4278, 1), (2958, 1), (3534, 1),
    ]
    for q in all_divisors_ge2([d for d, _ in m9_star]):
        n, adj, w = build_gcd_graph(m9_star, q)
        require(max_weighted_clique(n, adj, w) <= q, "M9_star passes all cliques")
        if is_prime_power(q):
            require(can_multicolor(n, adj, w, q), "M9_star passes prime powers")
        if q == 6:
            require(max_weighted_clique(n, adj, w) == 6, "M9_star q=6 omega=6")
            require(not can_multicolor(n, adj, w, 6), "M9_star q=6 fails 6-color")
            require(can_multicolor(n, adj, w, 7), "M9_star q=6 chi=7")
    return 4


def prog_mask(rem, mod_d, period):
    m = 0
    x = rem
    while x < period:
        m = m | (1 << x)
        x = x + mod_d
    return m


def is_z_harmonic_escape(multiset_pairs):
    c_map = {6: 0, 10: 0, 15: 0}
    for d, c in multiset_pairs:
        c_map[d] = c
    c6, c10, c15 = c_map[6], c_map[10], c_map[15]
    m6 = [prog_mask(a, 6, 30) for a in range(6)]
    m10 = [prog_mask(a, 10, 30) for a in range(10)]
    m15 = [prog_mask(a, 15, 30) for a in range(15)]
    masks_6 = []
    gen_k_masks(6, c6, 0, 0, 63, masks_6)
    for sel6 in masks_6:
        if (sel6 & 1) == 0 and c6 > 0:
            continue
        u6 = 0
        for i in range(6):
            if (sel6 & (1 << i)) != 0:
                u6 = u6 | m6[i]
        valid_10 = [m for m in m10 if (u6 & m) == 0]
        if len(valid_10) < c10:
            continue
        masks_10 = []
        gen_k_masks(len(valid_10), c10, 0, 0, (1 << len(valid_10)) - 1, masks_10)
        for sel10 in masks_10:
            union_6_10 = u6
            for j in range(len(valid_10)):
                if (sel10 & (1 << j)) != 0:
                    union_6_10 = union_6_10 | valid_10[j]
            avail_15 = 0
            for m15_val in m15:
                if (union_6_10 & m15_val) == 0:
                    avail_15 = avail_15 + 1
            if avail_15 >= c15:
                return True
    return False


def is_z_harmonic_lifted_235(elems):
    grp_a = [d for d in elems if divmod(d, 6)[1] == 0]
    grp_b = [d for d in elems if divmod(d, 10)[1] == 0]
    grp_c = [d for d in elems if divmod(d, 15)[1] == 0]
    require(len(grp_a) + len(grp_b) + len(grp_c) == len(elems), "partition mismatch")
    masks_a = []
    gen_k_masks(6, len(grp_a), 0, 0, 63, masks_a)
    for sa in masks_a:
        if len(grp_a) > 0 and (sa & 1) == 0:
            continue
        res_a = [i for i in range(6) if (sa & (1 << i)) != 0]
        used_2 = set(divmod(x, 2)[1] for x in res_a)
        used_3 = set(divmod(x, 3)[1] for x in res_a)
        pool_b = [y for y in range(10) if divmod(y, 2)[1] not in used_2]
        if len(pool_b) < len(grp_b):
            continue
        masks_b = []
        gen_k_masks(len(pool_b), len(grp_b), 0, 0, (1 << len(pool_b)) - 1, masks_b)
        for sb in masks_b:
            res_b = [pool_b[j] for j in range(len(pool_b)) if (sb & (1 << j)) != 0]
            used_5 = set(divmod(y, 5)[1] for y in res_b)
            pool_c = [
                z for z in range(15)
                if divmod(z, 3)[1] not in used_3 and divmod(z, 5)[1] not in used_5
            ]
            if len(pool_c) >= len(grp_c):
                res_c = pool_c[:len(grp_c)]
                assign = []
                for idx, d in enumerate(grp_a):
                    assign.append((d, res_a[idx]))
                for idx, d in enumerate(grp_b):
                    assign.append((d, res_b[idx]))
                for idx, d in enumerate(grp_c):
                    assign.append((d, res_c[idx]))
                for i in range(len(assign)):
                    for j in range(i + 1, len(assign)):
                        g = igcd(assign[i][0], assign[j][0])
                        diff = abs(assign[i][1] - assign[j][1])
                        require(divmod(diff, g)[1] != 0, "witness collision")
                return True
    return False


def check_schnabel_escape():
    m_escape = [(6, 2), (10, 3), (15, 3)]
    for q in range(2, 16):
        n, adj, w = build_gcd_graph(m_escape, q)
        require(can_multicolor(n, adj, w, q), "M_escape passes all q>=2")
    require(not is_z_harmonic_escape(m_escape), "M_escape must fail Z-harmonic")
    require(is_z_harmonic_escape([(6, 1), (10, 3), (15, 3)]), "M_escape min-6")
    require(is_z_harmonic_escape([(6, 2), (10, 2), (15, 3)]), "M_escape min-10")
    require(is_z_harmonic_escape([(6, 2), (10, 3), (15, 2)]), "M_escape min-15")

    elems_set = [6, 10, 15, 42, 110, 130, 255, 285]
    m_escape_set = [(d, 1) for d in elems_set]
    lcm_all = 1
    for d in elems_set:
        lcm_all = ilcm(lcm_all, d)
    num_sum = 0
    for d in elems_set:
        q_part, rem_part = divmod(lcm_all, d)
        require(rem_part == 0, "lcm division")
        num_sum = num_sum + q_part
    require(5 * num_sum < 2 * lcm_all, "M_escape_set density < 0.4")
    for i in range(len(elems_set)):
        for j in range(i + 1, len(elems_set)):
            require(igcd(elems_set[i], elems_set[j]) >= 2, "pairwise gcd >= 2")
    for q in all_divisors_ge2(elems_set):
        n, adj, w = build_gcd_graph(m_escape_set, q)
        cap = q if q < 3 else 3
        require(can_multicolor(n, adj, w, cap), "M_escape_set chi <= min(3,q)")
    require(not is_z_harmonic_lifted_235(elems_set), "M_escape_set not Z-harmonic")
    for drop_idx in range(len(elems_set)):
        sub = elems_set[:drop_idx] + elems_set[drop_idx + 1:]
        require(is_z_harmonic_lifted_235(sub), "M_escape_set 7-subset Z-harmonic")
    return len(elems_set)


def decode_tuple(idx, k, n):
    digits = [0] * n
    cur = idx
    for pos in range(n - 1, -1, -1):
        cur, rem = divmod(cur, k)
        digits[pos] = rem
    return tuple(digits)


def encode_tuple(digits, k):
    val = 0
    for d in digits:
        val = val * k + d
    return val


def sierpinski_bfs_totals(k, n):
    total_v = ipow(k, n)
    adj = [[] for _ in range(total_v)]
    tuples_list = [decode_tuple(idx, k, n) for idx in range(total_v)]
    for idx in range(total_v):
        digs = tuples_list[idx]
        last_c = digs[n - 1]
        for c in range(k):
            if c != last_c:
                nb = digs[:n - 1] + (c,)
                adj[idx].append(encode_tuple(nb, k))
        h = n - 2
        while h >= 0 and digs[h] == last_c:
            h = h - 1
        if h >= 0:
            b = digs[h]
            tail_len = n - 1 - h
            nb_bridge = digs[:h] + (last_c,) + (b,) * tail_len
            adj[idx].append(encode_tuple(nb_bridge, k))
    totals = {}
    for src_idx in range(total_v):
        dist = [-1] * total_v
        dist[src_idx] = 0
        queue = [src_idx]
        head = 0
        d_sum = 0
        while head < len(queue):
            u = queue[head]
            head = head + 1
            du = dist[u]
            d_sum = d_sum + du
            for nxt in adj[u]:
                if dist[nxt] < 0:
                    dist[nxt] = du + 1
                    queue.append(nxt)
        require(len(queue) == total_v, "Sierpinski graph disconnected")
        totals[tuples_list[src_idx]] = d_sum
    return totals


def phi_universal(a):
    if a <= 1:
        return 0
    r = 1
    while ipow(2, r) < a:
        r = r + 1
    half = ipow(2, r - 1)
    full = ipow(2, r)
    return ipow(3, r - 1) * (a - half) + phi_universal(full - a) + phi_universal(a - half)


def barycentric_coords(digits, k, n):
    coords = [0] * k
    for pos in range(n):
        coords[digits[pos]] = coords[digits[pos]] + ipow(2, n - 1 - pos)
    return coords


def check_sierpinski_median(include_heavy=False):
    cases = [(3, 1), (3, 2), (3, 3), (3, 4), (4, 2), (4, 3), (5, 2), (5, 3)]
    if include_heavy:
        cases = cases + [(3, 5), (4, 4)]
    checked_vertices = 0
    for k, n in cases:
        totals = sierpinski_bfs_totals(k, n)
        checked_vertices = checked_vertices + len(totals)
        min_d = min(totals.values())
        med_set = set(t for t, val in totals.items() if val == min_d)
        if k == 3:
            mu_num = 28 * ipow(6, n - 1) - 5 * ipow(3, n - 1) - 3
            mu_q, mu_rem = divmod(mu_num, 10)
            require(mu_rem == 0 and min_d == mu_q, "S3 exact mu_n mismatch")
            l_n = ipow(2, n) - 1
            ext_3 = set((i,) * n for i in range(3))
            a_3 = set((i,) + (j,) * (n - 1) for i in range(3) for j in range(3) if i != j)
            b_3 = set(
                (i, j) + (m_s,) * (n - 2)
                for i in range(3) for j in range(3) for m_s in range(3)
                if len(set((i, j, m_s))) == 3
            )
            eq_expected = ext_3 | a_3 | b_3
            for digs, val in totals.items():
                coords = barycentric_coords(digs, 3, n)
                max_c = max(coords)
                delta_v = val - min_d
                lb_v = phi_universal(2 * max_c - l_n)
                require(delta_v >= lb_v, "S3 barycentric bound failed")
                if n >= 3:
                    require((delta_v == lb_v) == (digs in eq_expected), "S3 equality set")
        if n >= 2:
            a_set = set((i,) + (j,) * (n - 1) for i in range(k) for j in range(k) if i != j)
            b_set = set(
                (i, j) + (m_s,) * (n - 2)
                for i in range(k) for j in range(k) for m_s in range(k)
                if len(set((i, j, m_s))) == 3
            )
            if k == 3 and n >= 3:
                expected_med = a_set | b_set
                require(len(med_set) == 12, "BCHL 12-median count")
            else:
                expected_med = a_set
                require(len(med_set) == k * (k - 1), "k>=4 collapse count")
            require(med_set == expected_med, "Sierpinski median set mismatch")
        if k >= 4 and n == 3:
            gap = totals[(0, 1, 2)] - totals[(0, 1, 1)]
            require(gap == (k - 1) * (k - 3), "k>=4 n=3 phase transition gap")
        if k == 4 and n == 4:
            require(totals[(0, 1, 2, 2)] - totals[(0, 1, 1, 1)] == 42, "S4_4 gap 42")
    return checked_vertices


def ceil_log2(n):
    m = 0
    while ipow(2, m) < n:
        m = m + 1
    return m


def beta_pp(n):
    m_log = ceil_log2(n)
    return n * (m_log + 1) - ipow(2, m_log) + 1


def tree_leaf_stats(node_id, node_children, depth):
    ch = node_children[node_id]
    if ch is None:
        return depth, depth, depth
    s1, mn1, mx1 = tree_leaf_stats(ch[0], node_children, depth + 1)
    s2, mn2, mx2 = tree_leaf_stats(ch[1], node_children, depth + 1)
    mn = mn1 if mn1 < mn2 else mn2
    mx = mx1 if mx1 > mx2 else mx2
    return s1 + s2, mn, mx


def build_1d_extremal(n):
    if n == 1:
        return [0]
    p, rem = divmod(n, 2)
    q = p + rem
    part_a = build_1d_extremal(p)
    part_c = build_1d_extremal(q)
    max_a = max(part_a)
    scale_k = max_a + 1
    scaled_c = [scale_k * c for c in part_c]
    max_sc = max(scaled_c)
    shift_m = 2 * (max_a + max_sc) + 1
    return part_a + [shift_m + sc for sc in scaled_c]


def count_1d_balls_distinct(pts):
    n = len(pts)
    dists = set()
    for i in range(n):
        for j in range(i + 1, n):
            d = abs(pts[i] - pts[j])
            require(d > 0 and d not in dists, "1D pairwise distances collide")
            dists.add(d)
    balls = set()
    for i in range(n):
        for j in range(n):
            rad = abs(pts[i] - pts[j])
            b_mask = 0
            for idx in range(n):
                if abs(pts[i] - pts[idx]) <= rad:
                    b_mask = b_mask | (1 << idx)
            balls.add(b_mask)
    return len(balls)


def check_petrov_potapov_balls():
    trees_by_n = {1: [0]}
    node_children = {0: None}
    pair_to_id = {}
    next_id = 1
    expected_ext = {2: 1, 3: 1, 4: 1, 5: 1, 6: 2, 7: 1, 8: 1, 9: 1, 10: 3, 11: 3}
    total_trees = 0
    for n in range(2, 12):
        cur_list = []
        half_n, _ = divmod(n, 2)
        for left_n in range(1, half_n + 1):
            right_n = n - left_n
            for t1 in trees_by_n[left_n]:
                for t2 in trees_by_n[right_n]:
                    if left_n == right_n and t1 > t2:
                        continue
                    pair = (t1, t2)
                    if pair not in pair_to_id:
                        pair_to_id[pair] = next_id
                        node_children[next_id] = pair
                        next_id = next_id + 1
                    cur_list.append(pair_to_id[pair])
        trees_by_n[n] = cur_list
        total_trees = total_trees + len(cur_list)
        target_b = beta_pp(n)
        min_balls = -1
        ext_cnt = 0
        for tid in cur_list:
            sackin, min_d, max_d = tree_leaf_stats(tid, node_children, 0)
            b_val = sackin + 1
            if min_balls < 0 or b_val < min_balls:
                min_balls = b_val
            balanced = False
            if max_d - min_d <= 1:
                balanced = True
            require((b_val == target_b) == balanced, "Sackin equality iff balanced")
            if balanced:
                ext_cnt = ext_cnt + 1
        require(min_balls == target_b, "min Sackin mismatch")
        require(ext_cnt == expected_ext[n], "extremal tree isomorphism count")
        if n >= 4:
            kp_num, _ = divmod(n * (n + 1), 2)
            require(target_b < kp_num, "Keller-Petrov refuted for n>=4")

    require(count_1d_balls_distinct([0, 1, 4, 6]) == beta_pp(4), "Golomb 4 balls=9")
    require(count_1d_balls_distinct([0, 1, 10, 12, 15]) == beta_pp(5), "1D n=5 balls=13")
    for n in range(1, 11):
        pts = build_1d_extremal(n)
        require(count_1d_balls_distinct(pts) == beta_pp(n), "1D extremal beta(n)")
    return total_trees


def exact_real_degree(table, m):
    coeffs = list(table)
    for bit in range(m):
        step = 1 << bit
        for mask in range(1 << m):
            if (mask & step) != 0:
                coeffs[mask] = coeffs[mask] - coeffs[mask ^ step]
    max_deg = 0
    for mask in range(1 << m):
        if coeffs[mask] != 0:
            d = popcount(mask)
            if d > max_deg:
                max_deg = d
    return max_deg


def max_sensitivity(table, m):
    best = 0
    for mask in range(1 << m):
        s_here = 0
        val = table[mask]
        for bit in range(m):
            if table[mask ^ (1 << bit)] != val:
                s_here = s_here + 1
        if s_here > best:
            best = s_here
    return best


def eval_h3(u, v, w):
    return u + v + w - u * v - u * w - v * w


def check_source20_deg4():
    s11 = [0, 1, 2, 5, 8, 11]
    w11 = [-567, 1782, -1540, 462, -165, 28]
    for pwr in range(5):
        mom = 0
        for idx in range(6):
            mom = mom + w11[idx] * ipow(s11[idx], pwr)
        require(mom == 0, "Farkas S11 moment nonzero")
    deficit = 1782 - (1540 + 165)
    require(deficit == 77, "Farkas s=11 deficit 77")

    expected_n10 = [0, 10, 45, 70, 35, 0, 35, 70, 45, 10, 0]
    for k in range(11):
        num_k = k * (k - 5) * (k - 5) * (10 - k)
        require(0 <= num_k <= 144, "Q_4_10 range")
        if k == 1:
            require(num_k == 144, "Q_4_10(1) == 1")
        nk_val, nk_rem = divmod(num_k * binom(10, k), 144)
        require(nk_rem == 0 and nk_val == expected_n10[k], "Q_4_10 integer profile")

    t8 = [0, 3, 6, 7, 8]
    t8_vals = [144, 0, 144, 144, 0]
    for idx in range(5):
        m = t8[idx]
        r_num = (m + 2) * (m - 3) * (m - 3) * (8 - m)
        require(r_num == t8_vals[idx], "co-restriction interpolation mismatch")
    r1_num = (1 + 2) * (1 - 3) * (1 - 3) * (8 - 1)
    _, rem_codeg = divmod(binom(8, 1) * r1_num, 144)
    require(rem_codeg == 96, "s=10 killed by 14_div_3 non-integer codegree")

    rp2_tris = [
        (0, 1, 5), (1, 2, 5), (2, 3, 5), (3, 4, 5), (4, 0, 5),
        (0, 1, 3), (1, 2, 4), (2, 3, 0), (3, 4, 1), (4, 0, 2),
    ]
    k6_table = []
    for mask in range(64):
        bits = [(mask >> i) & 1 for i in range(6)]
        s1 = sum(bits)
        s2 = 0
        for i in range(6):
            for j in range(i + 1, 6):
                s2 = s2 + bits[i] * bits[j]
        s3 = 0
        for a, b, c in rp2_tris:
            s3 = s3 + bits[a] * bits[b] * bits[c]
        val = s1 - s2 + s3
        require(val in (0, 1), "K6 Boolean check")
        k6_table.append(val)
    require(exact_real_degree(k6_table, 6) == 3, "K6 deg=3")
    require(max_sensitivity(k6_table, 6) == 6, "K6 s=6")

    g9_table = []
    w_counts = [0] * 10
    for mask in range(512):
        b = [(mask >> i) & 1 for i in range(9)]
        y0 = eval_h3(b[0], b[1], b[2])
        y1 = eval_h3(b[3], b[4], b[5])
        y2 = eval_h3(b[6], b[7], b[8])
        val = eval_h3(y0, y1, y2)
        require(val in (0, 1), "G9 Boolean check")
        g9_table.append(val)
        if val == 1:
            w_counts[popcount(mask)] = w_counts[popcount(mask)] + 1
    require(exact_real_degree(g9_table, 9) == 4, "G9 deg=4")
    require(max_sensitivity(g9_table, 9) == 9, "G9 s=9 exact optimum")
    require(w_counts == [0, 9, 36, 54, 45, 45, 54, 36, 9, 0], "G9 weight profile")
    return 9


def pisano_info(q):
    seq = []
    _, f1 = divmod(1, q)
    _, f2 = divmod(1, q)
    while True:
        seq.append(f1)
        _, nxt = divmod(f1 + f2, q)
        f1 = f2
        f2 = nxt
        if f1 == 1 and f2 == 1 and len(seq) >= 1:
            break
    period = len(seq)
    full_len = ilcm(period, 3)
    evens = set()
    odds = set()
    for idx_0 in range(full_len):
        k_idx = idx_0 + 1
        _, r_seq = divmod(idx_0, period)
        val = seq[r_seq]
        _, rem3 = divmod(k_idx, 3)
        if rem3 == 0:
            evens.add(val)
        else:
            odds.add(val)
    s_eo = set()
    for e_val in evens:
        for o_val in odds:
            s_eo.add(divmod(e_val + o_val, q)[1])
    s_oo = set()
    for o1 in odds:
        for o2 in odds:
            s_oo.add(divmod(o1 + o2, q)[1])
    return period, s_eo, s_oo


def check_ppl072_pisano():
    limit = 1200
    is_p = [True] * (limit + 1)
    is_p[0] = False
    is_p[1] = False
    p = 2
    while p * p <= limit:
        if is_p[p]:
            for mult in range(p * p, limit + 1, p):
                is_p[mult] = False
        p = p + 1
    is_p[2] = False

    fibs = []
    f_prev, f_cur = 1, 1
    idx = 1
    while f_prev <= limit:
        fibs.append((idx, f_prev))
        f_prev, f_cur = f_cur, f_prev + f_cur
        idx = idx + 1

    valid_sums = set()
    for idx_a, fa in fibs:
        _, rem3_a = divmod(idx_a, 3)
        for idx_b, fb in fibs:
            if fa + fb > limit:
                break
            _, rem3_b = divmod(idx_b, 3)
            if rem3_a != 0 or rem3_b != 0:
                valid_sums.add(fa + fb)
    sorted_sums = sorted(valid_sums)
    for n in range(5, limit + 1):
        ok = False
        for s_val in sorted_sums:
            if s_val >= n:
                break
            if is_p[n - s_val]:
                ok = True
                break
        require(ok, f"PPL 072 failed at {n}")

    expected_periods = {3: 8, 5: 20, 7: 16, 11: 10, 13: 28, 17: 36}
    for q, exp_per in expected_periods.items():
        per, s_eo, s_oo = pisano_info(q)
        require(per == exp_per, "Pisano period mismatch")
        require(len(s_eo) >= 3 and len(s_oo) >= 3, "Pisano local non-obstruction")
    return limit


def check_jsp000033_local():
    expected_survivors = {5: 4, 7: 5, 13: 20, 17: 29}
    prod_surv = 1
    for p, exp_cnt in expected_survivors.items():
        sq_set = set(divmod(x * x, p)[1] for x in range(p))
        cnt = 0
        for u in range(p):
            u1 = 1 - u
            for v in range(p):
                v1 = 1 - v
                d1_mod = divmod(u * u + v * v, p)[1]
                d2_mod = divmod(u1 * u1 + v * v, p)[1]
                d3_mod = divmod(u1 * u1 + v1 * v1, p)[1]
                d4_mod = divmod(u * u + v1 * v1, p)[1]
                if (
                    d1_mod in sq_set
                    and d2_mod in sq_set
                    and d3_mod in sq_set
                    and d4_mod in sq_set
                ):
                    cnt = cnt + 1
        require(cnt == exp_cnt, f"JSP-000033 mod {p} survivor mismatch")
        prod_surv = prod_surv * cnt
    require(prod_surv == 11600, "joint survivor numerator 11600")
    return prod_surv


def bareiss_det(mat):
    n = len(mat)
    a = [list(row) for row in mat]
    sign = 1
    prev_piv = 1
    for k in range(n - 1):
        if a[k][k] == 0:
            found = -1
            for r in range(k + 1, n):
                if a[r][k] != 0:
                    found = r
                    break
            if found < 0:
                return 0
            a[k], a[found] = a[found], a[k]
            sign = -sign
        piv = a[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                num = piv * a[i][j] - a[i][k] * a[k][j]
                q_val, rem = divmod(num, prev_piv)
                require(rem == 0, "Bareiss non-exact division")
                a[i][j] = q_val
        prev_piv = piv
    return sign * a[n - 1][n - 1]


def check_ppl036_hankel():
    morph = {1: (1, 2), 2: (2, 3), 3: (1, 4), 4: (3, 2)}
    w = [1]
    while len(w) < 64:
        nxt = []
        for sym in w:
            p0, p1 = morph[sym]
            nxt.append(p0)
            nxt.append(p1)
        w = nxt
    for k in range(32):
        pair_sum = w[2 * k] + w[2 * k + 1]
        exp_sum = 3 if w[k] == 1 else 5
        require(pair_sum == exp_sum, "Shallit #9 pair-sum identity")
        par_pair = (divmod(w[2 * k], 2)[1], divmod(w[2 * k + 1], 2)[1])
        exp_par = (0, 1) if w[k] == 2 else (1, 0)
        require(par_pair == exp_par, "Shallit #9 mod-2 indicator")

    dets = []
    for n in range(1, 13):
        mat = [[w[i + j] for j in range(n)] for i in range(n)]
        hn = bareiss_det(mat)
        require(hn != 0, f"Shallit #9 H_{n} vanished")
        dets.append(hn)
    require(dets[:6] == [1, -2, 3, 2, -3, -110], "Shallit #9 H1..H6 exact values")
    return dets[5]


def run_all_checks():
    c1 = check_schnabel_ladder()
    c2 = check_schnabel_escape()
    c3 = check_sierpinski_median(include_heavy=False)
    c4 = check_petrov_potapov_balls()
    c5 = check_source20_deg4()
    c6 = check_ppl072_pisano()
    c7 = check_jsp000033_local()
    c8 = check_ppl036_hankel()
    return (c1, c2, c3, c4, c5, c6, c7, c8)


def run_mut_mutations():
    with open(__file__, "r", encoding="utf-8") as fh:
        src = fh.read()
    for ch in src:
        code = ord(ch)
        require(code in (10, 13) or (32 <= code <= 126), "non-ASCII character")
        require(code != 47, "forbidden slash character")
    for line in src.splitlines():
        require(len(line) <= 200, "line exceeds 200 bytes")

    mutations = [
        ("if igcd(verts[i], verts[j]) " + "== q:", "if igcd(verts[i], verts[j]) >= q:"),
        ("q, _ = divmod(num + den " + "- 1, den)", "q, _ = divmod(num, den)"),
        ("if (used_colors " + "& mask) == 0:", "if (used_colors & mask) >= 0:"),
        ("m_escape = [(6, 2), (10, 3), " + "(15, 3)]", "m_escape = [(6, 2), (10, 3), (15, 2)]"),
        ("if (union_6_10 " + "& m15_val) == 0:", "if (union_6_10 & m15_val) != 0:"),
        (
            "28 * ipow(6, n - 1) " + "- 5 * ipow(3, n - 1) - 3",
            "28 * ipow(6, n - 1) + 5 * ipow(3, n - 1) - 3",
        ),
        (
            "lb_v = phi_universal(2 * max_c " + "- l_n)",
            "lb_v = phi_universal(2 * max_c - l_n + 2)",
        ),
        (
            "ipow(3, r - 1) * (a - half) + phi_universal(full - a) " + "+ phi_universal(a - half)",
            "ipow(3, r - 1) * (a - half) + phi_universal(full - a)",
        ),
        ("if k == 3 " + "and n >= 3:", "if k >= 3 and n >= 3:"),
        (
            "return n * (m_log + 1) " + "- ipow(2, m_log) + 1",
            "return n * m_log - ipow(2, m_log) + 1",
        ),
        ("if max_d - min_d " + "<= 1:", "if max_d - min_d == 0:"),
        ("scale_k = max_a " + "+ 1", "scale_k = max_a"),
        (
            "num_k = k * (k - 5) * (k - 5) " + "* (10 - k)",
            "num_k = k * (k - 5) * (k - 4) * (10 - k)",
        ),
        (
            "r_num = (m + 2) * (m - 3) * (m - 3) " + "* (8 - m)",
            "r_num = (m + 2) * (m - 3) * (m - 4) * (8 - m)",
        ),
        (
            "return u + v + w " + "- u * v - u * w - v * w",
            "return u + v + w - u * v - u * w",
        ),
        ("if rem3_a != 0 " + "or rem3_b != 0:", "if rem3_a == 0 and rem3_b == 0:"),
        (
            "d3_mod = divmod(u1 * u1 + v1 * v1, " + "p)[1]",
            "d3_mod = divmod(u * u + v1 * v1, p)[1]",
        ),
        (
            "num = piv * a[i][j] " + "- a[i][k] * a[k][j]",
            "num = piv * a[i][j] + a[i][k] * a[k][j]",
        ),
    ]
    require(len(mutations) >= 16, "insufficient physical mutations")
    killed = 0
    for idx, (anchor, repl) in enumerate(mutations):
        cnt = src.count(anchor)
        require(cnt == 1, f"anchor {idx} count {cnt}")
        mut_src = src.replace(anchor, repl, 1)
        ns = {"__name__": "mut_runner", "__file__": __file__}
        exec(compile(mut_src, "mut_case", "exec"), ns)
        caught = False
        try:
            ns["run_all_checks"]()
        except ValueError:
            caught = True
        require(caught, f"mutation {idx} survived")
        killed = killed + 1
    return killed


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    sys.stderr.reconfigure(encoding="utf-8")
    res = run_all_checks()
    sierp_heavy_v = check_sierpinski_median(include_heavy=True)
    killed = run_mut_mutations()
    print(f"SIERPINSKI_PRIMARY_PASS suites=8 ladder={res[0]} escape_set={res[1]}")
    print(f"SIERPINSKI_BCHL2022_CLOSED vertices={sierp_heavy_v} balls_trees={res[3]}")
    print(f"SOURCE20_DEG4_MAX_S={res[4]} PPL072_N={res[5]} JSP33_SURV={res[6]} H6={res[7]}")
    print(f"MUT_PHYSICAL_MUTATIONS_KILLED={killed}")


if __name__ == "__main__":
    main()
