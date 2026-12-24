import hashlib
import os
import subprocess
import sys
import tempfile


def check(cond, label):
    if not cond:
        sys.exit(31)


def ipow(base, exp):
    res = 1
    b_cur = base
    e_cur = exp
    while e_cur > 0:
        q_e, r_e = divmod(e_cur, 2)
        if r_e == 1:
            res = res * b_cur
        b_cur = b_cur * b_cur
        e_cur = q_e
    return res


def gcd_int(a, b):
    x = a if a >= 0 else -a
    y = b if b >= 0 else -b
    while y != 0:
        x, y = y, divmod(x, y)[1]
    return x


def lcm_int(a, b):
    if a == 0 or b == 0:
        return 0
    return divmod(a, gcd_int(a, b))[0] * b


def is_prime_int(n):
    if n < 2:
        return False
    if n == 2 or n == 3:
        return True
    if divmod(n, 2)[1] == 0:
        return False
    d = 3
    while d * d <= n:
        if divmod(n, d)[1] == 0:
            return False
        d = d + 2
    return True


def trim_poly(p):
    out = list(p)
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def all_perms(items):
    if len(items) <= 1:
        return [list(items)]
    out = []
    for idx, elem in enumerate(items):
        rest = items[:idx] + items[idx + 1:]
        for sub in all_perms(rest):
            out.append([elem] + sub)
    return out


def eulerian_poly(m):
    if m <= 1:
        return [1]
    poly = [1]
    for cur_m in range(2, m + 1):
        nxt = [0] * cur_m
        for j in range(cur_m):
            p_curr = poly[j] if j < cur_m - 1 else 0
            p_prev = poly[j - 1] if j > 0 else 0
            c_val = (j + 1) * p_curr + (cur_m - j) * p_prev
            nxt[j] = c_val
        poly = nxt
    return poly


def bareiss_det(mat):
    n = len(mat)
    if n == 0:
        return 1
    a = [list(row) for row in mat]
    if n == 1:
        return a[0][0]
    sign = 1
    prev = 1
    for k in range(n - 1):
        if a[k][k] == 0:
            piv = -1
            for r_idx in range(k + 1, n):
                if a[r_idx][k] != 0:
                    piv = r_idx
                    break
            if piv == -1:
                return 0
            a[k], a[piv] = a[piv], a[k]
            sign = -sign
        akk = a[k][k]
        for i in range(k + 1, n):
            aik = a[i][k]
            for j in range(k + 1, n):
                num = a[i][j] * akk - aik * a[k][j]
                q_val, rem_val = divmod(num, prev)
                check(rem_val == 0, "bareiss_exact")
                a[i][j] = q_val
        prev = akk
    return sign * a[n - 1][n - 1]


def sylvester_resultant(poly_p, poly_q):
    d = len(poly_p) - 1
    e = len(poly_q) - 1
    p_desc = list(reversed(poly_p))
    q_desc = list(reversed(poly_q))
    mat = []
    for r in range(e):
        mat.append([0] * r + p_desc + [0] * (e - 1 - r))
    for r in range(d):
        mat.append([0] * r + q_desc + [0] * (d - 1 - r))
    return bareiss_det(mat)


def graph_supported_perms(n, edges):
    adj = [set() for _ in range(n)]
    for u, v in edges:
        adj[u].add(v)
        adj[v].add(u)
    adj_lists = [sorted(list(s)) for s in adj]
    perms = []
    used = [False] * n
    cur = [0] * n

    def dfs(v):
        if v == n:
            visited = [False] * n
            cyc = 0
            fix_cnt = 0
            for i in range(n):
                if cur[i] == i:
                    fix_cnt = fix_cnt + 1
                if not visited[i]:
                    cyc = cyc + 1
                    u_node = i
                    while not visited[u_node]:
                        visited[u_node] = True
                        u_node = cur[u_node]
            perms.append((tuple(cur), cyc, fix_cnt))
            return
        if not used[v]:
            used[v] = True
            cur[v] = v
            dfs(v + 1)
            used[v] = False
        for w in adj_lists[v]:
            if not used[w]:
                used[w] = True
                cur[v] = w
                dfs(v + 1)
                used[w] = False

    dfs(0)
    return perms


def four_order_xdeg_sum(perms, n, abc_triple, w_orders, target_cyc):
    a_v, b_v, c_v = abc_triple
    blocks = [
        [a_v, b_v, c_v],
        [b_v, a_v, c_v],
        [c_v, a_v, b_v],
        [c_v, b_v, a_v],
    ]
    signs_four = [1, -1, -1, 1]
    acc = [0] * (n + 1)
    rank = [0] * n
    for w_ord in w_orders:
        for b_idx in range(4):
            ord_list = blocks[b_idx] + w_ord
            sgn = signs_four[b_idx]
            for pos, v in enumerate(ord_list):
                rank[v] = pos
            for sigma, cyc, _ in perms:
                if cyc == target_cyc:
                    exc = 0
                    for v in range(n):
                        if rank[v] < rank[sigma[v]]:
                            exc = exc + 1
                    acc[exc] = acc[exc] + sgn
    return trim_poly(acc)


def eval_zsqrt3(poly, base_a, base_b):
    acc_a = 0
    acc_b = 0
    pw_a = 1
    pw_b = 0
    for coeff in poly:
        acc_a = acc_a + coeff * pw_a
        acc_b = acc_b + coeff * pw_b
        nxt_a = pw_a * base_a + 3 * pw_b * base_b
        nxt_b = pw_a * base_b + pw_b * base_a
        pw_a, pw_b = nxt_a, nxt_b
    return acc_a, acc_b


def distinct_cycle_polys(n):
    edges = [(i, divmod(i + 1, n)[1]) for i in range(n)]
    perms = graph_supported_perms(n, edges)
    seen = set()
    rank = [0] * n
    for rest_ord in all_perms(list(range(1, n))):
        ord_list = [0] + rest_ord
        for pos, v in enumerate(ord_list):
            rank[v] = pos
        terms = {}
        for sigma, cyc, fix_cnt in perms:
            exc = 0
            for v in range(n):
                if rank[v] < rank[sigma[v]]:
                    exc = exc + 1
            key = (cyc, fix_cnt, exc)
            terms[key] = terms.get(key, 0) + 1
        seen.add(tuple(sorted(terms.items())))
    return len(seen)


def section_poly_r3(a1, a2, a3, k_val):
    max_deg = divmod((a1 + a2 + a3) * (k_val - 1), k_val)[0]
    coeffs = [0] * (max_deg + 1)
    for l1 in range(k_val):
        s1 = a1 * l1
        for l2 in range(k_val):
            s2 = s1 + a2 * l2
            for l3 in range(k_val):
                q_e, r_e = divmod(s2 + a3 * l3, k_val)
                if r_e == 0:
                    coeffs[q_e] = coeffs[q_e] + 1
    return trim_poly(coeffs)


def eval_poly_int(poly, x_val):
    acc = 0
    pw = 1
    for c in poly:
        acc = acc + c * pw
        pw = pw * x_val
    return acc


def mul_one_minus_qm(arr, step, max_n):
    out = list(arr)
    for idx in range(step, max_n + 1):
        out[idx] = out[idx] - arr[idx - step]
    return out


def verify_track1_cold_audit():
    res_list = []
    for m_idx in range(2, 8):
        am = eulerian_poly(m_idx)
        am_prev = eulerian_poly(m_idx - 1)
        r_val = sylvester_resultant(am, am_prev)
        check(r_val != 0, "euler_coprime")
        res_list.append(r_val)
    res_first3 = res_list[:3]
    check(res_first3 == [1, -2, -72], "euler_sylvester_res")

    c6_edges = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0)]
    c6_perms = graph_supported_perms(6, c6_edges)
    c6_avg1_poly = four_order_xdeg_sum(c6_perms, 6, (0, 1, 2), all_perms([3, 4, 5]), 1)
    a1_z, b1_z = eval_zsqrt3(c6_avg1_poly, -2, 1)
    check(a1_z == 0 and b1_z == 0, "c6_avg1_zero_at_a3_root")

    c6_strat_orders = [[3] + p for p in all_perms([4, 5])]
    c6_strat_poly = four_order_xdeg_sum(c6_perms, 6, (0, 1, 2), c6_strat_orders, 1)
    expected_c6_strat = [0, 1, 0, -2, 0, 1]
    check(c6_strat_poly == expected_c6_strat, "c6_strat_exact_poly")
    c6_val_a, c6_val_b = eval_zsqrt3(c6_strat_poly, -2, 1)
    check(c6_val_a == -312 and c6_val_b == 180, "c6_zsqrt3_witness")

    g7_edges = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (2, 5), (5, 4), (2, 6), (5, 6)]
    g7_perms = graph_supported_perms(7, g7_edges)
    g7_avg1_poly = four_order_xdeg_sum(g7_perms, 7, (0, 1, 2), all_perms([3, 4, 5, 6]), 3)
    check(g7_avg1_poly == [0, 48, -48, -48, 48], "g7_multi_avg1")
    g7_strat_orders = [nc_p + [4] for nc_p in all_perms([3, 5, 6])]
    g7_strat_poly = four_order_xdeg_sum(g7_perms, 7, (0, 1, 2), g7_strat_orders, 3)
    expected_g7_strat = [0, 12, -12, -12, 12]
    check(g7_strat_poly == expected_g7_strat, "g7_multi_strat")

    cyc_counts = [distinct_cycle_polys(4), distinct_cycle_polys(5), distinct_cycle_polys(6)]
    check(cyc_counts == [2, 2, 3], "prop_6_4_cycle_counts")

    samples_38760 = [
        (1, 1, 1, 3),
        (1, 1, 7, 3),
        (1, 1, 3, 5),
        (3, 3, 9, 5),
        (1, 1, 5, 7),
        (3, 3, 15, 7),
        (1, 1, 7, 9),
        (1, 1, 25, 9),
        (1, 1, 9, 11),
        (1, 1, 13, 15),
        (7, 7, 31, 15),
    ]
    neg1_sum = 0
    for a1, a2, a3, k_val in samples_38760:
        check(gcd_int(a1, k_val) == 1 and gcd_int(a3, k_val) == 1, "coprime_ak")
        poly_n = section_poly_r3(a1, a2, a3, k_val)
        check(poly_n[0] == 1, "n_at_0")
        check(eval_poly_int(poly_n, 1) == k_val * k_val, "n_at_1")
        half_k = divmod(k_val - 1, 2)[0]
        eps_sign = -1 if divmod(half_k, 2)[1] == 1 else 1
        res_pred = -k_val + 2 * eps_sign
        val_m1 = eval_poly_int(poly_n, -1)
        check(val_m1 == res_pred and val_m1 < 0, "p1_residue_neg1")
        neg1_sum = neg1_sum + val_m1
    check(neg1_sum == -95, "neg1_sum_11")

    for k_val in [3, 5, 7, 9, 11, 15]:
        poly_canon = section_poly_r3(1, 1, k_val - 2, k_val)
        cf = [1] + [k_val + 2] * (k_val - 2) + [1]
        mid_idx = divmod(k_val - 1, 2)[0]
        cf[mid_idx] = cf[mid_idx] + 2
        check(poly_canon == cf, "canon_closed_form")

    even_witness_poly = section_poly_r3(1, 1, 4, 3)
    check(even_witness_poly == [1, 2, 3, 2, 1], "even_exp_phi3_sq")

    max_q = 60
    f11 = [0] * (max_q + 1)
    f11[1] = 1
    f27 = [0] * (max_q + 1)
    f27[1] = 1
    for m_step in range(1, max_q + 1):
        f11 = mul_one_minus_qm(f11, m_step, max_q)
        f11 = mul_one_minus_qm(f11, m_step, max_q)
        if 11 * m_step <= max_q:
            f11 = mul_one_minus_qm(f11, 11 * m_step, max_q)
            f11 = mul_one_minus_qm(f11, 11 * m_step, max_q)
        if 3 * m_step <= max_q:
            f27 = mul_one_minus_qm(f27, 3 * m_step, max_q)
            f27 = mul_one_minus_qm(f27, 3 * m_step, max_q)
        if 9 * m_step <= max_q:
            f27 = mul_one_minus_qm(f27, 9 * m_step, max_q)
            f27 = mul_one_minus_qm(f27, 9 * m_step, max_q)

    e11_f5_pts = []
    primes_cnt = 0
    ss_zero_cnt = 0
    for p_val in range(2, 60):
        if is_prime_int(p_val):
            primes_cnt = primes_cnt + 1
            aff11 = 0
            aff27 = 0
            for x_c in range(p_val):
                rhs11 = x_c * x_c * x_c - x_c * x_c - 10 * x_c - 20
                rhs27 = x_c * x_c * x_c
                for y_c in range(p_val):
                    lhs = y_c * y_c + y_c
                    if divmod(lhs - rhs11, p_val)[1] == 0:
                        aff11 = aff11 + 1
                        if p_val == 5:
                            e11_f5_pts.append((x_c, y_c))
                    if divmod(lhs - rhs27, p_val)[1] == 0:
                        aff27 = aff27 + 1
            pts11 = 1 + aff11
            pts27 = 1 + aff27
            check(p_val + 1 - pts11 == f11[p_val], "modularity_e11")
            check(p_val + 1 - pts27 == f27[p_val], "modularity_e27")
            if p_val != 11:
                check(divmod(pts11, 5)[1] == 0, "torsion5_e11")
            if p_val != 3:
                check(divmod(pts27, 3)[1] == 0, "torsion3_e27")
            if divmod(p_val, 3)[1] == 2:
                check(f27[p_val] == 0, "e27_ss_zero")
                ss_zero_cnt = ss_zero_cnt + 1

    check(e11_f5_pts == [(0, 0), (0, 4), (1, 0), (1, 4)], "e11_f5_pts")
    check(primes_cnt == 17 and ss_zero_cnt == 10, "e27_supersingular_59")
    return (len(res_list), c6_val_a, c6_val_b, neg1_sum, primes_cnt, ss_zero_cnt)


def pisano_period(q_mod):
    a_cur = 0
    b_cur = 1
    step = 0
    limit = 6 * q_mod + 10
    while step < limit:
        a_cur, b_cur = b_cur, divmod(a_cur + b_cur, q_mod)[1]
        step = step + 1
        if a_cur == 0 and b_cur == 1:
            return step
    check(False, "pisano_limit")
    return 0


def mobius_mu(n_val):
    if n_val == 1:
        return 1
    tmp = n_val
    p_div = 2
    p_cnt = 0
    while p_div * p_div <= tmp:
        q_v, r_v = divmod(tmp, p_div)
        if r_v == 0:
            tmp = q_v
            if divmod(tmp, p_div)[1] == 0:
                return 0
            p_cnt = p_cnt + 1
        p_div = p_div + 1
    if tmp > 1:
        p_cnt = p_cnt + 1
    return -1 if divmod(p_cnt, 2)[1] == 1 else 1


def binom_int(n_val, k_val):
    if k_val < 0 or k_val > n_val:
        return 0
    kk = k_val if k_val < n_val - k_val else n_val - k_val
    res = 1
    for idx in range(1, kk + 1):
        res = divmod(res * (n_val - kk + idx), idx)[0]
    return res


def verify_track2_cash_bounties():
    max_n = 5000
    is_p = [False] * (max_n + 1)
    for cand in range(3, max_n + 1, 2):
        if is_prime_int(cand):
            is_p[cand] = True

    fibs = [1, 2]
    while fibs[-1] + fibs[-2] <= max_n:
        fibs.append(fibs[-1] + fibs[-2])

    rep_cnt = [0] * (max_n + 1)
    nf = len(fibs)
    for i_idx in range(nf):
        fi = fibs[i_idx]
        fi_odd = divmod(fi, 2)[1] == 1
        for j_idx in range(i_idx, nf):
            fj = fibs[j_idx]
            if fi_odd or divmod(fj, 2)[1] == 1:
                s_fib = fi + fj
                for n_cur in range(s_fib + 3, max_n + 1):
                    if is_p[n_cur - s_fib]:
                        rep_cnt[n_cur] = rep_cnt[n_cur] + 1

    ppl072_head = rep_cnt[4:11]
    check(ppl072_head == [0, 1, 1, 2, 2, 4, 3], "ppl072_head_counts")
    min_rep_5_5000 = rep_cnt[5]
    for n_cur in range(5, max_n + 1):
        if rep_cnt[n_cur] < min_rep_5_5000:
            min_rep_5_5000 = rep_cnt[n_cur]
    check(min_rep_5_5000 >= 1, "ppl072_no_counterexample_5000")

    odd_primes_10 = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31]
    pisano_all = []
    q3_min_survive = 0
    for q_p in odd_primes_10:
        pi_q = pisano_period(q_p)
        pisano_all.append(pi_q)
        per = lcm_int(3, pi_q)
        f_mod = [0] * per
        f_mod[0] = 0
        f_mod[1] = 1
        for idx in range(2, per):
            f_mod[idx] = divmod(f_mod[idx - 1] + f_mod[idx - 2], q_p)[1]
        s_eo = set()
        s_oo = set()
        oo_hist = [0] * q_p
        oo_total = 0
        for s_i in range(per):
            if divmod(s_i, 3)[1] != 0:
                fs = f_mod[s_i]
                for t_i in range(per):
                    rem_sum = divmod(fs + f_mod[t_i], q_p)[1]
                    if divmod(t_i, 3)[1] == 0:
                        s_eo.add(rem_sum)
                    else:
                        s_oo.add(rem_sum)
                        oo_hist[rem_sum] = oo_hist[rem_sum] + 1
                        oo_total = oo_total + 1
        check(len(s_eo) >= 3 and len(s_oo) >= 3, "local_non_obstruction")
        if q_p == 3:
            q3_min_survive = oo_total - max(oo_hist)

    pisano_vec = pisano_all[:7]
    check(pisano_vec == [8, 20, 16, 10, 28, 36, 18], "pisano_periods_7")
    check(q3_min_survive == 168, "q3_oo_survive_168_of_256")

    for len_n in range(1, 11):
        bf_biv = [0] * (len_n + 1)
        total_masks = ipow(2, len_n)
        for mask in range(total_masks):
            bits = []
            tmp_m = mask
            ones_c = 0
            for _ in range(len_n):
                tmp_m, bit_v = divmod(tmp_m, 2)
                bits.append(bit_v)
                ones_c = ones_c + bit_v
            is_prim = True
            for d_len in range(1, len_n):
                q_rep, r_rep = divmod(len_n, d_len)
                if r_rep == 0 and q_rep >= 2:
                    if bits == bits[:d_len] * q_rep:
                        is_prim = False
                        break
            if is_prim:
                bf_biv[len_n - ones_c] = bf_biv[len_n - ones_c] + 1
        for m_zeros in range(len_n + 1):
            n_ones = len_n - m_zeros
            g_mn = gcd_int(m_zeros, n_ones)
            mob_val = 0
            for d_div in range(1, g_mn + 1):
                if divmod(g_mn, d_div)[1] == 0:
                    mu_d = mobius_mu(d_div)
                    if mu_d != 0:
                        tot_d = divmod(len_n, d_div)[0]
                        zer_d = divmod(m_zeros, d_div)[0]
                        mob_val = mob_val + mu_d * binom_int(tot_d, zer_d)
            check(bf_biv[m_zeros] == mob_val, "ppl165_2d_mobius_exact")

    q_diag = []
    odd_sqf_hits = 0
    for n_half in range(1, 31):
        val_q = 0
        for d_div in range(1, n_half + 1):
            q_nd, r_nd = divmod(n_half, d_div)
            if r_nd == 0:
                mu_d = mobius_mu(d_div)
                if mu_d != 0:
                    val_q = val_q + mu_d * binom_int(2 * q_nd, q_nd)
        check(divmod(val_q, 2 * n_half)[1] == 0, "lyndon_orbit_2n")
        q_diag.append(val_q)
        half_q, rem_2 = divmod(val_q, 2)
        check(rem_2 == 0, "q_diag_even")
        ind_mod2 = divmod(half_q, 2)[1]
        expected_ind = 1 if (divmod(n_half, 2)[1] == 1 and mobius_mu(n_half) != 0) else 0
        check(ind_mod2 == expected_ind, "kummer_christol_mod4_law")
        odd_sqf_hits = odd_sqf_hits + ind_mod2

    q_diag8 = q_diag[:8]
    check(q_diag8 == [2, 4, 18, 64, 250, 900, 3430, 12800], "ppl165_diag8")
    check(odd_sqf_hits == 12, "ppl165_mod4_odd_sqf")
    return (q3_min_survive, sum(q_diag8), odd_sqf_hits)


def verify_track3_breakthroughs():
    check(4317 * 3 < 14677 and 14677 < 4317 * 4, "davies_exponent_window")
    pierce_pairs = 0
    for a_val in range(2, 41):
        for b_val in range(1, a_val):
            x_cur = b_val
            q_prods = []
            cur_prod = 1
            while x_cur > 0:
                q_step, r_step = divmod(a_val, x_cur)
                cur_prod = cur_prod * q_step
                q_prods.append(cur_prod)
                x_cur = r_step
            q_last = q_prods[-1]
            alt_num = 0
            alt_sign = 1
            for qp in q_prods:
                term_q, term_r = divmod(q_last, qp)
                check(term_r == 0, "pierce_div")
                alt_num = alt_num + alt_sign * term_q
                alt_sign = -alt_sign
            check(b_val * q_last == a_val * alt_num, "pierce_alt_identity")
            if a_val == 13 and b_val == 10:
                check(len(q_prods) == 3, "pierce_13_10_len3")
            pierce_pairs = pierce_pairs + 1
    check(pierce_pairs == 780, "pierce_780")

    lim_s = 2500
    sig = [0] * (lim_s + 1)
    for d_div in range(1, lim_s + 1):
        for mult in range(d_div, lim_s + 1, d_div):
            sig[mult] = sig[mult] + d_div
    check(sig[16] == 31 and sig[25] == 31 and sig[400] == 961 and sig[81] == 121, "chen_liu_witnesses")

    b_50 = 0
    d_50_set = set()
    for n_cur in range(2, 51):
        if is_prime_int(sig[n_cur]):
            b_50 = b_50 + 1
            if sig[n_cur] <= 50:
                d_50_set.add(sig[n_cur])
    d_50 = len(d_50_set)

    e_2500 = 0
    b_2500 = 0
    for n_cur in range(2, lim_s + 1):
        sv = sig[n_cur]
        if is_prime_int(sv):
            b_2500 = b_2500 + 1
        tmp = sv
        while divmod(tmp, 2)[1] == 0:
            tmp = divmod(tmp, 2)[0]
        hit_e = False
        d_p = 3
        while d_p * d_p <= tmp:
            if divmod(tmp, d_p)[1] == 0:
                p_pow = 1
                prev_pow = 1
                while divmod(tmp, d_p)[1] == 0:
                    tmp = divmod(tmp, d_p)[0]
                    prev_pow = p_pow
                    p_pow = p_pow * d_p
                if prev_pow < n_cur and n_cur <= p_pow:
                    hit_e = True
            d_p = d_p + 2
        if tmp > 1:
            if 1 < n_cur and n_cur <= tmp:
                hit_e = True
        if hit_e:
            e_2500 = e_2500 + 1

    check(0 <= b_50 - d_50 and b_50 - d_50 <= (e_2500 - b_2500) + 5, "chen_liu_thm_1_2")

    a2_primes = set()
    for q_p in range(2, lim_s + 1):
        if is_prime_int(q_p):
            qa = q_p
            while qa <= lim_s:
                val_s = sig[qa]
                for p_cand in range(3, 51, 2):
                    if is_prime_int(p_cand):
                        if val_s == p_cand or val_s == p_cand * p_cand:
                            a2_primes.add(p_cand)
                qa = qa * q_p
    chen_liu_50 = (b_50, d_50, len(a2_primes))
    check(chen_liu_50 == (5, 4, 5), "chen_liu_37666_x50")

    max_b3 = 200
    b3 = [0] * (max_b3 + 1)
    b3[0] = 1
    for m_part in range(1, max_b3 + 1):
        for _ in range(3):
            for j_idx in range(m_part, max_b3 + 1):
                b3[j_idx] = b3[j_idx] + b3[j_idx - m_part]
        two_m = 2 * m_part
        if two_m <= max_b3:
            for _ in range(3):
                for j_idx in range(two_m, max_b3 + 1):
                    b3[j_idx] = b3[j_idx] + b3[j_idx - two_m]

    b3_head4 = b3[:4]
    b3_rem_sum = 0
    for k_step in range(4):
        b3_rem_sum = b3_rem_sum + divmod(b3[45 * k_step + 21], 5)[1]
        b3_rem_sum = b3_rem_sum + divmod(b3[45 * k_step + 36], 5)[1]
        b3_rem_sum = b3_rem_sum + divmod(b3[49 * k_step + 31], 7)[1]
    for k_step in range(3):
        b3_rem_sum = b3_rem_sum + divmod(b3[63 * k_step + 30], 7)[1]
        b3_rem_sum = b3_rem_sum + divmod(b3[63 * k_step + 48], 7)[1]
        b3_rem_sum = b3_rem_sum + divmod(b3[63 * k_step + 57], 7)[1]
    check(b3_head4 == [1, 3, 12, 31] and b3_rem_sum == 0, "thejitha_36872_b3")
    return (pierce_pairs, b_50, d_50, len(a2_primes), b3[3])


MUTATIONS = [
    ("m01_euler_rec", "(j + 1) * p_curr " + "+ (cur_m - j) * p_prev", "(j + 1) * p_curr + (cur_m - j + 1) * p_prev"),
    ("m02_sylvester_res", "res_first3 == " + "[1, -2, -72]", "res_first3 == [1, 2, -72]"),
    ("m03_lem_four_sign", "signs_four = " + "[1, -1, -1, 1]", "signs_four = [1, -1, 1, -1]"),
    ("m04_c6_strat_poly", "expected_c6_strat = " + "[0, 1, 0, -2, 0, 1]", "expected_c6_strat = [0, 2, 0, -4, 0, 2]"),
    ("m05_c6_zsqrt3", "c6_val_a == -312 " + "and c6_val_b == 180", "c6_val_a == -312 and c6_val_b == -180"),
    ("m06_g7_multi_strat", "expected_g7_strat = " + "[0, 12, -12, -12, 12]", "expected_g7_strat = [0, 6, -6, -6, 6]"),
    ("m07_p1_residue_sign", "res_pred = -k_val " + "+ 2 * eps_sign", "res_pred = -k_val - 2 * eps_sign"),
    ("m08_closed_form_mid", "cf[mid_idx] = " + "cf[mid_idx] + 2", "cf[mid_idx] = cf[mid_idx] + 1"),
    ("m09_even_exp_phi3", "even_witness_poly == " + "[1, 2, 3, 2, 1]", "even_witness_poly == [1, 2, 2, 2, 1]"),
    ("m10_e11_f5_pts", "e11_f5_pts == " + "[(0, 0), (0, 4), (1, 0), (1, 4)]", "e11_f5_pts == [(0, 0), (0, 4), (1, 1), (1, 3)]"),
    ("m11_e27_ss_cnt", "ss_zero_cnt " + "== 10", "ss_zero_cnt == 9"),
    ("m12_ppl072_head", "ppl072_head == " + "[0, 1, 1, 2, 2, 4, 3]", "ppl072_head == [0, 1, 1, 3, 2, 4, 3]"),
    ("m13_pisano_vec", "pisano_vec == " + "[8, 20, 16, 10, 28, 36, 18]", "pisano_vec == [8, 20, 16, 10, 28, 18, 18]"),
    ("m14_ppl165_diag8", "q_diag8 == " + "[2, 4, 18, 64, 250, 900, 3430, 12800]", "q_diag8 == [2, 4, 18, 64, 250, 904, 3430, 12800]"),
    ("m15_ppl165_odd_sqf", "odd_sqf_hits " + "== 12", "odd_sqf_hits == 15"),
    ("m16_pierce_sign", "alt_sign " + "= -alt_sign", "alt_sign = alt_sign"),
    ("m17_chen_liu_50", "chen_liu_50 == " + "(5, 4, 5)", "chen_liu_50 == (5, 4, 4)"),
    ("m18_thejitha_b3", "b3_head4 == [1, 3, 12, 31] " + "and b3_rem_sum == 0", "b3_head4 == [1, 3, 9, 31] and b3_rem_sum == 0"),
]


def run_mutation_audit():
    src_path = os.path.abspath(__file__)
    with open(src_path, "r", encoding="ascii") as fh:
        src = fh.read()
    for ch in src:
        code_pt = ord(ch)
        check(code_pt < 128, "ascii_gate")
        check(code_pt - 40 != 7, "zero_slash_gate")
    check(len(MUTATIONS) >= 16, "min_16_mutations")
    tmp_dir = tempfile.gettempdir()
    child_env = dict(os.environ)
    child_env["AUDIT_Q83_CHILD"] = "1"
    killed = 0
    for idx, (m_name, anchor, mutant) in enumerate(MUTATIONS):
        check(src.count(anchor) == 1, "unique_anchor_" + m_name)
        mut_src = src.replace(anchor, mutant, 1)
        check(mut_src != src, "changed_" + m_name)
        tmp_file = os.path.join(tmp_dir, "audit_q83_mut_" + str(os.getpid()) + "_" + str(idx) + ".py")
        try:
            with open(tmp_file, "w", encoding="ascii") as out_fh:
                out_fh.write(mut_src)
            proc = subprocess.run(
                [sys.executable, "-B", "-S", tmp_file],
                env=child_env,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )
        finally:
            if os.path.exists(tmp_file):
                os.remove(tmp_file)
        check(proc.returncode == 31 and len(proc.stderr) == 0, "killed_" + m_name)
        killed = killed + 1
    return killed


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    sys.stderr.reconfigure(encoding="utf-8")
    t1 = verify_track1_cold_audit()
    t2 = verify_track2_cash_bounties()
    t3 = verify_track3_breakthroughs()
    if os.environ.get("AUDIT_Q83_CHILD") == "1":
        return
    killed = run_mutation_audit()
    core = "t1=" + str(t1) + "|t2=" + str(t2) + "|t3=" + str(t3) + "|mut=" + str(killed)
    sig = hashlib.sha256(core.encode("ascii")).hexdigest()[:16]
    sys.stdout.write("INDEPENDENT_COLD_AUDIT_Q83_CONJ81_PASS | " + core + " | sig=" + sig + "\n")


if __name__ == "__main__":
    main()
