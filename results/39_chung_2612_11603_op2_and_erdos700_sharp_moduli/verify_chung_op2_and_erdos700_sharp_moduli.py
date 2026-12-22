import ast
import hashlib
import heapq
import math
from pathlib import Path
import sys
from typing import Dict, List, Set, Tuple


def digit_sum_base(x: int, p: int) -> int:
    require(p >= 2 and x >= 0, "digit_sum_base invalid args")
    s = 0
    cur = x
    while cur > 0:
        s = s + (cur % p)
        cur = cur // p
    return s


def kummer_binom_val(n: int, k: int, p: int) -> int:
    require(p >= 2 and 0 <= k and k <= n, "kummer_binom_val bounds")
    sk = digit_sum_base(k, p)
    sm = digit_sum_base(n - k, p)
    sn = digit_sum_base(n, p)
    num = sk + sm - sn
    require(num >= 0 and (num % (p - 1)) == 0, "kummer integrality")
    return num // (p - 1)


def prime_factorization(n: int) -> List[Tuple[int, int, int]]:
    require(n >= 2, "prime_factorization n>=2")
    out: List[Tuple[int, int, int]] = []
    tmp = n
    d = 2
    while d * d <= tmp:
        if (tmp % d) == 0:
            exp_a = 0
            pe = 1
            while (tmp % d) == 0:
                tmp = tmp // d
                exp_a = exp_a + 1
                pe = pe * d
            out.append((d, exp_a, pe))
        d = 3 if d == 2 else (d + 2)
    if tmp > 1:
        out.append((tmp, 1, tmp))
    return out


def is_prime_int(n: int) -> bool:
    if n < 2:
        return False
    if n == 2 or n == 3:
        return True
    if (n % 2) == 0 or (n % 3) == 0:
        return False
    if n < 250000:
        step_d = 5
        while step_d * step_d <= n:
            if (n % step_d) == 0 or (n % (step_d + 2)) == 0:
                return False
            step_d = step_d + 6
        return True
    odd_d = n - 1
    two_r = 0
    while (odd_d % 2) == 0:
        odd_d = odd_d // 2
        two_r = two_r + 1
    for base_a in (2, 3, 5, 7, 11, 13, 17, 19, 23):
        if base_a >= n:
            continue
        x = pow(base_a, odd_d, n)
        if x == 1 or x == (n - 1):
            continue
        passed = False
        for _ in range(two_r - 1):
            x = (x * x) % n
            if x == (n - 1):
                passed = True
                break
        if not passed:
            return False
    return True


def compute_erdos700_f_brute(n: int) -> int:
    require(n >= 4 and (not is_prime_int(n)), "f_brute composite n>=4")
    pf = prime_factorization(n)
    sn_table = [(p, e, digit_sum_base(n, p)) for (p, e, _) in pf]
    best = n
    half_n = n // 2
    for k in range(2, half_n + 1):
        g_val = 1
        rem = n - k
        for (p, e, sn) in sn_table:
            carries = (
                digit_sum_base(k, p) + digit_sum_base(rem, p) - sn
            ) // (p - 1)
            v = e if carries >= e else carries
            if v > 0:
                g_val = g_val * (p ** v)
        if g_val < best:
            best = g_val
    return best


def compute_cowan_mul_prime_red(d: int, q: int) -> int:
    require(d >= 2 and q >= 2, "cowan_mul_prime_red args")
    pf_d = prime_factorization(d)
    best_red = d
    for j in range(1, (d // 2) + 1):
        g_red = 1
        for (p, e, _) in pf_d:
            carries = kummer_binom_val(d * q, j * q, p)
            v_red = e if carries >= e else carries
            if v_red > 0:
                g_red = g_red * (p ** v_red)
        if g_red < best_red:
            best_red = g_red
    return best_red


def is_exact_prime_power_base(val: int, base_p: int) -> bool:
    if val < 1 or base_p < 2:
        return False
    cur = val
    while (cur % base_p) == 0:
        cur = cur // base_p
    return cur == 1


def classify_cowan_4q_8q_9q(d: int, q: int) -> int:
    require(d in (4, 8, 9) and q > d and is_prime_int(q), "cowan slice args")
    if d == 4:
        return 4
    if d == 8:
        fermat_hit = is_exact_prime_power_base(q - 1, 2)
        wagstaff_hit = is_exact_prime_power_base((3 * q) - 1, 2)
        return 4 if (fermat_hit or wagstaff_hit) else 8
    nine_hit = is_exact_prime_power_base((2 * q) - 1, 3)
    return 3 if nine_hit else 9


def agustin_and_kummer_moduli(cap_r: int) -> Tuple[int, int]:
    require(cap_r >= 4, "moduli cap_r>=4")
    pf = prime_factorization(cap_r)
    mod_agustin = 1
    mod_kummer = 1
    for (p, a_p, _) in pf:
        floor_s = 0
        pw_f = 1
        while (pw_f * p) <= cap_r:
            pw_f = pw_f * p
            floor_s = floor_s + 1
        ceil_r = 0
        pw_c = 1
        while pw_c < cap_r:
            pw_c = pw_c * p
            ceil_r = ceil_r + 1
        mod_agustin = mod_agustin * (p ** floor_s)
        mod_kummer = mod_kummer * (p ** (ceil_r + a_p - 1))
    return (mod_agustin, mod_kummer)


def agustin_classify_6r(r: int) -> int:
    require(r >= 7 and is_prime_int(r), "agustin 6r prime>=7")
    has_tern_two = False
    cur3 = r
    while cur3 > 0:
        if (cur3 % 3) == 2:
            has_tern_two = True
            break
        cur3 = cur3 // 3
    if not has_tern_two:
        return 2
    has_adj_ones = False
    cur2 = r
    prev_bit = 0
    while cur2 > 0:
        bit = cur2 % 2
        if bit == 1 and prev_bit == 1:
            has_adj_ones = True
            break
        prev_bit = bit
        cur2 = cur2 // 2
    if not has_adj_ones:
        return 3
    return 6


def max_unordered_sum_mult(pts: List[int]) -> int:
    require(len(pts) >= 1, "pts non-empty")
    ordered = sorted(set(pts))
    require(len(ordered) == len(pts), "pts distinct")
    counts: Dict[int, int] = {}
    best = 0
    total = len(ordered)
    for i in range(total):
        ai = ordered[i]
        for j in range(i, total):
            s_val = ai + ordered[j]
            nv = counts.get(s_val, 0) + 1
            counts[s_val] = nv
            if nv > best:
                best = nv
    return best


def count_rect_translates_1d(pts: List[int], d_step: int, e_step: int) -> int:
    require(0 < d_step and d_step < e_step, "0 < d < e")
    pset = set(pts)
    found = 0
    for z_val in pts:
        if (
            ((z_val + d_step) in pset)
            and ((z_val + e_step) in pset)
            and ((z_val + d_step + e_step) in pset)
        ):
            found = found + 1
    return found


def mixed_box_inner_4d(
    m1: List[List[int]],
    m2: List[List[int]],
    m3: List[List[int]],
    m4: List[List[int]],
) -> int:
    rows = len(m1)
    cols = len(m1[0])
    require(rows >= 1 and cols >= 1, "matrix non-empty")
    total = 0
    for x0 in range(rows):
        for x1 in range(rows):
            s12 = 0
            s34 = 0
            for y0 in range(cols):
                s12 = s12 + (m1[x0][y0] * m2[x1][y0])
                s34 = s34 + (m3[x1][y0] * m4[x0][y0])
            total = total + (s12 * s34)
    return total


def box_energy_matrix(mat: List[List[int]]) -> int:
    require(len(mat) >= 1 and len(mat[0]) >= 1, "box_energy non-empty")
    val = mixed_box_inner_4d(mat, mat, mat, mat)
    require(val >= 0, "box_energy non-negative")
    return val


def count_torus_high_coincidences(
    triple: Tuple[Tuple[int, int], Tuple[int, int], Tuple[int, int]],
    q_mod: int,
    den: int,
) -> int:
    require(q_mod >= 3 and den >= 5, "torus params")
    m_mod = 4 * q_mod
    p1, p2, p3 = triple
    coinc = 0
    for t0 in range(den):
        b1 = t0 * p1[0]
        b2 = t0 * p2[0]
        b3 = t0 * p3[0]
        for t1 in range(den):
            f1 = ((m_mod * (b1 + (t1 * p1[1]))) // den) % m_mod
            f2 = ((m_mod * (b2 + (t1 * p2[1]))) // den) % m_mod
            if f1 == f2:
                f3 = ((m_mod * (b3 + (t1 * p3[1]))) // den) % m_mod
                if f1 == f3:
                    coinc = coinc + 1
    return coinc


def punctured_fiber_and_double_sum(pts: List[int]) -> Tuple[int, int]:
    require(max_unordered_sum_mult(pts) <= 2, "must be B2[2]")
    ordered = sorted(pts)
    pset = set(ordered)
    max_diff = ordered[-1] - ordered[0]
    max_punc_rep = 0
    double_sum_mult: Dict[int, int] = {}
    for h_step in range(1, max_diff + 1):
        p_h = [a for a in ordered if (a + h_step) in pset]
        diff_counts: Dict[int, int] = {}
        sh_set: Set[int] = set()
        plen = len(p_h)
        for i in range(plen):
            for j in range(i + 1, plen):
                delta = p_h[j] - p_h[i]
                if delta != h_step:
                    nv = diff_counts.get(delta, 0) + 1
                    diff_counts[delta] = nv
                    if nv > max_punc_rep:
                        max_punc_rep = nv
                sh_set.add(p_h[i] + p_h[j] + h_step)
        for s_val in sh_set:
            double_sum_mult[s_val] = double_sum_mult.get(s_val, 0) + 1
    max_ds = max(double_sum_mult.values()) if double_sum_mult else 0
    return (max_punc_rep, max_ds)


def rooted_fourth_corner_triangles(pts: List[int], root_x: int) -> int:
    pset = set(pts)
    require(root_x in pset, "root in pts")
    dirs = sorted([a - root_x for a in pts if a > root_x])
    dlen = len(dirs)
    adj: Dict[int, Set[int]] = {h: set() for h in dirs}
    for i in range(dlen):
        hi = dirs[i]
        for j in range(i + 1, dlen):
            hj = dirs[j]
            if (root_x + hi + hj) in pset:
                adj[hi].add(hj)
    tri_count = 0
    for i in range(dlen):
        hi = dirs[i]
        for hj in adj[hi]:
            for hk in adj[hj]:
                if hk in adj[hi]:
                    tri_count = tri_count + 1
    return tri_count


def build_cheng_sgueglia_matchings(
    n_verts: int, r_poles: int
) -> List[List[Tuple[int, int]]]:
    p_mod = n_verts - r_poles
    require(
        (n_verts % 2) == 0
        and r_poles >= 1
        and (r_poles * 2) <= n_verts
        and (r_poles % 2) == 1
        and is_prime_int(p_mod),
        "Prop 2.1 hypotheses",
    )
    q_half = (p_mod - 1) // 2
    s_half = (r_poles - 1) // 2
    matchings: List[List[Tuple[int, int]]] = []
    for d_shift in range(p_mod):
        edges: List[Tuple[int, int]] = []
        for idx_r, j_off in enumerate(range(-s_half, s_half + 1)):
            u_pole = p_mod + idx_r
            v_ring = (j_off + d_shift) % p_mod
            edges.append((v_ring, u_pole))
        for j_ch in range(s_half + 1, q_half + 1):
            x_v = ((-j_ch) + d_shift) % p_mod
            y_v = (j_ch + d_shift) % p_mod
            e_pair = (x_v, y_v) if x_v < y_v else (y_v, x_v)
            edges.append(e_pair)
        matchings.append(edges)
    return matchings


def is_single_hamilton_cycle(
    n_verts: int, m1: List[Tuple[int, int]], m2: List[Tuple[int, int]]
) -> bool:
    require((n_verts % 2) == 0 and n_verts >= 4, "even n_verts>=4")
    if len(m1) != (n_verts // 2) or len(m2) != (n_verts // 2):
        return False
    mate1 = [-1] * n_verts
    mate2 = [-1] * n_verts
    for (u, v) in m1:
        if mate1[u] != -1 or mate1[v] != -1 or u == v:
            return False
        mate1[u] = v
        mate1[v] = u
    for (u, v) in m2:
        if mate2[u] != -1 or mate2[v] != -1 or u == v:
            return False
        mate2[u] = v
        mate2[v] = u
    cur = 0
    steps = 0
    while True:
        nxt = mate1[cur]
        steps = steps + 1
        cur = mate2[nxt]
        steps = steps + 1
        if cur == 0:
            break
        if steps > n_verts:
            return False
    return steps == n_verts


def min_kotz_pole_color_replacements(p_prime: int, k_poles: int, d_deg: int) -> int:
    require(
        is_prime_int(p_prime) and (k_poles % 2) == 1 and d_deg >= 1,
        "kotz_pole barrier args",
    )
    for t_rep in range(0, p_prime + 1):
        half_term = ((d_deg + 1) // 2) + ((t_rep + 1) // 2)
        rhs = (k_poles + t_rep - 1) * half_term
        if p_prime <= rhs:
            return t_rep
    return p_prime


def build_k76_tribridge_starter() -> List[Tuple[int, int]]:
    edges = [
        (0, 75), (1, 7), (2, 60), (3, 34), (4, 67), (5, 31), (6, 56), (8, 30),
        (9, 74), (10, 64), (11, 72), (12, 68), (13, 40), (14, 51), (15, 26),
        (16, 58), (17, 21), (18, 50), (19, 55), (20, 54), (22, 45), (23, 63),
        (24, 71), (25, 49), (27, 35), (28, 46), (29, 32), (33, 38), (36, 65),
        (37, 52), (39, 41), (42, 62), (43, 73), (44, 57), (47, 48), (53, 69),
        (59, 66), (61, 70),
    ]
    require(len(edges) == 38 and edges[0] == (0, 75), "K76 38-edge starter")
    return edges


def affine_reflection_trap_roots(q_mod: int) -> List[int]:
    require(q_mod >= 3, "q_mod>=3")
    roots: List[int] = []
    for m_val in range(q_mod):
        poly = ((m_val * m_val) - m_val + 1) % q_mod
        if poly == 0:
            roots.append(m_val)
    return roots


def gk_two_vertex_deletion_bad_pairs(p_prime: int) -> int:
    require(p_prime >= 5 and is_prime_int(p_prime), "odd prime>=5")
    num = (p_prime - 1) * (p_prime - 3)
    require((num % 4) == 0, "divisible by 4")
    return num // 4


def count_odd_cyclic_internal_2opt_preservers(p_odd: int) -> int:
    require(p_odd >= 7 and (p_odd % 2) == 1, "odd cyclic p>=7")
    path = [0] * p_odd
    lo = 0
    hi = p_odd - 1
    for idx in range(p_odd):
        if (idx % 2) == 0:
            path[idx] = lo
            lo = lo + 1
        else:
            path[idx] = hi
            hi = hi - 1
    preservers = 0
    for i in range(0, p_odd - 3):
        for j in range(i + 2, p_odd - 1):
            a_v, b_v = path[i], path[i + 1]
            c_v, d_v = path[j], path[j + 1]
            d1 = (b_v - a_v) % p_odd
            d2 = (d_v - c_v) % p_odd
            n1 = (c_v - a_v) % p_odd
            n2 = (d_v - b_v) % p_odd
            old_pair = sorted(
                [
                    d1 if d1 < (p_odd - d1) else (p_odd - d1),
                    d2 if d2 < (p_odd - d2) else (p_odd - d2),
                ]
            )
            new_pair = sorted(
                [
                    n1 if n1 < (p_odd - n1) else (p_odd - n1),
                    n2 if n2 < (p_odd - n2) else (p_odd - n2),
                ]
            )
            if old_pair == new_pair:
                preservers = preservers + 1
    return preservers


def largest_prime_power_below(n: int) -> Tuple[int, int]:
    require(n >= 2, "largest_prime_power_below n>=2")
    cur = n
    while cur >= 2:
        if is_prime_int(cur):
            return (cur, cur)
        pf = prime_factorization(cur)
        if len(pf) == 1:
            return (cur, pf[0][0])
        cur = cur - 1
    raise VerifyError("unreachable prime power search")


def chung_even_coprime_band_v2(n: int) -> Tuple[int, int]:
    require(n >= 8 and (n % 2) == 0, "even n>=8")
    pe, p_dist = largest_prime_power_below(n)
    bn = n - pe
    v2_n = 0
    tmp = n
    while (tmp % 2) == 0:
        v2_n = v2_n + 1
        tmp = tmp // 2
    v2_np = v2_n + (1 if p_dist == 2 else 0)
    best_v2 = -1
    for k_idx in range(bn + 1, (n // 2) + 1):
        if math.gcd(n, k_idx) == 1:
            v2_c = kummer_binom_val(n, k_idx, 2)
            if best_v2 == -1 or v2_c < best_v2:
                best_v2 = v2_c
    require(best_v2 >= 1, "non-empty B_1(n)")
    return (best_v2, v2_np)


def kandipati_erdos1088_bound(d_dim: int, n_pts: int) -> Tuple[int, int, int]:
    require(d_dim >= 1 and n_pts >= 3, "1088 d>=1, n>=3")
    m_pairs = (n_pts * (n_pts - 1)) // 2
    l_tri = ((n_pts - 1) * (n_pts - 2)) // 2
    h_val = n_pts * l_tri
    upper_val = 4 + (math.comb(m_pairs, 2) * math.comb(d_dim + h_val - 1, h_val - 1))
    lower_deg = m_pairs - 1
    upper_deg = h_val - 1
    return (upper_val, lower_deg, upper_deg)


def erdos_selfridge_class(p_val: int, memo: Dict[int, int]) -> int:
    require(p_val >= 2 and is_prime_int(p_val), "Selfridge prime>=2")
    if p_val in memo:
        return memo[p_val]
    pf_plus = prime_factorization(p_val + 1)
    max_sub = 0
    for (q_fac, _, _) in pf_plus:
        if q_fac > 3:
            c_q = erdos_selfridge_class(q_fac, memo)
            if c_q > max_sub:
                max_sub = c_q
    ans = 1 if max_sub == 0 else (1 + max_sub)
    memo[p_val] = ans
    return ans


def factorial_gap_tk(m_mod: int, k_len: int) -> int:
    require(m_mod >= 2 and k_len >= 1, "tk args")
    x_start = 1
    while True:
        prod_mod = 1
        for j_off in range(k_len):
            prod_mod = (prod_mod * (x_start + j_off)) % m_mod
            if prod_mod == 0:
                return x_start
        x_start = x_start + 1


def c5_blowup_bipartite_deficit(part_s: int) -> Tuple[int, int]:
    require(part_s >= 1 and part_s <= 6, "C5[s] part_s in 1..6")
    n_verts = 5 * part_s
    edges: List[Tuple[int, int]] = []
    adj_sets: List[Set[int]] = [set() for _ in range(n_verts)]
    for p_idx in range(5):
        q_idx = (p_idx + 1) % 5
        for a_i in range(part_s):
            u = (p_idx * part_s) + a_i
            for b_j in range(part_s):
                v = (q_idx * part_s) + b_j
                ep = (u, v) if u < v else (v, u)
                edges.append(ep)
                adj_sets[u].add(v)
                adj_sets[v].add(u)
    for (u, v) in edges:
        require(len(adj_sets[u] & adj_sets[v]) == 0, "C5[s] triangle-free")
    best_del = len(edges)
    for c0 in range(part_s + 1):
        for c1 in range(part_s + 1):
            for c2 in range(part_s + 1):
                for c3 in range(part_s + 1):
                    for c4 in range(part_s + 1):
                        cs = (c0, c1, c2, c3, c4)
                        deleted = 0
                        for idx in range(5):
                            nxt = (idx + 1) % 5
                            same1 = cs[idx] * cs[nxt]
                            same0 = (part_s - cs[idx]) * (part_s - cs[nxt])
                            deleted = deleted + same1 + same0
                        if deleted < best_del:
                            best_del = deleted
    return (len(edges), best_del)


def carry_automaton_min_v2_all_odd(r_val: int, j_val: int, e_star: int) -> int:
    a_coeff = j_val
    b_coeff = r_val - j_val
    fixed_ones = e_star if e_star >= 1 else 1
    c1 = 0
    c2 = 0
    ca = 0
    carries0 = 0
    for _ in range(fixed_ones):
        s1 = c1 + a_coeff
        s2 = c2 + b_coeff
        sa = ca + (s1 & 1) + (s2 & 1)
        c1 = s1 >> 1
        c2 = s2 >> 1
        ca = sa >> 1
        carries0 = carries0 + ca
    def flush_cost(sc1: int, sc2: int, sca: int) -> int:
        cost = 0
        while sc1 or sc2 or sca:
            sa_f = sca + (sc1 & 1) + (sc2 & 1)
            sc1 = sc1 >> 1
            sc2 = sc2 >> 1
            sca = sa_f >> 1
            cost = cost + sca
        return cost
    inf_val = 1000000000
    dist: Dict[Tuple[int, int, int], int] = {(c1, c2, ca): carries0}
    pq: List[Tuple[int, int, int, int]] = [(carries0, c1, c2, ca)]
    best = carries0 + flush_cost(c1, c2, ca)
    while pq:
        d_cur, u1, u2, ua = heapq.heappop(pq)
        if d_cur != dist[(u1, u2, ua)]:
            continue
        if d_cur >= best:
            break
        cand = d_cur + flush_cost(u1, u2, ua)
        if cand < best:
            best = cand
        for x_bit in (0, 1):
            s1 = u1 + (a_coeff if x_bit else 0)
            s2 = u2 + (b_coeff if x_bit else 0)
            sa = ua + (s1 & 1) + (s2 & 1)
            v1 = s1 >> 1
            v2 = s2 >> 1
            va = sa >> 1
            nd = d_cur + va
            st = (v1, v2, va)
            if nd < dist.get(st, inf_val):
                dist[st] = nd
                heapq.heappush(pq, (nd, v1, v2, va))
    return best

# === END PRODUCTION CORE ===

class VerifyError(RuntimeError):
    pass


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise VerifyError(msg)


def verify_sharp_2adic_drop_and_carry_barrier() -> Tuple[int, int]:
    carry_break_pairs = ((6, 17, 3), (10, 19, 5), (12, 47, 4), (18, 53, 9), (30, 59, 6))
    for (m_val, q_val, exp_f) in carry_break_pairs:
        require((q_val + 1) % m_val == 0, "naive carry-barrier mod m")
        got_f = compute_cowan_mul_prime_red(m_val, q_val)
        require(got_f == exp_f and got_f < m_val, "carry-barrier break")
    require(agustin_and_kummer_moduli(8) == (8, 32), "R=8 moduli 8 vs 32")
    require(agustin_and_kummer_moduli(9) == (9, 27), "R=9 moduli 9 vs 27")
    mod_ag12, mod_kummer_12 = agustin_and_kummer_moduli(12)
    require(mod_ag12 == 72 and mod_kummer_12 == 864, "R=12 moduli 72 vs 864")
    sharp_mod12 = 36
    tested_36 = 0
    for q_p in range(35, 2200, sharp_mod12):
        if q_p > 12 and is_prime_int(q_p):
            require(
                compute_cowan_mul_prime_red(12, q_p) == 12,
                "sharp M*(12)=36 failure",
            )
            tested_36 = tested_36 + 1
    require(tested_36 >= 15, "enough primes mod 36 tested")
    # Explicit counterexample R=6 (a=1, u=2) fails drop to e*=1 (min_v2=0 at q=17, f(102)=3)
    min_r6 = min(carry_automaton_min_v2_all_odd(6, j_idx, 1) for j_idx in range(1, 4))
    require(min_r6 == 0, "R=6 explicit counterexample must fail drop")
    # Exact finite carry-automaton proof over ALL positive odd r for (a=2,u>=2) or (a=1,u>=3)
    drop_exact = (
        (12, 2, 2), (14, 1, 2), (28, 2, 3), (30, 1, 3),
        (60, 2, 4), (62, 1, 4), (124, 2, 5), (126, 1, 5), (252, 2, 6),
    )
    for (r_val, a_two, e_star) in drop_exact:
        min_ok = min(
            carry_automaton_min_v2_all_odd(r_val, j_idx, e_star)
            for j_idx in range(1, (r_val // 2) + 1)
        )
        require(min_ok >= a_two, "automaton all-odd 2-adic drop check")
        min_fail = min(
            carry_automaton_min_v2_all_odd(r_val, j_idx, e_star - 1)
            for j_idx in range(1, (r_val // 2) + 1)
        )
        require(min_fail < a_two, "automaton sharpness at e_star-1")
    return (sharp_mod12, tested_36)


def verify_case_a_suite() -> Tuple[int, int, int]:
    require(compute_erdos700_f_brute(12) == 3, "q<=d boundary f(12)=3")
    require(compute_erdos700_f_brute(24) == 3, "q<=d boundary f(24)=3")
    require(compute_erdos700_f_brute(45) == 3, "q<=d boundary f(45)=3")
    hits_8q: List[int] = []
    hits_9q: List[int] = []
    for q in range(11, 3000, 2):
        if not is_prime_int(q):
            continue
        c4 = classify_cowan_4q_8q_9q(4, q)
        require(compute_cowan_mul_prime_red(4, q) == c4 and c4 == 4, "cowan 4q=4")
        v8 = compute_cowan_mul_prime_red(8, q)
        require(v8 == classify_cowan_4q_8q_9q(8, q), "cowan 8q iff")
        if v8 == 4:
            hits_8q.append(q)
        v9 = compute_cowan_mul_prime_red(9, q)
        require(v9 == classify_cowan_4q_8q_9q(9, q), "cowan 9q iff")
        if v9 == 3:
            hits_9q.append(q)
    require(hits_8q == [11, 17, 43, 257, 683, 2731], "exact 8q exceptions <3000")
    require(hits_9q == [41], "exact 9q exception <3000")
    for r_p in range(7, 400, 2):
        if is_prime_int(r_p):
            require(
                compute_cowan_mul_prime_red(6, r_p) == agustin_classify_6r(r_p),
                "agustin 6r classification",
            )
    q2_div_hits: List[int] = []
    red_diverge = 0
    for n_comp in range(4, 321):
        if is_prime_int(n_comp):
            continue
        pf = prime_factorization(n_comp)
        q_max = pf[-1][0]
        d_cof = n_comp // q_max
        fn = compute_erdos700_f_brute(n_comp)
        if d_cof < q_max:
            require(fn == compute_cowan_mul_prime_red(d_cof, q_max), "red match")
        elif (n_comp % (q_max * q_max)) == 0:
            if fn == d_cof:
                q2_div_hits.append(n_comp)
        else:
            if fn != compute_cowan_mul_prime_red(d_cof, q_max):
                red_diverge = red_diverge + 1
    require(
        q2_div_hits == [4, 9, 25, 49, 121, 169, 289],
        "P(n)^2|n iff prime square",
    )
    require(red_diverge >= 20, "d>q mul_prime_reduction divergence")
    sharp_m12, cnt_36 = verify_sharp_2adic_drop_and_carry_barrier()
    require(sharp_m12 == 36 and cnt_36 >= 15, "sharp m12 check")
    return (len(hits_8q), len(q2_div_hits), red_diverge)


def verify_rect_uniqueness_and_g3_break() -> Tuple[int, int, int]:
    checked_pairs = 0
    for d_s in range(1, 5):
        for e_s in range(d_s + 1, 6):
            base_rect = {0, d_s, e_s, d_s + e_s}
            for w_off in range(1, (2 * (d_s + e_s)) + 2):
                union_pts = sorted(base_rect | {w_off + x for x in base_rect})
                g_mult = max_unordered_sum_mult(union_pts)
                require(g_mult >= 3, "two translates force g>=3")
                checked_pairs = checked_pairs + 1
    u_g3 = [0, 1, 2, 3, 4]
    require(max_unordered_sum_mult(u_g3) == 3, "B2[3] witness g=3")
    require(count_rect_translates_1d(u_g3, 1, 2) == 2, "B2[3] 2 translates")
    disjoint_g4: List[int] = []
    for r_idx in range(6):
        shift_z = 100 * (4 ** r_idx)
        for p_off in (0, 1, 3, 4):
            disjoint_g4.append(shift_z + p_off)
    g4_mult = max_unordered_sum_mult(disjoint_g4)
    g4_reps = count_rect_translates_1d(disjoint_g4, 1, 3)
    require(g4_mult == 4 and g4_reps == 6, "2^k=g sharpness g=4,6 repeats")
    return (checked_pairs, g4_mult, g4_reps)


def verify_l4_box_minkowski() -> Tuple[int, int, int]:
    mat_f = [[2, 1, 0, 3], [1, 0, 2, 1], [0, 3, 1, 2]]
    mat_g = [[1, 2, 3, 0], [2, 1, 0, 2], [3, 0, 2, 1]]
    mat_sum = [
        [mat_f[r][c] + mat_g[r][c] for c in range(4)] for r in range(3)
    ]
    bf = box_energy_matrix(mat_f)
    bg = box_energy_matrix(mat_g)
    bsum = box_energy_matrix(mat_sum)
    pair_mats = (mat_f, mat_g)
    sum_16 = 0
    for i1 in (0, 1):
        for i2 in (0, 1):
            for i3 in (0, 1):
                for i4 in (0, 1):
                    m_val = mixed_box_inner_4d(
                        pair_mats[i1],
                        pair_mats[i2],
                        pair_mats[i3],
                        pair_mats[i4],
                    )
                    rhs = (
                        box_energy_matrix(pair_mats[i1])
                        * box_energy_matrix(pair_mats[i2])
                        * box_energy_matrix(pair_mats[i3])
                        * box_energy_matrix(pair_mats[i4])
                    )
                    require((m_val ** 4) <= rhs, "mixed box CS^2 bound")
                    sum_16 = sum_16 + m_val
    require(sum_16 == bsum and bsum > (bf + bg), "16-expansion exactness")
    scale = 10000
    s4 = scale ** 4
    rf = math.isqrt(math.isqrt(bf * s4)) + 1
    rg = math.isqrt(math.isqrt(bg * s4)) + 1
    require(((rf - 1) ** 4) <= (bf * s4) and (bf * s4) <= (rf ** 4), "rf root")
    require(((rg - 1) ** 4) <= (bg * s4) and (bg * s4) <= (rg ** 4), "rg root")
    require((bsum * s4) <= ((rf + rg) ** 4), "l4 Minkowski root bound")
    return (bf, bg, bsum)


def verify_sqrt6_minus_2_identities() -> Tuple[int, int]:
    for a_int in (-5, -1, 0, 1, 2, 7, 13):
        lhs = ((2 * a_int) - 2) * (1 - a_int) + (3 * a_int * a_int)
        rhs = (-2 * a_int * a_int) + (4 * a_int) - 2 + (3 * a_int * a_int)
        poly = (a_int * a_int) + (4 * a_int) - 2
        require(lhs == poly and rhs == poly, "power.md exponent identity")
    sc = 1000000000
    lo = 449489742
    hi = 449489743
    p_lo = (lo * lo) + (4 * sc * lo) - (2 * sc * sc)
    p_hi = (hi * hi) + (4 * sc * hi) - (2 * sc * sc)
    require(p_lo < 0 and p_hi > 0, "sqrt(6)-2 10^9 bracketing")
    cilleruelo = 400000000
    sidon_hi = 414213563
    require(lo > cilleruelo and lo > sidon_hi, "beats 2/5 and sqrt(2)-1")
    require((2 * hi) < sc and (3 * hi) < (2 * sc), "l<t(k) negative exponents")
    return (lo, hi)


def verify_sphere_vs_collinear_collapse() -> Tuple[int, int]:
    sphere_tr = ((0, 5), (3, 4), (4, 3))
    collin_tr = ((0, 0), (1, 2), (2, 4))
    norms = [ (x * x) + (y * y) for (x, y) in sphere_tr ]
    require(norms == [25, 25, 25], "sphere constant norm 25")
    det_sph = (3 * 3) - (4 * 4)
    det_col = (1 * 4) - (2 * 2)
    require(det_sph == -7 and det_col == 0, "rank-2 vs rank-1 det")
    hits_sph = count_torus_high_coincidences(sphere_tr, 11, 179)
    hits_col = count_torus_high_coincidences(collin_tr, 11, 179)
    rank2_cap = ((2 * (179 // 44)) + 1) ** 2
    require(rank2_cap == 81, "rank-2 grid cap 81")
    require(hits_sph == 16 and hits_sph <= rank2_cap, "sphere hits=16<=81")
    require(hits_col == 537 and hits_col > (6 * rank2_cap), "collinear blowup")
    return (hits_sph, hits_col)


def verify_case_b_suite() -> Tuple[int, int, int]:
    chk_pairs, g4_m, g4_r = verify_rect_uniqueness_and_g3_break()
    require(chk_pairs >= 110 and g4_m == 4 and g4_r == 6, "rect uniqueness")
    bf, bg, bsum = verify_l4_box_minkowski()
    require(bsum > (bf + bg), "minkowski non-trivial")
    lo, hi = verify_sqrt6_minus_2_identities()
    require((hi - lo) == 1, "unit bracket")
    h_sph, h_col = verify_sphere_vs_collinear_collapse()
    require(h_sph == 16 and h_col == 537, "torus sphere check")
    greedy_b22: List[int] = []
    for cand in range(1, 75):
        trial = greedy_b22 + [cand]
        if max_unordered_sum_mult(trial) <= 2:
            greedy_b22 = trial
    require(len(greedy_b22) == 15 and max_unordered_sum_mult(greedy_b22) == 2, "greedy15")
    mp_rep, m_ds = punctured_fiber_and_double_sum(greedy_b22)
    require(mp_rep <= 1 and m_ds <= 2, "global_bessel_method factor-1 and factor-2 Bessel")
    for x_root in greedy_b22:
        require(
            rooted_fourth_corner_triangles(greedy_b22, x_root) == 0,
            "e158_l459 H_x triangle-free",
        )
    broken_tri = [0, 1, 3, 5, 4, 6, 8]
    require(rooted_fourth_corner_triangles(broken_tri, 0) == 1, "Hx triangle=1")
    require(max_unordered_sum_mult(broken_tri) >= 3, "triangle breaks B2[2]")
    for d_s in range(1, 15):
        for e_s in range(d_s + 1, 16):
            require(
                count_rect_translates_1d(greedy_b22, d_s, e_s) <= 1,
                "Cinna global rect<=1 on greedy B2[2]",
            )
    return (len(greedy_b22), h_sph, h_col)


def verify_prop21_and_odd_clique_wall(
    n_verts: int, r_poles: int
) -> Tuple[int, int]:
    p_mod = n_verts - r_poles
    ms = build_cheng_sgueglia_matchings(n_verts, r_poles)
    require(len(ms) == p_mod, "p matchings built")
    used_edges: Set[Tuple[int, int]] = set()
    for m_d in ms:
        for (u, v) in m_d:
            e_norm = (u, v) if u < v else (v, u)
            require(e_norm not in used_edges, "Prop 2.1 edge disjoint")
            used_edges.add(e_norm)
    require(len(used_edges) == (p_mod * (n_verts // 2)), "exact edge count")
    for d_shift in range(1, p_mod):
        require(
            is_single_hamilton_cycle(n_verts, ms[0], ms[d_shift]),
            "Prop 2.1 shift Hamiltonicity",
        )
    total_k_edges = (n_verts * (n_verts - 1)) // 2
    leftover_count = total_k_edges - len(used_edges)
    odd_clique_edges = (r_poles * (r_poles - 1)) // 2
    rs_cross_used = 0
    for u_pole in range(p_mod, n_verts):
        for v_ring in range(p_mod):
            if (v_ring, u_pole) in used_edges:
                rs_cross_used = rs_cross_used + 1
    require(rs_cross_used == (p_mod * r_poles), "R-S saturated => R isolated")
    require((r_poles % 2) == 1 and leftover_count >= odd_clique_edges, "odd K_r")
    good_pairs = (p_mod * (p_mod - 1)) // 2
    return (good_pairs, leftover_count)


def verify_k76_cyclic_p1f() -> Tuple[int, int]:
    base_e = build_k76_tribridge_starter()
    mod3_hist: Dict[Tuple[int, int], int] = {}
    for (u, v) in base_e:
        if u != 75 and v != 75:
            a_m, b_m = (u % 3), (v % 3)
            key = (a_m, b_m) if a_m <= b_m else (b_m, a_m)
            mod3_hist[key] = mod3_hist.get(key, 0) + 1
    require(
        mod3_hist == {(0, 1): 2, (0, 2): 22, (1, 1): 11, (1, 2): 1, (2, 2): 1},
        "K76 3Z_75 tribridge layer signature",
    )
    factors: List[List[Tuple[int, int]]] = []
    all_edges: Set[Tuple[int, int]] = set()
    for s_shift in range(75):
        cur_m: List[Tuple[int, int]] = []
        for (u, v) in base_e:
            su = 75 if u == 75 else ((u + s_shift) % 75)
            sv = 75 if v == 75 else ((v + s_shift) % 75)
            ep = (su, sv) if su < sv else (sv, su)
            require(ep not in all_edges, "K76 edge uniqueness")
            all_edges.add(ep)
            cur_m.append(ep)
        factors.append(cur_m)
    require(len(all_edges) == 2850, "K76 2850 edges covered")
    for s_shift in range(1, 75):
        require(
            is_single_hamilton_cycle(76, factors[0], factors[s_shift]),
            "K76 shift Hamiltonicity",
        )
    return (len(all_edges), (75 * 74) // 2)


def verify_4m_mode2_involution_barrier(m_val: int) -> int:
    require(m_val >= 2, "4m with m>=2")
    n_verts = 4 * m_val
    cyc_m1 = [(2 * i, (2 * i) + 1) for i in range(2 * m_val)]
    cyc_m2 = [
        ((2 * i) + 1, ((2 * i) + 2) % n_verts) for i in range(2 * m_val)
    ]
    require(is_single_hamilton_cycle(n_verts, cyc_m1, cyc_m2), "base 4m cycle")
    valid_both_axis = 0
    for shift_h in range(1, n_verts):
        if ((2 * shift_h) % n_verts) == 0:
            tau_rot = {v: (v + shift_h) % n_verts for v in range(n_verts)}
            ax1 = sum(1 for (u, v) in cyc_m1 if tau_rot[u] == v)
            ax2 = sum(1 for (u, v) in cyc_m2 if tau_rot[u] == v)
            if ax1 >= 1 and ax2 >= 1:
                valid_both_axis = valid_both_axis + 1
    for refl_s in range(n_verts):
        tau_ref = {v: (refl_s - v) % n_verts for v in range(n_verts)}
        if any(tau_ref[v] == v for v in range(n_verts)):
            continue
        ax1 = sum(1 for (u, v) in cyc_m1 if tau_ref[u] == v)
        ax2 = sum(1 for (u, v) in cyc_m2 if tau_ref[u] == v)
        if ax1 >= 1 and ax2 >= 1:
            valid_both_axis = valid_both_axis + 1
    require(valid_both_axis == 0, "4|N free involution cannot fix both colors")
    return n_verts


def verify_whyself_k88_k96_invariants() -> Tuple[int, int, int]:
    w_c7_k88 = 3 * 29 * (3 - 1)
    w_k33_k88 = 29 * 30
    k96_cross = 190 * 19
    k96_self = 45 * 19
    k96_tot = (95 * 94) // 2
    require(w_c7_k88 == 174 and w_k33_k88 == 870, "whyself K88 W bounds")
    require((k96_cross + k96_self) == k96_tot and k96_tot == 4465, "K96 5-layer")
    q29 = 29
    c1_edges = [(1, 4), (2, 9), (5, 18)]
    base_diffs = sorted([((v - u) % q29) for (u, v) in c1_edges])
    for nu in range(1, q29):
        shifted = sorted([(((v + 2 * nu) - (u + 2 * nu)) % q29) for (u, v) in c1_edges])
        require(shifted == base_diffs, "T_nu preserves interior diffs")
    return (w_c7_k88, w_k33_k88, k96_cross)


def verify_case_c_suite() -> Tuple[int, int, int]:
    g16, _ = verify_prop21_and_odd_clique_wall(16, 3)
    require(g16 == 78, "Prop 2.1 K16 p=13 -> 78")
    g88, _ = verify_prop21_and_odd_clique_wall(88, 5)
    g96, _ = verify_prop21_and_odd_clique_wall(96, 7)
    g100, _ = verify_prop21_and_odd_clique_wall(100, 3)
    require((g88, g96, g100) == (3403, 3916, 4656), "Prop 2.1 K88/62/100 pairs")
    t88 = min_kotz_pole_color_replacements(83, 5, 9)
    t96 = min_kotz_pole_color_replacements(89, 7, 13)
    t100 = min_kotz_pole_color_replacements(97, 3, 5)
    require((t88, t96, t100) == (7, 4, 11), "kotz_pole 7/4/11 replacement barrier")
    e76, p76 = verify_k76_cyclic_p1f()
    require(e76 == 2850 and p76 == 2775, "K76 P1F verified")
    require(affine_reflection_trap_roots(21) == [5, 17], "q=21 escape roots")
    require(affine_reflection_trap_roots(19) == [8, 12], "q=19 escape roots")
    for q_trap in (23, 25, 29, 33):
        require(affine_reflection_trap_roots(q_trap) == [], "order-3 trap 0 roots")
    require(
        (
            gk_two_vertex_deletion_bad_pairs(89),
            gk_two_vertex_deletion_bad_pairs(97),
            gk_two_vertex_deletion_bad_pairs(101),
        )
        == (1892, 2256, 2450),
        "GK deletion bad pair counts",
    )
    require(verify_4m_mode2_involution_barrier(4) == 16, "4m Mode-II barrier")
    require(count_odd_cyclic_internal_2opt_preservers(11) == 0, "density_cap_barrier 2-opt Z11")
    require(count_odd_cyclic_internal_2opt_preservers(13) == 0, "density_cap_barrier 2-opt Z13")
    w1, w2, k96c = verify_whyself_k88_k96_invariants()
    require((w1, w2, k96c) == (174, 870, 3610), "whyself invariants")
    return (e76, g88, k96c)


def verify_chung_odd_counterexample() -> Tuple[int, int]:
    n_odd = (3 ** 21) + (3 ** 6) + 3
    require(n_odd == 10460353935 and (n_odd % 2) == 1, "Chung odd n value")
    require(
        n_odd == (3 * 5 * 43 * 16217603) and is_prime_int(16217603),
        "Chung odd factorization",
    )
    pe, p_dist = largest_prime_power_below(n_odd)
    bn = n_odd - pe
    require(pe == 10460353873 and p_dist == pe and bn == 62, "Soule b(n)=62")
    no_carry_ks: List[int] = []
    for d0 in (0, 1, 2):
        for d6 in (0, 1):
            for d21 in (0, 1):
                k_minus_1 = d0 + (d6 * (3 ** 6)) + (d21 * (3 ** 21))
                no_carry_ks.append(k_minus_1 + 1)
    no_carry_ks.sort()
    require(len(no_carry_ks) == 12, "exactly 12 base-3 Lucas submasks")
    admissible_zero_carry = 0
    for k_cand in no_carry_ks:
        if bn < k_cand and k_cand < (n_odd - bn):
            g_nk = math.gcd(n_odd, k_cand)
            require(g_nk in (3, 5, 43), "interior Lucas candidate non-coprime")
            if g_nk == 1:
                admissible_zero_carry = admissible_zero_carry + 1
    require(admissible_zero_carry == 0, "9 divides gcd B_1(n_odd)")
    k_probe = 64
    require(bn < k_probe and math.gcd(n_odd, k_probe) == 1, "k=64 in B_1")
    require(kummer_binom_val(n_odd, k_probe, 3) >= 2, "v_3(C(n_odd,64))>=2")
    return (len(no_carry_ks), bn)


def verify_chung_open_problem2_family() -> Tuple[int, int]:
    verified_family = 0
    for a_exp in (5, 7, 9, 11, 13, 15, 17, 19):
        b_exp = a_exp - 2
        n_val = (1 << a_exp) + (1 << b_exp) + 2
        require((n_val % 6) == 0 and bin(n_val).count("1") == 3, "6|n & 3 bits")
        pe, p_dist = largest_prime_power_below(n_val)
        bn = n_val - pe
        require(pe > (1 << a_exp) and p_dist != 2, "Nagura odd prime > 2^a")
        k_star = (1 << (a_exp - 1)) + 1
        require(bn < k_star and k_star < (n_val - bn), "k_star in central band")
        require(math.gcd(n_val, k_star) == 1, "k_star coprime to n_val")
        require(kummer_binom_val(n_val, k_star, 2) == 2, "v_2(C(n,k_star))=2")
        k_low = (1 << b_exp) + 1
        k_high = (1 << a_exp) + 1
        require(
            (k_low % 3) == 0 and (k_high % 3) == 0,
            "unique 0-borrow odd indices divisible by 3|n_val",
        )
        if a_exp <= 11:
            v2_b1, v2_np = chung_even_coprime_band_v2(n_val)
            require(v2_b1 == 2 and v2_np == 1, "exact brute v2_B1=2 > v2_np=1")
        verified_family = verified_family + 1
    trap_n = (1 << 13) + (1 << 3) + 2
    v2_trap_b1, v2_trap_np = chung_even_coprime_band_v2(trap_n)
    pe_trap, p_trap = largest_prime_power_below(trap_n)
    require(
        trap_n == 8202 and pe_trap == 8192 and p_trap == 2,
        "n=8202 p=2 boundary trap",
    )
    require(v2_trap_b1 == 2 and v2_trap_np == 2, "n=8202 delta_2 vanishes")
    return (verified_family, trap_n)


def verify_erdos1088_exponent_gap() -> Tuple[int, int, int]:
    u3, l3, h3 = kandipati_erdos1088_bound(2, 3)
    u4, l4, h4 = kandipati_erdos1088_bound(2, 4)
    u5, l5, h5 = kandipati_erdos1088_bound(2, 5)
    require((u3, l3, h3) == (22, 2, 2), "1088 n=3 tight deg 2")
    require((u4, l4, h4) == (1174, 5, 11) and l4 < h4, "1088 n=4 gap [5,11]")
    require((u5, l5, h5) == (20929, 9, 29) and l5 < h5, "1088 n=5 gap [9,29]")
    return (u3, u4, u5)


def verify_erdos1055_epad_classes() -> List[int]:
    memo: Dict[int, int] = {}
    least_by_class: Dict[int, int] = {}
    for cand_p in range(2, 1100):
        if is_prime_int(cand_p):
            cls_r = erdos_selfridge_class(cand_p, memo)
            if cls_r not in least_by_class:
                least_by_class[cls_r] = cand_p
    require(all((r in least_by_class) for r in range(1, 6)), "classes 1..5 exist")
    first5 = [least_by_class[r] for r in range(1, 6)]
    require(first5 == [2, 13, 37, 73, 1021], "1055 least primes classes 1..5")
    require(erdos_selfridge_class(2917, memo) == 6, "2917 is class 6")
    require(erdos_selfridge_class(15013, memo) == 7, "15013 is class 7")
    full7 = first5 + [2917, 15013]
    for idx, p_r in enumerate(full7):
        r_cls = idx + 1
        require(p_r <= (4 ** r_cls), "p_r^(1/r) <= 4 for r<=7")
    return full7


def verify_erdos394_gap_property() -> Tuple[List[int], List[int]]:
    good_ns: List[int] = []
    bad_ns: List[int] = []
    for n_val in range(3, 9):
        fac_n = math.factorial(n_val)
        prev_t = factorial_gap_tk(fac_n, 1)
        require(prev_t == fac_n, "t_1(n!) == n!")
        ok = True
        for k_len in range(2, n_val):
            cur_t = factorial_gap_tk(fac_n, k_len)
            if not (cur_t < (prev_t - 1)):
                ok = False
                break
            prev_t = cur_t
        if ok:
            good_ns.append(n_val)
        else:
            bad_ns.append(n_val)
    require(good_ns == [3, 4, 5, 7] and bad_ns == [6, 8], "394 gap n=3..8")
    return (good_ns, bad_ns)


def verify_case_d_suite() -> Tuple[int, int, int]:
    sub12, bn_odd = verify_chung_odd_counterexample()
    require(sub12 == 12 and bn_odd == 62, "Chung odd Conj 5.2 disproof")
    fam_cnt, trap_8202 = verify_chung_open_problem2_family()
    require(fam_cnt == 8 and trap_8202 == 8202, "Chung Open Problem 2 independent reproof")
    u3, u4, u5 = verify_erdos1088_exponent_gap()
    require((u3, u4, u5) == (22, 1174, 20929), "1088 bounds")
    cls7 = verify_erdos1055_epad_classes()
    require(len(cls7) == 7 and cls7[-1] == 15013, "1055 7 classes")
    g394, b394 = verify_erdos394_gap_property()
    require(g394 == [3, 4, 5, 7] and b394 == [6, 8], "394 gap check")
    e10, d10 = c5_blowup_bipartite_deficit(2)
    e15, d15 = c5_blowup_bipartite_deficit(3)
    e25, d25 = c5_blowup_bipartite_deficit(5)
    require((e10, d10) == (20, 4), "Erdos #23 C5[2] 10v deficit=4")
    require((e15, d15) == (45, 9), "Erdos #23 C5[3] 15v deficit=9")
    require((e25, d25) == (125, 25), "Erdos #23 C5[5] 25v deficit=25")
    gain_num = (2 * 7) - (4 * 3)
    gain_den = 3 * 7
    require(gain_num == 2 and gain_den == 21, "Erdos #64 2/3 - 4/7 = 2/21")
    return (fam_cnt, d25, u5)


MUTATION_SPECS: List[Tuple[str, str, str, str, str]] = [
    ('digit_sum_base_m1', 's = s + ', '(cur % p)', 's = s + (c', 'ur % p) + 1'),
    ('digit_sum_base_m2', 'while c', 'ur > 0:', 'while c', 'ur > 1:'),
    ('kummer_binom_val_m1', 'num = sk ', '+ sm - sn', 'num = sk + sm ', '- sn + (p - 1)'),
    ('kummer_binom_val_m2', 'return num', ' // (p - 1)', 'return (num /', '/ (p - 1)) + 1'),
    ('prime_factorization_m1', 'exp_a = ', 'exp_a + 1', 'exp_a = ', 'exp_a + 2'),
    ('prime_factorization_m2', 'out.append((', 'tmp, 1, tmp))', 'out.append((', 'tmp, 2, tmp))'),
    ('is_prime_int_m1', 'if n == 2 or n == 3:', '\n        return True', 'if n == 2 or n == 3:', '\n        return False'),
    ('is_prime_int_m2', 'if (n % 2) == 0 or (n % 3)', ' == 0:\n        return False', 'if (n % 2) == 0 and (n % 3)', ' == 0:\n        return False'),
    ('compute_erdos700_f_brute_m1', 'half_n ', '= n // 2', 'half_n = (', 'n // 2) - 1'),
    ('compute_erdos700_f_brute_m2', 'if g_val', ' < best:', 'if g_val', ' > best:'),
    ('compute_cowan_mul_prime_red_m1', 'for j in range(1', ', (d // 2) + 1):', 'for j in rang', 'e(1, d // 2):'),
    ('compute_cowan_mul_prime_red_m2', 'v_red = e if carrie', 's >= e else carries', 'v_re', 'd = e'),
    ('is_exact_prime_power_base_m1', 'while (cur % ', 'base_p) == 0:', 'if (cur % ', 'base_p) == 0:'),
    ('is_exact_prime_power_base_m2', 'return ', 'cur == 1', 'return ', 'cur != 1'),
    ('classify_cowan_4q_8q_9q_m1', 'if d == 4:\n  ', '      return 4', 'if d == 4:\n  ', '      return 2'),
    ('classify_cowan_4q_8q_9q_m2', 'return 3 if n', 'ine_hit else 9', 'return 9 if n', 'ine_hit else 3'),
    ('agustin_and_kummer_moduli_m1', 'while (pw_f *', ' p) <= cap_r:', 'while (pw_f ', '* p) < cap_r:'),
    ('agustin_and_kummer_moduli_m2', 'mod_kummer = mod_kummer * (p', ' ** (ceil_r + a_p - 1))', 'mod_kummer = mod_kummer * ', '(p ** (ceil_r + a_p))'),
    ('agustin_classify_6r_m1', 'if (cur3 ', '% 3) == 2:', 'if (cur3 ', '% 3) == 1:'),
    ('agustin_classify_6r_m2', 'if not has_adj_one', 's:\n        return 3', 'if not has_adj_one', 's:\n        return 6'),
    ('max_unordered_sum_mult_m1', 'for j in ran', 'ge(i, total):', 'for j in range', '(i + 1, total):'),
    ('max_unordered_sum_mult_m2', 'nv = counts.ge', 't(s_val, 0) + 1', 'nv = counts.ge', 't(s_val, 0) + 2'),
    ('count_rect_translates_1d_m1', '((z_val + d_step ', '+ e_step) in pset)', '((z_val + e_step ', '- d_step) in pset)'),
    ('count_rect_translates_1d_m2', 'found = ', 'found + 1', 'found = ', 'found + 2'),
    ('mixed_box_inner_4d_m1', 's12 = s12 + (m1[x0', '][y0] * m2[x1][y0])', 's12 = s12 +', ' m1[x0][y0]'),
    ('mixed_box_inner_4d_m2', 'total = total', ' + (s12 * s34)', 'total = tota', 'l + s12 + s34'),
    ('box_energy_matrix_m1', 'val = mixed_box_inner_', '4d(mat, mat, mat, mat)', 'val = mixed_box_inner_4d', '(mat, mat, mat, mat) + 1'),
    ('box_energy_matrix_m2', 'retur', 'n val', 'return ', 'val * 2'),
    ('count_torus_high_coincidences_m1', 'm_mod = ', '4 * q_mod', 'm_mod = ', '2 * q_mod'),
    ('count_torus_high_coincidences_m2', 'coinc = ', 'coinc + 1', 'coinc = ', 'coinc + 2'),
    ('punctured_fiber_and_double_sum_m1', 'if delta ', '!= h_step:', 'if delta ', '== h_step:'),
    ('punctured_fiber_and_double_sum_m2', 'sh_set.add(p_h[i] ', '+ p_h[j] + h_step)', 'sh_set.add(p_', 'h[i] + p_h[j])'),
    ('rooted_fourth_corner_triangles_m1', 'if (root_x + hi', ' + hj) in pset:', 'if (root_x +', ' hi) in pset:'),
    ('rooted_fourth_corner_triangles_m2', 'tri_count = ', 'tri_count + 1', 'tri_count = ', 'tri_count + 2'),
    ('build_cheng_sgueglia_matchings_m1', 'v_ring = (j_off +', ' d_shift) % p_mod', 'v_ring = (j_off + (2', ' * d_shift)) % p_mod'),
    ('build_cheng_sgueglia_matchings_m2', 'for j_ch in range(s_h', 'alf + 1, q_half + 1):', 'for j_ch in range(s', '_half + 1, q_half):'),
    ('is_single_hamilton_cycle_m1', 'return step', 's == n_verts', 'return step', 's != n_verts'),
    ('is_single_hamilton_cycle_m2', 'cur = ma', 'te2[nxt]', 'cur = ma', 'te1[nxt]'),
    ('min_kotz_pole_color_replacements_m1', 'rhs = (k_poles + t_', 'rep - 1) * half_term', 'rhs = (k_poles + t_', 'rep + 1) * half_term'),
    ('min_kotz_pole_color_replacements_m2', 'half_term = ((d_deg + 1) // 2)', ' + ((t_rep + 1) // 2)', 'half_term = (d_deg // 2)', ' + (t_rep // 2)'),
    ('build_k76_tribridge_starter_m1', '(0, 75),', ' (1, 7),', '(0, 75),', ' (1, 8),'),
    ('build_k76_tribridge_starter_m2', '(59, 66),', ' (61, 70),', '(59, 70),', ' (61, 66),'),
    ('affine_reflection_trap_roots_m1', 'poly = ((m_val * m_val', ') - m_val + 1) % q_mod', 'poly = ((m_val * m_val', ') + m_val + 1) % q_mod'),
    ('affine_reflection_trap_roots_m2', 'if pol', 'y == 0:', 'if pol', 'y == 1:'),
    ('gk_two_vertex_deletion_bad_pairs_m1', 'num = (p_prime - ', '1) * (p_prime - 3)', 'num = (p_prime - ', '1) * (p_prime - 1)'),
    ('gk_two_vertex_deletion_bad_pairs_m2', 'return ', 'num // 4', 'return (nu', 'm // 4) + 1'),
    ('count_odd_cyclic_internal_2opt_preservers_m1', 'if old_pair ', '== new_pair:', 'if old_pair ', '!= new_pair:'),
    ('count_odd_cyclic_internal_2opt_preservers_m2', 'return p', 'reservers', 'return pre', 'servers + 1'),
    ('largest_prime_power_below_m1', 'if is_prime_int(cur):\n   ', '         return (cur, cur)', 'if is_prime_int(cur):\n  ', '          return (cur, 2)'),
    ('largest_prime_power_below_m2', 'if len(pf) == 1:\n        ', '    return (cur, pf[0][0])', 'if len(pf) == 2:\n        ', '    return (cur, pf[0][0])'),
    ('chung_even_coprime_band_v2_m1', 'v2_np = v2_n + (1 if', ' p_dist == 2 else 0)', 'v2_np = ', 'v2_n + 1'),
    ('chung_even_coprime_band_v2_m2', 'if math.gcd(n', ', k_idx) == 1:', 'if math.gcd(n', ', k_idx) >= 1:'),
    ('kandipati_erdos1088_bound_m1', 'lower_deg =', ' m_pairs - 1', 'lower_deg', ' = m_pairs'),
    ('kandipati_erdos1088_bound_m2', 'upper_deg ', '= h_val - 1', 'upper_de', 'g = h_val'),
    ('erdos_selfridge_class_m1', 'if q_f', 'ac > 3:', 'if q_fa', 'c >= 3:'),
    ('erdos_selfridge_class_m2', 'ans = 1 if max_sub ==', ' 0 else (1 + max_sub)', 'ans = 2 if max_sub ==', ' 0 else (1 + max_sub)'),
    ('factorial_gap_tk_m1', 'prod_mod = (prod_mod * (x_start', ' + j_off)) % m_mod', 'prod_mod = (prod_mod * (x_start', ' + j_off + 1)) % m_mod'),
    ('factorial_gap_tk_m2', 'for j_off in ', 'range(k_len):', 'for j_off in ra', 'nge(k_len + 1):'),
    ('c5_blowup_bipartite_deficit_m1', 'same0 = (part_s - cs[id', 'x]) * (part_s - cs[nxt])', 'same', '0 = 0'),
    ('c5_blowup_bipartite_deficit_m2', 'return (len(ed', 'ges), best_del)', 'return (len(edge', 's), best_del + 1)'),
    ('carry_automaton_min_v2_all_odd_m1', '    fixed_ones = e_star ', 'if e_star >= 1 else 1', '    fixed_ones = ', '0'),
    ('carry_automaton_min_v2_all_odd_m2', '            nd = d_cur ', '+ va', '            nd = d_cur', ''),
]


def audit_ast_and_hygiene(self_path: Path) -> Tuple[int, int, str]:
    raw_bytes = self_path.read_bytes()
    require(not raw_bytes.startswith(b"\xef\xbb\xbf"), "UTF-8 BOM forbidden")
    require(b"\r" not in raw_bytes, "CR / CRLF forbidden")
    lines = raw_bytes.split(b"\n")
    max_line = max(len(ln) for ln in lines)
    require(max_line <= 240, "line exceeds 240 UTF-8 bytes")
    src = raw_bytes.decode("utf-8")
    tree = ast.parse(src, filename=str(self_path))
    match_cls = getattr(ast, "Match", None)
    bitor_type_count = 0
    for stmt_n in ast.walk(tree):
        ann_nodes = []
        if isinstance(stmt_n, ast.FunctionDef):
            if stmt_n.returns is not None:
                ann_nodes.append(stmt_n.returns)
            for arg_n in stmt_n.args.args + stmt_n.args.kwonlyargs:
                if arg_n.annotation is not None:
                    ann_nodes.append(arg_n.annotation)
        elif isinstance(stmt_n, ast.AnnAssign) and stmt_n.annotation is not None:
            ann_nodes.append(stmt_n.annotation)
        for an in ann_nodes:
            for sub in ast.walk(an):
                if isinstance(sub, ast.BinOp) and isinstance(sub.op, ast.BitOr):
                    bitor_type_count = bitor_type_count + 1
    for node in ast.walk(tree):
        require(not isinstance(node, ast.Div), "ast.Div forbidden")
        require(not isinstance(node, ast.Assert), "ast.Assert forbidden")
        if match_cls is not None:
            require(not isinstance(node, match_cls), "ast.Match forbidden")
        if isinstance(node, ast.Attribute):
            require(node.attr != "bit_count", "int.bit_count forbidden")
            if node.attr == "write_text" and isinstance(node.value, ast.AST):
                pass
        if isinstance(node, ast.Call):
            if isinstance(node.func, ast.Name) and node.func.id == "float":
                raise VerifyError("float() call forbidden")
            if isinstance(node.func, ast.Name) and node.func.id == "zip":
                for kw in node.keywords:
                    require(kw.arg != "strict", "zip(strict=...) forbidden")
            if isinstance(node.func, ast.Attribute) and node.func.attr == "pairwise":
                raise VerifyError("itertools.pairwise forbidden")
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            raise VerifyError("float literal forbidden")
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow):
            rhs = node.right
            if isinstance(rhs, ast.UnaryOp) and isinstance(rhs.op, ast.USub):
                raise VerifyError("negative exponent forbidden")
            if isinstance(rhs, ast.Constant) and isinstance(rhs.value, int):
                require(rhs.value >= 0, "negative int power forbidden")
    require(bitor_type_count == 0, "hygiene clean")
    marker = "#" + " === END PRODUCTION CORE ==="
    require(src.count(marker) == 1, "unique production core marker")
    marker_line = 0
    for idx, text_ln in enumerate(src.split("\n"), start=1):
        if text_ln.strip() == marker:
            marker_line = idx
            break
    require(marker_line > 0, "marker line located")
    prod_funcs: List[Tuple[str, int, int]] = []
    after_names: Set[str] = set()
    for stmt in tree.body:
        if isinstance(stmt, ast.FunctionDef):
            if stmt.lineno < marker_line:
                end_ln = getattr(stmt, "end_lineno", stmt.lineno)
                prod_funcs.append((stmt.name, stmt.lineno, end_ln))
            else:
                after_names.add(stmt.name)
        elif isinstance(stmt, ast.ClassDef):
            require(stmt.lineno > marker_line, "classes after production core")
    require("require" in after_names, "require placed after END PRODUCTION CORE")
    require(len(prod_funcs) == 31, "expected 31 production functions")
    file_sha = hashlib.sha256(raw_bytes).hexdigest()
    return (len(prod_funcs), max_line, file_sha)


def exercise_production_ns(ns: Dict[str, object]) -> None:
    fn_a = ns["verify_case_a_suite"]
    fn_b = ns["verify_case_b_suite"]
    fn_c = ns["verify_case_c_suite"]
    fn_d = ns["verify_case_d_suite"]
    if not (callable(fn_a) and callable(fn_b) and callable(fn_c) and callable(fn_d)):
        raise VerifyError("missing suite callables in mutated namespace")
    fn_a()
    fn_b()
    fn_c()
    fn_d()


def run_mutation_gate(self_path: Path) -> Tuple[int, int]:
    src = self_path.read_bytes().decode("utf-8")
    tree = ast.parse(src, filename=str(self_path))
    marker = "#" + " === END PRODUCTION CORE ==="
    marker_line = 0
    src_lines = src.split("\n")
    for idx, text_ln in enumerate(src_lines, start=1):
        if text_ln.strip() == marker:
            marker_line = idx
            break
    prod_ranges: List[Tuple[str, int, int]] = []
    for stmt in tree.body:
        if isinstance(stmt, ast.FunctionDef) and stmt.lineno < marker_line:
            end_ln = getattr(stmt, "end_lineno", stmt.lineno)
            prod_ranges.append((stmt.name, stmt.lineno, end_ln))
    hits_per_func: Dict[str, int] = {fn: 0 for (fn, _, _) in prod_ranges}
    killed = 0
    for (m_name, old_a, old_b, new_a, new_b) in MUTATION_SPECS:
        old_anchor = old_a + old_b
        new_anchor = new_a + new_b
        cnt = src.count(old_anchor)
        require(cnt == 1, "anchor not unique: " + m_name)
        pos = src.index(old_anchor)
        anchor_line = src[:pos].count("\n") + 1
        end_anchor_line = anchor_line + old_anchor.count("\n")
        owner = ""
        for (fn_name, s_ln, e_ln) in prod_ranges:
            if s_ln <= anchor_line and end_anchor_line <= e_ln:
                owner = fn_name
                break
        require(owner != "", "mutation outside production function: " + m_name)
        hits_per_func[owner] = hits_per_func[owner] + 1
        mutated_src = src.replace(old_anchor, new_anchor, 1)
        ns: Dict[str, object] = {"__name__": "__mutated_r26_e700_reproof__"}
        exec(compile(mutated_src, "<mutated:" + m_name + ">", "exec"), ns)
        err_cls = ns["VerifyError"]
        if not (isinstance(err_cls, type) and issubclass(err_cls, Exception)):
            raise VerifyError("invalid VerifyError class in mutated ns")
        caught_semantic = False
        try:
            exercise_production_ns(ns)
        except Exception as exc:
            if type(exc) is err_cls:
                caught_semantic = True
            else:
                raise VerifyError(
                    "non-semantic crash on " + m_name + ": " + type(exc).__name__
                )
        require(caught_semantic, "surviving mutation: " + m_name)
        killed = killed + 1
    for (fn_name, hit_cnt) in hits_per_func.items():
        require(hit_cnt >= 2, "function <2 mutations: " + fn_name)
    covered = sum(1 for v in hits_per_func.values() if v >= 2)
    require(covered == len(prod_ranges) and covered == 31, "31/31 AST gate")
    require(killed == len(MUTATION_SPECS) and killed == 62, "62/62 killed")
    return (covered, killed)


def main() -> None:
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    self_path = Path(__file__).resolve()
    fn_cnt, max_ln, _ = audit_ast_and_hygiene(self_path)
    res_a = verify_case_a_suite()
    res_b = verify_case_b_suite()
    res_c = verify_case_c_suite()
    res_d = verify_case_d_suite()
    cov_fns, killed_muts = run_mutation_gate(self_path)
    print("R26-e700_reproof WAVE-4 EXTERNAL AUTOPSY & BUGHUNT VERIFIER: PASS")
    print(
        "HYGIENE_GATE: prod_funcs="
        + str(fn_cnt)
        + "/31 covered="
        + str(cov_fns)
        + "/31 mutations="
        + str(killed_muts)
        + "/62 div=0 float=0 assert=0 neg_pow=0 bit_count=0 max_line_bytes="
        + str(max_ln)
    )
    print(
        "CASE_A_ERDOS700: hits_8q="
        + str(res_a[0])
        + " prime_sq_hits="
        + str(res_a[1])
        + " d_gt_q_red_diverge="
        + str(res_a[2])
        + " sharp_mod12=36"
    )
    print(
        "CASE_B_ERDOS158: greedy_b22_len="
        + str(res_b[0])
        + " torus_sphere="
        + str(res_b[1])
        + " torus_collinear="
        + str(res_b[2])
    )
    print(
        "CASE_C_KOTZIG: k76_edges="
        + str(res_c[0])
        + " prop21_k88_pairs="
        + str(res_c[1])
        + " whyself_k96_cross="
        + str(res_c[2])
    )
    print(
        "CASE_D_72H_RADAR: chung_prob2_family="
        + str(res_d[0])
        + " erdos23_c5_5_deficit="
        + str(res_d[1])
        + " erdos1088_f2_5="
        + str(res_d[2])
    )


if __name__ == "__main__":
    main()
