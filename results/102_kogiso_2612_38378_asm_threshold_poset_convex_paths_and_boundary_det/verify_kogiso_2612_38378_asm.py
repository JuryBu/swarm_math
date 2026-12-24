"""Independent pure-integer verification for Takeyoshi Kogiso (arXiv:2612.38378v1):
ASM threshold poset simplex isomorphism Pi_n = Delta_3(n-2), constructive
two-channel order-convex A_N path embedding and exhaustive N=4,5 n_min
classification, and exact 2^(c-1) nested-ideal boundary determinant expansion
with oriented-path interior monomial collapse.

Pure Python 3.9+ stdlib only, zero floats, zero slash characters, zero assert statements.
Runs identically under -B -S and -B -S -O with PYTHONUTF8=0.
"""
import os
import subprocess
import sys
import tempfile


def fail(msg):
    sys.stderr.write("FAIL: " + msg + chr(10))
    sys.exit(1)


def req_eq(a, b, tag):
    if a != b:
        fail(tag + " got=" + str(a) + " expected=" + str(b))


def req_true(cond, tag):
    if not cond:
        fail(tag)


def build_pi_poset(n):
    m = n - 2
    elems = []
    for a in range(m + 1):
        for b in range(m - a + 1):
            for c in range(m - a - b + 1):
                d = m - a - b - c
                elems.append((a, b, c, d))
    sz = len(elems)
    leq = [[False for _ in range(sz)] for _ in range(sz)]
    cover = [[False for _ in range(sz)] for _ in range(sz)]
    down_masks = [0 for _ in range(sz)]
    up_masks = [0 for _ in range(sz)]
    interval_masks = [[0 for _ in range(sz)] for _ in range(sz)]
    for i in range(sz):
        ui = elems[i]
        ri = ui[0] + ui[1]
        for j in range(sz):
            uj = elems[j]
            if ui[0] <= uj[0] and ui[1] <= uj[1] and ui[2] >= uj[2] and ui[3] >= uj[3]:
                leq[i][j] = True
                down_masks[j] = down_masks[j] | (1 << i)
                up_masks[i] = up_masks[i] | (1 << j)
                rj = uj[0] + uj[1]
                if rj == ri + 1:
                    cover[i][j] = True
    for i in range(sz):
        for j in range(sz):
            if leq[i][j]:
                interval_masks[i][j] = up_masks[i] & down_masks[j]
    return elems, leq, cover, down_masks, up_masks, interval_masks


def count_order_ideals_fast(sz, down_masks, up_masks):
    memo = {}

    def rec(rem_mask):
        if rem_mask == 0:
            return 1
        if rem_mask in memo:
            return memo[rem_mask]
        lsb = rem_mask & (-rem_mask)
        v = lsb.bit_length() - 1
        ans = rec(rem_mask & (~up_masks[v])) + rec(rem_mask & (~down_masks[v]))
        memo[rem_mask] = ans
        return ans

    return rec((1 << sz) - 1)


def enumerate_order_ideals(sz, down_masks):
    ideals = []
    for mask in range(1 << sz):
        ok = True
        for v in range(sz):
            if (mask >> v) & 1:
                if (mask & down_masks[v]) != down_masks[v]:
                    ok = False
                    break
        if ok:
            ideals.append(mask)
    return ideals


def verify_simplex_asm_counts():
    e2, _, _, dm2, um2, _ = build_pi_poset(2)
    e3, _, _, dm3, um3, _ = build_pi_poset(3)
    e4, _, _, dm4, um4, _ = build_pi_poset(4)
    e5, _, _, dm5, um5, _ = build_pi_poset(5)
    req_true(len(e2) == 1 and len(e3) == 4 and len(e4) == 10, "pi234_sizes")
    req_eq(len(e5), 20, "pi5_size")
    c2 = count_order_ideals_fast(len(e2), dm2, um2)
    c3 = count_order_ideals_fast(len(e3), dm3, um3)
    c4 = count_order_ideals_fast(len(e4), dm4, um4)
    c5 = count_order_ideals_fast(len(e5), dm5, um5)
    req_true(c2 == 2 and c3 == 7, "asm23_counts")
    req_eq(c4, 42, "asm4_count")
    req_eq(c5, 429, "asm5_count")
    return c4, c5


def build_oriented_path_poset(eps):
    n_len = len(eps) + 1
    leq_p = [[False for _ in range(n_len)] for _ in range(n_len)]
    for i in range(n_len):
        leq_p[i][i] = True
    for i in range(n_len):
        j = i
        while j + 1 < n_len and eps[j] == 1:
            j = j + 1
            leq_p[i][j] = True
        j = i
        while j - 1 >= 0 and eps[j - 1] == -1:
            j = j - 1
            leq_p[i][j] = True
    return leq_p


def embeds_order_convexly(eps, poset_data):
    elems, leq_q, cover_q, _, _, interval_masks = poset_data
    sz = len(elems)
    n_len = len(eps) + 1
    leq_p = build_oriented_path_poset(eps)
    up_nbrs = [[v for v in range(sz) if cover_q[u][v]] for u in range(sz)]
    dn_nbrs = [[v for v in range(sz) if cover_q[v][u]] for u in range(sz)]
    chosen = [0 for _ in range(n_len)]

    def bt(k, sel_mask):
        if k == n_len:
            for a in range(n_len):
                fa = chosen[a]
                for b in range(n_len):
                    fb = chosen[b]
                    if leq_p[a][b] != leq_q[fa][fb]:
                        return False
                    if leq_q[fa][fb]:
                        if (interval_masks[fa][fb] & (~sel_mask)) != 0:
                            return False
            return True
        if k == 0:
            cands = range(sz)
        else:
            prev = chosen[k - 1]
            cands = up_nbrs[prev] if eps[k - 1] == 1 else dn_nbrs[prev]
        for v in cands:
            if (sel_mask >> v) & 1:
                continue
            ok = True
            for i in range(k):
                fi = chosen[i]
                if leq_p[i][k] != leq_q[fi][v] or leq_p[k][i] != leq_q[v][fi]:
                    ok = False
                    break
            if not ok:
                continue
            chosen[k] = v
            if bt(k + 1, sel_mask | (1 << v)):
                return True
        return False

    return bt(0, 0)


def verify_convex_path_nmin():
    pi_cache = {n: build_pi_poset(n) for n in (3, 4, 5, 6)}
    sum_n4 = 0
    for mask in range(8):
        eps = [1 if ((mask >> b) & 1) else -1 for b in range(3)]
        p_tot = sum(1 for e in eps if e == 1)
        q_tot = 3 - p_tot
        elems5 = pi_cache[5][0]
        idx_map5 = {el: idx for idx, el in enumerate(elems5)}
        p_cur = 0
        q_cur = 0
        emb_pts = []
        for k in range(4):
            pt = (p_cur, q_tot - q_cur, p_tot - p_cur, q_cur)
            req_true(pt in idx_map5, "two_channel_point")
            emb_pts.append(idx_map5[pt])
            if k < 3:
                if eps[k] == 1:
                    p_cur = p_cur + 1
                else:
                    q_cur = q_cur + 1
        leq_p = build_oriented_path_poset(eps)
        leq_q5 = pi_cache[5][1]
        int_q5 = pi_cache[5][5]
        emb_mask = 0
        for idx_pt in emb_pts:
            emb_mask = emb_mask | (1 << idx_pt)
        for a in range(4):
            for b in range(4):
                req_eq(leq_p[a][b], leq_q5[emb_pts[a]][emb_pts[b]], "n4_induced")
                if leq_q5[emb_pts[a]][emb_pts[b]]:
                    req_eq(int_q5[emb_pts[a]][emb_pts[b]] & (~emb_mask), 0, "n4_convex")
        n_found = 0
        for cand_n in (3, 4, 5):
            if embeds_order_convexly(eps, pi_cache[cand_n]):
                n_found = cand_n
                break
        req_true(n_found in (4, 5), "n4_range")
        sum_n4 = sum_n4 + n_found
    req_eq(sum_n4, 34, "sum_nmin_n4")

    # Verify ++-+ exclusion from Pi_4 explicitly
    req_true(not embeds_order_convexly([1, 1, -1, 1], pi_cache[4]), "ppmp_excluded_pi4")

    sum_n5 = 0
    dist_n5 = {4: 0, 5: 0, 6: 0}
    for mask in range(16):
        eps = [1 if ((mask >> b) & 1) else -1 for b in range(4)]
        n_found = 0
        for cand_n in (4, 5, 6):
            if embeds_order_convexly(eps, pi_cache[cand_n]):
                n_found = cand_n
                break
        req_true(n_found in (4, 5, 6), "n5_range")
        dist_n5[n_found] = dist_n5[n_found] + 1
        sum_n5 = sum_n5 + n_found
    req_true(dist_n5[4] == 6 and dist_n5[5] == 8 and dist_n5[6] == 2, "n5_dist")
    req_eq(sum_n5, 76, "sum_nmin_n5")
    return sum_n4, sum_n5


def eval_boundary_det_and_nested(sz, cover_adj, ideals, weights, vi, vj):
    f11 = 0
    f10 = 0
    f01 = 0
    f00 = 0
    for mask in ideals:
        prod = 1
        for k in range(sz):
            if k == vi or k == vj:
                continue
            if (mask >> k) & 1:
                prod = prod * weights[k]
        has_i = (mask >> vi) & 1
        has_j = (mask >> vj) & 1
        if has_i and has_j:
            f11 = f11 + prod
        elif has_i and (not has_j):
            f10 = f10 + prod
        elif (not has_i) and has_j:
            f01 = f01 + prod
        else:
            f00 = f00 + prod
    det_val = f11 * f00 - f10 * f01

    nested_val = 0
    saw_multi_comp = False
    for a_mask in ideals:
        if ((a_mask >> vi) & 1) or ((a_mask >> vj) & 1):
            continue
        ya_sq = 1
        for k in range(sz):
            if (a_mask >> k) & 1:
                ya_sq = ya_sq * weights[k] * weights[k]
        for b_mask in ideals:
            if (a_mask & b_mask) != a_mask:
                continue
            diff_mask = b_mask & (~a_mask)
            if not (((diff_mask >> vi) & 1) and ((diff_mask >> vj) & 1)):
                continue
            rem = diff_mask
            comp_count = 0
            same_comp = False
            while rem != 0:
                lsb = rem & (-rem)
                start = lsb.bit_length() - 1
                comp_mask = lsb
                queue = [start]
                rem = rem & (~lsb)
                while queue:
                    cur = queue.pop()
                    nbr_bits = cover_adj[cur] & rem
                    while nbr_bits != 0:
                        nb = nbr_bits & (-nbr_bits)
                        nv = nb.bit_length() - 1
                        comp_mask = comp_mask | nb
                        rem = rem & (~nb)
                        nbr_bits = nbr_bits & (~nb)
                        queue.append(nv)
                comp_count = comp_count + 1
                if ((comp_mask >> vi) & 1) and ((comp_mask >> vj) & 1):
                    same_comp = True
            if same_comp:
                if comp_count >= 2:
                    saw_multi_comp = True
                yd = 1
                for k in range(sz):
                    if k != vi and k != vj and ((diff_mask >> k) & 1):
                        yd = yd * weights[k]
                nested_val = nested_val + (1 << (comp_count - 1)) * ya_sq * yd
    return det_val, nested_val, saw_multi_comp


def verify_boundary_determinant():
    e3, _, cov3, dm3, _, _ = build_pi_poset(3)
    ideals3 = enumerate_order_ideals(len(e3), dm3)
    adj3 = [0 for _ in range(len(e3))]
    for i in range(len(e3)):
        for j in range(len(e3)):
            if cov3[i][j] or cov3[j][i]:
                adj3[i] = adj3[i] | (1 << j)
    d3, n3, _ = eval_boundary_det_and_nested(4, adj3, ideals3, [2, 3, 5, 7], 0, 2)
    req_true(d3 == n3 and d3 == 96, "pi3_kdet_96")

    e4, _, cov4, dm4, _, _ = build_pi_poset(4)
    ideals4 = enumerate_order_ideals(len(e4), dm4)
    adj4 = [0 for _ in range(len(e4))]
    for i in range(len(e4)):
        for j in range(len(e4)):
            if cov4[i][j] or cov4[j][i]:
                adj4[i] = adj4[i] | (1 << j)
    w4 = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29]
    multi_seen = False
    for pair_i, pair_j in ((0, 9), (1, 8), (3, 6), (4, 5)):
        d4, n4, mc = eval_boundary_det_and_nested(10, adj4, ideals4, w4, pair_i, pair_j)
        req_eq(d4, n4, "pi4_kdet_nested")
        if mc:
            multi_seen = True
    req_true(multi_seen, "pi4_multicomp_exercised")

    w5 = [2, 3, 5, 7, 11]
    for mask in range(16):
        eps = [1 if ((mask >> b) & 1) else -1 for b in range(4)]
        leq_p = build_oriented_path_poset(eps)
        dm_p = [0 for _ in range(5)]
        for i in range(5):
            for j in range(5):
                if leq_p[i][j]:
                    dm_p[j] = dm_p[j] | (1 << i)
        ideals_p = enumerate_order_ideals(5, dm_p)
        adj_p = [0 for _ in range(5)]
        for k in range(4):
            adj_p[k] = adj_p[k] | (1 << (k + 1))
            adj_p[k + 1] = adj_p[k + 1] | (1 << k)
        dp, np_val, _ = eval_boundary_det_and_nested(5, adj_p, ideals_p, w5, 0, 4)
        req_true(dp == np_val and dp == 105, "a5_monomial_collapse_105")
    return d3, 105


def run_all_math_checks():
    c4, c5 = verify_simplex_asm_counts()
    s4, s5 = verify_convex_path_nmin()
    d3, da5 = verify_boundary_determinant()
    return c4, c5, s4, s5, d3, da5


MUTATIONS = (
    ("M01_poset_ord", "if ui[0] <= uj[0] and ui[1] <= uj[1] and ui[2] >= uj[2] and ui[3] >= uj[3]:", "if ui[0] <= uj[0] and ui[1] <= uj[1] and ui[2] <= uj[2] and ui[3] >= uj[3]:"),
    ("M02_cover_rank", "if rj == ri + 1:", "if rj == ri + 2:"),
    ("M03_ideal_rec", "ans = rec(rem_mask & (~up_masks[v])) + rec(rem_mask & (~down_masks[v]))", "ans = rec(rem_mask & (~up_masks[v])) + rec(rem_mask)"),
    ("M04_pi5_size", "req_eq(len(e5), 20, 'pi5_size')".replace("'", chr(34)), "req_eq(len(e5), 21, 'pi5_size')".replace("'", chr(34))),
    ("M05_asm4_cnt", "req_eq(c4, 42, 'asm4_count')".replace("'", chr(34)), "req_eq(c4, 41, 'asm4_count')".replace("'", chr(34))),
    ("M06_asm5_cnt", "req_eq(c5, 429, 'asm5_count')".replace("'", chr(34)), "req_eq(c5, 428, 'asm5_count')".replace("'", chr(34))),
    ("M07_two_chan_pt", "pt = (p_cur, q_tot - q_cur, p_tot - p_cur, q_cur)", "pt = (p_cur, q_cur, p_tot - p_cur, q_tot - q_cur)"),
    ("M08_convex_mask", "req_eq(int_q5[emb_pts[a]][emb_pts[b]] & (~emb_mask), 0, 'n4_convex')".replace("'", chr(34)), "req_eq(int_q5[emb_pts[a]][emb_pts[b]] & (~emb_mask), 1, 'n4_convex')".replace("'", chr(34))),
    ("M09_sum_n4", "req_eq(sum_n4, 34, 'sum_nmin_n4')".replace("'", chr(34)), "req_eq(sum_n4, 35, 'sum_nmin_n4')".replace("'", chr(34))),
    ("M10_ppmp_excl", "req_true(not embeds_order_convexly([1, 1, -1, 1], pi_cache[4]), 'ppmp_excluded_pi4')".replace("'", chr(34)), "req_true(embeds_order_convexly([1, 1, -1, 1], pi_cache[4]), 'ppmp_excluded_pi4')".replace("'", chr(34))),
    ("M11_n5_dist", "req_true(dist_n5[4] == 6 and dist_n5[5] == 8 and dist_n5[6] == 2, 'n5_dist')".replace("'", chr(34)), "req_true(dist_n5[4] == 7 and dist_n5[5] == 7 and dist_n5[6] == 2, 'n5_dist')".replace("'", chr(34))),
    ("M12_sum_n5", "req_eq(sum_n5, 76, 'sum_nmin_n5')".replace("'", chr(34)), "req_eq(sum_n5, 75, 'sum_nmin_n5')".replace("'", chr(34))),
    ("M13_det_sign", "det_val = f11 * f00 - f10 * f01", "det_val = f11 * f00 + f10 * f01"),
    ("M14_nested_pow2", "nested_val = nested_val + (1 << (comp_count - 1)) * ya_sq * yd", "nested_val = nested_val + ya_sq * yd"),
    ("M15_ya_sq", "ya_sq = ya_sq * weights[k] * weights[k]", "ya_sq = ya_sq * weights[k]"),
    ("M16_same_comp", "if same_comp:", "if not same_comp:"),
    ("M17_pi3_96", "req_true(d3 == n3 and d3 == 96, 'pi3_kdet_96')".replace("'", chr(34)), "req_true(d3 == n3 and d3 == 95, 'pi3_kdet_96')".replace("'", chr(34))),
    ("M18_pi4_nested", "req_eq(d4, n4, 'pi4_kdet_nested')".replace("'", chr(34)), "req_eq(d4, n4 + 1, 'pi4_kdet_nested')".replace("'", chr(34))),
    ("M19_a5_105", "req_true(dp == np_val and dp == 105, 'a5_monomial_collapse_105')".replace("'", chr(34)), "req_true(dp == np_val and dp == 104, 'a5_monomial_collapse_105')".replace("'", chr(34))),
    ("M20_path_up", "while j + 1 < n_len and eps[j] == 1:", "while j + 1 < n_len and eps[j] == -1:"),
)


def run_mutations():
    src = open(__file__, "r", encoding="utf-8").read()
    marker = "MUTATIONS = ("
    pos = src.find(marker)
    req_true(pos > 0, "mutation_marker_missing")
    head = src[:pos]
    tail = src[pos:]
    killed = 0
    env = dict(os.environ)
    env["PYTHONUTF8"] = "0"
    env.pop("PYTHONIOENCODING", None)
    with tempfile.TemporaryDirectory() as td:
        for name, old, new in MUTATIONS:
            req_eq(head.count(old), 1, "mut_anchor_unique_" + name)
            mut_src = head.replace(old, new, 1) + tail
            mp = os.path.join(td, name + ".py")
            with open(mp, "w", encoding="utf-8", newline=chr(10)) as f:
                f.write(mut_src)
            p = subprocess.run([sys.executable, "-B", "-S", mp, "--no-mutations"], capture_output=True, env=env, timeout=25)
            if p.returncode == 0:
                fail("mutation_survived_" + name)
            killed = killed + 1
    return killed


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    c4, c5, s4, s5, d3, da5 = run_all_math_checks()
    if "--no-mutations" in sys.argv:
        return
    killed = run_mutations()
    req_eq(killed, len(MUTATIONS), "mutations_total")
    sys.stdout.write(
        "KOGISO_2612_38378_ASM_VERIFIED" + chr(10)
        + "ASM4=" + str(c4) + " ASM5=" + str(c5) + " SUM_NMIN_N4=" + str(s4) + " SUM_NMIN_N5=" + str(s5) + chr(10)
        + "PI3_KDET=" + str(d3) + " PI4_MULTICOMP=PASS A5_ALL16_COLLAPSE=" + str(da5) + chr(10)
        + "PHYSICAL_MUTATIONS_KILLED=" + str(killed) + "_OF_" + str(len(MUTATIONS)) + chr(10)
    )


if __name__ == "__main__":
    main()
