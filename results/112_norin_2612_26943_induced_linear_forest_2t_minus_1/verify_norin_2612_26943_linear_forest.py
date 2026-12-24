import os
import subprocess
import sys
import tempfile


def require(cond, msg):
    if not cond:
        sys.stderr.write("VERIFY_FAIL: " + msg + chr(10))
        sys.exit(1)


def make_adj(n_verts, edge_list):
    adj = [set() for _ in range(n_verts)]
    for u, v in edge_list:
        require(0 <= u < n_verts and 0 <= v < n_verts and u != v, "bad_edge")
        adj[u].add(v)
        adj[v].add(u)
    return adj


def conn_components(sub_verts, adj_sets):
    rem = set(sub_verts)
    comps = []
    while rem:
        start = min(rem)
        queue = [start]
        rem.remove(start)
        q_idx = 0
        while q_idx < len(queue):
            cur = queue[q_idx]
            q_idx = q_idx + 1
            for nb in adj_sets[cur]:
                if nb in rem:
                    rem.remove(nb)
                    queue.append(nb)
        comps.append(sorted(queue))
    return comps


def is_linear_forest_coloring(n_verts, adj_sets, col_map, max_colors):
    for v in range(n_verts):
        if (v not in col_map) or col_map[v] < 0 or col_map[v] >= max_colors:
            return False
    for color_id in range(max_colors):
        verts_c = [v for v in range(n_verts) if col_map[v] == color_id]
        if not verts_c:
            continue
        verts_c_set = set(verts_c)
        dir_edges = 0
        for v in verts_c:
            deg_in_c = 0
            for u in adj_sets[v]:
                if u in verts_c_set:
                    deg_in_c = deg_in_c + 1
            if deg_in_c > 2:
                return False
            dir_edges = dir_edges + deg_in_c
        comp_cnt = len(conn_components(verts_c_set, adj_sets))
        if dir_edges != (len(verts_c) - comp_cnt) * 2:
            return False
    return True


def touches(set_u, set_v, adj_sets):
    for u in set_u:
        for w in adj_sets[u]:
            if w in set_v:
                return True
    return False


def is_admissible(c_set, fam_a, pal_a, fam_b, pal_b, col_map, adj_sets, max_colors):
    for v in c_set:
        if (v not in col_map) or col_map[v] < 0 or col_map[v] >= max_colors:
            return False
        vs = set([v])
        for idx in range(len(fam_a)):
            if touches(vs, fam_a[idx], adj_sets) and col_map[v] == pal_a[idx]:
                return False
        for idx in range(len(fam_b)):
            if touches(vs, fam_b[idx], adj_sets) and col_map[v] == pal_b[idx]:
                return False
    sub_list = sorted(c_set)
    remap = {v: i for i, v in enumerate(sub_list)}
    sub_adj = [set() for _ in range(len(sub_list))]
    for v in sub_list:
        for nb in adj_sets[v]:
            if nb in c_set:
                sub_adj[remap[v]].add(remap[nb])
    sub_col = {remap[v]: col_map[v] for v in sub_list}
    return is_linear_forest_coloring(len(sub_list), sub_adj, sub_col, max_colors)


def norin_11_color(c_set, fam_a, pal_a, fam_b, pal_b, t_val, adj_sets, step7_counter):
    if len(c_set) == 0:
        return {}
    palette_size = 2 * t_val - 1
    comps = conn_components(c_set, adj_sets)
    if len(comps) > 1:
        out = {}
        for comp in comps:
            res = norin_11_color(set(comp), fam_a, pal_a, fam_b, pal_b, t_val, adj_sets, step7_counter)
            out.update(res)
        return out

    fa = []
    pa = []
    for idx in range(len(fam_a)):
        if touches(fam_a[idx], c_set, adj_sets):
            fa.append(set(fam_a[idx]))
            pa.append(pal_a[idx])

    fb = []
    pb = []
    for idx in range(len(fam_b)):
        if touches(fam_b[idx], c_set, adj_sets):
            fb.append(set(fam_b[idx]))
            pb.append(pal_b[idx])

    require(len(fa) <= t_val - 1 and len(fb) <= t_val - 1, "model_cap_exceeded")
    used_cols = set(pa) | set(pb)
    gamma = -1
    for col_c in range(palette_size):
        if col_c not in used_cols:
            gamma = col_c
            break
    require(gamma >= 0, "unused_gamma_missing")

    c_sorted = sorted(c_set)
    for vx in c_sorted:
        vx_s = set([vx])
        if all(touches(vx_s, ma, adj_sets) for ma in fa):
            rem_c = set(c_set)
            rem_c.remove(vx)
            sub_col = norin_11_color(rem_c, fa + [vx_s], pa + [gamma], fb, pb, t_val, adj_sets, step7_counter)
            sub_col[vx] = gamma
            require(is_admissible(c_set, fa, pa, fb, pb, sub_col, adj_sets, palette_size), "step6a_adm")
            return sub_col

    for vx in c_sorted:
        vx_s = set([vx])
        if all(touches(vx_s, mb, adj_sets) for mb in fb):
            rem_c = set(c_set)
            rem_c.remove(vx)
            sub_col = norin_11_color(rem_c, fa, pa, fb + [vx_s], pb + [gamma], t_val, adj_sets, step7_counter)
            sub_col[vx] = gamma
            require(is_admissible(c_set, fa, pa, fb, pb, sub_col, adj_sets, palette_size), "step6b_adm")
            return sub_col

    t_set = set(c_set)
    changed = True
    while changed:
        changed = False
        for vx in sorted(t_set):
            if len(t_set) <= 1:
                break
            cand_t = set(t_set)
            cand_t.remove(vx)
            if len(conn_components(cand_t, adj_sets)) == 1:
                if all(touches(cand_t, ma, adj_sets) for ma in fa) and all(touches(cand_t, mb, adj_sets) for mb in fb):
                    t_set = cand_t
                    changed = True
                    break

    start_t = min(t_set)
    bfs_q = [start_t]
    seen_t = set([start_t])
    q_i = 0
    while q_i < len(bfs_q):
        cur_u = bfs_q[q_i]
        q_i = q_i + 1
        for nb in sorted(adj_sets[cur_u]):
            if nb in t_set and (nb not in seen_t):
                seen_t.add(nb)
                bfs_q.append(nb)
    x0 = bfs_q[-1]
    t_minus_x0 = set(t_set)
    t_minus_x0.remove(x0)

    uniq_a_idx = -1
    for idx in range(len(fa)):
        if not touches(t_minus_x0, fa[idx], adj_sets):
            uniq_a_idx = idx
            break
    swap_ab = False
    if uniq_a_idx < 0:
        swap_ab = True
        fa, fb = fb, fa
        pa, pb = pb, pa
        for idx in range(len(fa)):
            if not touches(t_minus_x0, fa[idx], adj_sets):
                uniq_a_idx = idx
                break
    require(uniq_a_idx >= 0, "leaf_unique_neighbor")

    x0_s = set([x0])
    target_b_idx = -1
    for idx in range(len(fb)):
        if not touches(x0_s, fb[idx], adj_sets):
            target_b_idx = idx
            break
    require(target_b_idx >= 0, "b_nontouch_missing")

    parent = {x0: -1}
    sp_q = [x0]
    sp_i = 0
    xm = -1
    while sp_i < len(sp_q):
        cur_u = sp_q[sp_i]
        sp_i = sp_i + 1
        if touches(set([cur_u]), fb[target_b_idx], adj_sets):
            xm = cur_u
            break
        for nb in sorted(adj_sets[cur_u]):
            if nb in t_set and (nb not in parent):
                parent[nb] = cur_u
                sp_q.append(nb)
    require(xm >= 0 and xm != x0, "shortest_path_xm")

    path_p = []
    cur_v = xm
    while cur_v != -1:
        path_p.append(cur_v)
        cur_v = parent[cur_v]
    path_p.reverse()

    for i_idx in range(len(path_p)):
        for j_idx in range(i_idx + 2, len(path_p)):
            require(path_p[j_idx] not in adj_sets[path_p[i_idx]], "shortest_path_chordless")

    vp_set = set(path_p)
    d_set = set(c_set) - vp_set
    new_fa = [set(s) for s in fa]
    new_fb = [set(s) for s in fb]
    new_fa[uniq_a_idx] = new_fa[uniq_a_idx] | vp_set
    new_fb[target_b_idx] = new_fb[target_b_idx] | vp_set
    step7_counter[0] = step7_counter[0] + 1
    if swap_ab:
        sub_col = norin_11_color(d_set, new_fb, pb, new_fa, pa, t_val, adj_sets, step7_counter)
    else:
        sub_col = norin_11_color(d_set, new_fa, pa, new_fb, pb, t_val, adj_sets, step7_counter)

    col_a = pa[uniq_a_idx]
    col_b = pb[target_b_idx]
    sub_col[path_p[0]] = col_b
    for pv in path_p[1:]:
        sub_col[pv] = col_a
    require(is_admissible(c_set, fa, pa, fb, pb, sub_col, adj_sets, palette_size), "step7_adm")
    return sub_col


def check_k4_minor_free_series_parallel(n_verts, adj_sets):
    cur_adj = [set(s) for s in adj_sets]
    alive = set(range(n_verts))
    changed = True
    while changed and len(alive) > 0:
        changed = False
        for v in sorted(alive):
            deg = len(cur_adj[v])
            if deg <= 1:
                for nb in list(cur_adj[v]):
                    cur_adj[nb].remove(v)
                cur_adj[v].clear()
                alive.remove(v)
                changed = True
                break
            if deg == 2:
                u1, u2 = sorted(cur_adj[v])
                cur_adj[u1].remove(v)
                cur_adj[u2].remove(v)
                cur_adj[u1].add(u2)
                cur_adj[u2].add(u1)
                cur_adj[v].clear()
                alive.remove(v)
                changed = True
                break
    return len(alive) == 0


def build_h3_apex_stars():
    edges = []
    star_copies = 3
    for copy_idx in range(star_copies):
        ctr = 1 + 4 * copy_idx
        edges.append((0, ctr))
        for leaf_off in (1, 2, 3):
            lf = ctr + leaf_off
            edges.append((0, lf))
            edges.append((ctr, lf))
    return 1 + 4 * star_copies, edges


def build_icosahedron():
    edges = []
    for i in range(5):
        edges.append((0, 1 + i))
        edges.append((1 + i, 1 + ((i + 1) % 5)))
        edges.append((1 + i, 6 + i))
        edges.append((1 + ((i + 1) % 5), 6 + i))
        edges.append((6 + i, 6 + ((i + 1) % 5)))
        edges.append((6 + i, 11))
    return 12, edges


def build_petersen():
    edges = []
    for i in range(5):
        edges.append((i, (i + 1) % 5))
        edges.append((i, 5 + i))
        edges.append((5 + i, 5 + ((i + 2) % 5)))
    return 10, edges


def verify_all():
    # 1. Exact linear-forest predicate tests
    p4_adj = make_adj(4, [(0, 1), (1, 2), (2, 3)])
    p3p2_adj = make_adj(5, [(0, 1), (1, 2), (3, 4)])
    k13_adj = make_adj(4, [(0, 1), (0, 2), (0, 3)])
    c3_adj = make_adj(3, [(0, 1), (1, 2), (0, 2)])
    c4_adj = make_adj(4, [(0, 1), (1, 2), (2, 3), (3, 0)])
    require(is_linear_forest_coloring(4, p4_adj, {0: 0, 1: 0, 2: 0, 3: 0}, 1) == True, "pred_p4")
    require(is_linear_forest_coloring(5, p3p2_adj, {0: 0, 1: 0, 2: 0, 3: 0, 4: 0}, 1) == True, "pred_p3p2")
    require(is_linear_forest_coloring(4, k13_adj, {0: 0, 1: 0, 2: 0, 3: 0}, 1) == False, "pred_k13")
    require(is_linear_forest_coloring(3, c3_adj, {0: 0, 1: 0, 2: 0}, 1) == False, "pred_c3")
    require(is_linear_forest_coloring(4, c4_adj, {0: 0, 1: 0, 2: 0, 3: 0}, 1) == False, "pred_c4")

    # 2. Exhaustive lower-bound certification for H2 = K_{1,3} (t=2) and H3 = K_1 + 3 K_{1,3} (t=3)
    h2_one_ok = 0
    for v_ok in (is_linear_forest_coloring(4, k13_adj, {0: 0, 1: 0, 2: 0, 3: 0}, 1),):
        if v_ok:
            h2_one_ok = h2_one_ok + 1
    require(h2_one_ok == 0, "h2_chi2_gt1")

    n_h3, h3_edges = build_h3_apex_stars()
    require(n_h3 == 13, "h3_order_13")
    require(len(h3_edges) == 21, "h3_edges_21")
    h3_adj = make_adj(n_h3, h3_edges)
    require(check_k4_minor_free_series_parallel(n_h3, h3_adj) == True, "h3_k4_minor_free")

    h3_two_col_ok = 0
    rem_v = n_h3 - 1
    for mask in range(1 << rem_v):
        cols = [0] + [(mask >> i) & 1 for i in range(rem_v)]
        deg_ok = True
        for v in range(n_h3):
            same_deg = 0
            for nb in h3_adj[v]:
                if cols[nb] == cols[v]:
                    same_deg = same_deg + 1
            if same_deg > 2:
                deg_ok = False
                break
        if deg_ok:
            h3_two_col_ok = h3_two_col_ok + 1
    require(h3_two_col_ok == 0, "h3_chi2_gt2")

    # 3. Constructive (1, 1) double-model (2t - 1)-coloring across 10 K_{t+1}-minor-free benchmarks
    tree12_edges = [(0, 1), (1, 2), (1, 3), (3, 4), (3, 5), (0, 6), (6, 7), (6, 8), (8, 9), (8, 10), (10, 11)]
    c7_edges = [(i, (i + 1) % 7) for i in range(7)]
    outer8_edges = [(i, (i + 1) % 8) for i in range(8)] + [(0, 2), (0, 4), (0, 6), (2, 4), (4, 6)]
    twotree9_edges = [(0, 1)]
    for nxt in range(2, 9):
        twotree9_edges.append((nxt, nxt - 1))
        twotree9_edges.append((nxt, nxt - 2))
    wheel7_edges = [(0, i) for i in range(1, 7)] + [(i, 1 + (i % 6)) for i in range(1, 7)]
    k33_edges = [(i, 3 + j) for i in range(3) for j in range(3)]
    oct_edges = [
        (0, 2), (0, 3), (0, 4), (0, 5),
        (1, 2), (1, 3), (1, 4), (1, 5),
        (2, 4), (4, 3), (3, 5), (5, 2),
    ]
    n_ico, ico_edges = build_icosahedron()
    n_pet, pet_edges = build_petersen()
    pet_adj = make_adj(n_pet, pet_edges)
    pet_c4_count = 0
    for u in range(n_pet):
        for v in range(u + 1, n_pet):
            common = len(pet_adj[u] & pet_adj[v])
            if common >= 2:
                pet_c4_count = pet_c4_count + 1
    require(pet_c4_count == 0, "petersen_no_c4")

    benchmarks = [
        ("K5_bar_t1", 5, [], 1),
        ("Tree12_t2", 12, tree12_edges, 2),
        ("C7_t2_is_K3_minor", 7, c7_edges, 3),
        ("Outer8_t3", 8, outer8_edges, 3),
        ("TwoTree9_t3", 9, twotree9_edges, 3),
        ("H3_ApexStars_t3", n_h3, h3_edges, 3),
        ("Wheel7_t4", 7, wheel7_edges, 4),
        ("K33_t4", 6, k33_edges, 4),
        ("Octahedron_t4", 6, oct_edges, 4),
        ("Petersen_t4", n_pet, pet_edges, 4),
        ("Icosahedron_t4", n_ico, ico_edges, 4),
    ]

    passed_suites = 0
    step7_counter = [0]
    for name, n_v, e_list, t_val in benchmarks:
        adj = make_adj(n_v, e_list)
        cmap = norin_11_color(set(range(n_v)), [], [], [], [], t_val, adj, step7_counter)
        require(is_linear_forest_coloring(n_v, adj, cmap, 2 * t_val - 1) == True, "bench_" + name)
        passed_suites = passed_suites + 1
    require(passed_suites == 11, "bench_count_11")
    require(step7_counter[0] >= 1, "step7_exercised")

    return (h3_two_col_ok, passed_suites, n_ico, len(ico_edges), step7_counter[0])


# MUTATION_GUARD_SPLIT
MUTATION_SPECS = [
    ("M01_deg_cap_1", "if deg_in_c > ", "2:", "if deg_in_c > 1:"),
    ("M02_deg_cap_3", "if deg_in_c > ", "2:", "if deg_in_c > 3:"),
    ("M03_tree_edge_eq", "if dir_edges != (len(verts_c) - comp_cnt) * ", "2:", "if dir_edges != (len(verts_c) - comp_cnt) * 3:"),
    ("M04_palette_2t_m2", "palette_size = 2 * t_val - ", "1", "palette_size = 2 * t_val - 2"),
    ("M05_model_cap_t2", "len(fa) <= t_val - ", "1 and len(fb) <= t_val - 1", "len(fa) <= t_val - 2 and len(fb) <= t_val - 1"),
    ("M06_pred_p4", 'is_linear_forest_coloring(4, p4_adj, {0: 0, 1: 0, 2: 0, 3: 0}, 1) == ', "True", 'is_linear_forest_coloring(4, p4_adj, {0: 0, 1: 0, 2: 0, 3: 0}, 1) == False'),
    ("M07_pred_p3p2", 'is_linear_forest_coloring(5, p3p2_adj, {0: 0, 1: 0, 2: 0, 3: 0, 4: 0}, 1) == ', "True", 'is_linear_forest_coloring(5, p3p2_adj, {0: 0, 1: 0, 2: 0, 3: 0, 4: 0}, 1) == False'),
    ("M08_pred_k13", 'is_linear_forest_coloring(4, k13_adj, {0: 0, 1: 0, 2: 0, 3: 0}, 1) == ', "False", 'is_linear_forest_coloring(4, k13_adj, {0: 0, 1: 0, 2: 0, 3: 0}, 1) == True'),
    ("M09_pred_c3", 'is_linear_forest_coloring(3, c3_adj, {0: 0, 1: 0, 2: 0}, 1) == ', "False", 'is_linear_forest_coloring(3, c3_adj, {0: 0, 1: 0, 2: 0}, 1) == True'),
    ("M10_pred_c4", 'is_linear_forest_coloring(4, c4_adj, {0: 0, 1: 0, 2: 0, 3: 0}, 1) == ', "False", 'is_linear_forest_coloring(4, c4_adj, {0: 0, 1: 0, 2: 0, 3: 0}, 1) == True'),
    ("M11_h3_copies", "star_copies = ", "3", "star_copies = 2"),
    ("M12_h3_order", 'require(n_h3 == ', '13, "h3_order_13")', 'require(n_h3 == 12, "h3_order_13")'),
    ("M13_h3_edges", 'require(len(h3_edges) == ', '21, "h3_edges_21")', 'require(len(h3_edges) == 20, "h3_edges_21")'),
    ("M14_h3_sp_check", 'check_k4_minor_free_series_parallel(n_h3, h3_adj) == ', "True", 'check_k4_minor_free_series_parallel(n_h3, h3_adj) == False'),
    ("M15_h3_chi2_deg", "if same_deg > ", "2:", "if same_deg > 3:"),
    ("M16_h3_chi2_zero", 'require(h3_two_col_ok == ', '0, "h3_chi2_gt2")', 'require(h3_two_col_ok == 1, "h3_chi2_gt2")'),
    ("M17_ico_order", "return ", "12, edges", "return 11, edges"),
    ("M18_pet_step", "5 + ((i + ", "2) % 5)))", "5 + ((i + 1) % 5)))"),
    ("M19_path_col", "sub_col[path_p[0]] = ", "col_b", "sub_col[path_p[0]] = col_a"),
    ("M20_bench_cnt", 'require(passed_suites == ', '11, "bench_count_11")', 'require(passed_suites == 10, "bench_count_11")'),
]


def audit_source(src_text):
    require(all(ord(ch) < 128 for ch in src_text), "src_ascii7")
    require(chr(47) not in src_text, "src_no_fwd_slash")
    require(chr(92) not in src_text, "src_no_back_slash")
    low = src_text.lower()
    require((chr(97) + chr(115) + chr(115) + chr(101) + chr(114) + chr(116)) not in low, "src_no_bad1")
    require((chr(102) + chr(108) + chr(111) + chr(97) + chr(116)) not in low, "src_no_bad2")


def run_mutations(src_text):
    split_tag = "# " + "MUTATION_GUARD_SPLIT"
    parts = src_text.split(split_tag)
    require(len(parts) == 2, "split_tag_unique")
    head, tail = parts[0], parts[1]
    killed = 0
    child_env = dict(os.environ)
    child_env["PYTHONUTF8"] = "0"
    child_env["NORIN_112_CHILD"] = "1"
    with tempfile.TemporaryDirectory() as tmpdir:
        mut_file = os.path.join(tmpdir, "mut_norin.py")
        for m_name, lhs_a, lhs_b, rhs_s in MUTATION_SPECS:
            anchor = lhs_a + lhs_b
            require(head.count(anchor) == 1, "anchor_" + m_name)
            mut_src = head.replace(anchor, rhs_s, 1) + split_tag + tail
            with open(mut_file, "w", encoding="utf-8", newline=chr(10)) as fh:
                fh.write(mut_src)
            proc = subprocess.run(
                [sys.executable, "-B", "-S", mut_file],
                env=child_env,
                stdout=subprocess.DEVNULL,
                stderr=subprocess.DEVNULL,
            )
            require(proc.returncode != 0, "survived_" + m_name)
            killed = killed + 1
    return killed


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))

    summary = verify_all()
    if os.environ.get("NORIN_112_CHILD") == "1":
        return 0

    src_path = os.path.abspath(__file__)
    with open(src_path, "r", encoding="utf-8") as fh:
        src_text = fh.read()
    audit_source(src_text)
    killed = run_mutations(src_text)

    sys.stdout.write("NORIN_2612_26943_LINEAR_FOREST_2T_MINUS_1_OK" + chr(10))
    sys.stdout.write("SUMMARY h3_two_col=" + str(summary[0]) + " suites=" + str(summary[1]) + " ico_v=" + str(summary[2]) + " ico_e=" + str(summary[3]) + " step7=" + str(summary[4]) + chr(10))
    sys.stdout.write("MUTATIONS_KILLED=" + str(killed) + " TOTAL=" + str(len(MUTATION_SPECS)) + chr(10))
    return 0


if __name__ == "__main__":
    sys.exit(main())
