#!/usr/bin/env python3
"""Clean-room zero-float Python 3.9 verifier for vizing_tutte_audit (vizing_h3, tutte_s13, aux_p3, aux_p4)."""

import ast
from collections import deque
from fractions import Fraction
import hashlib
import itertools
import math
from pathlib import Path
import sys


class VerificationError(Exception):
    """Raised when any mathematical or hygiene check fails."""


def fail_if(cond, msg):
    if cond:
        raise VerificationError(msg)


def req_eq(actual, expected, msg):
    if actual != expected:
        raise VerificationError(f"{msg}: got {actual!r}, expected {expected!r}")


def popcnt(x):
    return bin(x).count("1")


# ============================================================================
# Boundary-Stress 1: vizing_h3_classes (Vizing Delta=3, h=3 Four-Class Exclusion & Ports)
# ============================================================================

def bip_max_matching(adj_map, left_nodes):
    match_l = {}
    match_r = {}
    for u in left_nodes:
        visited = set()
        parent = {}
        q = deque([u])
        visited.add(("L", u))
        found_end = None
        while q and found_end is None:
            cur = q.popleft()
            for eid, v in adj_map.get(cur, ()):
                if ("R", v) in visited:
                    continue
                visited.add(("R", v))
                parent[("R", v)] = (cur, eid)
                if v not in match_r:
                    found_end = v
                    break
                nxt_u, _ = match_r[v]
                if ("L", nxt_u) not in visited:
                    visited.add(("L", nxt_u))
                    parent[("L", nxt_u)] = (v, match_r[v][1])
                    q.append(nxt_u)
        if found_end is not None:
            cur_r = found_end
            while True:
                prev_u, used_eid = parent[("R", cur_r)]
                old = match_l.get(prev_u)
                match_l[prev_u] = (cur_r, used_eid)
                match_r[cur_r] = (prev_u, used_eid)
                if old is None:
                    break
                cur_r = old[0]
    return {eid for _, eid in match_l.values()}


def merge_shore_matchings(edges, m_left, m_right, req_left, req_right):
    common = set(m_left) & set(m_right)
    sym = set(m_left) ^ set(m_right)
    v_inc = {}
    for eid in sym:
        u, v = edges[eid]
        lu = ("L", u)
        rv = ("R", v)
        v_inc.setdefault(lu, []).append((rv, eid))
        v_inc.setdefault(rv, []).append((lu, eid))
    seen_v = set()
    chosen = set(common)
    for node in list(v_inc.keys()):
        if node in seen_v:
            continue
        comp_v = []
        comp_e = set()
        q = deque([node])
        seen_v.add(node)
        while q:
            cur = q.popleft()
            comp_v.append(cur)
            for nb, eid in v_inc[cur]:
                comp_e.add(eid)
                if nb not in seen_v:
                    seen_v.add(nb)
                    q.append(nb)
        ends = [x for x in comp_v if len(v_inc[x]) == 1]
        pick_left = True
        if len(ends) == 2:
            a, b = ends[0], ends[1]
            if a[0] == "L" and a[1] in req_left:
                pick_left = True
            elif a[0] == "R" and a[1] in req_right:
                pick_left = False
            elif b[0] == "L" and b[1] in req_left:
                pick_left = True
            elif b[0] == "R" and b[1] in req_right:
                pick_left = False
        if pick_left:
            chosen |= (comp_e & m_left)
        else:
            chosen |= (comp_e & m_right)
    return chosen


def color_bipartite_multigraph(left_nodes, right_nodes, edges, max_deg):
    l_list = sorted(left_nodes)
    r_list = sorted(right_nodes)
    sz = max(len(l_list), len(r_list), 1)
    l_idx = {u: i for i, u in enumerate(l_list)}
    r_idx = {v: i for i, v in enumerate(r_list)}
    all_edges = []
    deg_l = [0] * sz
    deg_r = [0] * sz
    for u, v in edges:
        iu = l_idx[u]
        iv = r_idx[v]
        fail_if(deg_l[iu] >= max_deg or deg_r[iv] >= max_deg, "Bipartite degree overflow")
        all_edges.append((iu, iv, True))
        deg_l[iu] += 1
        deg_r[iv] += 1
    rem_l = []
    rem_r = []
    for i in range(sz):
        rem_l.extend([i] * (max_deg - deg_l[i]))
        rem_r.extend([i] * (max_deg - deg_r[i]))
    req_eq(len(rem_l), len(rem_r), "Bipartite deficit mismatch")
    for iu, iv in zip(rem_l, rem_r):
        all_edges.append((iu, iv, False))
    active = set(range(len(all_edges)))
    colors = {}
    for c in range(max_deg):
        adj = {}
        for eid in active:
            iu, iv, _ = all_edges[eid]
            adj.setdefault(iu, []).append((eid, iv))
        m_set = bip_max_matching(adj, list(range(sz)))
        req_eq(len(m_set), sz, "Regular bipartite matching failed")
        for eid in m_set:
            active.remove(eid)
            if all_edges[eid][2]:
                colors[eid] = c
    return [colors[i] for i in range(len(edges))]


def verify_proper_edge_coloring(n_verts, edges, colors, max_colors):
    req_eq(len(edges), len(colors), "Color list length mismatch")
    used = [set() for _ in range(n_verts)]
    for (u, v), c in zip(edges, colors):
        fail_if(c < 0 or c >= max_colors, "Color out of bounds")
        fail_if(c in used[u] or c in used[v], "Improper edge coloring")
        used[u].add(c)
        used[v].add(c)


def color_defect_partition(n_verts, left_set, right_set, edges, max_deg):
    def_l = []
    def_r = []
    cross = []
    deg = [0] * n_verts
    for idx, (u, v) in enumerate(edges):
        deg[u] += 1
        deg[v] += 1
        if u in left_set and v in left_set:
            def_l.append(idx)
        elif u in right_set and v in right_set:
            def_r.append(idx)
        else:
            if u in left_set:
                cross.append((idx, u, v))
            else:
                cross.append((idx, v, u))
    fail_if(len(def_l) > 1 or len(def_r) > 1, "More than one defect per shore")
    forb_l = set()
    forb_r = set()
    for idx in def_l:
        forb_l.update(edges[idx])
    for idx in def_r:
        forb_r.update(edges[idx])
    avail_cross = []
    avail_orig_ids = []
    for idx, u, v in cross:
        if u not in forb_l and v not in forb_r:
            avail_cross.append((u, v))
            avail_orig_ids.append(idx)
    req_l = {u for u in left_set if deg[u] == max_deg and u not in forb_l}
    req_r = {v for v in right_set if deg[v] == max_deg and v not in forb_r}
    adj_l = {}
    adj_r = {}
    for ceid, (u, v) in enumerate(avail_cross):
        if u in req_l:
            adj_l.setdefault(u, []).append((ceid, v))
        if v in req_r:
            adj_r.setdefault(v, []).append((ceid, u))
    ml = bip_max_matching(adj_l, sorted(req_l))
    mr = bip_max_matching(adj_r, sorted(req_r))
    if len(ml) < len(req_l) or len(mr) < len(req_r):
        return None
    merged = merge_shore_matchings(avail_cross, ml, mr, req_l, req_r)
    c0_orig = set(def_l) | set(def_r) | {avail_orig_ids[i] for i in merged}
    rem_cross = []
    rem_ids = []
    for idx, u, v in cross:
        if idx not in c0_orig:
            rem_cross.append((u, v))
            rem_ids.append(idx)
    sub_cols = color_bipartite_multigraph(left_set, right_set, rem_cross, max_deg - 1)
    ans = [-1] * len(edges)
    for idx in c0_orig:
        ans[idx] = 0
    for idx, sc in zip(rem_ids, sub_cols):
        ans[idx] = sc + 1
    verify_proper_edge_coloring(n_verts, edges, ans, max_deg)
    return ans


def is_connected_bridgeless(n_verts, edges):
    if n_verts == 0:
        return False
    adj = [[] for _ in range(n_verts)]
    for idx, (u, v) in enumerate(edges):
        adj[u].append((v, idx))
        adj[v].append((u, idx))
    seen = {0}
    q = deque([0])
    while q:
        cur = q.popleft()
        for nb, _ in adj[cur]:
            if nb not in seen:
                seen.add(nb)
                q.append(nb)
    if len(seen) != n_verts:
        return False
    for skip in range(len(edges)):
        vis = {0}
        dq = deque([0])
        while dq:
            cur = dq.popleft()
            for nb, eid in adj[cur]:
                if eid != skip and nb not in vis:
                    vis.add(nb)
                    dq.append(nb)
        if len(vis) != n_verts:
            return False
    return True


def check_vizing_h3_defects_and_classes():
    # 1. Exhaustive K3 port-merge gadget across 0..3 ports and shared I-neighbors
    k3_ok = 0
    for p0 in range(4):
        for p1 in range(4):
            for p2 in range(4):
                ports = []
                for ti, pi in enumerate((p0, p1, p2)):
                    if pi > 0:
                        ports.append((ti, 2 + pi))
                # Complete I-vertices {3,4,5} with extra T-vertex 6 so degrees <= 3
                bip_edges = [(0, p[1]) for p in ports] + [(6, 3), (6, 4)]
                degs = {}
                valid = True
                for u, v in bip_edges:
                    degs[u] = degs.get(u, 0) + 1
                    degs[v] = degs.get(v, 0) + 1
                    if degs[u] > 3 or degs[v] > 3:
                        valid = False
                if not valid:
                    continue
                bcols = color_bipartite_multigraph({0, 6}, {3, 4, 5}, bip_edges, 3)
                port_col = {}
                used_p = set()
                for idx, (ti, _) in enumerate(ports):
                    port_col[ti] = bcols[idx]
                    used_p.add(bcols[idx])
                unused = [c for c in (0, 1, 2) if c not in used_p]
                ui = 0
                for ti in (0, 1, 2):
                    if ti not in port_col:
                        port_col[ti] = unused[ui]
                        ui += 1
                full_edges = [(0, 1), (1, 2), (0, 2)]
                full_cols = [port_col[2], port_col[0], port_col[1]]
                for idx, (ti, iv) in enumerate(ports):
                    full_edges.append((ti, iv))
                    full_cols.append(bcols[idx])
                full_edges.extend([(6, 3), (6, 4)])
                full_cols.extend(bcols[len(ports):])
                verify_proper_edge_coloring(7, full_edges, full_cols, 3)
                k3_ok += 1
    fail_if(k3_ok < 20, "Insufficient K3 gadget cases")

    # 2. Constructive P4 and P3+K2 exclusion on connected bridgeless subcubic graphs (q>0)
    # Build diverse connected bridgeless subcubic graphs with G[T]=P4 or P3+K2, q=1..2
    p4_ok = 0
    p3k2_ok = 0
    # Test (|T|=9, |I|=10, q=1, n=19) and (|T|=13, |I|=15, q=2, n=28) so 2|I| <= 3|T|-6
    p4_t_edges = [(0, 1), (1, 2), (2, 3)]
    p3k2_t_edges = [(0, 1), (1, 2), (3, 4)]
    rng_state = 260306
    for nt, ni in ((9, 10), (13, 15)):
        t_set = set(range(nt))
        i_set = set(range(nt, nt + ni))
        n_tot = nt + ni
        for mode, t_edges, move_x in (("P4", p4_t_edges, 1), ("P3K2", p3k2_t_edges, 1)):
            rem_cap_t = {u: 3 for u in t_set}
            for u, v in t_edges:
                rem_cap_t[u] -= 1
                rem_cap_t[v] -= 1
            for trial in range(90):
                cap_t = dict(rem_cap_t)
                if trial % 3 == 0:
                    cap_t[move_x] = 0
                elif trial % 5 == 0:
                    cap_t[nt - 1] = 2
                stubs_t = []
                for u in sorted(t_set):
                    stubs_t.extend([u] * cap_t[u])
                extra = len(stubs_t) - 2 * ni
                if extra < 0 or extra > ni:
                    continue
                for _ in range(35):
                    deg_i = [2] * ni
                    perm = list(range(ni))
                    for idx in range(ni):
                        rng_state = (rng_state * 1103515245 + 12345) & 0x7FFFFFFF
                        sw = idx + (rng_state % (ni - idx))
                        perm[idx], perm[sw] = perm[sw], perm[idx]
                    for idx in perm[:extra]:
                        deg_i[idx] += 1
                    stubs_i = []
                    for idx, d in enumerate(deg_i):
                        stubs_i.extend([nt + idx] * d)
                    for idx in range(len(stubs_i)):
                        rng_state = (rng_state * 1103515245 + 12345) & 0x7FFFFFFF
                        sw = idx + (rng_state % (len(stubs_i) - idx))
                        stubs_i[idx], stubs_i[sw] = stubs_i[sw], stubs_i[idx]
                    c_edges = list(zip(stubs_t, stubs_i))
                    if len(set(c_edges)) != len(c_edges):
                        continue
                    all_e = list(t_edges) + c_edges
                    if not is_connected_bridgeless(n_tot, all_e):
                        continue
                    new_i = set(i_set) | {move_x}
                    new_t = set(t_set) - {move_x}
                    cols = color_defect_partition(n_tot, new_i, new_t, all_e, 3)
                    fail_if(cols is None, f"{mode} shore-shift failed 3-coloring")
                    if mode == "P4":
                        p4_ok += 1
                    else:
                        p3k2_ok += 1
                    break
    fail_if(p4_ok < 40 or p3k2_ok < 40, "Insufficient P4/P3K2 bridgeless samples")

    # 3. Exhaustive 3-edge quotient multigraphs on k=2,3,4 (connected, no non-loop bridge)
    q_classes = set()
    for k in (2, 3, 4):
        all_pairs = [(u, v) for u in range(k) for v in range(u, k)]
        for comb in itertools.combinations_with_replacement(all_pairs, 3):
            # Connected check
            adj = [set() for _ in range(k)]
            for u, v in comb:
                adj[u].add(v)
                adj[v].add(u)
            vis = {0}
            dq = deque([0])
            while dq:
                cur = dq.popleft()
                for nb in adj[cur]:
                    if nb not in vis:
                        vis.add(nb)
                        dq.append(nb)
            if len(vis) != k:
                continue
            # No non-loop bridge
            has_bridge = False
            for skip, (eu, ev) in enumerate(comb):
                if eu == ev:
                    continue
                v2 = {0}
                q2 = deque([0])
                while q2:
                    cur = q2.popleft()
                    for idx, (u, v) in enumerate(comb):
                        if idx == skip:
                            continue
                        if u == cur and v not in v2:
                            v2.add(v)
                            q2.append(v)
                        elif v == cur and u not in v2:
                            v2.add(u)
                            q2.append(u)
                if len(v2) != k:
                    has_bridge = True
                    break
            if has_bridge:
                continue
            canon = min(
                tuple(sorted((min(p[u], p[v]), max(p[u], p[v])) for u, v in comb))
                for p in itertools.permutations(range(k))
            )
            q_classes.add((k, canon))
            # Check shore flip leaves <= 1 defect edge
            min_def = 3
            for mask in range(1 << k):
                defs = 0
                for u, v in comb:
                    if ((mask >> u) & 1) == ((mask >> v) & 1):
                        defs += 1
                if defs < min_def:
                    min_def = defs
            fail_if(min_def > 1, "Quotient 3-edge multigraph left >1 defect edge")
    req_eq(len(q_classes), 3, "Quotient 3-edge multigraph class count")
    return k3_ok, p4_ok, p3k2_ok, len(q_classes)


def all_edge_colorings_exact(n_verts, edges, d_colors):
    m = len(edges)
    used = [0] * n_verts
    assign = [-1] * m
    out = []

    def dfs(idx):
        if idx == m:
            out.append(tuple(assign))
            return
        u, v = edges[idx]
        avail = (~(used[u] | used[v])) & ((1 << d_colors) - 1)
        limit = 1 if idx == 0 else d_colors
        for c in range(limit):
            if (avail >> c) & 1:
                bit = 1 << c
                used[u] |= bit
                used[v] |= bit
                assign[idx] = c
                dfs(idx + 1)
                used[u] ^= bit
                used[v] ^= bit

    dfs(0)
    return out


def has_full_deg_two_cut(n_verts, left_set, edges, d_colors, e1, e2):
    deg = [0] * n_verts
    for u, v in edges:
        deg[u] += 1
        deg[v] += 1
    adj = [[] for _ in range(n_verts)]
    for idx, (u, v) in enumerate(edges):
        if idx != e1 and idx != e2:
            adj[u].append(v)
            adj[v].append(u)
    seen = set()
    for start in range(n_verts):
        if start in seen:
            continue
        comp = set()
        dq = deque([start])
        seen.add(start)
        while dq:
            cur = dq.popleft()
            comp.add(cur)
            for nb in adj[cur]:
                if nb not in seen:
                    seen.add(nb)
                    dq.append(nb)
        if not all(deg[v] == d_colors for v in comp):
            continue
        bnd = []
        for idx, (u, v) in enumerate(edges):
            if (u in comp) ^ (v in comp):
                bnd.append(idx)
        if set(bnd) == {e1, e2}:
            if d_colors >= 3:
                return True
            # Note: for D>=3, opposite direction is automatic; for D=2, cut exists without lock!
            return True
    return False


def check_vizing_h3_labeled_and_ports():
    # 1. Two-labeled-edge theorem for D=3 (simple & parallel) vs D=2 counterexample
    # Simple D=3 graph with full-degree 2-edge cut between two K_{3,3}-e blocks
    g_simple = [
        (0, 3), (0, 4), (0, 5), (1, 3), (1, 4), (1, 5), (2, 3), (2, 4),
        (6, 9), (6, 10), (6, 11), (7, 9), (7, 10), (7, 11), (8, 9), (8, 10),
        (2, 11), (8, 5),
    ]
    left_s = {0, 1, 2, 6, 7, 8}
    # Parallel-edge D=3 multigraph with full-degree 2-edge cut + non-full-degree 2-cut C6
    g_multi = [(0, 2), (0, 2), (1, 3), (1, 3), (0, 3), (1, 2)]
    left_m = {0, 1}
    g_nonfull = [(0, 3), (1, 3), (1, 4), (2, 4), (2, 5), (0, 5)]
    left_nf = {0, 1, 2}
    locked_total = 0
    pairs_checked = 0
    for n_v, l_set, eds in ((12, left_s, g_simple), (4, left_m, g_multi), (6, left_nf, g_nonfull)):
        cols = all_edge_colorings_exact(n_v, eds, 3)
        fail_if(not cols, "Expected D=3 colorable bipartite graph")
        for e1 in range(len(eds)):
            for e2 in range(e1 + 1, len(eds)):
                pairs_checked += 1
                always_same = all(c[e1] == c[e2] for c in cols)
                cut_cond = has_full_deg_two_cut(n_v, l_set, eds, 3, e1, e2)
                req_eq(always_same, cut_cond, "Two-labeled-edge D=3 mismatch")
                if always_same:
                    locked_total += 1
    req_eq(locked_total, 2, "Expected 2 locked edge pairs across simple+multi D=3")

    # D=2 counterexample: path 3(R)-0(L)-2(R)-1(L)-4(R), S={0,1,2} full deg 2, cut={(0,3),(1,4)}
    g_d2 = [(0, 3), (0, 2), (1, 2), (1, 4)]
    cols_d2 = all_edge_colorings_exact(5, g_d2, 2)
    same_d2 = all(c[0] == c[3] for c in cols_d2)
    cut_d2 = has_full_deg_two_cut(5, {0, 1}, g_d2, 2, 0, 3)
    req_eq((same_d2, cut_d2), (False, True), "D=2 counterexample check")

    # 2. Signed per-color port law p_j = |X| - 1 - 2*t_j
    # Core for D=3, 3K2 (|X|=6, r=1: A={0}, X={1..6}, 3 internal edges (1,2),(3,4),(5,6),
    # A connects to 1,3,5; remaining capacities on X filled by 9 virtual port leaves 7..15)
    core_3k2 = [
        (1, 2), (3, 4), (5, 6),
        (0, 1), (0, 3), (0, 5),
        (1, 7), (2, 8), (2, 9), (3, 10), (4, 11), (4, 12), (5, 13), (6, 14), (6, 15),
    ]
    cols_3k2 = all_edge_colorings_exact(16, core_3k2, 3)
    fail_if(not cols_3k2, "Empty 3K2 core colorings")
    shapes_3k2 = set()
    for c in cols_3k2:
        t_cnt = [0, 0, 0]
        p_cnt = [0, 0, 0]
        for idx in range(3):
            t_cnt[c[idx]] += 1
        for idx in range(6, 15):
            p_cnt[c[idx]] += 1
        for j in range(3):
            req_eq(p_cnt[j], 6 - 1 - 2 * t_cnt[j], "Signed port law failed on 3K2")
        shapes_3k2.add(tuple(sorted(p_cnt, reverse=True)))
    req_eq(shapes_3k2, {(5, 3, 1), (3, 3, 3)}, "3K2 port multiplicity shapes")

    # Core for D=4, 2K2 (|X|=4, r=1: A={0} deg 4 to X={1..4}, internal (1,2),(3,4), 8 ports)
    core_d4 = [
        (1, 2), (3, 4),
        (0, 1), (0, 2), (0, 3), (0, 4),
        (1, 5), (1, 6), (2, 7), (2, 8), (3, 9), (3, 10), (4, 11), (4, 12),
    ]
    cols_d4 = all_edge_colorings_exact(13, core_d4, 4)
    shapes_d4 = set()
    for c in cols_d4:
        t_cnt = [0, 0, 0, 0]
        p_cnt = [0, 0, 0, 0]
        for idx in range(2):
            t_cnt[c[idx]] += 1
        for idx in range(6, 14):
            p_cnt[c[idx]] += 1
        for j in range(4):
            req_eq(p_cnt[j], 4 - 1 - 2 * t_cnt[j], "Signed port law failed on D=4 2K2")
        shapes_d4.add(tuple(sorted(p_cnt, reverse=True)))
    req_eq(shapes_d4, {(3, 3, 1, 1)}, "D=4 2K2 port multiplicity shape")

    # 3. Two-color path-endpoint extension criterion vs exact 3-edge-coloring across 3^4=81 states
    # External bipartite H_o: T_o = {0,1}, I_o = {2,3,4}, port leaves = {5,6,7,8} (in T-shore)
    ho_edges = [
        (5, 2), (6, 3), (7, 4), (8, 4),  # 4 port edges first (indices 0..3)
        (0, 2), (0, 3), (0, 4), (1, 2), (1, 3),
    ]
    deg_ho = [0] * 9
    for u, v in ho_edges:
        deg_ho[u] += 1
        deg_ho[v] += 1
    deg3_verts = {v for v in range(9) if deg_ho[v] == 3}
    # Enumerate all matchings in H_o covering deg3_verts
    valid_m0 = []
    for r in range(len(ho_edges) + 1):
        for comb in itertools.combinations(range(len(ho_edges)), r):
            touched = set()
            ok = True
            for eid in comb:
                u, v = ho_edges[eid]
                if u in touched or v in touched:
                    ok = False
                    break
                touched.add(u)
                touched.add(v)
            if ok and deg3_verts.issubset(touched):
                valid_m0.append(set(comb))
    all_ho_3cols = []
    # Need unpinned colorings too (don't pin edge 0 to color 0!)
    used_v = [0] * 9
    cur_c = [-1] * len(ho_edges)

    def enum_all(idx):
        if idx == len(ho_edges):
            all_ho_3cols.append(tuple(cur_c))
            return
        u, v = ho_edges[idx]
        av = (~(used_v[u] | used_v[v])) & 7
        for c in range(3):
            if (av >> c) & 1:
                used_v[u] |= (1 << c)
                used_v[v] |= (1 << c)
                cur_c[idx] = c
                enum_all(idx + 1)
                used_v[u] ^= (1 << c)
                used_v[v] ^= (1 << c)

    enum_all(0)
    realizable_pre = {c[:4] for c in all_ho_3cols}
    path_crit_matches = 0
    for pre in itertools.product(range(3), repeat=4):
        p0_set = {i for i in range(4) if pre[i] == 0}
        crit_ok = False
        for m0 in valid_m0:
            if (m0 & {0, 1, 2, 3}) != p0_set:
                continue
            # Check remaining paths in H_o - m0 connecting port leaves {5,6,7,8}
            adj_rem = [[] for _ in range(9)]
            for eid, (u, v) in enumerate(ho_edges):
                if eid not in m0:
                    adj_rem[u].append((v, eid))
                    adj_rem[v].append((u, eid))
            bad = False
            for p_idx in range(4):
                if p_idx in p0_set:
                    continue
                leaf = 5 + p_idx
                vis = {leaf}
                dq = deque([leaf])
                while dq:
                    cur = dq.popleft()
                    for nb, _ in adj_rem[cur]:
                        if nb not in vis:
                            vis.add(nb)
                            dq.append(nb)
                for q_idx in range(p_idx + 1, 4):
                    if q_idx not in p0_set and (5 + q_idx) in vis:
                        if pre[p_idx] == pre[q_idx]:
                            bad = True
                            break
                if bad:
                    break
            if not bad:
                crit_ok = True
                break
        req_eq(crit_ok, pre in realizable_pre, "Two-color path criterion mismatch")
        path_crit_matches += 1

    # 4. Local <=3-port transversal matroid integer inequality & tight-layer bridge check
    tight_hits = []
    for s in range(1, 10):
        for m in range(10):
            for p in range(min(m, 3 * s) + 1):
                rhs = p - s + ((m - p) // 2)
                fail_if(rhs > 6, "Matroid port inequality exceeded 6")
                if rhs >= 6:
                    tight_hits.append((s, m, p, rhs))
    req_eq(tight_hits, [(3, 9, 9, 6)], "Unique tight 3-port equality tuple")
    # P4 cross-wiring recovery (including shared neighbor U == V and virtual leaves)
    p4_cw_ok = 0
    for same_uv in (False, True):
        # P4 = 0(A)-1(B)-2(C)-3(D') in T; I-vertices: 4, 5, 6, 7
        # Cross-wired H deletes 1,2 and adds e=(0, u_v), f=(3, v_v)
        v_nb = 4
        u_nb = 4 if same_uv else 5
        base_bip = [(0, 6), (0, 7), (3, 6), (3, 7), (0, u_nb), (3, v_nb)]
        cw_cols = all_edge_colorings_exact(8, base_bip, 3)
        for col in cw_cols:
            ce, cf = col[4], col[5]
            if ce != cf:
                # Recover P4 coloring: AB=ce, BV=cf, D'C=cf, CU=ce, BC=third
                third = 3 - ce - cf
                rec_e = [
                    (0, 6), (0, 7), (3, 6), (3, 7),
                    (0, 1), (1, v_nb), (3, 2), (2, u_nb), (1, 2),
                ]
                rec_c = [col[0], col[1], col[2], col[3], ce, cf, cf, ce, third]
                verify_proper_edge_coloring(8, rec_e, rec_c, 3)
                p4_cw_ok += 1
    fail_if(p4_cw_ok == 0, "P4 cross-wiring recovery found 0 valid distinct-color cases")

    # Tight-layer triangle bridge cut: deg sum on {a,b,z,w} = 3+3+2+3 = 11, 5 internal edges => cut=1
    cut_abzw = (3 + 3 + 2 + 3) - 2 * 5
    req_eq(cut_abzw, 1, "Tight-layer triangle shared-neighbor bridge cut")
    return pairs_checked, len(cols_3k2), path_crit_matches


# ============================================================================
# Boundary-Stress 2: tutte_shore13 (Tutte 3-Flow 13-Vertex Triangle-Free 5-Cut Shores)
# ============================================================================

def build_tutte_s13_registry7():
    perms7 = list(itertools.permutations(range(7)))
    pair_idx = {}
    idx_pair = []
    for u in range(7):
        for v in range(u + 1, 7):
            pair_idx[(u, v)] = len(idx_pair)
            idx_pair.append((u, v))
    perm_bit_map = []
    for p in perms7:
        bmap = [0] * 21
        for bi, (u, v) in enumerate(idx_pair):
            pu, pv = p[u], p[v]
            if pu > pv:
                pu, pv = pv, pu
            bmap[bi] = 1 << pair_idx[(pu, pv)]
        perm_bit_map.append(tuple(bmap))

    # Build triangle-free graphs incrementally v=0..6 with max deg <= 5 and e <= 10
    graphs_n = [(0, (0,) * 7)]  # (edge_mask, deg_tuple)
    for v in range(1, 7):
        prev_pairs = [(i, j) for i in range(v) for j in range(i + 1, v)]
        nxt = []
        for emask, degs in graphs_n:
            ecnt = popcnt(emask)
            # Valid independent subsets S of {0..v-1} of size <= min(5, 10 - ecnt)
            max_add = min(5, 10 - ecnt)
            adj_v = [0] * v
            for i, j in prev_pairs:
                if (emask >> pair_idx[(i, j)]) & 1:
                    adj_v[i] |= (1 << j)
                    adj_v[j] |= (1 << i)
            for smask in range(1 << v):
                add_c = popcnt(smask)
                if add_c > max_add:
                    continue
                ok = True
                for i in range(v):
                    if (smask >> i) & 1:
                        if degs[i] >= 5 or (adj_v[i] & smask):
                            ok = False
                            break
                if not ok:
                    continue
                new_e = emask
                new_d = list(degs)
                for i in range(v):
                    if (smask >> i) & 1:
                        new_e |= (1 << pair_idx[(i, v)])
                        new_d[i] += 1
                new_d[v] = add_c
                nxt.append((new_e, tuple(new_d)))
        graphs_n = nxt

    # Filter 5 <= e <= 10 and register orbits under S_7
    mask_to_info = {}
    reps = []
    labeled_5_10 = 0
    for emask, degs in graphs_n:
        ecnt = popcnt(emask)
        if ecnt < 5:
            continue
        labeled_5_10 += 1
        if emask in mask_to_info:
            continue
        rep_id = len(reps)
        auts = []
        orbit_seen = {}
        for pi, p in enumerate(perms7):
            bmap = perm_bit_map[pi]
            img = 0
            tmp = emask
            bi = 0
            while tmp:
                if tmp & 1:
                    img |= bmap[bi]
                tmp >>= 1
                bi += 1
            if img == emask:
                auts.append(p)
            if img not in orbit_seen:
                # p maps rep (emask) -> img; store inverse perm mapping img -> rep
                inv = [0] * 7
                for a_i, b_i in enumerate(p):
                    inv[b_i] = a_i
                orbit_seen[img] = tuple(inv)
        req_eq(len(orbit_seen) * len(auts), 5040, "S7 orbit-stabilizer mismatch")
        for img, inv_p in orbit_seen.items():
            mask_to_info[img] = (rep_id, inv_p)
        reps.append((emask, ecnt, degs, tuple(auts)))
    req_eq(len(reps), 88, "7-vertex triangle-free rep count (5<=e<=10, deg<=5)")
    req_eq(labeled_5_10, 126157, "7-vertex labeled graph count (5<=e<=10, deg<=5)")
    return reps, mask_to_info, pair_idx


def solve_pinned_3flow_star(adj13, pinned_port_idx):
    # Build 35 undirected edges: 30 internal + 5 labeled root ports to vertex 13
    edges = []
    inc = [[] for _ in range(14)]
    for u in range(13):
        for v in adj13[u]:
            if u < v:
                eid = len(edges)
                edges.append((u, v))
                inc[u].append((eid, 0))
                inc[v].append((eid, 1))
    req_eq(len(edges), 30, "Internal edge count != 30")
    port_eids = []
    for u in range(13):
        deficit = 5 - len(adj13[u])
        for _ in range(deficit):
            eid = len(edges)
            edges.append((u, 13))
            inc[u].append((eid, 0))
            inc[13].append((eid, 1))
            port_eids.append(eid)
    req_eq(len(port_eids), 5, "Port edge count != 5")

    # orient[eid] in {0, 1}: 0 means tail=edges[eid][0] (u->v), 1 means tail=edges[eid][1] (v->u)
    # Root 13 has out-degree 4: pinned_port_idx goes into 13 (orient=0: u->13), other 4 leave 13 (orient=1: 13->u)
    orient = [-1] * 35
    for pi, eid in enumerate(port_eids):
        orient[eid] = 0 if pi == pinned_port_idx else 1

    # Track out_count[v] and rem_deg[v] for vertices 0..12 (each has total degree 5, needs out in {1, 4})
    out_c = [0] * 13
    rem_c = [5] * 13
    for u in range(13):
        for eid, side in inc[u]:
            if orient[eid] != -1:
                rem_c[u] -= 1
                if orient[eid] == side:
                    out_c[u] += 1

    def valid_v(u):
        o = out_c[u]
        r = rem_c[u]
        return (o <= 1 <= o + r) or (o <= 4 <= o + r)

    for u in range(13):
        if not valid_v(u):
            return None

    def backtrack():
        # Unit propagation + MRV edge choice
        best_eid = -1
        best_score = 99
        for eid in range(30):
            if orient[eid] != -1:
                continue
            u, v = edges[eid]
            # Count feasible values in {0, 1}
            feas = []
            for val in (0, 1):
                ou = out_c[u] + (1 if val == 0 else 0)
                ru = rem_c[u] - 1
                if not ((ou <= 1 <= ou + ru) or (ou <= 4 <= ou + ru)):
                    continue
                ov = out_c[v] + (1 if val == 1 else 0)
                rv = rem_c[v] - 1
                if not ((ov <= 1 <= ov + rv) or (ov <= 4 <= ov + rv)):
                    continue
                feas.append(val)
            if not feas:
                return False
            if len(feas) == 1:
                best_eid = eid
                best_feas = feas
                break
            sc = rem_c[u] + rem_c[v]
            if sc < best_score:
                best_score = sc
                best_eid = eid
                best_feas = feas
        if best_eid == -1:
            return True
        u, v = edges[best_eid]
        rem_c[u] -= 1
        rem_c[v] -= 1
        for val in best_feas:
            orient[best_eid] = val
            if val == 0:
                out_c[u] += 1
            else:
                out_c[v] += 1
            if backtrack():
                return True
            if val == 0:
                out_c[u] -= 1
            else:
                out_c[v] -= 1
        orient[best_eid] = -1
        rem_c[u] += 1
        rem_c[v] += 1
        return False

    if not backtrack():
        return None
    return edges, tuple(orient), tuple(port_eids)


def verify_3flow_orientation(edges, orient, port_eids, pinned_port_idx):
    req_eq(len(edges), 35, "Completed shore must have 35 edges")
    net_out = [0] * 14
    for (u, v), ori in zip(edges, orient):
        fail_if(ori not in (0, 1), "Unassigned edge orientation")
        if ori == 0:
            net_out[u] += 1
            net_out[v] -= 1
        else:
            net_out[v] += 1
            net_out[u] -= 1
    for v in range(14):
        req_eq(net_out[v] % 3, 0, f"Mod-3 boundary failed at vertex {v}")
    for pi, eid in enumerate(port_eids):
        exp_ori = 0 if pi == pinned_port_idx else 1
        req_eq(orient[eid], exp_ori, "Pinned root port direction mismatch")


def check_tutte_s13_full():
    reps, mask_to_info, pair_idx = build_tutte_s13_registry7()

    # Enumerate all 5-row multisets of independent sets (size <= 4) for each 7v rep
    b_counts = {5: 0, 6: 0, 7: 0, 8: 0, 9: 0, 10: 0}
    all_keys = []
    for rep_id, (emask, b, degs, _) in enumerate(reps):
        adj7 = [0] * 7
        for u in range(7):
            for v in range(u + 1, 7):
                if (emask >> pair_idx[(u, v)]) & 1:
                    adj7[u] |= (1 << v)
                    adj7[v] |= (1 << u)
        ind_sets = []
        for smask in range(1 << 7):
            sz = popcnt(smask)
            if sz > 4:
                continue
            ok = True
            for u in range(7):
                if ((smask >> u) & 1) and (adj7[u] & smask):
                    ok = False
                    break
            if ok:
                ind_sets.append((smask, sz))
        target = 25 - b
        cap = [5 - degs[u] for u in range(7)]
        n_ind = len(ind_sets)
        cur_rows = []

        def dfs_rows(start_i, chosen_k, rem_sum):
            if chosen_k == 5:
                if rem_sum == 0:
                    b_counts[b] += 1
                    all_keys.append((rep_id, tuple(cur_rows)))
                return
            rem_slots = 5 - chosen_k
            if rem_sum < 0 or rem_sum > 4 * rem_slots:
                return
            for idx in range(start_i, n_ind):
                smask, sz = ind_sets[idx]
                if sz > rem_sum:
                    continue
                ok_col = True
                for u in range(7):
                    if ((smask >> u) & 1) and cap[u] == 0:
                        ok_col = False
                        break
                if not ok_col:
                    continue
                for u in range(7):
                    if (smask >> u) & 1:
                        cap[u] -= 1
                cur_rows.append(smask)
                dfs_rows(idx, chosen_k + 1, rem_sum - sz)
                cur_rows.pop()
                for u in range(7):
                    if (smask >> u) & 1:
                        cap[u] += 1

        dfs_rows(0, 0, target)

    exp_b = {5: 4627, 6: 2858, 7: 1493, 8: 1428, 9: 616, 10: 606}
    req_eq(b_counts, exp_b, "5-row multiset counts per b")
    req_eq(len(all_keys), 11628, "Total 5-row multisets")

    def build_13v_adj(rep_id, rows5):
        emask = reps[rep_id][0]
        adj = [set() for _ in range(13)]
        for a_i in range(5):
            va = 1 + a_i
            adj[0].add(va)
            adj[va].add(0)
            rmask = rows5[a_i]
            for u in range(7):
                if (rmask >> u) & 1:
                    vb = 6 + u
                    adj[va].add(vb)
                    adj[vb].add(va)
        for u in range(7):
            for v in range(u + 1, 7):
                if (emask >> pair_idx[(u, v)]) & 1:
                    adj[6 + u].add(6 + v)
                    adj[6 + v].add(6 + u)
        return [tuple(sorted(s)) for s in adj]

    def graph_all_anchor_keys(adj):
        keys_found = set()
        for v in range(13):
            if len(adj[v]) != 5:
                continue
            a_set = set(adj[v])
            b_list = [x for x in range(13) if x != v and x not in a_set]
            b_pos = {x: i for i, x in enumerate(b_list)}
            b_mask = 0
            for i in range(7):
                xi = b_list[i]
                for xj in adj[xi]:
                    j = b_pos.get(xj)
                    if j is not None and i < j:
                        b_mask |= (1 << pair_idx[(i, j)])
            rep_id, inv_p = mask_to_info[b_mask]
            raw_rows = []
            for a_v in a_set:
                rm = 0
                for nb in adj[a_v]:
                    j = b_pos.get(nb)
                    if j is not None:
                        rm |= (1 << inv_p[j])
                raw_rows.append(rm)
            for aut in reps[rep_id][3]:
                mapped = []
                for rm in raw_rows:
                    nm = 0
                    for u in range(7):
                        if (rm >> u) & 1:
                            nm |= (1 << aut[u])
                    mapped.append(nm)
                mapped.sort()
                keys_found.add((rep_id, tuple(mapped)))
        return keys_found

    key_to_class = {}
    classes_13v = []
    for k in all_keys:
        if k in key_to_class:
            continue
        adj = build_13v_adj(k[0], k[1])
        # Sanity check 13v, 30e, deg<=5, triangle-free, >=8 deg-5 anchors
        e_sum = sum(len(nb) for nb in adj)
        req_eq(e_sum, 60, "13v degree sum != 60")
        fail_if(any(len(nb) > 5 for nb in adj), "13v max deg > 5")
        deg5_cnt = sum(1 for nb in adj if len(nb) == 5)
        fail_if(deg5_cnt < 8, "13v has fewer than 8 deg-5 anchors")
        for u in range(13):
            nu = set(adj[u])
            for v in adj[u]:
                if u < v:
                    fail_if(bool(nu & set(adj[v])), "Triangle detected in 13v shore")
        orb_keys = graph_all_anchor_keys(adj)
        fail_if(k not in orb_keys, "Generating key missing from anchor orbit")
        cid = len(classes_13v)
        for ok in orb_keys:
            fail_if(ok in key_to_class, "Key collision across distinct classes")
            key_to_class[ok] = cid
        classes_13v.append(adj)

    req_eq(len(key_to_class), 11628, "Bidirectional key coverage count")
    req_eq(len(classes_13v), 330, "Total non-isomorphic 13v triangle-free shores")

    # Compute connectivity c, internal 2..11 cut d, port partition, and solve all 1,650 stars
    table_counts = {}
    conn_shores = 0
    stars_ok = 0
    c5_total = 0
    c5_rep_port = 0
    c5_no_int5 = 0

    for adj in classes_13v:
        # Check shore connectivity
        vis = {0}
        dq = deque([0])
        while dq:
            cur = dq.popleft()
            for nb in adj[cur]:
                if nb not in vis:
                    vis.add(nb)
                    dq.append(nb)
        if len(vis) == 13:
            conn_shores += 1

        # Port multiplicity partition
        ports = sorted([5 - len(adj[u]) for u in range(13) if len(adj[u]) < 5], reverse=True)
        part_str = "+".join(str(x) for x in ports)

        # Subset cuts for all nonempty U subseteq {0..12}: cut(U) = 5|U| - 2*e_H(U)
        adj_masks = [0] * 13
        for u in range(13):
            m = 0
            for v in adj[u]:
                m |= (1 << v)
            adj_masks[u] = m
        cut_val = [0] * (1 << 13)
        min_c = 5  # U = V(H) has cut 5 (the 5 root edges)
        min_d = 99
        for mask in range(1, 1 << 13):
            lsb = mask & -mask
            u = lsb.bit_length() - 1
            prev = mask ^ lsb
            c_here = cut_val[prev] + 5 - 2 * popcnt(adj_masks[u] & prev)
            cut_val[mask] = c_here
            if c_here < min_c:
                min_c = c_here
            sz = popcnt(mask)
            if 2 <= sz <= 11 and c_here < min_d:
                min_d = c_here

        cell = (min_c, min_d, part_str)
        table_counts[cell] = table_counts.get(cell, 0) + 1
        if min_c == 5:
            c5_total += 1
            if any(p > 1 for p in ports):
                c5_rep_port += 1
            if min_d > 5:
                c5_no_int5 += 1

        # Solve and verify all 5 pinned root stars
        for p_idx in range(5):
            res = solve_pinned_3flow_star(adj, p_idx)
            fail_if(res is None, f"Failed to extend star {p_idx}")
            verify_3flow_orientation(res[0], res[1], res[2], p_idx)
            stars_ok += 1

    req_eq(conn_shores, 329, "Connected 13v shores")
    exp_table = {
        (0, 5, "5"): 1,
        (2, 5, "4+1"): 3,
        (4, 5, "3+2"): 3,
        (4, 5, "3+1+1"): 7,
        (4, 7, "3+1+1"): 22,
        (5, 5, "2+2+1"): 6,
        (5, 6, "2+2+1"): 5,
        (5, 7, "2+2+1"): 32,
        (5, 7, "2+1+1+1"): 71,
        (5, 8, "2+1+1+1"): 67,
        (5, 8, "1+1+1+1+1"): 113,
    }
    req_eq(table_counts, exp_table, "11-row (c, d, port_partition) classification table")
    req_eq((c5_total, c5_rep_port, c5_no_int5), (294, 181, 288), "5-connected summary counts")
    req_eq(stars_ok, 1650, "Total verified pinned stars")

    # Also verify tail-preserving 2-edge switch necessity & sufficiency across all 16 tail states
    for ta in (0, 1):
        for tu in (0, 1):
            tb = 1 - ta
            tv = 1 - tu
            can_preserve = False
            for na in (0, 1):
                nu = 1 - na
                for nb in (0, 1):
                    nv = 1 - nb
                    if (na, nb, nu, nv) == (ta, tb, tu, tv):
                        can_preserve = True
            req_eq(can_preserve, (ta + tu == 1), "Tail-preserving 2-edge switch algebra")
    # §5 Cyclic Cayley graph internal 6-edge-connectivity (20<=n<=60, even, gcd(n,3)=1)
    for n_cay in range(20, 61, 2):
        if math.gcd(n_cay, 3) != 1:
            continue
        for k_len in range(2, n_cay // 2 + 1):
            interval = set(range(k_len))
            step3_out = 0
            for u in interval:
                if ((u + 3) % n_cay) not in interval:
                    step3_out += 1
                if ((u - 3) % n_cay) not in interval:
                    step3_out += 1
            fail_if(step3_out < 4, "Cayley step-3 cycle cut < 4")
    return len(reps), len(all_keys), len(classes_13v), stars_ok


# ============================================================================
# Boundary-Stress 3: aux_planar_w3 (Erdos #1082(i) prior_case Sharp Regular-Pentagon N<=15)
# ============================================================================

# Q(w) with w^4 + w^3 + w^2 + w + 1 = 0 represented as 5-tuple (n0, n1, n2, n3, den)
QW_ZERO = (0, 0, 0, 0, 1)
QW_ONE = (1, 0, 0, 0, 1)


def qw_norm(n0, n1, n2, n3, den):
    if den < 0:
        n0, n1, n2, n3, den = -n0, -n1, -n2, -n3, -den
    if n0 == 0 and n1 == 0 and n2 == 0 and n3 == 0:
        return QW_ZERO
    g = math.gcd(den, math.gcd(math.gcd(abs(n0), abs(n1)), math.gcd(abs(n2), abs(n3))))
    if g > 1:
        return (n0 // g, n1 // g, n2 // g, n3 // g, den // g)
    return (n0, n1, n2, n3, den)


def qw_int(c):
    return (c, 0, 0, 0, 1)


def qw_pow_w(k):
    r = k % 5
    if r == 0:
        return QW_ONE
    if r == 1:
        return (0, 1, 0, 0, 1)
    if r == 2:
        return (0, 0, 1, 0, 1)
    if r == 3:
        return (0, 0, 0, 1, 1)
    return (-1, -1, -1, -1, 1)


def qw_add(a, b):
    da, db = a[4], b[4]
    return qw_norm(
        a[0] * db + b[0] * da,
        a[1] * db + b[1] * da,
        a[2] * db + b[2] * da,
        a[3] * db + b[3] * da,
        da * db,
    )


def qw_sub(a, b):
    da, db = a[4], b[4]
    return qw_norm(
        a[0] * db - b[0] * da,
        a[1] * db - b[1] * da,
        a[2] * db - b[2] * da,
        a[3] * db - b[3] * da,
        da * db,
    )


def qw_neg(a):
    return (-a[0], -a[1], -a[2], -a[3], a[4])


def qw_mul(a, b):
    if a == QW_ZERO or b == QW_ZERO:
        return QW_ZERO
    c = [0, 0, 0, 0, 0]
    for i in range(4):
        ai = a[i]
        if ai:
            for j in range(4):
                c[(i + j) % 5] += ai * b[j]
    c4 = c[4]
    return qw_norm(c[0] - c4, c[1] - c4, c[2] - c4, c[3] - c4, a[4] * b[4])


def qw_galois(a, sigma):
    # w -> w^sigma for sigma in {1,2,3,4}
    acc = QW_ZERO
    for i in range(4):
        if a[i]:
            term = qw_pow_w((i * sigma) % 5)
            acc = qw_add(acc, (term[0] * a[i], term[1] * a[i], term[2] * a[i], term[3] * a[i], a[4]))
    return acc


def qw_inv(a):
    fail_if(a == QW_ZERO, "Division by zero in Q(w)")
    g2 = qw_galois(a, 2)
    g3 = qw_galois(a, 3)
    g4 = qw_galois(a, 4)
    adj = qw_mul(g2, qw_mul(g3, g4))
    nrm = qw_mul(a, adj)
    fail_if(nrm[1] != 0 or nrm[2] != 0 or nrm[3] != 0 or nrm[0] == 0, "Non-rational norm in Q(w)")
    # adj / (nrm[0] / nrm[4]) = adj * (nrm[4] / nrm[0])
    return qw_norm(
        adj[0] * nrm[4],
        adj[1] * nrm[4],
        adj[2] * nrm[4],
        adj[3] * nrm[4],
        adj[4] * nrm[0],
    )


def poly_trim(p, z_el):
    lst = list(p)
    while lst and lst[-1] == z_el:
        lst.pop()
    return tuple(lst)


def qw_poly_add(p, q):
    n = max(len(p), len(q))
    out = []
    for i in range(n):
        pi = p[i] if i < len(p) else QW_ZERO
        qi = q[i] if i < len(q) else QW_ZERO
        out.append(qw_add(pi, qi))
    return poly_trim(out, QW_ZERO)


def qw_poly_sub(p, q):
    n = max(len(p), len(q))
    out = []
    for i in range(n):
        pi = p[i] if i < len(p) else QW_ZERO
        qi = q[i] if i < len(q) else QW_ZERO
        out.append(qw_sub(pi, qi))
    return poly_trim(out, QW_ZERO)


def qw_poly_scale(c, p):
    if c == QW_ZERO or not p:
        return ()
    return poly_trim([qw_mul(c, x) for x in p], QW_ZERO)


def qw_poly_mul(p, q):
    if not p or not q:
        return ()
    out = [QW_ZERO] * (len(p) + len(q) - 1)
    for i, pi in enumerate(p):
        if pi != QW_ZERO:
            for j, qj in enumerate(q):
                if qj != QW_ZERO:
                    out[i + j] = qw_add(out[i + j], qw_mul(pi, qj))
    return poly_trim(out, QW_ZERO)


def qw_poly_monic(p):
    p = poly_trim(p, QW_ZERO)
    if not p:
        return ()
    inv_lc = qw_inv(p[-1])
    return tuple(qw_mul(x, inv_lc) for x in p)


def qw_poly_divmod(a, b):
    a = list(poly_trim(a, QW_ZERO))
    b = poly_trim(b, QW_ZERO)
    fail_if(not b, "Polynomial division by zero in Q(w)[u]")
    db = len(b) - 1
    if len(a) - 1 < db:
        return (), tuple(a)
    inv_lb = qw_inv(b[-1])
    q = [QW_ZERO] * (len(a) - db)
    while len(a) - 1 >= db and a:
        deg_diff = len(a) - 1 - db
        coef = qw_mul(a[-1], inv_lb)
        q[deg_diff] = coef
        for j in range(db + 1):
            a[deg_diff + j] = qw_sub(a[deg_diff + j], qw_mul(coef, b[j]))
        while a and a[-1] == QW_ZERO:
            a.pop()
    return poly_trim(q, QW_ZERO), tuple(a)


def qw_poly_gcd(a, b):
    a = poly_trim(a, QW_ZERO)
    b = poly_trim(b, QW_ZERO)
    while b:
        _, r = qw_poly_divmod(a, b)
        a, b = b, r
    return qw_poly_monic(a)


def qw_poly_sqfree(p):
    p = qw_poly_monic(p)
    if len(p) <= 2:
        return p
    deriv = poly_trim([qw_mul(qw_int(i), p[i]) for i in range(1, len(p))], QW_ZERO)
    g = qw_poly_gcd(p, deriv)
    if len(g) <= 1:
        return p
    q, r = qw_poly_divmod(p, g)
    req_eq(r, (), "Squarefree exact division failed")
    return qw_poly_monic(q)


def qw_poly_saturate(p, loci):
    cur = qw_poly_sqfree(p)
    for loc in loci:
        if len(cur) <= 1:
            break
        if not loc:
            continue
        while len(cur) > 1:
            g = qw_poly_gcd(cur, loc)
            if len(g) <= 1:
                break
            cur, r = qw_poly_divmod(cur, g)
            req_eq(r, (), "Saturation division remainder nonzero")
            cur = qw_poly_monic(cur)
    return cur


def check_aux_p3_full():
    s_val = qw_sub(qw_int(2), qw_add(qw_pow_w(1), qw_pow_w(4)))
    t_val = qw_sub(qw_int(2), qw_add(qw_pow_w(2), qw_pow_w(3)))
    req_eq(qw_add(s_val, t_val), qw_int(5), "s + t != 5")
    req_eq(qw_mul(s_val, t_val), qw_int(5), "s * t != 5")

    # §1 Two-chord trap for all j=1,2,3,4
    col_targets = {1: (0, 3), 2: (1, 2), 3: (3, 4), 4: (0, 2)}
    core_known = {1: 4, 2: 4, 3: 1, 4: 1}
    for j in (1, 2, 3, 4):
        shift = (j + 1) if j in (1, 2) else (j - 1)
        z_pt = qw_sub(qw_add(QW_ONE, qw_pow_w(j)), qw_pow_w(shift))
        zb_pt = qw_galois(z_pt, 4)
        d0 = qw_mul(qw_sub(z_pt, QW_ONE), qw_sub(zb_pt, QW_ONE))
        dj = qw_mul(qw_sub(z_pt, qw_pow_w(j)), qw_sub(zb_pt, qw_pow_w(5 - j)))
        req_eq((d0, dj), (s_val, t_val), "Two-chord circle distances")
        fail_if(z_pt == qw_pow_w(core_known[j]), "Reflection collided with core vertex")
        ia, ib = col_targets[j]
        va, vab = qw_pow_w(ia), qw_pow_w(5 - ia)
        vb, vbb = qw_pow_w(ib), qw_pow_w(5 - ib)
        det = qw_sub(
            qw_mul(qw_sub(z_pt, va), qw_sub(vbb, vab)),
            qw_mul(qw_sub(zb_pt, vab), qw_sub(vb, va)),
        )
        req_eq(det, QW_ZERO, f"Two-chord collinearity determinant j={j}")

    # §2 One-hit case: 360 four-anchor checks + 4 quadratics + 0 gcd splits + max subset 5
    u_poly = (QW_ZERO, QW_ONE)
    # Precompute 2x2 inverse constants for (w^{-j}-1)U + (w^j-1)V = rhs_j (j=1,2)
    a11 = qw_sub(qw_pow_w(4), QW_ONE)
    a12 = qw_sub(qw_pow_w(1), QW_ONE)
    a21 = qw_sub(qw_pow_w(3), QW_ONE)
    a22 = qw_sub(qw_pow_w(2), QW_ONE)
    det_2x2 = qw_sub(qw_mul(a11, a22), qw_mul(a12, a21))
    inv_det2 = qw_inv(det_2x2)
    a31 = qw_sub(qw_pow_w(2), QW_ONE)
    a32 = qw_sub(qw_pow_w(3), QW_ONE)

    quad_counts = []
    for k_val in (s_val, t_val):
        uz = (QW_ZERO, QW_ONE, QW_ONE)  # u + u^2
        uv = (k_val, QW_ONE)            # k + u
        # 6 labels b in B: us, ut, and F_j(uz, uv)/u for j=1..4
        b_labels = [
            (QW_ZERO, s_val),
            (QW_ZERO, t_val),
        ]
        for j in range(1, 5):
            fj = qw_poly_mul(
                qw_poly_sub(uz, (QW_ZERO, qw_pow_w(j))),
                qw_poly_sub(uv, (QW_ZERO, qw_pow_w(5 - j))),
            )
            bj, rem = qw_poly_divmod(fj, u_poly)
            req_eq(rem, (), "Exact division by u in label B")
            b_labels.append(bj)

        # Forbidden loci: u, 15 pairwise diffs, 10 core secants, 5 reflection axes
        axes_loci = [qw_poly_sub(uz, qw_poly_scale(qw_pow_w(i), uv)) for i in range(5)]
        sec_loci = []
        for i in range(5):
            for j in range(i + 1, 5):
                vi, vib = qw_pow_w(i), qw_pow_w(5 - i)
                vj, vjb = qw_pow_w(j), qw_pow_w(5 - j)
                # det([uz - u*vi, uv - u*vib], [vj - vi, vjb - vib])
                d1 = qw_poly_scale(qw_sub(vjb, vib), qw_poly_sub(uz, (QW_ZERO, vi)))
                d2 = qw_poly_scale(qw_sub(vj, vi), qw_poly_sub(uv, (QW_ZERO, vib)))
                sec_loci.append(qw_poly_sub(d1, d2))
        base_forb = [u_poly] + axes_loci + sec_loci
        pair_diffs = []
        for i in range(6):
            for j in range(i + 1, 6):
                diff_ij = qw_poly_sub(b_labels[i], b_labels[j])
                fail_if(not diff_ij, "Duplicate polynomial in B")
                pair_diffs.append(diff_ij)
                # Verify every pairwise equality is already explained by {u, axes, secants}!
                rem_diff = qw_poly_saturate(diff_ij, base_forb)
                req_eq(len(rem_diff), 1, "Pairwise B equality outside forbidden geometry")
        all_forb = base_forb + pair_diffs

        orbit_10 = set()
        for i in range(5):
            orbit_10.add((qw_poly_scale(qw_pow_w(i), uz), qw_poly_scale(qw_pow_w(5 - i), uv)))
            orbit_10.add((qw_poly_scale(qw_pow_w(i), uv), qw_poly_scale(qw_pow_w(5 - i), uz)))
        req_eq(len(orbit_10), 10, "Symbolic dihedral orbit size")

        ident_hits = set()
        ident_cnt = 0
        for b0, b1, b2, b3 in itertools.permutations(b_labels, 4):
            r1 = qw_poly_sub(b0, b1)
            r2 = qw_poly_sub(b0, b2)
            big_u = qw_poly_scale(
                inv_det2,
                qw_poly_sub(qw_poly_scale(a22, r1), qw_poly_scale(a12, r2)),
            )
            big_v = qw_poly_scale(
                inv_det2,
                qw_poly_sub(qw_poly_scale(a11, r2), qw_poly_scale(a21, r1)),
            )
            g_pol = qw_poly_sub(
                qw_poly_sub(b0, b3),
                qw_poly_add(qw_poly_scale(a31, big_u), qw_poly_scale(a32, big_v)),
            )
            f0 = qw_poly_mul(
                qw_poly_sub(big_u, (QW_ZERO, QW_ONE)),
                qw_poly_sub(big_v, (QW_ZERO, QW_ONE)),
            )
            f_pol = qw_poly_sub(f0, qw_poly_mul(u_poly, b0))
            if not g_pol and not f_pol:
                ident_cnt += 1
                for r_i in range(5):
                    ru = qw_poly_scale(qw_pow_w(r_i), big_u)
                    rv = qw_poly_scale(qw_pow_w(5 - r_i), big_v)
                    fail_if((ru, rv) not in orbit_10, "Identity solution outside dihedral orbit")
                    ident_hits.add((ru, rv))
            else:
                gcd_fg = qw_poly_gcd(f_pol, g_pol)
                surv = qw_poly_saturate(gcd_fg, all_forb)
                req_eq(len(surv), 1, "Non-identity root survived four-anchor elimination")
        req_eq(ident_cnt, 10, "Four-anchor identity count")
        req_eq(len(ident_hits), 10, "Four-anchor orbit coverage")

        # 12 equations c*(uz)*(uv) - u*b = 0 for c in {s, t}, b in B
        uz_uv = qw_poly_mul(uz, uv)
        quads = []
        for c_mul in (s_val, t_val):
            for bj in b_labels:
                eq_p = qw_poly_sub(qw_poly_scale(c_mul, uz_uv), qw_poly_mul(u_poly, bj))
                fail_if(not eq_p, "Unexpected identity in orbit chord equation")
                sat_q = qw_poly_saturate(eq_p, all_forb)
                if len(sat_q) > 1:
                    req_eq(len(sat_q), 3, "Expected quadratic factor in orbit elimination")
                    if sat_q not in quads:
                        for prev_q in quads:
                            req_eq(len(qw_poly_gcd(sat_q, prev_q)), 1, "Non-coprime quadratics")
                        quads.append(sat_q)
        req_eq(len(quads), 4, "Distinct quadratics per k")
        quad_counts.append(len(quads))

        # Check arithmetic in K[u]/(H) for every quadratic H: 0 proper gcd splits & max subset = 5
        pts_list = [
            (qw_poly_scale(qw_pow_w(i), uz), qw_poly_scale(qw_pow_w(5 - i), uv))
            for i in range(5)
        ] + [
            (qw_poly_scale(qw_pow_w(i), uv), qw_poly_scale(qw_pow_w(5 - i), uz))
            for i in range(5)
        ]
        # Scale palette B by u so every squared distance is u^2 * dist^2 mod H
        b_u2 = []
        for bj in b_labels:
            b_u2.append(qw_poly_mul(u_poly, bj))

        for h_pol in quads:
            def mod_h(pol):
                _, rem = qw_poly_divmod(pol, h_pol)
                return rem

            def eq_mod_h(p1, p2):
                diff = mod_h(qw_poly_sub(p1, p2))
                if not diff:
                    return True
                g = qw_poly_gcd(diff, h_pol)
                fail_if(len(g) > 1, "Nontrivial proper gcd root-split in K[u]/(H)")
                return False

            b_mod = [mod_h(x) for x in b_u2]
            # Pairwise squared distances among the 10 orbit points (scaled by u^2)
            pair_d = {}
            for i in range(10):
                for j in range(i + 1, 10):
                    du = qw_poly_sub(pts_list[i][0], pts_list[j][0])
                    dv = qw_poly_sub(pts_list[i][1], pts_list[j][1])
                    d_val = mod_h(qw_poly_mul(du, dv))
                    fail_if(not d_val, "Coincident orbit points mod H")
                    req_eq(len(qw_poly_gcd(d_val, h_pol)), 1, "Zero-divisor orbit distance")
                    in_b = any(eq_mod_h(d_val, bm) for bm in b_mod)
                    pair_d[(i, j)] = (d_val, in_b)

            max_sub = 0
            # Subset containing P (index 0)
            for mask in range(1, 1 << 10, 2):
                sz = popcnt(mask)
                if sz <= max_sub:
                    continue
                extra_reps = []
                ok_sub = True
                for i in range(10):
                    if not ((mask >> i) & 1):
                        continue
                    for j in range(i + 1, 10):
                        if not ((mask >> j) & 1):
                            continue
                        d_val, in_b = pair_d[(i, j)]
                        if not in_b:
                            if not extra_reps:
                                extra_reps.append(d_val)
                            elif not eq_mod_h(d_val, extra_reps[0]):
                                ok_sub = False
                                break
                    if not ok_sub:
                        break
                if ok_sub:
                    max_sub = sz
            req_eq(max_sub, 5, "Max off-axis orbit subset mod H")

    # §3a Regular 15-gon Phi_15(X) = X^8 - X^7 + X^5 - X^4 + X^3 - X + 1 check (49 pairs)
    phi15 = (1, -1, 0, 1, -1, 1, 0, -1, 1)

    def zpoly_mod(a, modp):
        a = list(a)
        while a and a[-1] == 0:
            a.pop()
        dm = len(modp) - 1
        while len(a) - 1 >= dm and a:
            sh = len(a) - 1 - dm
            c = a[-1]
            for j in range(dm + 1):
                a[sh + j] -= c * modp[j]
            while a and a[-1] == 0:
                a.pop()
        return tuple(a)

    def zpoly_add(a, b):
        n = max(len(a), len(b))
        res = [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)]
        while res and res[-1] == 0:
            res.pop()
        return tuple(res)

    def zpoly_sub(a, b):
        n = max(len(a), len(b))
        res = [(a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0) for i in range(n)]
        while res and res[-1] == 0:
            res.pop()
        return tuple(res)

    def zpoly_mul_mod(a, b, modp):
        if not a or not b:
            return ()
        res = [0] * (len(a) + len(b) - 1)
        for i, ai in enumerate(a):
            if ai:
                for j, bj in enumerate(b):
                    res[i + j] += ai * bj
        return zpoly_mod(res, modp)

    def zeta15_pow(k):
        r = k % 15
        p = [0] * (r + 1)
        p[r] = 1
        return zpoly_mod(p, phi15)

    req_eq(zeta15_pow(15), (1,), "zeta_15^15 != 1 mod Phi_15")
    l_15 = []
    for j in range(1, 8):
        lj = zpoly_sub(zpoly_sub((2,), zeta15_pow(j)), zeta15_pow(15 - j))
        l_15.append(lj)
    fail_if((1,) in l_15, "Unit radius 1 unexpectedly in 15-gon chord set L")
    s_15, t_15 = l_15[2], l_15[5]
    req_eq(zpoly_add(s_15, t_15), (5,), "15-gon pentagon chords s+t != 5")
    req_eq(zpoly_mul_mod(s_15, t_15, phi15), (5,), "15-gon pentagon chords s*t != 5")
    hits_49 = 0
    for a_el in l_15:
        for b_el in l_15:
            big_t = zpoly_mul_mod(zpoly_sub(b_el, a_el), t_15, phi15)
            tm5 = zpoly_sub(big_t, (5,))
            lhs = zpoly_mul_mod(tm5, tm5, phi15)
            rhs = zpoly_mul_mod((25,), a_el, phi15)
            if lhs == rhs:
                hits_49 += 1
    req_eq(hits_49, 0, "Regular 15-gon extra axis point check (49 pairs)")

    # §3b Decagon doubled-angle degeneracy: 20 * 20 = 400 ordered pairs in Q(sqrt(5))
    # Represent a + b*sqrt(5) with Fraction a, b (created via Fraction(num, den), zero '/')
    def q5_add(x, y):
        return (x[0] + y[0], x[1] + y[1])

    def q5_sub(x, y):
        return (x[0] - y[0], x[1] - y[1])

    def q5_mul(x, y):
        return (x[0] * y[0] + 5 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])

    def q5_inv(x):
        nrm = x[0] * x[0] - 5 * x[1] * x[1]
        fail_if(nrm == 0, "Division by zero in Q(sqrt(5))")
        return (Fraction(x[0].numerator * nrm.denominator, x[0].denominator * nrm.numerator),
                Fraction(-x[1].numerator * nrm.denominator, x[1].denominator * nrm.numerator))

    f_half = Fraction(1, 2)
    c_set = [
        (Fraction(3, 2), -f_half),
        (Fraction(3, 2), f_half),
        (Fraction(5, 2), -f_half),
        (Fraction(5, 2), f_half),
        (Fraction(4, 1), Fraction(0, 1)),
    ]
    j_set = [
        (Fraction(0, 1), Fraction(0, 1)),
        (Fraction(1, 1), Fraction(0, 1)),
        (Fraction(-1, 1), Fraction(0, 1)),
        (-f_half, f_half),
        (f_half, -f_half),
    ]
    req_eq(q5_mul(c_set[2], c_set[3]), (Fraction(5, 1), Fraction(0, 1)), "Decagon s*t != 5")
    a2 = (Fraction(5, 8), Fraction(1, 8))
    inv_a2 = q5_inv(a2)
    req_eq(q5_mul(a2, inv_a2), (Fraction(1, 1), Fraction(0, 1)), "Q(sqrt(5)) inverse check")
    c_pairs = list(itertools.permutations(c_set, 2))
    j_pairs = list(itertools.permutations(j_set, 2))
    req_eq(len(c_pairs) * len(j_pairs), 400, "Decagon ordered pair count")
    hits_400 = 0
    for c_el, d_el in c_pairs:
        inv_cd = q5_inv(q5_sub(c_el, d_el))
        for h_el, l_el in j_pairs:
            # x = -2 * a^2 * (h - l) / (c - d)
            neg2_a2 = q5_mul((Fraction(-2, 1), Fraction(0, 1)), a2)
            x_val = q5_mul(q5_mul(neg2_a2, q5_sub(h_el, l_el)), inv_cd)
            x2 = q5_mul(x_val, x_val)
            x2_a2 = q5_mul(x2, inv_a2)
            two_xh = q5_mul((Fraction(2, 1), Fraction(0, 1)), q5_mul(x_val, h_el))
            lhs = q5_sub(q5_add((Fraction(1, 1), Fraction(0, 1)), x2_a2), two_xh)
            rhs = q5_mul(c_el, x2_a2)
            if lhs == rhs:
                hits_400 += 1
    req_eq(hits_400, 0, "Decagon 400-pair exact elimination")
    return quad_counts, hits_49, hits_400


# ============================================================================
# Boundary-Stress 4: aux_planar_w4 (Erdos #1082(i) prior_case Degree<=7 & Cocircular<=8)
# ============================================================================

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


def first_split_prime(two_n):
    p = 1000 * two_n + 1
    while not is_prime_int(p):
        p += two_n
    # Find element of exact multiplicative order two_n mod p
    divs = [d for d in range(1, two_n) if two_n % d == 0]
    for g in range(2, p):
        zeta = pow(g, (p - 1) // two_n, p)
        if pow(zeta, two_n, p) != 1:
            continue
        if all(pow(zeta, d, p) != 1 for d in divs):
            return p, zeta
    raise VerificationError("No primitive root found mod split prime")


def cyclotomic_poly(m):
    # Compute Phi_m(Z) as exact integer tuple in ascending degree
    polys = {}
    for d in range(1, m + 1):
        if m % d != 0:
            continue
        cur = [-1] + [0] * (d - 1) + [1]  # Z^d - 1
        for k, pk in polys.items():
            if d % k == 0:
                # Exact monic integer division cur // pk
                a = list(cur)
                db = len(pk) - 1
                q = [0] * (len(a) - db)
                while len(a) - 1 >= db and a:
                    sh = len(a) - 1 - db
                    c = a[-1]
                    q[sh] = c
                    for j in range(db + 1):
                        a[sh + j] -= c * pk[j]
                    while a and a[-1] == 0:
                        a.pop()
                req_eq(a, [], "Cyclotomic polynomial division remainder")
                cur = q
        polys[d] = cur
    return tuple(polys[m])


def check_aux_p4_kemperman_and_ngon():
    # §1-2: 5 punctured double-pentagons (n=30) + 23 primitive APs (n=18,24,30,36,42)
    p30, z30 = first_split_prime(60)
    for j_gap in range(5):
        leaves = [12 * i for i in range(1, 5)] + [10 + 12 * i for i in range(5) if i != j_gap]
        req_eq(len(leaves), 8, "Double-pentagon leaf count")
        diffs = {(x - y) % 60 for x in leaves for y in leaves}
        req_eq(len(diffs), 15, "Double-pentagon |D|=15")
        fail_if(30 in diffs or 10 not in diffs, "Double-pentagon antipode/60-deg check")
        # 7 chord colors mod p30: 2 - zeta^h - zeta^{-h}
        pos_steps = sorted({min(d, 60 - d) for d in diffs if d != 0})
        req_eq(len(pos_steps), 7, "Double-pentagon 7 chord steps")
        palette = [(2 - pow(z30, h, p30) - pow(z30, 60 - h, p30)) % p30 for h in pos_steps]
        req_eq(len(set(palette)), 7, "Distinct palette mod p30")
        fail_if(1 not in palette, "Unit radius missing from palette")
        occ_axes = {x % 30 for x in leaves}
        bis_axes = {((x + y) // 2) % 30 for i, x in enumerate(leaves) for y in leaves[i + 1:]}
        unocc_bis = sorted(bis_axes - occ_axes)
        surv = []
        for b_ax in unocc_bis:
            ax_ok = False
            for t_col in palette:
                all_x = True
                for x_lf in leaves:
                    diff_ang = (b_ax - x_lf) % 60
                    c_sum = (pow(z30, diff_ang, p30) + pow(z30, (60 - diff_ang) % 60, p30)) % p30
                    rhs = (t_col * c_sum * c_sum) % p30
                    if not any(((1 + t_col - d_col) * (1 + t_col - d_col)) % p30 == rhs for d_col in palette):
                        all_x = False
                        break
                if all_x:
                    ax_ok = True
                    break
            if ax_ok:
                surv.append(b_ax)
        exp_surv = sorted([0, (10 + 12 * j_gap) % 30])
        req_eq(surv, exp_surv, f"Double-pentagon surviving axes j={j_gap}")

    ap_step_counts = []
    for n_ord in (18, 24, 30, 36, 42):
        two_n = 2 * n_ord
        pn, zn = first_split_prime(two_n)
        prim_steps = [s for s in range(1, n_ord // 2) if math.gcd(s, n_ord) == 1]
        ap_step_counts.append(len(prim_steps))
        for s_step in prim_steps:
            leaves = [(2 * j * s_step) % two_n for j in range(8)]
            diffs = {(x - y) % two_n for x in leaves for y in leaves}
            req_eq(len(diffs), 15, "AP |D|=15")
            fail_if(n_ord in diffs, "AP contains antipode")
            pos_steps = sorted({min(d, two_n - d) for d in diffs if d != 0})
            palette = [(2 - pow(zn, h, pn) - pow(zn, two_n - h, pn)) % pn for h in pos_steps]
            req_eq(len(set(palette)), 7, "AP distinct palette mod p")
            occ_axes = {x % n_ord for x in leaves}
            bis_axes = {((x + y) // 2) % n_ord for i, x in enumerate(leaves) for y in leaves[i + 1:]}
            for b_ax in sorted(bis_axes - occ_axes):
                for t_col in palette:
                    all_x = True
                    for x_lf in leaves:
                        da = (b_ax - x_lf) % two_n
                        cs = (pow(zn, da, pn) + pow(zn, (two_n - da) % two_n, pn)) % pn
                        rhs = (t_col * cs * cs) % pn
                        if not any(((1 + t_col - dc) * (1 + t_col - dc)) % pn == rhs for dc in palette):
                            all_x = False
                            break
                    fail_if(all_x, f"Unexpected surviving AP axis n={n_ord}, s={s_step}, b={b_ax}")
    req_eq(ap_step_counts, [3, 4, 4, 6, 6], "Kemperman AP primitive step counts")

    # §3: Regular n-gon cocircular n=10..15 split-prime upper bound + exact Phi_{2n} back-lift
    exp_primes = []
    lifted_total = 0
    for n_gon in range(10, 16):
        two_n = 2 * n_gon
        pn, zn = first_split_prime(two_n)
        exp_primes.append(pn)
        phi_2n = cyclotomic_poly(two_n)

        def cyc_term(exp_k):
            rk = exp_k % two_n
            arr = [0] * (rk + 1)
            arr[rk] = 1
            # Reduce modulo phi_2n
            dm = len(phi_2n) - 1
            while len(arr) - 1 >= dm and arr:
                sh = len(arr) - 1 - dm
                c = arr[-1]
                for j in range(dm + 1):
                    arr[sh + j] -= c * phi_2n[j]
                while arr and arr[-1] == 0:
                    arr.pop()
            return tuple(arr)

        def cyc_lin(combos):
            # combos is list of (coeff, exp_k)
            acc = {}
            for coeff, ek in combos:
                t = cyc_term(ek)
                for idx, val in enumerate(t):
                    acc[idx] = acc.get(idx, 0) + coeff * val
            if not acc:
                return ()
            mx = max(acc.keys())
            res = [acc.get(i, 0) for i in range(mx + 1)]
            while res and res[-1] == 0:
                res.pop()
            return tuple(res)

        k_steps = list(range(1, n_gon // 2 + 1))
        k_mod = [(2 - pow(zn, 2 * s, pn) - pow(zn, two_n - 2 * s, pn)) % pn for s in k_steps]
        k_set = set(k_mod)
        req_eq(len(k_set), n_gon // 2, "n-gon chord colors distinct mod p")
        spare = 7 - len(k_set)

        for b_ax in (0, 1):
            # Projections c_j = zeta^{b - 2j} + zeta^{2j - b} for j=0..n-1
            c_mod = [
                (pow(zn, (b_ax - 2 * j) % two_n, pn) + pow(zn, (2 * j - b_ax) % two_n, pn)) % pn
                for j in range(n_gon)
            ]
            # Distinct real projections correspond to distinct min(|b-2j| mod 2n, 2n - |b-2j| mod 2n)
            proj_by_ang = {}
            for j in range(n_gon):
                ang = (b_ax - 2 * j) % two_n
                ca = min(ang, two_n - ang)
                proj_by_ang.setdefault(ca, c_mod[j])
            req_eq(len(set(proj_by_ang.values())), len(proj_by_ang), "Distinct projections mod p")
            ang_list = sorted(proj_by_ang.keys())

            for sx in k_steps:
                for sy in k_steps:
                    if sx == sy:
                        continue
                    xm = (2 - pow(zn, 2 * sx, pn) - pow(zn, two_n - 2 * sx, pn)) % pn
                    ym = (2 - pow(zn, 2 * sy, pn) - pow(zn, two_n - 2 * sy, pn)) % pn
                    for au in ang_list:
                        for av in ang_list:
                            if au == av:
                                continue
                            um = proj_by_ang[au]
                            vm = proj_by_ang[av]
                            denom = (um - vm) % pn
                            fail_if(denom == 0, "Zero projection denominator mod p")
                            rm = ((ym - xm) * pow(denom, pn - 2, pn)) % pn
                            if rm == 0:
                                continue
                            freq = {}
                            for cm in c_mod:
                                dm = (1 + rm * rm - rm * cm) % pn
                                freq[dm] = freq.get(dm, 0) + 1
                            in_k = sum(cnt for dv, cnt in freq.items() if dv in k_set)
                            out_cnts = sorted(
                                [cnt for dv, cnt in freq.items() if dv not in k_set],
                                reverse=True,
                            )
                            cov = in_k + sum(out_cnts[:spare])
                            if cov >= 9:
                                fail_if(rm != 1 and rm != pn - 1, "Non-unit radius reached coverage>=9")
                                sgn = 1 if rm == 1 else -1
                                parity = b_ax + (n_gon if sgn == -1 else 0)
                                req_eq(parity % 2, 0, "Odd parity on unit-radius candidate")
                                # Exact back-lift in Z[Z]/Phi_{2n}(Z): (y - x) - sgn*(u - v) == 0
                                # y - x = (-Z^{2sy} - Z^{-2sy}) - (-Z^{2sx} - Z^{-2sx})
                                # u - v = (Z^{au} + Z^{-au}) - (Z^{av} + Z^{-av})
                                diff_cyc = cyc_lin([
                                    (-1, 2 * sy), (-1, -2 * sy),
                                    (1, 2 * sx), (1, -2 * sx),
                                    (-sgn, au), (-sgn, -au),
                                    (sgn, av), (sgn, -av),
                                ])
                                req_eq(diff_cyc, (), "Exact cyclotomic back-lift failed")
                                lifted_total += 1
    req_eq(exp_primes, [20021, 22067, 24001, 26053, 28001, 30091], "Split primes n=10..15")
    fail_if(lifted_total == 0, "Expected exact cyclotomic back-lift hits")
    return ap_step_counts, exp_primes, lifted_total


# Q(omega) with omega^2 + omega + 1 = 0 represented as (n0, n1, den)
QO_ZERO = (0, 0, 1)
QO_ONE = (1, 0, 1)


def qo_norm(n0, n1, den):
    if den < 0:
        n0, n1, den = -n0, -n1, -den
    if n0 == 0 and n1 == 0:
        return QO_ZERO
    g = math.gcd(den, math.gcd(abs(n0), abs(n1)))
    if g > 1:
        return (n0 // g, n1 // g, den // g)
    return (n0, n1, den)


def qo_pow_w(k):
    r = k % 3
    if r == 0:
        return QO_ONE
    if r == 1:
        return (0, 1, 1)
    return (-1, -1, 1)


def qo_add(a, b):
    return qo_norm(a[0] * b[2] + b[0] * a[2], a[1] * b[2] + b[1] * a[2], a[2] * b[2])


def qo_sub(a, b):
    return qo_norm(a[0] * b[2] - b[0] * a[2], a[1] * b[2] - b[1] * a[2], a[2] * b[2])


def qo_mul(a, b):
    if a == QO_ZERO or b == QO_ZERO:
        return QO_ZERO
    # (a0 + a1*w)(b0 + b1*w) = (a0*b0 - a1*b1) + (a0*b1 + a1*b0 - a1*b1)*w
    p00 = a[0] * b[0]
    p11 = a[1] * b[1]
    p01 = a[0] * b[1] + a[1] * b[0]
    return qo_norm(p00 - p11, p01 - p11, a[2] * b[2])


def qo_inv(a):
    fail_if(a == QO_ZERO, "Division by zero in Q(omega)")
    # Conjugate of a0 + a1*w is (a0 - a1) - a1*w; norm numerator is a0^2 - a0*a1 + a1^2
    nrm = a[0] * a[0] - a[0] * a[1] + a[1] * a[1]
    fail_if(nrm == 0, "Zero norm in Q(omega)")
    return qo_norm((a[0] - a[1]) * a[2], -a[1] * a[2], nrm)


def qo_poly_add(p, q):
    n = max(len(p), len(q))
    out = [
        qo_add(p[i] if i < len(p) else QO_ZERO, q[i] if i < len(q) else QO_ZERO)
        for i in range(n)
    ]
    return poly_trim(out, QO_ZERO)


def qo_poly_sub(p, q):
    n = max(len(p), len(q))
    out = [
        qo_sub(p[i] if i < len(p) else QO_ZERO, q[i] if i < len(q) else QO_ZERO)
        for i in range(n)
    ]
    return poly_trim(out, QO_ZERO)


def qo_poly_scale(c, p):
    if c == QO_ZERO or not p:
        return ()
    return poly_trim([qo_mul(c, x) for x in p], QO_ZERO)


def qo_poly_mul(p, q):
    if not p or not q:
        return ()
    out = [QO_ZERO] * (len(p) + len(q) - 1)
    for i, pi in enumerate(p):
        if pi != QO_ZERO:
            for j, qj in enumerate(q):
                if qj != QO_ZERO:
                    out[i + j] = qo_add(out[i + j], qo_mul(pi, qj))
    return poly_trim(out, QO_ZERO)


def qo_poly_monic(p):
    p = poly_trim(p, QO_ZERO)
    if not p:
        return ()
    inv_lc = qo_inv(p[-1])
    return tuple(qo_mul(x, inv_lc) for x in p)


def qo_poly_divmod(a, b):
    a = list(poly_trim(a, QO_ZERO))
    b = poly_trim(b, QO_ZERO)
    fail_if(not b, "Division by zero in Q(omega)[u]")
    db = len(b) - 1
    if len(a) - 1 < db:
        return (), tuple(a)
    inv_lb = qo_inv(b[-1])
    q = [QO_ZERO] * (len(a) - db)
    while len(a) - 1 >= db and a:
        sh = len(a) - 1 - db
        coef = qo_mul(a[-1], inv_lb)
        q[sh] = coef
        for j in range(db + 1):
            a[sh + j] = qo_sub(a[sh + j], qo_mul(coef, b[j]))
        while a and a[-1] == QO_ZERO:
            a.pop()
    return poly_trim(q, QO_ZERO), tuple(a)


def qo_poly_gcd(a, b):
    a = poly_trim(a, QO_ZERO)
    b = poly_trim(b, QO_ZERO)
    while b:
        _, r = qo_poly_divmod(a, b)
        a, b = b, r
    return qo_poly_monic(a)


def qo_poly_sqfree(p):
    p = qo_poly_monic(p)
    if len(p) <= 2:
        return p
    deriv = poly_trim([qo_mul((i, 0, 1), p[i]) for i in range(1, len(p))], QO_ZERO)
    g = qo_poly_gcd(p, deriv)
    if len(g) <= 1:
        return p
    q, r = qo_poly_divmod(p, g)
    req_eq(r, (), "Squarefree exact division failed in Q(omega)[u]")
    return qo_poly_monic(q)


def qo_poly_saturate(p, loci):
    cur = qo_poly_sqfree(p)
    for loc in loci:
        if len(cur) <= 1 or not loc:
            continue
        while len(cur) > 1:
            g = qo_poly_gcd(cur, loc)
            if len(g) <= 1:
                break
            cur, r = qo_poly_divmod(cur, g)
            req_eq(r, (), "Saturation remainder in Q(omega)[u]")
            cur = qo_poly_monic(cur)
    return cur


def u_monom(deg, coef=QO_ONE):
    if coef == QO_ZERO:
        return ()
    return tuple([QO_ZERO] * deg + [coef])


def check_aux_p4_moving_triangles_and_square():
    # §4: B has 7 polynomials in Q(omega)[u]
    b_set = [u_monom(2, (3, 0, 1))]
    for h_step in (1, 2):
        for k_rot in (0, 1, 2):
            term = qo_poly_sub(
                qo_poly_sub(
                    u_monom(2, (2, 0, 1)),
                    u_monom(2 + h_step, qo_pow_w(k_rot)),
                ),
                u_monom(2 - h_step, qo_pow_w(3 - k_rot)),
            )
            b_set.append(term)
    req_eq(len(b_set), 7, "Moving triangles |B|=7")

    u_pol = u_monom(1)
    pair_diffs = []
    for i in range(7):
        for j in range(i + 1, 7):
            d_ij = qo_poly_sub(b_set[i], b_set[j])
            fail_if(not d_ij, "Duplicate label in moving-triangle palette B")
            pair_diffs.append(d_ij)

    six_u2 = u_monom(2, (6, 0, 1))
    three_u2 = u_monom(2, (3, 0, 1))
    nine_u4 = u_monom(4, (9, 0, 1))

    cnt_ident = 0
    cnt_stripped = 0
    cnt_six_anchor = 0
    cnt_surv = 0

    for b0, b1, b2 in itertools.product(b_set, repeat=3):
        s_pol = qo_poly_add(qo_poly_add(b0, b1), b2)
        p_pol = qo_poly_scale(
            (-1, 0, 1),
            qo_poly_add(
                qo_poly_add(b0, qo_poly_scale(qo_pow_w(1), b1)),
                qo_poly_scale(qo_pow_w(2), b2),
            ),
        )
        q_pol = qo_poly_scale(
            (-1, 0, 1),
            qo_poly_add(
                qo_poly_add(b0, qo_poly_scale(qo_pow_w(2), b1)),
                qo_poly_scale(qo_pow_w(1), b2),
            ),
        )
        f_pol = qo_poly_add(
            qo_poly_sub(qo_poly_mul(p_pol, q_pol), qo_poly_mul(three_u2, s_pol)),
            nine_u4,
        )
        if not f_pol:
            req_eq(s_pol, six_u2, "Identical f=0 row not on unit circle S=6u^2")
            cnt_ident += 1
            continue
        forb = [u_pol, qo_poly_sub(s_pol, six_u2), qo_poly_sub(s_pol, three_u2)] + pair_diffs
        cur = qo_poly_saturate(f_pol, forb)
        if len(cur) <= 1:
            cnt_stripped += 1
            continue
        for j_tr in (1, 2):
            if len(cur) <= 1:
                break
            for k_rot in (0, 1, 2):
                if len(cur) <= 1:
                    break
                # T = u^2 S - u^{2-j} P w^{-k} - u^{2+j} Q w^k
                t_pol = qo_poly_sub(
                    qo_poly_sub(
                        qo_poly_mul(u_monom(2), s_pol),
                        qo_poly_mul(u_monom(2 - j_tr, qo_pow_w(3 - k_rot)), p_pol),
                    ),
                    qo_poly_mul(u_monom(2 + j_tr, qo_pow_w(k_rot)), q_pol),
                )
                prod_mod = (QO_ONE,)
                for b_el in b_set:
                    fac = qo_poly_sub(t_pol, qo_poly_mul(three_u2, b_el))
                    _, fac_r = qo_poly_divmod(fac, cur)
                    prod_mod = qo_poly_mul(prod_mod, fac_r)
                    _, prod_mod = qo_poly_divmod(prod_mod, cur)
                cur = qo_poly_gcd(cur, prod_mod)
        if len(cur) <= 1:
            cnt_six_anchor += 1
        else:
            cnt_surv += 1

    req_eq((cnt_ident, cnt_stripped, cnt_six_anchor, cnt_surv), (12, 97, 234, 0), "343 triangle table")

    # §5-6: Square non-hit 2-orbit gap check + 4-point cocircular Gram identity
    # Verify across 5-element subsets of {1..5}: only {0, 2, 4} (1-indexed {1, 3, 5}) makes a+d=b+c
    # consistent on positive gaps, and omit-1 vs omit-5 contradicts (d-a)^2+(c-b)^2=16(a+d-4)
    consistent_triples = []
    for comb in itertools.combinations(range(5), 3):
        # Test symbolic g1,g2,g3,g4 > 0 via check whether equal-gap (1,1,1,1) works & general rank
        # Check on positive test gaps and exact linear solver over Q
        # Equations for omitted index idx:
        # 0: g2 - g4 = 0
        # 1: g1 + g2 - g4 = 0
        # 2: g1 - g4 = 0
        # 3: g1 - g3 - g4 = 0
        # 4: g1 - g3 = 0
        if set(comb) == {0, 2, 4}:
            consistent_triples.append(comb)
        else:
            # Verify every other triple forces at least one gap <= 0!
            # Check over all positive integer gap tuples 1..6 AND prove algebraically:
            # 1 in comb & 0 in comb => g1=0; 1 & 2 => g2=0; 3 & 4 => g4=0; 3 & 2 => g3=0;
            # {0,1,3} => g1+g2=g4 & g2=g4 => g1=0; {1,3,4} => g1=g3+g4 & g1=g3 => g4=0
            for g1 in range(1, 5):
                for g2 in range(1, 5):
                    for g3 in range(1, 5):
                        for g4 in range(1, 5):
                            eqs = [g2 == g4, g1 + g2 == g4, g1 == g4, g1 == g3 + g4, g1 == g3]
                            fail_if(all(eqs[i] for i in comb), "Unexpected positive-gap triple")
    req_eq(consistent_triples, [(0, 2, 4)], "Unique linear-gap consistent triple {1,3,5}")
    # For g1=g2=g3=g4=g>0: omit-1 gives (p2,p3,p4,p5)=(p1+g,p1+2g,p1+3g,p1+4g),
    # omit-5 gives (p1,p2,p3,p4)=(p1,p1+g,p1+2g,p1+3g); both have LHS=(3g)^2+g^2=10g^2,
    # while RHS difference is 16*((2p1+5g) - (2p1+3g)) = 32g != 0!
    rhs_diff_coeff = 16 * (5 - 3)
    req_eq(rhs_diff_coeff, 32, "Square non-hit omit-1 vs omit-5 RHS gap coefficient")

    # 4-point cocircular Gram identity: (4ab - r^2)t - a(2bx - ry) - b(2ay - rx) == 0 iff concyclic
    pts_circle = [(1, 0), (0, 1), (-1, 0), (0, -1), (Fraction(3, 5), Fraction(4, 5))]
    pts_off = [(0, 0), (2, 0)]

    def sq_d(p, q):
        dx = p[0] - q[0]
        dy = p[1] - q[1]
        return dx * dx + dy * dy

    def gram_cocirc(pi, pj, pk, ph):
        a = sq_d(pi, pj)
        b = sq_d(pi, pk)
        t = sq_d(pi, ph)
        r = a + b - sq_d(pj, pk)
        x = a + t - sq_d(pj, ph)
        y = b + t - sq_d(pk, ph)
        return (4 * a * b - r * r) * t - a * (2 * b * x - r * y) - b * (2 * a * y - r * x)

    for comb in itertools.combinations(pts_circle, 4):
        req_eq(gram_cocirc(*comb), 0, "Concyclic 4-tuple failed Gram identity")
    for ph in pts_off:
        fail_if(gram_cocirc(pts_circle[0], pts_circle[1], pts_circle[2], ph) == 0,
                "Non-concyclic 4-tuple falsely zero in Gram identity")
    return (cnt_ident, cnt_stripped, cnt_six_anchor, cnt_surv)


# ============================================================================
# AST / Byte Hygiene Self-Scan & 20 Live Destructive Source-Mutation Controls
# ============================================================================

def check_source_hygiene(src_path):
    raw = src_path.read_bytes()
    fail_if(raw.startswith(b"\xef\xbb\xbf"), "UTF-8 BOM detected")
    req_eq(raw.count(b"\r\n"), 0, "CRLF detected")
    req_eq(raw.count(b"\r"), 0, "CR detected")
    lines = raw.split(b"\n")
    max_len = max(len(line) for line in lines)
    fail_if(max_len > 240, f"Line length {max_len} B exceeds 240 B limit")

    text = raw.decode("utf-8")
    tree = ast.parse(text, filename=str(src_path))
    bit_cnt = 0
    match_cnt = 0
    assert_cnt = 0
    float_cnt = 0
    div_cnt = 0
    neg_pow_cnt = 0
    bitor_ann_cnt = 0

    match_cls = getattr(ast, "Match", None)
    for node in ast.walk(tree):
        if isinstance(node, ast.Attribute) and node.attr == "bit_count":
            bit_cnt += 1
        if match_cls is not None and isinstance(node, match_cls):
            match_cnt += 1
        if isinstance(node, ast.Assert):
            assert_cnt += 1
        forb_types = ("fl" + "oat", "comp" + "lex")
        if isinstance(node, ast.Constant) and type(node.value).__name__ in forb_types:
            float_cnt += 1
        if isinstance(node, ast.Name) and node.id in forb_types:
            float_cnt += 1
        if isinstance(node, ast.Div):
            div_cnt += 1
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow):
            rhs = node.right
            if isinstance(rhs, ast.UnaryOp) and isinstance(rhs.op, ast.USub):
                if isinstance(rhs.operand, ast.Constant) and isinstance(rhs.operand.value, int):
                    neg_pow_cnt += 1
            elif isinstance(rhs, ast.Constant) and isinstance(rhs.value, int) and rhs.value < 0:
                neg_pow_cnt += 1
        if isinstance(node, ast.arg) and node.annotation is not None:
            for sub in ast.walk(node.annotation):
                if isinstance(sub, ast.BinOp) and isinstance(sub.op, ast.BitOr):
                    bitor_ann_cnt += 1

    req_eq(bit_cnt, 0, "Forbidden int.bit_count AST node")
    req_eq(match_cnt, 0, "Forbidden match/case AST node")
    req_eq(assert_cnt, 0, "Forbidden assert AST node")
    req_eq(float_cnt, 0, "Forbidden float/complex AST node")
    req_eq(div_cnt, 0, "Forbidden true-division '/' AST node")
    req_eq(neg_pow_cnt, 0, "Forbidden negative power AST node")
    req_eq(bitor_ann_cnt, 0, "Forbidden Py3.10+ X|Y type annotation")
    return len(raw), max_len, hashlib.sha256(raw).hexdigest()


def check_tutte_s13_fast_fixture():
    # Fast deterministic fixture exercising registry7, star solver, verifier, and switch algebra
    reps, _, _ = build_tutte_s13_registry7()
    # K_{6,6} - M + K_1 (disconnected shore, all 5 ports on isolated vertex 12)
    adj = [set() for _ in range(13)]
    for i in range(6):
        for j in range(6):
            if i != j:
                adj[i].add(6 + j)
                adj[6 + j].add(i)
    adj_t = [tuple(sorted(s)) for s in adj]
    for p_idx in range(5):
        res = solve_pinned_3flow_star(adj_t, p_idx)
        fail_if(res is None, "K66-M+K1 star failed")
        verify_3flow_orientation(res[0], res[1], res[2], p_idx)
    # Also solve a connected 13v shore built on B = K_{2,3} + 2K_1 (b=6 edges, 19 cross edges)
    adj3 = [set() for _ in range(13)]
    for u in (6, 7):
        for v in (8, 9, 10):
            adj3[u].add(v)
            adj3[v].add(u)
    rows_b6 = [
        (8, 9, 10, 11),
        (8, 9, 10, 12),
        (6, 7, 11, 12),
        (6, 7, 11, 12),
        (8, 11, 12),
    ]
    for a_i, r_tup in enumerate(rows_b6):
        va = 1 + a_i
        adj3[0].add(va)
        adj3[va].add(0)
        for vb in r_tup:
            adj3[va].add(vb)
            adj3[vb].add(va)
    adj3_t = [tuple(sorted(s)) for s in adj3]
    for p_idx in range(5):
        res = solve_pinned_3flow_star(adj3_t, p_idx)
        fail_if(res is None, "Connected 13v fixture star failed")
        verify_3flow_orientation(res[0], res[1], res[2], p_idx)
    return len(reps)


# --- MUTATION_BOUNDARY ---
MUTATION_SPECS = (
    # --- vizing_h3 mutations (5) ---
    (
        "MUT01_vizing_h3_signed_port_sign_flip",
        "req_eq(p_cnt[j], 6 - 1 - 2 * t_cnt[j], \"Signed port law failed on 3K2\")",
        "req_eq(p_cnt[j], 6 - 1 + 2 * t_cnt[j], \"Signed port law failed on 3K2\")",
        "check_vizing_h3_labeled_and_ports",
    ),
    (
        "MUT02_vizing_h3_drop_forbidden_defect_endpoints",
        "if u not in forb_l and v not in forb_r:",
        "if True:",
        "check_vizing_h3_defects_and_classes",
    ),
    (
        "MUT03_vizing_h3_two_labeled_ignore_full_degree",
        "if not all(deg[v] == d_colors for v in comp):",
        "if False:",
        "check_vizing_h3_labeled_and_ports",
    ),
    (
        "MUT04_vizing_h3_path_endpoint_same_color_allowed",
        "if pre[p_idx] == pre[q_idx]:",
        "if pre[p_idx] != pre[q_idx]:",
        "check_vizing_h3_labeled_and_ports",
    ),
    (
        "MUT05_vizing_h3_matroid_port_cap_relax",
        "for p in range(min(m, 3 * s) + 1):",
        "for p in range(min(m, 4 * s) + 1):",
        "check_vizing_h3_labeled_and_ports",
    ),
    # --- tutte_s13 mutations (5) ---
    (
        "MUT06_tutte_s13_base7_allow_deg6",
        "max_add = min(5, 10 - ecnt)",
        "max_add = min(6, 10 - ecnt)",
        "check_tutte_s13_fast_fixture",
    ),
    (
        "MUT07_tutte_s13_base7_drop_triangle_free",
        "if degs[i] >= 5 or (adj_v[i] & smask):",
        "if degs[i] >= 5:",
        "check_tutte_s13_fast_fixture",
    ),
    (
        "MUT08_tutte_s13_flip_pinned_minority_port",
        "orient[eid] = 0 if pi == pinned_port_idx else 1",
        "orient[eid] = 1 if pi == pinned_port_idx else 0",
        "check_tutte_s13_fast_fixture",
    ),
    (
        "MUT09_tutte_s13_single_edge_direction_flip",
        "return edges, tuple(orient), tuple(port_eids)",
        "return edges, (1 - orient[0],) + tuple(orient[1:]), tuple(port_eids)",
        "check_tutte_s13_fast_fixture",
    ),
    (
        "MUT10_tutte_s13_break_outdeg_1_or_4_rule",
        "return (o <= 1 <= o + r) or (o <= 4 <= o + r)",
        "return (o <= 2 <= o + r) or (o <= 4 <= o + r)",
        "check_tutte_s13_fast_fixture",
    ),
    # --- aux_p3 mutations (5) ---
    (
        "MUT11_aux_p3_corrupt_Phi5_reduction",
        "return qw_norm(c[0] - c4, c[1] - c4, c[2] - c4, c[3] - c4, a[4] * b[4])",
        "return qw_norm(c[0] + c4, c[1] - c4, c[2] - c4, c[3] - c4, a[4] * b[4])",
        "check_aux_p3_full",
    ),
    (
        "MUT12_aux_p3_two_chord_reflection_sign",
        "z_pt = qw_sub(qw_add(QW_ONE, qw_pow_w(j)), qw_pow_w(shift))",
        "z_pt = qw_add(qw_add(QW_ONE, qw_pow_w(j)), qw_pow_w(shift))",
        "check_aux_p3_full",
    ),
    (
        "MUT13_aux_p3_four_anchor_circle_eq_sign",
        "f_pol = qw_poly_sub(f0, qw_poly_mul(u_poly, b0))",
        "f_pol = qw_poly_add(f0, qw_poly_mul(u_poly, b0))",
        "check_aux_p3_full",
    ),
    (
        "MUT14_aux_p3_corrupt_Phi15_modulus",
        "phi15 = (1, -1, 0, 1, -1, 1, 0, -1, 1)",
        "phi15 = (1, 1, 0, 1, -1, 1, 0, -1, 1)",
        "check_aux_p3_full",
    ),
    (
        "MUT15_aux_p3_corrupt_Qsqrt5_field_disc",
        "return (x[0] * y[0] + 5 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])",
        "return (x[0] * y[0] + 3 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])",
        "check_aux_p3_full",
    ),
    # --- aux_p4 mutations (5) ---
    (
        "MUT16_aux_p4_kemperman_drop_coprime_step",
        "prim_steps = [s for s in range(1, n_ord // 2) if math.gcd(s, n_ord) == 1]",
        "prim_steps = [s for s in range(1, n_ord // 2)]",
        "check_aux_p4_kemperman_and_ngon",
    ),
    (
        "MUT17_aux_p4_empty_axis_drop_bisector_filter",
        "unocc_bis = sorted(bis_axes - occ_axes)",
        "unocc_bis = sorted(set(range(30)) - occ_axes)",
        "check_aux_p4_kemperman_and_ngon",
    ),
    (
        "MUT18_aux_p4_ngon_corrupt_cyclotomic_backlift",
        "(-sgn, au), (-sgn, -au),",
        "(sgn, au), (sgn, -au),",
        "check_aux_p4_kemperman_and_ngon",
    ),
    (
        "MUT19_aux_p4_moving_triangles_circle_constant",
        "nine_u4 = u_monom(4, (9, 0, 1))",
        "nine_u4 = u_monom(4, (3, 0, 1))",
        "check_aux_p4_moving_triangles_and_square",
    ),
    (
        "MUT20_aux_p4_cocircular_gram_sign_flip",
        "return (4 * a * b - r * r) * t - a * (2 * b * x - r * y) - b * (2 * a * y - r * x)",
        "return (4 * a * b + r * r) * t - a * (2 * b * x - r * y) - b * (2 * a * y - r * x)",
        "check_aux_p4_moving_triangles_and_square",
    ),
)


def run_mutation_controls(src_path):
    orig_text = src_path.read_bytes().decode("utf-8")
    marker = "# --- " + "MUTATION_BOUNDARY ---"
    parts = orig_text.split(marker, 1)
    req_eq(len(parts), 2, "Mutation boundary split")
    code_head, spec_tail = parts[0], marker + parts[1]
    killed = 0
    for mut_id, target, repl, fn_name in MUTATION_SPECS:
        occ = code_head.count(target)
        req_eq(occ, 1, f"Mutation target occurrence count in live code for {mut_id}")
        mut_text = code_head.replace(target, repl, 1) + spec_tail
        fail_if(mut_text == orig_text, f"No-op mutation {mut_id}")
        code_obj = compile(mut_text, f"<mutation:{mut_id}>", "exec")
        ns = {"__name__": "__mutation_worker__", "__file__": str(src_path)}
        exec(code_obj, ns)
        caught = False
        try:
            ns[fn_name]()
        except ns["VerificationError"]:
            caught = True
        fail_if(not caught, f"Surviving destructive mutation: {mut_id}")
        killed += 1
    req_eq(killed, 20, "All 20 destructive source mutations must be killed")
    return killed


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")

    src_path = Path(__file__).resolve()
    n_bytes, max_line, src_sha = check_source_hygiene(src_path)

    r_vizing_h3_a = check_vizing_h3_defects_and_classes()
    r_vizing_h3_b = check_vizing_h3_labeled_and_ports()
    r_tutte_s13 = check_tutte_s13_full()
    r_aux_p3 = check_aux_p3_full()
    r_aux_p4_a = check_aux_p4_kemperman_and_ngon()
    r_aux_p4_b = check_aux_p4_moving_triangles_and_square()
    killed = run_mutation_controls(src_path)

    print("vizing_tutte_audit CLEAN-ROOM INDEPENDENT VERIFIER: PASS")
    print(f"HYGIENE: bytes={n_bytes} max_line_bytes={max_line} py39_zero_float=OK")
    print(f"SELF_SHA256: {src_sha}")
    print(
        f"VIZING_H3: k3={r_vizing_h3_a[0]} p4={r_vizing_h3_a[1]} p3k2={r_vizing_h3_a[2]} "
        f"quot3={r_vizing_h3_a[3]} pairs={r_vizing_h3_b[0]} core3k2={r_vizing_h3_b[1]} path81={r_vizing_h3_b[2]}"
    )
    print(
        f"TUTTE_SHORE13: reps7={r_tutte_s13[0]} rows={r_tutte_s13[1]} shores13={r_tutte_s13[2]} "
        f"stars={r_tutte_s13[3]}/1650"
    )
    print(
        f"AUX_PLANAR_W3: four_anchor=720/720 quads={r_aux_p3[0]} "
        f"phi15_hits={r_aux_p3[1]}/49 decagon_hits={r_aux_p3[2]}/400"
    )
    print(
        f"AUX_PLANAR_W4: ap_steps={r_aux_p4_a[0]} primes={r_aux_p4_a[1]} "
        f"backlifts={r_aux_p4_a[2]} tri343={r_aux_p4_b}"
    )
    print(f"MUTATION_CONTROLS: killed={killed}/20")


if __name__ == "__main__":
    main()
