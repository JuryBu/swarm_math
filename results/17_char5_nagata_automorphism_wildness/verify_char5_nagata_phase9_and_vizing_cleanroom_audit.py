import ast
import collections
import hashlib
import itertools as it
import json
import sys
import types
from pathlib import Path


class AuditFailure(Exception):
    pass


def require(cond, msg):
    if not cond:
        raise AuditFailure(msg)


def popcnt(x):
    return bin(x).count("1")


def bit_items(mask):
    out = []
    i = 0
    while mask:
        if mask & 1:
            out.append(i)
        mask >>= 1
        i += 1
    return tuple(out)


def comb_int(n, k):
    if k < 0 or k > n:
        return 0
    res = 1
    for i in range(1, k + 1):
        res = (res * (n - i + 1)) // i
    return res


def double_fact_odd(m):
    if m <= 0:
        return 1
    res = 1
    cur = 1
    while cur <= m:
        res *= cur
        cur += 2
    return res


# --- Clean-room Target A1: Forest-component Hall & k=2 base-core / pipe census ---

def cr_tree_code(adj, u, parent):
    kids = sorted(cr_tree_code(adj, v, u) for v in adj[u] if v != parent)
    return "(" + "".join(kids) + ")"


def cr_forest_canon(r, edges):
    adj = [[] for _ in range(r)]
    for m in edges:
        u, v = bit_items(m)
        adj[u].append(v)
        adj[v].append(u)
    seen = [False] * r
    sigs = []
    for s in range(r):
        if not seen[s]:
            comp = []
            q = [s]
            seen[s] = True
            while q:
                cur = q.pop()
                comp.append(cur)
                for nxt in adj[cur]:
                    if not seen[nxt]:
                        seen[nxt] = True
                        q.append(nxt)
            best = min(cr_tree_code(adj, root, -1) for root in comp)
            sigs.append(best)
    sigs.sort()
    return tuple(sigs)


def cr_enum_forests(r):
    if r == 1:
        return ((),)
    out = {}
    for sub in cr_enum_forests(r - 1):
        deg = [0] * (r - 1)
        for m in sub:
            for u in bit_items(m):
                deg[u] += 1
        key0 = cr_forest_canon(r, sub)
        if key0 not in out:
            out[key0] = sub
        for u in range(r - 1):
            if deg[u] < 3:
                cand = sub + ((1 << u) | (1 << (r - 1)),)
                key1 = cr_forest_canon(r, cand)
                if key1 not in out:
                    out[key1] = cand
    return tuple(out[k] for k in sorted(out))


def cr_comp_map(r, edges):
    parent = list(range(r))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    for m in edges:
        u, v = bit_items(m)
        ru, rv = find(u), find(v)
        if ru != rv:
            parent[rv] = ru
    roots = {}
    cid = [0] * r
    for i in range(r):
        ri = find(i)
        if ri not in roots:
            roots[ri] = len(roots)
        cid[i] = roots[ri]
    return tuple(cid)


def cr_hall_ok(r, edges, triples):
    if not triples:
        return True
    cid = cr_comp_map(r, edges)
    tmasks = []
    for tm in triples:
        cm = 0
        for u in bit_items(tm):
            cm |= 1 << cid[u]
        if popcnt(cm) < 2:
            return False
        tmasks.append(cm)
    nt = len(tmasks)
    for sub in range(1, 1 << nt):
        u_mask = 0
        cnt = 0
        for i in range(nt):
            if (sub >> i) & 1:
                u_mask |= tmasks[i]
                cnt += 1
        if popcnt(u_mask) <= cnt:
            return False
    return True


def cr_row_perms(r, raw_cols):
    sig = collections.defaultdict(list)
    for u in range(r):
        key = tuple(sorted((popcnt(m), tag) for m, tag in raw_cols if (m >> u) & 1))
        sig[key].append(u)
    blocks = [sig[k] for k in sorted(sig)]
    perms = [[]]
    for blk in blocks:
        nxt = []
        for p in perms:
            for bp in it.permutations(blk):
                nxt.append(p + list(bp))
        perms = nxt
    out = []
    for p in perms:
        inv = [0] * r
        for new_idx, old_idx in enumerate(p):
            inv[old_idx] = new_idx
        out.append(tuple(inv))
    return tuple(out)


def cr_apply_perm_mask(mask, perm):
    res = 0
    for u in bit_items(mask):
        res |= 1 << perm[u]
    return res


def cr_canon_y(r, raw_cols):
    perms = cr_row_perms(r, raw_cols)
    best = None
    maps = []
    for p in perms:
        mapped = tuple(sorted((cr_apply_perm_mask(m, p), tag) for m, tag in raw_cols))
        if best is None or mapped < best:
            best = mapped
            maps = [p]
        elif mapped == best:
            maps.append(p)
    p0 = maps[0]
    inv0 = [0] * r
    for u, img in enumerate(p0):
        inv0[img] = u
    stab = tuple(tuple(p[inv0[j]] for j in range(r)) for p in maps)
    return best, stab


def cr_pairings6(items):
    if not items:
        return ((),)
    first = items[0]
    rest = items[1:]
    res = []
    for idx, partner in enumerate(rest):
        if (first[0] & partner[0]) == 0:
            rem = rest[:idx] + rest[idx + 1 :]
            pair = (first, partner) if first <= partner else (partner, first)
            for tail in cr_pairings6(rem):
                if not tail or pair <= tail[0]:
                    res.append((pair,) + tail)
    return tuple(res)


def cr_enum_bases_k2(r):
    k = 2
    triples_all = tuple(
        (1 << a) | (1 << b) | (1 << c)
        for a, b, c in it.combinations(range(r), 3)
    )
    y_seen = {}
    for ed in cr_enum_forests(r):
        eps = r - 1 - len(ed)
        if eps < 0 or eps > k:
            continue
        if r + 2 - eps > 6 + (k - eps):
            continue
        for tr in it.combinations_with_replacement(triples_all, eps):
            if not cr_hall_ok(r, ed, tr):
                continue
            deg = [0] * r
            for m in ed + tr:
                for u in bit_items(m):
                    deg[u] += 1
            if max(deg) > 3:
                continue
            for anom2 in range(min(k - eps, len(ed)) + 1):
                for chosen in it.combinations(range(len(ed)), anom2):
                    cset = set(chosen)
                    raw = [(ed[i], 1 if i in cset else 0) for i in range(len(ed))]
                    raw.extend((tm, 1) for tm in tr)
                    cy, stab = cr_canon_y(r, raw)
                    if cy not in y_seen:
                        y_seen[cy] = stab
    bases = []
    for cy in sorted(y_seen):
        stab = y_seen[cy]
        rem_deg = [3] * r
        y_anom = 0
        for m, tag in cy:
            y_anom += tag
            for u in bit_items(m):
                rem_deg[u] -= 1
        x_anom = k - y_anom
        slots = []
        for u in range(r):
            slots.extend([u] * rem_deg[u])
        if len(slots) > 6 + x_anom:
            continue
        x_Assigns = set()

        def place_slots(idx, masks, used_two):
            if idx == len(slots):
                rem_x = x_anom - used_two
                normal_idx = [i for i in range(6) if popcnt(masks[i]) <= 1]
                for extra in it.combinations(normal_idx, rem_x):
                    eset = set(extra)
                    full = tuple(
                        (masks[i], 1 if (popcnt(masks[i]) == 2 or i in eset) else 0)
                        for i in range(6)
                    )
                    x_Assigns.add(tuple(sorted(full)))
                return
            row_u = slots[idx]
            bit_u = 1 << row_u
            seen_cfg = set()
            for i in range(6):
                cur_m = masks[i]
                if cur_m & bit_u:
                    continue
                pc = popcnt(cur_m)
                if pc == 2:
                    continue
                if pc == 1 and used_two >= x_anom:
                    continue
                cfg = (cur_m, pc)
                if cfg in seen_cfg:
                    continue
                seen_cfg.add(cfg)
                nxt = list(masks)
                nxt[i] = cur_m | bit_u
                place_slots(idx + 1, nxt, used_two + (1 if pc == 1 else 0))

        place_slots(0, [0] * 6, 0)
        orbits = set()
        for xa in sorted(x_Assigns):
            for pairing in cr_pairings6(xa):
                best_p = None
                for p in stab:
                    mp = []
                    for (m1, t1), (m2, t2) in pairing:
                        a1 = (cr_apply_perm_mask(m1, p), t1)
                        a2 = (cr_apply_perm_mask(m2, p), t2)
                        mp.append((a1, a2) if a1 <= a2 else (a2, a1))
                    mp_t = tuple(sorted(mp))
                    if best_p is None or mp_t < best_p:
                        best_p = mp_t
                orbits.add(best_p)
        for orb in sorted(orbits):
            bases.append((cy, orb))
    return tuple(bases)


def cr_pipe_count(cy, pairing):
    a_ord = sum(1 for _, tag in cy if tag == 0)
    f_pairs = 0
    for (_, t1), (_, t2) in pairing:
        if t1 == 0:
            a_ord += 1
        if t2 == 0:
            a_ord += 1
        if t1 == 0 and t2 == 0:
            f_pairs += 1
    total = 0
    for t in range(a_ord // 2 + 1):
        for j in range(min(f_pairs, t) + 1):
            sign = -1 if (j & 1) else 1
            term = (
                sign
                * comb_int(f_pairs, j)
                * comb_int(a_ord - 2 * j, 2 * (t - j))
                * double_fact_odd(2 * t - 2 * j - 1)
            )
            total += term
    return total


# --- Clean-room Target A2: r=1 31 patterns, Kempe game, deck veto, and 400 outer-tree cores ---

def cr_proper_edge_colorings(n_verts, edges, port_edges_idx):
    m = len(edges)
    used_mask = [0] * n_verts
    assign = [0] * m
    words_out = set()

    def dfs(idx):
        if idx == m:
            w = tuple(assign[p] for p in port_edges_idx)
            words_out.add(w)
            return
        u, v = edges[idx]
        avail = ~(used_mask[u] | used_mask[v]) & 7
        for c in (0, 1, 2):
            bit = 1 << c
            if avail & bit:
                if idx == 0 and c != 0:
                    continue
                assign[idx] = c
                used_mask[u] |= bit
                used_mask[v] |= bit
                dfs(idx + 1)
                used_mask[u] ^= bit
                used_mask[v] ^= bit

    dfs(0)
    full = set()
    perms3 = tuple(it.permutations((0, 1, 2)))
    for w in words_out:
        for pm in perms3:
            full.add(tuple(pm[c] for c in w))
    return full


def cr_can_extend_word(n_verts, edges, port_idx, target_word, skip_edge):
    used = [0] * n_verts
    active_edges = []
    for idx, (u, v) in enumerate(edges):
        if idx == skip_edge:
            continue
        if idx in port_idx:
            c = target_word[port_idx[idx]]
            bit = 1 << c
            if (used[u] & bit) or (used[v] & bit):
                return False
            used[u] |= bit
            used[v] |= bit
        else:
            active_edges.append((u, v))

    def dfs(k):
        if k == len(active_edges):
            return True
        best_i = -1
        best_cnt = 4
        best_av = 0
        for i in range(k, len(active_edges)):
            u, v = active_edges[i]
            av = ~(used[u] | used[v]) & 7
            cnt = popcnt(av)
            if cnt == 0:
                return False
            if cnt < best_cnt:
                best_cnt = cnt
                best_i = i
                best_av = av
                if cnt == 1:
                    break
        active_edges[k], active_edges[best_i] = active_edges[best_i], active_edges[k]
        u, v = active_edges[k]
        ok = False
        for c in (0, 1, 2):
            bit = 1 << c
            if best_av & bit:
                used[u] |= bit
                used[v] |= bit
                if dfs(k + 1):
                    ok = True
                used[u] ^= bit
                used[v] ^= bit
                if ok:
                    break
        active_edges[k], active_edges[best_i] = active_edges[best_i], active_edges[k]
        return ok

    return dfs(0)


def cr_canon_word(w):
    mp = {}
    out = []
    for c in w:
        if c not in mp:
            mp[c] = len(mp)
        out.append(mp[c])
    return tuple(out)


def cr_all_canon_words(n_ports):
    out = []

    def rec(prefix, high):
        if len(prefix) == n_ports:
            out.append(tuple(prefix))
            return
        for c in range(min(3, high + 2)):
            rec(prefix + [c], max(high, c))

    rec([], -1)
    return tuple(out)


def cr_kempe_fixed_point(good_canon, n_ports, n_direct):
    all_w = cr_all_canon_words(n_ports)
    bad = {w for w in all_w if w not in good_canon}
    changed = True
    while changed and bad:
        changed = False
        survivors = set()
        for w in bad:
            repaired = False
            for a, b in ((0, 1), (0, 2), (1, 2)):
                left = []
                right = []
                for idx, c in enumerate(w):
                    is_sleeve = idx >= n_direct
                    if (is_sleeve and c == a) or ((not is_sleeve) and c == b):
                        left.append(idx)
                    elif (is_sleeve and c == b) or ((not is_sleeve) and c == a):
                        right.append(idx)
                if len(left) > len(right):
                    left, right = right, left
                all_adv_escaped = True
                for img in it.permutations(right, len(left)):
                    blocks = [(u, v) for u, v in zip(left, img)]
                    used_r = set(img)
                    blocks.extend((v,) for v in right if v not in used_r)
                    nb = len(blocks)
                    found_escape = False
                    for mask in range(1, 1 << nb):
                        arr = list(w)
                        for bi in range(nb):
                            if (mask >> bi) & 1:
                                for pos in blocks[bi]:
                                    arr[pos] = a + b - arr[pos]
                        if cr_canon_word(arr) not in bad:
                            found_escape = True
                            break
                    if not found_escape:
                        all_adv_escaped = False
                        break
                if all_adv_escaped:
                    repaired = True
                    break
            if not repaired:
                survivors.add(w)
            else:
                changed = True
        bad = survivors
    return bad


def cr_audit_r1_and_400_trees(bases_r1):
    require(len(bases_r1) == 4, "r=1 bases count mismatch")
    tot_pat = 0
    kempe_rep = 0
    vetoed = 0
    open_cnt = 0
    residual_three = []
    for b_idx, (cy, pairing) in enumerate(bases_r1):
        require(len(cy) == 0, "r=1 must have empty Y")
        x_verts = []
        for p_i, (e1, e2) in enumerate(pairing):
            x_verts.append((2 * p_i, e1[0], e1[1]))
            x_verts.append((2 * p_i + 1, e2[0], e2[1]))
        base_edges = [(0, 1), (2, 3), (4, 5)]
        direct_sites = []
        ord_sites = []
        for vid, rmask, is_anom in x_verts:
            deg_used = 1
            if rmask & 1:
                base_edges.append((vid, 6))
                deg_used += 1
            rem = 3 - deg_used
            if is_anom:
                direct_sites.extend([vid] * rem)
            else:
                require(rem >= 1, "ordinary X vertex missing I2 slot")
                ord_sites.append(vid)
                direct_sites.extend([vid] * (rem - 1))

        def enum_pipe_splits(rem_ord):
            if not rem_ord:
                return [((), ())]
            first = rem_ord[0]
            tail = rem_ord[1:]
            ans = [((first,) + sp, pp) for sp, pp in enum_pipe_splits(tail)]
            for idx, partner in enumerate(tail):
                if partner != (first ^ 1):
                    rest = tail[:idx] + tail[idx + 1 :]
                    for sp, pp in enum_pipe_splits(rest):
                        ans.append((sp, ((first, partner),) + pp))
            return ans

        for sp, pp in enum_pipe_splits(tuple(ord_sites)):
            tot_pat += 1
            edges = list(base_edges)
            nxt_v = 7
            for u, v in pp:
                edges.append((u, nxt_v))
                edges.append((v, nxt_v))
                nxt_v += 1
            port_indices = []
            for u in direct_sites:
                port_indices.append(len(edges))
                edges.append((u, nxt_v))
                nxt_v += 1
            for u in sp:
                mid = nxt_v
                leaf = nxt_v + 1
                nxt_v += 2
                edges.append((u, mid))
                port_indices.append(len(edges))
                edges.append((mid, leaf))
            internal_edge_ids = [
                ei for ei in range(len(edges)) if ei not in set(port_indices)
            ]
            good_raw = cr_proper_edge_colorings(nxt_v, edges, port_indices)
            good_canon = {cr_canon_word(w) for w in good_raw}
            bad_fp = cr_kempe_fixed_point(good_canon, len(port_indices), len(direct_sites))
            if not bad_fp:
                kempe_rep += 1
                continue
            p_map = {ei: pi for pi, ei in enumerate(port_indices)}
            has_veto = False
            for del_ei in internal_edge_ids:
                witness_found = False
                for bw in bad_fp:
                    if cr_can_extend_word(nxt_v, edges, p_map, bw, del_ei):
                        witness_found = True
                        break
                if not witness_found:
                    has_veto = True
                    break
            if has_veto:
                vetoed += 1
            else:
                open_cnt += 1
                if (b_idx, sp, pp) in (
                    (2, (1, 2), ((0, 5),)),
                    (3, (1, 5), ((0, 3),)),
                    (3, (1, 3), ((0, 5),)),
                ):
                    residual_three.append((b_idx, sp, pp, bad_fp))
    require(
        (tot_pat, kempe_rep, vetoed, open_cnt) == (31, 14, 7, 10),
        "r=1 census mismatch",
    )
    require(len(residual_three) == 3, "missing residual three r=1 configurations")
    allowed_pairs = {(0, 3), (0, 4), (2, 3), (2, 4), (3, 4)}
    for b_idx, sp, pp, bad_fp in residual_three:
        same_sl = [w for w in bad_fp if w[5] == w[6]]
        cnt2 = [w for w in same_sl if w[:5].count(w[5]) == 2]
        cnt01 = [w for w in same_sl if w[:5].count(w[5]) in (0, 1)]
        require(len(cnt01) == 0, "unexpected 0/1 direct match in same-sleeve bad orbit")
        if b_idx == 3:
            require(len(cnt2) == 0 and len(same_sl) == 8, "anom {2,4} same-sleeve count")
        else:
            require(len(cnt2) == 10 and len(same_sl) == 18, "anom {3,4} same-sleeve count")
            got_pairs = set()
            for w in cnt2:
                idxs = tuple(i for i in range(5) if w[i] == w[5])
                got_pairs.add(idxs)
            require(got_pairs == allowed_pairs, "support B mismatch")

    core_direct_src = (0, 2, 3, 4, 4)
    counts_by_s = {}
    for s in (2, 3, 4):
        s_cnt = 0
        for f_edges in cr_enum_forests(s):
            if len(f_edges) != s - 2:
                continue
            cid = cr_comp_map(s, f_edges)
            c0 = [u for u in range(s) if cid[u] == 0]
            c1 = [u for u in range(s) if cid[u] == 1]
            require(len(c0) > 0 and len(c1) > 0, "not a 2-tree forest")
            w_choices = [()] + [(u,) for u in range(s)] + list(it.combinations(range(s), 2))
            for w0_nb in w_choices:
                for w1_nb in w_choices:
                    for d0 in range(-1, s):
                        for d2 in range(-1, s):
                            for d3 in range(-1, s):
                                for d4 in range(-1, s):
                                    if d3 >= 0 and d3 == d4:
                                        continue
                                    locs = (d0, -1, d2, d3, d4)
                                    deg_t = [0] * s
                                    for m in f_edges:
                                        for u in bit_items(m):
                                            deg_t[u] += 1
                                    for u in w0_nb:
                                        deg_t[u] += 1
                                    for u in w1_nb:
                                        deg_t[u] += 1
                                    for loc_v in locs:
                                        if loc_v >= 0:
                                            deg_t[loc_v] += 1
                                    if any(d != 3 for d in deg_t):
                                        continue
                                    l_ports = [i for i, lv in enumerate(locs) if lv in c0]
                                    r_ports = [i for i, lv in enumerate(locs) if lv in c1]
                                    if not l_ports or not r_ports:
                                        continue
                                    ok_b = True
                                    for li in l_ports:
                                        for ri in r_ports:
                                            pair = (li, ri) if li < ri else (ri, li)
                                            if pair not in allowed_pairs:
                                                ok_b = False
                                                break
                                        if not ok_b:
                                            break
                                    if not ok_b:
                                        continue
                                    tri = False
                                    for u in range(s):
                                        tnb = {core_direct_src[i] for i, lv in enumerate(locs) if lv == u}
                                        if (0 in tnb and 1 in tnb) or (2 in tnb and 3 in tnb) or (4 in tnb and 5 in tnb):
                                            tri = True
                                            break
                                    if tri:
                                        continue
                                    exp_edges = [
                                        (0, 1), (2, 3), (4, 5),
                                        (1, 6), (3, 6), (5, 6),
                                        (0, 7), (5, 7),
                                        (1, 8), (8, 10),
                                        (2, 9), (9, 11),
                                    ]
                                    nv = 12 + s
                                    for u in w0_nb:
                                        exp_edges.append((10, 12 + u))
                                    for u in w1_nb:
                                        exp_edges.append((11, 12 + u))
                                    for i, lv in enumerate(locs):
                                        if lv >= 0:
                                            exp_edges.append((core_direct_src[i], 12 + lv))
                                    port_e = {}
                                    p_ord = 0
                                    for i, lv in enumerate(locs):
                                        if lv < 0:
                                            port_e[len(exp_edges)] = p_ord
                                            p_ord += 1
                                            exp_edges.append((core_direct_src[i], nv))
                                            nv += 1
                                    for _ in range(2 - len(w0_nb)):
                                        port_e[len(exp_edges)] = p_ord
                                        p_ord += 1
                                        exp_edges.append((10, nv))
                                        nv += 1
                                    for _ in range(2 - len(w1_nb)):
                                        port_e[len(exp_edges)] = p_ord
                                        p_ord += 1
                                        exp_edges.append((11, nv))
                                        nv += 1
                                    for m in f_edges:
                                        u, v = bit_items(m)
                                        t_mid = nv
                                        i_sl = nv + 1
                                        leaf = nv + 2
                                        nv += 3
                                        exp_edges.append((12 + u, t_mid))
                                        exp_edges.append((12 + v, t_mid))
                                        exp_edges.append((t_mid, i_sl))
                                        port_e[len(exp_edges)] = p_ord
                                        p_ord += 1
                                        exp_edges.append((i_sl, leaf))
                                    require(p_ord == 3, "expanded core port count != 3")
                                    require(
                                        cr_can_extend_word(nv, exp_edges, port_e, (0, 1, 2), -1),
                                        "expanded core failed 012 coloring",
                                    )
                                    s_cnt += 1
        counts_by_s[s] = s_cnt
    require(counts_by_s == {2: 38, 3: 112, 4: 250}, "400 outer-tree count mismatch")
    return counts_by_s


# --- Clean-room Target A3: Dual-flaw theorem (511 cases) & C5/C6 minimal static cap wall ---

def cr_bipartite_cover_matching(left_req, right_nodes, edges_lr):
    adj = {u: [] for u in left_req}
    for eid, u, v in edges_lr:
        if u in adj and v in right_nodes:
            adj[u].append((v, eid))
    match_r = {}
    match_e = {}
    for u in left_req:
        vis_l = {u}
        vis_r = set()
        parent = {}
        q = [u]
        aug_v = None
        while q and aug_v is None:
            cur = q.pop(0)
            for v, eid in adj[cur]:
                if v in vis_r:
                    continue
                vis_r.add(v)
                parent[v] = (cur, eid)
                if v not in match_r:
                    aug_v = v
                    break
                nxt_u = match_r[v]
                if nxt_u not in vis_l:
                    vis_l.add(nxt_u)
                    q.append(nxt_u)
        if aug_v is None:
            return None, (vis_l, vis_r)
        v = aug_v
        while True:
            pu, peid = parent[v]
            prev_v = None
            for rv, lu in match_r.items():
                if lu == pu:
                    prev_v = rv
                    break
            match_r[v] = pu
            match_e[v] = peid
            if pu == u:
                break
            v = prev_v
    return set(match_e.values()), None


def cr_md_merge(left_req, right_req, m_left, m_right, edges_by_id):
    deg = collections.defaultdict(list)
    for eid in m_left:
        u, v = edges_by_id[eid]
        deg[("L", u)].append((("R", v), eid, 0))
        deg[("R", v)].append((("L", u), eid, 0))
    for eid in m_right:
        u, v = edges_by_id[eid]
        deg[("L", u)].append((("R", v), eid, 1))
        deg[("R", v)].append((("L", u), eid, 1))
    seen = set()
    chosen = set()
    for node in list(deg):
        if node in seen:
            continue
        comp_nodes = []
        comp_e0 = set()
        comp_e1 = set()
        q = [node]
        seen.add(node)
        while q:
            cur = q.pop()
            comp_nodes.append(cur)
            for nxt, eid, src in deg[cur]:
                if src == 0:
                    comp_e0.add(eid)
                else:
                    comp_e1.add(eid)
                if nxt not in seen:
                    seen.add(nxt)
                    q.append(nxt)
        cov0 = set()
        for eid in comp_e0:
            u, v = edges_by_id[eid]
            cov0.add(("L", u))
            cov0.add(("R", v))
        ok0 = all(
            (n in cov0)
            for n in comp_nodes
            if (n[0] == "L" and n[1] in left_req) or (n[0] == "R" and n[1] in right_req)
        )
        if ok0:
            chosen |= comp_e0
        else:
            chosen |= comp_e1
    return chosen


def cr_koeing_bipartite_color(n_verts, edges_sub, max_d):
    cols = {}
    used = [set() for _ in range(n_verts)]
    for idx, (u, v) in enumerate(edges_sub):
        free_u = [c for c in range(max_d) if c not in used[u]]
        free_v = [c for c in range(max_d) if c not in used[v]]
        require(len(free_u) > 0 and len(free_v) > 0, "residual degree exceeds Delta-1")
        common = [c for c in free_u if c in free_v]
        if common:
            c = common[0]
            cols[idx] = c
            used[u].add(c)
            used[v].add(c)
            continue
        cu = free_u[0]
        cv = free_v[0]
        adj_c = [{} for _ in range(n_verts)]
        for e_done, col_done in cols.items():
            if col_done in (cu, cv):
                a, b = edges_sub[e_done]
                adj_c[a][col_done] = (b, e_done)
                adj_c[b][col_done] = (a, e_done)
        cur = u
        want = cv
        flip_e = []
        while want in adj_c[cur]:
            nxt, eid_f = adj_c[cur][want]
            flip_e.append(eid_f)
            cur = nxt
            want = cu if want == cv else cv
        for eid_f in flip_e:
            a, b = edges_sub[eid_f]
            old_c = cols[eid_f]
            new_c = cu if old_c == cv else cv
            used[a].remove(old_c)
            used[b].remove(old_c)
            cols[eid_f] = new_c
        for eid_f in flip_e:
            a, b = edges_sub[eid_f]
            used[a].add(cols[eid_f])
            used[b].add(cols[eid_f])
        cols[idx] = cv
        used[u].add(cv)
        used[v].add(cv)
    return [cols[i] for i in range(len(edges_sub))]


def cr_dual_flaw_solve(n_verts, edges, left_set, delta):
    deg = [0] * n_verts
    flaw_l = []
    flaw_r = []
    cross = []
    for eid, (u, v) in enumerate(edges):
        require(u != v, "loop not allowed")
        deg[u] += 1
        deg[v] += 1
        ul = u in left_set
        vl = v in left_set
        if ul and vl:
            flaw_l.append(eid)
        elif (not ul) and (not vl):
            flaw_r.append(eid)
        else:
            lu, rv = (u, v) if ul else (v, u)
            cross.append((eid, lu, rv))
    require(max(deg) <= delta, "max degree exceeds delta")
    require(len(flaw_l) <= 1 and len(flaw_r) <= 1, "more than one flaw on a shore")
    locked = set()
    for eid in flaw_l + flaw_r:
        u, v = edges[eid]
        locked.add(u)
        locked.add(v)
    right_set = set(range(n_verts)) - set(left_set)
    avail_l = set(left_set) - locked
    avail_r = set(right_set) - locked
    req_l = {u for u in avail_l if deg[u] == delta}
    req_r = {v for v in avail_r if deg[v] == delta}
    filt_cross = [(eid, u, v) for eid, u, v in cross if u in avail_l and v in avail_r]
    ml, fail_l = cr_bipartite_cover_matching(req_l, avail_r, filt_cross)
    if ml is None:
        s_set, n_set = fail_l
        require(len(flaw_r) == 1, "Hall failure impossible without opposite flaw")
        fu, fv = edges[flaw_r[0]]
        w_set = set(s_set) | set(n_set) | {fu, fv}
        ew = sum(1 for u, v in edges if u in w_set and v in w_set)
        require(ew > delta * (len(w_set) // 2), "invalid overfull witness L")
        return None, tuple(sorted(w_set))
    cross_rl = [(eid, v, u) for eid, u, v in filt_cross]
    mr, fail_r = cr_bipartite_cover_matching(req_r, avail_l, cross_rl)
    if mr is None:
        s_set, n_set = fail_r
        require(len(flaw_l) == 1, "Hall failure impossible without opposite flaw")
        fu, fv = edges[flaw_l[0]]
        w_set = set(s_set) | set(n_set) | {fu, fv}
        ew = sum(1 for u, v in edges if u in w_set and v in w_set)
        require(ew > delta * (len(w_set) // 2), "invalid overfull witness R")
        return None, tuple(sorted(w_set))
    eb_map = {eid: (u, v) for eid, u, v in filt_cross}
    merged = cr_md_merge(req_l, req_r, ml, mr, eb_map)
    col0 = set(flaw_l + flaw_r) | merged
    rem_ids = [eid for eid in range(len(edges)) if eid not in col0]
    rem_edges = [edges[eid] for eid in rem_ids]
    sub_cols = cr_koeing_bipartite_color(n_verts, rem_edges, delta - 1)
    ans = [0] * len(edges)
    for eid, c in zip(rem_ids, sub_cols):
        ans[eid] = c + 1
    for v in range(n_verts):
        inc_c = [ans[eid] for eid, (a, b) in enumerate(edges) if a == v or b == v]
        require(len(inc_c) == len(set(inc_c)) and max(inc_c + [0]) < delta, "bad coloring")
    return tuple(ans), None


def cr_audit_511_dual_flaw():
    left = {0, 1}
    cross_all = tuple((u, v) for u in (0, 1) for v in (2, 3, 4))
    fl_opts = ((), ((0, 1),))
    fr_opts = ((), ((2, 3),), ((2, 4),), ((3, 4),))
    col_cnt = 0
    ovf_cnt = 0
    for mask in range(1 << len(cross_all)):
        cb = tuple(cross_all[i] for i in range(len(cross_all)) if (mask >> i) & 1)
        for fl in fl_opts:
            for fr in fr_opts:
                es = cb + fl + fr
                if not es:
                    continue
                deg = [0] * 5
                for u, v in es:
                    deg[u] += 1
                    deg[v] += 1
                d = max(deg)
                c, w = cr_dual_flaw_solve(5, es, left, d)
                if c is not None:
                    col_cnt += 1
                else:
                    require(w is not None, "neither coloring nor witness")
                    ovf_cnt += 1
    require((col_cnt, ovf_cnt) == (484, 27), "511 dual-flaw census mismatch")
    return col_cnt, ovf_cnt


def cr_cycle_sleeve_words(ell):
    edges = [(i, (i + 1) % ell) for i in range(ell)]
    ports = []
    nv = ell
    for v in range(1, ell):
        ports.append(len(edges))
        edges.append((v, nv))
        nv += 1
    return cr_proper_edge_colorings(nv, edges, ports)


def cr_static_cap_wall(ell):
    target = cr_cycle_sleeve_words(ell)
    p_cnt = ell - 1
    schemes = []
    inclusions = []
    for v in range(1, ell):
        all_pairs = tuple(it.combinations(range(v), 2))
        m_min = v - 1
        m_max = (3 * v - p_cnt) // 2
        skel_seen = set()
        for m in range(m_min, m_max + 1):
            for es in it.combinations(all_pairs, m):
                deg = [0] * v
                adj = [0] * v
                for a, b in es:
                    deg[a] += 1
                    deg[b] += 1
                    adj[a] |= 1 << b
                    adj[b] |= 1 << a
                if max(deg) > 3:
                    continue
                vis = 1
                q = [0]
                while q:
                    cur = q.pop()
                    nxt_m = adj[cur] & ~vis
                    for nb in bit_items(nxt_m):
                        vis |= 1 << nb
                        q.append(nb)
                if vis != (1 << v) - 1:
                    continue
                canon_es = min(
                    tuple(sorted((pm[a], pm[b]) if pm[a] < pm[b] else (pm[b], pm[a]) for a, b in es))
                    for pm in it.permutations(range(v))
                )
                skel_seen.add(canon_es)
        v_schemes = 0
        v_inc = 0
        for skel in sorted(skel_seen):
            deg = [0] * v
            for a, b in skel:
                deg[a] += 1
                deg[b] += 1
            caps_ranges = [range(3 - deg[i] + 1) for i in range(v)]
            for ds in it.product(*caps_ranges):
                if sum(ds) != p_cnt:
                    continue
                edges = list(skel)
                nv = v
                p_idx = []
                sites = []
                for u_v, cnt_p in enumerate(ds):
                    for _ in range(cnt_p):
                        sites.append(u_v)
                        p_idx.append(len(edges))
                        edges.append((u_v, nv))
                        nv += 1
                w_set = cr_proper_edge_colorings(nv, edges, p_idx)
                if not w_set:
                    continue
                seen_layouts = set()
                for pm in it.permutations(range(p_cnt)):
                    layout = tuple(sites[j] for j in pm)
                    if layout in seen_layouts:
                        continue
                    seen_layouts.add(layout)
                    v_schemes += 1
                    if all(tuple(w[j] for j in pm) in target for w in w_set):
                        v_inc += 1
        schemes.append(v_schemes)
        inclusions.append(v_inc)
    return len(target), tuple(schemes), tuple(inclusions)


# --- Clean-room Target B: Ordered-group FM 2D-midpoint solver, 125 slices, virtual layer & composition ---

def cr_fm_project(rows):
    zeros = []
    pos = []
    neg = []
    seen = set()
    for strict, vec in rows:
        if (strict, vec) in seen:
            continue
        seen.add((strict, vec))
        h = vec[0]
        tail = vec[1:]
        if h == 0:
            zeros.append((strict, tail))
        elif h > 0:
            pos.append((strict, h, tail))
        else:
            neg.append((strict, -h, tail))
    out = list(zeros)
    for sp, hp, tp in pos:
        for sn, hn, tn in neg:
            comb = tuple(hn * tp[i] + hp * tn[i] for i in range(len(tp)))
            out.append((sp or sn, comb))
    return out


def cr_fm_recover(rows, tail_sol):
    den = 1
    for _, vec in rows:
        h = abs(vec[0])
        if h > 1:
            den *= h
    lows = []
    highs = []
    for strict, vec in rows:
        h = vec[0]
        dot = sum(vec[i + 1] * tail_sol[i] for i in range(len(tail_sol)))
        if h == 0:
            if strict:
                require(dot > 0, "FM zero-head strict unsatisfied")
            else:
                require(dot >= 0, "FM zero-head nonstrict unsatisfied")
        elif h > 0:
            lows.append((strict, -(den // h) * dot))
        else:
            nh = -h
            highs.append((strict, (den // nh) * dot))
    if not lows and not highs:
        x0 = 0
    elif not highs:
        max_l = max(v for _, v in lows)
        x0 = 2 * max_l + 1
    elif not lows:
        min_u = min(v for _, v in highs)
        x0 = 2 * min_u - 1
    else:
        max_l = max(v for _, v in lows)
        min_u = min(v for _, v in highs)
        require(max_l <= min_u, "FM interval inverted")
        if max_l == min_u:
            bad_s = any(s for s, v in lows if v == max_l) or any(
                s for s, v in highs if v == min_u
            )
            require(not bad_s, "FM degenerate strict interval")
        x0 = max_l + min_u
    sol = (x0,) + tuple(2 * den * v for v in tail_sol)
    for strict, vec in rows:
        val = sum(vec[i] * sol[i] for i in range(len(sol)))
        if strict:
            require(val > 0, "FM recovered strict inequality failed")
        else:
            require(val >= 0, "FM recovered nonstrict inequality failed")
    return sol


def cr_fm_solve(dim, rows):
    if dim == 0:
        for strict, _ in rows:
            if strict:
                return None
        return ()
    proj = cr_fm_project(rows)
    sub = cr_fm_solve(dim - 1, proj)
    if sub is None:
        return None
    return cr_fm_recover(rows, sub)


def cr_fm_order_window(w_vecs, support_exps):
    def w_eval(e):
        k = len(w_vecs[0])
        return tuple(
            sum(e[j] * w_vecs[j][c] for j in range(3)) for c in range(k)
        )

    rows = [
        (True, (1, 0, 0)),
        (True, (0, 1, 0)),
        (True, (0, 0, 1)),
    ]
    for a in support_exps:
        wa = w_eval(a)
        for b in support_exps:
            wb = w_eval(b)
            if wa <= wb:
                rows.append((False, (b[0] - a[0], b[1] - a[1], b[2] - a[2])))
            else:
                rows.append((True, (a[0] - b[0], a[1] - b[1], a[2] - b[2])))
    sol = cr_fm_solve(3, rows)
    require(sol is not None and all(x > 0 for x in sol), "FM window missing positive weight")
    for a in support_exps:
        wa = w_eval(a)
        va = a[0] * sol[0] + a[1] * sol[1] + a[2] * sol[2]
        for b in support_exps:
            wb = w_eval(b)
            vb = b[0] * sol[0] + b[1] * sol[1] + b[2] * sol[2]
            require((wa <= wb) == (va <= vb), "FM order preservation mismatch")
    return sol


def cr_poly_add(p, q, mod_p=5):
    out = dict(p)
    for e, c in q.items():
        nv = (out.get(e, 0) + c) % mod_p
        if nv:
            out[e] = nv
        elif e in out:
            del out[e]
    return out


def cr_poly_sub(p, q, mod_p=5):
    out = dict(p)
    for e, c in q.items():
        nv = (out.get(e, 0) - c) % mod_p
        if nv:
            out[e] = nv
        elif e in out:
            del out[e]
    return out


def cr_poly_mul(p, q, mod_p=5):
    out = {}
    for ea, ca in p.items():
        for eb, cb in q.items():
            e = (ea[0] + eb[0], ea[1] + eb[1], ea[2] + eb[2])
            nv = (out.get(e, 0) + ca * cb) % mod_p
            if nv:
                out[e] = nv
            elif e in out:
                del out[e]
    return out


def cr_poly_pow(p, k, mod_p=5):
    res = {(0, 0, 0): 1}
    base = dict(p)
    n = k
    while n > 0:
        if n & 1:
            res = cr_poly_mul(res, base, mod_p)
        base = cr_poly_mul(base, base, mod_p)
        n >>= 1
    return res


def cr_signal_layer_check(terms, f, f_head, df, g, g_head, dg, wt, n_cap):
    val_fg = {}
    layer_l = {}
    for i, j, coeff in terms:
        cost = i * df + j * dg
        require(cost <= n_cap, "term exceeds virtual cap")
        sc = {(0, 0, 0): coeff % 5} if (coeff % 5) else {}
        term_fg = cr_poly_mul(cr_poly_mul(cr_poly_pow(f, i), cr_poly_pow(g, j)), sc)
        val_fg = cr_poly_add(val_fg, term_fg)
        if cost == n_cap:
            term_ab = cr_poly_mul(cr_poly_mul(cr_poly_pow(f_head, i), cr_poly_pow(g_head, j)), sc)
            layer_l = cr_poly_add(layer_l, term_ab)
    diff = cr_poly_sub(val_fg, layer_l)
    for e, c in diff.items():
        w_e = e[0] * wt[0] + e[1] * wt[1] + e[2] * wt[2]
        require(c == 0 or w_e < n_cap, "SignalLayer cut failed at weight >= N")
    return val_fg, layer_l


def cr_residue_slice_raw(r_vec, poly):
    out = {}
    for e, c in poly.items():
        rem = (e[0] % 5, e[1] % 5, e[2] % 5)
        if rem == r_vec:
            q = (e[0] // 5, e[1] // 5, e[2] // 5)
            out[q] = c
    return out


def cr_residue_reconstruct(slices):
    out = {}
    for r_vec, sl in slices.items():
        for q, c in sl.items():
            if c:
                e = (5 * q[0] + r_vec[0], 5 * q[1] + r_vec[1], 5 * q[2] + r_vec[2])
                out[e] = c
    return out


def cr_aut_compose(a_triple, b_triple):
    res = []
    for coord in a_triple:
        acc = {}
        for (ix, iy, iz), c in coord.items():
            if not c:
                continue
            term = {(0, 0, 0): c}
            if ix:
                term = cr_poly_mul(term, cr_poly_pow(b_triple[0], ix))
            if iy:
                term = cr_poly_mul(term, cr_poly_pow(b_triple[1], iy))
            if iz:
                term = cr_poly_mul(term, cr_poly_pow(b_triple[2], iz))
            acc = cr_poly_add(acc, term)
        res.append(acc)
    return tuple(res)


# --- Audit Probe & Hygiene / Self-Mutation Suite ---

def cr_audit_target_b_math():
    support = (
        (0, 0, 0), (3, 0, 0), (0, 2, 0), (1, 1, 2), (0, 0, 7),
    )
    sol_lex3 = cr_fm_order_window(((1, 0, 0), (0, 1, 0), (0, 0, 1)), support)
    sol_dep2 = cr_fm_order_window(((1, 0), (1, 1), (2, 3)), support)
    require(len(sol_lex3) == 3 and len(sol_dep2) == 3, "FM dimension error")
    eq_closed = cr_fm_solve(1, [(False, (1,)), (False, (-1,))])
    require(eq_closed == (0,), "FM closed degenerate interval failed")
    eq_strict = cr_fm_solve(1, [(True, (1,)), (False, (-1,))])
    require(eq_strict is None, "FM mixed open-closed contradiction missed")

    wt = (2, 3, 5)
    f2 = {(0, 2, 0): 2, (1, 0, 0): 3}
    fh2 = {(0, 2, 0): 2}
    g2 = {(0, 3, 0): 1, (2, 0, 0): 4}
    gh2 = {(0, 3, 0): 1}
    terms = ((3, 0, 1), (3, 0, 1), (0, 2, 4), (1, 1, 2))
    val_fg, layer_l = cr_signal_layer_check(terms, f2, fh2, 6, g2, gh2, 9, wt, 18)
    require(layer_l == {}, "SignalLayer cusp cancellation expected L=0")
    require(len(val_fg) > 0, "SignalLayer P(f,g) should remain nonzero below cap")
    _, layer_nz = cr_signal_layer_check(((3, 0, 1), (1, 1, 2)), f2, fh2, 6, g2, gh2, 9, wt, 18)
    require(layer_nz == {(0, 6, 0): 3}, "SignalLayer nonzero top cancellation failed")

    sample_p = {
        (0, 0, 0): 4, (5, 0, 1): 2, (7, 13, 4): 3,
        (12, 5, 9): 1, (4, 4, 4): 2, (10, 15, 20): 3,
    }
    all_125 = tuple(it.product(range(5), repeat=3))
    require(len(all_125) == 125, "slice count != 125")
    slices = {r: cr_residue_slice_raw(r, sample_p) for r in all_125}
    rec_p = cr_residue_reconstruct(slices)
    require(rec_p == sample_p, "125 residue slices failed exact reconstruction")

    px = {(1, 0, 0): 1}
    py = {(0, 1, 0): 1}
    pz = {(0, 0, 1): 1}
    aut_f = (px, cr_poly_add(py, {(2, 0, 0): 1}), pz)
    aut_e = (cr_poly_add(px, {(0, 2, 0): 1}), py, pz)
    e_after_f = cr_aut_compose(aut_e, aut_f)
    f_after_e = cr_aut_compose(aut_f, aut_e)
    require(e_after_f != f_after_e, "e o F and F o e unexpectedly coincided")
    require(e_after_f == ({(1, 0, 0): 1, (0, 2, 0): 1, (2, 1, 0): 2, (4, 0, 0): 1}, {(0, 1, 0): 1, (2, 0, 0): 1}, {(0, 0, 1): 1}), "e o F exact formula mismatch")
    require(f_after_e == ({(1, 0, 0): 1, (0, 2, 0): 1}, {(0, 1, 0): 1, (2, 0, 0): 1, (1, 2, 0): 2, (0, 4, 0): 1}, {(0, 0, 1): 1}), "F o e exact formula mismatch")
    deg_ef_x = max(sum(k) for k in e_after_f[0])
    deg_fe_x = max(sum(k) for k in f_after_e[0])
    require((deg_ef_x, deg_fe_x) == (4, 2), "orientation degree profile mismatch")
    return len(slices), deg_ef_x, deg_fe_x


def check_py39_hygiene(src_bytes, label):
    require(not src_bytes.startswith(b"\xef\xbb\xbf"), label + ": UTF-8 BOM forbidden")
    require(b"\r" not in src_bytes, label + ": CR/CRLF forbidden")
    text = src_bytes.decode("utf-8", errors="strict")
    lines = text.splitlines()
    require(len(lines) > 0, label + ": empty file")
    max_len = max(len(line.encode("utf-8")) for line in lines)
    require(max_len <= 240, label + ": line exceeds 240 bytes")
    tree = ast.parse(text, feature_version=(3, 9))
    for node in ast.walk(tree):
        require(not isinstance(node, ast.Assert), label + ": assert forbidden")
        if hasattr(ast, "Match"):
            require(not isinstance(node, ast.Match), label + ": match forbidden")
        if isinstance(node, ast.Attribute):
            require(node.attr != "bit_count", label + ": bit_count forbidden")
            require(node.attr != "pairwise", label + ": pairwise forbidden")
        if isinstance(node, ast.Constant):
            require(not isinstance(node.value, float), label + ": float literal forbidden")
        if isinstance(node, ast.BinOp):
            if isinstance(node.op, ast.Pow) and isinstance(node.right, ast.UnaryOp):
                require(not isinstance(node.right.op, ast.USub), label + ": neg pow forbidden")
        if isinstance(node, ast.Call):
            if isinstance(node.func, ast.Name) and node.func.id == "zip":
                for kw in node.keywords:
                    require(kw.arg != "strict", label + ": zip(strict=) forbidden")
            if isinstance(node.func, ast.Attribute) and node.func.attr == "write_text":
                for kw in node.keywords:
                    require(kw.arg != "newline", label + ": write_text(newline=) forbidden")
    return max_len


def run_core_probes():
    require(bit_items(13) == (0, 2, 3), "bit_items(13)")
    f4 = cr_enum_forests(4)
    require(len(f4) == 6, "forest(4) count")
    require(cr_hall_ok(4, (3, 12), (5,)) is True, "hall_ok positive")
    require(cr_hall_ok(4, (3, 12), (3,)) is False, "hall_ok single-comp triple")
    require(cr_hall_ok(4, (), (7, 7, 7)) is False, "hall_ok 3-triple 3-comp")
    b1 = cr_enum_bases_k2(1)
    p1 = sum(cr_pipe_count(cy, pr) for cy, pr in b1)
    require((len(b1), p1) == (4, 31), "r=1 base/pipe count")
    b2 = cr_enum_bases_k2(2)
    p2 = sum(cr_pipe_count(cy, pr) for cy, pr in b2)
    require((len(b2), p2) == (28, 577), "r=2 base/pipe count")
    b3 = cr_enum_bases_k2(3)
    p3 = sum(cr_pipe_count(cy, pr) for cy, pr in b3)
    require((len(b3), p3) == (105, 6377), "r=3 base/pipe count")
    tri_legs = [(0, 1), (1, 2), (2, 0), (0, 3), (1, 4), (2, 5)]
    cw = cr_proper_edge_colorings(6, tri_legs, (3, 4, 5))
    require(len(cw) == 6, "triangle 3-port coloring count")
    require(cr_can_extend_word(6, tri_legs, {3: 0, 4: 1, 5: 2}, (0, 1, 2), -1) is True, "extend 012")
    require(cr_can_extend_word(6, tri_legs, {3: 0, 4: 1, 5: 2}, (0, 0, 1), -1) is False, "reject 001")
    star2 = [(0, 1), (0, 2)]
    require(cr_can_extend_word(3, star2, {0: 0, 1: 1}, (0, 0), -1) is False, "reject shared-vertex port collision")
    require(len(cr_all_canon_words(4)) == 14, "Bell-3(4) canon words")
    fp = cr_kempe_fixed_point({(0, 1, 2)}, 3, 3)
    require(fp == set(), "Kempe repair on 3 direct ports")
    fp_bad = cr_kempe_fixed_point({(0, 0, 0)}, 3, 3)
    require((0, 1, 2) in fp_bad, "Kempe rainbow fixed point on 3 direct ports")
    fp_sl = cr_kempe_fixed_point({(0, 1)}, 2, 1)
    require((0, 0) in fp_sl, "Kempe mixed direct+sleeve fixed point")
    c_k4, w_k4 = cr_dual_flaw_solve(4, tuple(it.combinations(range(4), 2)), {0, 1}, 3)
    require(c_k4 is not None and w_k4 is None, "K4 dual-flaw coloring")
    k43_flaw = tuple((u, v) for u in range(4) for v in range(4, 7)) + ((0, 1), (2, 7))
    c_ov, w_ov = cr_dual_flaw_solve(8, k43_flaw, {0, 1, 2, 3}, 4)
    require(c_ov is None and w_ov == tuple(range(7)), "K4,3+flaw 7-vertex witness")
    # Also exercise dual-flaw where right matching fails or MD merge resolves alternating cycle
    k33_bip = tuple((u, v) for u in (0, 1, 2) for v in (3, 4, 5))
    c_c6, w_c6 = cr_dual_flaw_solve(6, k33_bip, {0, 1, 2}, 3)
    require(c_c6 is not None and w_c6 is None, "K3,3 dual-flaw merge+Konig")
    c5_wall = cr_static_cap_wall(5)
    require(c5_wall == (30, (0, 6, 30, 192), (0, 0, 0, 0)), "C5 sleeve cap probe")
    sl_cnt, d_ef, d_fe = cr_audit_target_b_math()
    require((sl_cnt, d_ef, d_fe) == (125, 4, 2), "Target B math probe")
    return True


SELF_MUTATIONS = (
    ("popcnt", 'count("1")', 'count("0")'),
    ("bit_items", "out.append(i)", "out.append(i + 1)"),
    ("comb_int", "(res * (n - i + 1)) // i", "(res * (n - i)) // i"),
    ("double_fact_odd", "cur += 2", "cur += 3"),
    ("cr_tree_code", 'return "(" + "".join(kids) + ")"', 'return "()"'),
    ("cr_forest_canon", "sigs.append(best)", "sigs.clear()"),
    ("cr_enum_forests", "if deg[u] < 3:", "if deg[u] < 1:"),
    ("cr_comp_map", "parent[rv] = ru", "parent[rv] = rv"),
    ("cr_hall_ok", "if popcnt(u_mask) <= cnt:", "if popcnt(u_mask) < cnt:"),
    ("cr_row_perms", "key = tuple(sorted((popcnt(m), tag) for m, tag in raw_cols if (m >> u) & 1))", "key = (u,)"),
    ("cr_apply_perm_mask", "res |= 1 << perm[u]", "res |= 1 << u"),
    ("cr_canon_y", "elif mapped == best:", "elif mapped != best:"),
    ("cr_pairings6", "if (first[0] & partner[0]) == 0:", "if (first[0] & partner[0]) != 0:"),
    ("cr_enum_bases_k2", "if max(deg) > 3:", "if max(deg) > 1:"),
    ("cr_pipe_count", "sign = -1 if (j & 1) else 1", "sign = 1"),
    ("cr_proper_edge_colorings", "avail = ~(used_mask[u] | used_mask[v]) & 7", "avail = 7"),
    ("cr_can_extend_word", "if (used[u] & bit) or (used[v] & bit):", "if (used[u] & bit) and (used[v] & bit):"),
    ("cr_canon_word", "mp[c] = len(mp)", "mp[c] = 0"),
    ("cr_all_canon_words", "for c in range(min(3, high + 2)):", "for c in range(min(2, high + 2)):"),
    ("cr_kempe_fixed_point", "if (is_sleeve and c == a) or ((not is_sleeve) and c == b):", "if c == a:"),
    ("cr_bipartite_cover_matching", "if nxt_u not in vis_l:", "if False:"),
    ("cr_md_merge", "chosen |= comp_e0", "chosen = set()"),
    ("cr_koeing_bipartite_color", "c = common[0]", "c = max_d"),
    ("cr_dual_flaw_solve", "col0 = set(flaw_l + flaw_r) | merged", "col0 = set(flaw_l + flaw_r)"),
    ("cr_cycle_sleeve_words", "for v in range(1, ell):", "for v in range(2, ell):"),
    ("cr_static_cap_wall", "if max(deg) > 3:", "if max(deg) > 2:"),
    ("cr_fm_project", "comb = tuple(hn * tp[i] + hp * tn[i] for i in range(len(tp)))", "comb = tuple(hn * tp[i] - hp * tn[i] for i in range(len(tp)))"),
    ("cr_fm_recover", "x0 = max_l + min_u", "x0 = max_l - min_u"),
    ("cr_fm_solve", "if strict:", "if not strict:"),
    ("cr_fm_order_window", "require((wa <= wb) == (va <= vb),", "require((wa <= wb) != (va <= vb),"),
    ("cr_poly_add", "nv = (out.get(e, 0) + c) % mod_p", "nv = (out.get(e, 0) - c) % mod_p"),
    ("cr_poly_sub", "nv = (out.get(e, 0) - c) % mod_p", "nv = (out.get(e, 0) + c) % mod_p"),
    ("cr_poly_mul", "nv = (out.get(e, 0) + ca * cb) % mod_p", "nv = (out.get(e, 0) + ca + cb) % mod_p"),
    ("cr_poly_pow", "if n & 1:", "if not (n & 1):"),
    ("cr_signal_layer_check", "if cost == n_cap:", "if cost < n_cap:"),
    ("cr_residue_slice_raw", "if rem == r_vec:", "if rem != r_vec:"),
    ("cr_residue_reconstruct", "5 * q[0] + r_vec[0]", "4 * q[0] + r_vec[0]"),
    ("cr_aut_compose", "acc = cr_poly_add(acc, term)", "acc = term"),
)


def run_self_mutations(src_text):
    tree = ast.parse(src_text)
    fn_spans = {}
    lines = src_text.splitlines(True)
    for node in tree.body:
        if isinstance(node, ast.FunctionDef):
            fn_spans[node.name] = (node.lineno - 1, node.end_lineno)
    orchestrators = {
        "require",
        "cr_audit_r1_and_400_trees",
        "cr_audit_511_dual_flaw",
        "cr_audit_target_b_math",
        "check_py39_hygiene",
        "run_core_probes",
        "run_self_mutations",
        "main",
    }
    mutated_fns = {fn for fn, _, _ in SELF_MUTATIONS}
    uncovered = set(fn_spans) - orchestrators - mutated_fns
    require(not uncovered, "uncovered/potential dead functions: " + ",".join(sorted(uncovered)))
    killed = 0
    for fn, old, new in SELF_MUTATIONS:
        require(fn in fn_spans, "missing target function " + fn)
        a, b = fn_spans[fn]
        seg = "".join(lines[a:b])
        require(src_text.count(seg) == 1, "function segment not unique: " + fn)
        require(seg.count(old) == 1 and old != new, "non-unique anchor in " + fn + ": " + old)
        mutated_src = src_text.replace(seg, seg.replace(old, new, 1), 1)
        mod = types.ModuleType("cleanroom_mutant")
        exec(compile(mutated_src, "<cleanroom_mutant>", "exec"), mod.__dict__)
        caught = False
        try:
            mod.run_core_probes()
        except mod.AuditFailure:
            caught = True
        require(caught, "mutant survived without AuditFailure: " + fn + " / " + old)
        killed += 1
    return killed


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    self_path = Path(__file__).resolve()
    raw_bytes = self_path.read_bytes()
    max_line = check_py39_hygiene(raw_bytes, self_path.name)
    src_text = raw_bytes.decode("utf-8", errors="strict")

    run_core_probes()

    inv_k2 = []
    bases_r1 = None
    for r in range(1, 7):
        bs = cr_enum_bases_k2(r)
        if r == 1:
            bases_r1 = bs
        pc = sum(cr_pipe_count(cy, pr) for cy, pr in bs)
        inv_k2.append((len(bs), pc))
    inv_k2_t = tuple(inv_k2)
    require(
        inv_k2_t == ((4, 31), (28, 577), (105, 6377), (388, 73297), (993, 626140), (1490, 3273372)),
        "Target A full k=2 base/pipe inventory mismatch",
    )
    tot_bases = sum(x[0] for x in inv_k2_t)
    tot_pipes = sum(x[1] for x in inv_k2_t)
    require((tot_bases, tot_pipes) == (3008, 3979794), "Target A 3008/3979794 total mismatch")

    trees_400 = cr_audit_r1_and_400_trees(bases_r1)
    df_col, df_ovf = cr_audit_511_dual_flaw()
    c5_wall = cr_static_cap_wall(5)
    c6_wall = cr_static_cap_wall(6)
    require(c5_wall == (30, (0, 6, 30, 192), (0, 0, 0, 0)), "C5 static cap wall mismatch")
    require(c6_wall == (63, (0, 0, 30, 270, 1320), (0, 0, 0, 0, 0)), "C6 static cap wall mismatch")

    sl_cnt, d_ef, d_fe = cr_audit_target_b_math()
    killed = run_self_mutations(src_text)

    summary = {
        "nagata_p9_orientation_deg": [d_ef, d_fe],
        "nagata_p9_residue_slices": sl_cnt,
        "viz_13q30_c5_c6_caps": [c5_wall[0], c6_wall[0]],
        "viz_13q30_dual_flaw_511": [df_col, df_ovf],
        "viz_13q30_k2_totals": [tot_bases, tot_pipes],
        "viz_13q30_outer_trees": [trees_400[2], trees_400[3], trees_400[4]],
        "audit_mutants_killed": killed,
        "max_line_bytes": max_line,
        "status": "CLEANROOM_AUDIT_VERIFIED",
    }
    print(json.dumps(summary, sort_keys=True, separators=(",", ":")))


if __name__ == "__main__":
    main()
