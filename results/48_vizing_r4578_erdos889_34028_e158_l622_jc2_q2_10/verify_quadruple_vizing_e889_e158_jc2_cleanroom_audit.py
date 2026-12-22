# Clean-room Python 3.9 zero-float verifier for quadruple Vizing/Erdos889/Erdos158/JC2.
import ast
import hashlib
import json
import math
import pathlib
import sys
from fractions import Fraction
from itertools import combinations, permutations, product


def frac_div(a_val, b_val):
    return Fraction(a_val.numerator * b_val.denominator, a_val.denominator * b_val.numerator)


def v2_fraction(x_val):
    if x_val == 0:
        return 1000000000
    num = abs(x_val.numerator)
    den = abs(x_val.denominator)
    vn = 0
    while (num & 1) == 0:
        num >>= 1
        vn += 1
    vd = 0
    while (den & 1) == 0:
        den >>= 1
        vd += 1
    return vn - vd


def vizing_compression_surplus(is_full, p_i, p_t, h_u):
    deficit_add = 0 if is_full else 1
    three_q_u = p_i - p_t - 2 * h_u + deficit_add
    ports = p_i + p_t
    if is_full and ports == 2:
        if p_i == 0 and p_t == 2:
            three_delta_q = -three_q_u - 6
        else:
            three_delta_q = -three_q_u
    elif is_full and ports == 3:
        if three_q_u == 3 and p_i == 3 and h_u == 0:
            three_delta_q = 0
        else:
            three_delta_q = -three_q_u - 3
    elif (not is_full) and ports == 2:
        if three_q_u == 3 and p_i == 2 and h_u == 0:
            three_delta_q = 0
        else:
            three_delta_q = -three_q_u - 3
    else:
        three_delta_q = -three_q_u
    return three_q_u, three_delta_q


def vizing_bare_core_cut(row_mask, r_rows, y_cols, x_pairs):
    r_sel = 0
    for i in range(r_rows):
        if (row_mask >> i) & 1:
            r_sel += 1
    cut_val = 3 * r_sel
    for col_mask in y_cols:
        a_hit = bin(row_mask & col_mask).count("1")
        gain_y = 3 - 2 * a_hit
        if gain_y < 0:
            cut_val += gain_y
    for mask_a, mask_b in x_pairs:
        xa = bin(row_mask & mask_a).count("1")
        xb = bin(row_mask & mask_b).count("1")
        best_x = min(0, 3 - 2 * xa, 3 - 2 * xb, 4 - 2 * xa - 2 * xb)
        cut_val += best_x
    return cut_val


def vizing_low_pairings_ie(low_ports, forbidden_pairs, m_pipes):
    if m_pipes < 0 or 2 * m_pipes > low_ports:
        return 0
    total = 0
    lim_j = min(m_pipes, forbidden_pairs)
    for j_idx in range(lim_j + 1):
        rem = low_ports - 2 * j_idx
        k_rem = m_pipes - j_idx
        if 2 * k_rem > rem:
            continue
        denom_k = (1 << k_rem) * math.factorial(k_rem)
        ways = (math.comb(rem, 2 * k_rem) * math.factorial(2 * k_rem)) // denom_k
        term = math.comb(forbidden_pairs, j_idx) * ways
        if (j_idx & 1) == 1:
            total -= term
        else:
            total += term
    return total


def vizing_canon_tree_code(adj, verts):
    if len(verts) == 1:
        return "()"
    vset = set(verts)
    deg = {}
    for u_v in verts:
        c_deg = 0
        for w_v in adj[u_v]:
            if w_v in vset:
                c_deg += 1
        deg[u_v] = c_deg
    leaves = [u_v for u_v in verts if deg[u_v] <= 1]
    rem = set(verts)
    while len(rem) > 2:
        new_leaves = []
        for u_v in leaves:
            rem.remove(u_v)
            for w_v in adj[u_v]:
                if w_v in rem:
                    deg[w_v] -= 1
                    if deg[w_v] == 1:
                        new_leaves.append(w_v)
        leaves = new_leaves
    centers = sorted(rem)
    best_code = None
    for c_root in centers:
        order = [(c_root, -1)]
        idx = 0
        while idx < len(order):
            u_cur, p_cur = order[idx]
            idx += 1
            for w_cur in adj[u_cur]:
                if w_cur in vset and w_cur != p_cur:
                    order.append((w_cur, u_cur))
        sub_code = {}
        for u_cur, p_cur in reversed(order):
            kids = []
            for w_cur in adj[u_cur]:
                if w_cur in vset and w_cur != p_cur:
                    kids.append(sub_code[w_cur])
            kids.sort()
            sub_code[u_cur] = "(" + "".join(kids) + ")"
        cand = sub_code[c_root]
        if best_code is None or cand < best_code:
            best_code = cand
    return best_code


def vizing_gen_subcubic_trees(max_n):
    trees = {1: [()]}
    for n_sz in range(2, max_n + 1):
        seen = {}
        verts = list(range(n_sz))
        for prev in trees[n_sz - 1]:
            deg = [0] * (n_sz - 1)
            adj = [[] for _ in range(n_sz)]
            for u_v, w_v in prev:
                deg[u_v] += 1
                deg[w_v] += 1
                adj[u_v].append(w_v)
                adj[w_v].append(u_v)
            for u_v in range(n_sz - 1):
                if deg[u_v] >= 3:
                    continue
                adj[u_v].append(n_sz - 1)
                adj[n_sz - 1].append(u_v)
                code = vizing_canon_tree_code(adj, verts)
                if code not in seen:
                    seen[code] = prev + ((u_v, n_sz - 1),)
                adj[u_v].pop()
                adj[n_sz - 1].pop()
        trees[n_sz] = list(seen.values())
    return trees


def vizing_forest_automorphisms(r_rows, edges, comp_verts, t_codes):
    adj = [set() for _ in range(r_rows)]
    for u_v, w_v in edges:
        adj[u_v].add(w_v)
        adj[w_v].add(u_v)
    deg = [len(adj[i]) for i in range(r_rows)]
    comp_sigs = {}
    for ci, cv in enumerate(comp_verts):
        comp_sigs.setdefault(t_codes[ci], []).append(cv)
    group_auts = []
    for grp in comp_sigs.values():
        m_grp = len(grp)
        sz = len(grp[0])
        v0 = grp[0]
        isos = []
        for vk in grp:
            vk_isos = []
            stack = [(0, (), 0)]
            while stack:
                step, mp_tup, used_mask = stack.pop()
                if step == sz:
                    vk_isos.append(dict(zip(v0, mp_tup)))
                    continue
                ui = v0[step]
                for j_idx in range(sz - 1, -1, -1):
                    if ((used_mask >> j_idx) & 1) != 0 or deg[vk[j_idx]] != deg[ui]:
                        continue
                    wj = vk[j_idx]
                    ok = True
                    for p_idx in range(step):
                        if (v0[p_idx] in adj[ui]) != (mp_tup[p_idx] in adj[wj]):
                            ok = False
                            break
                    if ok:
                        stack.append((step + 1, mp_tup + (wj,), used_mask | (1 << j_idx)))
            isos.append(vk_isos)
        inv_base = [{v_x: k_x for k_x, v_x in isos[s_i][0].items()} for s_i in range(m_grp)]
        g_list = []
        for cp in permutations(range(m_grp)):
            per_slot = []
            for s_i in range(m_grp):
                slot_maps = []
                for iso_t in isos[cp[s_i]]:
                    slot_maps.append({u_x: iso_t[inv_base[s_i][u_x]] for u_x in grp[s_i]})
                per_slot.append(slot_maps)
            for chosen in product(*per_slot):
                mp_all = {}
                for d_s in chosen:
                    mp_all.update(d_s)
                g_list.append(mp_all)
        group_auts.append(g_list)
    auts = []
    for chosen in product(*group_auts):
        perm = [0] * r_rows
        for mp_c in chosen:
            for u_x, v_x in mp_c.items():
                perm[u_x] = v_x
        auts.append(tuple(perm))
    return auts


def vizing_row_cycle_fixed(sig, pat, row_cache):
    key = (sig, pat)
    if key in row_cache:
        return row_cache[key]
    caps = []
    for px_r in pat:
        caps.append(2 if px_r >= 1 else 1)
        caps.append(2 if px_r == 2 else 1)
    caps_t = tuple(caps)
    h_perms = []
    for pp in permutations(range(3)):
        if pat[pp[0]] != pat[0] or pat[pp[1]] != pat[1] or pat[pp[2]] != pat[2]:
            continue
        choices = []
        for i_p in range(3):
            a_e, b_e = 2 * pp[i_p], 2 * pp[i_p] + 1
            c_i = []
            if caps[a_e] == caps[2 * i_p] and caps[b_e] == caps[2 * i_p + 1]:
                c_i.append((a_e, b_e))
            if caps[b_e] == caps[2 * i_p] and caps[a_e] == caps[2 * i_p + 1]:
                c_i.append((b_e, a_e))
            choices.append(c_i)
        for ch in product(*choices):
            pm_arr = [0] * 6
            for i_p in range(3):
                pm_arr[2 * i_p], pm_arr[2 * i_p + 1] = ch[i_p]
            h_perms.append(tuple(pm_arr))
    pair_masks = (3, 12, 48)
    c0, c1, c2, c3, c4, c5 = caps_t
    total = 0
    for sh in h_perms:
        dp = {(0, 0, 0, 0, 0, 0): 1}
        for ln, q0 in sig:
            h_pow = list(range(6))
            for _ in range(ln):
                h_pow = [sh[x_i] for x_i in h_pow]
            e_seen = [False] * 6
            e_cycs = []
            for e_i in range(6):
                if not e_seen[e_i]:
                    ec = []
                    cur = e_i
                    while not e_seen[cur]:
                        e_seen[cur] = True
                        ec.append(cur)
                        cur = h_pow[cur]
                    counts = [0] * 6
                    valid = True
                    cur_set = set(ec)
                    row_used = [0] * ln
                    for s_step in range(ln):
                        m_bits = 0
                        for x_i in cur_set:
                            m_bits |= (1 << x_i)
                            counts[x_i] += 1
                        for pm in pair_masks:
                            if (m_bits & pm) == pm:
                                valid = False
                                break
                        if not valid:
                            break
                        row_used[s_step] = m_bits
                        cur_set = {sh[x_i] for x_i in cur_set}
                    if valid and all(counts[x_i] <= caps_t[x_i] for x_i in range(6)):
                        e_cycs.append((len(ec), tuple(row_used), tuple(counts)))
            opts = {}
            b_stack = [(0, 0, (0, 0, 0, 0, 0, 0), (0,) * ln)]
            while b_stack:
                idx_c, sz_c, c_acc, r_masks = b_stack.pop()
                if sz_c == q0:
                    opts[c_acc] = opts.get(c_acc, 0) + 1
                    continue
                if idx_c == len(e_cycs) or sz_c > q0:
                    continue
                b_stack.append((idx_c + 1, sz_c, c_acc, r_masks))
                esz, erm, ecnt = e_cycs[idx_c]
                if sz_c + esz <= q0:
                    nc = tuple(c_acc[x_i] + ecnt[x_i] for x_i in range(6))
                    if all(nc[x_i] <= caps_t[x_i] for x_i in range(6)):
                        ok_m = True
                        nrm = list(r_masks)
                        for s_step in range(ln):
                            nm = r_masks[s_step] | erm[s_step]
                            for pm in pair_masks:
                                if (nm & pm) == pm:
                                    ok_m = False
                                    break
                            if not ok_m:
                                break
                            nrm[s_step] = nm
                        if ok_m:
                            b_stack.append((idx_c + 1, sz_c + esz, nc, tuple(nrm)))
            if not opts:
                dp = None
                break
            ndp = {}
            for a_k, v1 in dp.items():
                for b_k, v2 in opts.items():
                    nc = (a_k[0] + b_k[0], a_k[1] + b_k[1], a_k[2] + b_k[2],
                          a_k[3] + b_k[3], a_k[4] + b_k[4], a_k[5] + b_k[5])
                    if nc[0] <= c0 and nc[1] <= c1 and nc[2] <= c2 and nc[3] <= c3 and nc[4] <= c4 and nc[5] <= c5:
                        ndp[nc] = ndp.get(nc, 0) + v1 * v2
            dp = ndp
            if not dp:
                break
        if dp:
            total += sum(dp.values())
    row_cache[key] = (total, len(h_perms))
    return total, len(h_perms)


def vizing_edge_cycle_fixed(sig, pat, edge_cache):
    key = (sig, pat)
    if key in edge_cache:
        return edge_cache[key]
    r_rows = sum(ln for ln, _ in sig)
    sa = [0] * r_rows
    q_rem = [0] * r_rows
    off = 0
    for ln, q0 in sig:
        for i_c in range(ln):
            sa[off + i_c] = off + ((i_c + 1) % ln)
            q_rem[off + i_c] = q0
        off += ln
    caps = []
    for px in pat:
        caps.append(2 if px >= 1 else 1)
        caps.append(2 if px == 2 else 1)
    h_perms = []
    for pp in permutations(range(3)):
        if pat[pp[0]] != pat[0] or pat[pp[1]] != pat[1] or pat[pp[2]] != pat[2]:
            continue
        choices = []
        for i_p in range(3):
            a_e, b_e = 2 * pp[i_p], 2 * pp[i_p] + 1
            c_i = []
            if caps[a_e] == caps[2 * i_p] and caps[b_e] == caps[2 * i_p + 1]:
                c_i.append((a_e, b_e))
            if caps[b_e] == caps[2 * i_p] and caps[a_e] == caps[2 * i_p + 1]:
                c_i.append((b_e, a_e))
            choices.append(c_i)
        for ch in product(*choices):
            pm_arr = [0] * 6
            for i_p in range(3):
                pm_arr[2 * i_p], pm_arr[2 * i_p + 1] = ch[i_p]
            h_perms.append(tuple(pm_arr))
    target = 0
    for i_r in range(r_rows):
        target |= (q_rem[i_r] << (4 * i_r))
    push_tbl = [0] * (1 << r_rows)
    mask_to_nib = [0] * (1 << r_rows)
    for m_v in range(1 << r_rows):
        pm = 0
        nib = 0
        for i_r in range(r_rows):
            if (m_v >> i_r) & 1:
                pm |= (1 << sa[i_r])
                nib |= (1 << (4 * i_r))
        push_tbl[m_v] = pm
        mask_to_nib[m_v] = nib
    valid_by_cap = {
        1: [m_v for m_v in range(1 << r_rows) if bin(m_v).count("1") <= 1],
        2: [m_v for m_v in range(1 << r_rows) if bin(m_v).count("1") <= 2],
    }
    total = 0
    for sh in h_perms:
        seen_e = [False] * 3
        cyc_ways = []
        possible = True
        for e0 in range(3):
            if seen_e[e0]:
                continue
            cur_a, cur_b = 2 * e0, 2 * e0 + 1
            k_cyc = 0
            while True:
                pe = cur_a // 2
                if seen_e[pe]:
                    flip = (cur_a != 2 * e0)
                    break
                seen_e[pe] = True
                k_cyc += 1
                cur_a, cur_b = sh[cur_a], sh[cur_b]
            ways = {}
            for ma in valid_by_cap[caps[2 * e0]]:
                for mb in valid_by_cap[caps[2 * e0 + 1]]:
                    if ma & mb:
                        continue
                    xa, xb = ma, mb
                    acc = 0
                    for _ in range(k_cyc):
                        acc += mask_to_nib[xa] + mask_to_nib[xb]
                        xa = push_tbl[xa]
                        xb = push_tbl[xb]
                    if flip:
                        if xa != mb or xb != ma:
                            continue
                    else:
                        if xa != ma or xb != mb:
                            continue
                    ok_r = True
                    for i_r in range(r_rows):
                        if ((acc >> (4 * i_r)) & 15) > q_rem[i_r]:
                            ok_r = False
                            break
                    if ok_r:
                        ways[acc] = ways.get(acc, 0) + 1
            if not ways:
                possible = False
                break
            cyc_ways.append(ways)
        if not possible:
            continue
        if len(cyc_ways) == 1:
            total += cyc_ways[0].get(target, 0)
        elif len(cyc_ways) == 2:
            w0, w1 = cyc_ways
            for u0, cnt0 in w0.items():
                rem = target - u0
                if rem in w1:
                    total += cnt0 * w1[rem]
        else:
            w0, w1, w2 = cyc_ways
            w01 = {}
            for u0, cnt0 in w0.items():
                for u1, cnt1 in w1.items():
                    s_nib = u0 + u1
                    ok_s = True
                    for i_r in range(r_rows):
                        if ((s_nib >> (4 * i_r)) & 15) > q_rem[i_r]:
                            ok_s = False
                            break
                    if ok_s:
                        w01[s_nib] = w01.get(s_nib, 0) + cnt0 * cnt1
            for u01, cnt01 in w01.items():
                rem = target - u01
                if rem in w2:
                    total += cnt01 * w2[rem]
    edge_cache[key] = total
    return total


def vizing_bidirectional_burnside(r_rows, trees_db):
    all_pats = [(p0, p1, p2) for p0 in range(3) for p1 in range(p0, 3)
                for p2 in range(p1, 3) if p0 + p1 + p2 <= 4]
    row_cache = {}
    edge_cache = {}
    tot_base_row = 0
    tot_base_edge = 0
    tot_take = 0
    port_counts = [0, 0, 0, 0, 0]
    for t_cols in range(0, min(4, r_rows - 1) + 1):
        c_comps = t_cols + 1
        part_list = []
        p_stack = [(r_rows, c_comps, 1, ())]
        while p_stack:
            rem_n, rem_k, min_v, acc_p = p_stack.pop()
            if rem_k == 0:
                if rem_n == 0:
                    part_list.append(acc_p)
                continue
            if rem_n < rem_k * min_v:
                continue
            max_x = rem_n - (rem_k - 1) * min_v
            for x_sz in range(max_x, min_v - 1, -1):
                p_stack.append((rem_n - x_sz, rem_k - 1, x_sz, acc_p + (x_sz,)))
        for sizes in part_list:
            seen_fcodes = set()
            for combo in product(*(trees_db[sz_i] for sz_i in sizes)):
                t_codes = []
                for tr in combo:
                    n_t = len(tr) + 1
                    adj_t = [[] for _ in range(n_t)]
                    for u_t, v_t in tr:
                        adj_t[u_t].append(v_t)
                        adj_t[v_t].append(u_t)
                    t_codes.append((n_t, vizing_canon_tree_code(adj_t, list(range(n_t)))))
                fcode = tuple(sorted(t_codes))
                if fcode in seen_fcodes:
                    continue
                seen_fcodes.add(fcode)
                edges = []
                comp_of = []
                comp_verts = []
                off = 0
                for ci, tr in enumerate(combo):
                    n_t = len(tr) + 1
                    for u_t, v_t in tr:
                        edges.append((off + u_t, off + v_t))
                    comp_verts.append(list(range(off, off + n_t)))
                    comp_of.extend([ci] * n_t)
                    off += n_t
                deg = [0] * r_rows
                for u_e, v_e in edges:
                    deg[u_e] += 1
                    deg[v_e] += 1
                auts = vizing_forest_automorphisms(r_rows, edges, comp_verts, t_codes)
                aut_push = []
                for p_aut in auts:
                    tbl = [0] * (1 << r_rows)
                    for i_r in range(r_rows):
                        b_img = 1 << p_aut[i_r]
                        step = 1 << i_r
                        for m_base in range(step, 1 << r_rows, step << 1):
                            for k_m in range(m_base, m_base + step):
                                tbl[k_m] |= b_img
                    aut_push.append(tbl)
                avail = [i_r for i_r in range(r_rows) if deg[i_r] < 3]
                if t_cols > 0:
                    triples = []
                    for a_r, b_r, c_r in combinations(avail, 3):
                        cm = (1 << comp_of[a_r]) | (1 << comp_of[b_r]) | (1 << comp_of[c_r])
                        if bin(cm).count("1") >= 2:
                            triples.append((a_r, b_r, c_r, cm, (1 << a_r) | (1 << b_r) | (1 << c_r)))
                    seen_t = set()
                    t_list = []
                    t_stack = [(0, 0, (), (), tuple(deg))]
                    while t_stack:
                        idx_t, start_t, ch_m, cm_tup, d_cur = t_stack.pop()
                        if idx_t == t_cols:
                            hall_ok = True
                            for sub_m in range(1, 1 << t_cols):
                                cnt_m = bin(sub_m).count("1")
                                union_m = 0
                                for i_t in range(t_cols):
                                    if (sub_m >> i_t) & 1:
                                        union_m |= cm_tup[i_t]
                                if bin(union_m).count("1") < cnt_m + 1:
                                    hall_ok = False
                                    break
                            if not hall_ok:
                                continue
                            canon_t = None
                            for tbl in aut_push:
                                code_v = 0
                                for x_m in sorted(tbl[m_x] for m_x in ch_m):
                                    code_v = (code_v << 8) | x_m
                                if canon_t is None or code_v < canon_t:
                                    canon_t = code_v
                            if canon_t not in seen_t:
                                seen_t.add(canon_t)
                                self_code = 0
                                for x_m in sorted(ch_m):
                                    self_code = (self_code << 8) | x_m
                                t_list.append((self_code, ch_m, d_cur))
                            continue
                        for ti in range(len(triples) - 1, start_t - 1, -1):
                            a_r, b_r, c_r, cm, tmask = triples[ti]
                            if d_cur[a_r] < 3 and d_cur[b_r] < 3 and d_cur[c_r] < 3:
                                nd = list(d_cur)
                                nd[a_r] += 1
                                nd[b_r] += 1
                                nd[c_r] += 1
                                t_stack.append((idx_t + 1, ti, ch_m + (tmask,), cm_tup + (cm,), tuple(nd)))
                else:
                    t_list = [(0, (), tuple(deg))]
                edge_masks = [(1 << u_e) | (1 << v_e) for u_e, v_e in edges]
                for self_code, ch_m, d_full in t_list:
                    if t_cols > 0:
                        stab_idx = []
                        for ai, tbl in enumerate(aut_push):
                            code_v = 0
                            for x_m in sorted(tbl[m_x] for m_x in ch_m):
                                code_v = (code_v << 8) | x_m
                            if code_v == self_code:
                                stab_idx.append(ai)
                    else:
                        stab_idx = list(range(len(auts)))
                    q_rem = tuple(3 - d_full[i_r] for i_r in range(r_rows))
                    for e_y2 in range(0, min(4 - t_cols, len(edge_masks)) + 1):
                        k_y = t_cols + e_y2
                        min_kx = max(0, r_rows - 4 - k_y)
                        max_kx = 4 - k_y
                        if min_kx > max_kx:
                            continue
                        seen_e = set()
                        for exc_m in combinations(edge_masks, e_y2):
                            if e_y2 > 0:
                                canon_e = None
                                for ai in stab_idx:
                                    code_e = 0
                                    for x_m in sorted(aut_push[ai][m_x] for m_x in exc_m):
                                        code_e = (code_e << 8) | x_m
                                    if canon_e is None or code_e < canon_e:
                                        canon_e = code_e
                                if canon_e in seen_e:
                                    continue
                                seen_e.add(canon_e)
                                self_e = 0
                                for x_m in sorted(exc_m):
                                    self_e = (self_e << 8) | x_m
                                stab_a = []
                                for ai in stab_idx:
                                    code_e = 0
                                    for x_m in sorted(aut_push[ai][m_x] for m_x in exc_m):
                                        code_e = (code_e << 8) | x_m
                                    if code_e == self_e:
                                        stab_a.append(auts[ai])
                            else:
                                stab_a = [auts[ai] for ai in stab_idx]
                            sig_counts = {}
                            for sa in stab_a:
                                seen_r = [False] * r_rows
                                cycs = []
                                ok_c = True
                                for i_r in range(r_rows):
                                    if not seen_r[i_r]:
                                        cur_r = i_r
                                        ln_c = 0
                                        q0_c = q_rem[i_r]
                                        while not seen_r[cur_r]:
                                            seen_r[cur_r] = True
                                            if q_rem[cur_r] != q0_c:
                                                ok_c = False
                                            ln_c += 1
                                            cur_r = sa[cur_r]
                                        if not ok_c:
                                            break
                                        cycs.append((ln_c, q0_c))
                                if ok_c:
                                    ks = tuple(sorted(cycs))
                                    sig_counts[ks] = sig_counts.get(ks, 0) + 1
                            len_a = len(stab_a)
                            for pat in all_pats:
                                k_x = pat[0] + pat[1] + pat[2]
                                if k_x < min_kx or k_x > max_kx:
                                    continue
                                d_ports = 4 + k_x + k_y - r_rows
                                low_l = 9 - d_ports
                                b_forb = sum(1 for px in pat if px == 0)
                                fs_row = 0
                                fs_edge = 0
                                h_sz = 1
                                for sig, mult in sig_counts.items():
                                    r_val, h_sz = vizing_row_cycle_fixed(sig, pat, row_cache)
                                    e_val = vizing_edge_cycle_fixed(sig, pat, edge_cache)
                                    fs_row += mult * r_val
                                    fs_edge += mult * e_val
                                if not sig_counts:
                                    _, h_sz = vizing_row_cycle_fixed(((1, 0),), pat, row_cache)
                                denom = len_a * h_sz
                                if fs_row % denom != 0 or fs_edge % denom != 0:
                                    return -1, -2, -1, (0, 0, 0, 0, 0)
                                nb_row = fs_row // denom
                                nb_edge = fs_edge // denom
                                tot_base_row += nb_row
                                tot_base_edge += nb_edge
                                for m_p in range(low_l // 2 + 1):
                                    add_t = nb_row * vizing_low_pairings_ie(low_l, b_forb, m_p)
                                    tot_take += add_t
                                    port_counts[(9 - 2 * m_p) // 2] += add_t
    return tot_base_row, tot_base_edge, tot_take, tuple(port_counts)


def erdos889_smooth_aurifeuillean_scan(max_pos_d, min_neg_d):
    pos_list = []
    p2 = 1
    s2 = 0
    while p2 <= max_pos_d:
        p3 = p2
        s3 = 0
        while p3 <= max_pos_d:
            p5 = p3
            s5 = 0
            while p5 <= max_pos_d:
                if p5 >= 1:
                    pos_list.append((p5, (s2, s3, s5)))
                p5 *= 5
                s5 += 1
            p3 *= 3
            s3 += 1
        p2 *= 2
        s2 += 1
    neg_list = [(-val, exps) for val, exps in pos_list if -val >= min_neg_d]
    divs_h = [h_d for h_d in range(1, 10081) if 10080 % h_d == 0]
    cond_map = {1: 1, 2: 8, 3: 12, 5: 5, 6: 24, 10: 40, 15: 60, 30: 120}
    primes_base = (2, 3, 5)
    qualified = []
    for d_val, s_vec in pos_list + neg_list:
        ticket_thresh = d_val - 10 if d_val > 10 else 0
        base_tickets = 0
        for idx_b, p_b in enumerate(primes_base):
            if s_vec[idx_b] > 0 and p_b > ticket_thresh:
                base_tickets += 1
        for h_d in divs_h:
            if h_d == 1 or (h_d % 5 == 0) or (h_d % 7 == 0):
                continue
            if d_val > 0:
                f_orders = [f_o for f_o in range(1, 2 * h_d + 1)
                            if (2 * h_d) % f_o == 0 and (h_d % f_o != 0)]
            else:
                f_orders = [f_o for f_o in range(1, h_d + 1) if h_d % f_o == 0 and f_o > 1]
            g_cands = (1, 2, 3, 5, 6, 10, 15, 30) if (10080 % (2 * h_d) == 0) else (1,)
            for g_sf in g_cands:
                phase_ok = True
                for idx_b, p_b in enumerate(primes_base):
                    rem_need = h_d if (g_sf % p_b == 0) else 0
                    mod_step = 2 * h_d if (10080 % (2 * h_d) == 0) else h_d
                    found_u = False
                    for a0 in range(280):
                        u0 = 1 + 3 * a0
                        e_val = 7 + 12 * u0 - s_vec[idx_b]
                        if e_val <= 0 or (e_val % h_d != 0):
                            found_u = False
                            break
                        if mod_step != h_d and (e_val % mod_step != rem_need):
                            found_u = False
                            break
                        found_u = True
                    if not found_u:
                        phase_ok = False
                        break
                if not phase_ok:
                    continue
                d_cond = cond_map[g_sf]
                alg_factors = 0
                for f_ord in f_orders:
                    if (f_ord & 1) == 1 and (f_ord % d_cond == 0):
                        alg_factors += 2
                    elif (f_ord & 1) == 0 and ((2 * f_ord) % d_cond == 0) and (f_ord % d_cond != 0):
                        alg_factors += 2
                    else:
                        alg_factors += 1
                if alg_factors + base_tickets >= 4 and alg_factors >= 4:
                    qualified.append((d_val, h_d, g_sf, alg_factors, base_tickets))
    return len(pos_list), len(neg_list), len(divs_h), qualified


def erdos889_candidate_primes_590490(limit_p):
    if limit_p < 7:
        return 0
    half = limit_p // 2 + 1
    sieve = bytearray(b"\x01") * half
    sieve[0] = 0
    lim_r = math.isqrt(limit_p)
    for idx_i in range(1, lim_r // 2 + 1):
        if sieve[idx_i]:
            p_v = 2 * idx_i + 1
            start = (p_v * p_v) // 2
            cnt = (half - 1 - start) // p_v + 1
            sieve[start::p_v] = b"\x00" * cnt
    cand_cnt = 0
    for idx_i in range(3, half):
        if sieve[idx_i]:
            p_val = 2 * idx_i + 1
            if p_val % 6 != 1:
                continue
            g4 = math.gcd(4, p_val - 1)
            ell = (p_val - 1) // g4
            target = (p_val - 1) if (ell & 1) else 1
            if pow(300 % p_val, ell, p_val) == target:
                cand_cnt += 1
    return cand_cnt


def erdos889_cofactor_dual_box(basis_rows, b_bound):
    t0, t1, t2 = basis_rows
    c0 = (t1[1] * t2[2] - t1[2] * t2[1],
          t1[2] * t2[0] - t1[0] * t2[2],
          t1[0] * t2[1] - t1[1] * t2[0])
    c1 = (t2[1] * t0[2] - t2[2] * t0[1],
          t2[2] * t0[0] - t2[0] * t0[2],
          t2[0] * t0[1] - t2[1] * t0[0])
    c2 = (t0[1] * t1[2] - t0[2] * t1[1],
          t0[2] * t1[0] - t0[0] * t1[2],
          t0[0] * t1[1] - t0[1] * t1[0])
    det_raw = t0[0] * c0[0] + t0[1] * c0[1] + t0[2] * c0[2]
    sign_s = 1 if det_raw > 0 else -1
    det_n = det_raw * sign_s
    c_rows = [
        (c0[0] * sign_s, c0[1] * sign_s, c0[2] * sign_s),
        (c1[0] * sign_s, c1[1] * sign_s, c1[2] * sign_s),
        (c2[0] * sign_s, c2[1] * sign_s, c2[2] * sign_s),
    ]
    q_weights = (7, 11, 16)
    rhs_bound = 84 * b_bound + 105
    k_ranges = []
    for c_vec in c_rows:
        min_num = 0
        max_num = 0
        for j_ax in range(3):
            val_num = c_vec[j_ax] * rhs_bound
            val_den = 9 * q_weights[j_ax] * det_n
            lo_q = val_num // val_den
            hi_q = -((-val_num) // val_den)
            if lo_q < min_num:
                min_num = lo_q
            if hi_q > max_num:
                max_num = hi_q
        dot_mod4 = (2 * c_vec[0] + 1 * c_vec[1] + 2 * c_vec[2]) & 3
        phase_k = (det_n * dot_mod4) & 3
        start_k = min_num + ((phase_k - (min_num & 3)) & 3)
        k_ranges.append(range(start_k, max_num + 1, 4))
    pts = []
    for k0 in k_ranges[0]:
        for k1 in k_ranges[1]:
            for k2 in k_ranges[2]:
                z0 = k0 * t0[0] + k1 * t1[0] + k2 * t2[0]
                z1 = k0 * t0[1] + k1 * t1[1] + k2 * t2[1]
                z2 = k0 * t0[2] + k1 * t1[2] + k2 * t2[2]
                if z0 > 0 and z1 > 0 and z2 > 0:
                    if (z0 & 3) == 2 and (z1 & 3) == 1 and (z2 & 3) == 2:
                        if 9 * (7 * z0 + 11 * z1 + 16 * z2) < rhs_bound:
                            pts.append((z0, z1, z2))
    pts.sort()
    return pts


def erdos889_dynamic_gyory_yu_rs(n_exp):
    d_const = 341718750
    shift_e = (n_exp // 3) - 3
    p_cand = 1 << shift_e if shift_e >= 0 else 1
    p_n = d_const if d_const >= p_cand else p_cand
    k_bits = p_n.bit_length() - 1
    m_log2 = n_exp + 142 + 4 * (k_bits + 1)
    if p_n == d_const:
        l_low = Fraction(78309, 4000)
        l_high = Fraction(20126, 1000)
        ln16_ub = Fraction(278, 100)
        term_sub = Fraction(1, 1) - frac_div(Fraction(1, 1), l_low - ln16_ub)
        term_add = Fraction(1, 1) + frac_div(Fraction(1, 1), 2 * l_high)
        bracket_ub = (Fraction(1, 1) + frac_div(Fraction(3, 1), 2 * l_low)
                      - Fraction(255, 512) * term_sub * term_add)
        sum_ub = frac_div(Fraction(3 * d_const * d_const, 5), l_low * l_low)
    else:
        l_low = Fraction(69 * k_bits, 100)
        ln16_ub = Fraction(28, 10)
        term_sub = Fraction(1, 1) - frac_div(Fraction(1, 1), l_low - ln16_ub)
        bracket_ub = (Fraction(1, 1) + frac_div(Fraction(3, 1), 2 * l_low)
                      - Fraction(255, 512) * term_sub)
        sum_ub = Fraction(4 * p_n * p_n, 3 * k_bits * k_bits)
    lhs_val = Fraction(6, 1) + Fraction(601000000000 * m_log2, 1) * sum_ub
    rhs_val = Fraction(199 * (1 << n_exp), 100)
    lhs_scaled = lhs_val.numerator * rhs_val.denominator
    rhs_scaled = rhs_val.numerator * lhs_val.denominator
    return lhs_scaled, rhs_scaled, bracket_ub.numerator, bracket_ub.denominator


def erdos889_atanh_prime_sieve(limit_d):
    def_zero = Fraction(0, 1)
    ln_items = []
    for j_val in range(-1, 256):
        num = 2 if j_val == -1 else (256 + j_val)
        den = 1 if j_val == -1 else 256
        u_n = num - den
        u_d = num + den
        acc = def_zero
        p_n = u_n
        p_d = u_d
        u2_n = u_n * u_n
        u2_d = u_d * u_d
        for k_term in range(12):
            acc += Fraction(2 * p_n, (2 * k_term + 1) * p_d)
            p_n *= u2_n
            p_d *= u2_d
        ln_items.append(acc)
    ln2_lb = ln_items[0]
    ln_j = ln_items[1:]
    max_b = limit_d.bit_length()
    denom_tbl = [[0] * 256 for _ in range(max_b + 1)]
    for b_exp in range(2, max_b + 1):
        for j_idx in range(256):
            val = b_exp * ln2_lb + ln_j[j_idx]
            denom_tbl[b_exp][j_idx] = (val.numerator * 1000000000) // val.denominator
    half = limit_d // 2 + 1
    sieve = bytearray(b"\x01") * half
    sieve[0] = 0
    lim_r = math.isqrt(limit_d)
    for idx_i in range(1, lim_r // 2 + 1):
        if sieve[idx_i]:
            p_v = 2 * idx_i + 1
            start = (p_v * p_v) // 2
            cnt = (half - 1 - start) // p_v + 1
            sieve[start::p_v] = b"\x00" * cnt
    cnt4 = 0
    w4 = 0
    cnt12 = 0
    w12 = 0
    for b_exp in range(2, max_b):
        base = 1 << b_exp
        if base > limit_d:
            break
        for j_idx in range(256):
            if b_exp >= 8:
                lo = (256 + j_idx) << (b_exp - 8)
                hi = ((256 + j_idx + 1) << (b_exp - 8)) - 1
            else:
                lo = base + (j_idx * base + 255) // 256
                hi = base + ((j_idx + 1) * base + 255) // 256 - 1
            if lo > limit_d:
                break
            if hi > limit_d:
                hi = limit_d
            if lo < 5:
                lo = 5
            if lo > hi:
                continue
            rem = lo & 3
            p_start = lo if rem == 1 else lo + ((5 - rem) & 3)
            if p_start > hi:
                continue
            den = denom_tbl[b_exp][j_idx]
            sl = sieve[p_start // 2:hi // 2 + 1:2]
            c_b = sl.count(1)
            if c_b == 0:
                continue
            cnt4 += c_b
            pos = sl.find(1)
            while pos != -1:
                p_val = p_start + 4 * pos
                wt = (p_val * 1000000000 + den - 1) // den
                w4 += wt
                if p_val % 3 == 1:
                    cnt12 += 1
                    w12 += wt
                pos = sl.find(1, pos + 1)
    return cnt4, w4, cnt12, w12


def erdos158_star_forest_masks(a_rows, b_cols):
    p_use = max(3, a_rows, b_cols)
    if (p_use & 1) == 0:
        p_use += 1
    while True:
        is_p = True
        for d_v in range(3, math.isqrt(p_use) + 1, 2):
            if p_use % d_v == 0:
                is_p = False
                break
        if is_p:
            break
        p_use += 2
    sp = [2 * p_use * i_v + ((i_v * i_v) % p_use) for i_v in range(p_use)]
    r_base = 4 * p_use * p_use + 1
    b_grid = [sp[i_r] + r_base * sp[j_c] for i_r in range(a_rows) for j_c in range(b_cols)]
    t_shift = 2 * (max(b_grid) - min(b_grid)) + 100
    valid_masks = 0
    max_pts = 0
    mismatches = 0
    for mask in range(1 << (a_rows * b_cols)):
        edges = []
        deg_r = [0] * a_rows
        deg_c = [0] * b_cols
        adj = [[0] * b_cols for _ in range(a_rows)]
        for i_r in range(a_rows):
            for j_c in range(b_cols):
                if (mask >> (i_r * b_cols + j_c)) & 1:
                    edges.append((i_r, j_c))
                    deg_r[i_r] += 1
                    deg_c[j_c] += 1
                    adj[i_r][j_c] = 1
        n4_cnt = 0
        for i1 in range(a_rows):
            for i2 in range(i1 + 1, a_rows):
                for j1 in range(b_cols):
                    for j2 in range(j1 + 1, b_cols):
                        if adj[i1][j1] and adj[i1][j2] and adj[i2][j1] and adj[i2][j2]:
                            n4_cnt += 1
        sum_p4 = sum((deg_r[i_r] - 1) * (deg_c[j_c] - 1) for i_r, j_c in edges)
        formula_exc = sum_p4 - 2 * n4_cnt
        cnt_map = {}
        for b_pt in b_grid:
            for i_r, j_c in edges:
                s_val = b_pt + t_shift + sp[i_r] + r_base * sp[j_c]
                cnt_map[s_val] = cnt_map.get(s_val, 0) + 1
        actual_exc = sum((v_c - 2) for v_c in cnt_map.values() if v_c > 2)
        if formula_exc != actual_exc:
            mismatches += 1
        if actual_exc == 0:
            valid_masks += 1
            if len(edges) > max_pts:
                max_pts = len(edges)
    return valid_masks, max_pts, mismatches


def erdos158_erasure_wing_audit(p_prime, edges):
    sp = [2 * p_prime * i_v + ((i_v * i_v) % p_prime) for i_v in range(p_prime)]
    r_base = 4 * p_prime * p_prime + 1
    p4 = p_prime ** 4
    lam1 = Fraction(1, 1) + Fraction(1, 1 << 40)
    lam2 = Fraction(1, 1) + Fraction(1, 1 << 60)
    adj = [[0] * p_prime for _ in range(p_prime)]
    deg_r = [0] * p_prime
    deg_c = [0] * p_prime
    for i_r, j_c in edges:
        adj[i_r][j_c] = 1
        deg_r[i_r] += 1
        deg_c[j_c] += 1
    n4_cnt = 0
    for i1 in range(p_prime):
        for i2 in range(i1 + 1, p_prime):
            for j1 in range(p_prime):
                for j2 in range(j1 + 1, p_prime):
                    if adj[i1][j1] and adj[i1][j2] and adj[i2][j1] and adj[i2][j2]:
                        n4_cnt += 1
    excess_val = sum((deg_r[i_r] - 1) * (deg_c[j_c] - 1) for i_r, j_c in edges) - 2 * n4_cnt
    pairs = []
    used_slots = set()
    four_vote_ok = True
    for i_r in range(p_prime):
        for j_r in range(i_r + 1, p_prime):
            d_list = [l_c for l_c in range(p_prime) if adj[i_r][l_c] and adj[j_r][l_c]]
            d_len = len(d_list)
            if d_len < 4:
                continue
            w_wing = 2 if d_len <= 7 else (d_len // 4)
            left_w = d_list[:w_wing]
            right_w = d_list[-w_wing:]
            l_pairs = [(left_w[a_i], left_w[b_i]) for a_i in range(w_wing) for b_i in range(a_i + 1, w_wing)]
            r_pairs = [(right_w[a_i], right_w[b_i]) for a_i in range(w_wing) for b_i in range(a_i + 1, w_wing)]
            for (k1, k2), (l1, l2) in zip(l_pairs, r_pairs):
                s1 = 40 * p4 + sp[i_r] + sp[j_r] + r_base * (sp[k1] + sp[k2])
                s2 = 40 * p4 + sp[i_r] + sp[j_r] + r_base * (sp[l1] + sp[l2])
                if s1 in used_slots or s2 in used_slots:
                    four_vote_ok = False
                used_slots.add(s1)
                used_slots.add(s2)
                for c_a, c_b, slot_m in ((k1, k2, s1), (l1, l2, s2)):
                    sums_rat = set()
                    for rx, ry in ((i_r, j_r), (j_r, i_r)):
                        for cx, cy in ((c_a, c_b), (c_b, c_a)):
                            u_low = lam1 * (10 * p4 + sp[rx] + r_base * sp[cx])
                            v_high = lam2 * (30 * p4 + sp[ry] + r_base * sp[cy])
                            tot_uv = u_low + v_high
                            if not (Fraction(slot_m, 1) <= tot_uv < Fraction(slot_m + 1, 1)):
                                four_vote_ok = False
                            sums_rat.add(tot_uv)
                    if len(sums_rat) != 4:
                        four_vote_ok = False
                pairs.append((s1, s2))
    min_dist = min(abs(s2 - s1) for s1, s2 in pairs) if pairs else 0
    return len(pairs), min_dist, excess_val, four_vote_ok


def erdos158_prefix_witness_and_tree(points, limit_l, tree_lim, cut_num, cut_den):
    inc_ok = bool(points) and points[0] >= 1 and points[-1] <= limit_l
    for idx in range(len(points) - 1):
        if points[idx] >= points[idx + 1]:
            inc_ok = False
    sum_counts = {}
    max_rep = 0
    n_pts = len(points)
    for i_p in range(n_pts):
        for j_p in range(i_p, n_pts):
            s_v = points[i_p] + points[j_p]
            nv = sum_counts.get(s_v, 0) + 1
            sum_counts[s_v] = nv
            if nv > max_rep:
                max_rep = nv
    min_frac = None
    p_cur = 0
    for j_pos in range(1, limit_l + 1):
        while p_cur < n_pts and points[p_cur] <= j_pos:
            p_cur += 1
        if j_pos >= 8:
            cur_f = Fraction(p_cur * p_cur, j_pos)
            if min_frac is None or cur_f < min_frac:
                min_frac = cur_f
    s0_scale = 2 * tree_lim * tree_lim + 1
    codes = []
    for den_b in range(1, tree_lim + 1):
        for num_a in range(0, 4 * den_b + 1):
            if math.gcd(num_a, den_b) == 1:
                codes.append((s0_scale * num_a) // den_b)
    codes.sort()
    min_code_gap = min(codes[i_c + 1] - codes[i_c] for i_c in range(len(codes) - 1))
    max_reach = 0
    visited = 0
    for mask8 in range(1, 1 << 8, 2):
        pts8 = [i_b + 1 for i_b in range(8) if (mask8 >> i_b) & 1]
        k8 = len(pts8)
        if k8 * k8 * cut_den < 8 * cut_num:
            continue
        s_plane = 0
        t_plane = 0
        ok8 = True
        for idx_a in range(k8):
            for idx_b in range(idx_a, k8):
                bit_s = 1 << (pts8[idx_a] + pts8[idx_b])
                if t_plane & bit_s:
                    ok8 = False
                    break
                if s_plane & bit_s:
                    t_plane |= bit_s
                else:
                    s_plane |= bit_s
            if not ok8:
                break
        if not ok8:
            continue
        stack = [(mask8, s_plane, t_plane, 8, k8)]
        while stack:
            a_mask, sp_m, tp_m, last_p, k_cnt = stack.pop()
            visited += 1
            j_max = 1 + (k_cnt * k_cnt * cut_den) // cut_num
            stop_u = j_max - 1
            if stop_u > tree_lim:
                stop_u = tree_lim
            if stop_u >= last_p and stop_u > max_reach:
                max_reach = stop_u
            hi_next = j_max if j_max <= tree_lim else tree_lim
            for j_pos in range(hi_next, last_p, -1):
                z_new = (a_mask | (1 << (j_pos - 1))) << (j_pos + 1)
                if (z_new & tp_m) != 0:
                    continue
                nt_m = tp_m | (sp_m & z_new)
                ns_m = sp_m | z_new
                stack.append((a_mask | (1 << (j_pos - 1)), ns_m, nt_m, j_pos, k_cnt + 1))
    return inc_ok, max_rep, min_frac.numerator, min_frac.denominator, min_code_gap, max_reach, visited


def jc2_triangular_and_infinity(q_val, b_num, b_den):
    b_rat = Fraction(b_num, b_den)
    max_n = 2 * q_val + 2
    if max_n < 6:
        max_n = 6
    active_set = {q_val, q_val + 1, q_val + 2, 2 * q_val - 1}
    c_arr = [Fraction(0, 1)] * (max_n + 1)
    a_arr = [{} for _ in range(max_n + 1)]
    h_arr = [{} for _ in range(max_n + 1)]
    j_arr = [{} for _ in range(max_n + 1)]
    for n_idx in range(1, max_n + 1):
        c_val = Fraction(3 if n_idx == 1 else 0, 1)
        a_dict = {}
        h_dict = {}
        j_dict = {}
        if n_idx == 1:
            c_val -= 3 * b_rat
        elif n_idx in active_set:
            a_dict[n_idx] = a_dict.get(n_idx, Fraction(0, 1)) - Fraction(3, 1)
        f_mult = n_idx - 1
        for i_idx in range(1, n_idx):
            j_idx = n_idx - i_idx
            if c_arr[i_idx] != 0 and c_arr[j_idx] != 0:
                c_val += f_mult * c_arr[i_idx] * c_arr[j_idx]
            if c_arr[i_idx] != 0:
                for k_v, val_v in a_arr[j_idx].items():
                    a_dict[k_v] = a_dict.get(k_v, Fraction(0, 1)) + f_mult * c_arr[i_idx] * val_v
                for pair_k, val_v in h_arr[j_idx].items():
                    h_dict[pair_k] = h_dict.get(pair_k, Fraction(0, 1)) + f_mult * c_arr[i_idx] * val_v
                for tri_k, val_v in j_arr[j_idx].items():
                    j_dict[tri_k] = j_dict.get(tri_k, Fraction(0, 1)) + f_mult * c_arr[i_idx] * val_v
            if c_arr[j_idx] != 0:
                for k_v, val_v in a_arr[i_idx].items():
                    a_dict[k_v] = a_dict.get(k_v, Fraction(0, 1)) + f_mult * c_arr[j_idx] * val_v
                for pair_k, val_v in h_arr[i_idx].items():
                    h_dict[pair_k] = h_dict.get(pair_k, Fraction(0, 1)) + f_mult * c_arr[j_idx] * val_v
                for tri_k, val_v in j_arr[i_idx].items():
                    j_dict[tri_k] = j_dict.get(tri_k, Fraction(0, 1)) + f_mult * c_arr[j_idx] * val_v
            for k1, v1 in a_arr[i_idx].items():
                for k2, v2 in a_arr[j_idx].items():
                    pair_k = (k1, k2) if k1 <= k2 else (k2, k1)
                    h_dict[pair_k] = h_dict.get(pair_k, Fraction(0, 1)) + f_mult * v1 * v2
                for (k2, k3), v2 in h_arr[j_idx].items():
                    tri_k = tuple(sorted((k1, k2, k3)))
                    j_dict[tri_k] = j_dict.get(tri_k, Fraction(0, 1)) + f_mult * v1 * v2
            for (k1, k2), v1 in h_arr[i_idx].items():
                for k3, v2 in a_arr[j_idx].items():
                    tri_k = tuple(sorted((k1, k2, k3)))
                    j_dict[tri_k] = j_dict.get(tri_k, Fraction(0, 1)) + f_mult * v1 * v2
            if i_idx == 1 and b_rat != 0:
                c_val += 6 * b_rat * c_arr[j_idx]
                for k_v, val_v in a_arr[j_idx].items():
                    a_dict[k_v] = a_dict.get(k_v, Fraction(0, 1)) + 6 * b_rat * val_v
                for pair_k, val_v in h_arr[j_idx].items():
                    h_dict[pair_k] = h_dict.get(pair_k, Fraction(0, 1)) + 6 * b_rat * val_v
                for tri_k, val_v in j_arr[j_idx].items():
                    j_dict[tri_k] = j_dict.get(tri_k, Fraction(0, 1)) + 6 * b_rat * val_v
            if i_idx in active_set:
                if c_arr[j_idx] != 0:
                    a_dict[i_idx] = a_dict.get(i_idx, Fraction(0, 1)) + 6 * c_arr[j_idx]
                for k_v, val_v in a_arr[j_idx].items():
                    pair_k = (i_idx, k_v) if i_idx <= k_v else (k_v, i_idx)
                    h_dict[pair_k] = h_dict.get(pair_k, Fraction(0, 1)) + 6 * val_v
                for (k1, k2), val_v in h_arr[j_idx].items():
                    tri_k = tuple(sorted((i_idx, k1, k2)))
                    j_dict[tri_k] = j_dict.get(tri_k, Fraction(0, 1)) + 6 * val_v
            if i_idx == 1 and j_idx == 1 and b_rat != 0:
                c_val -= 3 * b_rat * b_rat
            elif i_idx == 1 and b_rat != 0 and j_idx in active_set:
                a_dict[j_idx] = a_dict.get(j_idx, Fraction(0, 1)) - 6 * b_rat
            elif j_idx == 1 and b_rat != 0 and i_idx in active_set:
                a_dict[i_idx] = a_dict.get(i_idx, Fraction(0, 1)) - 6 * b_rat
            elif i_idx in active_set and j_idx in active_set:
                pair_k = (i_idx, j_idx) if i_idx <= j_idx else (j_idx, i_idx)
                h_dict[pair_k] = h_dict.get(pair_k, Fraction(0, 1)) - Fraction(3, 1)
        inv_n = Fraction(1, 2 * n_idx - 1)
        c_arr[n_idx] = c_val * inv_n
        a_arr[n_idx] = {k_v: val_v * inv_n for k_v, val_v in a_dict.items() if val_v != 0}
        h_arr[n_idx] = {k_v: val_v * inv_n for k_v, val_v in h_dict.items() if val_v != 0}
        j_arr[n_idx] = {k_v: val_v * inv_n for k_v, val_v in j_dict.items() if val_v != 0}
    rad_val = 12 * (q_val + 1)
    g0, g1 = Fraction(-3, 4 * q_val + 1), Fraction(1, 4 * q_val + 1)
    d_top = 2 * q_val + 1
    ln0, ln1 = 3 * (g0 - Fraction(1, 1)), 3 * g1
    ld0, ld1 = (2 - 2 * d_top) * g0 - Fraction(3, 1), (2 - 2 * d_top) * g1
    lden_norm = ld0 * ld0 - rad_val * ld1 * ld1
    lam0 = frac_div(ln0 * ld0 - rad_val * ln1 * ld1, lden_norm)
    lam1 = frac_div(ln1 * ld0 - ln0 * ld1, lden_norm)
    a_2q = Fraction(-3, 4 * q_val - 1)
    a_d = Fraction(-3, 4 * q_val + 1)
    f1_0, f1_1 = lam0 - a_2q, lam1
    f2_0, f2_1 = 3 * g0 + Fraction(4 * q_val - 2, 1), 3 * g1
    num0 = f1_0 * f2_0 + rad_val * f1_1 * f2_1
    num1 = f1_0 * f2_1 + f1_1 * f2_0
    e1_0, e1_1 = g0 - a_d, g1
    e2_0, e2_1 = lam0 + Fraction(4 * q_val, 1), lam1
    den0 = e1_0 * e2_0 + rad_val * e1_1 * e2_1
    den1 = e1_0 * e2_1 + e1_1 * e2_0
    s_norm = den0 * den0 - rad_val * den1 * den1
    s0_exact = frac_div(num0 * den0 - rad_val * num1 * den1, s_norm)
    s1_exact = frac_div(num1 * den0 - num0 * den1, s_norm)
    c_seq = [Fraction(1, 1), Fraction(1, 1)]
    signs_ok = True
    for k_step in range(2, q_val):
        acc_c = Fraction(0, 1)
        for i_s in range(1, k_step // 2 + 1):
            i1 = q_val + i_s
            i2 = q_val + k_step - i_s
            if i1 == i2:
                hij_pos = Fraction(6 * (i1 + 1), (2 * i1 - 1) * (4 * i1 - 1))
            else:
                hij_pos = Fraction(6 * (4 * i1 * i2 + i1 + i2 - 2),
                                   (2 * i1 - 1) * (2 * i2 - 1) * (2 * i1 + 2 * i2 - 1))
            acc_c += hij_pos * c_seq[i_s] * c_seq[k_step - i_s]
        j2 = q_val + k_step
        h_qk = Fraction(6 * (4 * q_val * j2 + q_val + j2 - 2),
                        (2 * q_val - 1) * (2 * j2 - 1) * (2 * q_val + 2 * j2 - 1))
        ck_val = -frac_div(acc_c, h_qk)
        if ((-1 if (k_step % 2 == 0) else 1) * ck_val) <= 0:
            signs_ok = False
        c_seq.append(ck_val)
    return c_arr, a_arr, h_arr, j_arr, s0_exact, s1_exact, signs_ok


def jc2_swar_macaulay_rank(q_val, p_mod, g_root, max_w):
    if p_mod < 3 or (p_mod & 1) == 0:
        return -1, -1, -1, -1
    for d_p in range(3, math.isqrt(p_mod) + 1, 2):
        if p_mod % d_p == 0:
            return -1, -1, -1, -1
    d_top = 2 * q_val + 1
    if (((2 * d_top - 1) * g_root + 3) ** 2) % p_mod != (6 * (d_top + 1)) % p_mod:
        return -1, -1, -1
    for n_chk in range(1, 2 * d_top - 1):
        if (2 * n_chk - 1) % p_mod == 0:
            return -1, -1, -1, -1
    piv_d = ((2 * d_top - 1) * g_root + 3) % p_mod
    lam_den = ((2 - 2 * d_top) * g_root - 3) % p_mod
    if piv_d == 0 or lam_den == 0:
        return -1, -1, -1
    lam = (3 * (g_root - 1) * pow(lam_den, p_mod - 2, p_mod)) % p_mod
    piv_2q = ((4 * q_val - 1) * lam + 3) % p_mod
    if piv_2q == 0:
        return -1, -1, -1
    weights = list(range(q_val, 2 * q_val))
    n_vars = len(weights)
    mons = []
    m_stack = [(0, max_w, ())]
    while m_stack:
        idx_v, rem_w, cur_e = m_stack.pop()
        if idx_v == n_vars:
            mons.append(cur_e)
            continue
        w_cur = weights[idx_v]
        for e_v in range(rem_w // w_cur, -1, -1):
            m_stack.append((idx_v + 1, rem_w - e_v * w_cur, cur_e + (e_v,)))
    dim = len(mons)
    mon_w = [sum(e_i * w_i for e_i, w_i in zip(m_t, weights)) for m_t in mons]
    mon_to_idx = {m_t: idx_m for idx_m, m_t in enumerate(mons)}
    by_max_w = [[idx_m for idx_m, mw in enumerate(mon_w) if mw <= wl] for wl in range(max_w + 1)]
    mul_idx = [{} for _ in range(dim)]
    for i_m in range(dim):
        wi = mon_w[i_m]
        mi = mons[i_m]
        d_map = mul_idx[i_m]
        for j_m in range(i_m, dim):
            if wi + mon_w[j_m] <= max_w:
                k_m = mon_to_idx[tuple(a_e + b_e for a_e, b_e in zip(mi, mons[j_m]))]
                d_map[j_m] = k_m
                mul_idx[j_m][i_m] = k_m
    zero_idx = mon_to_idx[(0,) * n_vars]
    t_polys = [{} for _ in range(d_top + 1)]
    p_polys = [{} for _ in range(2 * d_top - 1)]
    for idx_v, w_cur in enumerate(weights):
        e_arr = [0] * n_vars
        e_arr[idx_v] = 1
        t_polys[w_cur] = {mon_to_idx[tuple(e_arr)]: 1}
    high_polys = []
    for n_idx in range(1, 2 * d_top - 1):
        rhs = {zero_idx: 3 % p_mod} if n_idx == 1 else {}
        for i_idx in range(1, n_idx):
            j_idx = n_idx - i_idx
            for poly_a, poly_b, c_mult in (
                (p_polys[i_idx], p_polys[j_idx], n_idx - 1),
                (t_polys[i_idx] if i_idx <= d_top else {}, p_polys[j_idx], 6),
                (t_polys[i_idx] if i_idx <= d_top else {}, t_polys[j_idx] if j_idx <= d_top else {}, -3),
            ):
                c_mod = c_mult % p_mod
                if poly_a and poly_b and c_mod != 0:
                    prod_p = {}
                    for k1, v1 in poly_a.items():
                        m1 = mul_idx[k1]
                        for k2, v2 in poly_b.items():
                            km = m1[k2]
                            nv = (prod_p.get(km, 0) + v1 * v2) % p_mod
                            if nv:
                                prod_p[km] = nv
                            elif km in prod_p:
                                del prod_p[km]
                    for km, vp in prod_p.items():
                        nv = (rhs.get(km, 0) + vp * c_mod) % p_mod
                        if nv:
                            rhs[km] = nv
                        elif km in rhs:
                            del rhs[km]
        if n_idx < 2 * q_val:
            if n_idx <= d_top and t_polys[n_idx]:
                c_m3 = (-3) % p_mod
                for km, vp in t_polys[n_idx].items():
                    nv = (rhs.get(km, 0) + vp * c_m3) % p_mod
                    if nv:
                        rhs[km] = nv
                    elif km in rhs:
                        del rhs[km]
            inv_odd = pow(2 * n_idx - 1, p_mod - 2, p_mod)
            p_polys[n_idx] = {km: (vp * inv_odd) % p_mod for km, vp in rhs.items()}
        elif n_idx == 2 * q_val:
            inv_2q = pow(piv_2q, p_mod - 2, p_mod)
            t_polys[n_idx] = {km: (vp * inv_2q) % p_mod for km, vp in rhs.items()}
            p_polys[n_idx] = {km: (vp * lam) % p_mod for km, vp in t_polys[n_idx].items() if (vp * lam) % p_mod}
        elif n_idx == d_top:
            inv_d = pow(piv_d, p_mod - 2, p_mod)
            t_polys[n_idx] = {km: (vp * inv_d) % p_mod for km, vp in rhs.items()}
            p_polys[n_idx] = {km: (vp * g_root) % p_mod for km, vp in t_polys[n_idx].items() if (vp * g_root) % p_mod}
        else:
            high_polys.append((n_idx, rhs))
    piv_tail = [0] * dim
    has_piv = [False] * dim
    rank = 0
    for deg_n, poly in high_polys:
        if deg_n > max_w or not poly:
            continue
        p_items = list(poly.items())
        for mm in by_max_w[max_w - deg_n]:
            mm_map = mul_idx[mm]
            row = 0
            for idx_e, coef in p_items:
                row += coef << (24 * mm_map[idx_e])
            while row:
                col = ((row & -row).bit_length() - 1) // 24
                raw_slot = (row >> (24 * col)) & 0xFFFFFF
                row -= raw_slot << (24 * col)
                val = raw_slot % p_mod
                if val == 0:
                    continue
                if has_piv[col]:
                    tail = piv_tail[col]
                    if tail:
                        row += (p_mod - val) * tail
                else:
                    inv_v = pow(val, p_mod - 2, p_mod)
                    norm_tail = 0
                    tmp = row >> (24 * (col + 1))
                    c_cur = col + 1
                    while tmp:
                        tz = ((tmp & -tmp).bit_length() - 1) // 24
                        if tz:
                            tmp >>= 24 * tz
                            c_cur += tz
                        sv = ((tmp & 0xFFFFFF) * inv_v) % p_mod
                        if sv:
                            norm_tail |= sv << (24 * c_cur)
                        tmp >>= 24
                        c_cur += 1
                    has_piv[col] = True
                    piv_tail[col] = norm_tail
                    rank += 1
                    break
    eval_h0 = sum(high_polys[0][1].values()) % p_mod if high_polys else 0
    return dim, rank, eval_h0

# === END PRODUCTION CORE ===


class AuditError(RuntimeError):
    pass


def require(cond, msg):
    if not cond:
        raise AuditError(msg)


VIZING_EXPECTED = {
    1: (17, 149, (0, 8, 58, 66, 17)),
    2: (144, 2022, (0, 222, 873, 783, 144)),
    3: (877, 21643, (136, 3380, 10407, 6843, 877)),
    4: (5676, 292278, (6252, 68525, 148180, 63645, 5676)),
    5: (31677, 3654093, (123550, 1260912, 1745005, 492949, 31677)),
    6: (141968, 40984937, (2836028, 19452098, 15582218, 2972625, 141968)),
    7: (436728, 345524842, (60853895, 183636042, 88668144, 11930033, 436728)),
    8: (687108, 1599493328, (559461378, 774370546, 241138619, 23835677, 687108)),
}

JC2_MACAULAY_TABLE = (
    (2, 37, (25, 36), 16, 30),
    (3, 37, (30, 35), 20, 51),
    (4, 53, (11, 51), 26, 94),
    (5, 71, (37, 54), 32, 158),
    (6, 59, (28, 52), 38, 249),
    (7, 67, (52, 61), 44, 373),
    (8, 73, (16, 17), 50, 537),
    (9, 83, (53, 59), 58, 885),
    (10, 97, (15, 44), 66, 1398),
)

W622_PTS = (
    1, 2, 3, 5, 6, 8, 12, 17, 21, 29, 30, 42, 43, 62, 65, 79, 94, 104, 110, 130, 137,
    148, 176, 188, 196, 218, 247, 267, 271, 302, 317, 350, 357, 399, 420, 454, 478, 501, 520, 550, 584,
)

W813_PTS = (
    1, 2, 4, 5, 6, 10, 13, 18, 20, 29, 33, 41, 52, 55, 74, 75, 90, 112, 119, 136, 150, 165,
    175, 202, 208, 212, 233, 263, 299, 306, 341, 358, 388, 401, 428, 460, 480, 510, 536, 554, 613, 618,
    665, 699, 729, 770,
)


def exercise_suite(ns, full_run):
    q_f = ns["frac_div"](Fraction(3, 5), Fraction(7, 11))
    require(q_f == Fraction(33, 35), "frac_div failed")
    require(ns["v2_fraction"](Fraction(24, 77)) == 3, "v2_fraction num failed")
    require(ns["v2_fraction"](Fraction(15, 8)) == -3, "v2_fraction den failed")

    for p_i in range(4):
        p_t = 2 - p_i
        if p_t >= 0:
            for h_u in range(3):
                tq, td = ns["vizing_compression_surplus"](True, p_i, p_t, h_u)
                if (tq % 3) == 0:
                    require(tq <= 0 and td >= 0 and (td % 3) == 0, "full 2-port surplus failed")
    for p_i in range(4):
        p_t = 3 - p_i
        for h_u in range(4):
            tq, td = ns["vizing_compression_surplus"](True, p_i, p_t, h_u)
            if (tq % 3) == 0:
                require(td >= 0 and (td % 3) == 0, "full 3-port surplus failed")
    for p_i in range(3):
        p_t = 2 - p_i
        for h_u in range(3):
            tq, td = ns["vizing_compression_surplus"](False, p_i, p_t, h_u)
            if (tq % 3) == 0:
                require(td >= 0 and (td % 3) == 0, "deficit-1 2-port surplus failed")
    tq02, td02 = ns["vizing_compression_surplus"](True, 0, 2, 2)
    require(tq02 == -6 and td02 == 0, "I-I shift boundary failed")

    y_sample = (7, 14)
    x_sample = ((1, 2), (4, 8), (3, 12))
    for r_mask in range(1, 16):
        if bin(r_mask).count("1") < 2:
            continue
        fast_c = ns["vizing_bare_core_cut"](r_mask, 4, y_sample, x_sample)
        best_bf = 1000
        for ym in range(4):
            for x0 in range(4):
                for x1 in range(4):
                    for x2 in range(4):
                        v_cnt = bin(r_mask).count("1") + bin(ym).count("1")
                        e_cnt = 0
                        for yi in range(2):
                            if (ym >> yi) & 1:
                                e_cnt += bin(r_mask & y_sample[yi]).count("1")
                        for xm_c, (ma, mb) in ((x0, x_sample[0]), (x1, x_sample[1]), (x2, x_sample[2])):
                            if xm_c & 1:
                                v_cnt += 1
                                e_cnt += bin(r_mask & ma).count("1")
                            if xm_c & 2:
                                v_cnt += 1
                                e_cnt += bin(r_mask & mb).count("1")
                            if xm_c == 3:
                                e_cnt += 1
                        c_bf = 3 * v_cnt - 2 * e_cnt
                        if c_bf < best_bf:
                            best_bf = c_bf
        require(fast_c == best_bf, "bare core cut mismatch vs brute force")
    require(ns["vizing_bare_core_cut"](7, 3, (7, 7), ()) == 3, "ternary Y 3-port cut failed")

    for l_cnt in range(2, 7):
        for b_cnt in range(0, l_cnt // 2 + 1):
            for m_cnt in range(0, l_cnt // 2 + 1):
                ie_v = ns["vizing_low_pairings_ie"](l_cnt, b_cnt, m_cnt)
                rec_stack = [(0, 0, 0)]
                rec_ways = 0
                while rec_stack:
                    used_m, got_m, start_u = rec_stack.pop()
                    if got_m == m_cnt:
                        rec_ways += 1
                        continue
                    first_u = -1
                    for u_i in range(start_u, l_cnt):
                        if not ((used_m >> u_i) & 1):
                            first_u = u_i
                            break
                    if first_u == -1:
                        continue
                    rec_stack.append((used_m, got_m, first_u + 1))
                    for v_i in range(first_u + 1, l_cnt):
                        if not ((used_m >> v_i) & 1):
                            if (first_u // 2 == v_i // 2) and (first_u // 2 < b_cnt):
                                continue
                            rec_stack.append((used_m | (1 << first_u) | (1 << v_i), got_m + 1, first_u + 1))
                require(ie_v == rec_ways, "low pairings IE vs exact recursion mismatch")

    max_r = 8 if full_run else 5
    trees_db = ns["vizing_gen_subcubic_trees"](max_r)
    expected_tree_counts = {1: 1, 2: 1, 3: 1, 4: 2, 5: 2, 6: 4, 7: 6, 8: 11}
    for n_t in range(1, max_r + 1):
        require(len(trees_db[n_t]) == expected_tree_counts[n_t], "subcubic tree count mismatch")
    adj_p4_a = [[1], [0, 2], [1, 3], [2]]
    adj_p4_b = [[2], [3], [0, 3], [1, 2]]
    require(ns["vizing_canon_tree_code"](adj_p4_a, [0, 1, 2, 3])
            == ns["vizing_canon_tree_code"](adj_p4_b, [0, 1, 2, 3]), "canon tree iso failed")
    adj_k13 = [[1, 2, 3], [0], [0], [0]]
    require(ns["vizing_canon_tree_code"](adj_p4_a, [0, 1, 2, 3])
            != ns["vizing_canon_tree_code"](adj_k13, [0, 1, 2, 3]), "canon tree non-iso failed")
    auts_2k2 = ns["vizing_forest_automorphisms"](4, ((0, 1), (2, 3)), ([0, 1], [2, 3]), ("(())", "(())"))
    require(len(auts_2k2) == 8, "forest automorphism size failed on 2K2")

    for r_idx in range(1, max_r + 1):
        br, be, tk, pc = ns["vizing_bidirectional_burnside"](r_idx, trees_db)
        eb, et, ep = VIZING_EXPECTED[r_idx]
        require(br == eb and be == eb and tk == et and pc == ep,
                f"Burnside mismatch at r={r_idx}: {(br, be, tk, pc)}")

    pos_lim = 1000000 if full_run else 600000
    n_pos, n_neg, n_div, qual = ns["erdos889_smooth_aurifeuillean_scan"](pos_lim, -29)
    if full_run:
        require(n_pos == 507 and n_neg == 17 and n_div == 72, "smooth offset count mismatch")
    else:
        require(n_neg == 17 and n_div == 72, "smooth offset fast count mismatch")
    qual_ds = sorted({item[0] for item in qual})
    require(qual_ds == [590490], f"unexpected smooth 4-factor offset: {qual_ds}")

    p_lim_590 = 590480 if full_run else 10000
    cand_p = ns["erdos889_candidate_primes_590490"](p_lim_590)
    require(cand_p == (18107 if full_run else 456), f"590490 candidate prime count {cand_p}")

    sample_bases = (
        ((3, 0, 0), (1, 5, 0), (1, 2, 7)),
        ((5, 2, 0), (0, 3, 2), (1, 0, 9)),
    )
    for b_mat in sample_bases:
        got_pts = ns["erdos889_cofactor_dual_box"](b_mat, 60)
        bf_pts = []
        r0, r1, r2 = b_mat
        for k0 in range(-30, 31):
            for k1 in range(-30, 31):
                for k2 in range(-30, 31):
                    z0 = k0 * r0[0] + k1 * r1[0] + k2 * r2[0]
                    z1 = k0 * r0[1] + k1 * r1[1] + k2 * r2[1]
                    z2 = k0 * r0[2] + k1 * r1[2] + k2 * r2[2]
                    if z0 > 0 and z1 > 0 and z2 > 0:
                        if (z0 & 3) == 2 and (z1 & 3) == 1 and (z2 & 3) == 2:
                            if 9 * (7 * z0 + 11 * z1 + 16 * z2) < 84 * 60 + 105:
                                bf_pts.append((z0, z1, z2))
        bf_pts.sort()
        require(got_pts == bf_pts and len(got_pts) > 0, "cofactor dual box missed or added lattice points")

    for n_exp in (94, 95, 96, 97, 98):
        lhs_s, rhs_s, br_n, br_d = ns["erdos889_dynamic_gyory_yu_rs"](n_exp)
        require(lhs_s < rhs_s, f"analytic threshold failed at N={n_exp}")
        lim_br = Fraction(3, 5) if n_exp in (94, 95) else Fraction(31, 50)
        require(Fraction(br_n, br_d) < lim_br, f"RS bracket failed at N={n_exp}")

    sieve_d = 341718750 if full_run else 100000
    c4, w4, c12, w12 = ns["erdos889_atanh_prime_sieve"](sieve_d)
    if full_run:
        require(c4 == 9190904 and w4 == 79789449657957, f"sieve 1 mod 4 mismatch {(c4, w4)}")
        require(c12 == 4594970 and w12 == 39891803856835, f"sieve 1 mod 12 mismatch {(c12, w12)}")
        lhs93 = 100 * (6 + 601000000000 * (93 + 142 + 116) * w4)
        rhs93 = 199 * (1 << 93)
        require(lhs93 < rhs93, "N=93 sieve threshold inequality failed")
    else:
        require(c4 == 4783 and w4 == 20721544 and c12 == 2374 and w12 == 10306225,
                f"fast sieve mismatch {(c4, w4, c12, w12)}")

    vm23, mp23, mm23 = ns["erdos158_star_forest_masks"](2, 3)
    vm33, mp33, mm33 = ns["erdos158_star_forest_masks"](3, 3)
    require((vm23, mp23, mm23) == (30, 3, 0), "2x3 mask check failed")
    require((vm33, mp33, mm33) == (103, 4, 0), "3x3 mask check failed")
    if full_run:
        vm34, mp34, mm34 = ns["erdos158_star_forest_masks"](3, 4)
        require((vm34, mp34, mm34) == (356, 5, 0), "3x4 mask check failed")

    full_11 = [(i_r, j_c) for i_r in range(11) for j_c in range(11)]
    del_11 = [(i_r, j_c) for i_r in range(11) for j_c in range(11) if (i_r + j_c) % 5 != 0]
    np_f, md_f, ex_f, ok_f = ns["erdos158_erasure_wing_audit"](11, full_11)
    np_d, md_d, ex_d, ok_d = ns["erdos158_erasure_wing_audit"](11, del_11)
    require((np_f, md_f, ex_f, ok_f) == (55, 194000, 6050, True), "p=11 full wing audit failed")
    require((np_d, md_d, ex_d, ok_d) == (55, 128040, 3576, True), "p=11 erased wing audit failed")

    t_lim = 65 if full_run else 35
    inc1, mr1, mn1, md1, cg1, reach1, vis1 = ns["erdos158_prefix_witness_and_tree"](
        W622_PTS, 622, t_lim, 3, 1
    )
    require(len(W622_PTS) == 41 and inc1 and mr1 == 2 and (mn1, md1) == (1681, 622), "W622 check failed")
    require(cg1 >= 2 and reach1 == (65 if full_run else 35) and vis1 == (3269 if full_run else 576),
            f"prefix tree check failed {(cg1, reach1, vis1)}")
    inc2, mr2, mn2, md2, _, _, _ = ns["erdos158_prefix_witness_and_tree"](W813_PTS, 813, 12, 4, 1)
    require(len(W813_PTS) == 46 and inc2 and mr2 == 2 and (mn2, md2) == (2116, 813), "W813 check failed")

    q_list_tri = (2, 3, 4, 5, 8) if full_run else (2, 4)
    b_list = ((0, 1), (8, 1), (16, 5)) if full_run else ((0, 1), (8, 1))
    for q_v in q_list_tri:
        for bn, bd in b_list:
            c_a, a_a, h_a, j_a, s0_v, s1_v, sgn_ok = ns["jc2_triangular_and_infinity"](q_v, bn, bd)
            if bn == 0:
                h_qq0 = Fraction(-6 * (q_v + 1), (2 * q_v - 1) * (4 * q_v - 1))
                h_qq1 = Fraction(-36 * (8 * q_v ** 4 + 8 * q_v ** 3 + 10 * q_v ** 2 - 17 * q_v + 3),
                                 (2 * q_v - 1) ** 2 * (2 * q_v + 1) * (4 * q_v - 1) * (4 * q_v + 1))
                h_q_q1 = Fraction(-6 * (4 * q_v * (q_v + 1) + 2 * q_v - 1),
                                  (2 * q_v - 1) * (2 * q_v + 1) * (4 * q_v + 1))
                require(h_a[2 * q_v].get((q_v, q_v)) == h_qq0, "H_qq(0) formula mismatch")
                require(h_a[2 * q_v + 1].get((q_v, q_v)) == h_qq1, "H_qq(1) formula mismatch")
                require(h_a[2 * q_v + 1].get((q_v, q_v + 1)) == h_q_q1, "H_{q,q+1}(0) mismatch")
                if (q_v & 1) == 0:
                    require((ns["v2_fraction"](h_qq0), ns["v2_fraction"](h_qq1), ns["v2_fraction"](h_q_q1))
                            == (1, 2, 1), "even q quadratic valuations != (1,2,1)")
            else:
                if q_v == 2:
                    require(ns["v2_fraction"](c_a[6]) == 1, "v2(C6(b)) != 1")
                    require(ns["v2_fraction"](j_a[6].get((2, 2, 2), Fraction(0, 1))) == 3, "v2(J(b)) != 3")
                if (q_v & 1) == 0:
                    require(ns["v2_fraction"](h_a[2 * q_v + 2].get((q_v, q_v))) > 2, "v2(Hqq(2;b)) <= 2")
                    require(ns["v2_fraction"](h_a[2 * q_v + 2].get((q_v, q_v + 2)))
                            == 2 + ns["v2_fraction"](Fraction(q_v, 1)), "v2(H_{q,q+2}(0)) != 2+e")
            d_star = 64 * q_v ** 4 + 48 * q_v ** 3 - 36 * q_v ** 2 - 27 * q_v - 3
            s0_f = Fraction(1024 * q_v ** 5 + 256 * q_v ** 4 - 1216 * q_v ** 3
                            - 544 * q_v ** 2 + 120 * q_v + 27,
                            4 * (4 * q_v - 1) * d_star)
            s1_f = Fraction(128 * q_v ** 4 + 224 * q_v ** 3 + 56 * q_v ** 2 - 36 * q_v - 5,
                            4 * (q_v + 1) * (4 * q_v - 1) * d_star)
            require(s0_v == s0_f and s1_v == s1_f and sgn_ok, "z=0 infinity fiber S0/S1 mismatch")
            if q_v >= 3:
                require(d_star > 0 and s1_v > 0, "S1 positivity failed")

    d15, r15, e15 = ns["jc2_swar_macaulay_rank"](2, 37, 25, 15)
    require((d15, r15, e15) == (27, 26, 16), f"Koszul syzygy rank/eval mismatch {(d15, r15, e15)}")
    mac_rows = JC2_MACAULAY_TABLE if full_run else JC2_MACAULAY_TABLE[:3]
    for q_m, p_m, roots_m, w_m, dim_m in mac_rows:
        for g_m in roots_m:
            got_dim, got_rk, _ = ns["jc2_swar_macaulay_rank"](q_m, p_m, g_m, w_m)
            require(got_dim == dim_m and got_rk == dim_m, f"Macaulay rank failed q={q_m}, g={g_m}")


MUTATION_SPECS = (
    ("frac_div",
     "return Fraction(a_val.numerator * b_val.denominator, a_val.denominator * b_val.numerator)",
     "return Fraction(a_val.numerator + b_val.denominator, a_val.denominator * b_val.numerator)"),
    ("frac_div",
     "a_val.denominator * b_val.numerator",
     "a_val.denominator * b_val.denominator"),
    ("v2_fraction",
     "return vn - vd",
     "return vn + vd"),
    ("v2_fraction",
     "vn += 1",
     "vn += 2"),
    ("vizing_compression_surplus",
     "three_q_u = p_i - p_t - 2 * h_u + deficit_add",
     "three_q_u = p_i - p_t - h_u + deficit_add"),
    ("vizing_compression_surplus",
     "three_delta_q = -three_q_u - 6",
     "three_delta_q = -three_q_u - 9"),
    ("vizing_bare_core_cut",
     "gain_y = 3 - 2 * a_hit",
     "gain_y = 3 - a_hit"),
    ("vizing_bare_core_cut",
     "best_x = min(0, 3 - 2 * xa, 3 - 2 * xb, 4 - 2 * xa - 2 * xb)",
     "best_x = min(0, 3 - 2 * xa, 3 - 2 * xb, 5 - 2 * xa - 2 * xb)"),
    ("vizing_low_pairings_ie",
     "total -= term",
     "total += term"),
    ("vizing_low_pairings_ie",
     "denom_k = (1 << k_rem) * math.factorial(k_rem)",
     "denom_k = (1 << (k_rem + 1)) * math.factorial(k_rem)"),
    ("vizing_canon_tree_code",
     "kids.sort()",
     "kids = kids[:1]"),
    ("vizing_canon_tree_code",
     "sub_code[u_cur] = \"(\" + \"\".join(kids) + \")\"",
     "sub_code[u_cur] = \"\".join(kids)"),
    ("vizing_gen_subcubic_trees",
     "if deg[u_v] >= 3:",
     "if deg[u_v] >= 2:"),
    ("vizing_gen_subcubic_trees",
     "for u_v in range(n_sz - 1):",
     "for u_v in range(1):"),
    ("vizing_forest_automorphisms",
     "for cp in permutations(range(m_grp)):",
     "for cp in (tuple(range(m_grp)),):"),
    ("vizing_forest_automorphisms",
     "for j_idx in range(sz - 1, -1, -1):",
     "for j_idx in (range(1) if (step == 0 and sz > 1) else range(sz - 1, -1, -1)):"),
    ("vizing_row_cycle_fixed",
     "if (nm & pm) == pm:",
     "if (nm & pm) == 63:"),
    ("vizing_row_cycle_fixed",
     "caps.append(2 if px_r >= 1 else 1)",
     "caps.append(2 if px_r >= 2 else 1)"),
    ("vizing_edge_cycle_fixed",
     "if ma & mb:",
     "if (ma & mb) and ma < 0:"),
    ("vizing_edge_cycle_fixed",
     "flip = (cur_a != 2 * e0)",
     "flip = False"),
    ("vizing_bidirectional_burnside",
     "if bin(union_m).count(\"1\") < cnt_m + 1:",
     "if bin(union_m).count(\"1\") < cnt_m:"),
    ("vizing_bidirectional_burnside",
     "b_forb = sum(1 for px in pat if px == 0)",
     "b_forb = sum(1 for px in pat if px == 1)"),
    ("erdos889_smooth_aurifeuillean_scan",
     "elif (f_ord & 1) == 0 and ((2 * f_ord) % d_cond == 0) and (f_ord % d_cond != 0):",
     "elif (f_ord & 1) == 0 and ((2 * f_ord) % d_cond == 0) and (f_ord % d_cond == 0):"),
    ("erdos889_smooth_aurifeuillean_scan",
     "rem_need = h_d if (g_sf % p_b == 0) else 0",
     "rem_need = 0"),
    ("erdos889_candidate_primes_590490",
     "if p_val % 6 != 1:",
     "if p_val % 6 != 5:"),
    ("erdos889_candidate_primes_590490",
     "g4 = math.gcd(4, p_val - 1)",
     "g4 = math.gcd(2, p_val - 1)"),
    ("erdos889_cofactor_dual_box",
     "rhs_bound = 84 * b_bound + 105",
     "rhs_bound = 60 * b_bound + 105"),
    ("erdos889_cofactor_dual_box",
     "phase_k = (det_n * dot_mod4) & 3",
     "phase_k = ((det_n + 2) * dot_mod4) & 3"),
    ("erdos889_dynamic_gyory_yu_rs",
     "m_log2 = n_exp + 142 + 4 * (k_bits + 1)",
     "m_log2 = n_exp + 142 + 12000 * (k_bits + 1)"),
    ("erdos889_dynamic_gyory_yu_rs",
     "- Fraction(255, 512) * term_sub * term_add)",
     "- Fraction(1, 512) * term_sub * term_add)"),
    ("erdos889_atanh_prime_sieve",
     "for k_term in range(12):",
     "for k_term in range(1):"),
    ("erdos889_atanh_prime_sieve",
     "wt = (p_val * 1000000000 + den - 1) // den",
     "wt = (p_val * 1000000000) // den"),
    ("erdos158_star_forest_masks",
     "formula_exc = sum_p4 - 2 * n4_cnt",
     "formula_exc = sum_p4 - n4_cnt"),
    ("erdos158_star_forest_masks",
     "r_base = 4 * p_use * p_use + 1",
     "r_base = 1"),
    ("erdos158_erasure_wing_audit",
     "w_wing = 2 if d_len <= 7 else (d_len // 4)",
     "w_wing = 1 if d_len <= 7 else (d_len // 4)"),
    ("erdos158_erasure_wing_audit",
     "s1 = 40 * p4 + sp[i_r] + sp[j_r] + r_base * (sp[k1] + sp[k2])",
     "s1 = 30 * p4 + sp[i_r] + sp[j_r] + r_base * (sp[k1] + sp[k2])"),
    ("erdos158_prefix_witness_and_tree",
     "z_new = (a_mask | (1 << (j_pos - 1))) << (j_pos + 1)",
     "z_new = a_mask << (j_pos + 1)"),
    ("erdos158_prefix_witness_and_tree",
     "j_max = 1 + (k_cnt * k_cnt * cut_den) // cut_num",
     "j_max = (k_cnt * k_cnt * cut_den) // cut_num"),
    ("jc2_triangular_and_infinity",
     "f_mult = n_idx - 1",
     "f_mult = n_idx + 1"),
    ("jc2_triangular_and_infinity",
     "rad_val = 12 * (q_val + 1)",
     "rad_val = 6 * (q_val + 1)"),
    ("jc2_swar_macaulay_rank",
     "piv_2q = ((4 * q_val - 1) * lam + 3) % p_mod",
     "piv_2q = ((4 * q_val + 1) * lam + 3) % p_mod"),
    ("jc2_swar_macaulay_rank",
     "row += (p_mod - val) * tail",
     "row += val * tail"),
)


def audit_ast_and_mutations(src_path):
    raw = src_path.read_bytes()
    require(b"\r" not in raw, "CR/CRLF detected")
    require(not raw.startswith(b"\xef\xbb\xbf"), "BOM detected")
    require(all(b_ch < 128 for b_ch in raw), "non-ASCII byte detected")
    lines = raw.split(b"\n")
    require(all(len(ln) <= 240 for ln in lines), "line > 240 bytes detected")
    src = raw.decode("ascii")
    marker = "# === END " + "PRODUCTION CORE ==="
    require(src.count(marker) == 1, "missing unique production core marker")
    core_src = src.split(marker, 1)[0]

    full_tree = ast.parse(src)
    for node in ast.walk(full_tree):
        require(not isinstance(node, ast.Div), "ast.Div banned")
        require(not isinstance(node, ast.Assert), "ast.Assert banned")
        require(not hasattr(ast, "Match") or not isinstance(node, getattr(ast, "Match")), "ast.Match banned")
        if isinstance(node, ast.Constant):
            require(type(node.value).__name__ != ("fl" + "oat"), "floating constant banned")
        if isinstance(node, ast.Name):
            require(node.id != ("fl" + "oat"), "floating call banned")
        if isinstance(node, ast.Attribute):
            require(node.attr != "bit_count", "int.bit_count banned for Py3.9")
        if isinstance(node, ast.BinOp):
            if isinstance(node.op, ast.Pow):
                if isinstance(node.right, ast.UnaryOp) and isinstance(node.right.op, ast.USub):
                    raise AuditError("negative exponent banned")
                if isinstance(node.right, ast.Constant) and isinstance(node.right.value, int) and node.right.value < 0:
                    raise AuditError("negative int exponent banned")

    core_tree = ast.parse(core_src)
    top_fns = [n_f for n_f in core_tree.body if isinstance(n_f, ast.FunctionDef)]
    walk_fns = [n_f for n_f in ast.walk(core_tree) if isinstance(n_f, ast.FunctionDef)]
    require(len(top_fns) == len(walk_fns), "nested function detected inside production core")
    banned_prefixes = ("verify", "test", "check", "audit", "require", "main")
    fn_spans = {}
    for fn in top_fns:
        require(not any(fn.name.startswith(pfx) for pfx in banned_prefixes),
                f"non-pure function name in production core: {fn.name}")
        fn_spans[fn.name] = (fn.lineno, fn.end_lineno)

    per_fn_counts = {fn_name: 0 for fn_name in fn_spans}
    core_lines = core_src.splitlines()
    kills = 0
    for fn_name, old_s, new_s in MUTATION_SPECS:
        require(fn_name in fn_spans, f"unknown production function {fn_name}")
        require(old_s != new_s, "trivial identical mutation")
        require(core_src.count(old_s) == 1, f"non-unique anchor: {old_s}")
        hit_lines = [idx_l + 1 for idx_l, ln_s in enumerate(core_lines) if old_s in ln_s]
        require(len(hit_lines) == 1, f"multi-line or missing anchor: {old_s}")
        lo_l, hi_l = fn_spans[fn_name]
        require(lo_l <= hit_lines[0] <= hi_l, f"anchor outside {fn_name}: line {hit_lines[0]} not in {(lo_l, hi_l)}")
        per_fn_counts[fn_name] += 1

        mut_src = core_src.replace(old_s, new_s, 1)
        mut_ns = {}
        exec(compile(mut_src, "<production_mutant>", "exec"), mut_ns)
        killed = False
        try:
            exercise_suite(mut_ns, False)
        except AuditError:
            killed = True
        require(killed, f"mutant survived in {fn_name}: {old_s} -> {new_s}")
        kills += 1

    for fn_name, cnt_m in per_fn_counts.items():
        require(cnt_m >= 2, f"production function {fn_name} has < 2 mutations ({cnt_m})")
    return len(fn_spans), kills


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    self_path = pathlib.Path(__file__).resolve()
    prod_ns = {name: obj for name, obj in globals().items()}
    exercise_suite(prod_ns, True)
    n_funcs, n_kills = audit_ast_and_mutations(self_path)
    digest = hashlib.sha256(self_path.read_bytes()).hexdigest()
    summary = {
        "viz_r4578_burnside_r5_r8": [VIZING_EXPECTED[5][1], VIZING_EXPECTED[6][1],
                                VIZING_EXPECTED[7][1], VIZING_EXPECTED[8][1]],
        "e889_34028_sieve_1mod4": [9190904, 79789449657957],
        "e158_l622_p11_and_witnesses": [55, 6050, 3576, 622, 813],
        "jc2_q10_macaulay_certs": 18,
        "ast_div_float_assert": 0,
        "mutations_killed": n_kills,
        "production_functions": n_funcs,
        "status": "ALL_FOUR_TARGETS_VERIFIED",
        "verifier_sha256_prefix": digest[:16],
    }
    sys.stdout.write(json.dumps(summary, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
