#!/usr/bin/env python3
"""Clean-room zero-float Python 3.9 verifier for tutte15_lovasz360_audit.

Targets audited without sharing a single byte of author scripts:
- Target A: tutte_shore15_simple-open_problems_track-tutte-shore15-stage.md
- Target B: lovasz_360_noncayley_report.md
"""

import base64
from collections import deque
import hashlib
from itertools import combinations
from math import gcd
from pathlib import Path
import struct
import sys
import zlib

POPC = [bin(i).count("1") for i in range(1 << 16)]
SHAPES = {}

M10_HC_B64 = (
    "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"
)


def fail(msg):
    raise ValueError(msg)


def req(cond, msg):
    if not cond:
        raise ValueError(msg)


def get_shape(m):
    if m in SHAPES:
        return SHAPES[m]
    amp = 3 ** (m - 1)
    full = (1 << amp) - 1
    digs = []
    d = 1
    for _ in range(m - 1):
        a = (1 << d) - 1
        span = 3 * d
        while span < amp:
            a = a | (a << span) | (a << (2 * span))
            span *= 3
        c = a << (2 * d)
        digs.append((d, a, full ^ a, c, full ^ c))
        d *= 3
    SHAPES[m] = (full, digs)
    return SHAPES[m]


def is_strong_z3(adj, mask, n):
    verts = [i for i in range(n) if (mask >> i) & 1]
    m = len(verts)
    if m <= 1:
        return True
    full, digs = get_shape(m)
    pos = {v: idx for idx, v in enumerate(verts)}
    p = 1
    for idx_i, i in enumerate(verts):
        row = adj[i] & mask & ((1 << i) - 1)
        while row:
            lsb = row & -row
            j = lsb.bit_length() - 1
            row ^= lsb
            dj, _, _, cj, cnj = digs[pos[j]]
            q = ((p & cnj) << dj) | ((p & cj) >> (2 * dj))
            if idx_i < m - 1:
                di, ai, ani, _, _ = digs[idx_i]
                q = ((q & ani) >> di) | ((q & ai) << (2 * di))
            p |= q
            if p == full:
                return True
    return p == full


def decode_hex_graph(hstr, n):
    val = int(hstr, 16)
    adj = [0] * n
    edges = []
    for v in range(n):
        base = v * (v - 1) // 2
        for u in range(v):
            if (val >> (base + u)) & 1:
                adj[u] |= 1 << v
                adj[v] |= 1 << u
                edges.append((u, v))
    return adj, edges


def shore_min_cut(adj, n):
    ports = [5 - POPC[adj[v]] for v in range(n)]
    req(sum(ports) == 5, "total ports must equal 5")
    for pv in ports:
        req(0 <= pv <= 2, "each port multiplicity must be in 0..2")
    e_sub = [0] * (1 << n)
    p_sub = [0] * (1 << n)
    best = 99
    full_mask = (1 << n) - 1
    for mask in range(1, 1 << n):
        lsb = mask & -mask
        v0 = lsb.bit_length() - 1
        prev = mask ^ lsb
        e_sub[mask] = e_sub[prev] + POPC[adj[v0] & prev]
        p_sub[mask] = p_sub[prev] + ports[v0]
        cut_no_z = 5 * POPC[mask] - 2 * e_sub[mask]
        if cut_no_z < best:
            best = cut_no_z
        if mask != full_mask:
            cut_with_z = cut_no_z + 5 - 2 * p_sub[mask]
            if cut_with_z < best:
                best = cut_with_z
    return best


def verify_target_a_sec1(fast):
    exc_hex = "13c12d24b06929586111228c00"
    adj, edges = decode_hex_graph(exc_hex, 15)
    req(len(edges) == 35, "exception shore must have 35 edges")
    ports = [5 - POPC[adj[v]] for v in range(15)]
    def_verts = [v for v in range(15) if ports[v] == 1]
    out_verts = [v for v in range(15) if ports[v] == 0]
    req(len(def_verts) == 5 and len(out_verts) == 10, "11111 port split")
    for u in def_verts:
        req((adj[u] & sum(1 << w for w in def_verts)) == 0, "def independent")
    pair_map = {}
    for w in out_verts:
        nbrs = tuple(sorted(u for u in def_verts if (adj[w] >> u) & 1))
        req(len(nbrs) == 2 and nbrs not in pair_map, "unique K5 edge label")
        pair_map[nbrs] = w
    for p1, w1 in pair_map.items():
        for p2, w2 in pair_map.items():
            if w1 < w2:
                disj = (p1[0] not in p2) and (p1[1] not in p2)
                has_e = ((adj[w1] >> w2) & 1) == 1
                req(disj == has_e, "Petersen disjointness adjacency mismatch")
    hist = [0] * 12
    for comb in combinations(range(15), 4):
        p_sum = ports[comb[0]] + ports[comb[1]] + ports[comb[2]] + ports[comb[3]]
        cmask = (1 << comb[0]) | (1 << comb[1]) | (1 << comb[2]) | (1 << comb[3])
        e_in = (
            POPC[adj[comb[0]] & cmask]
            + POPC[adj[comb[1]] & cmask]
            + POPC[adj[comb[2]] & cmask]
            + POPC[adj[comb[3]] & cmask]
        ) // 2
        score = p_sum + e_in
        hist[score] += 1
    req(hist[:6] == [5, 100, 225, 350, 475, 210], "1365 4-subset histogram")
    req(sum(hist[6:]) == 0, "exception must have 0 dense 4-subsets")

    flip_masks = [1108347865, 1109067594, 1108344986, 1108377341, 1111490647]
    seen_min = set()
    for fmask in flip_masks:
        bal = [0] * 15
        for edge_idx, (u, v) in enumerate(edges):
            flip = (fmask >> edge_idx) & 1
            if flip == 0:
                bal[u] += 1
                bal[v] -= 1
            else:
                bal[v] += 1
                bal[u] -= 1
        matched_t = []
        for t in def_verts:
            for sgn in (1, -1):
                ok = True
                for v in range(15):
                    ext = 0
                    if ports[v] == 1:
                        ext = -sgn if v == t else sgn
                    if (bal[v] + ext) % 3 != 0:
                        ok = False
                        break
                if ok:
                    matched_t.append(t)
        req(len(matched_t) == 1, "flip mask must realize unique minority port")
        seen_min.add(matched_t[0])
    req(len(seen_min) == 5, "5 flip masks must cover all 5 minority ports")

    req(shore_min_cut(adj, 15) == 5, "exception min-cut != 5")
    req(is_strong_z3(adj, (1 << 15) - 1, 15), "exception not strong Z3")

    extra = [
        ("119fc00c0fa06800008f867301", [3, 3, 4] + [5] * 12),
        ("215fc0140fa00055010f8a7021", [3, 4, 4, 4] + [5] * 11),
        ("40dfc0240c01ec16020f920321", [4, 4, 4, 4, 4] + [5] * 10),
    ]
    for hcode, exp_deg in extra[: (1 if fast else 3)]:
        eadj, eedges = decode_hex_graph(hcode, 15)
        req(len(eedges) == 35, "extra shore must have 35 edges")
        req(sorted(POPC[x] for x in eadj) == exp_deg, "extra degree mismatch")
        req(shore_min_cut(eadj, 15) == 5, "extra shore min-cut != 5")
        if not fast:
            req(is_strong_z3(eadj, (1 << 15) - 1, 15), "extra shore not Z3")


def eg_ok(seq):
    d = sorted(seq, reverse=True)
    if (not d) or d[-1] < 0 or (sum(d) & 1):
        return False
    n = len(d)
    s = 0
    for k in range(1, n + 1):
        s += d[k - 1]
        rhs = k * (k - 1)
        for i in range(k, n):
            rhs += d[i] if d[i] < k else k
        if s > rhs:
            return False
    return True


def build_backward_layers(targets_by_n, max_n):
    layers = {n: set(targets_by_n.get(n, ())) for n in range(1, max_n + 1)}
    for n in range(max_n, 1, -1):
        prev = layers[n - 1]
        for s in layers[n]:
            k = s[0]
            rem = s[1:]
            counts = {}
            for x in rem:
                counts[x] = counts.get(x, 0) + 1
            vals = sorted(counts)

            def rec(idx, need, dec):
                if need == 0:
                    cand = []
                    for v in vals:
                        tk = dec.get(v, 0)
                        cand.extend([v - 1] * tk)
                        cand.extend([v] * (counts[v] - tk))
                    cand.sort()
                    if cand[0] >= 0 and eg_ok(cand):
                        prev.add(tuple(cand))
                    return
                if idx == len(vals):
                    return
                v = vals[idx]
                mx = need if need < counts[v] else counts[v]
                for tk in range(mx + 1):
                    dec[v] = tk
                    rec(idx + 1, need - tk, dec)
                dec[v] = 0

            rec(0, k, {})
    return layers


def canon_code(adj, n, col, k):
    while True:
        keys = []
        for i in range(n):
            h = 0
            x = adj[i]
            while x:
                lsb = x & -x
                j = lsb.bit_length() - 1
                x ^= lsb
                h += 1 << (4 * col[j])
            keys.append(((col[i] << 48) | h, i))
        keys.sort()
        new_col = [0] * n
        t = 0
        prev_k = keys[0][0]
        for kv, idx in keys:
            if kv != prev_k:
                t += 1
                prev_k = kv
            new_col[idx] = t
        t += 1
        col = new_col
        if t == k:
            break
        k = t
    ord_v = [idx for _, idx in keys]
    cg = -1
    best_sz = n + 1
    l = 0
    while l < n:
        c0 = col[ord_v[l]]
        h = l + 1
        while h < n and col[ord_v[h]] == c0:
            h += 1
        if h - l < best_sz:
            u = ord_v[l]
            for j in range(l + 1, h):
                v = ord_v[j]
                if (adj[u] ^ adj[v]) & ~((1 << u) | (1 << v)):
                    cg = c0
                    best_sz = h - l
                    break
        l = h
    if cg < 0:
        code = 0
        for i in range(n):
            ui = ord_v[i]
            base = i * (i - 1) // 2
            row = adj[ui]
            for j in range(i):
                if (row >> ord_v[j]) & 1:
                    code |= 1 << (base + j)
        return code
    ans = None
    for i in range(n):
        if col[i] == cg:
            cc = list(col)
            cc[i] = k
            cand = canon_code(adj, n, cc, k + 1)
            if ans is None or cand < ans:
                ans = cand
    return ans


def run_coreless_census(layers_map, targets_map, max_n, max_deg):
    graphs = [[0]]
    rows = []
    for n in range(1, max_n):
        out = {}
        cnd = 0
        chk = 0
        tgt = 0
        next_seqs = layers_map[n + 1]
        tgt_seqs = targets_map.get(n + 1, set())
        for adj in graphs:
            degs = [POPC[x] for x in adj]
            e = [0] * (1 << n)
            cand_i = []
            for mask in range(1, 1 << n):
                lsb = mask & -mask
                v0 = lsb.bit_length() - 1
                e[mask] = e[mask ^ lsb] + POPC[adj[v0] & mask]
                pi = POPC[mask]
                if pi < 4 or 2 * pi - e[mask] > max_deg:
                    continue
                two = 0
                bad = False
                m2 = mask
                while m2:
                    l2 = m2 & -m2
                    i2 = l2.bit_length() - 1
                    m2 ^= l2
                    deg_in = POPC[adj[i2] & mask]
                    if deg_in < 2:
                        bad = True
                        break
                    if deg_in == 2:
                        two |= 1 << i2
                if (not bad) and POPC[two] <= max_deg:
                    req_b = 2 * pi - e[mask]
                    if req_b < 3:
                        req_b = 3
                    cand_i.append((pi, mask, two, req_b))
            cand_i.sort()
            buckets = {}
            for idx_v, dv in enumerate(degs):
                buckets.setdefault(dv, []).append(idx_v)
            b_vals = sorted(buckets)

            def gen_b(b_idx, cur_b, cur_k):
                nonlocal cnd, chk
                if cur_k > max_deg:
                    return
                if b_idx == len(b_vals):
                    dd = [degs[i] + ((cur_b >> i) & 1) for i in range(n)]
                    for x in dd:
                        if x < cur_k or x > max_deg:
                            return
                    dd.append(cur_k)
                    dd_t = tuple(sorted(dd))
                    if dd_t not in next_seqs:
                        return
                    cnd += 1
                    v_adj = list(adj) + [cur_b]
                    mb = cur_b
                    while mb:
                        lb = mb & -mb
                        ib = lb.bit_length() - 1
                        mb ^= lb
                        v_adj[ib] |= 1 << n
                    if cur_k >= 3:
                        for _, imask, two, req_b in cand_i:
                            if (two & cur_b) == two and POPC[imask & cur_b] >= req_b:
                                if is_strong_z3(v_adj, imask | (1 << n), n + 1):
                                    return
                    chk += 1
                    uniq = sorted(set(dd))
                    cmap = {val: idx for idx, val in enumerate(uniq)}
                    col = [cmap[x] for x in dd]
                    code = canon_code(v_adj, n + 1, col, len(uniq))
                    if code not in out:
                        out[code] = (v_adj, dd_t)
                    return
                dv = b_vals[b_idx]
                verts = buckets[dv]
                cnt_v = len(verts)
                rem_k = max_deg - cur_k
                mx_tk = cnt_v if cnt_v < rem_k else rem_k
                for tk in range(mx_tk + 1):
                    if tk > 0 and dv + 1 > max_deg:
                        continue
                    for chosen in combinations(verts, tk):
                        nb = cur_b
                        for u in chosen:
                            nb |= 1 << u
                        gen_b(b_idx + 1, nb, cur_k + tk)

            gen_b(0, 0, 0)
        for _, (_, dd_t) in out.items():
            if dd_t in tgt_seqs:
                tgt += 1
        rows.append((n + 1, cnd, chk, len(out), tgt))
        graphs = [v_adj for v_adj, _ in out.values()]
    return rows


def verify_target_a_sec2_sec3(fast):
    for m in (2, 3, 4):
        km = [(1 << m) - 1 - (1 << i) for i in range(m)]
        req(not is_strong_z3(km, (1 << m) - 1, m), "K_m<=4 cannot be strong Z3")

    shore_targets = {
        15: {
            (3, 3, 4) + (5,) * 12,
            (3, 4, 4, 4) + (5,) * 11,
            (4, 4, 4, 4, 4) + (5,) * 10,
        }
    }
    slayers = build_backward_layers(shore_targets, 15)
    exp_sizes = [1, 1, 2, 5, 17, 56, 105, 136, 131, 121, 90, 61, 30, 11, 3]
    req([len(slayers[i]) for i in range(1, 16)] == exp_sizes, "shore layer sizes")
    lines = []
    for n in range(1, 16):
        s_sorted = sorted("".join(str(x) for x in seq) for seq in slayers[n])
        lines.append(str(n) + " " + str(len(s_sorted)) + " " + " ".join(s_sorted))
    layers_blob = ("\n".join(lines) + "\n").encode("utf-8")
    exp_lhash = "b6f59e6fcf767d143d53719fba2224488c9a624f4fc4901b19bcdfa4af117a32"
    req(hashlib.sha256(layers_blob).hexdigest() == exp_lhash, "layers sha256")

    exp_s2 = [
        (2, 1, 1, 1, 0),
        (3, 3, 3, 2, 0),
        (4, 10, 10, 5, 0),
        (5, 46, 39, 16, 0),
        (6, 168, 157, 66, 0),
        (7, 1024, 881, 318, 0),
    ]
    cap_s2 = 6 if fast else 7
    got_s2 = run_coreless_census(slayers, shore_targets, cap_s2, 5)
    req(got_s2 == exp_s2[: cap_s2 - 1], "Sec 2 forward coreless table mismatch")

    q_targets = {}
    for q in range(2, 12):
        tset = set()
        max_over5 = (15 - q) // 4

        def gen_q(pos, prev_d, cur, def_sum, over5):
            if pos == q:
                if (sum(cur) & 1) == 0 and eg_ok(cur):
                    tset.add(tuple(cur))
                return
            for d in range(prev_d, q):
                nd = def_sum + (5 - d if d < 5 else 0)
                no = over5 + (1 if d > 5 else 0)
                if nd <= 5 and no <= max_over5:
                    cur.append(d)
                    gen_q(pos + 1, d, cur, nd, no)
                    cur.pop()

        gen_q(0, 3, [], 0, 0)
        q_targets[q] = tset

    exp_q_tcounts = [0, 0, 0, 1, 4, 18, 18, 24, 30, 36]
    req([len(q_targets[q]) for q in range(2, 12)] == exp_q_tcounts, "quotient spectra")
    qlayers = build_backward_layers(q_targets, 11)
    exp_s3 = [
        (2, 1, 1, 1, 0),
        (3, 3, 3, 2, 0),
        (4, 8, 8, 4, 0),
        (5, 36, 29, 10, 0),
        (6, 97, 86, 35, 0),
        (7, 579, 407, 133, 0),
        (8, 2259, 1104, 406, 0),
        (9, 6390, 391, 113, 0),
        (10, 448, 9, 5, 0),
        (11, 5, 0, 0, 0),
    ]
    cap_s3 = 7 if fast else 11
    got_s3 = run_coreless_census(qlayers, q_targets, cap_s3, 10)
    req(got_s3 == exp_s3[: cap_s3 - 1], "Sec 3 quotient coreless table mismatch")


def cycle_round_to_3flow(n_verts, dir_edges):
    m = len(dir_edges)
    y = [1] * m
    while True:
        frac_adj = [[] for _ in range(n_verts)]
        for eid, (u, v) in enumerate(dir_edges):
            if y[eid] not in (0, 3):
                frac_adj[u].append((v, eid, 1))
                frac_adj[v].append((u, eid, -1))
        start = -1
        for v in range(n_verts):
            if frac_adj[v]:
                req(len(frac_adj[v]) >= 2, "fractional subgraph has degree-1 vertex")
                if start < 0:
                    start = v
        if start < 0:
            break
        state = [0] * n_verts
        parent = [(-1, -1, 0)] * n_verts
        cyc_edges = None

        def dfs_cyc(cur, prev_e):
            nonlocal cyc_edges
            state[cur] = 1
            for nxt, eid, sgn in frac_adj[cur]:
                if eid == prev_e or cyc_edges is not None:
                    continue
                if state[nxt] == 1:
                    path = [(eid, sgn)]
                    x = cur
                    while x != nxt:
                        px, pe, ps = parent[x]
                        path.append((pe, ps))
                        x = px
                    cyc_edges = path
                    return
                if state[nxt] == 0:
                    parent[nxt] = (cur, eid, sgn)
                    dfs_cyc(nxt, eid)
            state[cur] = 2

        dfs_cyc(start, -1)
        req(cyc_edges is not None, "fractional subgraph must contain a cycle")
        step = 3
        for eid, sgn in cyc_edges:
            room = (3 - y[eid]) if sgn == 1 else y[eid]
            if room < step:
                step = room
        req(step > 0, "cycle step must be positive")
        for eid, sgn in cyc_edges:
            y[eid] += step * sgn
    net = [0] * n_verts
    for eid, (u, v) in enumerate(dir_edges):
        req(y[eid] in (0, 3), "unrounded edge left")
        y_val = y[eid]
        flow_val = 1 - y_val
        req(flow_val in (1, -2), "flow value not in {+1, -2}")
        net[u] += flow_val
        net[v] -= flow_val
    req(all(x == 0 for x in net), "Kirchhoff integer 3-flow conservation failed")


def bip_perfect_matching(m, adj_u, banned_u, banned_v):
    match_v = [-1] * m
    for u in range(m):
        if u in banned_u:
            continue
        seen = set()

        def aug(cur_u):
            for v in adj_u[cur_u]:
                if v in banned_v or v in seen:
                    continue
                seen.add(v)
                if match_v[v] < 0 or aug(match_v[v]):
                    match_v[v] = cur_u
                    return True
            return False

        req(aug(u), "Hall perfect matching augmentation failed")
    return {match_v[v]: v for v in range(m) if v not in banned_v}


def verify_target_a_sec4(fast):
    m = 8
    adj_u = [[(i + c) % m for c in range(5)] for i in range(m)]
    rem_adj = [list(row) for row in adj_u]
    matchings = []
    for _ in range(5):
        pm = bip_perfect_matching(m, rem_adj, set(), set())
        matchings.append(pm)
        for u, v in pm.items():
            rem_adj[u].remove(v)
    root_v = m - 1
    root_ports_u = [u for u in range(m) if root_v in adj_u[u]]
    req(len(root_ports_u) == 5, "root z must have degree 5")

    perms = [(0, 1, 2, 3, 4), (4, 3, 2, 1, 0), (1, 3, 0, 4, 2)]
    for perm in perms[: (1 if fast else 3)]:
        t_u_left = root_ports_u[0]
        t_u_right = root_ports_u[perm[0]]
        m_idx_l = [idx for idx, pm in enumerate(matchings) if pm[t_u_left] == root_v][0]
        m_idx_r = [idx for idx, pm in enumerate(matchings) if pm[t_u_right] == root_v][0]
        dir_edges = []
        for idx, pm in enumerate(matchings):
            for u, v in pm.items():
                if v == root_v:
                    continue
                if idx == m_idx_l:
                    dir_edges.append((8 + v, u))
                else:
                    dir_edges.append((u, 8 + v))
        for idx, pm in enumerate(matchings):
            for u, v in pm.items():
                if v == root_v:
                    continue
                if idx == m_idx_r:
                    dir_edges.append((15 + u, 23 + v))
                else:
                    dir_edges.append((23 + v, 15 + u))
        for p_i in range(5):
            ul = root_ports_u[p_i]
            ur = 15 + root_ports_u[perm[p_i]]
            if p_i == 0:
                dir_edges.append((ur, ul))
            else:
                dir_edges.append((ul, ur))
        req(len(dir_edges) == 75, "glued 30-vertex 5-regular graph must have 75 edges")
        cycle_round_to_3flow(30, dir_edges)

    u1, v1 = 0, 0
    u2, v2 = 1, 2
    sw_adj = [0] * 16
    for u in range(m):
        for v in adj_u[u]:
            if (u == u1 and v == v1) or (u == u2 and v == v2):
                continue
            sw_adj[u] |= 1 << (m + v)
            sw_adj[m + v] |= 1 << u
    sw_adj[u1] |= 1 << u2
    sw_adj[u2] |= 1 << u1
    sw_adj[m + v1] |= 1 << (m + v2)
    sw_adj[m + v2] |= 1 << (m + v1)

    color = [-1] * 16
    color[0] = 0
    q = deque([0])
    is_bip = True
    while q:
        x = q.popleft()
        for y in range(16):
            if (sw_adj[x] >> y) & 1:
                if color[y] < 0:
                    color[y] = 1 - color[x]
                    q.append(y)
                elif color[y] == color[x]:
                    is_bip = False
    req(not is_bip, "2-switched B_8 shore must be non-bipartite")

    shore15 = [sw_adj[i] & ((1 << 15) - 1) for i in range(15)]
    req(shore_min_cut(shore15, 15) == 5, "2-switched B_8 min-cut != 5")

    for t_u in root_ports_u:
        if t_u != u1:
            gu, gv, hu, hv = u1, v1, u2, v2
        else:
            gu, gv, hu, hv = u2, v2, u1, v1
        u3 = -1
        for cand_u in range(m):
            if hv in adj_u[cand_u] and cand_u not in (hu, t_u, gu):
                u3 = cand_u
                break
        req(u3 >= 0, "failed to find 3rd independent edge")
        ext_pm = bip_perfect_matching(m, adj_u, {t_u, gu, u3}, {root_v, gv, hv})
        ext_pm[t_u] = root_v
        ext_pm[gu] = gv
        ext_pm[u3] = hv
        sw_dir = []
        for u in range(m):
            for v in adj_u[u]:
                if (u == u1 and v == v1) or (u == u2 and v == v2):
                    continue
                if ext_pm[u] == v:
                    sw_dir.append((m + v, u))
                else:
                    sw_dir.append((u, m + v))
        if (gu, gv) == (u1, v1):
            sw_dir.append((u2, u1))
            sw_dir.append((m + v1, m + v2))
        else:
            sw_dir.append((u1, u2))
            sw_dir.append((m + v2, m + v1))
        bal = [0] * 16
        for a, b in sw_dir:
            bal[a] += 1
            bal[b] -= 1
        req(all((x % 3) == 0 for x in bal), "2-switch mod-3 conservation failed")

    rad = 2 if fast else 3
    ball = [()]
    cur_layer = [()]
    for _ in range(rad):
        nxt_layer = []
        for w in cur_layer:
            for letter in range(5):
                if (not w) or w[-1] != letter:
                    nw = w + (letter,)
                    ball.append(nw)
                    nxt_layer.append(nw)
        cur_layer = nxt_layer
    w_to_id = {w: idx for idx, w in enumerate(ball)}
    perms_t = []
    for letter in range(5):
        perm = [0] * len(ball)
        for idx, w in enumerate(ball):
            if w and w[-1] == letter:
                nw = w[:-1]
            elif len(w) < rad:
                nw = w + (letter,)
            else:
                nw = w
            perm[idx] = w_to_id[nw]
        for idx in range(len(ball)):
            req(perm[perm[idx]] == idx, "Schreier-ball generator not an involution")
        perms_t.append(perm)
    for idx in range(1, len(ball)):
        w = ball[idx]
        pos = 0
        for letter in w:
            pos = perms_t[letter][pos]
        req(pos == idx and pos != 0, "short reduced word fixed origin in ball")


def strand_criterion(m, a, b, x, y):
    if a % m == 0 or b % m == 0:
        return False
    if gcd(m, a) != 1 or gcd(m, b) != 1:
        return False  # non-coprime obstruction
    match_r = {x: x}
    match_b = {y: y}
    for k in range(1, m, 2):
        u1 = (x + k * a) % m
        u2 = (x + (k + 1) * a) % m
        match_r[u1] = u2
        match_r[u2] = u1
        v1 = (y + k * b) % m
        v2 = (y + (k + 1) * b) % m
        match_b[v1] = v2
        match_b[v2] = v1
    cur = x
    seen = {cur}
    for step in range(m - 1):
        if (step & 1) == 0:
            cur = match_b[cur]
        else:
            cur = match_r[cur]
        if cur in seen:
            return False
        seen.add(cur)
    return cur == y and len(seen) == m


def brute_strand_hp(m, a, b, x, y):
    top_nbrs = [set() for _ in range(m)]
    bot_nbrs = [set() for _ in range(m)]
    for i in range(m):
        if a % m != 0:
            top_nbrs[i].add((i + a) % m)
            top_nbrs[i].add((i - a) % m)
        if b % m != 0:
            bot_nbrs[i].add((i + b) % m)
            bot_nbrs[i].add((i - b) % m)

    def dfs(cur, at_bottom, vis_mask, count):
        if count == m:
            return at_bottom and cur == y
        nbrs = bot_nbrs[cur] if at_bottom else top_nbrs[cur]
        for nxt in nbrs:
            if not ((vis_mask >> nxt) & 1):
                if dfs(nxt, not at_bottom, vis_mask | (1 << nxt), count + 1):
                    return True
        return False

    return dfs(x, True, 1 << x, 1)


def verify_target_b_sec1_2_3_5(fast):
    m_list = (3, 5, 9) if fast else (3, 5, 7, 9)
    for m in m_list:
        half = (m - 1) // 2
        for a in range(half + 1):
            for b in range(half + 1):
                for y in range(m):
                    c_ok = strand_criterion(m, a, b, 0, y)
                    b_ok = brute_strand_hp(m, a, b, 0, y)
                    req(c_ok == b_ok, "Sec 1 strand criterion vs DFS mismatch")

    gp_table = [
        (25, 7, 12),
        (65, 8, 0),
        (65, 18, 0),
        (85, 13, 24),
        (85, 38, 0),
        (125, 57, 0),
        (145, 12, 0),
        (145, 17, 32),
        (169, 70, 0),
    ]
    for n, k, exp_cnt in gp_table:
        got = sum(1 for y in range(n) if strand_criterion(n, 1, k, 0, y))
        req(got == exp_cnt, "Sec 1 GP feasible y count mismatch")

    tot_endpoints = sum((2 * t) * (2 * t) + 1 for t in range(1, 13))
    req(tot_endpoints == 2612, "normalized endpoint sum 2612 mismatch")
    max_t = 4 if fast else 8
    for t in range(1, max_t + 1):
        b = 2 * t
        n = b * b + 1
        inv2 = (n + 1) // 2
        w_len = t * (b - 1)
        out_starts = set(range(1, n, 2))
        s_vals = []
        for y in range(n):
            in_edges = set()
            for k in range(1, n, 2):
                u = (y + k * b) % n
                v = (y + (k + 1) * b) % n
                in_edges.add((u, v) if u < v else (v, u))
            direct_cnt = 0
            for z in range(n):
                if (z in out_starts) and (((z + b) % n) in out_starts):
                    z1 = (z + 1) % n
                    zb = (z + b) % n
                    z1b = (z + 1 + b) % n
                    e1 = (z, zb) if z < zb else (zb, z)
                    e2 = (z1, z1b) if z1 < z1b else (z1b, z1)
                    if (e1 in in_edges) and (e2 in in_edges):
                        direct_cnt += 1
            d_val = ((y + b - 2) * inv2) % n
            lat_cnt = 0
            for s in range(w_len):
                j_val = (d_val + b * s) % n
                if j_val < w_len:
                    lat_cnt += 1
            req(direct_cnt == lat_cnt, "Sec 2 direct 8-cycle vs lattice mismatch")
            s_vals.append(direct_cnt)
        req(min(s_vals) == (t - 1) * (t - 1), "Sec 2 min S(y) != (t-1)^2")
        req(s_vals[b - 1] == (t - 1) * (t - 1), "Sec 2 S(b-1) != (t-1)^2")
        req(max(s_vals) == t * t, "Sec 2 max S(y) != t^2")
        req(s_vals[0] == t * t, "Sec 2 S(0) != t^2")

    for t in range(2, 13):
        b = 2 * t
        n = b * b + 1
        req((t - 1) * (2 * b + 3) < n <= t * (2 * b + 3), "Sec 3 rounding bracket")
        for eps in (0, 1):
            for delta in (0, 1):
                out_corners = [
                    eps + delta * b,
                    eps + 1 + delta * b,
                    eps + (delta + 1) * b,
                    eps + 1 + (delta + 1) * b,
                ]
                for oc in out_corners:
                    req(0 <= oc <= 2 * b + 2, "outer corner outside [0, 2b+2]")
                in_corners_j = [
                    delta - eps * b,
                    delta + 1 - eps * b,
                    delta - (eps + 1) * b,
                    delta + 1 - (eps + 1) * b,
                ]
                for j_idx in in_corners_j:
                    req(-2 * b <= j_idx <= 2, "inner corner outside [-2b, 2]")

    for j in range(5):
        b = 68 + 250 * j
        n = b * b + 1
        req(n % 125 == 0 and (2 * n) % 250 == 0 and b % 5 == 3, "68+250j congruence")

    def check_gp_omitted_set(n, b, omit_set):
        d_sz = len(omit_set)
        if d_sz == 0 or (d_sz & 1) == 0:
            return False
        adj = [set() for _ in range(2 * n)]
        for i in range(n):
            if i not in omit_set:
                adj[i].add(n + i)
                adj[n + i].add(i)
        for step, offset in ((1, 0), (b, n)):
            cyc_d = [pos for pos in range(n) if ((pos * step) % n) in omit_set]
            for idx_p in range(len(cyc_d)):
                p1 = cyc_d[idx_p]
                p2 = cyc_d[(idx_p + 1) % len(cyc_d)]
                gap = (p2 - p1) % n
                if gap == 0:
                    gap = n
                if (gap & 1) == 0:
                    return False
                for off in range(0, gap, 2):
                    u = offset + (((p1 + off) * step) % n)
                    v = offset + (((p1 + off + 1) * step) % n)
                    adj[u].add(v)
                    adj[v].add(u)
        if any(len(row) != 2 for row in adj):
            return False
        vis = set([0])
        cur = 0
        while True:
            nxt_list = [w for w in adj[cur] if w not in vis]
            if not nxt_list:
                break
            cur = nxt_list[0]
            vis.add(cur)
        return len(vis) == 2 * n and (0 in adj[cur])

    req(not check_gp_omitted_set(17, 4, {0}), "GP(17,4) d=1 cannot give HC")
    req(check_gp_omitted_set(17, 4, {0, 3, 6}), "GP(17,4) {0,3,6} must give HC")
    d3_comp = 0
    d3_ok = 0
    for g1 in range(1, 17, 2):
        for g2 in range(1, 17 - g1, 2):
            g3 = 17 - g1 - g2
            if g3 > 0 and (g3 & 1):
                d3_comp += 1
                if check_gp_omitted_set(17, 4, {0, g1, g1 + g2}):
                    d3_ok += 1
    req(d3_comp == 36 and d3_ok == 6, "GP(17,4) d=3 exhaustive count mismatch")
    req(check_gp_omitted_set(37, 6, {0, 1, 2, 7, 8, 17, 22}), "GP(37,6) D witness")
    if not fast:
        d3_37 = 0
        for g1 in range(1, 37, 2):
            for g2 in range(1, 37 - g1, 2):
                g3 = 37 - g1 - g2
                if g3 > 0 and (g3 & 1):
                    d3_37 += 1
                    req(not check_gp_omitted_set(37, 6, {0, g1, g1 + g2}), "GP(37,6) d=3")
        req(d3_37 == 171, "GP(37,6) d=3 composition count != 171")

    gp23 = []
    for n in range(15, 181):
        is_comp = any(n % d == 0 for d in range(2, n))
        if is_comp:
            for k in range(2, (n + 1) // 2):
                if 2 * k < n and (k * k + 1) % n == 0:
                    gp23.append((n, k))
    req(len(gp23) == 23, "Sec 5 composite GP parameter count != 23")

    p_adj = [set() for _ in range(10)]
    for i in range(5):
        p_adj[i].update(((i + 1) % 5, (i + 4) % 5, 5 + i))
        p_adj[5 + i].update((5 + ((i + 2) % 5), 5 + ((i + 3) % 5), i))

    def count_petersen_hp(cur, mask, length):
        if length == 10:
            return (1, 1 if (0 in p_adj[cur]) else 0)
        hp_tot = 0
        hc_tot = 0
        for nxt in p_adj[cur]:
            if not ((mask >> nxt) & 1):
                a_cnt, b_cnt = count_petersen_hp(nxt, mask | (1 << nxt), length + 1)
                hp_tot += a_cnt
                hc_tot += b_cnt
        return (hp_tot, hc_tot)

    req(count_petersen_hp(0, 1, 1) == (24, 0), "Petersen rooted HP/HC != (24, 0)")


def f9_add(x, y):
    return ((x % 3 + y % 3) % 3) + 3 * (((x // 3) + (y // 3)) % 3)


def f9_sub(x, y):
    return ((x % 3 - y % 3) % 3) + 3 * (((x // 3) - (y // 3)) % 3)


def f9_mul(x, y):
    ax, bx = x % 3, x // 3
    ay, by = y % 3, y // 3
    re = (ax * ay - bx * by) % 3
    im = (ax * by + bx * ay) % 3
    return re + 3 * im


def f9_frob(x):
    if x == 9:
        return 9
    ax, bx = x % 3, x // 3
    return ax + 3 * ((3 - bx) % 3)


F9_INV = [0] * 9
for _v in range(1, 9):
    for _w in range(1, 9):
        if f9_mul(_v, _w) == 1:
            F9_INV[_v] = _w


def perm_comp(f, g):
    return tuple(f[g[i]] for i in range(10))


def rooted_stab_ub(adj, n, root):
    col = [0 if i == root else 1 for i in range(n)]
    ub = 1
    while True:
        while True:
            sigs = []
            for v in range(n):
                nb_c = tuple(sorted(col[w] for w in adj[v]))
                sigs.append(((col[v], nb_c), v))
            sigs.sort()
            new_col = [0] * n
            cid = 0
            prev = sigs[0][0]
            for sv, v in sigs:
                if sv != prev:
                    cid += 1
                    prev = sv
                new_col[v] = cid
            if cid + 1 == len(set(col)):
                col = new_col
                break
            col = new_col
        classes = {}
        for v, c in enumerate(col):
            classes.setdefault(c, []).append(v)
        non_single = [vs for vs in classes.values() if len(vs) > 1]
        if not non_single:
            return ub
        non_single.sort(key=lambda vs: (len(vs), vs[0]))
        chosen_cls = non_single[0]
        ub *= len(chosen_cls)
        nxt_c = max(col) + 1
        col[chosen_cls[0]] = nxt_c


def verify_target_b_sec4(fast):
    F9_SQ = {f9_mul(z, z) for z in range(1, 9)}
    way_a = set()
    for a in range(9):
        for b in range(9):
            for c in range(9):
                for d in range(9):
                    nz = [x for x in (a, b, c, d) if x != 0]
                    if (not nz) or nz[0] != 1:
                        continue
                    det = f9_sub(f9_mul(a, d), f9_mul(b, c))
                    if det == 0:
                        continue
                    is_sq = det in F9_SQ
                    img = []
                    for x in range(10):
                        z = x if is_sq else f9_frob(x)
                        if z == 9:
                            if c == 0:
                                img.append(9)
                            else:
                                img.append(f9_mul(a, F9_INV[c]))
                        else:
                            num = f9_add(f9_mul(a, z), b)
                            den = f9_add(f9_mul(c, z), d)
                            if den == 0:
                                img.append(9)
                            else:
                                img.append(f9_mul(num, F9_INV[den]))
                    way_a.add(tuple(img))
    req(len(way_a) == 720, "Way A twisted projective M10 order != 720")

    gen_strs = ("0139268574", "0157693428", "0216873549", "1027684359")
    gens = [tuple(int(ch) for ch in s) for s in gen_strs]
    ident = tuple(range(10))
    way_b = {ident}
    q = deque([ident])
    while q:
        cur = q.popleft()
        for g in gens:
            for nxt in (perm_comp(g, cur), perm_comp(cur, g)):
                if nxt not in way_b:
                    way_b.add(nxt)
                    q.append(nxt)
    req(way_a == way_b, "Way A twisted projective M10 != Way B 4-gen closure")

    grp = sorted(way_b)
    invols = [p for p in grp if p != ident and perm_comp(p, p) == ident]
    req(len(invols) == 45, "MUT10 must have exactly 45 non-identity involutions")
    h_inv = invols[0]
    req(h_inv == (0, 1, 9, 4, 3, 8, 7, 6, 5, 2), "lex-min involution != 0194387652")

    reps_set = set()
    for g in grp:
        gh = perm_comp(g, h_inv)
        reps_set.add(g if g < gh else gh)
    reps = sorted(reps_set)
    req(len(reps) == 360 and reps[0] == ident, "coset count != 360")
    rep_id = {r: idx for idx, r in enumerate(reps)}

    def coset_of(g):
        gh = perm_comp(g, h_inv)
        return rep_id[g if g < gh else gh]

    for inv_p in invols:
        fixed_cnt = 0
        for cid, rep in enumerate(reps):
            if coset_of(perm_comp(inv_p, rep)) == cid:
                fixed_cnt += 1
        req(fixed_cnt == 8, "every M10 involution must fix 8 cosets")

    seeds = [
        (1, 4, 36),
        (1, 4, 38),
        (1, 80),
        (1, 81),
        (5, 36),
        (36, 42),
        (1, 4, 37),
        (1, 4, 84),
        (1, 4, 96),
        (1, 4, 104),
        (1, 4, 117),
        (1, 4, 121),
        (1, 4, 126),
        (1, 4, 198),
        (1, 4, 202),
    ]
    raw_bytes = zlib.decompress(base64.b64decode(M10_HC_B64.encode("ascii")))
    req(len(raw_bytes) == 15 * 360 * 2, "embedded M10 HC certificate byte size")

    walk_sigs = set()
    for idx, seed in enumerate(seeds):
        adj_sets = [set() for _ in range(360)]
        for s_idx in seed:
            rs = reps[s_idx]
            for g in grp:
                u = coset_of(g)
                v = coset_of(perm_comp(g, rs))
                req(u != v, "self-loop in M10 coset graph")
                adj_sets[u].add(v)
                adj_sets[v].add(u)
        adj = [sorted(s) for s in adj_sets]
        exp_deg = 4 if idx < 2 else 5
        req(all(len(row) == exp_deg for row in adj), "MUT10 coset degree mismatch")

        off = idx * 360 * 2
        cyc = [
            struct.unpack_from("<H", raw_bytes, off + 2 * k)[0]
            for k in range(360)
        ]
        req(len(set(cyc)) == 360 and min(cyc) == 0 and max(cyc) == 359, "HC perm")
        for k in range(360):
            u = cyc[k]
            v = cyc[(k + 1) % 360]
            req(v in adj_sets[u], "MUT10 Hamiltonian cycle uses non-edge")

        if (not fast) or (idx in (0, 2)):
            req(rooted_stab_ub(adj, 360, 0) == 2, "MUT10 full Aut stabilizer UB != 2")

        w_steps = 8 if fast else 12
        dp = [0] * 360
        dp[0] = 1
        sig = []
        for _ in range(w_steps):
            ndp = [0] * 360
            for u in range(360):
                val = dp[u]
                if val:
                    for v in adj[u]:
                        ndp[v] += val
            dp = ndp
            sig.append(dp[0])
        walk_sigs.add(tuple(sig))
    req(len(walk_sigs) == 15, "15 M10 coset graphs must be pairwise non-isomorphic")


def run_kernel_suite(fast=False):
    verify_target_a_sec1(fast)
    verify_target_a_sec2_sec3(fast)
    verify_target_a_sec4(fast)
    verify_target_b_sec1_2_3_5(fast)
    verify_target_b_sec4(fast)


# END_KERNEL_CORE

MUTATIONS = [
    (
        "NC_A01_petersen_4set_score",
        "score = p_sum + e_in",
        "score = p_sum + e_in + 1",
    ),
    (
        "NC_A02_colex_star_flip",
        "flip = (fmask >> edge_idx) & 1",
        "flip = (fmask >> (edge_idx + 1)) & 1",
    ),
    (
        "NC_A03_ternary_cyclic_shift",
        "q = ((p & cnj) << dj) | ((p & cj) >> (2 * dj))",
        "q = ((p & cnj) << dj) | ((p & cj) >> dj)",
    ),
    (
        "NC_A04_erdos_gallai_rhs",
        "rhs = k * (k - 1)",
        "rhs = k * (k - 2)",
    ),
    (
        "NC_A05_deg2_core_filter",
        "if (two & cur_b) == two and POPC[imask & cur_b] >= req_b:",
        "if (two & cur_b) != two and POPC[imask & cur_b] >= req_b:",
    ),
    (
        "NC_A06_wl_twin_mask",
        "if (adj[u] ^ adj[v]) & ~((1 << u) | (1 << v)):",
        "if (adj[u] ^ adj[v]) == 0:",
    ),
    (
        "NC_A07_quotient_over5_budget",
        "max_over5 = (15 - q) // 4",
        "max_over5 = (15 - q) // 2",
    ),
    (
        "NC_A08_cycle_rounding_flow",
        "flow_val = 1 - y_val",
        "flow_val = 1 + y_val",
    ),
    (
        "NC_A09_two_switch_samepart_dir",
        "sw_dir.append((u2, u1))",
        "sw_dir.append((u1, u2))",
    ),
    (
        "NC_A10_girth_ball_cancel",
        "if w and w[-1] == letter:",
        "if w and w[0] == letter:",
    ),
    (
        "NC_TB01_strand_alt_step",
        "cur = match_r[cur]",
        "cur = match_b[cur]",
    ),
    (
        "NC_TB02_strand_coprime_gate",
        "return False  # non-coprime obstruction",
        "return True  # non-coprime obstruction",
    ),
    (
        "NC_TB03_gp_square_lattice_2d",
        "d_val = ((y + b - 2) * inv2) % n",
        "d_val = ((y + b - 4) * inv2) % n",
    ),
    (
        "NC_TB04_gp_square_window_len",
        "w_len = t * (b - 1)",
        "w_len = t * b",
    ),
    (
        "NC_TB05_omitted_spoke_window",
        'req(-2 * b <= j_idx <= 2, "inner corner outside [-2b, 2]")',
        'req(-2 * b + 1 <= j_idx <= 2, "inner corner outside [-2b, 2]")',
    ),
    (
        "NC_TB06_gp17_odd_gap_parity",
        "if (gap & 1) == 0:",
        "if (gap & 1) == 1:",
    ),
    (
        "NC_TB07_m10_frobenius_twist",
        "z = x if is_sq else f9_frob(x)",
        "z = x",
    ),
    (
        "NC_TB08_m10_coset_composition",
        "v = coset_of(perm_comp(g, rs))",
        "v = coset_of(perm_comp(rs, g))",
    ),
    (
        "NC_TB09_m10_involution_fix",
        'req(fixed_cnt == 8, "every M10 involution must fix 8 cosets")',
        'req(fixed_cnt == 0, "every M10 involution must fix 8 cosets")',
    ),
    (
        "NC_TB10_m10_hc_closure",
        "v = cyc[(k + 1) % 360]",
        "v = cyc[(k + 2) % 360]",
    ),
]


def run_source_mutations():
    full_src = Path(__file__).read_text(encoding="utf-8")
    marker = "# END_" + "KERNEL_CORE"
    req(full_src.count(marker) == 1, "missing unique kernel core marker")
    core_src = full_src.split(marker)[0]
    req(len(MUTATIONS) >= 16, "fewer than 16 mutations configured")
    killed = 0
    for name, old_s, new_s in MUTATIONS:
        req(core_src.count(old_s) == 1, "non-unique mutation target: " + name)
        mut_src = core_src.replace(old_s, new_s, 1) + "\nrun_kernel_suite(fast=True)\n"
        code_obj = compile(mut_src, "<mutation:" + name + ">", "exec")
        ns = {"__name__": "__mut__", "__file__": __file__}
        caught = False
        try:
            exec(code_obj, ns)
        except ValueError:
            caught = True
        if not caught:
            fail("mutation survived negative control: " + name)
        killed += 1
    return killed


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    run_kernel_suite(fast=False)
    killed = run_source_mutations()
    print("tutte15_lovasz360_audit CLEAN-ROOM INDEPENDENT VERIFIER: ALL PASS")
    print(
        "TARGET_A_TUTTE_SHORE15: 4x3^14_Z3=PASS | LAYERS_SHA256=EXACT | "
        "S2(2..7)&S3(2..11)=EXACT | 3FLOW_ROUND&GIRTH_BALL=PASS"
    )
    print(
        "TARGET_B_LOVASZ_LOVASZ_360: M10_720_DUAL=EXACT | "
        "15x360_NONCAYLEY_AUT720_HC=PASS | GP_8CYC_2612&SPOKE_BOUNDS=PASS"
    )
    print("NEGATIVE_CONTROLS_KILLED: " + str(killed) + "/" + str(len(MUTATIONS)))


if __name__ == "__main__":
    main()
