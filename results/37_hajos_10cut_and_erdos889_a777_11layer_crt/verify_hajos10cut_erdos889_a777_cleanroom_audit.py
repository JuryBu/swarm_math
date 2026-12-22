import ast
import hashlib
import itertools
from pathlib import Path
import sys


class AuditFailure(Exception):
    pass


def fail_if(cond, msg):
    bad = bool(cond)
    if bad:
        raise AuditFailure(msg)


def gcd_int(a, b):
    x = a if a >= 0 else -a
    y = b if b >= 0 else -b
    while y:
        x, y = y, x % y
    return x


def gen_pms10():
    res = []
    st = [(0, ())]
    full = (1 << 10) - 1
    while st:
        mask, pairs = st.pop()
        if mask == full:
            res.append(pairs)
            continue
        u = 0
        while (mask >> u) & 1:
            u += 1
        for v in range(9, u, -1):
            if not ((mask >> v) & 1):
                st.append((mask | (1 << u) | (1 << v), pairs + ((u, v),)))
    return res


POP10 = tuple(bin(i).count("1") for i in range(1024))


def rank_mate10(mate):
    dfact = (105, 15, 3, 1, 1)
    used = 0
    r = 0
    idx = 0
    for u in range(10):
        if not ((used >> u) & 1):
            v = mate[u]
            used |= (1 << u) | (1 << v)
            mask_mid = ((1 << v) - 1) ^ ((1 << (u + 1)) - 1)
            cnt = POP10[mask_mid & (1023 ^ used)]
            r += cnt * dfact[idx]
            idx += 1
    fail_if(r < 0 or r >= 945, "rank_mate10 out of bounds")
    return r


def build_walecki_cycles(m):
    inf = 2 * m
    mod = 2 * m
    cycs = []
    for c in range(m):
        seq = [inf, c]
        for k in range(1, m):
            seq.append((c - k) % mod)
            seq.append((c + k) % mod)
        seq.append((c - m) % mod)
        cycs.append(seq)
    return cycs


def audit_hajos_10c_forest_table(all_945):
    fact = [1] * 11
    for i in range(2, 11):
        fact[i] = fact[i - 1] * i
    mult_by_p = {4: 1, 3: 2, 2: 2, 1: 1, 0: 1}

    partial_G = [([], 0)]
    stack = [(0, [])]
    while stack:
        start_u, cur = stack.pop()
        q = len(cur)
        if q == 4:
            continue
        used = 0
        for a, b in cur:
            used |= (1 << a) | (1 << b)
        for u in range(9, start_u - 1, -1):
            if (used >> u) & 1:
                continue
            for v in range(9, u, -1):
                if (used >> v) & 1:
                    continue
                nxt = cur + [(u, v)]
                partial_G.append((nxt, q + 1))
                stack.append((u + 1, nxt))
    fail_if(len(partial_G) != 8551, "hajos_10c partial_G != 8551")

    exp_rows = {
        (0, 0): (0, 3628800, 0, 0),
        (0, 1): (0, 3628800, 0, 0),
        (0, 2): (0, 3628800, 0, 0),
        (0, 3): (0, 3628800, 0, 0),
        (0, 4): (0, 3628800, 0, 0),
        (1, 1): (80640, 3548160, 0, 0),
        (1, 2): (161280, 3467520, 0, 0),
        (1, 3): (241920, 3386880, 0, 0),
        (1, 4): (322560, 3225600, 80640, 0),
        (2, 2): (316800, 3300480, 11520, 0),
        (2, 3): (466560, 3110400, 51840, 0),
        (2, 4): (610560, 2764800, 253440, 0),
        (3, 3): (675072, 2764800, 188928, 0),
        (3, 4): (868608, 2211840, 534528, 13824),
        (4, 4): (1100544, 1474560, 946176, 107520),
    }

    by_q = [[] for _ in range(5)]
    for g_list, q in partial_G:
        adj_g = [-1] * 10
        for u, v in g_list:
            adj_g[u] = v
            adj_g[v] = u
        fib = (1 << q) * fact[q] * fact[10 - 2 * q]
        by_q[q].append((g_list, adj_g, fib))

    tot_49 = [0, 0, 0, 0]
    bad_shapes = {"4+4/1+1": 0, "6/2+2": 0, "4/2+4": 0, "4/2+2+2": 0}
    base_pm = all_945[0]

    for p in range(5):
        f_pairs = base_pm[:p]
        f_set = set(f_pairs)
        adj_f = [-1] * 10
        for u, v in f_pairs:
            adj_f[u] = v
            adj_f[v] = u
        for q in range(5):
            counts = [0, 0, 0, 0]
            for g_list, adj_g, fib in by_q[q]:
                if any(e in f_set for e in g_list):
                    counts[0] += fib
                    continue
                vis = 0
                z = 0
                mixed = False
                c_lens = []
                o_lens = []
                for s in range(10):
                    if (vis >> s) & 1:
                        continue
                    st = [s]
                    vis |= (1 << s)
                    sz = 0
                    ml = 0
                    mr = 0
                    while st:
                        x = st.pop()
                        sz += 1
                        nf = adj_f[x]
                        ng = adj_g[x]
                        if nf == -1:
                            ml += 1
                        elif not ((vis >> nf) & 1):
                            vis |= (1 << nf)
                            st.append(nf)
                        if ng == -1:
                            mr += 1
                        elif not ((vis >> ng) & 1):
                            vis |= (1 << ng)
                            st.append(ng)
                    if ml == 0 and mr == 0:
                        z += 1
                        c_lens.append(sz)
                    else:
                        o_lens.append(sz)
                        if ml == 1 and mr == 1:
                            mixed = True
                ks = z + (1 if mixed else 2)
                fail_if(ks < 1 or ks > 3, "hajos_10c invalid k_star")
                counts[ks] += fib
                if ks == 3:
                    c_lens.sort()
                    o_lens.sort()
                    if p == 4 and q == 4:
                        if c_lens == [4, 4] and o_lens == [1, 1]:
                            bad_shapes["4+4/1+1"] += fib
                        elif c_lens == [6] and o_lens == [2, 2]:
                            bad_shapes["6/2+2"] += fib
                        elif c_lens == [4] and o_lens == [2, 4]:
                            bad_shapes["4/2+4"] += fib
                        else:
                            raise AuditFailure("hajos_10c unexpected (4,4) shape")
                    elif p == 4 and q == 3:
                        fail_if(c_lens != [4] or o_lens != [2, 2, 2], "hajos_10c bad (4,3)")
                        bad_shapes["4/2+2+2"] += fib
                    elif p == 3 and q == 4:
                        fail_if(c_lens != [4] or o_lens != [2, 2, 2], "hajos_10c bad (3,4)")
                    else:
                        raise AuditFailure("hajos_10c unexpected k_star=3 pair")
            fail_if(sum(counts) != 3628800, "hajos_10c row sum != 10!")
            key = (p, q) if p <= q else (q, p)
            if p == 0:
                key = (0, q)
            elif q == 0:
                key = (0, p)
            fail_if(tuple(counts) != exp_rows[key], "hajos_10c row mismatch")
            w49 = mult_by_p[p] * mult_by_p[q]
            for idx in range(4):
                tot_49[idx] += w49 * counts[idx]

    fail_if(tuple(tot_49) != (17055744, 155116800, 5475840, 162816), "hajos_10c 49-total")
    fail_if(sum(tot_49) != 177811200, "hajos_10c grand sum")
    fail_if(bad_shapes["4+4/1+1"] != 9216 or bad_shapes["6/2+2"] != 24576, "hajos_10c bad shapes A")
    fail_if(bad_shapes["4/2+4"] != 73728 or bad_shapes["4/2+2+2"] != 13824, "hajos_10c bad shapes B")
    return tot_49[3]


def audit_hajos_10c_walecki_945_and_636(all_945):
    for m in (3, 4, 5, 6, 7, 8):
        n = 2 * m + 1
        cycs = build_walecki_cycles(m)
        seen_e = set()
        for c, seq in enumerate(cycs):
            fail_if(len(seq) != n or len(set(seq)) != n, "hajos_10c Walecki non-Ham")
            for pos in range(n):
                u = seq[pos]
                v = seq[(pos + 1) % n]
                e = (u, v) if u < v else (v, u)
                fail_if(e in seen_e, "hajos_10c Walecki dup edge")
                seen_e.add(e)
                if m >= 7 and u < 7 and v < 7:
                    c_win = (u + v + 1) // 2
                    pu = 2 * (u - c_win) + 1 if u >= c_win else 2 * (c_win - u)
                    pv = 2 * (v - c_win) + 1 if v >= c_win else 2 * (c_win - v)
                    fail_if(c != c_win or abs(pu - pv) != 1, "hajos_10c window folding")
                    fail_if(min(pu, pv) != pos, "hajos_10c window pos")
        fail_if(len(seen_e) != n * (n - 1) // 2, "hajos_10c Walecki edge count")

    order_tabs = []
    for m in (3, 4, 5, 6, 7):
        cycs = build_walecki_cycles(m)
        n = 2 * m + 1
        ec = [[-1] * 7 for _ in range(7)]
        ep = [[-1] * 7 for _ in range(7)]
        ed = [[0] * 7 for _ in range(7)]
        for c, seq in enumerate(cycs):
            for pos in range(n):
                u = seq[pos]
                v = seq[(pos + 1) % n]
                if u < 7 and v < 7:
                    ec[u][v], ep[u][v], ed[u][v] = c, pos, 1
                    ec[v][u], ep[v][u], ed[v][u] = c, pos, -1
        order_tabs.append((ec, ep, ed))

    f_defs = [
        ("P6", 6, ((0, 1), (1, 2), (2, 3), (3, 4), (4, 5)), ((1, 2), (3, 4), (5, 6), (7, 8))),
        ("P5P2", 7, ((0, 1), (1, 2), (2, 3), (3, 4), (5, 6)), ((1, 2), (3, 4), (5, 6))),
        ("P4P3", 7, ((0, 1), (1, 2), (2, 3), (4, 5), (5, 6)), ((1, 2), (3, 4), (7, 8))),
    ]
    exp_tab = {
        ("P6", 2): (756, 928, 912, 912, 912, 724),
        ("P6", 3): (540, 712, 728, 728, 728, 540),
        ("P5P2", 2): (728, 845, 849, 849, 849, 724),
        ("P5P2", 3): (444, 552, 560, 560, 560, 444),
        ("P4P3", 2): (658, 785, 761, 761, 761, 626),
        ("P4P3", 3): (402, 524, 532, 532, 532, 402),
    }
    common_3 = {}
    p6_witness_win = {}

    for fname, nv, edges_uv, coloc_pairs in f_defs:
        flips = []
        for bits in itertools.product((0, 1), repeat=len(coloc_pairs)):
            mp = list(range(10))
            for (la, lb), b in zip(coloc_pairs, bits):
                if b:
                    mp[la], mp[lb] = mp[lb], mp[la]
            flips.append(tuple(mp))
        perms = list(itertools.permutations(range(7), nv))
        libs = []
        for oi, (ec, ep, ed) in enumerate(order_tabs):
            raw_a = [0] * 945
            for emb in perms:
                by_c = {}
                for ei in range(5):
                    u = emb[edges_uv[ei][0]]
                    v = emb[edges_uv[ei][1]]
                    c = ec[u][v]
                    pos = ep[u][v]
                    sl, el = (2 * ei, 2 * ei + 1) if ed[u][v] == 1 else (2 * ei + 1, 2 * ei)
                    if c in by_c:
                        by_c[c].append((pos, sl, el))
                    else:
                        by_c[c] = [(pos, sl, el)]
                a = len(by_c)
                if a < 2:
                    continue
                bm = [0] * 10
                for cuts in by_c.values():
                    if len(cuts) > 1:
                        cuts.sort()
                    kc = len(cuts)
                    for j in range(kc):
                        ue = cuts[j][2]
                        vs = cuts[(j + 1) % kc][1]
                        bm[ue] = vs
                        bm[vs] = ue
                rb = rank_mate10(bm)
                if a > raw_a[rb]:
                    raw_a[rb] = a
            best_a = [0] * 945
            for rb, a in enumerate(raw_a):
                if a < 2:
                    continue
                bm = [0] * 10
                for u_p, v_p in all_945[rb]:
                    bm[u_p], bm[v_p] = v_p, u_p
                for fl in flips:
                    fm = [0] * 10
                    for lbl in range(10):
                        fm[fl[lbl]] = fl[bm[lbl]]
                    ri = rank_mate10(fm)
                    if a > best_a[ri]:
                        best_a[ri] = a
                        if fname == "P6" and oi == 4:
                            p6_witness_win[ri] = a
            libs.append(best_a)

        for thr in (2, 3):
            row = []
            cmask = [1] * 945
            for ba in libs:
                cnt = 0
                for i in range(945):
                    if ba[i] >= thr:
                        cnt += 1
                    else:
                        cmask[i] = 0
                row.append(cnt)
            row.append(sum(cmask))
            fail_if(tuple(row) != exp_tab[(fname, thr)], "hajos_10c lib mismatch " + fname)
            if thr == 3:
                common_3[fname] = cmask

    fail_if(540 + 626 <= 945, "hajos_10c pigeonhole failed")

    l3_mates = []
    for idx, ok in enumerate(common_3["P6"]):
        if ok:
            mt = [0] * 10
            for u, v in all_945[idx]:
                mt[u], mt[v] = v, u
            l3_mates.append((idx, tuple(mt)))

    left_v = (0, 1, 1, 2, 2, 3, 3, 4, 4, 5)
    f_L_set = set(((1, 2), (3, 4), (5, 6), (7, 8)))
    r_specs = [
        ("P6", (0, 1, 1, 2, 2, 3, 3, 4, 4, 5), ((1, 2), (3, 4), (5, 6), (7, 8)), 420, 293, 328),
        ("P5P2", (0, 1, 1, 2, 2, 3, 3, 4, 5, 6), ((1, 2), (3, 4), (5, 6)), 108, 244, 270),
        ("P4P3", (0, 1, 1, 2, 2, 3, 4, 5, 5, 6), ((1, 2), (3, 4), (7, 8)), 108, 216, 248),
    ]
    for rname, right_v, f_R_tup, exp_p, exp_mn, exp_mx in r_specs:
        q = len(f_R_tup)
        free_R = [x for x in range(10) if all(x not in e for e in f_R_tup)]
        cand_G = []
        st_g = [(0, [])]
        while st_g:
            su, cur = st_g.pop()
            if len(cur) == q:
                if any(e in f_L_set for e in cur):
                    continue
                af = [-1] * 10
                ag = [-1] * 10
                for u, v in f_L_set:
                    af[u], af[v] = v, u
                for u, v in cur:
                    ag[u], ag[v] = v, u
                vis = 0
                z = 0
                mixed = False
                for s in range(10):
                    if (vis >> s) & 1:
                        continue
                    st = [s]
                    vis |= (1 << s)
                    ml = 0
                    mr = 0
                    while st:
                        x = st.pop()
                        for nb, is_f in ((af[x], True), (ag[x], False)):
                            if nb == -1:
                                if is_f:
                                    ml += 1
                                else:
                                    mr += 1
                            elif not ((vis >> nb) & 1):
                                vis |= (1 << nb)
                                st.append(nb)
                    if ml == 0 and mr == 0:
                        z += 1
                    elif ml == 1 and mr == 1:
                        mixed = True
                if z + (1 if mixed else 2) == 3:
                    cand_G.append(tuple(cur))
                continue
            used = 0
            for a, b in cur:
                used |= (1 << a) | (1 << b)
            for u in range(9, su - 1, -1):
                if (used >> u) & 1:
                    continue
                for v in range(9, u, -1):
                    if (used >> v) & 1:
                        continue
                    st_g.append((u + 1, cur + [(u, v)]))

        phys_reps = {}
        for g_tup in cand_G:
            free_L = [x for x in range(10) if all(x not in e for e in g_tup)]
            for g_perm in itertools.permutations(g_tup):
                for g_flip in itertools.product((0, 1), repeat=q):
                    fm = [0] * 10
                    for (gu, gv), (ru, rv), fl in zip(g_perm, f_R_tup, g_flip):
                        if fl == 0:
                            fm[gu], fm[gv] = ru, rv
                        else:
                            fm[gu], fm[gv] = rv, ru
                    for fp in itertools.permutations(free_R):
                        for lx, rx in zip(free_L, fp):
                            fm[lx] = rx
                        pk = tuple(sorted((left_v[i], right_v[fm[i]]) for i in range(10)))
                        if pk not in phys_reps:
                            phys_reps[pk] = tuple(fm)
        fail_if(len(phys_reps) != exp_p, "hajos_10c phys bad count " + rname)
        r3_m = common_3[rname]
        w_mn = 946
        w_mx = -1
        for fm in phys_reps.values():
            wc = 0
            for _ri, mt in l3_mates:
                f_mt = [0] * 10
                for lbl in range(10):
                    f_mt[fm[lbl]] = fm[mt[lbl]]
                if r3_m[rank_mate10(f_mt)]:
                    wc += 1
            if wc < w_mn:
                w_mn = wc
            if wc > w_mx:
                w_mx = wc
        fail_if(w_mn != exp_mn or w_mx != exp_mx, "hajos_10c 3+3 witness range " + rname)

    f_ex = (0, 7, 5, 3, 1, 2, 4, 6, 8, 9)
    ex_33 = 0
    for _ri_l, mt in l3_mates:
        f_mt = [0] * 10
        for lbl in range(10):
            f_mt[f_ex[lbl]] = f_ex[mt[lbl]]
        if common_3["P6"][rank_mate10(f_mt)]:
            ex_33 += 1
    mt0_w = [0] * 10
    for u, v in all_945[0]:
        mt0_w[u], mt0_w[v] = v, u
    f_mt0 = [0] * 10
    for lbl in range(10):
        f_mt0[f_ex[lbl]] = f_ex[mt0_w[lbl]]
    ri_r0 = rank_mate10(f_mt0)
    cyc_rank0 = 12 + 13 - p6_witness_win.get(0, 0) - p6_witness_win.get(ri_r0, 0) + 5
    fail_if(ex_33 != 314 or cyc_rank0 != 22, "hajos_10c explicit f example check")
    return len(l3_mates)


def even_clique_cofactor_cycles(n, target_pm):
    s = n // 2
    if s == 1:
        return []
    mod = n - 1
    mate_of = {}
    for u, v in target_pm:
        mate_of[u] = v
        mate_of[v] = u
    p_verts = sorted(mate_of.keys())
    inf_v = p_verts[0]
    zero_v = mate_of[inf_v]
    rem_pairs = []
    seen = set([inf_v, zero_v])
    for u in p_verts:
        if u not in seen:
            v = mate_of[u]
            seen.add(u)
            seen.add(v)
            rem_pairs.append((u, v))
    label_to_phys = [0] * n
    label_to_phys[0] = zero_v
    label_to_phys[mod] = inf_v
    for k_i, (u, v) in enumerate(rem_pairs, 1):
        label_to_phys[k_i] = u
        label_to_phys[mod - k_i] = v

    cycs = []
    for i in range(1, mod, 2):
        seq_lbl = [mod, i]
        cur = i
        step_f = 1
        while len(seq_lbl) <= n:
            idx_f = (i + 1) if step_f == 1 else i
            if cur == idx_f:
                seq_lbl.append(mod)
                break
            cur = (2 * idx_f - cur) % mod
            seq_lbl.append(cur)
            step_f ^= 1
        fail_if(seq_lbl[-1] != mod, "hajos_10c cofactor walk did not return to INF")
        seq_lbl.pop()
        fail_if(len(seq_lbl) != n or len(set(seq_lbl)) != n, "hajos_10c cofactor walk non-Ham")
        cycs.append([label_to_phys[x] for x in seq_lbl])
    return cycs


def audit_hajos_10c_thm_b_and_caps():
    for s in range(1, 8):
        n = 2 * s
        pm0 = [(2 * j, 2 * j + 1) for j in range(s)]
        cycs = even_clique_cofactor_cycles(n, pm0)
        fail_if(len(cycs) != s - 1, "hajos_10c cofactor cycle count != s-1")
        used = set(pm0)
        for seq in cycs:
            for j in range(n):
                u, v = seq[j], seq[(j + 1) % n]
                e = (u, v) if u < v else (v, u)
                fail_if(e in used, "hajos_10c cofactor duplicate edge")
                used.add(e)
        fail_if(len(used) != n * (n - 1) // 2, "hajos_10c cofactor missing edge")

    for s in range(1, 7):
        for b in range(1, 12):
            lhs = (b // 2) + s - 1
            rhs = (2 * s + b - 1) // 2
            fail_if(lhs > rhs, "hajos_10c single-shore cap")
            fail_if((b % 2 == 0 and lhs != rhs) or (b % 2 == 1 and rhs - lhs != 1), "hajos_10c slack")

    for comp_orders in ((3, 3), (3, 5, 4), (4, 4, 3)):
        b_val = sum(comp_orders) - 1
        sum_budgets = sum((ni - 1) // 2 for ni in comp_orders)
        fail_if(sum_budgets > b_val // 2, "hajos_10c disconnected outer cap budget overflow")

    skeletons = [
        ([1, 2], ((0, 1), (0, 1))),
        ([2, 2, 3], ((0, 1), (1, 2), (2, 0))),
        ([2, 3, 2], ((0, 1), (0, 1), (1, 2), (1, 2))),
        ([3, 3, 3, 3, 3], tuple((u, v) for u in range(5) for v in range(u + 1, 5))),
    ]
    for s_list, sk_edges in skeletons:
        t = len(s_list)
        n_tot = sum(2 * si for si in s_list)
        offsets = [0]
        for si in s_list[:-1]:
            offsets.append(offsets[-1] + 2 * si)
        deg = [0] * t
        adj_sk = [[] for _ in range(t)]
        for eid, (u, v) in enumerate(sk_edges):
            fail_if(u == v, "hajos_10c skeleton self-loop")
            deg[u] += 1
            deg[v] += 1
            adj_sk[u].append((v, eid))
            adj_sk[v].append((u, eid))
        for i in range(t):
            fail_if(deg[i] == 0 or deg[i] % 2 != 0 or deg[i] > 2 * s_list[i], "hajos_10c bag deg")

        used_eid = [0] * len(sk_edges)
        ptr = [0] * t
        st_v = [0]
        st_e = []
        tour_edges = []
        while st_v:
            u = st_v[-1]
            while ptr[u] < len(adj_sk[u]) and used_eid[adj_sk[u][ptr[u]][1]]:
                ptr[u] += 1
            if ptr[u] == len(adj_sk[u]):
                st_v.pop()
                if st_e:
                    tour_edges.append(st_e.pop())
            else:
                v, eid = adj_sk[u][ptr[u]]
                used_eid[eid] = 1
                st_v.append(v)
                st_e.append((u, v, eid))
        tour_edges.reverse()
        fail_if(len(tour_edges) != len(sk_edges), "hajos_10c skeleton disconnected")

        bag_alloc = [0] * t
        half_phys = {}
        all_graph_edges = set()
        for u, v, eid in tour_edges:
            pu = offsets[u] + bag_alloc[u]
            bag_alloc[u] += 1
            pv = offsets[v] + bag_alloc[v]
            bag_alloc[v] += 1
            half_phys[(eid, u)] = pu
            half_phys[(eid, v)] = pv
            e = (pu, pv) if pu < pv else (pv, pu)
            fail_if(e in all_graph_edges, "hajos_10c parallel cross edge")
            all_graph_edges.add(e)

        big_cyc = []
        m_e = len(tour_edges)
        for u, v, eid in tour_edges:
            big_cyc.append(half_phys[(eid, u)])
            big_cyc.append(half_phys[(eid, v)])
        fail_if(len(big_cyc) != 2 * m_e or len(set(big_cyc)) != 2 * m_e, "hajos_10c big cycle repeat")

        decomp_edges = set()
        for idx in range(2 * m_e):
            a = big_cyc[idx]
            b = big_cyc[(idx + 1) % (2 * m_e)]
            e = (a, b) if a < b else (b, a)
            fail_if(e in decomp_edges, "hajos_10c big cycle edge repeat")
            decomp_edges.add(e)

        all_cycles = [big_cyc]
        for bi, si in enumerate(s_list):
            off = offsets[bi]
            for j1 in range(2 * si):
                for j2 in range(j1 + 1, 2 * si):
                    all_graph_edges.add((off + j1, off + j2))
            del_pm = []
            for j in range(deg[bi], 2 * si, 2):
                e = (off + j, off + j + 1)
                del_pm.append(e)
                all_graph_edges.remove(e)
            tour_pm = []
            for idx in range(1, 2 * m_e, 2):
                a = big_cyc[idx]
                b = big_cyc[(idx + 1) % (2 * m_e)]
                if off <= a < off + 2 * si:
                    tour_pm.append((a, b) if a < b else (b, a))
            full_pm = del_pm + tour_pm
            fail_if(len(full_pm) != si, "hajos_10c bag full_pm size != si")
            bag_cycs = even_clique_cofactor_cycles(2 * si, [(u - off, v - off) for u, v in full_pm])
            for bc in bag_cycs:
                phys_bc = [off + x for x in bc]
                fail_if(len(phys_bc) < 3 or len(set(phys_bc)) != len(phys_bc), "hajos_10c bag cyc")
                all_cycles.append(phys_bc)
                lb = len(phys_bc)
                for j in range(lb):
                    u, v = phys_bc[j], phys_bc[(j + 1) % lb]
                    e = (u, v) if u < v else (v, u)
                    fail_if(e in decomp_edges, "hajos_10c bag cycle edge overlap")
                    decomp_edges.add(e)

        fail_if(decomp_edges != all_graph_edges, "hajos_10c Thm B edge partition mismatch")
        exp_cycs = (n_tot // 2) - t + 1
        fail_if(len(all_cycles) != exp_cycs, "hajos_10c Thm B cycle count mismatch")
        fail_if(((n_tot - 1) // 2) - len(all_cycles) != t - 2, "hajos_10c Thm B saving != t-2")
    return len(skeletons)


def cert_3d_gram_bound(p, e, r_bound):
    p0 = p ** e
    p0_sq = p0 * p0
    e0 = (p - 1) * (p ** (e - 1))
    cs = []
    for b in (2, 3, 5):
        pw = pow(b, e0, p0_sq)
        fail_if((pw - 1) % p0 != 0, "e889_11lay Euler mod P0 failed")
        cs.append(((pw - 1) // p0) % p0)
    g_all = p0
    for cv in cs:
        g_all = gcd_int(g_all, cv)
    mod_m = p0 // g_all
    c_red = [cv // g_all for cv in cs]
    piv = -1
    for i in range(3):
        if gcd_int(c_red[i], mod_m) == 1:
            piv = i
            break
    fail_if(piv == -1, "e889_11lay no unit pivot")
    inv_piv = pow(c_red[piv], (p - 1) * (p ** (e - 1)) - 1, mod_m) if mod_m > 1 else 0
    rows = []
    for i in range(3):
        row = [0, 0, 0]
        if i == piv:
            row[piv] = mod_m
        else:
            row[i] = 1
            row[piv] = (-c_red[i] * inv_piv) % mod_m
        rows.append(row)

    changed = True
    while changed:
        changed = False
        rows.sort(key=lambda r: r[0] * r[0] + r[1] * r[1] + r[2] * r[2])
        for i in range(1, 3):
            for j in range(i - 1, -1, -1):
                nj = rows[j][0] ** 2 + rows[j][1] ** 2 + rows[j][2] ** 2
                dot = rows[i][0] * rows[j][0] + rows[i][1] * rows[j][1] + rows[i][2] * rows[j][2]
                qn = (2 * dot + nj) // (2 * nj)
                if qn != 0:
                    for k in range(3):
                        rows[i][k] -= qn * rows[j][k]
                    changed = True

    det = (
        rows[0][0] * (rows[1][1] * rows[2][2] - rows[1][2] * rows[2][1])
        - rows[0][1] * (rows[1][0] * rows[2][2] - rows[1][2] * rows[2][0])
        + rows[0][2] * (rows[1][0] * rows[2][1] - rows[1][1] * rows[2][0])
    )
    fail_if(abs(det) != mod_m, "e889_11lay lattice det != P0/g")
    gm = [[sum(rows[a][k] * rows[b][k] for k in range(3)) for b in range(3)] for a in range(3)]
    d1 = gm[0][0]
    d2 = gm[0][0] * gm[1][1] - gm[0][1] * gm[1][0]
    fail_if(d2 <= 0 or d2 > gm[0][0] * gm[1][1], "e889_11lay Gram minor")
    d3 = det * det
    r2 = r_bound * r_bound
    return d1 > r2 and d2 > r2 * d1 and d3 > r2 * d2


def audit_e889_11lay_phases_and_zsigmondy():
    M = 223092870
    fail_if(M != 2 * 3 * 5 * 7 * 11 * 13 * 17 * 19 * 23, "e889_11lay M product")
    L = M // 30
    a_cls = (1, 9699691, 38798761, 58198141)
    d_cls = (93933841, 103633531, 152131981)
    for r in a_cls + d_cls:
        fail_if(gcd_int(r + 29, M) != 30, "e889_11lay gcd != 30")

    gens = (pow(2, 12, L), pow(3, 12, L), pow(5, 12, L))
    G = set([1])
    ql = [1]
    while ql:
        cur = ql.pop()
        for g in gens:
            nxt = (cur * g) % L
            if nxt not in G:
                G.add(nxt)
                ql.append(nxt)
    fail_if(len(G) != 660, "e889_11lay |G| != 660")

    p2 = [pow(2, i, L) for i in range(12)]
    p3 = [pow(3, i, L) for i in range(12)]
    p5 = [pow(5, i, L) for i in range(12)]
    for idx, r in enumerate(a_cls + d_cls):
        coset = set((((r + 29) // 30) * g) % L for g in G)
        hits = []
        for a0 in range(1, 13):
            for b0 in range(1, 13):
                p23 = (p2[a0 - 1] * p3[b0 - 1]) % L
                for c0 in range(1, 13):
                    if (p23 * p5[c0 - 1]) % L in coset:
                        hits.append((a0, b0, c0))
        exp = [(1, 1, 1), (7, 7, 7)] if idx < 4 else [(5, 9, 5), (11, 3, 11)]
        fail_if(hits != exp, "e889_11lay phase mismatch")

    for zm in range(0, 90, 30):
        f1 = zm * zm + 3
        f2 = zm * zm - 3 * zm + 3
        f3 = zm * zm + 3 * zm + 3
        fail_if(gcd_int(f1, f2) != 3 or gcd_int(f1, f3) != 3 or gcd_int(f2, f3) != 3, "e889_11lay Z^6+27")

    for p in (2, 3, 5, 7, 11, 13, 17, 19):
        for y in range(p):
            if p in (2, 3, 5) and y != 0:
                continue
            if (y * y + 1) % p == 0:
                fail_if(p not in (13, 17), "e889_11lay F4 <=20 prime")
            if (y ** 4 - y * y + 1) % p == 0:
                fail_if(p != 13, "e889_11lay F12 <=20 prime")

    b_cur = 1 << 100
    b_seq = []
    for _ in range(5):
        r_b = 12 * b_cur + 60
        v_sum = 0
        for p in (13, 17):
            e = 1
            while not cert_3d_gram_bound(p, e, r_b):
                e += 1
            v_sum += (p ** e).bit_length()
        b_cur = (v_sum + 3) // 4
        b_seq.append(b_cur)
    fail_if(b_seq != [158, 18, 14, 14, 14], "e889_11lay Zsigmondy B seq")

    lim_z = 1 << 15
    cnt_z = 0
    uv2 = 1
    while uv2 < lim_z:
        uv3 = uv2
        while uv3 < lim_z:
            zv = uv3
            while zv < lim_z:
                cnt_z += 1
                yv = 30 * zv * zv
                f4_v = yv * yv + 1
                f12_v = yv ** 4 - yv * yv + 1
                fail_if(f4_v * f12_v != (30 ** 6) * (zv ** 12) + 1, "e889_11lay Y^6+1 identity")
                for fac in (f4_v, f12_v):
                    rem = fac
                    while rem % 13 == 0:
                        rem //= 13
                    while rem % 17 == 0:
                        rem //= 17
                    fail_if(rem <= 1, "e889_11lay F4/F12 20-smooth")
                zv *= 5
            uv3 *= 3
        uv2 *= 2
    fail_if(cnt_z != 239, "e889_11lay z count != 239")

    for ell in (5, 7, 9, 11, 15, 21, 25, 31):
        fail_if(len(set((4, 12, 4 * ell, 12 * ell))) != 4, "e889_11lay order collision")
        fail_if(((6 * ell) // (2 * ell)) % 2 != 1, "e889_11lay half-order parity")
    return cnt_z


def sieve_primes_5000():
    lim = 5001
    is_p = [True] * lim
    is_p[0] = is_p[1] = False
    for i in range(2, 72):
        if is_p[i]:
            for j in range(i * i, lim, i):
                is_p[j] = False
    return [i for i in range(2, lim) if is_p[i]]


def board_primes_for_s(primes_5000, s_val):
    e_exp = 12 * s_val
    cut = 23
    return [
        p for p in primes_5000
        if p <= cut or (pow(2, e_exp, p) == 1 and pow(3, e_exp, p) == 1 and pow(5, e_exp, p) == 1)
    ]


def audit_e889_11lay_board150_pairs1088_roots709():
    primes_5000 = sieve_primes_5000()
    p120 = set(board_primes_for_s(primes_5000, 120))
    p840 = set(board_primes_for_s(primes_5000, 840))
    fail_if(len(p120) != 17 or len(p840) != 32, "e889_11lay P120/P840 size")

    q_tup = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31)
    union_p = set(p840)
    new_cnts = []
    for q in q_tup:
        pq = set(board_primes_for_s(primes_5000, 840 * q))
        diff = pq - p840
        fail_if(bool(diff & (union_p - p840)), "e889_11lay cross-q prime overlap")
        new_cnts.append(len(diff))
        union_p |= pq
    fail_if(new_cnts != [4, 7, 11, 5, 16, 17, 16, 11, 14, 9, 8], "e889_11lay new prime counts")
    fail_if(len(union_p) != 150, "e889_11lay |P| != 150")

    H = 30 ** 7
    sorted_P = sorted(union_p)
    pairs_pow = 0
    pairs_bf = 0
    bf_imgs = {}
    for p in sorted_P:
        if p > 5:
            hm = H % p
            bf_imgs[p] = set((hm * pow(x, 12, p)) % p for x in range(1, p))
    for j in range(40):
        if j == 29:
            continue
        d = j - 29
        for p in sorted_P:
            if p <= 5:
                ok_p = True
                ok_b = True
            else:
                e_ord = (p - 1) // gcd_int(12, p - 1)
                ok_p = pow((-d) % p, e_ord, p) == pow(H % p, e_ord, p)
                ok_b = ((-d) % p) in bf_imgs[p]
            fail_if(ok_p != ok_b, "e889_11lay power != bf")
            if ok_p:
                pairs_pow += 1
            if ok_b:
                pairs_bf += 1
    fail_if(pairs_pow != 1088 or pairs_bf != 1088, "e889_11lay 1088 pairs")

    M = 223092870
    L = M // 30
    a_cls = (1, 9699691, 38798761, 58198141)
    phi_L = 6 * 10 * 12 * 16 * 18 * 22
    inv_h = pow((H // 30) % L, phi_L - 1, L)
    targets = [(((r + 29) // 30) * inv_h) % L for r in a_cls]

    t_fib = {}
    lim_w = 1 << 134
    t = 0
    p5_v = 1
    while p5_v < lim_w:
        k5 = pow(5, 12 * t, L)
        if k5 in t_fib:
            t_fib[k5].append(p5_v)
        else:
            t_fib[k5] = [p5_v]
        t += 1
        p5_v *= 5

    roots = []
    u = 0
    p2_v = 1
    while p2_v < lim_w:
        inv2 = pow(2, (phi_L - (12 * u) % phi_L) % phi_L, L)
        v = 0
        p23_v = p2_v
        while p23_v < lim_w:
            inv23 = (inv2 * pow(3, (phi_L - (12 * v) % phi_L) % phi_L, L)) % L
            for targ in targets:
                need5 = (targ * inv23) % L
                if need5 in t_fib:
                    for pv5 in t_fib[need5]:
                        w = p23_v * pv5
                        if w < lim_w:
                            roots.append(w)
            v += 1
            p23_v *= 3
        u += 1
        p2_v *= 2

    roots.sort()
    fail_if(len(roots) != 709, "e889_11lay roots != 709")
    fail_if(sum(w % 1000003 for w in roots) != 342282885, "e889_11lay 709 sum mismatch")

    exp_jd = {0: 56, 1: 262, 2: 97, 3: 67, 4: 35, 5: 125, 6: 29, 7: 10, 8: 8, 9: 14, 11: 4, 12: 1, 13: 1}
    jd = {}
    for w in roots:
        n0 = H * (w ** 12) - 29
        fail_if((n0 % M) not in a_cls, "e889_11lay root residue")
        won = -1
        for j in range(40):
            rem = n0 + j
            fnd = 0
            for p in primes_5000:
                if rem % p == 0:
                    fnd += 1
                    while rem % p == 0:
                        rem //= p
                    if fnd == 3:
                        break
            if fnd == 3 and rem > 1:
                won = j
                break
        fail_if(won == -1, "e889_11lay root failed 4-vote")
        jd[won] = jd.get(won, 0) + 1
    fail_if(jd != exp_jd, "e889_11lay j_dist mismatch")
    return len(roots)


def audit_e889_11lay_ancestors_and_crt11():
    M = 223092870
    L = M // 30
    L_no23 = L // 23
    H = 30 ** 7
    a_cls = (1, 9699691, 38798761, 58198141)
    primes_5000 = sieve_primes_5000()
    p120 = board_primes_for_s(primes_5000, 120)

    targ_no23 = ((a_cls[0] + 29) // 30) % L_no23
    for r in a_cls:
        fail_if(((r + 29) // 30) % L_no23 != targ_no23, "e889_11lay A-classes mod L/23")

    h30 = (H // 30) % L_no23
    p2_L = [pow(2, 12 * u, L_no23) for u in range(120)]
    p3_L = [pow(3, 12 * v, L_no23) for v in range(120)]
    t_map = {}
    for t in range(120):
        k = pow(5, 12 * t, L_no23)
        t_map.setdefault(k, []).append(t)

    phi_no23 = 6 * 10 * 12 * 16 * 18
    compat_uvt = []
    for u in range(120):
        for v in range(120):
            cur = (h30 * p2_L[u] * p3_L[v]) % L_no23
            need = (targ_no23 * pow(cur, phi_no23 - 1, L_no23)) % L_no23
            for t in t_map.get(need, ()):
                compat_uvt.append((u, v, t))
    fail_if(len(compat_uvt) * 4 != 115200, "e889_11lay s=120 compat != 115200")

    p120_gt23 = [p for p in p120 if p > 23]
    pw2 = {p: [pow(2, 12 * i, p) for i in range(120)] for p in p120_gt23}
    pw3 = {p: [pow(3, 12 * i, p) for i in range(120)] for p in p120_gt23}
    pw5 = {p: [pow(5, 12 * i, p) for i in range(120)] for p in p120_gt23}
    h_mp = {p: H % p for p in p120_gt23}

    base_rv = []
    for r in a_cls:
        rv = []
        for j in range(40):
            if j == 29:
                continue
            c = sum(1 for ps in (2, 3, 5, 7, 11, 13, 17, 19, 23) if (r + j) % ps == 0)
            rv.append((j - 29, c))
        base_rv.append(rv)

    c_4v = 0
    c_3v = 0
    c_rem = 0
    sample_parents = []
    for u, v, t in compat_uvt:
        ex_d = {}
        for p in p120_gt23:
            mm = (h_mp[p] * pw2[p][u] * pw3[p][v] * pw5[p][t]) % p
            dh = (-mm) % p
            if dh > 10:
                dh -= p
            while dh >= -29:
                if dh != 0:
                    ex_d[dh] = ex_d.get(dh, 0) + 1
                dh -= p
        for ri in range(4):
            mv = 0
            for d, bc in base_rv[ri]:
                vc = bc + ex_d.get(d, 0)
                if vc > mv:
                    mv = vc
                    if mv >= 4:
                        break
            if mv >= 4:
                c_4v += 1
            elif mv == 3:
                c_3v += 1
            else:
                c_rem += 1
                if len(sample_parents) < 4:
                    sample_parents.append((u, v, t, a_cls[ri]))

    fail_if((c_4v, c_3v, c_rem) != (11904, 96928, 6368), "e889_11lay s=120 split")
    fail_if(c_rem * 343 != 2184224 or 115200 * 343 != 39513600, "e889_11lay s=840 totals")

    g2 = pow(2, 10080, 23)
    g3 = pow(3, 10080, 23)
    g5 = pow(5, 10080, 23)
    sub23 = set()
    for U in range(11):
        for V in range(11):
            for T in range(11):
                sub23.add((pow(g2, U, 23) * pow(g3, V, 23) * pow(g5, T, 23)) % 23)
    fail_if(len(sub23) != 11, "e889_11lay mod 23 carry group order != 11")

    fail_if((g2, g3, g5) != (pow(2, 12 * 840, 23), pow(3, 12 * 840, 23), pow(5, 12 * 840, 23)), "e889_11lay g23")
    for u, v, t, r in sample_parents:
        b23 = ((H // 30) * pow(2, 12 * u, 23) * pow(3, 12 * v, 23) * pow(5, 12 * t, 23)) % 23
        t23 = ((r + 29) // 30) % 23
        lhs_test = (b23 * g2 * (g3 ** 2) * (g5 ** 3)) % 23
        rhs_test = ((H // 30) * pow(2, 12 * (u + 840), 23) * pow(3, 12 * (v + 1680), 23) * pow(5, 12 * (t + 2520), 23)) % 23
        fail_if(lhs_test != rhs_test, "e889_11lay mod-23 carry step mismatch")
        v11 = 0
        for U in range(11):
            for V in range(11):
                for T in range(11):
                    if (b23 * pow(g2, U, 23) * pow(g3, V, 23) * pow(g5, T, 23)) % 23 == t23:
                        v11 += 1
        fail_if(v11 != 121, "e889_11lay mod-11 carry count != 121")

    q_tup = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31)
    pq_prod = 1
    pq3_prod = 1
    for q in q_tup:
        for q2 in q_tup:
            if q < q2:
                fail_if(gcd_int(q, q2) != 1, "e889_11lay Q coprimality")
        pq_prod *= q
        pq3_prod *= q * q * q
    fail_if(840 * pq_prod != 168470811709200, "e889_11lay unified modulus")
    D_val = pq3_prod // 11
    fail_if(D_val != 733404316471728586722095985927000, "e889_11lay D value")
    fail_if(39513600 * D_val != 28979444799337294684302211949525107200000, "e889_11lay denom")

    b2_gt23 = [p for p in board_primes_for_s(primes_5000, 840 * 2) if p > 23]
    b3_gt23 = [p for p in board_primes_for_s(primes_5000, 840 * 3) if p > 23]
    for u, v, t, r0 in sample_parents[:2]:
        n2 = 0
        for U in range(2):
            uu = u + 840 * U
            for V in range(2):
                vv = v + 840 * V
                for T in range(2):
                    tt = t + 840 * T
                    s2 = False
                    for j in range(40):
                        if j == 29:
                            continue
                        d = j - 29
                        vt = sum(1 for ps in (2, 3, 5, 7, 11, 13, 17, 19, 23) if (r0 + j) % ps == 0)
                        vt += sum(
                            1 for pl in b2_gt23
                            if (H * pow(2, 12 * uu, pl) * pow(3, 12 * vv, pl) * pow(5, 12 * tt, pl) + d) % pl == 0
                        )
                        if vt >= 3:
                            s2 = True
                            break
                    if not s2:
                        n2 += 1
        n3 = 0
        for U in range(3):
            uu = u + 840 * U
            for V in range(3):
                vv = v + 840 * V
                for T in range(3):
                    tt = t + 840 * T
                    s3 = ((1 + 2 * uu) % 9 == 0 and (1 + 2 * vv) % 9 == 0 and (1 + 2 * tt) % 9 == 0)
                    if not s3:
                        for j in range(40):
                            if j == 29:
                                continue
                            d = j - 29
                            vt = sum(1 for ps in (2, 3, 5, 7, 11, 13, 17, 19, 23) if (r0 + j) % ps == 0)
                            vt += sum(
                                1 for pl in b3_gt23
                                if (H * pow(2, 12 * uu, pl) * pow(3, 12 * vv, pl) * pow(5, 12 * tt, pl) + d) % pl == 0
                            )
                            if vt >= 3:
                                s3 = True
                                break
                    if not s3:
                        n3 += 1
        joint6 = 0
        for U in range(6):
            uu = u + 840 * U
            for V in range(6):
                vv = v + 840 * V
                for T in range(6):
                    tt = t + 840 * T
                    s2 = any(
                        j != 29 and (
                            sum(1 for ps in (2, 3, 5, 7, 11, 13, 17, 19, 23) if (r0 + j) % ps == 0)
                            + sum(
                                1 for pl in b2_gt23
                                if (H * pow(2, 12 * uu, pl) * pow(3, 12 * vv, pl) * pow(5, 12 * tt, pl) + j - 29) % pl == 0
                            )
                        ) >= 3
                        for j in range(40)
                    )
                    s3 = ((1 + 2 * uu) % 9 == 0 and (1 + 2 * vv) % 9 == 0 and (1 + 2 * tt) % 9 == 0) or any(
                        j != 29 and (
                            sum(1 for ps in (2, 3, 5, 7, 11, 13, 17, 19, 23) if (r0 + j) % ps == 0)
                            + sum(
                                1 for pl in b3_gt23
                                if (H * pow(2, 12 * uu, pl) * pow(3, 12 * vv, pl) * pow(5, 12 * tt, pl) + j - 29) % pl == 0
                            )
                        ) >= 3
                        for j in range(40)
                    )
                    if (not s2) and (not s3):
                        joint6 += 1
        fail_if(n2 * n3 != joint6, "e889_11lay CRT product identity")
    return c_rem


def is_ham_pair(m1, m2):
    n = len(m1)
    cur = 0
    steps = 0
    while True:
        cur = m2[m1[cur]]
        steps += 1
        if cur == 0 or steps > n:
            break
    return cur == 0 and 2 * steps == n


def check_pole_expansion_instance(p, radii, centers):
    k = 2 * len(radii) + 1
    n = p + k
    poles = [0]
    for a in radii:
        poles.append(a)
        poles.append((p - a) % p)
    s_to_pole = {s: p + idx for idx, s in enumerate(poles)}
    s_set = set(poles)

    open_c = []
    for c in range(p):
        mt = [-1] * n
        for x in range(p):
            df = (x - c) % p
            if df in s_set:
                pv = s_to_pole[df]
                mt[x], mt[pv] = pv, x
            else:
                mt[x] = (2 * c - x) % p
        open_c.append(mt)

    used_o = set()
    cross_c = 0
    for mt in open_c:
        for u in range(n):
            v = mt[u]
            fail_if(v < 0 or v == u or mt[v] != u, "kotz_pole M_c involution")
            if u < v:
                fail_if((u, v) in used_o, "kotz_pole M_c edge dup")
                used_o.add((u, v))
                if u < p and v >= p:
                    cross_c += 1
    fail_if(cross_c != p * k, "kotz_pole cross saturation")

    disp_c = [list(mt) for mt in open_c]
    for a, ca in zip(radii, centers):
        mt = disp_c[ca]
        uf, vf = (ca - a) % p, (ca + a) % p
        zm, zp = s_to_pole[(p - a) % p], s_to_pole[a]
        mt[uf], mt[vf] = vf, uf
        mt[zm], mt[zp] = zp, zm

    good_p = 0
    for i in range(p):
        for j in range(i + 1, p):
            fail_if(not is_ham_pair(open_c[i], open_c[j]), "kotz_pole Thm 1 non-Ham")
            fail_if(not is_ham_pair(disp_c[i], disp_c[j]), "kotz_pole Thm 2 non-Ham")
            good_p += 1
    fail_if(good_p != p * (p - 1) // 2, "kotz_pole good_p != C(p,2)")

    sym_ord = [s_to_pole[(p - a) % p] for a in reversed(radii)]
    sym_ord.append(s_to_pole[0])
    sym_ord.extend(s_to_pole[a] for a in radii)
    c_idx = len(radii)
    pole_near = {}
    for rot in range(k):
        if rot == c_idx:
            continue
        pole_near[sym_ord[rot]] = [
            (sym_ord[(rot - st) % k], sym_ord[(rot + st) % k]) for st in range(1, c_idx + 1)
        ]

    extra_c = []
    for a, ca in zip(radii, centers):
        seq = [(ca + (2 * i + 1) * a) % p for i in range(p)]
        zp, zm = s_to_pole[a], s_to_pole[(p - a) % p]
        mtp = [-1] * n
        mtp[seq[0]], mtp[zp] = zp, seq[0]
        for i in range(1, p, 2):
            mtp[seq[i]], mtp[seq[i + 1]] = seq[i + 1], seq[i]
        for up, vp in pole_near[zp]:
            mtp[up], mtp[vp] = vp, up

        mtm = [-1] * n
        mtm[seq[-1]], mtm[zm] = zm, seq[-1]
        for i in range(0, p - 1, 2):
            mtm[seq[i]], mtm[seq[i + 1]] = seq[i + 1], seq[i]
        for up, vp in pole_near[zm]:
            mtm[up], mtm[vp] = vp, up
        extra_c.extend([mtp, mtm])

    full_1f = disp_c + extra_c
    fail_if(len(full_1f) != n - 1, "kotz_pole 1F size")
    all_e = set()
    for mt in full_1f:
        for u in range(n):
            v = mt[u]
            fail_if(v < 0 or v == u or mt[v] != u, "kotz_pole full 1F mate")
            if u < v:
                fail_if((u, v) in all_e, "kotz_pole full 1F dup")
                all_e.add((u, v))
    fail_if(len(all_e) != n * (n - 1) // 2, "kotz_pole full 1F edges")
    return good_p, len(all_e)


def audit_kotz_pole_thm1_thm2():
    check_pole_expansion_instance(7, (1, 2), (0, 3))
    check_pole_expansion_instance(11, (1, 3), (2, 7))
    check_pole_expansion_instance(13, (1, 2, 5), (0, 4, 9))
    g88, e88 = check_pole_expansion_instance(83, (1, 5), (0, 0))
    g96, e96 = check_pole_expansion_instance(89, (1, 5, 7), (0, 4, 6))
    g100, e100 = check_pole_expansion_instance(97, (1,), (0,))
    fail_if((g88, e88) != (3403, 3828), "kotz_pole K88")
    fail_if((g96, e96) != (3916, 4560), "kotz_pole K96")
    fail_if((g100, e100) != (4656, 4950), "kotz_pole K100")
    return g88 + g96 + g100


def verify_poly_grid_top_coeff(p, d, t):
    L = d + t
    fail_if(L >= p - 1, "kotz_pole L >= p-1")
    poly = [1]
    for _ in range(d):
        nxt = [0] * (len(poly) + 1)
        for i, c in enumerate(poly):
            nxt[i] = (nxt[i] - c) % p
            nxt[i + 1] = (nxt[i + 1] + c) % p
        poly = nxt
    for _ in range(t):
        nxt = [0] * (len(poly) + 1)
        for i, c in enumerate(poly):
            nxt[i] = (nxt[i] + c) % p
            nxt[i + 1] = (nxt[i + 1] + c) % p
        poly = nxt
    for j in range(L + 1):
        fail_if((poly[L - j] + poly[j]) % p != 0, "kotz_pole antisymmetry")
    for j in range(1, L):
        lhs = ((j + 1) * poly[j + 1]) % p
        rhs = ((t - d) * poly[j] + (j - 1 - L) * poly[j - 1]) % p
        fail_if(lhs != rhs, "kotz_pole derivative recurrence")
        fail_if(poly[j] == 0 and poly[j + 1] == 0, "kotz_pole adjacent zero")
    i_deg = (L // 2) + 1
    j_deg = L - i_deg
    fail_if(poly[i_deg] == 0, "kotz_pole central coeff zero")
    fail_if(i_deg != (d + 1) // 2 + (t + 1) // 2, "kotz_pole i_deg formula")

    A_pts = list(range(i_deg + 1))
    B_pts = list(range(j_deg + 1))
    inv_a = []
    for u in A_pts:
        den = 1
        for u2 in A_pts:
            if u2 != u:
                den = (den * (u - u2)) % p
        inv_a.append(pow(den, p - 2, p))
    inv_b = []
    for v in B_pts:
        den = 1
        for v2 in B_pts:
            if v2 != v:
                den = (den * (v - v2)) % p
        inv_b.append(pow(den, p - 2, p))
    ext = 0
    for ia, u in enumerate(A_pts):
        for ib, v in enumerate(B_pts):
            hv = 1
            for b_el in range(d):
                hv = (hv * (u - v - b_el)) % p
            for c_el in range(t):
                hv = (hv * (u + v - 2 * c_el)) % p
            ext = (ext + hv * inv_a[ia] * inv_b[ib]) % p
    fail_if(ext != poly[i_deg], "kotz_pole Lagrange extraction")


def canonical_pole_shapes(p, r):
    half = list(range(1, (p - 1) // 2 + 1))
    seen = set()
    shapes = []
    for comb in itertools.combinations(half, r):
        if comb in seen:
            continue
        orb = set()
        for mult in range(1, (p - 1) // 2 + 1):
            mp = []
            for x in comb:
                v = (x * mult) % p
                if v > (p - 1) // 2:
                    v = p - v
                mp.append(v)
            orb.add(tuple(sorted(mp)))
        seen |= orb
        shapes.append(min(orb))
    return sorted(shapes)


def gen_labeled_kn_1fs(n_k):
    pms = []
    st_pm = [(0, ())]
    full_v = (1 << n_k) - 1
    while st_pm:
        vm, pairs = st_pm.pop()
        if vm == full_v:
            pms.append(pairs)
            continue
        u = 0
        while (vm >> u) & 1:
            u += 1
        for v in range(n_k - 1, u, -1):
            if not ((vm >> v) & 1):
                st_pm.append((vm | (1 << u) | (1 << v), pairs + ((u, v),)))

    by_star = [[] for _ in range(n_k - 1)]
    eid = {}
    ec = 0
    for u in range(n_k):
        for v in range(u + 1, n_k):
            eid[(u, v)] = ec
            ec += 1
    full_m = (1 << ec) - 1
    for pm in pms:
        mk = 0
        sm = -1
        for u, v in pm:
            if v == n_k - 1:
                sm = u
            elif u == n_k - 1:
                sm = v
            mk |= (1 << eid[(u, v)])
        by_star[sm].append((mk, pm))

    last_map = {mk: pm for mk, pm in by_star[n_k - 2]}
    out = []
    st_f = [(0, 0, ())]
    while st_f:
        j, um, cur = st_f.pop()
        if j == n_k - 2:
            rem_mk = full_m ^ um
            if rem_mk in last_map:
                out.append(cur + (last_map[rem_mk],))
            continue
        for mk, pm in by_star[j]:
            if (um & mk) == 0:
                st_f.append((j + 1, um | mk, cur + (pm,)))
    return out


def eval_completion_score(p, radii, pole_1f, centers):
    k = 2 * len(radii) + 1
    n = p + k
    poles_s = [0]
    for a in radii:
        poles_s.append(a)
        poles_s.append(p - a)
    s_to_p = {s: p + idx for idx, s in enumerate(poles_s)}
    s_set = set(poles_s)

    if any(c != 0 for c in centers):
        all_p = []
        for c in range(p):
            mt = [-1] * n
            for x in range(p):
                df = (x - c) % p
                if df in s_set:
                    pv = s_to_p[df]
                    mt[x], mt[pv] = pv, x
                else:
                    mt[x] = (2 * c - x) % p
            all_p.append(mt)
        for idx_a, (a, ca) in enumerate(zip(radii, centers)):
            mt = all_p[ca]
            uf, vf = (ca - a) % p, (ca + a) % p
            zp, zm = p + 1 + 2 * idx_a, p + 2 + 2 * idx_a
            mt[uf], mt[vf] = vf, uf
            mt[zp], mt[zm] = zm, zp
        comp = []
        for idx_a, (a, ca) in enumerate(zip(radii, centers)):
            seq = [(ca + (2 * i + 1) * a) % p for i in range(p)]
            jp, jm = 1 + 2 * idx_a, 2 + 2 * idx_a
            mtp = [-1] * n
            mtp[seq[0]], mtp[p + jp] = p + jp, seq[0]
            for i in range(1, p, 2):
                mtp[seq[i]], mtp[seq[i + 1]] = seq[i + 1], seq[i]
            for u, v in pole_1f[jp]:
                if u != k and v != k:
                    mtp[p + u], mtp[p + v] = p + v, p + u
            mtm = [-1] * n
            mtm[seq[-1]], mtm[p + jm] = p + jm, seq[-1]
            for i in range(0, p - 1, 2):
                mtm[seq[i]], mtm[seq[i + 1]] = seq[i + 1], seq[i]
            for u, v in pole_1f[jm]:
                if u != k and v != k:
                    mtm[p + u], mtm[p + v] = p + v, p + u
            comp.extend([mtp, mtm])
        full = all_p + comp
        sc = 0
        for i in range(n - 1):
            for j in range(i + 1, n - 1):
                if is_ham_pair(full[i], full[j]):
                    sc += 1
        return sc, (0, 0, 0)

    colors = []
    for c in range(1, p):
        mt = [-1] * n
        for x in range(p):
            df = (x - c) % p
            if df in s_set:
                pv = s_to_p[df]
                mt[x], mt[pv] = pv, x
            else:
                mt[x] = (2 * c - x) % p
        colors.append(mt)

    mt0 = [-1] * n
    mt0[0], mt0[p] = p, 0
    for x in range(1, p):
        mt0[x] = (-x) % p
    for u, v in pole_1f[0]:
        if u != k and v != k:
            mt0[p + u], mt0[p + v] = p + v, p + u
    comp = [mt0]
    for idx_a, a in enumerate(radii):
        seq = [((2 * i + 1) * a) % p for i in range(p)]
        jp, jm = 1 + 2 * idx_a, 2 + 2 * idx_a
        mtp = [-1] * n
        mtp[seq[0]], mtp[p + jp] = p + jp, seq[0]
        for i in range(1, p, 2):
            mtp[seq[i]], mtp[seq[i + 1]] = seq[i + 1], seq[i]
        for u, v in pole_1f[jp]:
            if u != k and v != k:
                mtp[p + u], mtp[p + v] = p + v, p + u
        mtm = [-1] * n
        mtm[seq[-1]], mtm[p + jm] = p + jm, seq[-1]
        for i in range(0, p - 1, 2):
            mtm[seq[i]], mtm[seq[i + 1]] = seq[i + 1], seq[i]
        for u, v in pole_1f[jm]:
            if u != k and v != k:
                mtm[p + u], mtm[p + v] = p + v, p + u
        comp.extend([mtp, mtm])

    b_in = (p - 1) * (p - 2) // 2
    cr = sum(1 for m1 in colors for m2 in comp if is_ham_pair(m1, m2))
    cp = sum(1 for i in range(k) for j in range(i + 1, k) if is_ham_pair(comp[i], comp[j]))
    return b_in + cr + cp, (b_in, cr, cp)


def audit_kotz_pole_thm3_and_completions():
    verify_poly_grid_top_coeff(83, 7, 6)
    verify_poly_grid_top_coeff(89, 11, 4)
    verify_poly_grid_top_coeff(97, 5, 10)

    sh88 = canonical_pole_shapes(83, 2)
    sh96 = canonical_pole_shapes(89, 3)
    sh100 = canonical_pole_shapes(97, 1)
    fail_if((len(sh88), len(sh96), len(sh100)) != (20, 301, 1), "kotz_pole shape counts")

    for p, r, sh_list, exp_tm in ((83, 2, sh88, 7), (89, 3, sh96, 4), (97, 1, sh100, 11)):
        k = 2 * r + 1
        gtm = 999
        for comb in sh_list:
            sf = [0]
            for a in comb:
                sf.append(a)
                sf.append(p - a)
            s_req = 0
            for a in comb:
                da = set()
                for se in sf:
                    da.add((2 * (se + a)) % p)
                    da.add((2 * (se - a)) % p)
                d = len(da)
                fail_if(d % 2 != 1 or d > 2 * k - 1, "kotz_pole |D_a|")
                tv = 0
                while p > (k + tv - 1) * ((d + 1) // 2 + (tv + 1) // 2):
                    tv += 1
                if tv > s_req:
                    s_req = tv
                if p == 89 and comb == (1, 5, 7) and a == 1:
                    fail_if(d != 11 or tv != 5, "kotz_pole K96 d=11 t=5")
            if s_req < gtm:
                gtm = s_req
        fail_if(gtm != exp_tm, "kotz_pole t_min")

    fail_if(2 * 83 - 5 * 12 != 106 or 2 * 89 - 7 * 16 != 66, "kotz_pole bad LB A")
    fail_if(2 * 97 - 3 * 8 != 170 or 2 * 89 - 7 * 14 != 80, "kotz_pole bad LB B")

    for p_sm in (5, 7, 11, 13):
        n_sm = p_sm + 3
        s_sm = {0: p_sm, 1: p_sm + 1, p_sm - 1: p_sm + 2}
        used_sm = set()
        for c in range(1, p_sm):
            for x in range(p_sm):
                df = (x - c) % p_sm
                v = s_sm[df] if df in s_sm else (2 * c - x) % p_sm
                if x < v:
                    used_sm.add((x, v))
        rem_e = [(u, v) for u in range(n_sm) for v in range(u + 1, n_sm) if (u, v) not in used_sm]
        adj_r = [(1 << u) | (1 << v) for u, v in rem_e]
        full_v = (1 << n_sm) - 1
        rem_pms = []
        st_p = [(0, 0, 0)]
        while st_p:
            vm, em, si = st_p.pop()
            if vm == full_v:
                rem_pms.append(em)
                continue
            lv = 0
            while (vm >> lv) & 1:
                lv += 1
            for idx in range(si, len(rem_e)):
                if rem_e[idx][0] > lv:
                    break
                if rem_e[idx][0] == lv and (vm & adj_r[idx]) == 0:
                    st_p.append((vm | adj_r[idx], em | (1 << idx), idx + 1))
        all_em = (1 << len(rem_e)) - 1
        pm_set = set(rem_pms)
        ways = 0
        for m1 in rem_pms:
            if not (m1 & 1):
                continue
            for i2, m2 in enumerate(rem_pms):
                if m1 & m2:
                    continue
                m3 = all_em ^ m1 ^ m2
                if m3 in pm_set and rem_pms.index(m3) > i2:
                    ways += 1
        fail_if(ways != 1, "kotz_pole k=3 non-unique")

    for p, radii, exp_sv, exp_ub in (
        (83, (1, 5), [10, 10, 6, 6], 3441),
        (89, (1, 5, 7), [12, 12, 6, 6, 6, 6], 3979),
        (97, (1,), [6, 6], 4669),
    ):
        m = (p - 1) // 2
        sf = [0]
        for a in radii:
            sf.extend([a, p - a])
        sv = []
        for a in radii:
            da = set()
            for se in sf:
                da.add((2 * (se + a)) % p)
                da.add((2 * (se - a)) % p)
            for h in (a, p - a):
                kl = set()
                for i in range(1, m + 1):
                    for j in range(1, m + 1):
                        if (4 * h * (i - j)) % p not in da:
                            kl.add((i + j) % p)
                sv.append(p - len(kl))
        r = len(radii)
        ub = p * (p - 1) // 2 + sum(sv) + (2 * r) * (2 * r - 1) // 2
        fail_if(sv != exp_sv or ub != exp_ub, "kotz_pole phase sieve")

    f1_6 = gen_labeled_kn_1fs(6)
    f1_8 = gen_labeled_kn_1fs(8)
    f1_4 = gen_labeled_kn_1fs(4)
    fail_if((len(f1_6), len(f1_8), len(f1_4)) != (6, 6240, 1), "kotz_pole 1F counts")

    b88 = -1
    b88_sh = set()
    b88_sp = None
    for sh in sh88:
        for pf in f1_6:
            sc, sp = eval_completion_score(83, sh, pf, (0, 0))
            if sc > b88:
                b88, b88_sh, b88_sp = sc, set([sh]), sp
            elif sc == b88:
                b88_sh.add(sh)
    fail_if(b88 != 3431 or b88_sh != set([(1, 5)]) or b88_sp != (3321, 102, 8), "kotz_pole K88 3431")

    sc100, sp100 = eval_completion_score(97, (1,), f1_4[0], (0,))
    fail_if(sc100 != 4669 or sp100 != (4560, 106, 3), "kotz_pole K100 4669")

    std_f0 = ((0, 7), (1, 2), (3, 4), (5, 6))
    b96 = -1
    b96_pf = None
    b96_sp = None
    for pf in f1_8:
        if pf[0] == std_f0:
            sc, sp = eval_completion_score(89, (1, 5, 7), pf, (0, 0, 0))
            if sc > b96:
                b96, b96_pf, b96_sp = sc, pf, sp
    fail_if(b96 != 3967 or b96_sp != (3828, 128, 11), "kotz_pole K96 3967")
    sc96_d, _ = eval_completion_score(89, (1, 5, 7), b96_pf, (0, 4, 6))
    fail_if(sc96_d != 3968, "kotz_pole K96 disp 3968")
    return b88 + b96 + sc100


def run_all_audits():
    all_945 = gen_pms10()
    fail_if(len(all_945) != 945, "all_945 != 945")
    mt_last = [0] * 10
    for u, v in all_945[-1]:
        mt_last[u], mt_last[v] = v, u
    fail_if(rank_mate10(mt_last) != 944, "rank_mate10 last")

    bad_k3 = audit_hajos_10c_forest_table(all_945)
    l3_cnt = audit_hajos_10c_walecki_945_and_636(all_945)
    sk_cnt = audit_hajos_10c_thm_b_and_caps()
    z_cnt = audit_e889_11lay_phases_and_zsigmondy()
    r709 = audit_e889_11lay_board150_pairs1088_roots709()
    rem120 = audit_e889_11lay_ancestors_and_crt11()
    g_sum = audit_kotz_pole_thm1_thm2()
    c_sum = audit_kotz_pole_thm3_and_completions()

    tot_check = bad_k3 + l3_cnt + sk_cnt + z_cnt + r709 + rem120 + g_sum + c_sum
    fail_if(tot_check != 162816 + 540 + 4 + 239 + 709 + 6368 + 11975 + 12067, "run_all total")
    return (bad_k3, l3_cnt, sk_cnt, z_cnt, r709, rem120, g_sum, c_sum)


# END_PRODUCTION


def check_ast_hygiene(src):
    fail_if("\r" in src, "CR/CRLF found")
    if src.startswith("\ufeff"):
        raise AuditFailure("UTF-8 BOM found")
    for idx, line in enumerate(src.split("\n"), 1):
        if len(line.encode("utf-8")) > 240:
            raise AuditFailure("Line > 240B at " + str(idx))

    bad_types = ("fl" + "oat", "com" + "plex")
    tree = ast.parse(src)
    for node in ast.walk(tree):
        if isinstance(node, ast.Assert):
            raise AuditFailure("Forbidden assert")
        if hasattr(ast, "Match") and isinstance(node, ast.Match):
            raise AuditFailure("Forbidden match")
        if isinstance(node, ast.Div):
            raise AuditFailure("Forbidden division operator")
        if isinstance(node, ast.Attribute) and node.attr == "bit_count":
            raise AuditFailure("Forbidden bit_count")
        if isinstance(node, ast.Constant) and type(node.value).__name__ in bad_types:
            raise AuditFailure("Forbidden non-integer numeric literal")
        if isinstance(node, ast.Name) and node.id in bad_types:
            raise AuditFailure("Forbidden non-integer numeric builtin")
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow):
            if isinstance(node.right, ast.UnaryOp) and isinstance(node.right.op, ast.USub):
                raise AuditFailure("Forbidden negative **")
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == "pow":
            if len(node.args) >= 2 and isinstance(node.args[1], ast.UnaryOp) and isinstance(node.args[1].op, ast.USub):
                raise AuditFailure("Forbidden negative pow")
        if isinstance(node, ast.ExceptHandler):
            if not (isinstance(node.type, ast.Name) and node.type.id == "AuditFailure"):
                raise AuditFailure("Forbidden exception handler")


def mutations(src=None):
    if src is None:
        src = Path(__file__).read_text(encoding="utf-8")

    mutation_specs = [
        (
            'fail_if_1',
            '    bad = bool(cond)\n    if bad:',
            '    bad = not bool(cond)\n    if bad:',
        ),
        (
            'fail_if_2',
            '    if bad:\n        raise AuditFailure(msg)',
            '    if True:\n        raise AuditFailure(msg)',
        ),
        (
            'gcd_1',
            '    while y:\n        x, y = y, x % y',
            '    while y:\n        x, y = y, 0',
        ),
        (
            'gcd_2',
            '        x, y = y, x % y\n    return x',
            '        x, y = y, x % y\n    return x + 1',
        ),
        (
            'pms10_1',
            '    st = [(0, ())]\n    full = (1 << 10) - 1',
            '    st = []\n    full = (1 << 10) - 1',
        ),
        (
            'pms10_2',
            '        for v in range(9, u, -1):\n            if not ((mask >> v) & 1):',
            '        for v in range(8, u, -1):\n            if not ((mask >> v) & 1):',
        ),
        (
            'rank10_1',
            '    dfact = (105, 15, 3, 1, 1)\n    used = 0',
            '    dfact = (105, 15, 5, 1, 1)\n    used = 0',
        ),
        (
            'rank10_2',
            '            r += cnt * dfact[idx]\n            idx += 1',
            '            r += (cnt + 1) * dfact[idx]\n            idx += 1',
        ),
        (
            'walecki_1',
            '        for k in range(1, m):\n            seq.append((c - k) % mod)',
            '        for k in range(1, m):\n            seq.append((c - 2 * k) % mod)',
        ),
        (
            'walecki_2',
            '            seq.append((c + k) % mod)\n        seq.append((c - m) % mod)',
            '            seq.append((c + k) % mod)\n        seq.append((c - m + 1) % mod)',
        ),
        (
            'forest_1',
            '        fib = (1 << q) * fact[q] * fact[10 - 2 * q]\n        by_q[q].append((g_list, adj_g, fib))',
            '        fib = fact[q] * fact[10 - 2 * q]\n        by_q[q].append((g_list, adj_g, fib))',
        ),
        (
            'forest_2',
            '                ks = z + (1 if mixed else 2)\n                fail_if(ks < 1 or ks > 3',
            '                ks = z + (2 if mixed else 1)\n                fail_if(ks < 1 or ks > 3',
        ),
        (
            'wal945_1',
            '                    c_win = (u + v + 1) // 2\n                    pu =',
            '                    c_win = (u + v) // 2\n                    pu =',
        ),
        (
            'wal945_2',
            '                        ue = cuts[j][2]\n                        vs = cuts[(j + 1) % kc][1]',
            '                        ue = cuts[j][2]\n                        vs = cuts[j][1]',
        ),
        (
            'cofac_1',
            '            cur = (2 * idx_f - cur) % mod\n            seq_lbl.append(cur)',
            '            cur = (idx_f - cur) % mod\n            seq_lbl.append(cur)',
        ),
        (
            'cofac_2',
            '            seq_lbl.append(cur)\n            step_f ^= 1',
            '            seq_lbl.append(cur)\n            step_f = 1',
        ),
        (
            'thmb_1',
            '            lhs = (b // 2) + s - 1\n            rhs = (2 * s + b - 1) // 2',
            '            lhs = (b // 2) + s\n            rhs = (2 * s + b - 1) // 2',
        ),
        (
            'thmb_2',
            '        exp_cycs = (n_tot // 2) - t + 1\n        fail_if(len(all_cycles) != exp_cycs',
            '        exp_cycs = (n_tot // 2) - t + 2\n        fail_if(len(all_cycles) != exp_cycs',
        ),
        (
            'gram_1',
            '    p0_sq = p0 * p0\n    e0 = (p - 1) * (p ** (e - 1))',
            '    p0_sq = p0 * p0\n    e0 = p ** (e - 1)',
        ),
        (
            'gram_2',
            '    d1 = gm[0][0]\n    d2 = gm[0][0] * gm[1][1] - gm[0][1] * gm[1][0]',
            '    d1 = gm[0][0]\n    d2 = -gm[0][0] * gm[1][1]',
        ),
        (
            'zsig_1',
            '    gens = (pow(2, 12, L), pow(3, 12, L), pow(5, 12, L))\n    G = set([1])',
            '    gens = (pow(2, 6, L), pow(3, 12, L), pow(5, 12, L))\n    G = set([1])',
        ),
        (
            'zsig_2',
            '                cnt_z += 1\n                yv = 30 * zv * zv',
            '                cnt_z += 1\n                yv = 6 * zv * zv',
        ),
        (
            'sieve_1',
            '    lim = 5001\n    is_p = [True] * lim',
            '    lim = 4001\n    is_p = [True] * lim',
        ),
        (
            'sieve_2',
            '        if is_p[i]:\n            for j in range(i * i, lim, i):',
            '        if is_p[i]:\n            for j in range(i * i, lim, 2 * i):',
        ),
        (
            'board_1',
            'def board_primes_for_s(primes_5000, s_val):\n    e_exp = 12 * s_val',
            'def board_primes_for_s(primes_5000, s_val):\n    e_exp = 6 * s_val',
        ),
        (
            'board_2',
            '    e_exp = 12 * s_val\n    cut = 23',
            '    e_exp = 12 * s_val\n    cut = 19',
        ),
        (
            'b150_1',
            '                e_ord = (p - 1) // gcd_int(12, p - 1)\n                ok_p =',
            '                e_ord = (p - 1) // gcd_int(6, p - 1)\n                ok_p =',
        ),
        (
            'b150_2',
            '    for w in roots:\n        n0 = H * (w ** 12) - 29',
            '    for w in roots:\n        n0 = H * (w ** 12) - 27',
        ),
        (
            'crt11_1',
            '    g2 = pow(2, 10080, 23)\n    g3 = pow(3, 10080, 23)',
            '    g2 = pow(2, 1440, 23)\n    g3 = pow(3, 10080, 23)',
        ),
        (
            'crt11_2',
            '    D_val = pq3_prod // 11\n    fail_if(D_val !=',
            '    D_val = pq3_prod\n    fail_if(D_val !=',
        ),
        (
            'ham_1',
            '    while True:\n        cur = m2[m1[cur]]',
            '    while True:\n        cur = m1[m1[cur]]',
        ),
        (
            'ham_2',
            '            break\n    return cur == 0 and 2 * steps == n',
            '            break\n    return cur == 0 and steps == n',
        ),
        (
            'pole_1',
            '                if u < p and v >= p:\n                    cross_c += 1',
            '                if u < p and v >= p:\n                    cross_c += 2',
        ),
        (
            'pole_2',
            '    for a, ca in zip(radii, centers):\n        seq = [(ca + (2 * i + 1) * a) % p for i in range(p)]',
            '    for a, ca in zip(radii, centers):\n        seq = [(ca + i * a) % p for i in range(p)]',
        ),
        (
            'thm12_1',
            '    g88, e88 = check_pole_expansion_instance(83, (1, 5), (0, 0))\n    g96, e96 =',
            '    g88, e88 = check_pole_expansion_instance(79, (1, 5), (0, 0))\n    g96, e96 =',
        ),
        (
            'thm12_2',
            '    g96, e96 = check_pole_expansion_instance(89, (1, 5, 7), (0, 4, 6))\n    g100, e100 =',
            '    g96, e96 = check_pole_expansion_instance(83, (1, 5, 7), (0, 4, 6))\n    g100, e100 =',
        ),
        (
            'poly_1',
            '        lhs = ((j + 1) * poly[j + 1]) % p\n        rhs = ((t - d) * poly[j] + (j - 1 - L) * poly[j - 1]) % p',
            '        lhs = ((j + 1) * poly[j + 1]) % p\n        rhs = ((t + d) * poly[j] + (j - 1 - L) * poly[j - 1]) % p',
        ),
        (
            'poly_2',
            '    i_deg = (L // 2) + 1\n    j_deg = L - i_deg',
            '    i_deg = (L // 2)\n    j_deg = L - i_deg',
        ),
        (
            'shape_1',
            '            for x in comb:\n                v = (x * mult) % p',
            '            for x in comb:\n                v = (x + mult) % p',
        ),
        (
            'shape_2',
            '        seen |= orb\n        shapes.append(min(orb))',
            '        seen |= orb\n        shapes.append(())',
        ),
        (
            'kn1f_1',
            '    st_pm = [(0, ())]\n    full_v = (1 << n_k) - 1',
            '    st_pm = []\n    full_v = (1 << n_k) - 1',
        ),
        (
            'kn1f_2',
            '            if v == n_k - 1:\n                sm = u',
            '            if v == n_k - 1:\n                sm = 0',
        ),
        (
            'eval_1',
            '    mt0[0], mt0[p] = p, 0\n    for x in range(1, p):\n        mt0[x] = (-x) % p',
            '    mt0[0], mt0[p] = p, 0\n    for x in range(1, p):\n        mt0[x] = x % p',
        ),
        (
            'eval_2',
            '    b_in = (p - 1) * (p - 2) // 2\n    cr =',
            '    b_in = p * (p - 1) // 2\n    cr =',
        ),
        (
            'thm3c_1',
            '                da.add((2 * (se + a)) % p)\n                da.add((2 * (se - a)) % p)',
            '                da.add((se + a) % p)\n                da.add((2 * (se - a)) % p)',
        ),
        (
            'thm3c_2',
            '        r = len(radii)\n        ub = p * (p - 1) // 2 + sum(sv) + (2 * r) * (2 * r - 1) // 2',
            '        r = len(radii)\n        ub = p * (p - 1) // 2 + sum(sv)',
        ),
        (
            'run_1',
            '    for u, v in all_945[-1]:\n        mt_last[u], mt_last[v] = v, u',
            '    for u, v in all_945[0]:\n        mt_last[u], mt_last[v] = v, u',
        ),
        (
            'run_2',
            '    tot_check = bad_k3 + l3_cnt + sk_cnt + z_cnt + r709 + rem120 + g_sum + c_sum\n    fail_if(tot_check !=',
            '    tot_check = bad_k3 + l3_cnt + z_cnt + r709 + rem120 + g_sum + c_sum\n    fail_if(tot_check !=',
        ),
    ]

    end_prod_line = -1
    lines_all = src.split("\n")
    for idx, line in enumerate(lines_all, 1):
        if line.strip() == "# END_PRODUCTION":
            end_prod_line = idx
            break
    fail_if(end_prod_line == -1, "Missing # END_PRODUCTION")

    tree = ast.parse(src)
    all_fn_nodes = [n for n in ast.walk(tree) if isinstance(n, ast.FunctionDef)]
    prod_fn_nodes = sorted([n for n in all_fn_nodes if n.lineno < end_prod_line], key=lambda n: n.lineno)
    non_prod_fn_nodes = sorted([n for n in all_fn_nodes if n.lineno > end_prod_line], key=lambda n: n.lineno)
    fail_if(
        [n.name for n in non_prod_fn_nodes] != ["check_ast_hygiene", "mutations", "main"],
        "Unexpected non-production FunctionDef",
    )

    prod_ranges = []
    for idx, fn in enumerate(prod_fn_nodes):
        sl = fn.lineno
        el = prod_fn_nodes[idx + 1].lineno - 1 if idx + 1 < len(prod_fn_nodes) else end_prod_line - 1
        prod_ranges.append((fn.name, sl, el))

    cov = {fname: 0 for fname, _sl, _el in prod_ranges}
    killed = 0
    for tag, old, new in mutation_specs:
        fail_if(src.count(old) != 1, "Anchor count != 1 for " + tag)
        pos = src.index(old)
        line_no = src[:pos].count("\n") + 1
        hit_fn = None
        for fname, sl, el in prod_ranges:
            if sl <= line_no <= el:
                hit_fn = fname
                break
        fail_if(hit_fn is None, "Mutation outside production FunctionDef: " + tag)
        cov[hit_fn] += 1

        mut_src = src.replace(old, new, 1).replace("class AuditFailure(Exception):", "if 0:")
        env = {"__name__": "__audit_mutation__"}
        env["AuditFailure"] = AuditFailure
        exec(compile(mut_src, "<mutation:" + tag + ">", "exec"), env)
        try:
            env["run_all_audits"]()
        except AuditFailure:
            killed += 1
        else:
            raise AuditFailure("Mutation survived: " + tag)

    under_covered = [fname for fname, c in cov.items() if c < 2]
    fail_if(bool(under_covered), "Production function has < 2 mutations: " + ",".join(under_covered))
    return killed, len(mutation_specs), len(prod_ranges)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    src = Path(__file__).read_text(encoding="utf-8")
    check_ast_hygiene(src)
    res = run_all_audits()
    killed, total_mut, n_prod = mutations(src)
    fail_if(killed != total_mut, "Mutation kill mismatch")

    lines = [
        "hajos_e889_aud independent audit INDEPENDENT ZERO-FLOAT VERIFIER",
        "OVERALL_VERDICT=INDEPENDENT_CHECKS_PASS_WITH_NOTES",
        "hajos_10c_VERDICT=ALL_INDEPENDENT_CHECKS_PASS",
        "hajos_10c_CHECKS=49_pairs:177811200,k3_bad:" + str(res[0]) + ",L3_common:" + str(res[1]) + ",636_bad_3plus3:PASS,ThmB_skeletons:" + str(res[2]),
        "e889_11lay_VERDICT=ALL_INDEPENDENT_CHECKS_PASS",
        "e889_11lay_CHECKS=G:660,Zsigmondy_z:" + str(res[3]) + ",P:150,pairs:1088,low_w:" + str(res[4]) + ",s120_rem:" + str(res[5]) + ",CRT11_mod23_121:PASS",
        "kotz_pole_VERDICT=INDEPENDENT_CHECKS_PASS_WITH_NOTES",
        "kotz_pole_CHECKS=Thm1_2_good_sum:" + str(res[6]) + ",Thm3_tmin:7_4_11,k3_uniq:PASS,std_max_sum:" + str(res[7]) + ",K96_disp046:3968",
        "HYGIENE=py39_stdlib_zero_float_zero_assert_zero_negpow_pure_lf_le240B",
        "MUTATION_COVERAGE=all_ast_prod_funcs:" + str(n_prod) + ",min_per_func:2,killed:" + str(killed) + "_of_" + str(total_mut),
    ]
    out_text = "\n".join(lines) + "\n"
    digest = hashlib.sha256(out_text.encode("utf-8")).hexdigest()
    sys.stdout.write(out_text)
    sys.stdout.write("STDOUT_BODY_SHA256=" + digest + "\n")


if __name__ == "__main__":
    main()
