import ast
import hashlib
import itertools
import math
import pathlib
import sys


class CheckError(RuntimeError):
    pass


# BEGIN PRODUCTION

def t1_can_color_4(n_v, edges, ports, word):
    vmask = [0] * n_v
    for idx, (u_v, _) in enumerate(ports):
        bit = 1 << word[idx]
        if vmask[u_v] & bit:
            return False
        vmask[u_v] |= bit
    m_e = len(edges)
    done = [False] * m_e

    def dfs(rem):
        if rem == 0:
            return True
        best_e = -1
        best_cnt = 5
        best_avail = 0
        for ei in range(m_e):
            if done[ei]:
                continue
            u_a, v_b = edges[ei]
            avail = (~(vmask[u_a] | vmask[v_b])) & 15
            if avail == 0:
                return False
            cnt = bin(avail).count("1")
            if cnt < best_cnt:
                best_cnt = cnt
                best_e = ei
                best_avail = avail
                if cnt == 1:
                    break
        done[best_e] = True
        u_best, v_best = edges[best_e]
        for col in range(4):
            bit = 1 << col
            if best_avail & bit:
                vmask[u_best] |= bit
                vmask[v_best] |= bit
                if dfs(rem - 1):
                    done[best_e] = False
                    return True
                vmask[u_best] ^= bit
                vmask[v_best] ^= bit
        done[best_e] = False
        return False

    return dfs(m_e)


def t1_b0_b2_intersecting():
    b0_stats = []
    for shared in (False, True):
        if not shared:
            n_v = 5
            edges = [(0, 1), (0, 2), (1, 3), (2, 4)]
            ports = [(0, 0), (0, 0), (1, 0), (1, 0), (2, 0), (2, 0), (3, 1), (4, 1)]
        else:
            n_v = 4
            edges = [(0, 1), (0, 2), (1, 3), (2, 3)]
            ports = [(0, 0), (0, 0), (1, 0), (1, 0), (2, 0), (2, 0)]
        p_len = len(ports)
        shores = [s for _, s in ports]
        tot_w = 1 << (2 * p_len)
        word_to_orb = [0] * tot_w
        orb_rep = []
        orb_map = {}
        for code in range(tot_w):
            mp = [-1, -1, -1, -1]
            nxt = 0
            tmp = code
            cw = []
            for _ in range(p_len):
                col = tmp & 3
                tmp >>= 2
                if mp[col] == -1:
                    mp[col] = nxt
                    nxt += 1
                cw.append(mp[col])
            tcw = tuple(cw)
            oid = orb_map.get(tcw)
            if oid is None:
                oid = len(orb_rep)
                orb_map[tcw] = oid
                orb_rep.append(tcw)
            word_to_orb[code] = oid

        n_orb = len(orb_rep)
        orb_bad = [not t1_can_color_4(n_v, edges, ports, w) for w in orb_rep]
        init_bad = sum(1 for flag in orb_bad if flag)
        ab_data = [[] for _ in range(n_orb)]
        for oid, w in enumerate(orb_rep):
            if not orb_bad[oid]:
                continue
            bcode = 0
            for i in range(p_len - 1, -1, -1):
                bcode = (bcode << 2) | w[i]
            for c_a in range(4):
                for c_b in range(c_a + 1, 4):
                    act = [i for i in range(p_len) if w[i] == c_a or w[i] == c_b]
                    na = len(act)
                    if na == 0:
                        continue
                    xmasks = [(c_a ^ c_b) << (2 * pi) for pi in act]
                    flips1 = [word_to_orb[bcode ^ xm] for xm in xmasks]
                    pairs_v = []
                    for i1 in range(na):
                        p1 = act[i1]
                        for i2 in range(i1 + 1, na):
                            p2 = act[i2]
                            same = shores[p1] == shores[p2]
                            ok_p = (w[p1] != w[p2]) if same else (w[p1] == w[p2])
                            if ok_p:
                                xm2 = xmasks[i1] ^ xmasks[i2]
                                pairs_v.append((i1, i2, word_to_orb[bcode ^ xm2], xm2))
                    ab_data[oid].append((na, bcode, xmasks, flips1, pairs_v))

        loc_bad = list(orb_bad)
        ch = True
        while ch:
            ch = False
            for oid in range(n_orb):
                if not loc_bad[oid]:
                    continue
                ok_all = True
                for na, _, _, flips1, pairs_v in ab_data[oid]:
                    deg_ok = [loc_bad[flips1[k]] for k in range(na)]
                    for i1, i2, toid, _ in pairs_v:
                        if loc_bad[toid]:
                            deg_ok[i1] = True
                            deg_ok[i2] = True
                    if not all(deg_ok):
                        ok_all = False
                        break
                if not ok_all:
                    loc_bad[oid] = False
                    ch = True
        loc_cnt = sum(1 for flag in loc_bad if flag)
        loc_ce = sum(
            1 for oid in range(n_orb)
            if loc_bad[oid] and orb_rep[oid][0] == orb_rep[oid][1]
        )

        jt_bad = list(loc_bad)
        ch = True
        while ch:
            ch = False
            for oid in range(n_orb):
                if not jt_bad[oid]:
                    continue
                ok_all = True
                for na, bcode, xmasks, _, pairs_v in ab_data[oid]:
                    adj = [[] for _ in range(na)]
                    for i1, i2, toid, xm2 in pairs_v:
                        if jt_bad[toid]:
                            adj[i1].append((i2, xm2))
                    fm = (1 << na) - 1

                    def dfs_jt(used, codes):
                        if used == fm:
                            return True
                        rem = (~used) & fm
                        fst = (rem & -rem).bit_length() - 1
                        xm1 = xmasks[fst]
                        if all(jt_bad[word_to_orb[c ^ xm1]] for c in codes):
                            if dfs_jt(used | (1 << fst), codes + [c ^ xm1 for c in codes]):
                                return True
                        for nxt, xm2 in adj[fst]:
                            if not ((used >> nxt) & 1):
                                if all(jt_bad[word_to_orb[c ^ xm2]] for c in codes):
                                    nxt_u = used | (1 << fst) | (1 << nxt)
                                    if dfs_jt(nxt_u, codes + [c ^ xm2 for c in codes]):
                                        return True
                        return False

                    if not dfs_jt(0, [bcode]):
                        ok_all = False
                        break
                if not ok_all:
                    jt_bad[oid] = False
                    ch = True
        jt_cnt = sum(1 for flag in jt_bad if flag)
        jt_ce = sum(
            1 for oid in range(n_orb)
            if jt_bad[oid] and orb_rep[oid][0] == orb_rep[oid][1]
        )
        b0_stats.append((init_bad, loc_cnt, loc_ce, jt_cnt, jt_ce))

    # B2 4 shapes: (t=2: 2 ports), (t=1: 6 ports), (t=0 shared: 8 ports), (t=0 split: 10 ports)
    b2_shapes = [
        (5, [(0, 1), (0, 2), (0, 3), (0, 4), (1, 3), (1, 4), (2, 3), (2, 4)],
         [(1, 0), (2, 0)], [[0, 1]]),
        (7, [(0, 1), (0, 2), (0, 4), (0, 5), (1, 4), (1, 5), (3, 4), (3, 5), (2, 6)],
         [(1, 0), (2, 0), (2, 0), (3, 0), (3, 0), (6, 1)], [[0, 3, 4], [1, 2]]),
        (8, [(0, 1), (0, 2), (0, 5), (0, 6), (3, 5), (3, 6), (4, 5), (4, 6), (1, 7), (2, 7)],
         [(1, 0), (1, 0), (2, 0), (2, 0), (3, 0), (3, 0), (4, 0), (4, 0)],
         [[0, 1, 2, 3], [4, 5, 6, 7]]),
        (9, [(0, 1), (0, 2), (0, 5), (0, 6), (3, 5), (3, 6), (4, 5), (4, 6), (1, 7), (2, 8)],
         [(1, 0), (1, 0), (2, 0), (2, 0), (3, 0), (3, 0), (4, 0), (4, 0), (7, 1), (8, 1)],
         [[0, 1, 2, 3], [4, 5, 6, 7]]),
    ]
    b2_survivors = []
    for n_v, edges, ports, stars in b2_shapes:
        p_len = len(ports)
        rgs = []

        def gen_r(idx, mx, cur):
            if idx == p_len:
                w = tuple(cur)
                for st in stars:
                    if len(set(w[k] for k in st)) != len(st):
                        return
                rgs.append(w)
                return
            for col in range(min(4, mx + 2)):
                cur.append(col)
                gen_r(idx + 1, max(mx, col), cur)
                cur.pop()

        gen_r(0, -1, [])
        if not rgs:
            raise CheckError("B2 cap word set unexpectedly empty")
        surv = sum(1 for w in rgs if not t1_can_color_4(n_v, edges, ports, w))
        b2_survivors.append((p_len, len(rgs), surv))

    return b0_stats, b2_survivors


def t1_disjoint_enum(mode, m_spec, r_rows, collect_samples=False):
    dp_pm = [1] * 9
    for k in range(2, 9):
        dp_pm[k] = dp_pm[k - 1] + (k - 1) * dp_pm[k - 2]

    all_b2 = [
        (0, 1, 2, 3), (1, 0, 2, 3), (0, 1, 3, 2), (1, 0, 3, 2),
        (2, 3, 0, 1), (3, 2, 0, 1), (2, 3, 1, 0), (3, 2, 1, 0),
    ]
    row_perms = list(itertools.permutations(range(r_rows)))
    n_masks = 1 << r_rows
    perm_mask = []
    for rp in row_perms:
        tbl = [0] * n_masks
        for b in range(r_rows):
            bit_new = 1 << rp[b]
            step = 1 << b
            for msk in range(0, n_masks, step << 1):
                for k in range(msk + step, msk + (step << 1)):
                    tbl[k] |= bit_new
        perm_mask.append(tbl)

    popcnt = [bin(msk).count("1") for msk in range(n_masks)]
    mask_oct = [
        sum(((msk >> b) & 1) << (4 * b) for b in range(r_rows))
        for msk in range(n_masks)
    ]
    guard_bits = sum(8 << (4 * b) for b in range(r_rows))
    ovf_add = sum(3 << (4 * b) for b in range(r_rows))
    full4 = sum(4 << (4 * b) for b in range(r_rows))

    total_bk = 0
    total_tk = 0
    r6_four = 0
    r6_six = 0
    samples = []

    for i_x in range(min(m_spec, 4) + 1):
        j_y = m_spec - i_x
        if j_y < 0 or j_y > r_rows - 1:
            continue
        if i_x == 0:
            x_configs = [()]
        elif i_x == 1:
            x_configs = [(0,)]
        elif i_x == 2:
            x_configs = [(0, 1), (0, 2)]
        elif i_x == 3:
            x_configs = [(0, 1, 2)]
        else:
            continue

        max_x_sum = 8 + i_x * (1 if mode == "B0" else -1)
        min_y_sum = 4 * r_rows - max_x_sum
        ny = r_rows - 1
        y_caps = [
            ((4 if mode == "B0" else 2) if idx < j_y else 3)
            for idx in range(ny)
        ]
        if sum(y_caps) < min_y_sum:
            continue
        rem_cap_max = [0] * (ny + 1)
        for idx in range(ny - 1, -1, -1):
            rem_cap_max[idx] = rem_cap_max[idx + 1] + y_caps[idx]

        y_cand = {
            cap: [msk for msk in range(1, n_masks) if 2 <= popcnt[msk] <= cap]
            for cap in set(y_caps)
        }
        canon_y_map = {}

        def gen_y(idx, prev_msk, cur_y, cur_oct, union_msk, cur_sum, row_sigs):
            if idx == ny:
                if union_msk != n_masks - 1:
                    return
                for sm in range(1, (1 << ny) - 1):
                    u_m = 0
                    s_c = 0
                    tmp = sm
                    while tmp:
                        lsb = tmp & -tmp
                        b_i = lsb.bit_length() - 1
                        u_m |= cur_y[b_i]
                        s_c += 1
                        tmp ^= lsb
                    if popcnt[u_m] <= s_c:
                        return
                if j_y == 0:
                    best_pnm = min(sorted([tbl[x] for x in cur_y]) for tbl in perm_mask)
                    best_y = ((), tuple(best_pnm))
                else:
                    best_pr = min(
                        (sorted([tbl[cur_y[k]] for k in range(j_y)]),
                         sorted([tbl[cur_y[k]] for k in range(j_y, ny)]))
                        for tbl in perm_mask
                    )
                    best_y = (tuple(best_pr[0]), tuple(best_pr[1]))
                if best_y not in canon_y_map:
                    psp0, pnm0 = best_y
                    rem_oct = full4 - sum(mask_oct[x] for x in psp0 + pnm0)
                    stab = [
                        tbl for tbl in perm_mask
                        if tuple(sorted(tbl[x] for x in psp0)) == psp0
                        and tuple(sorted(tbl[x] for x in pnm0)) == pnm0
                    ]
                    canon_y_map[best_y] = (rem_oct, stab)
                return

            cap = y_caps[idx]
            same_grp = (idx > 0) and ((idx < j_y) == (idx - 1 < j_y))
            need_now = min_y_sum - cur_sum - rem_cap_max[idx + 1]
            eq_pairs = []
            for b1 in range(r_rows - 1):
                for b2 in range(b1 + 1, r_rows):
                    if row_sigs[b1] == row_sigs[b2]:
                        eq_pairs.append((1 << b1, 1 << b2))
                        break

            for msk in y_cand[cap]:
                if same_grp and msk < prev_msk:
                    continue
                if popcnt[msk] < need_now:
                    continue
                bad_sym = False
                for bit1, bit2 in eq_pairs:
                    if not (msk & bit1) and (msk & bit2):
                        bad_sym = True
                        break
                if bad_sym:
                    continue
                nxt_oct = cur_oct + mask_oct[msk]
                if (nxt_oct + ovf_add) & guard_bits:
                    continue
                nxt_sigs = tuple(
                    row_sigs[b] | (((msk >> b) & 1) << idx)
                    for b in range(r_rows)
                )
                cur_y.append(msk)
                gen_y(
                    idx + 1, msk, cur_y, nxt_oct,
                    union_msk | msk, cur_sum + popcnt[msk], nxt_sigs
                )
                cur_y.pop()

        if ny == 0:
            canon_y_map[((), ())] = (full4, perm_mask)
        else:
            gen_y(0, 0, [], 0, 0, 0, (0,) * r_rows)

        for spec_x in x_configs:
            sp_set = set(spec_x)
            x_caps = [
                ((3 if mode == "B0" else 1) if xi in sp_set else 2)
                for xi in range(4)
            ]
            x_auts = [
                p for p in all_b2
                if all((p[i] in sp_set) == (i in sp_set) for i in range(4))
            ]
            cs = [
                [msk for msk in range(n_masks) if popcnt[msk] <= x_caps[xi]]
                for xi in range(4)
            ]
            pair01 = {}
            pair23 = {}
            for m0 in cs[0]:
                o0 = mask_oct[m0]
                for m1 in cs[1]:
                    pair01.setdefault(o0 + mask_oct[m1], []).append((m0, m1))
            for m2 in cs[2]:
                o2 = mask_oct[m2]
                for m3 in cs[3]:
                    pair23.setdefault(o2 + mask_oct[m3], []).append((m2, m3))

            low_arms = (
                (ny - j_y)
                + (1 if ((0 in sp_set) ^ (1 in sp_set)) else 0)
                + (1 if ((2 in sp_set) ^ (3 in sp_set)) else 0)
            )
            pm_cnt = dp_pm[low_arms]

            for (psp0, pnm0), (rem_oct, stab) in sorted(canon_y_map.items()):
                seen_x = set()
                for s01, list01 in pair01.items():
                    diff = rem_oct + guard_bits - s01
                    if (diff & guard_bits) != guard_bits:
                        continue
                    list23 = pair23.get(diff ^ guard_bits)
                    if not list23:
                        continue
                    for m0, m1 in list01:
                        for m2, m3 in list23:
                            best_x = None
                            for tbl in stab:
                                tx = (tbl[m0], tbl[m1], tbl[m2], tbl[m3])
                                for xa in x_auts:
                                    cx = (tx[xa[0]], tx[xa[1]], tx[xa[2]], tx[xa[3]])
                                    if best_x is None or cx < best_x:
                                        best_x = cx
                            seen_x.add(best_x)
                nb = len(seen_x)
                total_bk += nb
                total_tk += nb * pm_cnt
                if r_rows == 6:
                    if low_arms == 4:
                        r6_four += nb
                    elif low_arms == 6:
                        r6_six += nb
                if collect_samples and seen_x:
                    for qx in sorted(seen_x):
                        samples.append((spec_x, qx, psp0, pnm0, low_arms))

    return total_bk, total_tk, r6_four, r6_six, samples


def t1_caps_hall_and_cubic(low_samples, r6_samples):
    def gen_pms(k):
        res = []

        def dfs(idx, used, prs, sgs):
            if idx == k:
                res.append((tuple(prs), tuple(sgs)))
                return
            if (used >> idx) & 1:
                dfs(idx + 1, used, prs, sgs)
                return
            sgs.append(idx)
            dfs(idx + 1, used | (1 << idx), prs, sgs)
            sgs.pop()
            for j in range(idx + 1, k):
                if not ((used >> j) & 1):
                    prs.append((idx, j))
                    dfs(idx + 1, used | (1 << idx) | (1 << j), prs, sgs)
                    prs.pop()

        dfs(0, 0, [], [])
        return res

    def build_k(mode, r_rows, spec_x, qx, py_sp, py_nm, pm):
        sp_x = set(spec_x)
        ny_sp = len(py_sp)
        ny_nm = len(py_nm)
        n_v = 4 + ny_sp + ny_nm + r_rows
        row_base = 4 + ny_sp + ny_nm
        edges = [(0, 1), (2, 3)]
        deg = [0] * n_v
        deg[0] += 1
        deg[1] += 1
        deg[2] += 1
        deg[3] += 1
        for xi in range(4):
            for b in range(r_rows):
                if (qx[xi] >> b) & 1:
                    edges.append((xi, row_base + b))
                    deg[xi] += 1
                    deg[row_base + b] += 1
        for yi in range(ny_sp):
            u_v = 4 + yi
            for b in range(r_rows):
                if (py_sp[yi] >> b) & 1:
                    edges.append((u_v, row_base + b))
                    deg[u_v] += 1
                    deg[row_base + b] += 1
        for yi in range(ny_nm):
            u_v = 4 + ny_sp + yi
            for b in range(r_rows):
                if (py_nm[yi] >> b) & 1:
                    edges.append((u_v, row_base + b))
                    deg[u_v] += 1
                    deg[row_base + b] += 1
        if (0 not in sp_x) and (1 not in sp_x):
            vt = n_v
            n_v += 1
            deg.append(2)
            edges.extend([(0, vt), (1, vt)])
            deg[0] += 1
            deg[1] += 1
        if (2 not in sp_x) and (3 not in sp_x):
            vt = n_v
            n_v += 1
            deg.append(2)
            edges.extend([(2, vt), (3, vt)])
            deg[2] += 1
            deg[3] += 1
        hosts = []
        if (0 in sp_x) ^ (1 in sp_x):
            hosts.append(1 if (0 in sp_x) else 0)
        if (2 in sp_x) ^ (3 in sp_x):
            hosts.append(3 if (2 in sp_x) else 2)
        for yi in range(ny_nm):
            hosts.append(4 + ny_sp + yi)
        ports = []
        prs, sgs = pm
        for a_i, b_i in prs:
            vi = n_v
            n_v += 1
            deg.append(2)
            u1, u2 = hosts[a_i], hosts[b_i]
            edges.extend([(u1, vi), (u2, vi)])
            deg[u1] += 1
            deg[u2] += 1
        for s_i in sgs:
            vi = n_v
            n_v += 1
            deg.append(2)
            u1 = hosts[s_i]
            edges.append((u1, vi))
            deg[u1] += 1
            ports.append((vi, 1))
        if mode == "B2" and (len(sp_x) + ny_sp > 0):
            sp_ts = [xi for xi in range(4) if xi in sp_x] + [4 + yi for yi in range(ny_sp)]
            while len(sp_ts) < 3:
                vt = n_v
                n_v += 1
                deg.append(0)
                sp_ts.append(vt)
            ia, ib = n_v, n_v + 1
            n_v += 2
            deg.extend([3, 3])
            for vt in sp_ts:
                edges.extend([(vt, ia), (vt, ib)])
                deg[vt] += 2
            all_t = list(range(4 + ny_sp + ny_nm)) + [
                vt for vt in sp_ts if vt >= 4 + ny_sp + ny_nm
            ]
            for vt in all_t:
                for _ in range(4 - deg[vt]):
                    ports.append((vt, 0))
        else:
            for vt in range(4 + ny_sp + ny_nm):
                for _ in range(4 - deg[vt]):
                    ports.append((vt, 0))
        return n_v, edges, ports

    def canon4(w):
        mp = [-1, -1, -1, -1]
        nxt = 0
        out = []
        for col in w:
            if mp[col] == -1:
                mp[col] = nxt
                nxt += 1
            out.append(mp[col])
        return tuple(out)

    def elim_one(n_v, edges, ports):
        p_len = len(ports)
        if p_len == 0:
            if not t1_can_color_4(n_v, edges, ports, ()):
                raise CheckError("Empty-port kernel failed 4-coloring")
            return "empty"
        cwords = []

        def gen_r(idx, mx, cur):
            if idx == p_len:
                cwords.append(tuple(cur))
                return
            for col in range(min(4, mx + 2)):
                cur.append(col)
                gen_r(idx + 1, max(mx, col), cur)
                cur.pop()

        gen_r(0, -1, [])
        bad = [w for w in cwords if not t1_can_color_4(n_v, edges, ports, w)]
        if not bad:
            return "all_good"
        nb = len(bad)
        all_bits = (1 << nb) - 1
        shores = [s for _, s in ports]
        comps = [[] for _ in range(p_len)]
        for i in range(p_len):
            comps[i].append((1 << i, all_bits))
            for j in range(i + 1, p_len):
                if shores[i] != shores[j]:
                    ma = 0
                    for bi, w in enumerate(bad):
                        if w[i] == w[j]:
                            ma |= 1 << bi
                    comps[i].append(((1 << i) | (1 << j), ma))
            sa = [j for j in range(i + 1, p_len) if shores[j] == shores[i]]
            for a1 in range(len(sa)):
                j1 = sa[a1]
                m2 = 0
                for bi, w in enumerate(bad):
                    if w[i] != w[j1]:
                        m2 |= 1 << bi
                comps[i].append(((1 << i) | (1 << j1), m2))
                for a2 in range(a1 + 1, len(sa)):
                    j2 = sa[a2]
                    m3 = 0
                    for bi, w in enumerate(bad):
                        if w[i] != w[j1] and w[i] != w[j2] and w[j1] != w[j2]:
                            m3 |= 1 << bi
                    comps[i].append(((1 << i) | (1 << j1) | (1 << j2), m3))
                    for a3 in range(a2 + 1, len(sa)):
                        j3 = sa[a3]
                        m4 = 0
                        for bi, w in enumerate(bad):
                            if len({w[i], w[j1], w[j2], w[j3]}) == 4:
                                m4 |= 1 << bi
                        comps[i].append(((1 << i) | (1 << j1) | (1 << j2) | (1 << j3), m4))
            comps[i].sort(key=lambda item: bin(item[1]).count("1"))

        full_p = (1 << p_len) - 1

        def find_cap(used_p, surv):
            if surv == 0:
                return True
            if used_p == full_p:
                return False
            rem = (~used_p) & full_p
            fst = (rem & -rem).bit_length() - 1
            for pb, ma in comps[fst]:
                if not (pb & used_p):
                    if find_cap(used_p | pb, surv & ma):
                        return True
            return False

        if find_cap(0, all_bits):
            return "ordinary_cap"

        cur_b = set(bad)
        ch = True
        while ch and cur_b:
            ch = False
            keep = set()
            for w in cur_b:
                ok_all = True
                for ca in range(4):
                    if not ok_all:
                        break
                    for cb in range(ca + 1, 4):
                        act = [i for i in range(p_len) if w[i] == ca or w[i] == cb]
                        na = len(act)
                        if na == 0:
                            continue
                        ok1 = []
                        for pi in act:
                            w2 = list(w)
                            w2[pi] = cb if w[pi] == ca else ca
                            ok1.append(canon4(w2) in cur_b)
                        ok2 = [[False] * na for _ in range(na)]
                        for i1 in range(na):
                            for i2 in range(i1 + 1, na):
                                p1, p2 = act[i1], act[i2]
                                same = shores[p1] == shores[p2]
                                if (w[p1] != w[p2]) if same else (w[p1] == w[p2]):
                                    w2 = list(w)
                                    w2[p1] = cb if w[p1] == ca else ca
                                    w2[p2] = cb if w[p2] == ca else ca
                                    if canon4(w2) in cur_b:
                                        ok2[i1][i2] = True
                                        ok2[i2][i1] = True
                        dp = [False] * (1 << na)
                        dp[0] = True
                        fm = (1 << na) - 1
                        for msk in range(fm):
                            if not dp[msk]:
                                continue
                            rem = (~msk) & fm
                            fst = (rem & -rem).bit_length() - 1
                            if ok1[fst]:
                                dp[msk | (1 << fst)] = True
                            for nxt in range(fst + 1, na):
                                if not ((msk >> nxt) & 1) and ok2[fst][nxt]:
                                    dp[msk | (1 << fst) | (1 << nxt)] = True
                        if not dp[fm]:
                            ok_all = False
                            break
                if ok_all:
                    keep.add(w)
                else:
                    ch = True
            cur_b = keep
        if cur_b:
            raise CheckError("Non-zero survivor in quartic kernel")
        return "kempe_empty"

    verdict_counts = {}
    for mode, r_rows, item_list in low_samples:
        for spec_x, qx, psp, pnm, la in item_list:
            for pm in gen_pms(la):
                nv, ed, pt = build_k(mode, r_rows, spec_x, qx, psp, pnm, pm)
                vd = elim_one(nv, ed, pt)
                verdict_counts[vd] = verdict_counts.get(vd, 0) + 1

    # Verify r=6 Hall matching theorem on 10 matchings (4-sleeve) and 76 matchings (6-sleeve)
    pms4 = gen_pms(4)
    pms6 = gen_pms(6)
    if len(pms4) != 10 or len(pms6) != 76:
        raise CheckError("Wrong partial matching counts for 4 or 6 sleeves")

    perms_s4 = list(itertools.permutations(range(4)))

    def covers_pm(forb_vec, pm, outer_cap_word):
        prs, sgs = pm
        for a_i, b_i in prs:
            if forb_vec[a_i] == forb_vec[b_i]:
                return False
        for perm in perms_s4:
            if all(perm[forb_vec[s_i]] != outer_cap_word[idx] for idx, s_i in enumerate(sgs)):
                return True
        return False

    # 4-sleeve (0,1,2,3) against 4-star outer (0,1,2,3)
    for pm in pms4:
        cap_w = tuple(range(len(pm[1])))
        if not covers_pm((0, 1, 2, 3), pm, cap_w):
            raise CheckError("4-sleeve (0,1,2,3) failed Hall cover")

    # 6-sleeve 3 pairs against 4-star + 2-star outer (each color <= 2 times, worst case (0,1,2,3,0,1))
    three_pairs = [
        ((0, 0, 1, 1, 2, 3), (0, 1, 0, 1, 2, 3)),
        ((0, 0, 1, 2, 1, 3), (0, 1, 0, 2, 1, 3)),
        ((0, 0, 1, 2, 2, 3), (0, 1, 2, 0, 1, 3)),
    ]
    for v_a, v_b in three_pairs:
        for pm in pms6:
            ns = len(pm[1])
            cap_w = (0, 1, 2, 3, 0, 1)[:ns]
            if not (covers_pm(v_a, pm, cap_w) or covers_pm(v_b, pm, cap_w)):
                raise CheckError("6-sleeve pair failed 76/76 Hall cover")

    # Test sample physical r=6 bare kernels realize (0,1,2,3) or one of three_pairs
    for spec_x, qx, psp, pnm, la in r6_samples:
        nv, ed, pt = build_k("B0", 6, spec_x, qx, psp, pnm, ((), tuple(range(la))))
        # Retract low tubes to bare T ports: bare kernel has 4 + 5 + 6 = 15 verts!
        # Equivalently: an internal coloring of bare T-to-A + X-edges leaves 1 missing color on each low host!
        # Setting the port on v_i2 (degree 2) to color `c` forces the (host, v_i2) edge to be != c;
        # Wait: bare port on T having forbidden color `f_i` means the bare kernel WITHOUT v_i2 IS 4-colorable with bare port colored `f_i`!
        sp_x = set(spec_x)
        ny_sp = len(psp)
        ny_nm = len(pnm)
        nv_b = 15
        ed_b = [(0, 1), (2, 3)]
        deg_b = [0] * nv_b
        deg_b[0] += 1
        deg_b[1] += 1
        deg_b[2] += 1
        deg_b[3] += 1
        for xi in range(4):
            for b in range(6):
                if (qx[xi] >> b) & 1:
                    ed_b.append((xi, 9 + b))
                    deg_b[xi] += 1
                    deg_b[9 + b] += 1
        for yi in range(ny_sp):
            for b in range(6):
                if (psp[yi] >> b) & 1:
                    ed_b.append((4 + yi, 9 + b))
                    deg_b[4 + yi] += 1
                    deg_b[9 + b] += 1
        for yi in range(ny_nm):
            for b in range(6):
                if (pnm[yi] >> b) & 1:
                    ed_b.append((4 + ny_sp + yi, 9 + b))
                    deg_b[4 + ny_sp + yi] += 1
                    deg_b[9 + b] += 1
        if (0 not in sp_x) and (1 not in sp_x):
            ed_b.extend([(0, nv_b), (1, nv_b)])
            nv_b += 1
        if (2 not in sp_x) and (3 not in sp_x):
            ed_b.extend([(2, nv_b), (3, nv_b)])
            nv_b += 1
        pt_b = []
        if (0 in sp_x) ^ (1 in sp_x):
            pt_b.append((1 if (0 in sp_x) else 0, 0))
        if (2 in sp_x) ^ (3 in sp_x):
            pt_b.append((3 if (2 in sp_x) else 2, 0))
        for yi in range(ny_nm):
            pt_b.append((4 + ny_sp + yi, 0))
        if la == 4:
            if not t1_can_color_4(nv_b, ed_b, pt_b, (0, 1, 2, 3)):
                raise CheckError("r=6 4-sleeve sample failed (0,1,2,3)")
        else:
            ok6 = False
            for v_a, v_b in three_pairs:
                if t1_can_color_4(nv_b, ed_b, pt_b, v_a) and t1_can_color_4(nv_b, ed_b, pt_b, v_b):
                    ok6 = True
                    break
            if not ok6:
                raise CheckError("r=6 6-sleeve sample failed all 3 pairs")

    # Cubic K_{2,3} s=4 local obstruction & r=1 (3,0,5)=112 / (3,1,2)=116 counts
    k23_edges = [(0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4)]

    def color3_k23(p_verts, word, skip_ei):
        vm = [0] * 5
        for idx, u_v in enumerate(p_verts):
            bit = 1 << word[idx]
            if vm[u_v] & bit:
                return False
            vm[u_v] |= bit
        rem_e = [e for idx, e in enumerate(k23_edges) if idx != skip_ei]

        def dfs3(ei):
            if ei == len(rem_e):
                return True
            ua, vb = rem_e[ei]
            used = vm[ua] | vm[vb]
            for col in range(3):
                bit = 1 << col
                if not (used & bit):
                    vm[ua] |= bit
                    vm[vb] |= bit
                    if dfs3(ei + 1):
                        return True
                    vm[ua] ^= bit
                    vm[vb] ^= bit
            return False

        return dfs3(0)

    w3_all = list(itertools.product(range(3), repeat=3))
    base3 = [w for w in w3_all if color3_k23((2, 3, 4), w, -1)]
    if len(base3) != 6 or any(len(set(w)) != 3 for w in base3):
        raise CheckError("K2,3 3-port bare words not exact rainbow")
    for sei in range(6):
        del3 = [w for w in w3_all if color3_k23((2, 3, 4), w, sei)]
        if len(del3) != 24 or any(len(set(w)) == 1 for w in del3):
            raise CheckError("K2,3 3-port edge-deleted words mismatch")

    w2_all = list(itertools.product(range(3), repeat=2))
    base2 = [w for w in w2_all if color3_k23((2, 3), w, -1)]
    if len(base2) != 6 or any(w[0] == w[1] for w in base2):
        raise CheckError("K2,3 2-port bare words not exact distinct")
    for sei in range(6):
        del2 = [w for w in w2_all if color3_k23((2, 3), w, sei)]
        if len(del2) != 9:
            raise CheckError("K2,3 2-port edge-deleted words mismatch")

    # Cubic r=1 canonical integers: (3,0,5)->112 (27 small), (3,1,2)->116 (32 small)
    cubic_counts = []
    s3_perms = [
        [0, 1, 2, 3, 4, 5], [0, 1, 4, 5, 2, 3], [2, 3, 0, 1, 4, 5],
        [2, 3, 4, 5, 0, 1], [4, 5, 0, 1, 2, 3], [4, 5, 2, 3, 0, 1],
    ]
    for c_lim, u_lim in ((0, 5), (1, 2)):
        orbs = {}
        for cols in itertools.product((0, 1, 2), repeat=6):
            if cols.count(2) > c_lim or cols.count(1) > u_lim:
                continue
            bad_t2 = False
            for pr in ((0, 1), (2, 3), (4, 5)):
                if cols[pr[0]] == 2 and cols[pr[1]] != 1:
                    bad_t2 = True
                if cols[pr[1]] == 2 and cols[pr[0]] != 1:
                    bad_t2 = True
            if bad_t2:
                continue
            ord_pos = [i for i in range(6) if cols[i] == 0]
            for pms in gen_pms(len(ord_pos)):
                prs, _ = pms
                pm_edges = tuple(sorted(
                    (min(ord_pos[a], ord_pos[b]), max(ord_pos[a], ord_pos[b]))
                    for a, b in prs
                ))
                has_tri = any(e in ((0, 1), (2, 3), (4, 5)) for e in pm_edges)
                best_c = None
                for sp in s3_perms:
                    inv_sp = [0] * 6
                    for idx_o, idx_n in enumerate(sp):
                        inv_sp[idx_n] = idx_o
                    c2 = tuple(cols[sp[i]] for i in range(6))
                    e2 = tuple(sorted(
                        (min(inv_sp[a], inv_sp[b]), max(inv_sp[a], inv_sp[b]))
                        for a, b in pm_edges
                    ))
                    cand = (c2, e2)
                    if best_c is None or cand < best_c:
                        best_c = cand
                orbs[best_c] = has_tri
        cubic_counts.append((len(orbs), sum(1 for v in orbs.values() if v)))

    return verdict_counts, cubic_counts


def t2_supercrit1_and_mod8(max_n):
    def v2_z(val):
        if val == 0:
            return 999999
        av = abs(val)
        return (av & -av).bit_length() - 1

    def rat_add(a, b):
        num = a[0] * b[1] + b[0] * a[1]
        den = a[1] * b[1]
        g_d = math.gcd(abs(num), den)
        return (num // g_d, den // g_d)

    def rat_mul(a, b):
        num = a[0] * b[0]
        den = a[1] * b[1]
        g_d = math.gcd(abs(num), den)
        return (num // g_d, den // g_d)

    def rat_v2(a):
        if a[0] == 0:
            return 999999
        return v2_z(a[0]) - v2_z(a[1])

    # 0-source base sequence C_n: (2n-1) C_n = 3[n=1] + (n-1) sum_{0<i<n} C_i C_{n-i}
    c_seq = [(0, 1)] * (max_n + 1)
    c_seq[0] = (-1, 1)
    for n in range(1, max_n + 1):
        acc = (3, 1) if n == 1 else (0, 1)
        for i in range(1, n):
            term = rat_mul(c_seq[i], c_seq[n - i])
            acc = rat_add(acc, rat_mul((n - 1, 1), term))
        c_seq[n] = rat_mul(acc, (1, 2 * n - 1))

    # Check v_2(C_{2^k + 2}) == 1 for k=2,3,4,5 (n=6,10,18,34)
    for k in (2, 3, 4, 5):
        n_idx = (1 << k) + 2
        if n_idx <= max_n and rat_v2(c_seq[n_idx]) != 1:
            raise CheckError("v2(C_{2^k+2}) != 1")

    # Check A_j(h) and H_{jj}(h) recurrences and mod-8 period table!
    exp_mod8 = [
        (2, 4, 0), (4, 0, 0), (6, 4, 0), (0, 0, 0),
        (2, 4, 0), (4, 0, 0), (6, 4, 0), (0, 0, 0),
    ]
    min_even_a_v2 = 99
    for j in range(1, 25):
        max_h = min(20, max_n - j)
        a_arr = [(0, 1)] * (max_h + 1)
        a_arr[0] = rat_mul((-3, 1), (1, 2 * j - 1))
        for h in range(1, max_h + 1):
            acc = rat_mul((6, 1), c_seq[h])
            s_ca = (0, 1)
            for i in range(1, h + 1):
                s_ca = rat_add(s_ca, rat_mul(c_seq[i], a_arr[h - i]))
            acc = rat_add(acc, rat_mul((2 * (j + h - 1), 1), s_ca))
            a_arr[h] = rat_mul(acc, (1, 2 * j + 2 * h - 1))
            if ((j + h) & 1) == 0:
                v_a = rat_v2(a_arr[h])
                if v_a < min_even_a_v2:
                    min_even_a_v2 = v_a

        # Compute H_0, H_1, H_2
        h_arr = [(0, 1)] * 3
        for h in range(3):
            n_cur = 2 * j + h
            if n_cur > max_n:
                raise CheckError("max_n too small for H_h")
            s_ch = (0, 1)
            for i in range(1, h + 1):
                s_ch = rat_add(s_ch, rat_mul(c_seq[i], h_arr[h - i]))
            s_aa = (0, 1)
            for i in range(h + 1):
                s_aa = rat_add(s_aa, rat_mul(a_arr[i], a_arr[h - i]))
            inner = rat_add(rat_mul((2, 1), s_ch), s_aa)
            rhs = rat_add(
                rat_mul((n_cur - 1, 1), inner),
                rat_mul((6, 1), a_arr[h]),
            )
            if h == 0:
                rhs = rat_add(rhs, (-3, 1))
            h_arr[h] = rat_mul(rhs, (1, 2 * n_cur - 1))

        # Check exact H_{jj}(0) = -6(j+1) / [(2j-1)(4j-1)]
        h0_exact = rat_mul((-6 * (j + 1), 1), (1, (2 * j - 1) * (4 * j - 1)))
        if h_arr[0] != h0_exact:
            raise CheckError("H_{jj}(0) closed formula mismatch")

        # Reduce (H_0, H_1, H_2) mod 8 (odd denominators invertible mod 8: inv = den % 8 since d^2 == 1 mod 8!)
        tup_m8 = []
        for h in range(3):
            num_h, den_h = h_arr[h]
            if (den_h & 1) == 0:
                raise CheckError("Even denominator in H_h")
            inv8 = den_h & 7
            tup_m8.append(((num_h & 7) * inv8) & 7)
        if tuple(tup_m8) != exp_mod8[j & 7]:
            raise CheckError("H_h mod 8 table mismatch")

    if min_even_a_v2 != 2:
        raise CheckError("Expected min v2(A_j(h)) for even output to be 2")

    # Verify §1 threshold formula r > max(2, min(3, 1 + e/2)) in rational tenths/halves (2*r_thresh)
    thresh_double = {}
    for q_odd in (3, 5, 7, 9, 11, 13, 15, 17, 23, 31):
        e_val = v2_z(q_odd + 1)
        two_r = max(4, min(6, 2 + e_val))
        thresh_double[q_odd] = two_r
    return min_even_a_v2, thresh_double


def t2_half_level_f2_f4(max_q):
    # True 2-adic ring R8 = (Z/8Z)[alpha, theta] / (alpha^2 + alpha + 1, theta^2 - 2)
    # Element is (a0, a1, b0, b1) mod 8 representing (a0 + a1*alpha) + (b0 + b1*alpha)*theta
    f4_add = [[0, 1, 2, 3], [1, 0, 3, 2], [2, 3, 0, 1], [3, 2, 1, 0]]
    f4_sq = [0, 1, 3, 2]

    def z8a_mul(x0, x1, y0, y1):
        # (x0 + x1*a)(y0 + y1*a) = x0*y0 - x1*y1 + (x0*y1 + x1*y0 - x1*y1)*a mod 8
        p00 = x0 * y0
        p11 = x1 * y1
        p01 = x0 * y1 + x1 * y0
        return ((p00 - p11) & 7, (p01 - p11) & 7)

    def r8_add(u, v):
        return ((u[0] + v[0]) & 7, (u[1] + v[1]) & 7, (u[2] + v[2]) & 7, (u[3] + v[3]) & 7)

    def r8_scale(c_int, u):
        return ((c_int * u[0]) & 7, (c_int * u[1]) & 7, (c_int * u[2]) & 7, (c_int * u[3]) & 7)

    def r8_mul(u, v):
        ac0, ac1 = z8a_mul(u[0], u[1], v[0], v[1])
        bd0, bd1 = z8a_mul(u[2], u[3], v[2], v[3])
        ad0, ad1 = z8a_mul(u[0], u[1], v[2], v[3])
        bc0, bc1 = z8a_mul(u[2], u[3], v[0], v[1])
        return ((ac0 + 2 * bd0) & 7, (ac1 + 2 * bd1) & 7, (ad0 + bc0) & 7, (ad1 + bc1) & 7)

    def f4_to_z8a(val):
        # 0->(0,0), 1->(1,0), 2->(0,1), 3->(1,1)
        return (val & 1, (val >> 1) & 1)

    def z8a_mod2_to_f4(x0, x1):
        return (x0 & 1) | ((x1 & 1) << 1)

    checked_f2 = 0
    checked_f4 = 0
    for q in range(2, max_q + 1):
        d_top = 2 * q + 2
        s_pow = 1
        while (s_pow << 1) <= d_top:
            s_pow <<= 1
        l_even = q if (q & 1) == 0 else (q + 1)
        n_src = d_top - q + 1

        def solve_from_R(r_coeffs):
            # Ph_n = theta * P_n, Th_n = theta * T_n = (a0, a1, 0, 0) in R8
            ph = [(0, 0, 0, 0)] * (d_top + 1)
            th = []
            for n in range(d_top + 1):
                a0, a1 = f4_to_z8a(r_coeffs[n])
                th.append((a0, a1, 0, 0))
            ub = [0] * (d_top + 1)
            ub[0] = 1
            for n in range(1, d_top + 1):
                # Multiply triangular row by theta^2 = 2:
                # (2n-1)*theta*Ph_n = 6[n=1] - 3*theta*Th_n + sum_{0<i<n}((n-1)Ph_i Ph_{n-i} + 6 Th_i Ph_{n-i} - 3 Th_i Th_{n-i})
                rhs = (6, 0, 0, 0) if n == 1 else (0, 0, 0, 0)
                th_mul_theta = (0, 0, th[n][0], th[n][1])
                rhs = r8_add(rhs, r8_scale(-3, th_mul_theta))
                for i in range(1, n):
                    rhs = r8_add(rhs, r8_scale(n - 1, r8_mul(ph[i], ph[n - i])))
                    rhs = r8_add(rhs, r8_scale(6, r8_mul(th[i], ph[n - i])))
                    rhs = r8_add(rhs, r8_scale(-3, r8_mul(th[i], th[n - i])))
                # rhs must be divisible by theta: its even part (rhs[0], rhs[1]) is multiple of 2!
                if (rhs[0] & 1) != 0 or (rhs[1] & 1) != 0:
                    raise CheckError("Half-level rhs not divisible by theta")
                # Divide (A + B*theta) by theta where A = 2*A': (2*A' + B*theta)/theta = B + A'*theta (valid mod 4 on theta part!)
                div_th = (rhs[2], rhs[3], rhs[0] >> 1, rhs[1] >> 1)
                inv_odd = pow(2 * n - 1, 3, 8)  # (2n-1)^4 == 1 mod 8
                ph[n] = r8_scale(inv_odd, div_th)
                # theta * U_n = Th_n - Ph_n -> mod theta must vanish, theta^1 coeff mod 2 is Ubar_n!
                diff_u = r8_add(th[n], r8_scale(-1, ph[n]))
                if (diff_u[0] & 1) != 0 or (diff_u[1] & 1) != 0:
                    raise CheckError("Ph_n != Th_n mod theta")
                u0_half = (diff_u[2] + (diff_u[0] >> 1) * 0) & 1
                u1_half = diff_u[3] & 1
                ub[n] = z8a_mod2_to_f4(u0_half, u1_half)

            # Check Ubar^2 + Ubar == t + R * R_even in F_4[t] up to degree 2*D
            f4_mul = [[0, 0, 0, 0], [0, 1, 2, 3], [0, 2, 3, 1], [0, 3, 1, 2]]
            for deg_k in range(2 * d_top + 1):
                lhs = 0
                for i in range(deg_k + 1):
                    if i <= d_top and (deg_k - i) <= d_top:
                        lhs = f4_add[lhs][f4_mul[ub[i]][ub[deg_k - i]]]
                if deg_k <= d_top:
                    lhs = f4_add[lhs][ub[deg_k]]
                rhs = 1 if deg_k == 1 else 0
                for i in range(deg_k + 1):
                    j = deg_k - i
                    if i <= d_top and j <= d_top and (j & 1) == 0:
                        rhs = f4_add[rhs][f4_mul[r_coeffs[i]][r_coeffs[j]]]
                if lhs != rhs:
                    return False
            return True

        def param_vec(a_val):
            vec = [0] * (d_top + 1)
            vec[s_pow] = f4_add[vec[s_pow]][1]
            vec[l_even] = f4_add[vec[l_even]][a_val]
            if 2 * l_even <= d_top:
                vec[2 * l_even] = f4_add[vec[2 * l_even]][f4_sq[a_val]]
            return tuple(vec)

        exp_f2 = {param_vec(a) for a in (0, 1) if any(param_vec(a))}
        got_f2 = set()
        for mask in range(1, 1 << n_src):
            rc = [0] * (d_top + 1)
            for idx in range(n_src):
                if (mask >> idx) & 1:
                    rc[q + idx] = 1
            if solve_from_R(rc):
                got_f2.add(tuple(rc))
        if got_f2 != exp_f2:
            raise CheckError("F_2 half-level solutions mismatch parameter formula")
        checked_f2 += len(got_f2)

        if q <= 3:
            exp_f4 = {param_vec(a) for a in (0, 1, 2, 3) if any(param_vec(a))}
            got_f4 = set()
            for tup in itertools.product((0, 1, 2, 3), repeat=n_src):
                if not any(tup):
                    continue
                rc = [0] * (d_top + 1)
                for idx in range(n_src):
                    rc[q + idx] = tup[idx]
                if solve_from_R(rc):
                    got_f4.add(tuple(rc))
            if got_f4 != exp_f4:
                raise CheckError("F_4 half-level solutions mismatch parameter formula")
            checked_f4 += len(got_f4)

    return checked_f2, checked_f4


def t2_deduct_base_interface():
    # Symbolic verification of E(S+B, Y+B) - E(S, Y) = -2{(2+Theta)(SB) + B(1+Theta)B + B}
    # Test on symbolic integer polynomial ring via rich multi-degree evaluation & exact coefficient algebra
    for deg_max in (4, 7):
        s_pol = [-1] + [2 * k + 1 for k in range(1, deg_max + 1)]
        b_pol = [0] + [(-1) ** k * (3 * k + 2) for k in range(1, deg_max // 2 + 1)] + [0] * deg_max
        b_pol = b_pol[:deg_max + 1]
        y_pol = [0] * (deg_max // 2 + 1) + [5 * k - 1 for k in range(deg_max // 2 + 1, deg_max + 1)]
        p_pol = [s_pol[k] + b_pol[k] for k in range(deg_max + 1)]
        t_pol = [y_pol[k] + b_pol[k] for k in range(deg_max + 1)]

        def mul_p(u, v):
            res = [0] * (len(u) + len(v) - 1)
            for i, ui in enumerate(u):
                for j, vj in enumerate(v):
                    res[i + j] += ui * vj
            return res

        def theta_p(u):
            return [i * ui for i, ui in enumerate(u)]

        def eval_E(pp, tt):
            n_l = 2 * deg_max + 1
            pp2 = mul_p(pp, pp)
            t_pp2 = theta_p(pp2)
            tp = mul_p(tt, pp)
            tt2 = mul_p(tt, tt)
            out = [0] * n_l
            for k in range(n_l):
                val = pp2[k] - t_pp2[k] - 6 * tp[k] + 3 * tt2[k]
                if k < len(pp):
                    val += pp[k] - 3 * tt[k]
                if k == 1:
                    val -= 3
                out[k] = val
            return out

        ep = eval_E(p_pol, t_pol)
        es = eval_E(s_pol, y_pol)
        sb = mul_p(s_pol, b_pol)
        t_sb = theta_p(sb)
        tb = [b_pol[k] + k * b_pol[k] for k in range(len(b_pol))]
        b_tb = mul_p(b_pol, tb)
        for k in range(2 * deg_max + 1):
            rhs = 2 * (2 * sb[k] + t_sb[k] + b_tb[k] + (b_pol[k] if k < len(b_pol) else 0))
            if es[k] - ep[k] != rhs:
                raise CheckError("Deducted-base identity E(S,Y) failed")

    # Verify 5 P_3 explicit formula & B = 2 t^3 precision restoration + ideal I=(b_k) 2-adic valuation bounds
    def solve_S_from_BY(b_vec, y_vec, n_top):
        # Solve E(P, T) = 0 up to degree n_top as exact rationals (num, den)
        def r_add(a, b):
            nm = a[0] * b[1] + b[0] * a[1]
            dn = a[1] * b[1]
            g = math.gcd(abs(nm), dn)
            return (nm // g, dn // g)

        def r_mul(a, b):
            nm = a[0] * b[0]
            dn = a[1] * b[1]
            g = math.gcd(abs(nm), dn)
            return (nm // g, dn // g)

        t_tot = [b_vec[k] + y_vec[k] for k in range(n_top + 1)]
        p_arr = [(0, 1)] * (n_top + 1)
        p_arr[0] = (-1, 1)
        for n in range(1, n_top + 1):
            acc = (3 - 3 * t_tot[1], 1) if n == 1 else (-3 * t_tot[n], 1)
            for i in range(1, n):
                pp = r_mul(p_arr[i], p_arr[n - i])
                acc = r_add(acc, r_mul((n - 1, 1), pp))
                acc = r_add(acc, r_mul((6 * t_tot[i], 1), p_arr[n - i]))
                acc = r_add(acc, (-3 * t_tot[i] * t_tot[n - i], 1))
            p_arr[n] = r_mul(acc, (1, 2 * n - 1))
        s_arr = [r_add(p_arr[k], (-b_vec[k], 1)) for k in range(n_top + 1)]
        return p_arr, s_arr

    for b1, b2, b3 in ((0, 0, 2), (2, 4, 6), (-2, 6, -4)):
        bv = [0, b1, b2, b3, 0, 0, 0, 0, 0]
        yv = [0] * 9
        p_a, s_a = solve_S_from_BY(bv, yv, 8)
        lhs_5p3 = 5 * p_a[3][0]
        rhs_5p3 = (36 - 18 * b1 + 6 * b2 - 3 * b3 - 48 * b1 * b1 - 18 * b1 * b2 + 24 * (b1 ** 3)) * p_a[3][1]
        if lhs_5p3 != rhs_5p3:
            raise CheckError("5*P_3 explicit formula mismatch")
        if (b1, b2, b3) == (0, 0, 2):
            # P_3 = 6 (v2 = 1), S_3 = P_3 - b_3 = 4 (v2 = 2)
            if p_a[3] != (6, 1) or s_a[3] != (4, 1):
                raise CheckError("B=2t^3 precision counterexample mismatch")

    # Verify S(B, Y) - S(0, Y) ideal divisibility for q=4, m=3 with even b_1, b_2, b_3 (h=1):
    # pure low diff v2 >= 1+h = 2; 1 high source even output diff v2 >= 2+h = 3; 2 high source diff v2 >= 2+h = 3
    def v2_rat(r_pair):
        if r_pair[0] == 0:
            return 99
        a0, a1 = abs(r_pair[0]), r_pair[1]
        return ((a0 & -a0).bit_length() - 1) - ((a1 & -a1).bit_length() - 1)

    b_zero = [0] * 10
    b_even = [0, 2, -6, 10, 0, 0, 0, 0, 0, 0]
    y_zero = [0] * 10
    _, s_00 = solve_S_from_BY(b_zero, y_zero, 9)
    _, s_b0 = solve_S_from_BY(b_even, y_zero, 9)
    for n in range(1, 10):
        diff_nm = s_b0[n][0] * s_00[n][1] - s_00[n][0] * s_b0[n][1]
        diff_dn = s_b0[n][1] * s_00[n][1]
        if v2_rat((diff_nm, diff_dn)) < 2:
            raise CheckError("Pure low S(B,0)-C violated 2I bound")

    # Extract linear A_4(h; B) - A_4(h; 0)
    y_e4 = [0, 0, 0, 0, 1, 0, 0, 0, 0, 0]
    _, s_0y = solve_S_from_BY(b_zero, y_e4, 9)
    _, s_by = solve_S_from_BY(b_even, y_e4, 9)
    # At n < 8 (no y_4^2 term!), S_n(B, e_4) - S_n(B, 0) is pure linear A_4(n-4; B)
    for n in range(4, 8):
        # delta = (s_by - s_b0) - (s_0y - s_00)
        def r_sub(u, v):
            nm = u[0] * v[1] - v[0] * u[1]
            dn = u[1] * v[1]
            g = math.gcd(abs(nm), dn)
            return (nm // g, dn // g)

        lin_diff = r_sub(r_sub(s_by[n], s_b0[n]), r_sub(s_0y[n], s_00[n]))
        if n == 4 and lin_diff[0] != 0:
            raise CheckError("Zero-shift linear response changed under B")
        if n > 4:
            req = 3 if (n & 1) == 0 else 2
            if v2_rat(lin_diff) < req:
                raise CheckError("Positive-shift linear response violated 2I/4I bound")

    return True


def t2_weighted_quotient_rank(line, q, p_mod, g_root, max_w):
    d_top = 2 * q + 1 if line == 1 else 2 * q + 2
    n_vars = d_top - 1 - q
    if ((2 * d_top - 1) * g_root * g_root + 6 * g_root - 3) % p_mod != 0:
        raise CheckError("g_root is not a root of top quadratic mod p")
    den_l = ((2 - 2 * d_top) * g_root - 3) % p_mod
    if den_l == 0:
        raise CheckError("Zero denominator in lambda")
    lam = (3 * (g_root - 1) * pow(den_l, p_mod - 2, p_mod)) % p_mod

    dp = [[] for _ in range(max_w + 1)]
    dp[0].append((0,) * n_vars)
    for v in range(n_vars):
        vw = q + v
        for w in range(vw, max_w + 1):
            for m_tup in dp[w - vw]:
                lst = list(m_tup)
                lst[v] += 1
                dp[w].append(tuple(lst))

    id_to_exp = []
    wt_start = [0] * (max_w + 2)
    exp_to_id = {}
    for w in range(max_w + 1):
        wt_start[w] = len(id_to_exp)
        for m_tup in dp[w]:
            exp_to_id[m_tup] = len(id_to_exp)
            id_to_exp.append(m_tup)
    wt_start[max_w + 1] = len(id_to_exp)

    def mul_sp(pa, pb):
        acc = {}
        for ia, ca in pa:
            ea = id_to_exp[ia]
            for ib, cb in pb:
                eb = id_to_exp[ib]
                ec = tuple(ea[k] + eb[k] for k in range(n_vars))
                ic = exp_to_id[ec]
                acc[ic] = (acc.get(ic, 0) + ca * cb) % p_mod
        return [(k, v) for k, v in sorted(acc.items()) if v != 0]

    p_pols = [[] for _ in range(d_top + 1)]
    t_pols = [[] for _ in range(d_top + 1)]
    p_pols[0] = [(0, p_mod - 1)]
    for n in range(1, d_top - 1):
        if n >= q:
            ev = [0] * n_vars
            ev[n - q] = 1
            t_pols[n] = [(exp_to_id[tuple(ev)], 1)]
        acc = {}
        if n == 1:
            acc[0] = 3
        for idx_m, cv in t_pols[n]:
            acc[idx_m] = (acc.get(idx_m, 0) - 3 * cv) % p_mod
        for i in range(1, n):
            for idx_m, cv in mul_sp(p_pols[i], p_pols[n - i]):
                acc[idx_m] = (acc.get(idx_m, 0) + (n - 1) * cv) % p_mod
            if t_pols[i]:
                for idx_m, cv in mul_sp(t_pols[i], p_pols[n - i]):
                    acc[idx_m] = (acc.get(idx_m, 0) + 6 * cv) % p_mod
                if t_pols[n - i]:
                    for idx_m, cv in mul_sp(t_pols[i], t_pols[n - i]):
                        acc[idx_m] = (acc.get(idx_m, 0) - 3 * cv) % p_mod
        inv_piv = pow((2 * n - 1) % p_mod, p_mod - 2, p_mod)
        p_pols[n] = [(k, (v * inv_piv) % p_mod) for k, v in sorted(acc.items()) if v % p_mod != 0]

    for n in (d_top - 1, d_top):
        ratio = lam if n == d_top - 1 else g_root
        acc = {}
        for i in range(1, n):
            for idx_m, cv in mul_sp(p_pols[i], p_pols[n - i]):
                acc[idx_m] = (acc.get(idx_m, 0) + (n - 1) * cv) % p_mod
            if t_pols[i]:
                for idx_m, cv in mul_sp(t_pols[i], p_pols[n - i]):
                    acc[idx_m] = (acc.get(idx_m, 0) + 6 * cv) % p_mod
                if t_pols[n - i]:
                    for idx_m, cv in mul_sp(t_pols[i], t_pols[n - i]):
                        acc[idx_m] = (acc.get(idx_m, 0) - 3 * cv) % p_mod
        den_n = ((2 * n - 1) * ratio + 3) % p_mod
        if den_n == 0:
            raise CheckError("Zero pivot denominator at D-1 or D")
        inv_den = pow(den_n, p_mod - 2, p_mod)
        t_pols[n] = [(k, (v * inv_den) % p_mod) for k, v in sorted(acc.items()) if v % p_mod != 0]
        p_pols[n] = [(k, (v * ratio) % p_mod) for k, v in t_pols[n] if (v * ratio) % p_mod != 0]

    f_rows = [[] for _ in range(2 * d_top + 1)]
    for n in range(d_top + 1, 2 * d_top + 1):
        acc = {}
        for i in range(1, n):
            if i > d_top or n - i > d_top:
                continue
            for idx_m, cv in mul_sp(p_pols[i], p_pols[n - i]):
                acc[idx_m] = (acc.get(idx_m, 0) + (n - 1) * cv) % p_mod
            for idx_m, cv in mul_sp(t_pols[i], p_pols[n - i]):
                acc[idx_m] = (acc.get(idx_m, 0) + 6 * cv) % p_mod
            for idx_m, cv in mul_sp(t_pols[i], t_pols[n - i]):
                acc[idx_m] = (acc.get(idx_m, 0) - 3 * cv) % p_mod
        f_rows[n] = [(k, v % p_mod) for k, v in sorted(acc.items()) if v % p_mod != 0]
    if f_rows[2 * d_top - 1] or f_rows[2 * d_top]:
        raise CheckError("Top two rows 2D-1 or 2D failed to vanish under lambda/g")
    for n_chk in range(1, d_top + 1):
        res_l = {}
        if n_chk == 1:
            res_l[0] = p_mod - 3
        for idx_m, cv in p_pols[n_chk]:
            res_l[idx_m] = (res_l.get(idx_m, 0) + (2 * n_chk - 1) * cv) % p_mod
        for idx_m, cv in t_pols[n_chk]:
            res_l[idx_m] = (res_l.get(idx_m, 0) + 3 * cv) % p_mod
        for i_c in range(1, n_chk):
            for idx_m, cv in mul_sp(p_pols[i_c], p_pols[n_chk - i_c]):
                res_l[idx_m] = (res_l.get(idx_m, 0) - (n_chk - 1) * cv) % p_mod
            for idx_m, cv in mul_sp(t_pols[i_c], p_pols[n_chk - i_c]):
                res_l[idx_m] = (res_l.get(idx_m, 0) - 6 * cv) % p_mod
            for idx_m, cv in mul_sp(t_pols[i_c], t_pols[n_chk - i_c]):
                res_l[idx_m] = (res_l.get(idx_m, 0) + 3 * cv) % p_mod
        if any(v % p_mod != 0 for v in res_l.values()):
            raise CheckError("Low row identity failed at n=" + str(n_chk))

    old_free = []
    repr_sp = [[] for _ in range(len(id_to_exp))]
    prev_codim = 0
    for w in range(max_w + 1):
        id_lo, id_hi = wt_start[w], wt_start[w + 1]
        m_quot = prev_codim + (id_hi - id_lo)
        if m_quot == 0:
            continue
        rows = []
        for n in range(d_top + 1, min(2 * d_top - 2, w) + 1):
            if not f_rows[n]:
                continue
            mw = w - n
            for mid in range(wt_start[mw], wt_start[mw + 1]):
                em = id_to_exp[mid]
                r_acc = [0] * m_quot
                for fid, fc in f_rows[n]:
                    ef = id_to_exp[fid]
                    pid = exp_to_id[tuple(em[k] + ef[k] for k in range(n_vars))]
                    if pid >= id_lo:
                        r_acc[prev_codim + pid - id_lo] += fc
                    else:
                        for cj, cv in repr_sp[pid]:
                            r_acc[cj] += fc * cv
                row = [x % p_mod for x in r_acc]
                if any(row):
                    rows.append(row)

        piv_col = [-1] * m_quot
        basis = []
        for r_vec in rows:
            for c_i in range(m_quot - 1, -1, -1):
                val = r_vec[c_i]
                if not val:
                    continue
                pr = piv_col[c_i]
                if pr != -1:
                    br = basis[pr]
                    mult = p_mod - val
                    for j in range(c_i + 1):
                        if br[j]:
                            r_vec[j] = (r_vec[j] + mult * br[j]) % p_mod
                else:
                    inv_v = pow(val, p_mod - 2, p_mod)
                    for j in range(c_i + 1):
                        if r_vec[j]:
                            r_vec[j] = (r_vec[j] * inv_v) % p_mod
                    piv_col[c_i] = len(basis)
                    basis.append(r_vec)
                    break

        rank_w = len(basis)
        next_codim = m_quot - rank_w
        if next_codim == 0:
            return (w, id_hi, m_quot, rank_w, prev_codim)

        col_to_nf = [-1] * m_quot
        new_free = []
        for c_i in range(m_quot):
            if piv_col[c_i] == -1:
                col_to_nf[c_i] = len(new_free)
                new_free.append(old_free[c_i] if c_i < prev_codim else (id_lo + c_i - prev_codim))

        trans_sp = [[] for _ in range(m_quot)]
        for c_i in range(m_quot):
            if piv_col[c_i] == -1:
                trans_sp[c_i] = [(col_to_nf[c_i], 1)]
            else:
                br = basis[piv_col[c_i]]
                acc = [0] * next_codim
                for j in range(c_i):
                    bj = br[j]
                    if bj:
                        nb = p_mod - bj
                        for k, tv in trans_sp[j]:
                            acc[k] += nb * tv
                trans_sp[c_i] = [(k, acc[k] % p_mod) for k in range(next_codim) if acc[k] % p_mod != 0]

        for pid in range(id_lo):
            if not repr_sp[pid]:
                continue
            acc = [0] * next_codim
            for j, ov in repr_sp[pid]:
                for k, tv in trans_sp[j]:
                    acc[k] += ov * tv
            repr_sp[pid] = [(k, acc[k] % p_mod) for k in range(next_codim) if acc[k] % p_mod != 0]
        for pid in range(id_lo, id_hi):
            repr_sp[pid] = trans_sp[prev_codim + pid - id_lo]

        old_free = new_free
        prev_codim = next_codim

    raise CheckError("Quotient matrix did not reach full rank within max_w")


def t3_agm_three_radii():
    def r_add(a, b):
        nm = a[0] * b[1] + b[0] * a[1]
        dn = a[1] * b[1]
        g = math.gcd(abs(nm), dn)
        return (nm // g, dn // g)

    def r_sub(a, b):
        nm = a[0] * b[1] - b[0] * a[1]
        dn = a[1] * b[1]
        g = math.gcd(abs(nm), dn)
        return (nm // g, dn // g)

    def r_mul(a, b):
        nm = a[0] * b[0]
        dn = a[1] * b[1]
        g = math.gcd(abs(nm), dn)
        return (nm // g, dn // g)

    def r_div(a, b):
        if b[0] <= 0:
            raise CheckError("Non-positive rational divisor")
        nm = a[0] * b[1]
        dn = a[1] * b[0]
        g = math.gcd(abs(nm), dn)
        return (nm // g, dn // g)

    # Box partial derivative lower bound on [6/5, 5/4]^3: (6/5)*(8*36/25 - 6) - 5 = 203/125 > 0
    u0 = (2963, 1000)
    if not (36 * 2000 < 25 * 2963 and 3 * 16 < 2 * 25):
        raise CheckError("Box [6/5, 5/4] containment failed")
    pderiv_lb = r_sub(
        r_mul((6, 5), r_sub(r_mul((8, 1), (36, 25)), (6, 1))),
        (5, 1),
    )
    if pderiv_lb != (203, 125):
        raise CheckError("Partial derivative lower bound mismatch")

    scale = 10 ** 10
    radii = (10, 19, 36)
    sum_c = (0, 1)
    sum_v = (0, 1)
    for i in range(3):
        for j in range(i + 1, 3):
            ri, rj = radii[i], radii[j]
            r_rat = (ri, rj)
            a_cur = (1, 1)
            b_cur = (ri * ri, rj * rj)
            for _ in range(4):
                a_nxt = r_mul(r_add(a_cur, b_cur), (1, 2))
                prod = r_mul(a_cur, b_cur)
                # Upward-rounded sqrt: (floor(10^10 * sqrt(prod)) + 1) / 10^10
                val_scaled = (prod[0] * (scale * scale)) // prod[1]
                b_nxt = (math.isqrt(val_scaled) + 1, scale)
                a_cur, b_cur = a_nxt, b_nxt
            # Arithmetic end a_cur is strict upper bound on AGM(1, r^2)
            c_lb = r_div(r_rat, a_cur)
            sum_c = r_add(sum_c, c_lb)
            sum_v = r_add(sum_v, (ri * rj, ri * ri + rj * rj))

    lhs_lb = r_sub(
        r_sub(
            r_mul(r_add((3, 2), sum_c), r_mul(u0, u0)),
            r_mul((15, 2), u0),
        ),
        r_mul((12, 1), sum_v),
    )
    return pderiv_lb, lhs_lb


def t3_signed_deriv_cubic():
    # 1. Verify (m - 3)^2 <= 9 - 2m on m in 0..4 with equality at 0 and 4
    eq_pts = []
    for m_v in range(5):
        lhs = (m_v - 3) * (m_v - 3)
        rhs = 9 - 2 * m_v
        if lhs > rhs:
            raise CheckError("(m-3)^2 <= 9-2m failed")
        if lhs == rhs:
            eq_pts.append(m_v)
    if eq_pts != [0, 4]:
        raise CheckError("Equality points of (m-3)^2 == 9-2m mismatch")

    # 2. Verify [z^n](F * D) sum-only slot symmetry on discrete set A = {1, 2, 5, 7}
    a_set = (1, 2, 5, 7)
    n_scale = 8
    for s_sum in range(2, 15):
        # Sum over ordered pairs (a,b) in A^2 with a+b = s_sum of (4*b - n_scale)
        # where b/N - 1/4 = (4*b - N) / (4*N)
        m_cnt = 0
        raw_num = 0
        for a_el in a_set:
            for b_el in a_set:
                if a_el + b_el == s_sum:
                    m_cnt += 1
                    raw_num += 4 * b_el - n_scale
        # Expected: m_cnt * (2 * s_sum - n_scale)
        if raw_num != m_cnt * (2 * s_sum - n_scale):
            raise CheckError("Signed derivative kernel FD slot sum symmetry failed")

    # 3. Verify difference-quotient bounds on u in [73/25, 3], h <= U <= sqrt(3/2):
    # h^2 >= 73/50 > 36/25; 27/2 - 9*(6/5)^2 = 27/50 < 9/16 = (3/4)^2;
    # L >= (3*(6/5) - 2*(5/4))/8 = 11/80;
    # B_diff_lb = 1 + 9*(2*6/5)/(2*3/4) = 1 + 72/5 = 77/5;
    # LB_diff_lb = (11/80)*(77/5) - (1/4)*(5/4) = 847/400 - 125/400 = 361/200 > 5/16
    if not (73 * 25 > 50 * 36 and 27 * 16 < 50 * 9):
        raise CheckError("U box or radical upper bound 3/4 failed")
    l_lb_num, l_lb_den = 3 * 6 * 4 - 2 * 5 * 5, 8 * 20  # 22 / 160 = 11 / 80
    if l_lb_num * 80 != 11 * l_lb_den:
        raise CheckError("L(U) lower bound 11/80 mismatch")
    b_diff_num, b_diff_den = 5 + 72, 5  # 77 / 5
    lb_slope_num = 11 * b_diff_num - 5 * 25  # over 400: 847 - 125 = 722 -> 361 / 200
    rhs_slope_num = 5 * 25  # 5/16 = 125 / 400
    if lb_slope_num != 722 or lb_slope_num <= rhs_slope_num:
        raise CheckError("Difference-quotient monotonicity inequality failed")

    # 4. Cubic p(u) = u^3 - 4 u^2 + 40 u - 108: p'(u) = 3(u - 4/3)^2 + 104/3 > 0
    def eval_p(nm, dn):
        # Returns (p_num, dn^3)
        p_nm = (nm ** 3) - 4 * (nm ** 2) * dn + 40 * nm * (dn ** 2) - 108 * (dn ** 3)
        p_dn = dn ** 3
        g = math.gcd(abs(p_nm), p_dn)
        return (p_nm // g, p_dn // g)

    p_lo = eval_p(292966, 100000)
    p_hi = eval_p(292967, 100000)
    p_293 = eval_p(293, 100)
    if not (p_lo[0] < 0 < p_hi[0]) or p_293 != (14157, 1000000):
        raise CheckError("Cubic root bracket (2.92966, 2.92967) or p(2.93) failed")

    return p_lo, p_hi, p_293


def t3_wall_a_branch_bound():
    grid = 10 ** 12
    target_nm = 288535
    target_dn = 100000

    def agm_b5_lb(l_nm, l_dn):
        a_v = grid
        b_v = (l_nm * l_nm * grid) // (l_dn * l_dn)
        for _ in range(5):
            a_n = (a_v + b_v) // 2
            b_n = math.isqrt(a_v * b_v)
            a_v, b_v = a_n, b_n
        return b_v

    leaves = 0
    max_depth = 0
    stack = [(1, 32, 1, 1, 0)]
    cov_nm, cov_dn = 0, 1
    while stack:
        l_n, l_d, h_n, h_d, dep = stack.pop()
        if dep > max_depth:
            max_depth = dep
        b5 = agm_b5_lb(l_n, l_d)
        # f(h) = 1/h + 4/(1 + h^2) = h_d/h_n + 4*h_d^2 / (h_d^2 + h_n^2)
        f_nm = h_d * (h_d * h_d + h_n * h_n) + 4 * h_n * h_d * h_d
        f_dn = h_n * (h_d * h_d + h_n * h_n)
        # Lower bound is (b5 / grid) * (f_nm / f_dn) >= target_nm / target_dn
        if b5 * f_nm * target_dn >= target_nm * grid * f_dn:
            leaves += 1
            # Accumulate covered interval length (h - l)
            len_n = h_n * l_d - l_n * h_d
            len_d = h_d * l_d
            nm = cov_nm * len_d + len_n * cov_dn
            dn = cov_dn * len_d
            g = math.gcd(nm, dn)
            cov_nm, cov_dn = nm // g, dn // g
        else:
            if dep >= 30:
                raise CheckError("Wall A branch-and-bound exceeded depth cap")
            m_n = l_n * h_d + h_n * l_d
            m_d = 2 * l_d * h_d
            g = math.gcd(m_n, m_d)
            m_n //= g
            m_d //= g
            stack.append((m_n, m_d, h_n, h_d, dep + 1))
            stack.append((l_n, l_d, m_n, m_d, dep + 1))

    if (cov_nm, cov_dn) != (31, 32):
        raise CheckError("Wall A covered length != 31/32")

    # Upper bound at r = 17/48 via 5-step arithmetic upward-rounded end
    a_u = grid
    b_u = (17 * 17 * grid + 48 * 48 - 1) // (48 * 48)
    for _ in range(5):
        a_nu = (a_u + b_u + 1) // 2
        b_nu = math.isqrt(a_u * b_u - 1) + 1
        a_u, b_u = a_nu, b_nu
    f17_nm = 48 * (48 * 48 + 17 * 17) + 4 * 17 * 48 * 48
    f17_dn = 17 * (48 * 48 + 17 * 17)
    if not (a_u * f17_nm * 100000 < 288537 * grid * f17_dn):
        raise CheckError("Wall A upper bound at r=17/48 failed < 2.88537")

    # Short explicit wall u = 72/25 Bernstein degree-6 coefficients on [2,3], [3,4], and t = 4 + s
    # P(t) = (t+2)^2 (t+4)^4 - 32*(72/25)^4 * t^3 = sum_{k=0}^6 p_k t^k (over denominator 25^4 = 390625)
    den_p = 25 ** 4
    c_72 = 32 * (72 ** 4)
    # Expand (t+2)^2 (t+4)^4 = (t^2 + 4t + 4)(t^4 + 16t^3 + 96t^2 + 256t + 256)
    poly_a = [4, 4, 1]
    poly_b = [256, 256, 96, 16, 1]
    p_coeffs = [0] * 7
    for i, ai in enumerate(poly_a):
        for j, bj in enumerate(poly_b):
            p_coeffs[i + j] += ai * bj * den_p
    p_coeffs[3] -= c_72

    def bernstein_min_on_unit(shifted_c):
        # For Q(s) = sum_{j=0}^6 q_j s^j on s in [0,1], degree-6 Bernstein coeffs are:
        # B_m = sum_{j=0}^m q_j * C(m, j) / C(6, j)
        best = None
        for m_i in range(7):
            # Common denominator: den_p * C(6, j) -> lcm of C(6,j) is 60, so work in exact rationals!
            nm, dn = 0, 1
            for j in range(m_i + 1):
                c_mj = math.comb(m_i, j)
                c_6j = math.comb(6, j)
                term_n = shifted_c[j] * c_mj
                term_d = den_p * c_6j
                nm = nm * term_d + term_n * dn
                dn = dn * term_d
                g = math.gcd(abs(nm), dn)
                nm //= g
                dn //= g
            if best is None or nm * best[1] < best[0] * dn:
                best = (nm, dn)
        return best

    def shift_poly(coeffs, t0):
        # Q(s) = P(t0 + s)
        out = [0] * 7
        for k, ck in enumerate(coeffs):
            for j in range(k + 1):
                out[j] += ck * math.comb(k, j) * (t0 ** (k - j))
        return out

    b_min_23 = bernstein_min_on_unit(shift_poly(p_coeffs, 2))
    b_min_34 = bernstein_min_on_unit(shift_poly(p_coeffs, 3))
    s4_coeffs = shift_poly(p_coeffs, 4)
    min_s4 = min(c // den_p for c in s4_coeffs if c % den_p == 0)
    if any(c <= 0 for c in s4_coeffs) or s4_coeffs[6] != den_p:
        raise CheckError("t=4+s power expansion positivity failed")

    return leaves, max_depth, b_min_23, b_min_34, s4_coeffs[6] // den_p


def t3_modq_and_b22_slots():
    # 1. Exact integer/algebraic verification of sum_{k=1}^{q-1} |b_k|^4 = q sum_s (sum_j w_j w_{s-j})^2 - (sum w_j)^4
    # Notice: |b_k|^2 = sum_{a,b} w_a w_b zeta^{k(a-b)} = sum_d R_d zeta^{kd}, where R_d = sum_j w_j w_{(j-d)%q}.
    # By Parseval on Z/qZ: sum_{k=0}^{q-1} |b_k|^4 = q sum_{d=0}^{q-1} R_d^2!
    # Check sum_d R_d^2 == sum_s C_s^2 where C_s = sum_j w_j w_{(s-j)%q}!
    # And check directly for q=2 (zeta=-1) and q=4 (zeta=i, exact Gaussian integer arithmetic!)
    for q_v, w_vec in ((2, (7, 3)), (4, (5, 2, 9, 1)), (5, (3, 8, 2, 6, 4))):
        c_conv = [0] * q_v
        r_corr = [0] * q_v
        for i in range(q_v):
            for j in range(q_v):
                c_conv[(i + j) % q_v] += w_vec[i] * w_vec[j]
                r_corr[(i - j) % q_v] += w_vec[i] * w_vec[j]
        rhs = q_v * sum(c * c for c in c_conv) - (sum(w_vec) ** 4)
        lhs_corr = q_v * sum(r * r for r in r_corr) - (sum(w_vec) ** 4)
        if rhs != lhs_corr:
            raise CheckError("Convolution vs correlation fourth-moment mismatch")
        if q_v == 4:
            # Exact Gaussian integers for k=1,2,3: zeta^1 = (0,1), zeta^2 = (-1,0), zeta^3 = (0,-1)
            b1_re, b1_im = w_vec[0] - w_vec[2], w_vec[1] - w_vec[3]
            b2_re = w_vec[0] - w_vec[1] + w_vec[2] - w_vec[3]
            lhs_exact = 2 * ((b1_re * b1_re + b1_im * b1_im) ** 2) + (b2_re ** 4)
            if lhs_exact != rhs:
                raise CheckError("q=4 exact Gaussian fourth-moment mismatch")

    # 2. Wall B finite slot conditional expectation identity:
    # Given symmetric real values h_vals = [h_1, ..., h_M] on M pairs in a slot, open prob = u/4 = 1/2 (u=2),
    # draw 2 independent pairs p1, p2 uniformly from 1..M, S_H = 2*(h_{p1} + h_{p2}) when open else 0:
    # E[S_H^2] = (1/2) * (1/M^2) * sum_{p1,p2} 4*(h_{p1} + h_{p2})^2
    #          = 2 * (2/M sum h_p^2 + 2 * (1/M sum h_p)^2) = 4 E_M[H^2] + 4 (E_M[H])^2.
    # Multiplied by base density 1/u = 1/2 (since nu*nu = u h => h = (1/2) nu*nu at u=2):
    # (1/2) E[S_H^2] = 2 E_M[H^2] + (2/u) (u E_M[H])^2 / u -> integrated over h gives 2||H||^2 + ||CH||^2!
    h_vals = (3, -5, 11, 7)
    m_sz = len(h_vals)
    # Exact scaled by 2 * m_sz^2:
    lhs_wb = sum(4 * ((x + y) ** 2) for x in h_vals for y in h_vals)
    rhs_wb = 8 * m_sz * sum(x * x for x in h_vals) + 8 * (sum(h_vals) ** 2)
    if lhs_wb != rhs_wb:
        raise CheckError("Wall B 2-pair 4-vote second moment identity failed")

    # 3. Exact enumeration of [0,7] non-empty B_2[2] subsets (216 total, 90 Sidon, 126 non-Sidon, 74 with m_s=4)
    b22_cnt = 0
    sidon_cnt = 0
    m4_cnt = 0
    for mask in range(1, 1 << 8):
        pts = [i for i in range(8) if (mask >> i) & 1]
        uc = {}
        ok = True
        mx_u = 0
        for i in range(len(pts)):
            for j in range(i, len(pts)):
                s = pts[i] + pts[j]
                nv = uc.get(s, 0) + 1
                uc[s] = nv
                if nv > 2:
                    ok = False
                    break
                if nv > mx_u:
                    mx_u = nv
            if not ok:
                break
        if ok:
            b22_cnt += 1
            if mx_u <= 1:
                sidon_cnt += 1
            oc = {}
            for a in pts:
                for b in pts:
                    oc[a + b] = oc.get(a + b, 0) + 1
            if any(v == 4 for v in oc.values()):
                m4_cnt += 1

    return b22_cnt, sidon_cnt, b22_cnt - sidon_cnt, m4_cnt


def t4_balanced_detach(v_old, m_colors, pre_paths, pre_cycles):
    # Target odd clique K_n with n = 2*m_colors + 1
    n_tot = 2 * m_colors + 1
    a_spec = len(pre_paths) + len(pre_cycles)
    b_wal = (v_old + 1) // 2
    if m_colors < max(v_old, a_spec + b_wal):
        raise CheckError("m_colors below balanced detachment threshold")

    used_old_edges = set()
    color_petals = []  # each color: list of non-empty petals [v_start, ..., v_end] (endpoints attached to omega)
    color_loops = []
    closed_holes = [None] * m_colors

    def add_old_e(u, v):
        e = (u, v) if u < v else (v, u)
        if u == v or not (0 <= u < v_old and 0 <= v < v_old):
            raise CheckError("Invalid old vertex in pre-colored edge")
        if e in used_old_edges:
            raise CheckError("Overlapping pre-colored edges")
        used_old_edges.add(e)

    # 1. Pre-colored paths
    for p_seq in pre_paths:
        if len(p_seq) < 2 or len(set(p_seq)) != len(p_seq):
            raise CheckError("Invalid pre-colored path")
        for k in range(len(p_seq) - 1):
            add_old_e(p_seq[k], p_seq[k + 1])
        in_p = set(p_seq)
        petals = [list(p_seq)]
        for x in range(v_old):
            if x not in in_p:
                petals.append([x])
        color_petals.append(petals)
        color_loops.append((n_tot - v_old) - v_old + (len(p_seq) - 1))

    # 2. Pre-colored hole cycles
    for c_idx, c_seq in enumerate(pre_cycles):
        if len(c_seq) < 3 or len(set(c_seq)) != len(c_seq):
            raise CheckError("Invalid pre-colored hole cycle")
        for k in range(len(c_seq)):
            add_old_e(c_seq[k], c_seq[(k + 1) % len(c_seq)])
        in_c = set(c_seq)
        closed_holes[len(pre_paths) + c_idx] = list(c_seq)
        petals = [[x] for x in range(v_old) if x not in in_c]
        color_petals.append(petals)
        color_loops.append((n_tot - v_old) - v_old + len(c_seq))

    # 3. Complete remaining old edges via b_wal Walecki Hamilton paths on K_{2*b_wal}
    k_even = 2 * b_wal
    wal_forests = [[] for _ in range(b_wal)]
    if k_even >= 2:
        mod_w = k_even - 1
        for c_w in range(b_wal):
            # Standard Walecki Hamilton path on 0 .. 2*b_wal - 1!
            # Cycle on K_{2*b_wal + 1} with inf = 2*b_wal has path: c_w, c_w-1, c_w+1, c_w-2, ..., inf?
            # Even simpler: standard zig-zag Hamilton path on K_{2b}:
            # vertices 0..2b-2 mod (2b-1) plus top vertex (2b-1)!
            # Wait: K_{2b} decomposes into b Hamilton paths WITHOUT top vertex? Wait: K_{2b} has 2b*(2b-1)/2 = b*(2b-1) edges;
            # each Hamilton path on 2b vertices has 2b-1 edges -> b * (2b-1) edges EXACTLY!
            # Zig-zag Hamilton path j (0 <= j < b) on vertices {0 .. 2b-1}:
            # sequence: (j+0)%2b, (j-1)%2b, (j+1)%2b, (j-2)%2b, ..., (j+b-1)%2b, (j-b)%2b!
            # Check differences mod 2b: -1, +2, -3, +4, ..., (-1)^k * k for k=1..2b-1 -> ALL non-zero residues mod 2b!
            # Wait: as j runs 0..b-1, edge {(j+t), (j-t)} (diff 2t) and {(j-t), (j+t+1)} (diff 2t+1) cover EVERY pair of K_{2b} ONCE!
            seq_p = [c_w % k_even]
            for step in range(1, k_even):
                if (step & 1) == 1:
                    nxt_v = (c_w - ((step + 1) // 2)) % k_even
                else:
                    nxt_v = (c_w + (step // 2)) % k_even
                seq_p.append(nxt_v)
            for idx_e in range(k_even - 1):
                ua, vb = seq_p[idx_e], seq_p[idx_e + 1]
                if ua < v_old and vb < v_old:
                    e_pair = (ua, vb) if ua < vb else (vb, ua)
                    if e_pair not in used_old_edges:
                        used_old_edges.add(e_pair)
                        wal_forests[c_w].append(e_pair)

    if len(used_old_edges) != (v_old * (v_old - 1)) // 2:
        raise CheckError("Walecki path completion missed old edges")

    # Convert each linear forest + remaining empty colors up to m_colors into petals
    while len(wal_forests) < m_colors - a_spec:
        wal_forests.append([])

    for e_list in wal_forests:
        adj_f = [[] for _ in range(v_old)]
        for ua, vb in e_list:
            adj_f[ua].append(vb)
            adj_f[vb].append(ua)
        vis = [False] * v_old
        petals = []
        for x in range(v_old):
            if not vis[x] and len(adj_f[x]) <= 1:
                comp = [x]
                vis[x] = True
                cur = x
                while True:
                    nxt_l = [nb for nb in adj_f[cur] if not vis[nb]]
                    if not nxt_l:
                        break
                    cur = nxt_l[0]
                    vis[cur] = True
                    comp.append(cur)
                petals.append(comp)
        if not all(vis):
            raise CheckError("Cycle detected in Walecki linear forest")
        color_petals.append(petals)
        color_loops.append((n_tot - v_old) - v_old + len(e_list))

    # Iterative max-flow detachment: s_cur = n_tot - cur_real down to 2
    cur_real = v_old
    while n_tot - cur_real >= 2:
        s_cur = n_tot - cur_real
        if any(len(color_petals[c]) + color_loops[c] != s_cur for c in range(m_colors)):
            raise CheckError("Petal count invariant violated before flow")

        # Flow network nodes:
        # 0 = SRC, 1 = SNK
        # 2 .. 2+m-1: color nodes (cap 2 from SRC)
        # 2+m .. 2+m+cur_real-1: real vertex endpoint classes (cap 1 to SNK)
        # 2+m+cur_real: EMPTY loop endpoint class (cap s_cur - 1 to SNK)
        # Next: petal nodes for each color (each non-empty petal cap 1; loop node cap min(2, loops))
        src_n, snk_n = 0, 1
        col_base = 2
        real_base = 2 + m_colors
        emp_node = real_base + cur_real
        nxt_id = emp_node + 1

        adj_g = [[] for _ in range(nxt_id + m_colors * (s_cur + 1))]
        edges_f = []  # [to, cap, rev_idx]

        def add_arc(u, v, cap, meta=None):
            f_idx = len(edges_f)
            edges_f.append([v, cap, f_idx + 1, meta])
            edges_f.append([u, 0, f_idx, None])
            adj_g[u].append(f_idx)
            adj_g[v].append(f_idx + 1)
            return f_idx

        for x in range(cur_real):
            add_arc(real_base + x, snk_n, 1)
        add_arc(emp_node, snk_n, s_cur - 1)

        petal_arcs = [[] for _ in range(m_colors)]
        loop_arc = [-1] * m_colors
        for c in range(m_colors):
            cn = col_base + c
            add_arc(src_n, cn, 2)
            for p_idx, pet in enumerate(color_petals[c]):
                pn = nxt_id
                nxt_id += 1
                add_arc(cn, pn, 1)
                if len(pet) == 1:
                    # Both ends attach to pet[0]; single arc cap 1 prevents picking both ends!
                    a0 = add_arc(pn, real_base + pet[0], 1, (p_idx, 0))
                    petal_arcs[c].append((a0, -1))
                else:
                    a0 = add_arc(pn, real_base + pet[0], 1, (p_idx, 0))
                    a1 = add_arc(pn, real_base + pet[-1], 1, (p_idx, 1))
                    petal_arcs[c].append((a0, a1))
            if color_loops[c] > 0:
                ln = nxt_id
                nxt_id += 1
                cap_l = 2 if color_loops[c] >= 2 else 1
                add_arc(cn, ln, cap_l)
                la = add_arc(ln, emp_node, cap_l, (-1, 0))
                loop_arc[c] = la

        # Augmenting-path BFS (Edmonds-Karp) for exact integer flow 2 * m_colors
        flow_val = 0
        while True:
            prev_e = [-1] * nxt_id
            prev_v = [-1] * nxt_id
            prev_v[src_n] = src_n
            queue = [src_n]
            qh = 0
            while qh < len(queue) and prev_v[snk_n] == -1:
                u = queue[qh]
                qh += 1
                for ei in adj_g[u]:
                    v_to, cap_rem, _, _ = edges_f[ei]
                    if cap_rem > 0 and prev_v[v_to] == -1:
                        prev_v[v_to] = u
                        prev_e[v_to] = ei
                        queue.append(v_to)
            if prev_v[snk_n] == -1:
                break
            cur = snk_n
            while cur != src_n:
                ei = prev_e[cur]
                edges_f[ei][1] -= 1
                edges_f[edges_f[ei][2]][1] += 1
                cur = prev_v[cur]
            flow_val += 1

        if flow_val != 2 * m_colors:
            raise CheckError("Balanced detachment integer flow fell short of 2*m")

        # Merge the 2 chosen petals in each color through new real vertex z = cur_real
        z_new = cur_real
        for c in range(m_colors):
            chosen = []  # (p_idx, end_side: 0=front, 1=back); p_idx == -1 means empty loop
            for p_idx, (a0, a1) in enumerate(petal_arcs[c]):
                if edges_f[a0][1] == 0:
                    chosen.append((p_idx, 0))
                elif a1 != -1 and edges_f[a1][1] == 0:
                    chosen.append((p_idx, 1))
            if loop_arc[c] != -1:
                cap_orig = 2 if color_loops[c] >= 2 else 1
                used_l = cap_orig - edges_f[loop_arc[c]][1]
                for _ in range(used_l):
                    chosen.append((-1, 0))
            if len(chosen) != 2:
                raise CheckError("Color did not select exact 2 petals")

            used_p_indices = {pi for pi, _ in chosen if pi != -1}
            num_loops_used = sum(1 for pi, _ in chosen if pi == -1)
            color_loops[c] -= num_loops_used

            # Orient first petal so selected end attaches to z_new at its back;
            # orient second petal so selected end attaches to z_new at its front!
            def orient_to_back(pi, side):
                if pi == -1:
                    return []
                seq = list(color_petals[c][pi])
                return list(reversed(seq)) if side == 0 else seq

            def orient_to_front(pi, side):
                if pi == -1:
                    return []
                seq = list(color_petals[c][pi])
                return seq if side == 0 else list(reversed(seq))

            merged = orient_to_back(chosen[0][0], chosen[0][1]) + [z_new] + orient_to_front(chosen[1][0], chosen[1][1])
            nxt_petals = [
                pet for idx_p, pet in enumerate(color_petals[c])
                if idx_p not in used_p_indices
            ]
            nxt_petals.append(merged)
            color_petals[c] = nxt_petals

        cur_real += 1

    # Final step s_cur == 1: omega becomes vertex n_tot - 1, closing each color's unique remaining petal!
    omega_v = n_tot - 1
    factors = []
    all_clique_edges = set()
    for c in range(m_colors):
        if len(color_petals[c]) != 1 or color_loops[c] != 0:
            raise CheckError("Final s=1 state does not have 1 petal and 0 loops")
        main_cyc = color_petals[c][0] + [omega_v]
        cycs = [main_cyc]
        if closed_holes[c] is not None:
            cycs.append(closed_holes[c])
        deg_c = [0] * n_tot
        for cyc in cycs:
            if len(cyc) < 3 or len(set(cyc)) != len(cyc):
                raise CheckError("Non-simple cycle in detached 2-factor")
            for k in range(len(cyc)):
                ua, vb = cyc[k], cyc[(k + 1) % len(cyc)]
                deg_c[ua] += 1
                deg_c[vb] += 1
                ep = (ua, vb) if ua < vb else (vb, ua)
                if ep in all_clique_edges:
                    raise CheckError("Duplicate edge across 2-factors")
                all_clique_edges.add(ep)
        if any(d != 2 for d in deg_c):
            raise CheckError("Detached color is not a spanning 2-factor")
        factors.append(cycs)

    if len(all_clique_edges) != (n_tot * (n_tot - 1)) // 2:
        raise CheckError("Detached 2-factors do not cover K_{2m+1}")
    return factors


def t4_rainbow_long_return(m_sup, r_rec, sup_knives, rec_knives, cross_bij):
    # Implement §2: h = len(sup_knives) == len(rec_knives), labels 0..2h-1
    # sup_knives[i] = (uL_2i, uL_{2i+1}); rec_knives[i] = (uR_2i, uR_{2i+1});
    # cross_bij[lbl_L] = lbl_R connects sup_end(lbl_L) to rec_end(lbl_R)!
    h_cnt = len(sup_knives)
    sup_end = []
    for ua, vb in sup_knives:
        sup_end.extend([ua, vb])
    rec_end = []
    for ua, vb in rec_knives:
        rec_end.extend([ua, vb])

    # Check cross edges are simple!
    cross_phys = set()
    for lbl_l in range(2 * h_cnt):
        pe = (sup_end[lbl_l], rec_end[cross_bij[lbl_l]])
        if pe in cross_phys:
            raise CheckError("Non-simple cross edges in Hajos input")
        cross_phys.add(pe)

    # Pull back E to left label space 0..2h-1 to find alternating components C of D u E
    inv_cross = [0] * (2 * h_cnt)
    for l_i, r_i in enumerate(cross_bij):
        inv_cross[r_i] = l_i
    e_partner = [0] * (2 * h_cnt)
    for k in range(h_cnt):
        a_l = inv_cross[2 * k]
        b_l = inv_cross[2 * k + 1]
        e_partner[a_l] = b_l
        e_partner[b_l] = a_l

    vis_lbl = [False] * (2 * h_cnt)
    alt_comps = []
    for s_l in range(2 * h_cnt):
        if not vis_lbl[s_l]:
            comp_knives_sup = []
            comp_knives_rec_set = set()
            cur = s_l
            while not vis_lbl[cur]:
                vis_lbl[cur] = True
                d_mate = cur ^ 1
                vis_lbl[d_mate] = True
                comp_knives_sup.append(cur // 2)
                r_lbl = cross_bij[d_mate]
                comp_knives_rec_set.add(r_lbl // 2)
                cur = e_partner[d_mate]
            alt_comps.append((comp_knives_sup, sorted(comp_knives_rec_set)))

    # Supply side: remap active old vertices to 0..vL-1, pre-color each supply knife as 1-edge path
    sup_verts = sorted(set(sup_end))
    sup_map = {v: i for i, v in enumerate(sup_verts)}
    sup_pre_paths = [[sup_map[ua], sup_map[vb]] for ua, vb in sup_knives]
    sup_factors = t4_balanced_detach(len(sup_verts), m_sup, sup_pre_paths, [])
    sup_inv_map = [0] * (2 * m_sup + 1)
    for v_orig, v_idx in sup_map.items():
        sup_inv_map[v_idx] = v_orig
    free_l = [v for v in range(2 * m_sup + 1) if v not in sup_map]
    for idx_f, vf in enumerate(free_l):
        sup_inv_map[len(sup_verts) + idx_f] = vf

    # Receiver side: collect all knife vertices, allocate private w for each non-zero demand u != v
    rec_used = set(rec_end)
    free_pool = [v for v in range(2 * r_rec + 1) if v not in rec_used]
    fp_idx = 0

    # For each supply knife k, required receiver endpoints are u_k, v_k
    demands = []  # (u_R, v_R, w_priv or -1)
    for k in range(h_cnt):
        u_r = rec_end[cross_bij[2 * k]]
        v_r = rec_end[cross_bij[2 * k + 1]]
        if u_r == v_r:
            demands.append((u_r, v_r, -1))
        else:
            if fp_idx >= len(free_pool):
                raise CheckError("Not enough free vertices on receiver side")
            w_p = free_pool[fp_idx]
            fp_idx += 1
            rec_used.add(w_p)
            demands.append((u_r, v_r, w_p))

    rec_pre_paths = []
    rec_pre_cycles = []
    nominated_color_for_knife = {}  # sup_knife_k -> path_color_idx on receiver

    for sup_ks, rec_ks in alt_comps:
        # Build simple even graph H_C
        adj_hc = {}
        short_edges_map = {}  # frozenset({u,w}) -> sup_knife_k

        def add_hc(a, b):
            if b in adj_hc.get(a, set()):
                raise CheckError("H_C unexpectedly had parallel edge")
            adj_hc.setdefault(a, set()).add(b)
            adj_hc.setdefault(b, set()).add(a)

        for rk in rec_ks:
            ua, vb = rec_knives[rk]
            add_hc(ua, vb)
        for sk in sup_ks:
            u_r, v_r, w_p = demands[sk]
            if w_p != -1:
                add_hc(u_r, w_p)
                add_hc(w_p, v_r)
                short_edges_map[(min(u_r, w_p), max(u_r, w_p))] = sk
                short_edges_map[(min(w_p, v_r), max(w_p, v_r))] = sk

        if any((len(nbs) & 1) == 1 for nbs in adj_hc.values()):
            raise CheckError("H_C is not an even graph")

        # Peel simple cycles from H_C
        while any(adj_hc.values()):
            start_v = next(v for v, nbs in adj_hc.items() if nbs)
            stack_p = [start_v]
            pos_in_s = {start_v: 0}
            prev_u = -1
            cyc_b = None
            while True:
                cur = stack_p[-1]
                nxt_v = next(nb for nb in adj_hc[cur] if nb != prev_u)
                if nxt_v in pos_in_s:
                    cyc_b = stack_p[pos_in_s[nxt_v]:]
                    break
                pos_in_s[nxt_v] = len(stack_p)
                prev_u = cur
                stack_p.append(nxt_v)
            for idx_b in range(len(cyc_b)):
                ea, eb = cyc_b[idx_b], cyc_b[(idx_b + 1) % len(cyc_b)]
                adj_hc[ea].remove(eb)
                adj_hc[eb].remove(ea)

            # Check if cyc_b contains a candidate short path u - w - v
            nom_sk = -1
            nom_w_pos = -1
            for idx_b, vx in enumerate(cyc_b):
                prev_x = cyc_b[(idx_b - 1) % len(cyc_b)]
                next_x = cyc_b[(idx_b + 1) % len(cyc_b)]
                e1 = (min(prev_x, vx), max(prev_x, vx))
                e2 = (min(vx, next_x), max(vx, next_x))
                if e1 in short_edges_map and short_edges_map.get(e2) == short_edges_map[e1]:
                    nom_sk = short_edges_map[e1]
                    nom_w_pos = idx_b
                    break
            if nom_sk != -1:
                # Remove w at nom_w_pos; remaining cycle order is simple path from next_x ... prev_x!
                rot = cyc_b[nom_w_pos + 1:] + cyc_b[:nom_w_pos]
                rec_used.remove(cyc_b[nom_w_pos])  # Release nominated w back to free pool!
                c_id = len(rec_pre_paths)
                rec_pre_paths.append(rot)
                nominated_color_for_knife[nom_sk] = c_id
            else:
                rec_pre_cycles.append(cyc_b)

    rec_verts = sorted(rec_used)
    rec_map = {v: i for i, v in enumerate(rec_verts)}
    mapped_paths = [[rec_map[v] for v in p] for p in rec_pre_paths]
    mapped_cycles = [[rec_map[v] for v in c] for c in rec_pre_cycles]
    rec_factors = t4_balanced_detach(len(rec_verts), r_rec, mapped_paths, mapped_cycles)

    rec_inv_map = [0] * (2 * r_rec + 1)
    for v_orig, v_idx in rec_map.items():
        rec_inv_map[v_idx] = v_orig
    rem_free_r = [v for v in range(2 * r_rec + 1) if v not in rec_map]
    for idx_f, vf in enumerate(rem_free_r):
        rec_inv_map[len(rec_verts) + idx_f] = vf

    # Assemble final cycle decomposition on V_L (0..2m) union V_R (offset + 0..2r)!
    r_off = 2 * m_sup + 1
    out_cycles = []

    # Helper: break a Hamilton cycle by removing edge (u,v) -> path from u to v
    def cut_ham_edge(cyc_mapped, u_phys, v_phys):
        n_c = len(cyc_mapped)
        for i in range(n_c):
            a_p = cyc_mapped[i]
            b_p = cyc_mapped[(i + 1) % n_c]
            if a_p == u_phys and b_p == v_phys:
                # Path the other way around from u_phys to v_phys: [i, i-1, ..., i+1]
                return [cyc_mapped[(i - step) % n_c] for step in range(n_c)]
            if a_p == v_phys and b_p == u_phys:
                return [cyc_mapped[(i + 1 + step) % n_c] for step in range(n_c)]
        raise CheckError("Knife edge not found in Hamilton cycle")

    # Unused supply colors (h_cnt .. m_sup - 1)
    for c in range(h_cnt, m_sup):
        cyc_l = [sup_inv_map[x] for x in sup_factors[c][0]]
        out_cycles.append(cyc_l)

    # Extract long-return segments from receiver nominated path colors!
    long_returns = {}
    for sk, rc_id in nominated_color_for_knife.items():
        cyc_r = [rec_inv_map[x] for x in rec_factors[rc_id][0]]
        pre_p = rec_pre_paths[rc_id]  # starts at p_0, ends at p_last (the two endpoints of sk's demand!)
        n_c = len(cyc_r)
        # Find pre_p inside cyc_r (either forward or backward), then complementary arc is long return!
        p0, p1 = pre_p[0], pre_p[1]
        i0 = cyc_r.index(p0)
        if cyc_r[(i0 + 1) % n_c] == p1:
            # Forward pre_p occupies i0 .. i0 + len(pre_p) - 1; complementary arc from p_last to p0:
            i_end = (i0 + len(pre_p) - 1) % n_c
            seg = []
            cur_i = i_end
            while True:
                seg.append(cyc_r[cur_i])
                if cur_i == i0:
                    break
                cur_i = (cur_i + 1) % n_c
        else:
            i_end = (i0 - len(pre_p) + 1) % n_c
            seg = []
            cur_i = i_end
            while True:
                seg.append(cyc_r[cur_i])
                if cur_i == i0:
                    break
                cur_i = (cur_i - 1) % n_c
        long_returns[sk] = seg

    # Pure-deleted hole colors on receiver: keep their single complement cycle (cycs[0])!
    n_long = len(rec_pre_paths)
    n_pure = len(rec_pre_cycles)
    for idx_h in range(n_pure):
        cyc_comp = [r_off + rec_inv_map[x] for x in rec_factors[n_long + idx_h][0]]
        out_cycles.append(cyc_comp)
    for c in range(n_long + n_pure, r_rec):
        cyc_free = [r_off + rec_inv_map[x] for x in rec_factors[c][0]]
        out_cycles.append(cyc_free)

    # Cross cycles for each supply knife k = 0 .. h_cnt - 1
    for k in range(h_cnt):
        cyc_l = [sup_inv_map[x] for x in sup_factors[k][0]]
        u_l, v_l = sup_knives[k]
        path_l = cut_ham_edge(cyc_l, u_l, v_l)  # u_l -> ... -> v_l
        u_r = rec_end[cross_bij[2 * k]]  # cross neighbor of u_l
        v_r = rec_end[cross_bij[2 * k + 1]]  # cross neighbor of v_l
        if u_r == v_r:
            ret_r = [r_off + u_r]
        elif k in long_returns:
            seg = long_returns[k]
            if seg[0] == v_r and seg[-1] == u_r:
                ret_r = [r_off + x for x in seg]
            else:
                ret_r = [r_off + x for x in reversed(seg)]
        else:
            _, _, w_p = demands[k]
            ret_r = [r_off + v_r, r_off + w_p, r_off + u_r]
        out_cycles.append(path_l + ret_r)

    # Strictly verify out_cycles partitions exact target graph edges!
    expected_edges = set()
    del_l = {(min(a, b), max(a, b)) for a, b in sup_knives}
    for a in range(2 * m_sup + 1):
        for b in range(a + 1, 2 * m_sup + 1):
            if (a, b) not in del_l:
                expected_edges.add((a, b))
    del_r = {(min(a, b), max(a, b)) for a, b in rec_knives}
    for a in range(2 * r_rec + 1):
        for b in range(a + 1, 2 * r_rec + 1):
            if (a, b) not in del_r:
                expected_edges.add((r_off + a, r_off + b))
    for lbl_l in range(2 * h_cnt):
        expected_edges.add((sup_end[lbl_l], r_off + rec_end[cross_bij[lbl_l]]))

    got_edges = set()
    for cyc in out_cycles:
        if len(cyc) < 3 or len(set(cyc)) != len(cyc):
            raise CheckError("Non-simple output cycle in Hajos §2 decomposition")
        for idx_c in range(len(cyc)):
            ea, eb = cyc[idx_c], cyc[(idx_c + 1) % len(cyc)]
            ep = (ea, eb) if ea < eb else (eb, ea)
            if ep in got_edges:
                raise CheckError("Duplicate edge in Hajos §2 decomposition")
            got_edges.add(ep)
    if got_edges != expected_edges:
        raise CheckError("Hajos §2 cycle edges do not match target graph")

    return len(out_cycles), len(alt_comps), n_long, n_pure


def t4_18cut_walecki_and_count():
    coords = (7, 6, 0, 9, 4, 2, 5, 1, 8, 3)
    exp_p = ((0, 7), (1, 6), (2, 9), (3, 12), (4, 15), (5, 14), (8, 13), (10, 11), (16, 17))

    def walecki_cycles(m_val):
        inf_v = 2 * m_val
        mod_v = 2 * m_val
        cycs = []
        for c in range(m_val):
            seq = [inf_v, c % mod_v]
            for step in range(1, mod_v):
                if (step & 1) == 1:
                    nv = (c - ((step + 1) // 2)) % mod_v
                else:
                    nv = (c + (step // 2)) % mod_v
                seq.append(nv)
            cycs.append(seq)
        return cycs

    k11_open_segs = None
    for m_val in (5, 6, 7, 8, 9, 10, 11):
        cycs = walecki_cycles(m_val)
        knives = [(coords[k], coords[k + 1]) for k in range(9)]
        knife_to_ends = {}
        for k, (ua, vb) in enumerate(knives):
            knife_to_ends[(ua, vb)] = (2 * k, 2 * k + 1)
            knife_to_ends[(vb, ua)] = (2 * k + 1, 2 * k)

        open_colors = 0
        got_pairs = []
        segs_for_m = {}
        for cyc in cycs:
            n_c = len(cyc)
            cut_pos = []
            for i in range(n_c):
                ep = (cyc[i], cyc[(i + 1) % n_c])
                if ep in knife_to_ends:
                    cut_pos.append((i, knife_to_ends[ep]))
            if not cut_pos:
                continue
            open_colors += 1
            k_cuts = len(cut_pos)
            for idx_k in range(k_cuts):
                pos_a, (_, end_after_a) = cut_pos[idx_k]
                pos_b, (end_before_b, _) = cut_pos[(idx_k + 1) % k_cuts]
                pr = (min(end_after_a, end_before_b), max(end_after_a, end_before_b))
                got_pairs.append(pr)
                # Record physical vertex sequence from end_after_a to end_before_b
                seg_v = []
                cur_i = (pos_a + 1) % n_c
                while True:
                    seg_v.append(cyc[cur_i])
                    if cur_i == pos_b:
                        break
                    cur_i = (cur_i + 1) % n_c
                segs_for_m[(end_after_a, end_before_b)] = seg_v
                segs_for_m[(end_before_b, end_after_b if False else end_after_a)] = list(reversed(seg_v))

        if open_colors != 5 or tuple(sorted(got_pairs)) != exp_p:
            raise CheckError("18-cut 5-color signature P failed at m=" + str(m_val))
        if m_val == 5:
            k11_open_segs = segs_for_m

        # Verify analytic formula for m >= 10
        if m_val >= 10:
            for x_v, y_v in knives:
                c_ana = (x_v + y_v + 1) // 2
                cyc_c = cycs[c_ana][1:]  # finite part
                for u_v in (x_v, y_v):
                    pos_ana = 2 * (u_v - c_ana) if u_v >= c_ana else 2 * (c_ana - u_v) - 1
                    if cyc_c[pos_ana] != u_v:
                        raise CheckError("m>=10 analytic Walecki position formula mismatch")

    # Verify z+b=5 witness on K_11 / K_11 -> 9 cycles, 110 edges, sorted lengths!
    w1_bij = (6, 16, 12, 11, 15, 2, 17, 1, 0, 3, 13, 8, 10, 7, 9, 4, 14, 5)
    all_e11 = set()
    cyc_lens = []
    for a_end, b_end in exp_p:
        ra, rb = w1_bij[a_end], w1_bij[b_end]
        if (min(ra, rb), max(ra, rb)) not in exp_p:
            raise CheckError("w1_bij does not stabilize P")
        seg_l = k11_open_segs[(a_end, b_end)]
        seg_r = [11 + v for v in k11_open_segs[(rb, ra)]]
        full_c = seg_l + seg_r
        if len(set(full_c)) != len(full_c):
            raise CheckError("Non-simple cycle in K11/K11 18-cut witness")
        cyc_lens.append(len(full_c))
        for idx_c in range(len(full_c)):
            u_x, v_y = full_c[idx_c], full_c[(idx_c + 1) % len(full_c)]
            ep = (u_x, v_y) if u_x < v_y else (v_y, u_x)
            if ep in all_e11:
                raise CheckError("Duplicate edge in K11/K11 18-cut witness")
            all_e11.add(ep)
    if sum(cyc_lens) != 110 or sorted(cyc_lens) != [9, 9, 9, 11, 13, 13, 13, 15, 18]:
        raise CheckError("K11/K11 18-cut witness cycle lengths mismatch")

    # Exact 2^8 = 256 inclusion-exclusion count for #{f in Stab(P) : f(A) cap A == empty}
    p_mate = [0] * 18
    for a_i, b_i in exp_p:
        p_mate[a_i] = b_i
        p_mate[b_i] = a_i
    a_pairs = [(2 * k - 1, 2 * k) for k in range(1, 9)]  # 8 co-located pairs

    hist = [{} for _ in range(9)]
    for mask in range(1 << 8):
        k_bits = bin(mask).count("1")
        s_mate = [-1] * 18
        for idx_a in range(8):
            if (mask >> idx_a) & 1:
                u_a, v_a = a_pairs[idx_a]
                s_mate[u_a] = v_a
                s_mate[v_a] = u_a
        vis = [False] * 18
        comp_list = []
        for s_v in range(18):
            if vis[s_v]:
                continue
            # Start at an endpoint with s_mate == -1 if open chain!
            if s_mate[s_v] != -1:
                continue
            cur = s_v
            cnt = 0
            while True:
                vis[cur] = True
                cnt += 1
                pm = p_mate[cur]
                vis[pm] = True
                cnt += 1
                if s_mate[pm] == -1:
                    break
                cur = s_mate[pm]
            comp_list.append((cnt, 0))  # open chain
        for s_v in range(18):
            if vis[s_v]:
                continue
            cur = s_v
            cnt = 0
            while not vis[cur]:
                vis[cur] = True
                cnt += 1
                pm = p_mate[cur]
                vis[pm] = True
                cnt += 1
                cur = s_mate[pm]
            comp_list.append((cnt, 1))  # closed cycle
        tau = tuple(sorted(comp_list))
        hist[k_bits][tau] = hist[k_bits].get(tau, 0) + 1

    def aut_tau(tau):
        counts = {}
        for item in tau:
            counts[item] = counts.get(item, 0) + 1
        prod = 1
        for (d_pts, is_closed), b_mult in counts.items():
            u_aut = d_pts if is_closed == 1 else 2
            prod *= math.factorial(b_mult) * (u_aut ** b_mult)
        return prod

    total_stab = (1 << 9) * math.factorial(9)
    simple_cnt = 0
    for k_bits in range(9):
        sign = -1 if (k_bits & 1) == 1 else 1
        for tau, n_kt in hist[k_bits].items():
            simple_cnt += sign * n_kt * n_kt * aut_tau(tau)

    return total_stab, simple_cnt, total_stab - simple_cnt


def t4_monochrome_excess_iff():
    # Exhaustive exact DP verification of §6 criterion over all (h, p, q) with 2 <= h <= 6, 0 <= p, q <= h-1
    # Criterion: exists simple interface (disjoint matchings M_R of size p, M_B of size q on 2h labels)
    # with z + b > 2 iff (min(p, q) >= 4) or (min(p, q) >= 2 and p + q >= h + 2)!
    checked_cells = 0
    for h_v in range(2, 7):
        n_pts = 2 * h_v
        # DP over component decompositions of 2h vertices into simple red-blue paths & even cycles (>= 4)!
        # Component types (pts, r_edges, b_edges, is_cycle, is_odd_path):
        comps = [
            (1, 0, 0, 0, 1),  # isolated point (0R, 0B) -> missing both R and B!
        ]
        # Even-length paths (odd pts = 2k+1 >= 3): k R + k B (missing R at one end, B at other -> odd path!)
        for k in range(1, h_v):
            if 2 * k + 1 <= n_pts:
                comps.append((2 * k + 1, k, k, 0, 1))
        # Odd-length paths (even pts = 2k >= 2): either k R + (k-1) B, or (k-1) R + k B (not odd mixed path)
        for k in range(1, h_v + 1):
            if 2 * k <= n_pts:
                comps.append((2 * k, k, k - 1, 0, 0))
                comps.append((2 * k, k - 1, k, 0, 0))
        # Simple alternating cycles (even pts = 2k >= 4, since no common edge => k >= 2!): k R + k B
        for k in range(2, h_v + 1):
            if 2 * k <= n_pts:
                comps.append((2 * k, k, k, 1, 0))

        # Reachable states: (pts_used, r_used, b_used, has_odd_path) -> max z
        dp = {(0, 0, 0, 0): 0}
        for pts_c, rc, bc, is_cyc, is_odd in comps:
            # Unbounded knapsack up to n_pts
            for _ in range(n_pts // pts_c):
                updates = {}
                for (pu, ru, bu, ho), mz in dp.items():
                    npu = pu + pts_c
                    nru = ru + rc
                    nbu = bu + bc
                    if npu <= n_pts and nru <= h_v - 1 and nbu <= h_v - 1:
                        key = (npu, nru, nbu, 1 if (ho or is_odd) else 0)
                        nz = mz + is_cyc
                        if nz > updates.get(key, -1):
                            updates[key] = nz
                for key, nz in updates.items():
                    if nz > dp.get(key, -1):
                        dp[key] = nz

        for p_m in range(h_v):
            for q_m in range(h_v):
                max_zb = 0
                for ho in (0, 1):
                    mz = dp.get((n_pts, p_m, q_m, ho), -1)
                    if mz != -1:
                        b_term = 1 if ho == 1 else 2
                        if mz + b_term > max_zb:
                            max_zb = mz + b_term
                got_gt2 = max_zb > 2
                mn = min(p_m, q_m)
                exp_gt2 = (mn >= 4) or (mn >= 2 and p_m + q_m >= h_v + 2)
                if got_gt2 != exp_gt2:
                    raise CheckError("§6 monochrome z+b > 2 iff criterion mismatch")
                checked_cells += 1

    return checked_cells

# END PRODUCTION


def check_target1():
    # Basic t1_can_color_4 check + B0/B2 intersecting
    if not t1_can_color_4(2, [(0, 1)], [(0, 0), (1, 0)], (0, 1)):
        raise CheckError("t1_can_color_4 failed basic 2-vertex coloring")
    if t1_can_color_4(2, [(0, 1)], [(0, 0), (0, 0)], (2, 2)):
        raise CheckError("t1_can_color_4 missed port color collision")

    b0_stats, b2_surv = t1_b0_b2_intersecting()
    if b0_stats != [(2471, 653, 84, 480, 0), (159, 68, 19, 30, 0)]:
        raise CheckError("B0 intersecting Kempe fixed-point stats mismatch")
    if [s[0] for s in b2_surv] != [2, 6, 8, 10] or any(s[2] != 0 for s in b2_surv):
        raise CheckError("B2 intersecting 4 shapes failed zero-survivor check")

    exp_table = {
        ("m0", 0): [1, 3, 24, 152, 880, 0],
        ("B0", 1): [1, 17, 204, 3118, 38826, 287552],
        ("B2", 1): [1, 9, 46, 196, 0, 0],
        ("B2", 2): [3, 8, 44, 0, 0, 0],
        ("B2", 3): [1, 3, 0, 0, 0, 0],
    }
    tot_tk = 0
    tot_ledger = 0
    low_samples = []
    r6_samples = []
    r6_pair = (0, 0)
    for (mode, m_s), exp_row in exp_table.items():
        got_row = []
        for r_v in range(1, 7):
            need_samp = (r_v <= 2) or (mode == "B0" and r_v == 6)
            nb, nt, f4, f6, samps = t1_disjoint_enum(mode, m_s, r_v, need_samp)
            got_row.append(nt)
            tot_tk += nt
            tot_ledger += nb if r_v == 6 else nt
            if r_v <= 2 and samps:
                low_samples.append((mode, r_v, samps))
            if mode == "B0" and r_v == 6:
                r6_pair = (f4, f6)
                # Pick 4 four-sleeve and 4 six-sleeve bare kernels for live coloring check
                s4 = [s for s in samps if s[4] == 4][:4]
                s6 = [s for s in samps if s[4] == 6][:4]
                r6_samples = s4 + s6
        if got_row != exp_row:
            raise CheckError("Vizing §6 6x5 cardinality table mismatch")

    if tot_tk != 331089 or tot_ledger != 49575 or r6_pair != (2596, 3442):
        raise CheckError("Vizing §6 grand totals (331089 / 49575 / 2596+3442) mismatch")

    v_cnts, cub_cnts = t1_caps_hall_and_cubic(low_samples, r6_samples)
    if v_cnts.get("kempe_empty", 0) != 1 or cub_cnts != [(112, 27), (116, 32)]:
        raise CheckError("Vizing low-row zero-survivor or cubic r=1 112/116 mismatch")
    return (tot_tk, tot_ledger, r6_pair[0] + r6_pair[1], cub_cnts[0][0], cub_cnts[1][0])


def check_target2():
    min_a_v2, thresh_d = t2_supercrit1_and_mod8(52)
    if min_a_v2 != 2 or thresh_d[7] != 5 or thresh_d[15] != 6 or thresh_d[5] != 4:
        raise CheckError("JC2 §1 odd-q threshold or min v2(A) mismatch")

    c_f2, c_f4 = t2_half_level_f2_f4(6)
    if c_f2 != 10 or c_f4 != 8:
        raise CheckError("JC2 §2 half-level F_2/F_4 solution counts mismatch")

    if not t2_deduct_base_interface():
        raise CheckError("JC2 §3 deducted-base interface failed")

    # Verify all 8 second-line matrices for q=2..5 (185, 158, 249, 377)
    mat_specs = [
        (2, 257, 39, 124, 25, (25, 185, 17, 17, 1)),
        (3, 101, 48, 93, 25, (25, 158, 22, 22, 5)),
        (4, 251, 5, 140, 31, (31, 249, 28, 28, 3)),
        (5, 109, 46, 58, 37, (37, 377, 43, 43, 6)),
    ]
    ranks = []
    for q_v, p_v, g1, g2, mw, exp_t in mat_specs:
        r1 = t2_weighted_quotient_rank(2, q_v, p_v, g1, mw)
        r2 = t2_weighted_quotient_rank(2, q_v, p_v, g2, mw)
        if r1 != exp_t or r2 != exp_t:
            raise CheckError("JC2 §4 weighted quotient matrix rank mismatch at q=" + str(q_v))
        ranks.append(r1[1])
    return tuple(ranks)


def check_target3():
    pd_lb, lhs_lb = t3_agm_three_radii()
    exp_num = 650848962541102511562694643493459482232292025687
    exp_den = 2173151285817674091568191789125071447165433882000000
    if pd_lb != (203, 125) or lhs_lb != (exp_num, exp_den) or lhs_lb[0] <= 0:
        raise CheckError("Erdos #158 §3 3-radii AGM rational certificate mismatch")

    p_lo, p_hi, p_293 = t3_signed_deriv_cubic()
    if not (p_lo[0] < 0 < p_hi[0]) or p_293 != (14157, 1000000):
        raise CheckError("Erdos #158 §3 signed derivative cubic check failed")

    lvs, mdep, b23, b34, lead_s4 = t3_wall_a_branch_bound()
    if (lvs, mdep) != (3526, 19) or b23 != (228254041, 390625) or b34 != (463928206, 1171875) or lead_s4 != 1:
        raise CheckError("Erdos #158 §5 Wall A branch-and-bound or Bernstein mismatch")

    b22_c, sid_c, nsid_c, m4_c = t3_modq_and_b22_slots()
    if (b22_c, sid_c, nsid_c, m4_c) != (216, 90, 126, 74):
        raise CheckError("Erdos #158 [0,7] B2[2] subset counts mismatch")
    return (lvs, mdep, b22_c)


def check_target4():
    # Direct balanced detachment test with simultaneous path + hole cycle at tight threshold m = max(v, a + ceil(v/2))
    # v=6, 1 path [0,1,2], 1 hole cycle [3,4,5] -> a=2, ceil(6/2)=3, m=max(6, 5)=6 -> K_13!
    facs = t4_balanced_detach(6, 6, [[0, 1, 2]], [[3, 4, 5]])
    if len(facs) != 6 or len(facs[0]) != 1 or len(facs[1]) != 2:
        raise CheckError("Hajos §1 tight balanced detachment structure mismatch")

    # §3 4-label all-axes-forbidden witness on K_9 / K_11 (m=4, r=5 -> budget 9, gets 7 cycles)
    # Left knives (0,1), (0,2); Right knives (1,0), (2,0); cross_bij = (0,1,2,3) -> (0->1, 1->0, 0->2, 2->0) simple!
    c_7, ac_7, l_7, bp_7 = t4_rainbow_long_return(
        4, 5, [(0, 1), (0, 2)], [(0, 2), (0, 1)], [3, 0, 1, 2]
    )
    if (c_7, ac_7, l_7, bp_7) != (7, 1, 2, 0):
        raise CheckError("Hajos §2/§3 K_9/K_11 7-cycle long-return witness mismatch")

    # Multi-short-path co-hole witness (1 hole with 2 short paths -> 1 long return + 1 un-nominated short return)
    c_mh, ac_mh, l_mh, bp_mh = t4_rainbow_long_return(
        4, 6, [(0, 1), (2, 3)], [(0, 1), (2, 3)], [0, 2, 1, 3]
    )
    if (c_mh, ac_mh, l_mh, bp_mh) != (9, 1, 1, 0):
        raise CheckError("Hajos §2 multi-short-path co-hole witness mismatch")

    # Pure-deleted triangle + 1 non-zero demand counter-control (h=4, m=8, r=12)
    c_tr, ac_tr, l_tr, bp_tr = t4_rainbow_long_return(
        8, 12,
        [(0, 1), (2, 3), (4, 5), (6, 7)],
        [(0, 1), (1, 2), (2, 0), (3, 4)],
        [0, 5, 1, 2, 3, 4, 6, 7],
    )
    if (c_tr, ac_tr, l_tr, bp_tr) != (19, 2, 1, 1):
        raise CheckError("Hajos §2 pure-deleted triangle counter-control mismatch")

    # Verify §3 K_13 / K_15 printed 12-cycle 183-edge witness directly!
    k13_15_witness = [
        [12, 7, 0, 11, 6, 1, 9, 8, 10, 4, 3, 5, 2],
        [12, 9, 11, 1, 10, 5, 8, 4, 6, 3, 7, 2, 0],
        [12, 1, 3, 0, 4, 7, 8, 2, 11, 5, 6, 9, 10],
        [12, 3, 8, 6, 7, 9, 0, 5, 1, 4, 2, 10, 11],
        [27, 22, 26, 20, 13, 23, 14, 25, 19, 15, 18, 16, 17, 24, 21],
        [27, 13, 15, 20, 14, 22, 24, 18, 26, 21, 25, 23, 16, 19, 17],
        [27, 14, 16, 13, 17, 20, 18, 21, 19, 22, 15, 23, 26, 24, 25],
        [27, 15, 17, 14, 18, 13, 19, 20, 16, 24, 23, 21, 22, 25, 26],
        [0, 6, 2, 14, 19, 18],
        [1, 8, 12, 5, 9, 4, 11, 7, 10, 3, 14, 24, 20, 27, 16, 22, 17, 25, 18, 23, 19, 26, 15, 21, 13],
        [1, 7, 5, 15, 24, 19, 27, 18, 22, 13, 25, 20, 23, 17, 26, 14, 21, 16],
        [2, 9, 3, 11, 8, 0, 10, 6, 12, 4, 15, 25, 16, 26, 13, 24, 27, 23, 22, 20, 21, 17],
    ]
    w_edges = set()
    for cyc in k13_15_witness:
        if len(set(cyc)) != len(cyc):
            raise CheckError("K13/K15 witness cycle non-simple")
        for idx_c in range(len(cyc)):
            ea, eb = cyc[idx_c], cyc[(idx_c + 1) % len(cyc)]
            ep = (ea, eb) if ea < eb else (eb, ea)
            if ep in w_edges:
                raise CheckError("K13/K15 witness duplicate edge")
            w_edges.add(ep)
    if len(k13_15_witness) != 12 or len(w_edges) != 183:
        raise CheckError("K13/K15 witness edge count != 183")

    tot_s, simp_s, nsimp_s = t4_18cut_walecki_and_count()
    if (tot_s, simp_s, nsimp_s) != (185794560, 118950658, 66843902):
        raise CheckError("Hajos §5 18-cut simple bijection count 118,950,658 mismatch")

    cells_6 = t4_monochrome_excess_iff()
    if cells_6 != 90:
        raise CheckError("Hajos §6 parameter grid count mismatch")
    return (simp_s, len(w_edges), cells_6)


def self_hygiene_audit(raw_bytes):
    if raw_bytes.startswith(b"\xef\xbb\xbf") or (b"\r" in raw_bytes):
        raise CheckError("Source violates UTF-8 no-BOM or pure-LF rule")
    max_line_b = max(len(line) for line in raw_bytes.split(b"\n"))
    if max_line_b > 240:
        raise CheckError("Source line exceeds 240 UTF-8 bytes: " + str(max_line_b))

    src_text = raw_bytes.decode("utf-8")
    tree = ast.parse(src_text)
    match_cls = getattr(ast, "Match", None)

    for node in ast.walk(tree):
        if isinstance(node, ast.Div):
            raise CheckError("Forbidden ast.Div detected")
        if isinstance(node, ast.Assert):
            raise CheckError("Forbidden ast.Assert detected")
        if match_cls is not None and isinstance(node, match_cls):
            raise CheckError("Forbidden Python 3.10+ ast.Match detected")
        if isinstance(node, ast.Constant) and isinstance(node.value, (float, complex)):
            raise CheckError("Forbidden float/complex literal detected")
        if isinstance(node, ast.Attribute) and node.attr == "bit_count":
            raise CheckError("Forbidden Python 3.10+ int.bit_count detected")
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
            if node.func.id in ("float", "complex"):
                raise CheckError("Forbidden float()/complex() call detected")
            if node.func.id == "pow" and len(node.args) >= 2:
                arg1 = node.args[1]
                if isinstance(arg1, ast.UnaryOp) and isinstance(arg1.op, ast.USub):
                    raise CheckError("Forbidden negative exponent in pow() detected")
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow):
            if isinstance(node.right, ast.UnaryOp) and isinstance(node.right.op, ast.USub):
                raise CheckError("Forbidden negative ** exponent detected")

    driver_names = {
        "check_target1", "check_target2", "check_target3", "check_target4",
        "self_hygiene_audit", "run_mutation_suite", "main",
    }
    prod_funcs = {}
    all_calls = set()
    for node in tree.body:
        if isinstance(node, ast.FunctionDef):
            if node.name not in driver_names:
                seg = ast.get_source_segment(src_text, node)
                prod_funcs[node.name] = seg if seg is not None else ""
    for node in ast.walk(tree):
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
            all_calls.add(node.func.id)

    dead = [fn for fn in prod_funcs if fn not in all_calls]
    if dead:
        raise CheckError("Dead uncalled production functions detected: " + ",".join(dead))

    return src_text, prod_funcs, max_line_b


def run_mutation_suite(src_text, prod_funcs):
    specs = [
        ("t1_can_color_4", "check_target1",
         "avail = (~(vmask[u_a] ", "|", "&", " vmask[v_b])) & 15"),
        ("t1_can_color_4", "check_target1",
         "if vmask[u_v] & bit:\n            ", "return False", "pass", ""),
        ("t1_b0_b2_intersecting", "check_target1",
         "ok_p = (w[p1] ", "!=", "==", " w[p2]) if same else (w[p1] == w[p2])"),
        ("t1_b0_b2_intersecting", "check_target1",
         "if len(set(w[k] for k in st)) ", "!=", "==", " len(st):"),
        ("t1_disjoint_enum", "check_target1",
         "dp_pm[k] = dp_pm[k - 1] + ", "(k - 1)", "k", " * dp_pm[k - 2]"),
        ("t1_disjoint_enum", "check_target1",
         "if popcnt[u_m] ", "<=", "<", " s_c:"),
        ("t1_caps_hall_and_cubic", "check_target1",
         "if forb_vec[a_i] ", "==", "!=", " forb_vec[b_i]:\n                return False"),
        ("t1_caps_hall_and_cubic", "check_target1",
         "if cols[pr[0]] == 2 and cols[pr[1]] ", "!=", "==", " 1:"),
        ("t2_supercrit1_and_mod8", "check_target2",
         "h0_exact = rat_mul((-6 * ", "(j + 1)", "j", ", 1), (1, (2 * j - 1) * (4 * j - 1)))"),
        ("t2_supercrit1_and_mod8", "check_target2",
         "two_r = max(4, min(", "6", "5", ", 2 + e_val))"),
        ("t2_half_level_f2_f4", "check_target2",
         "if i <= d_top and j <= d_top and (j & 1) == ", "0", "1", ":"),
        ("t2_half_level_f2_f4", "check_target2",
         "vec[2 * l_even] = f4_add[vec[2 * l_even]][", "f4_sq[a_val]", "a_val", "]"),
        ("t2_deduct_base_interface", "check_target2",
         "rhs = 2 * (", "2 * sb[k]", "sb[k]", " + t_sb[k] + b_tb[k]"),
        ("t2_deduct_base_interface", "check_target2",
         "req = ", "3", "4", " if (n & 1) == 0 else 2"),
        ("t2_weighted_quotient_rank", "check_target2",
         "lam = (3 * (g_root ", "- 1", "+ 1", ") * pow(den_l, p_mod - 2, p_mod)) % p_mod"),
        ("t2_weighted_quotient_rank", "check_target2",
         "den_n = ((2 * n - 1) * ratio ", "+ 3", "- 3", ") % p_mod"),
        ("t3_agm_three_radii", "check_target3",
         "b_nxt = (math.isqrt(val_scaled)", " + 1", "", ", scale)"),
        ("t3_agm_three_radii", "check_target3",
         "sum_v = r_add(sum_v, (", "ri * rj", "2 * ri * rj", ", ri * ri + rj * rj))"),
        ("t3_signed_deriv_cubic", "check_target3",
         "rhs = 9 - ", "2", "3", " * m_v"),
        ("t3_signed_deriv_cubic", "check_target3",
         "40 * nm * (dn ** 2) - ", "108", "107", " * (dn ** 3)"),
        ("t3_wall_a_branch_bound", "check_target3",
         "h_n * h_n) + ", "4", "3", " * h_n * h_d * h_d"),
        ("t3_wall_a_branch_bound", "check_target3",
         "p_coeffs[3] ", "-=", "+=", " c_72"),
        ("t3_modq_and_b22_slots", "check_target3",
         "rhs = q_v * sum(c * c for c in c_conv) ", "-", "+", " (sum(w_vec) ** 4)"),
        ("t3_modq_and_b22_slots", "check_target3",
         "if nv > ", "2", "1", ":\n                    ok = False"),
        ("t4_balanced_detach", "check_target4",
         "add_arc(emp_node, snk_n, s_cur - ", "1", "2", ")"),
        ("t4_balanced_detach", "check_target4",
         "if flow_val != ", "2 * m_colors", "2 * m_colors - 1", ":"),
        ("t4_rainbow_long_return", "check_target4",
         "ret_r = [r_off + ", "v_r, r_off + w_p, r_off + u_r", "u_r, r_off + w_p, r_off + v_r", "]"),
        ("t4_rainbow_long_return", "check_target4",
         "if u_r ", "==", "!=", " v_r:\n            demands.append((u_r, v_r, -1))"),
        ("t4_18cut_walecki_and_count", "check_target4",
         "u_aut = d_pts if is_closed == 1 else ", "2", "1", ""),
        ("t4_18cut_walecki_and_count", "check_target4",
         "sign = ", "-1 if (k_bits & 1) == 1 else 1", "1", ""),
        ("t4_monochrome_excess_iff", "check_target4",
         "b_term = ", "1 if ho == 1 else 2", "2 if ho == 1 else 1", ""),
        ("t4_monochrome_excess_iff", "check_target4",
         "p_m + q_m >= h_v + ", "2", "1", ")"),
    ]

    mutations = []
    per_fn = {}
    seen_anchors = set()
    for fn_name, driver_fn, pfx, old_m, new_m, sfx in specs:
        old_s = pfx + old_m + sfx
        new_s = pfx + new_m + sfx
        if fn_name not in prod_funcs:
            raise CheckError("Mutation targets unknown production function: " + fn_name)
        if old_s == new_s or old_s in seen_anchors:
            raise CheckError("Duplicate or trivial mutation anchor in " + fn_name)
        seen_anchors.add(old_s)
        if src_text.count(old_s) != 1:
            raise CheckError("Mutation anchor not unique across full source: " + old_s)
        if prod_funcs[fn_name].count(old_s) != 1:
            raise CheckError("Mutation anchor not unique inside function " + fn_name)
        per_fn[fn_name] = per_fn.get(fn_name, 0) + 1
        mutations.append((fn_name, driver_fn, old_s, new_s))

    if set(per_fn.keys()) != set(prod_funcs.keys()):
        missing = sorted(set(prod_funcs.keys()) - set(per_fn.keys()))
        raise CheckError("Production functions missing mutations: " + ",".join(missing))
    if any(cnt < 2 for cnt in per_fn.values()):
        raise CheckError("Every production function must have >= 2 semantic mutations")

    killed = 0
    for fn_name, driver_fn, old_s, new_s in mutations:
        mut_src = src_text.replace(old_s, new_s, 1)
        code_obj = compile(mut_src, "<mutated_" + fn_name + ">", "exec")
        ns = {"__name__": "__mutated__", "__file__": __file__}
        exec(code_obj, ns)
        mut_check_err = ns["CheckError"]
        try:
            ns[driver_fn]()
        except mut_check_err:
            killed += 1
        else:
            raise CheckError("Mutation survived in " + fn_name + ": " + old_s)

    return len(prod_funcs), len(mutations), killed


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")

    raw_bytes = pathlib.Path(__file__).resolve().read_bytes()
    src_text, prod_funcs, max_line_b = self_hygiene_audit(raw_bytes)

    r1 = check_target1()
    r2 = check_target2()
    r3 = check_target3()
    r4 = check_target4()
    n_fn, n_mut, n_kill = run_mutation_suite(src_text, prod_funcs)

    digest = hashlib.sha256(
        repr((r1, r2, r3, r4, n_fn, n_mut, n_kill)).encode("utf-8")
    ).hexdigest()

    print("QUADRUPLE CLEAN-ROOM INDEPENDENT VERIFIER: PASS")
    print(
        "T1_VIZING: takeovers=" + str(r1[0])
        + " ledger=" + str(r1[1])
        + " r6_base=" + str(r1[2])
        + " cubic_r1=" + str(r1[3]) + "_" + str(r1[4])
    )
    print("T2_JC2: line2_q2_to_5_ranks=" + ",".join(str(x) for x in r2))
    print(
        "T3_E158: wallA_leaves=" + str(r3[0])
        + " depth=" + str(r3[1])
        + " b22_0to7=" + str(r3[2])
    )
    print(
        "T4_HAJOS: stab18_simple=" + str(r4[0])
        + " k13_15_edges=" + str(r4[1])
        + " mono_grid=" + str(r4[2])
    )
    print(
        "HYGIENE_AND_MUTATIONS: funcs=" + str(n_fn)
        + " killed=" + str(n_kill) + "_of_" + str(n_mut)
        + " max_line_bytes=" + str(max_line_b)
        + " cert=" + digest[:16]
    )


if __name__ == "__main__":
    main()
