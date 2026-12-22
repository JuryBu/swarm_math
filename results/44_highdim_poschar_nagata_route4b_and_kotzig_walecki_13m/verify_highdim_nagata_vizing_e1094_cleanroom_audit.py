#!/usr/bin/env python3
"""clean-room independent VERIFIER (HIGHDIM_NAGATA_AUD).

Audits Target A (r26-viz_u3_prior Vizing stage), Target B (r26-e1094_prior Erdos #1094/#1093),
and Target C (nagata_r4b Route 4B High-Dim Nagata). Pure Python 3.9+ stdlib,
zero floats, zero assert, zero Div, zero negative powers, <=240B lines, LF.
"""

import sys
import math
from itertools import combinations, permutations


class AuditFailure(RuntimeError):
    """Dedicated semantic failure exception for clean-room audit checks."""


def require(cond, msg):
    if not cond:
        raise AuditFailure(msg)


# === PRODUCTION CORE START ===

POW3 = (1, 3, 9, 27, 81, 243, 729, 2187, 6561, 19683)
AXIS_CACHE = {}
ACUBES_CACHE = {}
KEMPE_CACHE = {}


def popcnt(x):
    return bin(x).count("1")


def isqrt_floor(n):
    require(n >= 0, "isqrt negative")
    return math.isqrt(n)


def modinv_pos(a, m):
    require(m > 1, "modulus must exceed 1")
    t0, t1 = 0, 1
    r0, r1 = m, a % m
    while r1 != 0:
        q = r0 // r1
        t0, t1 = t1, t0 - q * t1
        r0, r1 = r1, r0 - q * r1
    require(r0 == 1, "non-invertible element")
    return t0 % m


def sieve_primes_upto(limit):
    flags = bytearray([1]) * (limit + 1)
    flags[0] = 0
    flags[1] = 0
    r = isqrt_floor(limit)
    for p in range(2, r + 1):
        if flags[p]:
            start = p * p
            cnt = ((limit - start) // p) + 1
            flags[start:limit + 1:p] = bytearray(cnt)
    return [i for i in range(2, limit + 1) if flags[i]]


def vp_int(n, p):
    require(n > 0 and p >= 2, "invalid vp_int args")
    c = 0
    while n % p == 0:
        n //= p
        c += 1
    return c


# --- Target A Production Kernels ---

def analyze_5port_cap_and_bridges():
    idx_5 = (0, 1, 2, 3, 4)
    wirings = []
    for c0 in combinations(idx_5, 2):
        rem0 = [x for x in idx_5 if x not in c0]
        for mid in rem0:
            c2 = tuple(x for x in rem0 if x != mid)
            if c0 < c2:
                wirings.append((c0, (mid,), c2))
    sig_valid = {}
    for d_cnt in range(6):
        s_cnt = 5 - d_cnt
        ports = (0,) * d_cnt + (1,) * s_cnt
        good_w = 0
        for c0, c1, c2 in wirings:
            ok_side = False
            for s0 in (0, 1):
                for s1 in (0, 1):
                    for s2 in (0, 1):
                        flaw = [0, 0]
                        for p in c0:
                            if ports[p] == s0:
                                flaw[s0] += 1
                        for p in c1:
                            if ports[p] == s1:
                                flaw[s1] += 1
                        for p in c2:
                            if ports[p] == s2:
                                flaw[s2] += 1
                        if s0 == s1:
                            flaw[s0] += 1
                        if s1 == s2:
                            flaw[s1] += 1
                        if flaw[0] <= 1 and flaw[1] <= 1:
                            ok_side = True
                            break
                    if ok_side:
                        break
                if ok_side:
                    break
            if ok_side:
                good_w += 1
        sig_valid[(d_cnt, s_cnt)] = good_w

    sol2 = 0
    for d_p in range(3):
        s_p = 2 - d_p
        for b in range(s_p + 1):
            for a in range(12):
                if a + b > 0 and (3 * a - d_p == 3 * b - s_p):
                    e_int = 3 * b - s_p
                    if 0 <= e_int <= a * b and (b == 0 or a >= 2):
                        sol2 += 1

    sol3 = []
    for d_p in range(4):
        s_p = 3 - d_p
        for b in range(s_p + 1):
            for a in range(8):
                if a + b > 0 and (3 * a - d_p == 3 * b - s_p):
                    e_int = 3 * b - s_p
                    if 0 <= e_int <= a * b and (b == 0 or a >= 2):
                        rem_ports = 5 - (d_p + s_p)
                        sol3.append((d_p, s_p, a, b, rem_ports))
    return len(wirings), sig_valid, sol2, sol3


def count_ie_pairings_by_t(a_slots, f_forb):
    out = []
    for t in range((a_slots // 2) + 1):
        ways = 0
        lim = f_forb if f_forb < t else t
        for j in range(lim + 1):
            rem = t - j
            df = 1
            for odd in range(1, 2 * rem, 2):
                df *= odd
            term = math.comb(f_forb, j) * math.comb(a_slots - 2 * j, 2 * rem) * df
            if j & 1:
                ways -= term
            else:
                ways += term
        out.append(ways)
    return tuple(out)


def strict_hall_masks(col_masks):
    m = len(col_masks)
    if m == 0:
        return True
    unions = [0] * (1 << m)
    for idx in range(m):
        bit = 1 << idx
        cm = col_masks[idx]
        for prev in range(bit):
            nm = unions[prev] | cm
            unions[prev | bit] = nm
            if popcnt(nm) < popcnt(prev | bit) + 1:
                return False
    return True


def enum_uk3_base_cores(r):
    row_perms = list(permutations(range(r)))
    pm_tab = []
    for p in row_perms:
        arr = [0] * (1 << r)
        for ms in range(1 << r):
            val = 0
            for i in range(r):
                if (ms >> i) & 1:
                    val |= (1 << p[i])
            arr[ms] = val
        pm_tab.append(arr)

    deg2 = [(1 << i) | (1 << j) for i, j in combinations(range(r), 2)]
    deg3 = [(1 << i) | (1 << j) | (1 << k) for i, j, k in combinations(range(r), 3)]
    min_e2 = (r - 4) if r >= 4 else 0
    max_e2 = r - 1
    cur_set = {()}
    forest_list = [()] if min_e2 == 0 else []
    for e_cnt in range(1, max_e2 + 1):
        nxt_set = set()
        for f_tup in cur_set:
            parent = list(range(r))
            degs = [0] * r
            for ms in f_tup:
                u = (ms & -ms).bit_length() - 1
                v = (ms ^ (1 << u)).bit_length() - 1
                degs[u] += 1
                degs[v] += 1
                while parent[u] != u:
                    u = parent[u]
                while parent[v] != v:
                    v = parent[v]
                parent[u] = v
            for ms in deg2:
                u = (ms & -ms).bit_length() - 1
                v = (ms ^ (1 << u)).bit_length() - 1
                if degs[u] >= 3 or degs[v] >= 3:
                    continue
                ru, rv = u, v
                while parent[ru] != ru:
                    ru = parent[ru]
                while parent[rv] != rv:
                    rv = parent[rv]
                if ru == rv:
                    continue
                cand = f_tup + (ms,)
                best = min(tuple(sorted(pa[m] for m in cand)) for pa in pm_tab)
                nxt_set.add(best)
        cur_set = nxt_set
        if e_cnt >= min_e2:
            forest_list.extend(sorted(cur_set))

    y_reps = {}
    for f_tup in forest_list:
        f_stab = [
            pi for pi, pa in enumerate(pm_tab)
            if tuple(sorted(pa[m] for m in f_tup)) == f_tup
        ]
        e2 = len(f_tup)
        n3 = (r - 1) - e2
        degs_f = [sum(1 for ms in f_tup if (ms >> i) & 1) for i in range(r)]
        marked = {}
        for m2 in range(3 - n3 + 1):
            for idxs in combinations(range(e2), m2):
                iset = set(idxs)
                y2 = tuple(sorted(
                    ((1 if k_i in iset else 0), f_tup[k_i]) for k_i in range(e2)
                ))
                best2 = min(
                    tuple(sorted((mk, pm_tab[pi][ms]) for mk, ms in y2))
                    for pi in f_stab
                )
                if best2 not in marked:
                    st2 = [
                        pi for pi in f_stab
                        if tuple(sorted((mk, pm_tab[pi][ms]) for mk, ms in best2)) == best2
                    ]
                    marked[best2] = (m2, st2)
        valid_d3 = [
            ms for ms in deg3
            if all(degs_f[i] < 3 for i in range(r) if (ms >> i) & 1)
        ]
        for y2, (m2, st2) in marked.items():
            ya = m2 + n3

            def rec_d3(cnt, start, cur_d3, degs):
                if cnt == n3:
                    if sum(degs) + 9 - ya < 3 * r:
                        return
                    fcols = tuple(sorted(y2 + tuple((1, ms) for ms in cur_d3)))
                    if not strict_hall_masks([ms for _, ms in fcols]):
                        return
                    best = min(
                        tuple(sorted((mk, pm_tab[pi][ms]) for mk, ms in fcols))
                        for pi in st2
                    )
                    if best not in y_reps:
                        stf = [
                            pi for pi in st2
                            if tuple(sorted((mk, pm_tab[pi][ms]) for mk, ms in best)) == best
                        ]
                        bd = tuple(sum(1 for _, ms in best if (ms >> i) & 1) for i in range(r))
                        y_reps[best] = (ya, bd, stf)
                    return
                for pos in range(start, len(valid_d3)):
                    ms = valid_d3[pos]
                    nd = list(degs)
                    ok = True
                    for i in range(r):
                        if (ms >> i) & 1:
                            if nd[i] >= 3:
                                ok = False
                                break
                            nd[i] += 1
                    if ok:
                        rec_d3(cnt + 1, pos, cur_d3 + [ms], nd)

            rec_d3(0, 0, [], degs_f)

    ends0 = [(0, 0)] + [(0, 1 << i) for i in range(r)]
    ends1 = [(1, 0)] + [(1, 1 << i) for i in range(r)] + [(1, m) for m in deg2]
    all_ends = sorted(ends0 + ends1)
    br_by_a = {0: [], 1: [], 2: []}
    for i in range(len(all_ends)):
        for j in range(i, len(all_ends)):
            if not (all_ends[i][1] & all_ends[j][1]):
                ak = all_ends[i][0] + all_ends[j][0]
                br_by_a[ak].append((all_ends[i], all_ends[j]))
    aparts = {
        rem: [
            (a0, a1, a2)
            for a0 in range(3)
            for a1 in range(a0, 3)
            for a2 in range(a1, 3)
            if a0 + a1 + a2 == rem
        ]
        for rem in range(4)
    }

    cores = []
    for yc, (ya, bd, st) in sorted(y_reps.items()):
        ra = 3 - ya
        rd = [3 - d for d in bd]
        if sum(rd) > 6 + ra:
            continue
        tvec = sum(rd[i] << (2 * i) for i in range(r))
        vbr = {}
        for ak in (0, 1, 2):
            lst = []
            for ib, (e0, e1) in enumerate(br_by_a[ak]):
                ums = e0[1] | e1[1]
                if all(rd[i] >= 1 for i in range(r) if (ums >> i) & 1):
                    vec = sum(1 << (2 * i) for i in range(r) if (ums >> i) & 1)
                    lst.append((ib, (e0, e1), vec))
            vbr[ak] = lst
        loc_x = set()
        for a0, a1, a2 in aparts[ra]:
            L0, L1, L2 = vbr[a0], vbr[a1], vbr[a2]
            l2m = {}
            for i2, b2, v2 in L2:
                l2m.setdefault(v2, []).append((i2, b2))
            for i0, b0, v0 in L0:
                for i1, b1, v1 in L1:
                    if a0 == a1 and i1 < i0:
                        continue
                    for i2, b2 in l2m.get(tvec - v0 - v1, ()):
                        if a1 == a2 and i2 < i1:
                            continue
                        xbr = (b0, b1, b2)
                        best = None
                        for pi in st:
                            pa = pm_tab[pi]
                            px = sorted(
                                tuple(sorted(((e0[0], pa[e0[1]]), (e1[0], pa[e1[1]]))))
                                for e0, e1 in xbr
                            )
                            cand = tuple(px)
                            if best is None or cand < best:
                                best = cand
                        loc_x.add(best)
        for xb in sorted(loc_x):
            cores.append((yc, xb))
    return cores


def get_acubes_for_m(m):
    if m in ACUBES_CACHE:
        return ACUBES_CACHE[m]
    acubes = []
    for bm in range(1 << m):
        u0 = [idx for idx in range(m) if not ((bm >> idx) & 1)]
        u1 = [idx for idx in range(m) if (bm >> idx) & 1]
        sm_side, lg_side = (u0, u1) if len(u0) <= len(u1) else (u1, u0)
        ks = len(sm_side)
        cbs = []
        for ch_lg in combinations(lg_side, ks):
            rem_lg = [x for x in lg_side if x not in ch_lg]
            sg = [1 << x for x in rem_lg]
            for plg in permutations(ch_lg):
                gens = [(1 << sm_side[t]) | (1 << plg[t]) for t in range(ks)] + sg
                pts = [bm]
                for g in gens:
                    pts = pts + [pt ^ g for pt in pts]
                cm = 0
                for pt in pts:
                    cm |= (1 << pt)
                cbs.append(cm)
        acubes.append(tuple(cbs))
    res = tuple(acubes)
    ACUBES_CACHE[m] = res
    return res


def axis_color_mask(m_tot, ax, c_val):
    key = (m_tot, ax, c_val)
    if key in AXIS_CACHE:
        return AXIS_CACHE[key]
    step = POW3[ax]
    pat = ((1 << step) - 1) << (c_val * step)
    span = 3 * step
    reps = POW3[m_tot - 1 - ax]
    while reps > 1:
        pat = pat | (pat << span) | (pat << (2 * span))
        span *= 3
        reps //= 3
    AXIS_CACHE[key] = pat
    return pat


def project_drop_axis(mask_in, m_tot, ax):
    step = POW3[ax]
    blk = 3 * step
    m_hi = POW3[m_tot - 1 - ax]
    p0 = axis_color_mask(m_tot, ax, 0)
    collapsed = (mask_in | (mask_in >> step) | (mask_in >> (2 * step))) & p0
    ones = (1 << step) - 1
    out = 0
    for h in range(m_hi):
        out |= (((collapsed >> (h * blk)) & ones) << (h * step))
    return out


def raw_trivalent_9port_mask(n_triv, int_edges, port_verts):
    adj = [[] for _ in range(n_triv)]
    for eid, (u, v) in enumerate(int_edges):
        adj[u].append((v, eid))
        adj[v].append((u, eid))
    p_at_v = [[] for _ in range(n_triv)]
    for pid, v in enumerate(port_verts):
        p_at_v[v].append(pid)

    vis = [False] * n_triv
    in_tree = [False] * len(int_edges)
    t_order = []
    par_e = [-1] * n_triv
    ch_e = [[] for _ in range(n_triv)]
    for root in range(n_triv):
        if vis[root]:
            continue
        vis[root] = True
        stk = [root]
        ord_c = []
        while stk:
            u = stk.pop()
            ord_c.append(u)
            for nxt, eid in adj[u]:
                if not vis[nxt]:
                    vis[nxt] = True
                    in_tree[eid] = True
                    par_e[nxt] = eid
                    ch_e[u].append(eid)
                    stk.append(nxt)
        for u in reversed(ord_c):
            t_order.append(u)
    chords = [eid for eid in range(len(int_edges)) if not in_tree[eid]]
    all_m = (1 << 19683) - 1
    pb0 = [axis_color_mask(9, pid, 0) | axis_color_mask(9, pid, 2) for pid in range(9)]
    pb1 = [axis_color_mask(9, pid, 1) | axis_color_mask(9, pid, 2) for pid in range(9)]
    vp0 = [0] * n_triv
    vp1 = [0] * n_triv
    for u in range(n_triv):
        x0, x1 = 0, 0
        for pid in p_at_v[u]:
            x0 ^= pb0[pid]
            x1 ^= pb1[pid]
        vp0[u], vp1[u] = x0, x1

    out_mask = 0

    def rec_ch(idx, vc0, vc1):
        nonlocal out_mask
        if idx == len(chords):
            eb0 = [0] * len(int_edges)
            eb1 = [0] * len(int_edges)
            ok = all_m
            for u in t_order:
                x0 = vp0[u] ^ vc0[u]
                x1 = vp1[u] ^ vc1[u]
                for ce in ch_e[u]:
                    x0 ^= eb0[ce]
                    x1 ^= eb1[ce]
                pe = par_e[u]
                if pe != -1:
                    eb0[pe], eb1[pe] = x0, x1
                    ok &= (x0 | x1)
                    if not ok:
                        return
                else:
                    ok &= (all_m ^ (x0 | x1))
                    if not ok:
                        return
            out_mask |= ok
            return
        cu, cv = int_edges[chords[idx]]
        for b0, b1 in ((1, 0), (0, 1), (1, 1)):
            m0 = all_m if b0 else 0
            m1 = all_m if b1 else 0
            vc0[cu] ^= m0
            vc0[cv] ^= m0
            vc1[cu] ^= m1
            vc1[cv] ^= m1
            rec_ch(idx + 1, vc0, vc1)
            vc0[cu] ^= m0
            vc0[cv] ^= m0
            vc1[cu] ^= m1
            vc1[cv] ^= m1

    rec_ch(0, [0] * n_triv, [0] * n_triv)
    return out_mask


def apply_sleeve_takeover(raw_mask, m_ports, d_direct, shared_pairs):
    a_slots = m_ports - d_direct
    sh_set = set()
    for i, j in shared_pairs:
        sh_set.add(i)
        sh_set.add(j)
    cur = raw_mask
    for i in range(a_slots):
        if i not in sh_set:
            ax = d_direct + i
            step = POW3[ax]
            p0 = axis_color_mask(m_ports, ax, 0)
            s0 = cur & p0
            s1 = (cur >> step) & p0
            s2 = (cur >> (2 * step)) & p0
            cur = (s1 | s2) | ((s0 | s2) << step) | ((s0 | s1) << (2 * step))
    axes = list(range(m_ports))
    cur_m = m_ports
    for i_s, j_s in shared_pairs:
        ap = axes.index(d_direct + i_s)
        aq = axes.index(d_direct + j_s)
        if ap > aq:
            ap, aq = aq, ap
        eq = 0
        for c in (0, 1, 2):
            eq |= (axis_color_mask(cur_m, ap, c) & axis_color_mask(cur_m, aq, c))
        cur &= ((1 << POW3[cur_m]) - 1) ^ eq
        cur = project_drop_axis(cur, cur_m, aq)
        cur_m -= 1
        axes.pop(aq)
        cur = project_drop_axis(cur, cur_m, ap)
        cur_m -= 1
        axes.pop(ap)
    return cur, cur_m


def get_kempe_slices(k_ports, d_direct):
    key = (k_ports, d_direct)
    if key in KEMPE_CACHE:
        return KEMPE_CACHE[key]
    tot = POW3[k_ports]
    digs = []
    for w in range(tot):
        x = w
        row = []
        for _ in range(k_ports):
            row.append(x % 3)
            x //= 3
        digs.append(tuple(row))
    by_cp = []
    for cA, cB, c3 in ((0, 1, 2), (0, 2, 1), (1, 2, 0)):
        s3_map = {}
        for w, dg in enumerate(digs):
            sm = 0
            for p, c in enumerate(dg):
                if c == c3:
                    sm |= (1 << p)
            s3_map.setdefault(sm, []).append(w)
        sdata = []
        for sm, wlist in s3_map.items():
            rem_p = [p for p in range(k_ports) if not ((sm >> p) & 1)]
            m = len(rem_p)
            if m == 0:
                continue
            b2w = [0] * (1 << m)
            for w in wlist:
                dg = digs[w]
                bm = 0
                for idx, p in enumerate(rem_p):
                    c = dg[p]
                    bit = (c == cB) if (p < d_direct) else (c == cA)
                    if bit:
                        bm |= (1 << idx)
                b2w[bm] = w
            sw_mask = 0
            for w_val in b2w:
                sw_mask |= (1 << w_val)
            sdata.append((m, sw_mask, tuple(b2w), get_acubes_for_m(m)))
        by_cp.append(tuple(sdata))
    res = tuple(by_cp)
    KEMPE_CACHE[key] = res
    return res


def solve_signed_kempe(good_mask, k_ports, d_direct):
    tot = POW3[k_ports]
    all_m = (1 << tot) - 1
    if good_mask == all_m:
        return 0, "FULL"
    if good_mask == 0:
        return all_m, "EMPTY"
    bad = all_m ^ good_mask
    slices = get_kempe_slices(k_ports, d_direct)
    while True:
        nbad = bad
        for sdata in slices:
            for m, sw_mask, b2w, acubes in sdata:
                sub = nbad & sw_mask
                if sub == 0:
                    continue
                lbad = 0
                for bm, w in enumerate(b2w):
                    if (sub >> w) & 1:
                        lbad |= (1 << bm)
                rem_b = lbad
                while rem_b:
                    low_b = rem_b & -rem_b
                    bm = low_b.bit_length() - 1
                    rem_b ^= low_b
                    ok = False
                    for cm in acubes[bm]:
                        if (cm & lbad) == cm:
                            ok = True
                            break
                    if not ok:
                        nbad &= ~(1 << b2w[bm])
        if nbad == bad:
            break
        bad = nbad
        if bad == 0:
            return 0, "REPAIRABLE"
    return bad, "SURVIVED"


def exact_backtrack_3color(num_verts, all_edges, port_eids):
    m_e = len(all_edges)
    p_set = set(port_eids)
    int_eids = [e for e in range(m_e) if e not in p_set]
    v_e = [[] for _ in range(num_verts)]
    for eid, (u, v) in enumerate(all_edges):
        v_e[u].append(eid)
        v_e[v].append(eid)
    adj_e = [[] for _ in range(m_e)]
    for ve in v_e:
        for e1 in ve:
            for e2 in ve:
                if e1 != e2 and e2 not in adj_e[e1]:
                    adj_e[e1].append(e2)

    m_int = len(int_eids)
    placed = {}
    ord_int = []
    for oidx in range(m_int):
        best_e = -1
        best_sc = (-1, -1)
        for e in int_eids:
            if e not in placed:
                sc = (sum(1 for nb in adj_e[e] if nb in placed), len(adj_e[e]))
                if sc > best_sc:
                    best_sc = sc
                    best_e = e
        placed[best_e] = oidx
        prev_o = tuple(placed[nb] for nb in adj_e[best_e] if nb in placed and nb != best_e)
        ord_int.append(prev_o)

    port_int_nbs = []
    port_port_prev = []
    for p_idx, peid in enumerate(port_eids):
        inbs = tuple(placed[nb] for nb in adj_e[peid] if nb in placed)
        pprev = tuple(
            q_idx for q_idx in range(p_idx)
            if port_eids[q_idx] in adj_e[peid]
        )
        port_int_nbs.append(inbs)
        port_port_prev.append(pprev)

    cols = [-1] * m_int
    pcols = [-1] * len(port_eids)
    out = 0
    k_p = len(port_eids)

    def emit_ports(p_idx, pword):
        nonlocal out
        if p_idx == k_p:
            out |= (1 << pword)
            return
        used = 0
        for io in port_int_nbs[p_idx]:
            used |= (1 << cols[io])
        for q_idx in port_port_prev[p_idx]:
            used |= (1 << pcols[q_idx])
        pw = POW3[p_idx]
        for c in (0, 1, 2):
            if not ((used >> c) & 1):
                pcols[p_idx] = c
                emit_ports(p_idx + 1, pword + c * pw)

    def dfs_int(idx):
        if idx == m_int:
            emit_ports(0, 0)
            return
        used = 0
        for p_io in ord_int[idx]:
            used |= (1 << cols[p_io])
        for c in (0, 1, 2):
            if not ((used >> c) & 1):
                cols[idx] = c
                dfs_int(idx + 1)
        cols[idx] = -1

    dfs_int(0)
    return out


def enum_slot_pairings(a_slots, forb_set):
    res = []

    def rec(idx, used, pairs):
        while idx < a_slots and ((used >> idx) & 1):
            idx += 1
        if idx == a_slots:
            res.append(tuple(pairs))
            return
        rec(idx + 1, used, pairs)
        for j in range(idx + 1, a_slots):
            if not ((used >> j) & 1) and ((idx, j) not in forb_set):
                rec(idx + 1, used | (1 << idx) | (1 << j), pairs + [(idx, j)])

    rec(0, 0, [])
    return res


def eval_r1_uk3_full(r1_cores, probe_only=False):
    c_full = c_emp = c_rep = c_card = c_surv = 0
    unshared_orbits = []
    min_two_sleeve_direct = []
    bt_matches_f22 = True
    work_cores = (r1_cores[1], r1_cores[5]) if probe_only else r1_cores
    for idx_c, (_, xb) in enumerate(work_cores):
        n_triv = 7
        int_e = []
        dir_v = []
        sl_v = []
        forb = set()
        for bi, (e0, e1) in enumerate(xb):
            u0, u1 = 2 * bi, 2 * bi + 1
            int_e.append((u0, u1))
            s_loc = []
            for uv, (mk, ms) in ((u0, e0), (u1, e1)):
                rdeg = 1 if (ms & 1) else 0
                if rdeg:
                    int_e.append((uv, 6))
                if mk == 0:
                    s_loc.append(len(sl_v))
                    sl_v.append(uv)
                    for _ in range(1 - rdeg):
                        dir_v.append(uv)
                else:
                    for _ in range(2 - rdeg):
                        dir_v.append(uv)
            if len(s_loc) == 2:
                forb.add((s_loc[0], s_loc[1]))
        p_verts = dir_v + sl_v
        raw9 = raw_trivalent_9port_mask(n_triv, int_e, p_verts)
        if idx_c == 0:
            ae = list(int_e)
            pe = []
            nv = n_triv
            for pv in p_verts:
                pe.append(len(ae))
                ae.append((pv, nv))
                nv += 1
            if exact_backtrack_3color(nv, ae, pe) != raw9:
                bt_matches_f22 = False
        d_cnt = len(dir_v)
        a_sl = len(sl_v)
        for sp in enum_slot_pairings(a_sl, forb):
            gm, kp = apply_sleeve_takeover(raw9, 9, d_cnt, sp)
            binf, st = solve_signed_kempe(gm, kp, d_cnt)
            if len(sp) == 0:
                b_cnt = popcnt(binf)
                orb = b_cnt // 6
                unshared_orbits.append(orb)
                best_pair_min = 0
                for s_a, s_b in ((6, 7), (6, 8), (7, 8)):
                    cur_min = 9
                    rem_w = binf
                    while rem_w:
                        low_w = rem_w & -rem_w
                        w = low_w.bit_length() - 1
                        rem_w ^= low_w
                        ca = (w // POW3[s_a]) % 3
                        cb = (w // POW3[s_b]) % 3
                        if ca == cb:
                            dc = sum(1 for p in range(6) if ((w // POW3[p]) % 3) == ca)
                            if dc < cur_min:
                                cur_min = dc
                    if cur_min > best_pair_min:
                        best_pair_min = cur_min
                min_two_sleeve_direct.append((orb, best_pair_min))
            if st == "FULL":
                c_full += 1
            elif st == "EMPTY":
                c_emp += 1
            elif st == "REPAIRABLE":
                c_rep += 1
            else:
                p_int = list(int_e)
                p_ext = []
                cv = n_triv
                for pv in dir_v:
                    p_ext.append((pv, cv))
                    cv += 1
                smap = {}
                for i_s, j_s in sp:
                    iv = cv
                    cv += 1
                    p_int.append((sl_v[i_s], iv))
                    p_int.append((sl_v[j_s], iv))
                    smap[i_s] = True
                    smap[j_s] = True
                for i_s in range(a_sl):
                    if i_s not in smap:
                        iv = cv
                        cv += 1
                        p_int.append((sl_v[i_s], iv))
                        p_ext.append((iv, cv))
                        cv += 1
                veto = False
                for didx in range(len(p_int)):
                    rem_i = p_int[:didx] + p_int[didx + 1:]
                    ae = rem_i + p_ext
                    pe = list(range(len(rem_i), len(ae)))
                    if (exact_backtrack_3color(cv, ae, pe) & binf) == 0:
                        veto = True
                        break
                if veto:
                    c_card += 1
                else:
                    c_surv += 1
    return (c_full, c_emp, c_rep, c_card, c_surv), unshared_orbits, min_two_sleeve_direct, bt_matches_f22


def enum_c1u0_census():
    rows = {}
    r1_stats = None
    for t2_in in (False, True):
        for r in range(1, 5):
            if t2_in and r == 1:
                continue
            rperms = list(permutations(range(r)))
            edges = [(1 << i) | (1 << j) for i, j in combinations(range(r), 2)]
            treps = {}
            for esub in combinations(edges, r - 1):
                par = list(range(r))
                degs = [0] * r
                ok = True
                for ms in esub:
                    u = (ms & -ms).bit_length() - 1
                    v = (ms ^ (1 << u)).bit_length() - 1
                    degs[u] += 1
                    degs[v] += 1
                    ru, rv = u, v
                    while par[ru] != ru:
                        ru = par[ru]
                    while par[rv] != rv:
                        rv = par[rv]
                    if degs[u] > 3 or degs[v] > 3 or ru == rv:
                        ok = False
                        break
                    par[ru] = rv
                if not ok:
                    continue
                for midx in (range(r - 1) if t2_in else (-1,)):
                    yc = tuple(sorted(
                        ((1 if k_i == midx else 0), esub[k_i]) for k_i in range(r - 1)
                    ))
                    best = min(
                        tuple(sorted(
                            (mk, sum(1 << p[i] for i in range(r) if (ms >> i) & 1))
                            for mk, ms in yc
                        ))
                        for p in rperms
                    )
                    if best not in treps:
                        st = [
                            p for p in rperms
                            if tuple(sorted(
                                (mk, sum(1 << p[i] for i in range(r) if (ms >> i) & 1))
                                for mk, ms in best
                            )) == best
                        ]
                        bd = [sum(1 for _, ms in best if (ms >> i) & 1) for i in range(r)]
                        treps[best] = (bd, st)
            xopts = [0] + [1 << i for i in range(r)]
            brs = [
                (xopts[i], xopts[j])
                for i in range(len(xopts))
                for j in range(i, len(xopts))
                if not (xopts[i] & xopts[j])
            ]
            cores = set()
            for yc, (bd, st) in treps.items():
                rem = [3 - d for d in bd]
                tvec = sum(rem[i] << (2 * i) for i in range(r))
                vbr = [
                    (ib, b, sum(1 << (2 * i) for i in range(r) if ((b[0] | b[1]) >> i) & 1))
                    for ib, b in enumerate(brs)
                    if all(rem[i] >= 1 for i in range(r) if ((b[0] | b[1]) >> i) & 1)
                ]
                l2m = {}
                for ib, b, v in vbr:
                    l2m.setdefault(v, []).append((ib, b))
                for i0, b0, v0 in vbr:
                    for i1, b1, v1 in vbr:
                        if i1 < i0:
                            continue
                        for i2, b2 in l2m.get(tvec - v0 - v1, ()):
                            if i2 < i1:
                                continue
                            xb = (b0, b1, b2)
                            best = min(
                                tuple(sorted(
                                    tuple(sorted((
                                        sum(1 << p[i] for i in range(r) if (e0 >> i) & 1),
                                        sum(1 << p[i] for i in range(r) if (e1 >> i) & 1),
                                    )))
                                    for e0, e1 in xb
                                ))
                                for p in st
                            )
                            cores.add((yc, best))
            asl = (r + 4) if t2_in else (r + 5)
            pats = len(cores) * sum(count_ie_pairings_by_t(asl, 3))
            rows[(t2_in, r)] = (len(cores), pats)
            if (not t2_in) and r == 1:
                ie = [(0, 1), (2, 3), (4, 5), (0, 6), (2, 6), (4, 6)]
                pv = [1, 3, 5, 0, 1, 2, 3, 4, 5]
                raw9 = raw_trivalent_9port_mask(7, ie, pv)
                forb = {(0, 1), (2, 3), (4, 5)}
                cf = ck = cs = 0
                for sp in enum_slot_pairings(6, forb):
                    gm, kp = apply_sleeve_takeover(raw9, 9, 3, sp)
                    _, st_k = solve_signed_kempe(gm, kp, 3)
                    if st_k == "FULL":
                        cf += 1
                    elif st_k == "REPAIRABLE":
                        ck += 1
                    else:
                        cs += 1
                r1_stats = (cf, ck, cs)
    return rows, r1_stats


def enum_u3k2_3tree_census():
    forest_specs = (
        ("3_111", 3, ()),
        ("4_112", 4, ((2, 3),)),
        ("5_113", 5, ((2, 3), (3, 4))),
        ("5_122", 5, ((1, 2), (3, 4))),
        ("6_114p", 6, ((2, 3), (3, 4), (4, 5))),
        ("6_114s", 6, ((2, 3), (2, 4), (2, 5))),
        ("6_123", 6, ((1, 2), (3, 4), (4, 5))),
        ("6_222", 6, ((0, 1), (2, 3), (4, 5))),
    )
    b_allowed = {(0, 3), (0, 4), (2, 3), (2, 4), (3, 4)}
    out_rows = {}
    for fname, s_v, f_edges in forest_specs:
        f_set = {tuple(sorted(e)) for e in f_edges}
        auts = [
            p for p in permutations(range(s_v))
            if {tuple(sorted((p[u], p[v]))) for u, v in f_edges} == f_set
        ]
        par = list(range(s_v))
        f_deg = [0] * s_v
        for u, v in f_edges:
            f_deg[u] += 1
            f_deg[v] += 1
            while par[u] != u:
                u = par[u]
            while par[v] != v:
                v = par[v]
            par[u] = v
        comps = {}
        for v in range(s_v):
            rv = v
            while par[rv] != rv:
                rv = par[rv]
            comps.setdefault(rv, []).append(v)
        comp_list = list(comps.values())
        v_to_c = [0] * s_v
        for ci, cv_list in enumerate(comp_list):
            for v in cv_list:
                v_to_c[v] = ci
        need_d = [3 - f_deg[v] for v in range(s_v)]
        tot_need = sum(need_d)
        z_subs = []
        for kz in range(min(3, s_v) + 1):
            z_subs.extend(combinations(range(s_v), kz))
        w_subs = []
        for kw in range(min(2, s_v) + 1):
            w_subs.extend(combinations(range(s_v), kw))

        opts_p = list(range(s_v)) + [-1]
        valid_da = []

        def gen_d(pid, cur_da, cur_dc):
            if pid == 5:
                if tot_need - sum(cur_dc) <= 7:
                    cp = [[], [], []]
                    for qid, tgt in enumerate(cur_da):
                        if tgt != -1:
                            cp[v_to_c[tgt]].append(qid)
                    if sum(1 for ci in range(3) if not cp[ci]) <= 1:
                        valid_da.append((tuple(cur_da), tuple(cur_dc), cp))
                return
            for tgt in opts_p:
                if pid == 2 and tgt != -1 and tgt == cur_da[1]:
                    continue
                if pid == 4 and tgt != -1 and tgt == cur_da[3]:
                    continue
                if tgt != -1 and cur_dc[tgt] >= need_d[tgt]:
                    continue
                if tgt != -1:
                    cur_dc[tgt] += 1
                cur_da.append(tgt)
                gen_d(pid + 1, cur_da, cur_dc)
                cur_da.pop()
                if tgt != -1:
                    cur_dc[tgt] -= 1

        gen_d(0, [], [0] * s_v)
        lab_cnt = 0
        can_set = set()
        for d_assign, dcnt, c_ports in valid_da:
            rem_need = tot_need - sum(dcnt)
            pair_b_ok = {}
            for c_a, c_b in ((0, 1), (0, 2), (1, 2)):
                if c_ports[c_a] and c_ports[c_b]:
                    pok = True
                    for pa in c_ports[c_a]:
                        for pb in c_ports[c_b]:
                            pr = (pa, pb) if pa < pb else (pb, pa)
                            if pr not in b_allowed:
                                pok = False
                                break
                        if not pok:
                            break
                    pair_b_ok[(c_a, c_b)] = pok
                else:
                    pair_b_ok[(c_a, c_b)] = False

            rem_v = [need_d[v] - dcnt[v] for v in range(s_v)]
            for zs in z_subs:
                if len(zs) == 0 or len(zs) > rem_need:
                    continue
                if any(rem_v[v] == 0 for v in zs):
                    continue
                z_c = {v_to_c[v] for v in zs}
                valid_z = False
                all_z_ok = True
                for cz in z_c:
                    others = tuple(ci for ci in range(3) if ci != cz)
                    if c_ports[others[0]] and c_ports[others[1]]:
                        valid_z = True
                        if not pair_b_ok[others]:
                            all_z_ok = False
                            break
                if (not valid_z) or (not all_z_ok):
                    continue
                rem_af_z = [rem_v[v] - (1 if v in zs else 0) for v in range(s_v)]
                sum_af_z = sum(rem_af_z)
                if sum_af_z > 4:
                    continue
                for w0s in w_subs:
                    if sum_af_z < len(w0s) or (sum_af_z - len(w0s) > 2):
                        continue
                    if any(rem_af_z[v] == 0 for v in w0s):
                        continue
                    w1s = tuple(
                        v for v in range(s_v)
                        if rem_af_z[v] - (1 if v in w0s else 0) == 1
                    )
                    if len(w0s) + len(w1s) != sum_af_z:
                        continue
                    if any(
                        rem_af_z[v] - (1 if v in w0s else 0) - (1 if v in w1s else 0) != 0
                        for v in range(s_v)
                    ):
                        continue
                    lab_cnt += 1
                    best_rep = None
                    for p in auts:
                        da_p = tuple(p[t] if t != -1 else -1 for t in d_assign)
                        zp = tuple(sorted(p[v] for v in zs))
                        w0p = tuple(sorted(p[v] for v in w0s))
                        w1p = tuple(sorted(p[v] for v in w1s))
                        rep = (da_p, zp, w0p, w1p)
                        if best_rep is None or rep < best_rep:
                            best_rep = rep
                    can_set.add(best_rep)
        out_rows[fname] = (lab_cnt, len(can_set))
    return out_rows


def eval_tight_odd_block_k(delta):
    rem_cells = [(u, v) for u in range(1, delta - 1) for v in range(delta)]
    row_u = [1 << c for c in range(delta)]
    r_masks = [0] * (delta - 1)
    r_masks[0] = (1 << delta) - 1
    c_masks = [1 << v for v in range(delta)]
    comp_cnt = 0
    miss_words = set()
    all_inj = True

    def rec_k(idx):
        nonlocal comp_cnt, all_inj
        if idx == len(rem_cells):
            comp_cnt += 1
            w_tup = []
            full_m = (1 << delta) - 1
            for v in range(delta):
                rem_bit = full_m ^ c_masks[v]
                w_tup.append(rem_bit.bit_length() - 1)
            if len(set(w_tup)) != delta:
                all_inj = False
            miss_words.add(tuple(w_tup))
            return
        u, v = rem_cells[idx]
        used = r_masks[u] | c_masks[v]
        for c in range(delta):
            bit = row_u[c]
            if not (used & bit):
                r_masks[u] |= bit
                c_masks[v] |= bit
                rec_k(idx + 1)
                r_masks[u] ^= bit
                c_masks[v] ^= bit

    rec_k(0)
    return comp_cnt, len(miss_words), all_inj


# --- Target B Production Kernels ---

def kummer_exception_check(n, k, B, primes_list):
    for p in primes_list:
        if p > B:
            return True
        nn, kk = n, k
        while kk > 0:
            if (nn % p) < (kk % p):
                return False
            nn //= p
            kk //= p
    raise AuditFailure("prime table insufficient for B")


def eval_stepup_bands_and_tworail(primes_list):
    stepup_ok = True
    for k in (5, 16, 31, 62):
        for n in (2 * k, k * k + 3):
            for h in (1, 2, 3):
                lhs = math.comb(n + h, h) * math.comb(n, k)
                rhs = math.comb(k + h, h) * math.comb(n + h, k + h)
                if lhs != rhs:
                    stepup_ok = False

    upper_leaks = 0
    for k in range(31, 140):
        rmax = isqrt_floor(k) + 3
        for r in range(1, rmax + 1):
            a = k + r
            if r in (1, 2):
                for i in range(1, k - 1):
                    if (a - (i + 1)) % (k + 1) == 0:
                        upper_leaks += 1
            elif r == 3:
                if math.comb(k - 1, 1) % a == 0:
                    upper_leaks += 1
            elif r == 4:
                if math.comb(k - 1, 2) % a == 0:
                    upper_leaks += 1
            else:
                i = r - 2
                n = k * a + i
                if ((n + 1) * (n + 2)) % ((k + 1) * (k + 2)) == 0:
                    upper_leaks += 1

    p_set = set(primes_list)
    cross_cells = 0
    cross_overlaps = 0
    for k in range(2, 601):
        d = 1
        while (k + d) not in p_set:
            d += 1
        e = d + 1
        while (k + e) not in p_set:
            e += 1
        r = 3 * e
        while e * r < k:
            cross_cells += 1
            hi_d = d * (r - d) - 1
            lo_e = e * (r - e) - e
            if hi_d >= lo_e:
                cross_overlaps += 1
            r += 1

    tworail_ok = True
    cap_t12_m2 = 0
    for t in range(3, 13):
        k = (1 << (2 * t)) - 2
        L = (k + 1) * (k + 2)
        for m in (1, 2):
            for b, n in ((0, m * L - 1), (1, m * L + k)):
                a = n // k
                i = n % k
                if a != m * (k + 3) + b or i != 2 * m + b - 1:
                    tworail_ok = False
                lhs = (pow(m, i, a) * math.factorial(i) * math.comb(k - 1, i)) % a
                pos_prod = 1
                for j in range(1, i + 1):
                    pos_prod *= (m * (j + 3) + b)
                rhs = (-pos_prod) % a if (i & 1) else (pos_prod % a)
                cap = pow(m * (2 * m + 3) + 1, 2 * m)
                if lhs != rhs or not (0 < pos_prod <= cap):
                    tworail_ok = False
        if t == 12:
            M = 2
            cap_t12_m2 = pow(M * (2 * M + 3) + 1, 2 * M)

    sq_leaks = 0
    for e in range(6, 15):
        k = (1 << e) - 2
        for i in range(1, k - 1):
            if ((k * k + i) % (1 << e)) >= k:
                s = k - 1 - i
                if math.comb(k - 1, s) % k == 0:
                    sq_leaks += 1

    return stepup_ok, upper_leaks, cross_cells, cross_overlaps, tworail_ok, cap_t12_m2, sq_leaks


def solve_1094_section_cleanroom(k, primes_list, box_only=False, custom_lim=0):
    if k <= 2:
        return 0, 0, []
    p_le_k = [p for p in primes_list if p <= k]
    small_lim = custom_lim if custom_lim > 0 else (2 * k + 32)
    p_le_lim = [p for p in primes_list if p <= small_lim]
    vk_map = {p: vp_int(k, p) for p in p_le_k}
    tmp = k + 1
    kp1 = {}
    for p in primes_list:
        if p * p > tmp:
            break
        if tmp % p == 0:
            e = 0
            while tmp % p == 0:
                tmp //= p
                e += 1
            kp1[p] = e
    if tmp > 1:
        kp1[tmp] = 1

    q_info = []
    if not box_only:
        for p in p_le_lim:
            if p <= k:
                q = p
                e = 1
                while q * p <= small_lim:
                    q *= p
                    e += 1
                k_digs = []
                kk = k
                for _ in range(e):
                    k_digs.append(kk % p)
                    kk //= p
                al = bytearray(q)
                for r in range(q):
                    rr = r
                    ok = True
                    for dk in k_digs:
                        if (rr % p) < dk:
                            ok = False
                            break
                        rr //= p
                    if ok:
                        al[r] = 1
                q_info.append((p, q, al))
            else:
                q = p
                al = bytearray(q)
                for r in range(k, q):
                    al[r] = 1
                q_info.append((p, q, al))

    fac_small = [[] for _ in range(k + 1)]
    for p in p_le_k:
        for mult in range(p, k + 1, p):
            fac_small[mult].append((p, vp_int(mult, p)))
    b_by_p = {}
    for p in p_le_k:
        arr_b = [0] * k
        for i_b in range(1, k - 1):
            b_val = 0
            pj = 1
            ii, kk = i_b, k
            while pj * p <= k:
                if (ii % p) < (kk % p):
                    break
                b_val += 1
                pj *= p
                ii //= p
                kk //= p
            arr_b[i_b] = b_val
        b_by_p[p] = arr_b

    slots = 0
    nominal = 0
    excs = []
    vd_cur = {p: 0 for p in p_le_k}
    for i in range(1, k - 1):
        for p_f, e_f in fac_small[k - i]:
            vd_cur[p_f] += e_f
        for p_f, e_f in fac_small[i]:
            vd_cur[p_f] -= e_f
        slots += 1
        if not box_only:
            small_a = [1]
            for p in p_le_k:
                vd = vd_cur[p]
                if vd == 0:
                    continue
                nxt = []
                pe = 1
                for _ in range(vd):
                    pe *= p
                    if pe >= small_lim:
                        break
                    for x in small_a:
                        px = x * pe
                        if px < small_lim:
                            nxt.append(px)
                small_a.extend(nxt)
            for a in small_a:
                if a >= 2:
                    n = k * a + i
                    B = a if a > k else k
                    if kummer_exception_check(n, k, B, primes_list):
                        excs.append((n, k))

        F_fix = 1
        v_facs = []
        imp = False
        bsize = 1
        for p in p_le_k:
            vd = vd_cur[p]
            vk = vk_map[p]
            b = b_by_p[p][i]
            ub = vd if vd < (b - vk) else (b - vk)
            lb = 0
            if p in kp1:
                e1 = kp1[p]
                vi1 = vp_int(i + 1, p) if ((i + 1) % p == 0) else 0
                if vi1 < e1:
                    if vi1 > ub:
                        imp = True
                        break
                    lb = ub = vi1
                else:
                    if e1 > ub:
                        imp = True
                        break
                    lb = e1
            bsize *= (ub - lb + 1)
            if lb > 0 and (not box_only):
                F_fix *= pow(p, lb)
            if ub > lb and (not box_only):
                v_facs.append((p, [pow(p, e) for e in range(ub - lb + 1)]))
        if imp:
            continue
        nominal += bsize
        if box_only:
            continue
        if bsize == 1:
            if F_fix >= small_lim:
                n = k * F_fix + i
                if kummer_exception_check(n, k, F_fix, primes_list):
                    excs.append((n, k))
            continue

        vp_set = {p for p, _ in v_facs}
        kF = k * F_fix
        tabs = []
        for p, q, al in q_info:
            if p in vp_set:
                continue
            kFm = kF % q
            im = i % q
            gz = [z for z in range(1, q) if (z % p != 0) and al[(kFm * z + im) % q]]
            if not gz:
                imp = True
                break
            tabs.append((q, gz))
        if imp:
            continue
        tabs.sort(key=lambda it: (len(it[1]) * 100000) // it[0])

        v_srt = sorted(v_facs, key=lambda it: len(it[1]), reverse=True)
        xf, yf = [], []
        sx, sy = 1, 1
        for it in v_srt:
            if sx <= sy:
                xf.append(it[1])
                sx *= len(it[1])
            else:
                yf.append(it[1])
                sy *= len(it[1])
        if sx > sy:
            xf, yf = yf, xf
            sx, sy = sy, sx

        m_crt = 1
        targs = [0]
        used_t = set()
        for tidx, (q, gz) in enumerate(tabs):
            nm = m_crt * q
            nnt = len(targs) * len(gz)
            if nm <= 200000 and nnt <= 1024:
                c_old = sx * len(targs) * (m_crt + 2 * sy) * nm
                c_new = sx * nnt * (nm + 2 * sy) * m_crt
                if c_new < c_old:
                    inv_m = modinv_pos(m_crt, q)
                    targs = [
                        r1 + m_crt * (((r2 - r1) * inv_m) % q)
                        for r1 in targs for r2 in gz
                    ]
                    m_crt = nm
                    used_t.add(tidx)
        r_filts = [
            (q, set(gz)) for tidx, (q, gz) in enumerate(tabs) if tidx not in used_t
        ][:10]

        xs = [1]
        for pw in xf:
            xs = [ax * bx for ax in xs for bx in pw]
        ys = [1]
        for pw in yf:
            ys = [ay * by for ay in ys for by in pw]
        ybuck = {}
        for y in ys:
            ybuck.setdefault(y % m_crt, []).append(y)

        for x in xs:
            inv_x = modinv_pos(x, m_crt) if m_crt > 1 else 0
            for z in targs:
                ym = (z * inv_x) % m_crt if m_crt > 1 else 0
                for y in ybuck.get(ym, ()):
                    u = x * y
                    a = F_fix * u
                    if a < small_lim:
                        continue
                    ok = True
                    for q, gs in r_filts:
                        if (u % q) not in gs:
                            ok = False
                            break
                    if ok:
                        n = k * a + i
                        if kummer_exception_check(n, k, a, primes_list):
                            excs.append((n, k))
    return slots, nominal, sorted(set(excs))


def ceil_isqrt_div(num, den):
    if num <= 0:
        return 0
    q = (num - 1) // den
    return 1 + isqrt_floor(q)


def build_1093_witness_and_margins():
    # Short-window witness generator + exact rational margins for #1093
    short_ok = True
    for k, denom in ((64, 576), (65, 576), (128, 576), (400, 256), (401, 256), (1000, 256)):
        h = (3 * k) // 4
        n_max = isqrt_floor(pow(k, 5) // denom)
        c = (n_max + h * h - 1) // (h * h)
        a = ceil_isqrt_div(n_max, c)
        t = ceil_isqrt_div(c * a * a - n_max, c)
        X = c * (a - t) * (a + t)
        Y = c * (a - t - 1) * (a + t + 1)
        if not (n_max - k + 1 <= Y < X <= n_max):
            short_ok = False
        if not (1 <= a - t - 1 and a + t + 1 <= k and c <= k):
            short_ok = False

    # 4096/(16*2209) + 1/20 = (256*20 + 2209) / (2209*20) = 7329 / 44180 < 1/6
    num_400 = (4096 // 16) * 20 + 2209
    den_400 = 2209 * 20
    # Weyl double-differencing main coefficient: 128 * 4 * 32 = 16384; * 25 * 4 = 1638400
    weyl_c1 = 128 * 4 * 32
    weyl_c2 = weyl_c1 * 25 * 4
    T0 = 1 << 64
    weyl_lhs = 144 * pow(T0, 10) + weyl_c2
    weyl_rhs = pow(5, 4) * pow(T0, 10)
    hat_margin = T0 * T0 - 5 * T0 - 4
    tq = 1 << 16
    win_lhs = pow(tq, 400) - 40 * pow(tq, 204)
    win_rhs_sq = 1600 * 3 * pow(tq, 399)
    return short_ok, num_400, den_400, weyl_c2, weyl_lhs < weyl_rhs, hat_margin > 0, (win_lhs * win_lhs > win_rhs_sq)


def eval_1093_rolling_windows(max_n):
    lpf = [0] * (max_n + 1)
    for p in range(2, max_n + 1):
        if lpf[p] == 0:
            for m in range(p, max_n + 1, p):
                lpf[m] = p
    sm32 = [x for x in range(5557 - 32 + 1, 5558) if lpf[x] <= 32]
    lo, hi = 1, max_n
    p64 = pow(64, 251)
    while lo < hi:
        mid = (lo + hi + 1) // 2
        if pow(mid, 100) <= p64:
            lo = mid
        else:
            hi = mid - 1
    n_lim64 = lo
    cur_cnt = sum(1 for x in range(64 + 1, 129) if lpf[x] <= 64)
    min64 = cur_cnt
    first_3 = 128 if cur_cnt == 3 else -1
    for n_w in range(129, n_lim64 + 1):
        if lpf[n_w] <= 64:
            cur_cnt += 1
        if lpf[n_w - 64] <= 64:
            cur_cnt -= 1
        if cur_cnt < min64:
            min64 = cur_cnt
        if cur_cnt == 3 and first_3 == -1:
            first_3 = n_w
    return sm32, n_lim64, min64, first_3


# --- Target C Production Kernels ---

def sp_add(p1, p2, mod_p=0):
    out = dict(p1)
    for e, c in p2.items():
        nv = out.get(e, 0) + c
        if mod_p:
            nv %= mod_p
        if nv == 0:
            out.pop(e, None)
        else:
            out[e] = nv
    return out


def sp_sub(p1, p2, mod_p=0):
    out = dict(p1)
    for e, c in p2.items():
        nv = out.get(e, 0) - c
        if mod_p:
            nv %= mod_p
        if nv == 0:
            out.pop(e, None)
        else:
            out[e] = nv
    return out


def sp_mul(p1, p2, mod_p=0):
    if (not p1) or (not p2):
        return {}
    out = {}
    for e1, c1 in p1.items():
        for e2, c2 in p2.items():
            ek = tuple(a + b for a, b in zip(e1, e2))
            nv = out.get(ek, 0) + c1 * c2
            if mod_p:
                nv %= mod_p
            if nv == 0:
                out.pop(ek, None)
            else:
                out[ek] = nv
    return out


def sp_pow(p, exp_n, nvars, mod_p=0):
    res = {(0,) * nvars: 1}
    base = dict(p)
    e = exp_n
    while e > 0:
        if e & 1:
            res = sp_mul(res, base, mod_p)
        e >>= 1
        if e > 0:
            base = sp_mul(base, base, mod_p)
    return res


def sp_wdeg(p, weights):
    if not p:
        return -1
    best = -1
    for e in p:
        w = sum(ei * wi for ei, wi in zip(e, weights))
        if w > best:
            best = w
    return best


def sp_lead(p, weights):
    d = sp_wdeg(p, weights)
    if d < 0:
        return {}
    return {e: c for e, c in p.items() if sum(ei * wi for ei, wi in zip(e, weights)) == d}


def sp_deriv(p, axis, mod_p=0):
    out = {}
    for e, c in p.items():
        k = e[axis]
        if k > 0:
            nc = (c * k) % mod_p if mod_p else (c * k)
            if nc != 0:
                ne = e[:axis] + (k - 1,) + e[axis + 1:]
                out[ne] = nc
    return out


def sp_d_pair(f, g, weights, mod_p=0):
    n = len(weights)
    best_d0 = -1
    best_D = -1
    for i in range(n):
        fi = sp_deriv(f, i, mod_p)
        gi = sp_deriv(g, i, mod_p)
        for j in range(i + 1, n):
            fj = sp_deriv(f, j, mod_p)
            gj = sp_deriv(g, j, mod_p)
            mij = sp_sub(sp_mul(fi, gj, mod_p), sp_mul(fj, gi, mod_p), mod_p)
            if mij:
                d0 = sp_wdeg(mij, weights)
                if d0 > best_d0:
                    best_d0 = d0
                dv = d0 + weights[i] + weights[j]
                if dv > best_D:
                    best_D = dv
    return best_d0, best_D


def sp_compose(poly, subs, nvars_out, mod_p=0):
    if not poly:
        return {}
    n_in = len(subs)
    max_e = [0] * n_in
    for e in poly:
        for i in range(n_in):
            if e[i] > max_e[i]:
                max_e[i] = e[i]
    pow_tabs = []
    one = {(0,) * nvars_out: 1}
    for i in range(n_in):
        tab = [one]
        for _ in range(max_e[i]):
            tab.append(sp_mul(tab[-1], subs[i], mod_p))
        pow_tabs.append(tab)
    out = {}
    for e, c in poly.items():
        term = {(0,) * nvars_out: c % mod_p if mod_p else c}
        for i in range(n_in):
            if e[i] > 0:
                term = sp_mul(term, pow_tabs[i][e[i]], mod_p)
                if not term:
                    break
        if term:
            out = sp_add(out, term, mod_p)
    return out


def eval_bivariate_stratum_deg(poly_xy, a0, a1, d_h, p_chr):
    by_v = {}
    for (i0, i1), coeff in poly_xy.items():
        v_val = a0 * i0 + a1 * i1
        by_v.setdefault(v_val, []).append((i0, i1, coeff))
    pred_deg = -1
    for v_val, terms in by_v.items():
        max_j0 = max(t[0] for t in terms)
        max_j1 = max(t[1] for t in terms)
        mu_v = -1
        for tot_j in range(max_j0 + max_j1 + 1):
            found_nz = False
            for j0 in range(min(tot_j, max_j0) + 1):
                j1 = tot_j - j0
                if j1 > max_j1:
                    continue
                b_vj = 0
                for i0, i1, coeff in terms:
                    if i0 >= j0 and i1 >= j1:
                        b_vj = (b_vj + coeff * math.comb(i0, j0) * math.comb(i1, j1)) % p_chr
                if b_vj != 0:
                    found_nz = True
                    break
            if found_nz:
                mu_v = tot_j
                break
        cand = v_val * d_h - mu_v
        if cand > pred_deg:
            pred_deg = cand
    return pred_deg


def flow_T_poly(r_deg, h_poly, t_poly, x_poly, y_poly, nvars, mod_p=0):
    sr = {}
    for j in range(1, r_deg + 1):
        c_bin = math.comb(r_deg, j)
        if mod_p and (c_bin % mod_p == 0):
            continue
        term = {(0,) * nvars: c_bin % mod_p if mod_p else c_bin}
        term = sp_mul(term, sp_pow(y_poly, r_deg - j, nvars, mod_p), mod_p)
        term = sp_mul(term, sp_pow(h_poly, j - 1, nvars, mod_p), mod_p)
        term = sp_mul(term, sp_pow(t_poly, j, nvars, mod_p), mod_p)
        sr = sp_add(sr, term, mod_p)
    nx = sp_sub(x_poly, sr, mod_p)
    ny = sp_add(y_poly, sp_mul(h_poly, t_poly, mod_p), mod_p)
    return nx, ny


def eval_base_ring_and_smith_identities():
    w_xy = (1, 1, 0, 0)
    px, py = {(1, 0, 0, 0): 1}, {(0, 1, 0, 0): 1}
    ph, pc = {(0, 0, 1, 0): 1}, {(0, 0, 0, 1): 1}
    lead_rel_ok = True
    degs_ok = True
    for mod_p in (0, 5):
        for r_deg in (2, 3, 5):
            delta = sp_add(sp_mul(ph, px, mod_p), sp_pow(py, r_deg, 4, mod_p), mod_p)
            p_del = sp_add(sp_mul(pc, sp_pow(delta, 2, 4, mod_p), mod_p), delta, mod_p)
            g1, g2 = flow_T_poly(r_deg, ph, p_del, px, py, 4, mod_p)
            if sp_wdeg(g1, w_xy) != r_deg * r_deg * 2 or sp_wdeg(g2, w_xy) != r_deg * 2:
                degs_ok = False
            g1_top = sp_lead(g1, w_xy)
            g2_top = sp_lead(g2, w_xy)
            rel = sp_add(sp_mul(ph, g1_top, mod_p), sp_pow(g2_top, r_deg, 4, mod_p), mod_p)
            if rel != {}:
                lead_rel_ok = False

    vx, vy = {(1, 0, 0, 0, 0): 1}, {(0, 1, 0, 0, 0): 1}
    vz, vt = {(0, 0, 1, 0, 0): 1}, {(0, 0, 0, 1, 0): 1}
    vc = {(0, 0, 0, 0, 1): 1}
    smith_ok = True
    for r_deg in (2, 3):
        def eval_B(arg_p):
            return sp_add(arg_p, sp_mul(vc, sp_pow(arg_p, 2, 5)))

        def cur_delta(xp, yp):
            return sp_add(sp_mul(vz, xp), sp_pow(yp, r_deg, 5))

        x1, y1 = flow_T_poly(r_deg, vz, sp_sub({}, eval_B(vt)), vx, vy, 5)
        t2 = sp_add(vt, cur_delta(x1, y1))
        x3, y3 = flow_T_poly(r_deg, vz, eval_B(t2), x1, y1, 5)
        t4 = sp_sub(t2, cur_delta(x3, y3))
        phi = sp_sub(eval_B(sp_add(vt, cur_delta(vx, vy))), eval_B(vt))
        xe, ye = flow_T_poly(r_deg, vz, phi, vx, vy, 5)
        if t4 != vt or x3 != xe or y3 != ye:
            smith_ok = False

    pt, pD, pE = {(1, 0, 0): 1}, {(0, 1, 0): 1}, {(0, 0, 1): 1}
    cocyc = sp_sub(
        sp_add(sp_mul(pt, pD), sp_mul(sp_add(pt, pD), pE)),
        sp_mul(pt, sp_add(pD, pE)),
    )

    x4, y4 = {(1, 0, 0, 0): 1}, {(0, 1, 0, 0): 1}
    z4, t4v = {(0, 0, 1, 0): 1}, {(0, 0, 0, 1): 1}
    d4_0 = sp_add(sp_mul(z4, x4), sp_pow(y4, 2, 4))
    xa, ya = flow_T_poly(2, z4, d4_0, x4, y4, 4)
    xb, yb = flow_T_poly(2, z4, sp_pow(t4v, 2, 4), xa, ya, 4)
    xd, yd = flow_T_poly(2, z4, sp_add(d4_0, sp_pow(t4v, 2, 4)), x4, y4, 4)
    f25_ex_8shear_ok = (xb == xd) and (yb == yd)

    # 6-step Smith table (n=4, p=5)
    w4 = (1, 1, 1, 1)
    X, Y, Z, U = dict(x4), dict(y4), dict(z4), dict(t4v)

    def snap(px_c, py_c, pz_c, pu_c):
        degs = (sp_wdeg(px_c, w4), sp_wdeg(py_c, w4), sp_wdeg(pz_c, w4), sp_wdeg(pu_c, w4))
        d_xy, _ = sp_d_pair(px_c, py_c, w4, 5)
        d_xz, _ = sp_d_pair(px_c, pz_c, w4, 5)
        d_yz, _ = sp_d_pair(py_c, pz_c, w4, 5)
        return degs, (d_xy, d_xz, d_yz)

    smith_rows = [snap(X, Y, Z, U)]
    X = sp_sub(sp_add(X, sp_mul({(0, 0, 0, 0): 2}, sp_mul(Y, U, 5), 5), 5), sp_mul(Z, sp_pow(U, 2, 4, 5), 5), 5)
    smith_rows.append(snap(X, Y, Z, U))
    Y = sp_sub(Y, sp_mul(Z, U, 5), 5)
    smith_rows.append(snap(X, Y, Z, U))
    U = sp_add(U, sp_add(sp_mul(Z, X, 5), sp_pow(Y, 2, 4, 5), 5), 5)
    smith_rows.append(snap(X, Y, Z, U))
    X = sp_sub(sp_sub(X, sp_mul({(0, 0, 0, 0): 2}, sp_mul(Y, U, 5), 5), 5), sp_mul(Z, sp_pow(U, 2, 4, 5), 5), 5)
    smith_rows.append(snap(X, Y, Z, U))
    Y = sp_add(Y, sp_mul(Z, U, 5), 5)
    smith_rows.append(snap(X, Y, Z, U))
    U = sp_sub(U, sp_add(sp_mul(Z, X, 5), sp_pow(Y, 2, 4, 5), 5), 5)
    smith_rows.append(snap(X, Y, Z, U))
    return lead_rel_ok, degs_ok, smith_ok, cocyc, f25_ex_8shear_ok, smith_rows, (U == t4v)


def eval_f25_and_char3_counterexample_barriers():
    def f25_reduce(poly):
        out = {}
        for e, c in poly.items():
            ea = e[4]
            mult = pow(2, ea // 2, 5)
            rem_a = ea & 1
            ne = e[:4] + (rem_a,)
            nv = (out.get(ne, 0) + c * mult) % 5
            if nv == 0:
                out.pop(ne, None)
            else:
                out[ne] = nv
        return out

    def f25_mul(p1, p2):
        return f25_reduce(sp_mul(p1, p2, 5))

    def f25_pow(p, k_e):
        res = {(0, 0, 0, 0, 0): 1}
        for _ in range(k_e):
            res = f25_mul(res, p)
        return res

    fx, fy = {(1, 0, 0, 0, 0): 1}, {(0, 1, 0, 0, 0): 1}
    fz, ft = {(0, 0, 1, 0, 0): 1}, {(0, 0, 0, 1, 0): 1}
    fa = {(0, 0, 0, 0, 1): 1}
    fl = sp_add(fx, f25_mul(fa, fy), 5)
    fv = sp_add(fz, ft, 5)
    f_f25_ex = sp_add(f25_pow(fx, 2), f25_mul(fa, ft), 5)
    g_f25_ex = sp_add(
        sp_add(f25_pow(fz, 2), f25_mul(fy, ft), 5),
        sp_add(f25_pow(fl, 6), f25_mul(f25_pow(fl, 4), fv), 5),
        5,
    )
    nz_minors = 0
    max_d0 = -1
    grad_origin_zero = True
    w_f25 = (1, 1, 1, 1, 0)
    m01_coeff = 0
    for i in range(4):
        fi = sp_deriv(f_f25_ex, i, 5)
        gi = sp_deriv(g_f25_ex, i, 5)
        if not all(sum(e[:4]) > 0 for e in gi):
            grad_origin_zero = False
        for j in range(i + 1, 4):
            fj = sp_deriv(f_f25_ex, j, 5)
            gj = sp_deriv(g_f25_ex, j, 5)
            mij = f25_reduce(sp_sub(f25_mul(fi, gj), f25_mul(fj, gi), 5))
            if i == 0 and j == 1:
                m01_coeff = mij.get((1, 5, 0, 0, 0), 0)
            if mij:
                nz_minors += 1
                d0 = sp_wdeg(mij, w_f25)
                if d0 > max_d0:
                    max_d0 = d0

    w3 = (1, 1, 1)
    bx, by, bz = {(1, 0, 0): 1}, {(0, 1, 0): 1}, {(0, 0, 1): 1}
    bA = sp_add(sp_add(sp_pow(bx, 18, 3, 3), sp_pow(bx, 9, 3, 3), 3), by, 3)
    bB = sp_add(sp_pow(bx, 12, 3, 3), bz, 3)
    bU = sp_sub(sp_pow(bA, 2, 3, 3), sp_pow(bB, 3, 3, 3), 3)
    bJ = sp_add(bx, bU, 3)
    _, D_ja = sp_d_pair(bJ, bA, w3, 3)
    return nz_minors, max_d0, grad_origin_zero, m01_coeff, sp_lead(bU, w3), D_ja, sp_wdeg(sp_sub(bJ, bU, 3), w3)

# === PRODUCTION CORE END ===


# === HARNESS START ===

def check_a_cap():
    w_len, sig_v, sol2, sol3 = analyze_5port_cap_and_bridges()
    require(w_len == 15, "expected 15 labeled (2,1,2) wirings")
    require(sig_v[(3, 2)] == 9 and sig_v[(2, 3)] == 9, "expected 9/15 for (3,2)/(2,3)")
    require(sig_v[(5, 0)] == 15 and sig_v[(0, 5)] == 15, "expected 15/15 for pure ports")
    require(sol2 == 0, "2-port defect-free bridge side must be impossible")
    require((3, 0, 1, 0, 2) in sol3 and (0, 3, 2, 3, 2) in sol3, "3-port bridge solutions")
    require(all(item[4] == 2 for item in sol3), "absorbed 3-port side must leave 2 ports")
    return w_len


def check_a_cores_and_ie(max_r=4):
    exp_bc = {1: 6, 2: 49, 3: 284, 4: 1549}
    exp_tp = {1: 22, 2: 408, 3: 6184, 4: 98821}
    r1_cores = None
    for r in range(1, max_r + 1):
        cores = enum_uk3_base_cores(r)
        require(len(cores) == exp_bc[r], f"r={r} base cores mismatch")
        tp = 0
        for yc, xb in cores:
            asl = sum(1 for mk, _ in yc if mk == 0) + sum(
                (1 if e0[0] == 0 else 0) + (1 if e1[0] == 0 else 0) for e0, e1 in xb
            )
            fp = sum(1 for e0, e1 in xb if e0[0] == 0 and e1[0] == 0)
            tp += sum(count_ie_pairings_by_t(asl, fp))
        require(tp == exp_tp[r], f"r={r} takeover patterns mismatch")
        if r == 1:
            r1_cores = cores

    f6 = (1008, 8904, 9175, 1255)
    f7 = (1377, 13179, 15218, 2545)
    t6 = [0, 0, 0, 0, 0]
    t7 = [0, 0, 0, 0, 0]
    for fi in range(4):
        c6 = count_ie_pairings_by_t(8, fi)
        c7 = count_ie_pairings_by_t(9, fi)
        for t in range(5):
            t6[t] += f6[fi] * c6[t]
            t7[t] += f7[fi] * c7[t]
    require(tuple(t6) == (20342, 538557, 3819475, 7224170, 1708190), "r=6 IE row")
    require(tuple(t7) == (32319, 1112234, 11163185, 35566675, 25495365), "r=7 IE row")
    excl_67 = t6[3] + t6[4] + t7[3] + t7[4]
    rem_67 = t6[0] + t6[1] + t6[2] + t7[0] + t7[1] + t7[2]
    require(excl_67 == 69994400 and rem_67 == 16686112, "r=6,7 69,994,400 check")
    return r1_cores, excl_67


def check_a_r1_probe():
    r1_cores = enum_uk3_base_cores(1)
    gates, orbs, _, bt_ok = eval_r1_uk3_full(r1_cores, probe_only=True)
    require(bt_ok, "F2^2 vs exact backtrack probe mismatch")
    require(gates == (0, 0, 3, 1, 3) and orbs == [804, 261], f"r=1 probe mismatch: {gates}, {orbs}")


def check_a_c1u0():
    c1_rows, r1_st = enum_c1u0_census()
    exp_c1 = {
        (False, 1): (1, 51), (False, 2): (2, 330),
        (False, 3): (2, 1128), (False, 4): (4, 7992),
        (True, 2): (2, 102), (True, 3): (3, 495), (True, 4): (7, 3948),
    }
    require(c1_rows == exp_c1 and r1_st == (8, 43, 0), "c=1,u=0 census/coloring mismatch")


def check_a_3tree():
    u3k2_rows = enum_u3k2_3tree_census()
    exp_3t = {
        "3_111": (864, 144), "4_112": (2308, 585), "5_113": (1952, 492),
        "5_122": (2776, 358), "6_114p": (656, 164), "6_114s": (228, 19),
        "6_123": (224, 56), "6_222": (0, 0),
    }
    require(u3k2_rows == exp_3t, "u=3,k=2 3-tree rows mismatch")
    tot_lab = sum(v[0] for v in u3k2_rows.values())
    tot_can = sum(v[1] for v in u3k2_rows.values())
    require((tot_lab, tot_can) == (9008, 1818), "3-tree 9008/1818 total mismatch")
    return tot_can


def check_a_delta():
    require(eval_tight_odd_block_k(3) == (2, 2, True), "tight odd block Delta=3")
    require(eval_tight_odd_block_k(4) == (24, 9, True), "tight odd block Delta=4")


def check_target_a():
    w_len = check_a_cap()
    r1_cores, excl_67 = check_a_cores_and_ie(4)
    check_a_r1_probe()
    gates, orbs, min2s, bt_ok = eval_r1_uk3_full(r1_cores, probe_only=False)
    require(bt_ok, "F2^2 tree-chord vs exact backtracking mismatch")
    require(gates == (0, 0, 4, 1, 17), f"r=1 4-gate mismatch: {gates}")
    require(sorted(orbs, reverse=True) == [1336, 804, 773, 638, 364, 261], "r=1 S_3 orbits")
    for orb, bmin in min2s:
        if orb in (364, 261):
            require(bmin >= 3, "cores 4 and 5 must force >=3 direct ports")
    check_a_c1u0()
    tot_can = check_a_3tree()
    check_a_delta()
    return w_len, excl_67, tot_can


def check_b_bands(primes_list):
    st_ok, up_lk, cp_cells, cp_ov, tr_ok, cap12, sq_lk = eval_stepup_bands_and_tworail(primes_list)
    require(st_ok and up_lk == 0, "step-up or upper band failed")
    require(cp_cells == 9825 and cp_ov == 0, "cross-prime 9,825 cells check failed")
    require(tr_ok and cap12 == 50625 and sq_lk == 0, "two-rail or 2^e square cell failed")
    return cp_cells


def check_b_mitm_fast(primes_list):
    els_small = [
        (7, 3), (13, 4), (14, 4), (23, 5), (44, 8),
        (46, 10), (47, 10), (47, 11), (62, 6), (74, 10),
        (94, 10), (95, 10), (241, 16),
    ]
    found = []
    for k in range(1, 21):
        _, _, ex = solve_1094_section_cleanroom(k, primes_list, box_only=False)
        found.extend(ex)
    require(sorted(found) == sorted(els_small), "1<=k<=20 clean-room MITM mismatch")
    _, _, ex6 = solve_1094_section_cleanroom(6, primes_list, box_only=False, custom_lim=10)
    require(ex6 == [(62, 6)], "MITM positive control (62,6) failed")
    _, no221, _ = solve_1094_section_cleanroom(221, primes_list, box_only=True)
    require(no221 == 896944711968, "k=221 nominal box probe mismatch")


def check_b_1093():
    sh_ok, n400, d400, wc2, w_ok, h_ok, win_ok = build_1093_witness_and_margins()
    require(sh_ok and (n400 * 6 < d400), "#1093 short-window constants failed")
    require(wc2 == 1638400 and w_ok and h_ok and win_ok, "#1093 2.51 Weyl/Fourier constants")
    sm32, nlim64, min64, f3_64 = eval_1093_rolling_windows(35000)
    require(sm32 == [5544], "k=32, n=5557 unique smooth 5544 failed")
    require(nlim64 == 34159 and min64 == 3 and f3_64 == 28488, "k=64 rolling window failed")
    return f3_64


def check_target_b(primes_list):
    cp_cells = check_b_bands(primes_list)
    check_b_mitm_fast(primes_list)
    els_14 = [
        (7, 3), (13, 4), (14, 4), (23, 5), (44, 8),
        (46, 10), (47, 10), (47, 11), (62, 6), (74, 10),
        (94, 10), (95, 10), (241, 16), (284, 28),
    ]
    found = []
    for k in range(1, 56):
        _, _, ex = solve_1094_section_cleanroom(k, primes_list, box_only=False)
        found.extend(ex)
    require(sorted(found) == sorted(els_14), "1<=k<=55 clean-room MITM vs 14 ELS")

    tot_sl = tot_no = new_sl = new_no = 0
    spots = {}
    for k in range(1, 264):
        sl, no, _ = solve_1094_section_cleanroom(k, primes_list, box_only=True)
        tot_sl += sl
        tot_no += no
        if k >= 221:
            new_sl += sl
            new_no += no
        if k in (221, 240, 260, 263):
            spots[k] = no
    require(tot_sl == 34191 and tot_no == 322805360180418, "1..263 box totals mismatch")
    require(new_sl == 10320 and new_no == 315677098174180, "221..263 box totals mismatch")
    require(
        spots == {221: 896944711968, 240: 4793324212468, 260: 31261450490712, 263: 8441902166452},
        "spot nominal option counts mismatch",
    )
    f3_64 = check_b_1093()
    return cp_cells, tot_no, f3_64


def check_target_c():
    w4 = (1, 1, 3, 5)
    H = {(1, 1, 0, 0): 1}
    F1 = sp_add(sp_pow(H, 2, 4), {(0, 0, 1, 0): 1})
    F2 = sp_add(sp_pow(H, 3, 4), {(0, 0, 0, 1): 1})
    for p_chr, exp_act in ((5, 58), (7, 82)):
        _, D_fg = sp_d_pair(F1, F2, w4, p_chr)
        require(D_fg == 9, "D(F1,F2) must equal 9")
        C_xy = {(0, 2): 1, (3, 0): p_chr - 1}
        Cp = sp_pow(C_xy, p_chr, 2, p_chr)
        require(sp_wdeg(sp_compose(Cp, [F1, F2], 4, p_chr), w4) == 11 * p_chr, "C^p eq")
        P1 = sp_add(Cp, {(3 * p_chr - 2, 1): 1}, p_chr)
        pred = eval_bivariate_stratum_deg(P1, 2, 3, 2, p_chr)
        act = sp_wdeg(sp_compose(P1, [F1, F2], 4, p_chr), w4)
        require(pred == exp_act and act == exp_act, "C^p + X^(3p-2)Y stratum formula")

    w5 = (1, 1, 3, 5, 9)
    H5 = {(1, 1, 0, 0, 0): 1}
    G1 = sp_add(sp_pow(H5, 2, 5, 5), {(0, 0, 1, 0, 0): 1}, 5)
    G2 = sp_add(sp_pow(H5, 3, 5, 5), {(0, 0, 0, 1, 0): 1}, 5)
    G3 = sp_add(sp_pow(H5, 5, 5, 5), {(0, 0, 0, 0, 1): 1}, 5)
    P_q3 = sp_mul({(3, 0, 0): 1, (0, 2, 0): 4}, {(1, 1, 0): 1, (0, 0, 1): 4}, 5)
    deg_q3 = sp_wdeg(sp_compose(P_q3, [G1, G2, G3], 5, 5), w5)
    require(deg_q3 == 20, "q=3 (2,3,5) deg 20")

    lr_ok, dg_ok, sm_ok, cocyc, n8_ok, sm_rows, u_rest = eval_base_ring_and_smith_identities()
    require(lr_ok and dg_ok, "R[1/h] leading form identity failed")
    require(sm_ok and u_rest, "Smith 6-shear identity over Z failed")
    require(cocyc == {(0, 1, 1): 1}, "cocycle defect of t*D must equal D*E")
    require(n8_ok, "F25_EX 8-shear decomposition failed")
    exp_sm = [
        ((1, 1, 1, 1), (0, 0, 0)), ((3, 1, 1, 1), (2, 2, 0)),
        ((3, 2, 1, 1), (3, 2, 1)), ((3, 2, 1, 2), (3, 2, 1)),
        ((5, 2, 1, 2), (5, 4, 1)), ((5, 3, 1, 2), (6, 4, 2)),
        ((5, 3, 1, 1), (6, 4, 2)),
    ]
    require(sm_rows == exp_sm, "6-step Smith table mismatch")

    nzm, md0, g0, m01c, bu_ld, d_ja, deg_ju = eval_f25_and_char3_counterexample_barriers()
    require(nzm == 5 and md0 == 6 and g0 and m01c == 1, "F25_EX F_25 check failed")
    require(bu_ld == {(27, 0, 0): 2} and d_ja == 2 and deg_ju == 1, "char3_counterexample F_3 check failed")
    return deg_q3, nzm


# === HARNESS END ===

# Every single mutation below targets pure production mathematical logic inside
# # === PRODUCTION CORE START === ... # === PRODUCTION CORE END === (zero check_* mutations!)
MUTATIONS = (
    # Target A production mutations (17)
    ("a_cap_flaw_limit", "A_CAP", "if flaw[0] <= 1 and flaw[1] <= 1:", "if flaw[0] <= 2 and flaw[1] <= 2:"),
    ("a_bridge2_mod3", "A_CAP",
     "for a in range(12):\n                if a + b > 0 and (3 * a - d_p == 3 * b - s_p):",
     "for a in range(12):\n                if a + b > 0 and (2 * a - d_p == 3 * b - s_p):"),
    ("a_bridge3_rem", "A_CAP", "rem_ports = 5 - (d_p + s_p)", "rem_ports = 6 - (d_p + s_p)"),
    ("a_ie_sign", "A_IE", "if j & 1:\n                ways -= term", "if j & 1:\n                ways += term"),
    ("a_ie_df_step", "A_IE", "for odd in range(1, 2 * rem, 2):", "for odd in range(1, 2 * rem, 3):"),
    ("a_strict_hall_gap", "A_IE", "if popcnt(nm) < popcnt(prev | bit) + 1:",
     "if popcnt(nm) < popcnt(prev | bit):"),
    ("a_uk3_x_disjoint", "A_IE", "if not (all_ends[i][1] & all_ends[j][1]):",
     "if (all_ends[i][1] & all_ends[j][1]) >= 0:"),
    ("a_f22_tree_nonzero", "A_R1", "ok &= (x0 | x1)", "ok &= (x0 & x1)"),
    ("a_f22_root_zero", "A_R1", "ok &= (all_m ^ (x0 | x1))", "ok &= (x0 | x1)"),
    ("a_takeover_swap", "A_R1", "cur = (s1 | s2) | ((s0 | s2) << step) | ((s0 | s1) << (2 * step))",
     "cur = s0 | (s1 << step) | (s2 << (2 * step))"),
    ("a_takeover_neq", "A_R1", "cur &= ((1 << POW3[cur_m]) - 1) ^ eq", "cur &= eq"),
    ("a_kempe_shore_flip", "A_R1", "bit = (c == cB) if (p < d_direct) else (c == cA)",
     "bit = (c == cB) if (p >= 0) else (c == cA)"),
    ("a_kempe_cube_def", "A_R1", "if (cm & lbad) == cm:", "if (cm & lbad) != 0:"),
    ("a_bt_adj_mask", "A_R1", "for p_io in ord_int[idx]:\n            used |= (1 << cols[p_io])",
     "for p_io in ord_int[idx]:\n            used &= (1 << cols[p_io])"),
    ("a_c1u0_forb_count", "A_C1", "pats = len(cores) * sum(count_ie_pairings_by_t(asl, 3))",
     "pats = len(cores) * sum(count_ie_pairings_by_t(asl, 2))"),
    ("a_u3k2_bset_guard", "A_3T", "if c_ports[others[0]] and c_ports[others[1]]:",
     "if c_ports[others[0]] or c_ports[others[1]]:"),
    ("a_delta_col_init", "A_DELTA", "c_masks = [1 << v for v in range(delta)]", "c_masks = [0 for _ in range(delta)]"),
    # Target B production mutations (12)
    ("b_modinv_step", "B_MITM", "t0, t1 = t1, t0 - q * t1", "t0, t1 = t1, t0 + q * t1"),
    ("b_vp_div", "B_MITM", "while n % p == 0:\n        n //= p\n        c += 1",
     "while n % p == 0:\n        n //= p\n        c += 2"),
    ("b_stepup_rhs", "B_BAND", "rhs = math.comb(k + h, h) * math.comb(n + h, k + h)",
     "rhs = math.comb(k + h, h) * math.comb(n + h, k)"),
    ("b_upper_band_rmax", "B_BAND", "rmax = isqrt_floor(k) + 3", "rmax = isqrt_floor(k) + 5"),
    ("b_cross_prime_start", "B_BAND", "r = 3 * e\n        while e * r < k:",
     "r = 2 * e\n        while e * r < k:"),
    ("b_tworail_rem", "B_BAND", "if a != m * (k + 3) + b or i != 2 * m + b - 1:",
     "if a != m * (k + 3) + b or i != 2 * m + b:"),
    ("b_kummer_digit_cmp", "B_MITM", "if (nn % p) < (kk % p):", "if (nn % p) <= (kk % p):"),
    ("b_box_ub_formula", "B_MITM", "ub = vd if vd < (b - vk) else (b - vk)", "ub = vd"),
    ("b_box_kp1_strict", "B_MITM", "if vi1 < e1:\n                    if vi1 > ub:",
     "if vi1 <= e1:\n                    if vi1 > ub:"),
    ("b_1093_short_400", "B_1093", "num_400 = (4096 // 16) * 20 + 2209",
     "num_400 = (4096 // 16) * 20 + 4209"),
    ("b_1093_weyl_coeff", "B_1093", "weyl_c2 = weyl_c1 * 25 * 4", "weyl_c2 = weyl_c1 * 25 * 2"),
    ("b_1093_roll_window", "B_1093", "if lpf[n_w - 64] <= 64:\n            cur_cnt -= 1",
     "if lpf[n_w - 63] <= 64:\n            cur_cnt -= 1"),
    # Target C production mutations (11)
    ("c_sp_mul_exp", "C", "ek = tuple(a + b for a, b in zip(e1, e2))",
     "ek = tuple(a + b + 1 for a, b in zip(e1, e2))"),
    ("c_sp_deriv_pow", "C", "ne = e[:axis] + (k - 1,) + e[axis + 1:]",
     "ne = e[:axis] + (k,) + e[axis + 1:]"),
    ("c_sp_dpair_weights", "C", "dv = d0 + weights[i] + weights[j]", "dv = d0 + weights[i]"),
    ("c_stratum_weight", "C", "cand = v_val * d_h - mu_v", "cand = v_val * d_h + mu_v"),
    ("c_flow_nx_sign", "C", "nx = sp_sub(x_poly, sr, mod_p)", "nx = sp_add(x_poly, sr, mod_p)"),
    ("c_base_ring_rel", "C", "rel = sp_add(sp_mul(ph, g1_top, mod_p), sp_pow(g2_top, r_deg, 4, mod_p), mod_p)",
     "rel = sp_sub(sp_mul(ph, g1_top, mod_p), sp_pow(g2_top, r_deg, 4, mod_p), mod_p)"),
    ("c_smith_stage4_restore", "C", "t4 = sp_sub(t2, cur_delta(x3, y3))",
     "t4 = sp_add(t2, cur_delta(x3, y3))"),
    ("c_cocycle_sign", "C", "sp_add(sp_mul(pt, pD), sp_mul(sp_add(pt, pD), pE)),",
     "sp_sub(sp_mul(pt, pD), sp_mul(sp_add(pt, pD), pE)),"),
    ("c_f25_ex_8shear", "C", "xd, yd = flow_T_poly(2, z4, sp_add(d4_0, sp_pow(t4v, 2, 4)), x4, y4, 4)",
     "xd, yd = flow_T_poly(2, z4, sp_sub(d4_0, sp_pow(t4v, 2, 4)), x4, y4, 4)"),
    ("c_f25_mod_poly", "C", "mult = pow(2, ea // 2, 5)", "mult = pow(3, ea // 2, 5)"),
    ("c_char3_counterexample_u_power", "C", "bU = sp_sub(sp_pow(bA, 2, 3, 3), sp_pow(bB, 3, 3, 3), 3)",
     "bU = sp_add(sp_pow(bA, 2, 3, 3), sp_pow(bB, 3, 3, 3), 3)"),
)


def run_mutation_suite(src_path, primes_shared):
    with open(src_path, "r", encoding="utf-8") as fh:
        full_src = fh.read()
    s_tag = "# === PRODUCTION CORE START ==="
    e_tag = "# === PRODUCTION CORE END ==="
    s_pos = full_src.find(s_tag)
    e_pos = full_src.find(e_tag)
    require(s_pos != -1 and e_pos != -1 and s_pos < e_pos, "missing production core tags")
    src = full_src[s_pos:e_pos + len(e_tag)]
    hs_pos = full_src.find("# === HARNESS START ===")
    he_pos = full_src.find("# === HARNESS END ===")
    require(hs_pos != -1 and he_pos != -1 and e_pos < hs_pos < he_pos, "missing harness tags")
    harness_src = full_src[hs_pos:he_pos]
    require(len(MUTATIONS) >= 30, "require >= 30 mutations")

    killed = 0
    seen_names = set()
    for m_name, tgt, old, new in MUTATIONS:
        require(m_name not in seen_names, f"duplicate mutation {m_name}")
        seen_names.add(m_name)
        require(old != new, f"trivial identity mutation {m_name}")
        require(src.count(old) == 1, f"anchor not unique in production src: {m_name}")

        mut_prod = src.replace(old, new, 1)
        ns = {
            "__builtins__": __builtins__,
            "math": math,
            "combinations": combinations,
            "permutations": permutations,
            "AuditFailure": AuditFailure,
            "require": require,
        }
        code_obj = compile(mut_prod + "\n" + harness_src, f"<mutation:{m_name}>", "exec")
        exec(code_obj, ns)
        caught_semantic = False
        try:
            if tgt == "A_CAP":
                ns["check_a_cap"]()
            elif tgt == "A_IE":
                ns["check_a_cores_and_ie"](4)
            elif tgt == "A_R1":
                ns["check_a_r1_probe"]()
            elif tgt == "A_C1":
                ns["check_a_c1u0"]()
            elif tgt == "A_3T":
                ns["check_a_3tree"]()
            elif tgt == "A_DELTA":
                ns["check_a_delta"]()
            elif tgt == "B_BAND":
                ns["check_b_bands"](primes_shared)
            elif tgt == "B_MITM":
                ns["check_b_mitm_fast"](primes_shared)
            elif tgt == "B_1093":
                ns["check_b_1093"]()
            else:
                ns["check_target_c"]()
        except AuditFailure:
            caught_semantic = True
        except Exception as exc:
            raise AuditFailure(
                f"mutation {m_name} raised unexpected {type(exc).__name__}: {exc}"
            )
        require(caught_semantic, f"mutation {m_name} SURVIVED")
        killed += 1
    return killed


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")

    primes_shared = sieve_primes_upto(2000)
    ra = check_target_a()
    rb = check_target_b(primes_shared)
    rc = check_target_c()

    mut_total = len(MUTATIONS)
    killed = run_mutation_suite(__file__, primes_shared)
    require(killed == mut_total, "mutation kill count mismatch")

    print("HIGHDIM_NAGATA_AUD_CLEANROOM_VERIFIER_PASS")
    print(f"TARGET_A_VIZING: cap_wirings={ra[0]} r67_excl={ra[1]} u3k2_3tree={ra[2]}")
    print(f"TARGET_B_1094_1093: cross_cells={rb[0]} nom_1_263={rb[1]} k64_first3={rb[2]}")
    print(f"TARGET_C_NAGATA: q3_deg={rc[0]} f25_minors={rc[1]}")
    print(f"MUTATION_GATE: {killed}/{mut_total} AuditFailure-only kills")


if __name__ == "__main__":
    main()
##

