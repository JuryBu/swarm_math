#!/usr/bin/env python3
"""Clean-room zero-float Python 3.9 verifier for bf_erdos699_audit (Targets A bf_fr_5cut & B e699_dbl)."""

import ast
import hashlib
import math
import os
import sys
from itertools import combinations, combinations_with_replacement, permutations


def fail(msg):
    raise RuntimeError(msg)


def popcnt(x):
    return bin(x).count("1")


POP32 = tuple(popcnt(x) for x in range(32))
ODD_MASKS = tuple(m for m in range(32) if POP32[m] in (1, 3, 5))
MASKS3 = tuple(m for m in range(32) if POP32[m] == 3)
PAIRS10 = tuple((i, j) for i in range(5) for j in range(i + 1, 5))


def comb_int(n, k):
    if k < 0 or k > n:
        return 0
    return math.comb(n, k)


def fact_int(n):
    return math.factorial(n)


# ==============================================================================
# TARGET A (bf_fr_5cut_masks): 5-Edge-Cut BF/FR Gluing, 3,294 Shores, Bridges & C5 Wall
# ==============================================================================


def build_universes():
    bf_list = [(1, 2, 4, 8, 16, 31)]
    for i in range(len(MASKS3)):
        for j in range(i, len(MASKS3)):
            ma, mb = MASKS3[i], MASKS3[j]
            rem = []
            ok = True
            for bit in range(5):
                u = ((ma >> bit) & 1) + ((mb >> bit) & 1)
                if u > 2:  # MUT_TAG_X01
                    ok = False
                    break
                for _ in range(2 - u):
                    rem.append(1 << bit)
            if ok and len(rem) == 4:
                bf_list.append(tuple(sorted([ma, mb] + rem)))
    bf_univ = tuple(sorted(set(bf_list)))

    fr_list = []
    for c in combinations_with_replacement(ODD_MASKS, 3):
        if (c[0] & c[1] & c[2]) == 0:  # MUT_TAG_X02
            fr_list.append(tuple(sorted(c)))
    fr_univ = tuple(sorted(fr_list))

    if len(ODD_MASKS) != 16:
        fail("ODD_MASKS size mismatch")
    if len(bf_univ) != 56:
        fail("BF universe size mismatch: " + str(len(bf_univ)))
    if len(fr_univ) != 380:
        fail("FR universe size mismatch: " + str(len(fr_univ)))
    for sig in fr_univ:
        ws = tuple(sorted((POP32[sig[0]], POP32[sig[1]], POP32[sig[2]]), reverse=True))
        if ws in ((5, 5, 1), (5, 3, 3), (5, 5, 3), (5, 5, 5)):
            fail("Forbidden FR weight triple survived")
    return bf_univ, fr_univ


def build_abstract_wire_star_caps(bf_univ, fr_univ):
    cap_bf = []
    cap_fr = []
    for wi, wj in PAIRS10:
        wmask = (1 << wi) | (1 << wj)
        smask = 31 ^ wmask
        rows = set()
        for m in ODD_MASKS:
            if ((m & wmask) in (0, wmask)) and POP32[m & smask] == 1:  # MUT_TAG_X03
                rows.add(m)
        bm = 0
        for idx, sig in enumerate(bf_univ):
            if all(r in rows for r in sig):
                bm |= 1 << idx
        fm = 0
        for idx, sig in enumerate(fr_univ):
            if all(r in rows for r in sig):
                fm |= 1 << idx
        if popcnt(bm) != 6 or popcnt(fm) != 37:
            fail("Abstract wire+star cap count != 6/37")
        cap_bf.append(bm)
        cap_fr.append(fm)
    return tuple(cap_bf), tuple(cap_fr)


def shore_matchings_by_pmask(n, edges, ports):
    m_e = len(edges)
    inc = [[] for _ in range(n)]
    for e_idx, (u, v) in enumerate(edges):
        inc[u].append((v, 1 << e_idx))
        inc[v].append((u, 1 << e_idx))
    by_pm = {m: () for m in ODD_MASKS}
    full_v = (1 << n) - 1
    for pm in ODD_MASKS:
        used = 0
        ok = True
        for p_i in range(5):
            if (pm >> p_i) & 1:
                pb = 1 << ports[p_i]
                if used & pb:
                    ok = False
                    break
                used |= pb
        if not ok:
            continue
        out = []

        def rec(cov, em):
            if cov == full_v:
                out.append(em)
                return
            rem = full_v ^ cov
            lsb = rem & -rem
            u = lsb.bit_length() - 1
            cov1 = cov | lsb
            for v, eb in inc[u]:
                vb = 1 << v
                if not (cov1 & vb):
                    rec(cov1 | vb, em | eb)

        rec(used, 0)
        if out:
            by_pm[pm] = tuple(out)
    return m_e, by_pm


def shore_bf_fr_mitm(n, edges, ports, bf_univ, fr_univ):
    m_e, by_pm = shore_matchings_by_pmask(n, edges, ports)
    all_e = (1 << m_e) - 1

    fr_bb = 0
    for s_idx, (m0, m1, m2) in enumerate(fr_univ):
        l0, l1, l2 = by_pm[m0], by_pm[m1], by_pm[m2]
        if not (l0 and l1 and l2):
            continue
        hit = False
        for e0 in l0:
            for e1 in l1:
                a01 = e0 & e1
                for e2 in l2:
                    if (a01 & e2) == 0:
                        hit = True
                        break
                if hit:
                    break
            if hit:
                break
        if hit:
            fr_bb |= 1 << s_idx

    t_cache = {}

    def triple_ud(t):
        got = t_cache.get(t)
        if got is not None:
            return got
        m0, m1, m2 = t
        l0, l1, l2 = by_pm[m0], by_pm[m1], by_pm[m2]
        res = set()
        if l0 and l1 and l2:
            for e0 in l0:
                for e1 in l1:
                    a01 = e0 & e1
                    o01 = e0 | e1
                    for e2 in l2:
                        if (a01 & e2) == 0:
                            u = o01 | e2
                            d = a01 | (o01 & e2)
                            res.add((u, d))
        t_cache[t] = res
        return res

    bf_bb = 0
    for s_idx, sig in enumerate(bf_univ):
        left = triple_ud(sig[:3])
        if not left:
            continue
        right = triple_ud(sig[3:])
        if not right:
            continue
        for u2, d2 in right:
            if (all_e ^ d2, all_e ^ u2) in left:  # MUT_TAG_X06
                bf_bb |= 1 << s_idx
                break
    return bf_bb, fr_bb


def shore_bf_recursive_ref(n, edges, ports, bf_univ):
    m_e, by_pm = shore_matchings_by_pmask(n, edges, ports)
    all_e = (1 << m_e) - 1
    bf_bb = 0
    for s_idx, sig in enumerate(bf_univ):
        lists = [by_pm[m] for m in sig]
        if any(not lst for lst in lists):
            continue

        def dfs(row, once, twice):
            if row == 6:
                return twice == all_e
            for em in lists[row]:
                if em & twice:
                    continue
                if dfs(row + 1, once | em, twice | (once & em)):
                    return True
            return False

        if dfs(0, 0, 0):
            bf_bb |= 1 << s_idx
    return bf_bb


def permute_pole_bitboards(bf_bb, fr_bb, perm, bf_univ, fr_univ):
    bf_idx = {sig: idx for idx, sig in enumerate(bf_univ)}
    fr_idx = {sig: idx for idx, sig in enumerate(fr_univ)}

    def map_mask(m):
        out = 0
        for col in range(5):
            if (m >> col) & 1:
                out |= 1 << perm[col]
        return out

    out_bf = 0
    for idx, sig in enumerate(bf_univ):
        if (bf_bb >> idx) & 1:
            ms = tuple(sorted(map_mask(m) for m in sig))
            out_bf |= 1 << bf_idx[ms]
    out_fr = 0
    for idx, sig in enumerate(fr_univ):
        if (fr_bb >> idx) & 1:
            ms = tuple(sorted(map_mask(m) for m in sig))
            out_fr |= 1 << fr_idx[ms]
    return out_bf, out_fr


def verify_caps_and_realizations(bf_univ, fr_univ, cap_bf, cap_fr):
    # Concrete 5-vertex cap: (K4 - e) on {0,1,2,3} ports 0,1 + star vertex 4 ports 2,3,4
    e5 = ((0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
    p5 = (0, 1, 4, 4, 4)
    b5, f5 = shore_bf_fr_mitm(5, e5, p5, bf_univ, fr_univ)
    if b5 != cap_bf[0] or f5 != cap_fr[0]:
        fail("5-vertex (K4-e)+star cap != abstract wire+star")

    # Concrete 9-vertex bridge-tolerant cap: (K4 - e) on 0..3 + K_{2,3} on {4,5} x {6,7,8}
    e9 = (
        (0, 2), (0, 3), (1, 2), (1, 3), (2, 3),
        (4, 6), (4, 7), (4, 8), (5, 6), (5, 7), (5, 8),
    )
    p9 = (0, 1, 6, 7, 8)
    b9, f9 = shore_bf_fr_mitm(9, e9, p9, bf_univ, fr_univ)
    if b9 != cap_bf[0] or f9 != cap_fr[0]:
        fail("9-vertex (K4-e)+K_{2,3} cap != abstract wire+star")


def canonical_and_auts(k, edges, want_auts):
    if k == 2:
        if want_auts:
            return edges, list(permutations(range(3)))
        return edges
    adj = [[] for _ in range(k)]
    for u, v in edges:
        adj[u].append(v)
        adj[v].append(u)
    e_map = {e: i for i, e in enumerate(edges)}
    best = None
    auts = []
    for r in range(k):
        for p0 in permutations(adj[r]):
            mp0 = [-1] * k
            mp0[r] = 0
            mp0[p0[0]] = 1
            mp0[p0[1]] = 2
            mp0[p0[2]] = 3
            stack = [(0, mp0, [p0[0], p0[1], p0[2]], 4)]
            while stack:
                qi, mp, q, nxt = stack.pop()
                if nxt == k:
                    ml = [
                        (mp[u], mp[v]) if mp[u] < mp[v] else (mp[v], mp[u])
                        for u, v in edges
                    ]
                    mt = tuple(sorted(ml))
                    if best is None or mt < best:
                        best = mt
                    if want_auts and mt == edges:
                        auts.append(tuple(e_map[e] for e in ml))
                    continue
                if qi >= len(q):
                    continue
                u = q[qi]
                un = [w for w in adj[u] if mp[w] == -1]
                if not un:
                    stack.append((qi + 1, mp, q, nxt))
                elif len(un) == 1:
                    mp2 = mp[:]
                    mp2[un[0]] = nxt
                    stack.append((qi + 1, mp2, q + [un[0]], nxt + 1))
                else:
                    for pw in permutations(un):
                        mp2 = mp[:]
                        q2 = q[:]
                        cn = nxt
                        for w in pw:
                            mp2[w] = cn
                            q2.append(w)
                            cn += 1
                        stack.append((qi + 1, mp2, q2, cn))
    if want_auts:
        return best, sorted(set(auts))
    return best


def is_3_edge_conn(k, edges):
    adj_m = [0] * k
    for u, v in edges:
        adj_m[u] |= 1 << v
        adj_m[v] |= 1 << u
    vis = 1
    todo = 1
    while todo:
        b = todo & -todo
        todo ^= b
        nb = adj_m[b.bit_length() - 1] & ~vis
        vis |= nb
        todo |= nb
    if vis != (1 << k) - 1:
        return False
    e_masks = [(1 << u) | (1 << v) for u, v in edges]
    for mask in range(1, 1 << (k - 1)):
        cut = 0
        for em in e_masks:
            t = mask & em
            if t and t != em:
                cut += 1
                if cut >= 3:
                    break
        if cut < 3:  # MUT_TAG_X04
            return False
    return True


def gen_kernels(k):
    if k == 2:
        return [((0, 1), (0, 1), (0, 1))]

    def parts(rem, min_p):
        if rem == 0:
            yield ()
            return
        for p in range(min_p, rem + 1):
            if rem - p == 0 or rem - p >= p:
                for tail in parts(rem - p, p):
                    yield (p,) + tail

    seen = set()
    kernels = []
    for pt in parts(k, 3):
        cyc = []
        cur = 0
        for cl in pt:
            for i in range(cl):
                u, v = cur + i, cur + ((i + 1) % cl)
                cyc.append((u, v) if u < v else (v, u))
            cur += cl
        cyc_set = set(cyc)

        def rec(rem_m, acc):
            if rem_m == 0:
                ed = tuple(sorted(cyc + acc))
                if is_3_edge_conn(k, ed):
                    can = canonical_and_auts(k, ed, False)
                    if can not in seen:
                        seen.add(can)
                        kernels.append(can)
                return
            lsb = rem_m & -rem_m
            u = lsb.bit_length() - 1
            rest = rem_m ^ lsb
            tmp = rest
            while tmp:
                vb = tmp & -tmp
                v = vb.bit_length() - 1
                tmp ^= vb
                e = (u, v) if u < v else (v, u)
                if e not in cyc_set:
                    rec(rest ^ vb, acc + [e])

        rec((1 << k) - 1, [])
    return sorted(kernels)


def get_kernel_ineqs(k, edges):
    best_rhs = {}
    u_masks = [(1 << u) | (1 << v) for u, v in edges]
    for um in range(1, 1 << k):
        u_cnt = popcnt(um)
        in_e = [idx for idx, em in enumerate(u_masks) if (em & um) == em]
        f_cnt = len(in_e)
        rhs = 5 - 3 * u_cnt + 2 * f_cnt  # MUT_TAG_X05
        if rhs <= 0:
            continue

        def record_sub(sub_e, r_val):
            if not sub_e or r_val <= 0:
                return
            deg = [0] * k
            fm = 0
            for idx in sub_e:
                a, b = edges[idx]
                deg[a] += 1
                deg[b] += 1
                fm |= 1 << idx
            for v in range(k):
                if ((um >> v) & 1) and deg[v] < 2:
                    return
            if r_val > best_rhs.get(fm, 0):
                best_rhs[fm] = r_val

        record_sub(in_e, rhs)
        if rhs >= 3:
            for d1 in range(f_cnt):
                s1 = [in_e[i] for i in range(f_cnt) if i != d1]
                record_sub(s1, rhs - 2)
                if rhs - 2 >= 3:
                    for d2 in range(d1 + 1, f_cnt):
                        s2 = [in_e[i] for i in range(f_cnt) if i != d1 and i != d2]
                        record_sub(s2, rhs - 4)
    return list(best_rhs.items())


def build_shore_from_kernel(k, ker_edges, load):
    n = k + 5
    nxt = k
    ports = []
    edges = []
    for e_idx, (u, v) in enumerate(ker_edges):
        cur = u
        for _ in range(load[e_idx]):
            pv = nxt
            nxt += 1
            ports.append(pv)
            edges.append((cur, pv))
            cur = pv
        edges.append((cur, v))
    return n, tuple(edges), tuple(ports)


def brute_shore_5_robust(n, edges):
    adj_b = [0] * n
    for u, v in edges:
        adj_b[u] |= 1 << v
        adj_b[v] |= 1 << u
    e_masks = [(1 << u) | (1 << v) for u, v in edges]
    for sm in range(1, 1 << n):
        s_cnt = popcnt(sm)
        if s_cnt < 3:
            continue
        lsb = sm & -sm
        vis = lsb
        todo = lsb
        while todo:
            b = todo & -todo
            todo ^= b
            nb = adj_b[b.bit_length() - 1] & sm & ~vis
            vis |= nb
            todo |= nb
        if vis != sm:
            continue
        e_in = 0
        for em in e_masks:
            if (em & sm) == em:
                e_in += 1
        # Connected set S contains a cycle iff e_in >= s_cnt
        if e_in >= s_cnt and (3 * s_cnt - 2 * e_in) < 5:
            return False
    return True


def is_bridge_safe_pairs(common_pairs):
    if len(common_pairs) >= 3:  # MUT_TAG_X07
        return True
    if len(common_pairs) == 2:
        a0, a1 = common_pairs[0]
        b0, b1 = common_pairs[1]
        if a0 == b0 or a0 == b1 or a1 == b0 or a1 == b1:
            return True
    return False


def verify_target_a_small_fast(bf_univ, fr_univ, cap_bf, cap_fr):
    # Fast check for k=2, 4, 6 (n=7, 9, 11) used both in full run and mutation probes
    exp_ker = {2: 1, 4: 1, 6: 2}
    exp_typ = {2: 1, 4: 4, 6: 25}
    exp_saf = {2: 0, 4: 3, 6: 24}
    brute_checked = 0
    for k in (2, 4, 6):
        ks = gen_kernels(k)
        if len(ks) != exp_ker[k]:
            fail("Small kernel count mismatch at k=" + str(k))
        t_cnt = 0
        s_cnt = 0
        for ker in ks:
            _, auts = canonical_and_auts(k, ker, True)
            ineqs = get_kernel_ineqs(k, ker)
            m = len(ker)
            seen_w = set()
            for comb in combinations_with_replacement(range(m), 5):
                w = [0] * m
                for idx in comb:
                    w[idx] += 1
                wt = tuple(w)
                ok_ineq = True
                for fm, rhs in ineqs:
                    acc = 0
                    tmp = fm
                    while tmp:
                        b = tmp & -tmp
                        tmp ^= b
                        acc += wt[b.bit_length() - 1]
                    if acc < rhs:
                        ok_ineq = False
                        break
                n_v, ed, pr = build_shore_from_kernel(k, ker, wt)
                if ok_ineq != brute_shore_5_robust(n_v, ed):
                    fail("Kernel inequality != brute 5-robustness")
                brute_checked += 1
                can_w = min(tuple(wt[ep[i]] for i in range(m)) for ep in auts)
                if can_w in seen_w or not ok_ineq:
                    continue
                seen_w.add(can_w)
                t_cnt += 1
                n_v, ed, pr = build_shore_from_kernel(k, ker, can_w)
                bf_bb, fr_bb = shore_bf_fr_mitm(n_v, ed, pr, bf_univ, fr_univ)
                if bf_bb != shore_bf_recursive_ref(n_v, ed, pr, bf_univ):
                    fail("MITM BF != recursive reference")
                cp = [
                    PAIRS10[pi]
                    for pi in range(10)
                    if (bf_bb & cap_bf[pi]) == cap_bf[pi]
                    and (fr_bb & cap_fr[pi]) == cap_fr[pi]
                ]
                if not cp:
                    fail("Missing common wire pair at n=" + str(n_v))
                if is_bridge_safe_pairs(cp):
                    s_cnt += 1
        if t_cnt != exp_typ[k] or s_cnt != exp_saf[k]:
            fail("Small type/safe count mismatch at k=" + str(k))
    if len(gen_kernels(8)) != 4:
        fail("k=8 3-edge-connected kernel count != 4")
    if brute_checked != 2847:
        fail("Expected 2847 brute load checks, got " + str(brute_checked))
    return brute_checked


def verify_kernels_and_all_3294_shores(bf_univ, fr_univ, cap_bf, cap_fr):
    brute_checked = verify_target_a_small_fast(bf_univ, fr_univ, cap_bf, cap_fr)
    exp_ker = {2: 1, 4: 1, 6: 2, 8: 4, 10: 14}
    exp_typ = {2: 1, 4: 4, 6: 25, 8: 240, 10: 3024}
    exp_saf = {2: 0, 4: 3, 6: 24, 8: 239, 10: 3020}
    exc_ge11 = []
    theta7_record = None
    k10_multiset = []

    for k in (2, 4, 6, 8, 10):
        ks = gen_kernels(k)
        if len(ks) != exp_ker[k]:
            fail("Kernel count mismatch at k=" + str(k))
        t_cnt = 0
        s_cnt = 0
        for ker in ks:
            _, auts = canonical_and_auts(k, ker, True)
            ineqs = get_kernel_ineqs(k, ker)
            m = len(ker)
            seen_w = set()
            ker_t = 0
            for comb in combinations_with_replacement(range(m), 5):
                w = [0] * m
                for idx in comb:
                    w[idx] += 1
                wt = tuple(w)
                can_w = min(tuple(wt[ep[i]] for i in range(m)) for ep in auts)
                if can_w in seen_w:
                    continue
                seen_w.add(can_w)
                ok_ineq = True
                for fm, rhs in ineqs:
                    acc = 0
                    tmp = fm
                    while tmp:
                        b = tmp & -tmp
                        tmp ^= b
                        acc += can_w[b.bit_length() - 1]
                    if acc < rhs:
                        ok_ineq = False
                        break
                if not ok_ineq:
                    continue
                t_cnt += 1
                ker_t += 1
                n_v, ed, pr = build_shore_from_kernel(k, ker, can_w)
                bf_bb, fr_bb = shore_bf_fr_mitm(n_v, ed, pr, bf_univ, fr_univ)
                cp = []
                cp_mask = 0
                for pi in range(10):
                    if (bf_bb & cap_bf[pi]) == cap_bf[pi] and (
                        fr_bb & cap_fr[pi]
                    ) == cap_fr[pi]:
                        cp.append(PAIRS10[pi])
                        cp_mask |= 1 << pi
                if not cp:
                    fail("No common BF/FR wire pair found")
                if k == 2:
                    theta7_record = (n_v, ed, pr, bf_bb, fr_bb, cp_mask)
                if is_bridge_safe_pairs(cp):
                    s_cnt += 1
                elif n_v >= 11:
                    exc_ge11.append((n_v, bf_bb, fr_bb))
            if k == 10:
                k10_multiset.append(ker_t)
        if t_cnt != exp_typ[k] or s_cnt != exp_saf[k]:
            fail("Type/safe mismatch at k=" + str(k))

    exp_k10 = sorted([16, 21, 84, 134, 529, 0, 113, 118, 118, 1029, 692, 92, 41, 37])
    if sorted(k10_multiset) != exp_k10:
        fail("n=15 14-kernel breakdown multiset mismatch")
    if theta7_record is None:
        fail("Missing 7-vertex theta record")
    _, _, _, t7_bf, t7_fr, t7_mask = theta7_record
    if popcnt(t7_bf) != 26 or popcnt(t7_fr) != 224 or t7_mask != 192:
        fail("7-vertex theta 26/224 or mask 192 mismatch")
    if len(exc_ge11) != 6:
        fail("Expected 6 exceptions at n>=11, got " + str(len(exc_ge11)))
    return brute_checked, theta7_record, exc_ge11


def build_connected_caps(bf_univ, fr_univ):
    # 1) C5 (5v)
    c5_e = ((0, 1), (1, 2), (2, 3), (3, 4), (4, 0))
    c5_p = (0, 1, 2, 3, 4)
    c5_bf, c5_fr = shore_bf_fr_mitm(5, c5_e, c5_p, bf_univ, fr_univ)

    # 2) 7-vertex theta w=(1,2,2)
    n7, th_e, th_p = build_shore_from_kernel(
        2, ((0, 1), (0, 1), (0, 1)), (1, 2, 2)
    )
    th_bf, th_fr = shore_bf_fr_mitm(n7, th_e, th_p, bf_univ, fr_univ)

    # 3) P3 (3v): 0-1-2, ports (0, 0, 1, 2, 2)
    p3_e = ((0, 1), (1, 2))
    p3_p = (0, 0, 1, 2, 2)
    p3_bf, p3_fr = shore_bf_fr_mitm(3, p3_e, p3_p, bf_univ, fr_univ)

    # 4) 11-vertex expanded path: Left K_{2,3} ({0,1}x{2,3,4}), Mid {5}, Right K_{2,3} ({6,7}x{8,9,10})
    ep_e = (
        (0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4),
        (4, 5), (5, 8),
        (6, 8), (6, 9), (6, 10), (7, 8), (7, 9), (7, 10),
    )
    ep_p = (2, 3, 5, 9, 10)
    ep_bf, ep_fr = shore_bf_fr_mitm(11, ep_e, ep_p, bf_univ, fr_univ)
    if ep_bf != p3_bf or ep_fr != p3_fr:
        fail("11-vertex expanded path != P3 signatures")
    if popcnt(p3_bf) != 10 or popcnt(p3_fr) != 72:
        fail("P3 signature count != 10/72")
    return (c5_bf, c5_fr), (th_bf, th_fr), (ep_bf, ep_fr)


def check_joint_cap_dominance(h_bf, h_fr, cap_bf, cap_fr, bf_univ, fr_univ):
    for perm in permutations(range(5)):
        cb, cf = permute_pole_bitboards(cap_bf, cap_fr, perm, bf_univ, fr_univ)
        if (h_bf & cb) == cb and (h_fr & cf) == cf:  # MUT_TAG_X08
            return True
    return False


def verify_bridge_tree_and_6_exceptions(bf_univ, fr_univ, theta7_rec, exc_ge11):
    # 1) Exhaustive Bridge-Tree Disjoint Blocked Pairs check on all labeled trees k=2..5
    tree_configs = 0
    for k in range(2, 6):
        # Prufer sequences of length k-2 over 0..k-1
        seqs = [()] if k == 2 else list(
            tup for tup in _cartesian_repeat(range(k), k - 2)
        )
        for prufer in seqs:
            deg = [1] * k
            for x in prufer:
                deg[x] += 1
            t_edges = []
            ptr = 0
            while ptr < k and deg[ptr] != 1:
                ptr += 1
            leaf = ptr
            for x in prufer:
                t_edges.append((leaf, x))
                deg[leaf] -= 1
                deg[x] -= 1
                if deg[x] == 1 and x < ptr:
                    leaf = x
                else:
                    ptr += 1
                    while ptr < k and deg[ptr] != 1:
                        ptr += 1
                    leaf = ptr
            rem = [v for v in range(k) if deg[v] == 1]
            t_edges.append((rem[0], rem[1]))

            # Precompute side vertex mask for each tree edge removal
            adj = [0] * k
            for u, v in t_edges:
                adj[u] |= 1 << v
                adj[v] |= 1 << u
            side_masks = []
            for u, v in t_edges:
                vis = 1 << u
                todo = 1 << u
                while todo:
                    b = todo & -todo
                    todo ^= b
                    cur = b.bit_length() - 1
                    forbid = (1 << v) if cur == u else 0
                    nb = (adj[cur] & ~forbid) & ~vis
                    vis |= nb
                    todo |= nb
                side_masks.append(vis)

            # Assign each of the 5 ports to a tree vertex such that every bridge has ports on both sides
            for assign in _cartesian_repeat(range(k), 5):
                valid_b = True
                blocked = set()
                for sm in side_masks:
                    p_side = tuple(p for p in range(5) if (sm >> assign[p]) & 1)
                    if len(p_side) == 0 or len(p_side) == 5:
                        valid_b = False
                        break
                    if len(p_side) == 2:
                        blocked.add(p_side)
                    elif len(p_side) == 3:
                        comp = tuple(p for p in range(5) if p not in p_side)
                        blocked.add(comp)
                if not valid_b:
                    continue
                tree_configs += 1
                bl = sorted(blocked)
                if len(bl) > 2:
                    fail("More than 2 blocked pairs on a bridge tree")
                if len(bl) == 2 and (set(bl[0]) & set(bl[1])):
                    fail("Intersecting blocked pairs found on bridge tree")
    if tree_configs != 134970:
        fail("Expected 134970 valid tree-port configs, got " + str(tree_configs))

    # 2) Verify 7-vertex theta is dominated by NO P3 or C5 cap, and all 6 exceptions at n>=11 ARE dominated
    c5_pair, th_pair, ep_pair = build_connected_caps(bf_univ, fr_univ)
    _, _, _, t7_bf, t7_fr, _ = theta7_rec
    if check_joint_cap_dominance(t7_bf, t7_fr, c5_pair[0], c5_pair[1], bf_univ, fr_univ):
        fail("7-vertex theta unexpectedly dominated by C5")
    if check_joint_cap_dominance(t7_bf, t7_fr, ep_pair[0], ep_pair[1], bf_univ, fr_univ):
        fail("7-vertex theta unexpectedly dominated by P3")

    # Synthetic split-lock negative probe: BF holds only for id perm, FR holds only for swapped perm
    p_id = (0, 1, 2, 3, 4)
    p_sw = (1, 0, 2, 3, 4)
    _, sw_fr = permute_pole_bitboards(ep_pair[0], ep_pair[1], p_sw, bf_univ, fr_univ)
    # Find a permutation-asymmetric test using P3 (ports 0,1 vs 2 vs 3,4): swap 1 and 2!
    b_p12, f_p12 = permute_pole_bitboards(
        ep_pair[0], ep_pair[1], (0, 2, 1, 3, 4), bf_univ, fr_univ
    )
    if check_joint_cap_dominance(
        ep_pair[0], f_p12, ep_pair[0], ep_pair[1], bf_univ, fr_univ
    ):
        fail("Joint permutation lock failed to reject split BF/FR permutations")
    _ = (p_id, sw_fr, b_p12)

    exp_sizes = sorted([(11, 35, 266), (13, 46, 364), (15, 47, 346), (15, 48, 372), (15, 52, 375), (15, 46, 368)])
    got_sizes = sorted([(nv, popcnt(bb), popcnt(fb)) for nv, bb, fb in exc_ge11])
    if got_sizes != exp_sizes:
        fail("6 exception BF/FR spectrum mismatch: " + str(got_sizes))

    for nv, bb, fb in exc_ge11:
        ok = False
        # Strict order reduction requires cap order < nv
        for cap_n, (cb, cf) in ((5, c5_pair), (7, th_pair), (11, ep_pair)):
            if cap_n < nv and check_joint_cap_dominance(bb, fb, cb, cf, bf_univ, fr_univ):
                ok = True
                break
        if not ok:
            fail("Exception at n=" + str(nv) + " lacked strictly smaller connected cap")
    return tree_configs


def _cartesian_repeat(seq, r):
    items = tuple(seq)
    res = [()]
    for _ in range(r):
        res = [prev + (x,) for prev in res for x in items]
    return res


def decode_g6(g6_str):
    n = ord(g6_str[0]) - 63
    bits = []
    for ch in g6_str[1:]:
        v = ord(ch) - 63
        for sh in range(5, -1, -1):
            bits.append((v >> sh) & 1)
    edges = []
    idx = 0
    for j in range(1, n):
        for i in range(j):
            if bits[idx]:
                edges.append((i, j))
            idx += 1
    return n, tuple(edges)


def cyclic_5_bonds(n, edges):
    adj = [[] for _ in range(n)]
    for idx, (u, v) in enumerate(edges):
        adj[u].append((v, idx))
        adj[v].append((u, idx))
    parent = [-1] * n
    p_edge = [-1] * n
    order = [0]
    parent[0] = 0
    for u in order:
        for v, ei in adj[u]:
            if parent[v] == -1:
                parent[v] = u
                p_edge[v] = ei
                order.append(v)
    sub_v = [0] * n
    for u in reversed(order):
        sub_v[u] |= 1 << u
        if u != 0:
            sub_v[parent[u]] |= sub_v[u]
    e_end = [(1 << u) | (1 << v) for u, v in edges]
    tree_e_mask = 0
    t_vm = []
    t_cm = []
    for u in range(1, n):
        tree_e_mask |= 1 << p_edge[u]
        vm = sub_v[u]
        cm = 0
        for ei, em in enumerate(e_end):
            t = vm & em
            if t and t != em:
                cm |= 1 << ei
        t_vm.append(vm)
        t_cm.append(cm)
    cotree_mask = ((1 << len(edges)) - 1) ^ tree_e_mask
    cotree_bits = [1 << ei for ei in range(len(edges)) if (cotree_mask >> ei) & 1]
    t_co = [cm & cotree_mask for cm in t_cm]

    adj_b = [0] * n
    for u, v in edges:
        adj_b[u] |= 1 << v
        adj_b[v] |= 1 << u
    full_v = (1 << n) - 1

    def conn_both(vm):
        s = popcnt(vm)
        if s < 5 or (n - s) < 5:
            return False
        for part in (vm, full_v ^ vm):
            lsb = part & -part
            vis = lsb
            todo = lsb
            while todo:
                b = todo & -todo
                todo ^= b
                nb = adj_b[b.bit_length() - 1] & part & ~vis
                vis |= nb
                todo |= nb
            if vis != part:
                return False
        return True

    nt = len(t_vm)
    bonds = []

    def record(vm, cm):
        if popcnt(cm) != 5:  # MUT_TAG_X10
            return
        if conn_both(vm):
            s1 = popcnt(vm)
            s2 = n - s1
            comp = full_v ^ vm
            chosen = vm if (s1 < s2 or (s1 == s2 and vm < comp)) else comp
            bonds.append((chosen, cm))

    for i in range(nt):
        vi, ci = t_vm[i], t_cm[i]
        record(vi, ci)
        for j in range(i + 1, nt):
            vij, cij = vi ^ t_vm[j], ci ^ t_cm[j]
            record(vij, cij)
            for k in range(j + 1, nt):
                record(vij ^ t_vm[k], cij ^ t_cm[k])

    pairs_by_co = {}
    for i in range(nt):
        co_i, vi, ci = t_co[i], t_vm[i], t_cm[i]
        for j in range(i + 1, nt):
            pairs_by_co.setdefault(co_i ^ t_co[j], []).append(
                (i, j, vi ^ t_vm[j], ci ^ t_cm[j])
            )

    for co_l, plist in pairs_by_co.items():
        for b1 in cotree_bits:
            rhs = pairs_by_co.get(co_l ^ b1)
            if rhs:
                for _, j, vl, cl in plist:
                    for k, _, vr, cr in rhs:
                        if j < k:
                            record(vl ^ vr, cl ^ cr)

    for i in range(nt):
        co_i, vi, ci = t_co[i], t_vm[i], t_cm[i]
        for j in range(i + 1, nt):
            co_ij, vij, cij = co_i ^ t_co[j], vi ^ t_vm[j], ci ^ t_cm[j]
            for k in range(j + 1, nt):
                rhs = pairs_by_co.get(co_ij ^ t_co[k])
                if rhs:
                    vijk, cijk = vij ^ t_vm[k], cij ^ t_cm[k]
                    for l_idx, _, vr, cr in rhs:
                        if k < l_idx:
                            record(vijk ^ vr, cijk ^ cr)
    return bonds


def shore_spectrum_from_bond(edges, vm, cm, bf_univ, fr_univ):
    verts = [v for v in range(vm.bit_length()) if (vm >> v) & 1]
    v_map = {v: i for i, v in enumerate(verts)}
    in_e = []
    ports = []
    for ei, (u, v) in enumerate(edges):
        if (cm >> ei) & 1:
            ports.append(v_map[u] if ((vm >> u) & 1) else v_map[v])
        elif ((vm >> u) & 1) and ((vm >> v) & 1):
            in_e.append((v_map[u], v_map[v]))
    bb, fb = shore_bf_fr_mitm(len(verts), tuple(in_e), tuple(ports), bf_univ, fr_univ)
    return len(verts), popcnt(bb), popcnt(fb)


HOG_SNARKS = (
    (
        "Blanusa1",
        "Qs??GODB?E@OOGG@G@@?_C?cO@_",
        20,
        {(5, 16, 145): 8, (7, 26, 224): 8, (9, 18, 167): 4},
    ),
    (
        "Blanusa2",
        "Qs?G?KCA_@@?CgCQC?a?GGCD?G_",
        26,
        {(5, 16, 145): 10, (7, 26, 224): 10, (9, 18, 167): 3, (9, 38, 306): 3},
    ),
    (
        "Loupekine1",
        "Us????@?_P?aA_@O@G?K?OK?OH@?K?_?__?_O??W",
        9,
        {(5, 16, 145): 6, (7, 26, 224): 3},
    ),
    (
        "Loupekine2",
        "Us???CG@?O?`?c?W@G?K?OK?OH@?K?_?__?_O??W",
        9,
        {(5, 16, 145): 6, (7, 26, 224): 3},
    ),
    (
        "Szekeres",
        "qs?GO?G?W??O?H@??_?C???c?H??g???_??_??OG?@????@???@????_???G??A@"
        "??A_????AO??H?????H???@@????E???O????@????????A@????@A?????Q????"
        "?B??????A??????CGA??????A??????O?????PG?????Ga?????AGG?????P?G??"
        "????OC??????__",
        80,
        {(5, 16, 145): 20, (7, 26, 224): 20, (9, 38, 306): 20, (11, 21, 162): 20},
    ),
    (
        "CelminsSwart1",
        "Ys??G?K?_A_GA?@?`O?A???C?GG@_??G?O?PG?W?_GOG??oG??OO?_?_",
        48,
        {
            (5, 16, 145): 12, (7, 26, 224): 10,
            (9, 18, 167): 8, (9, 38, 306): 4,
            (11, 22, 180): 8, (11, 28, 246): 2,
            (13, 32, 264): 4,
        },
    ),
    (
        "CelminsSwart2",
        "Ys?GO?@A??_H?g@??AG?E@A?B???G?@?CO?SO?A`??AC?C?C??@O??A_",
        21,
        {(5, 16, 145): 10, (7, 26, 224): 6, (9, 18, 167): 4, (11, 28, 246): 1},
    ),
    (
        "Goldberg5",
        "gs????????_A???O_G??A??g????O??Gc?CC?AAGC_??S??@O?A@_??@????OC??"
        "??K????CC?@?G??@?C??C???_A????A????Cc???ACC???@OG???I?A????AA???"
        "A?@",
        16,
        {(5, 16, 145): 11, (7, 26, 224): 5},
    ),
)


def verify_c5_petersen_and_snarks(bf_univ, fr_univ, cap_bf, cap_fr):
    (c5_bf, c5_fr), _, (p3_bf, p3_fr) = build_connected_caps(bf_univ, fr_univ)
    if popcnt(c5_bf) != 16 or popcnt(c5_fr) != 145:
        fail("C5 BF/FR count != 16/145")

    sw_miss = []
    for pi in range(10):
        cb, cf = cap_bf[pi], cap_fr[pi]
        if (c5_bf & cb) == cb:
            fail("C5 unexpectedly dominated by star+wire")
        sw_miss.append((popcnt(cb & ~c5_bf), popcnt(cf & ~c5_fr)))  # MUT_TAG_X09
    if sorted(sw_miss) != [(3, 15)] * 5 + [(5, 27)] * 5:
        fail("star+wire missing counts vs C5 mismatch")

    p3_seen = {}
    for perm in permutations(range(5)):
        cb, cf = permute_pole_bitboards(p3_bf, p3_fr, perm, bf_univ, fr_univ)
        p3_seen[(cb, cf)] = (popcnt(cb & ~c5_bf), popcnt(cf & ~c5_fr))
    if len(p3_seen) != 15:
        fail("Expected 15 distinct P3 labelings")
    if sorted(p3_seen.values()) != [(4, 23)] * 5 + [(7, 40)] * 5 + [(9, 57)] * 5:
        fail("P3 missing counts vs C5 mismatch")

    tw_e = (
        (0, 2), (0, 3), (1, 2), (1, 3), (2, 3),
        (4, 5), (5, 6), (6, 4),
    )
    tw_bf, tw_fr = shore_bf_fr_mitm(7, tw_e, (0, 1, 4, 5, 6), bf_univ, fr_univ)
    if popcnt(tw_bf) != 6 or popcnt(tw_fr) != 58:
        fail("triangle+wire BF/FR count != 6/58")
    if (tw_bf & cap_bf[0]) != cap_bf[0] or (tw_fr & cap_fr[0]) != cap_fr[0]:
        fail("triangle+wire does not contain star+wire")

    in_e = ((0, 2), (2, 4), (4, 1), (1, 3), (3, 0))
    in_bf, in_fr = shore_bf_fr_mitm(5, in_e, (0, 1, 2, 3, 4), bf_univ, fr_univ)
    if popcnt(in_bf) != 16 or popcnt(in_fr) != 145:
        fail("Pentagram BF/FR != 16/145")
    if popcnt(c5_bf & in_bf) != 1 or popcnt(c5_fr & in_fr) != 20:
        fail("Petersen outer/inner intersection != 1/20")
    bf_idx = {sig: i for i, sig in enumerate(bf_univ)}
    fr_idx = {sig: i for i, sig in enumerate(fr_univ)}
    if not ((c5_bf & in_bf) >> bf_idx[(1, 2, 4, 8, 16, 31)]) & 1:
        fail("Petersen unique BF common signature mismatch")
    b_fail = bf_idx[(1, 1, 2, 2, 28, 28)]
    f_fail = fr_idx[(1, 1, 2)]
    if not (((c5_bf >> b_fail) & 1) and not ((in_bf >> b_fail) & 1)):
        fail("Petersen BF failure witness mismatch")
    if not (((c5_fr >> f_fail) & 1) and not ((in_fr >> f_fail) & 1)):
        fail("Petersen FR failure witness mismatch")

    pet_edges = tuple(
        [(i, (i + 1) % 5) for i in range(5)]
        + [(5 + i, 5 + ((i + 2) % 5)) for i in range(5)]
        + [(i, 5 + i) for i in range(5)]
    )
    pet_bonds = cyclic_5_bonds(10, pet_edges)
    if len(pet_bonds) != 6:
        fail("Petersen cyclic 5-bond count != 6")
    for vm, cm in pet_bonds:
        if shore_spectrum_from_bond(pet_edges, vm, cm, bf_univ, fr_univ) != (5, 16, 145):
            fail("Petersen bond shore spectrum != 5:16/145")

    for fk, exp_c in ((5, 1), (7, 0)):
        fe = []
        for i in range(fk):
            a, b, c, d = 4 * i, 4 * i + 1, 4 * i + 2, 4 * i + 3
            fe += [(a, b), (a, c), (a, d), (b, 4 * ((i + 1) % fk) + 1)]
            if i + 1 < fk:
                fe += [(c, 4 * (i + 1) + 2), (d, 4 * (i + 1) + 3)]
            else:
                fe += [(c, 3), (d, 2)]
        fb_list = cyclic_5_bonds(4 * fk, tuple(fe))
        if len(fb_list) != exp_c:
            fail("Flower J" + str(fk) + " cyclic 5-bond mismatch")
        if fk == 5:
            vm0, cm0 = fb_list[0]
            if shore_spectrum_from_bond(tuple(fe), vm0, cm0, bf_univ, fr_univ) != (5, 16, 145):
                fail("Flower J5 shore spectrum != 5:16/145")

    for name, g6, exp_cnt, exp_spec in HOG_SNARKS:
        gn, ge = decode_g6(g6)
        bonds = cyclic_5_bonds(gn, ge)
        if len(bonds) != exp_cnt:
            fail(name + " cyclic 5-bond count mismatch: " + str(len(bonds)))
        spec = {}
        for vm, cm in bonds:
            key = shore_spectrum_from_bond(ge, vm, cm, bf_univ, fr_univ)
            spec[key] = spec.get(key, 0) + 1
        if spec != exp_spec:
            fail(name + " smaller-shore spectrum mismatch: " + str(spec))


# ==============================================================================
# TARGET B (erdos699_double_sided): Erdos #699 Cubic Band, Krawtchouk, 4n < j^2 & Patches
# ==============================================================================

CERT_8 = (
    (7, 0, -45307239159924000), (6, 0, 1755579230549778375),
    (5, 6, -17858314980563400), (5, 4, 207177133790576250),
    (5, 2, -446664674674493100), (5, 0, -28261272588389379000),
    (4, 8, 9380621818655325), (4, 6, 255941294661964800),
    (4, 4, -4042001608315139700), (4, 2, 9437248377615233700),
    (4, 0, 245823245409446869500), (3, 12, -49387363412940),
    (3, 10, 592266036005280), (3, 8, -173983043077542720),
    (3, 6, -832908689103891960), (3, 4, 29428873763726891160),
    (3, 2, -76918664665463080320), (3, 0, -1250102666663509050000),
    (2, 14, 11258345070180), (2, 12, 211598517515490),
    (2, 10, 824198067905940), (2, 8, 1094048497159202295),
    (2, 6, -2741674840530169320), (2, 4, -97582179583072316160),
    (2, 2, 301323505165201357200), (2, 0, 3720037788245888424000),
    (1, 18, -4841461888), (1, 16, -145647292098),
    (1, 14, -96444888973656), (1, 12, 1269958320699314),
    (1, 10, -50077698279352044), (1, 8, -2599587516966968334),
    (1, 6, 17817274089263073008), (1, 4, 142193693873628478368),
    (1, 2, -567707190008776801920), (1, 0, -5998925849103163872000),
    (0, 20, 290379222), (0, 18, 995884168),
    (0, 16, 1629071948145), (0, 14, 180453478005276),
    (0, 12, -5309877617378612), (0, 10, 158518842650284344),
    (0, 8, 1472594608771768776), (0, 6, -20220783407852266688),
    (0, 4, -72013398953722390656), (0, 2, 418576826670729350400),
    (0, 0, 4041923034699648000000),
)

CERT_14 = (
    (7, 0, -135135), (6, 2, 945945), (6, 0, 5675670),
    (5, 4, -945945), (5, 2, -35945910), (5, 0, -94594500),
    (4, 6, 315315), (4, 4, 31531500), (4, 2, 530990460), (4, 0, 794593800),
    (3, 8, -45045), (3, 6, -8828820), (3, 4, -394774380),
    (3, 2, -3838915080), (3, 0, -3511347840),
    (2, 10, 3003), (2, 8, 990990), (2, 6, 87531444),
    (2, 4, 2289246960), (2, 2, 13957751808), (2, 0, 7628100480),
    (1, 12, -91), (1, 10, -46046), (1, 8, -6894888),
    (1, 6, -360087728), (1, 4, -6024194176), (1, 2, -23085369216),
    (1, 0, -6227020800), (0, 14, 1), (0, 12, 728),
    (0, 10, 168168), (0, 8, 15027584), (0, 6, 510205696),
    (0, 4, 5561407488), (0, 2, 12174658560),
)

CERT_20 = (
    (11, 0, 4583103525), (9, 2, -4789343183625), (9, 0, -21173938285500),
    (8, 6, -50414138775), (8, 4, 7814191510125), (8, 2, 400590746706150),
    (8, 0, 1088945397540000), (7, 8, 43212118950), (7, 6, -604969665300),
    (7, 4, -601339847308200), (7, 2, -14254640950750200),
    (7, 0, -26543649034702800), (6, 10, -13443770340),
    (6, 8, -1814908995900), (6, 6, 186895295266680),
    (6, 4, 19431760087139400), (6, 2, 281476575390170160),
    (6, 0, 378081842025888000), (5, 12, 2036934900),
    (5, 10, 660985375050), (5, 8, 12771581823000),
    (5, 6, -6755942721528000), (5, 4, -342499229190518400),
    (5, 2, -3371474459127574800), (5, 0, -3342642924813192000),
    (4, 14, -167879250), (4, 12, -94717472850),
    (4, 10, -11628861344100), (4, 8, 504448673929200),
    (4, 6, 113857173137307600), (4, 4, 3576103602952280400),
    (4, 2, 25121136063445884000), (4, 0, 18416244563196480000),
    (3, 16, 7834365), (3, 14, 6737553900), (3, 12, 1631992241880),
    (3, 10, 77929055404200), (3, 8, -11632697299903680),
    (3, 6, -1049249186526340800), (3, 4, -22436511589732141440),
    (3, 2, -114564042761121676800), (3, 0, -60710999957825817600),
    (2, 18, -204820), (2, 16, -249207420), (2, 14, -96122435640),
    (2, 12, -12593780038840), (2, 10, 26135543113680),
    (2, 8, 100852208004387840), (2, 6, 5370644023107587840),
    (2, 4, 81509015905708849920), (2, 2, 300492926024759677440),
    (2, 0, 107549474398958592000), (1, 20, 2772), (1, 18, 4542615),
    (1, 16, 2531171412), (1, 14, 569965722480),
    (1, 12, 40207279144032), (1, 10, -2394082452041280),
    (1, 8, -397876920116594688), (1, 6, -14110587059659453440),
    (1, 4, -153625638294199830528), (1, 2, -392350535102744064000),
    (1, 0, -76636413257564160000), (0, 22, -15), (0, 20, -31955),
    (0, 18, -24271170), (0, 16, -8145181440),
    (0, 14, -1158192728000), (0, 12, -31141154553600),
    (0, 10, 7065591068152320), (0, 8, 586382571141283840),
    (0, 6, 14508772479614730240), (0, 4, 111142038892899041280),
    (0, 2, 173824885928042496000),
)


def build_spf(limit):
    spf = list(range(limit + 1))
    p = 2
    while p * p <= limit:
        if spf[p] == p:
            for q in range(p * p, limit + 1, p):
                if spf[q] == q:
                    spf[q] = p
        p += 1
    primes = [x for x in range(2, limit + 1) if spf[x] == x]
    return spf, primes


def pi_upto(x, primes):
    c = 0
    for p in primes:
        if p > x:
            break
        c += 1
    return c


def reconstruct_cert14_integer():
    # Clean-room fraction-free integer Gaussian elimination for (i=14, m=8, v=1, d=7)
    mons = []
    for a in range(7):
        for b in range(0, 16, 2):
            if 3 * a + b < 21:
                mons.append((a, b))
    n_u = len(mons)
    rows = []
    # Symmetry in u (-u gives same value for even b), so u in >=0 gives 55 equations
    for s in range(3, 14):
        for u in range(-s, s + 1, 2):
            if u < 0:
                continue
            row = [((s ** a) * (u ** b)) for a, b in mons]
            # RHS for leading term c_{7,0} = -135135 -> -(-135135) * s^7 = 135135 * s^7
            row.append(135135 * (s ** 7))
            rows.append(row)

    piv_row = 0
    piv_cols = []
    for col in range(n_u):
        sel = -1
        for r in range(piv_row, len(rows)):
            if rows[r][col] != 0:
                sel = r
                break
        if sel == -1:
            fail("Unexpected nullity in i=14 certificate system")
        rows[piv_row], rows[sel] = rows[sel], rows[piv_row]
        piv_cols.append(col)
        pv = rows[piv_row][col]
        for r in range(len(rows)):
            if r != piv_row and rows[r][col] != 0:
                rv = rows[r][col]
                g = math.gcd(abs(pv), abs(rv))
                mp = pv // g
                mr = rv // g
                for c in range(n_u + 1):
                    rows[r][c] = rows[r][c] * mp - rows[piv_row][c] * mr
                rg = 0
                for c in range(n_u + 1):
                    rg = math.gcd(rg, abs(rows[r][c]))
                if rg > 1:
                    for c in range(n_u + 1):
                        rows[r][c] //= rg
        piv_row += 1

    out = [(7, 0, -135135)]
    for r_idx, col in enumerate(piv_cols):
        pv = rows[r_idx][col]
        rhs = rows[r_idx][n_u]
        if rhs % pv != 0:
            fail("Non-integer coefficient in reconstructed CERT_14")
        val = rhs // pv
        if val != 0:
            a, b = mons[col]
            out.append((a, b, val))
    out.sort(reverse=True)
    return tuple(out)


def verify_wheel_prefix_and_certs(primes):
    # 1) Mod-30 wheel check
    wheel = (1, 7, 11, 13, 17, 19, 23, 29)
    for r in range(30):
        v_r = sum(1 for w in wheel if w <= r)
        if not (15 * v_r - 4 * r <= 14):  # MUT_TAG_X11
            fail("Mod-30 wheel bound violated at r=" + str(r))
    for i in range(35, 500):
        if 15 * pi_upto(i - 1, primes) > 4 * i + 40:
            fail("15*pi(i-1) <= 4i+40 violated")
    for i in range(26, 500):
        m = i - pi_upto(i - 1, primes)
        if 3 * m < 2 * i - 1:
            fail("3m >= 2i-1 violated at i=" + str(i))

    # 2) Parity prefix sieve on 4 <= i <= 25
    if 16 * fact_int(25) >= (1 << 90):
        fail("16 * 25! < 2^90 failed")
    uncovered = []
    for i in range(4, 26):
        m = i - pi_upto(i - 1, primes)
        if 3 * m >= 2 * i - 1:
            continue
        # Construct exact maximal subset T_max subseteq {0..i-1} avoiding 3*t >= s + 1
        t_max = []
        cnt_par = [0, 0]
        for s in range(i):
            par = s & 1
            t_try = cnt_par[par] + 1
            if not (3 * t_try >= s + 1):  # MUT_TAG_X12
                t_max.append(s)
                cnt_par[par] = t_try
        cap_formula = ((i - 1) // 3) + ((i - 2) // 3)
        if len(t_max) >= m:
            if len(t_max) != cap_formula:
                fail("Extremal prefix-free size != floor((i-1)/3)+floor((i-2)/3)")
            if 0 in t_max or 1 in t_max or 2 in t_max:
                fail("0, 1, or 2 unexpectedly in prefix-free T_max")
            uncovered.append(i)
    if uncovered != [8, 14, 20]:
        fail("Parity prefix uncovered set != [8, 14, 20]: " + str(uncovered))

    # 3) Reconstruct CERT_14 from scratch and verify all 3 certificates (393 Taylor eqs)
    if reconstruct_cert14_integer() != CERT_14:
        fail("Clean-room reconstructed CERT_14 != CERT_14")

    specs = (
        (8, 4, 2, 7, 47, -45307239159924000, 30, 90, CERT_8, False),
        (14, 8, 1, 7, 35, -135135, 99, 99, CERT_14, True),
        (20, 12, 1, 11, 74, 4583103525, 204, 204, CERT_20, True),
    )
    tot_eqs = 0
    for i_v, m_v, v_m, d_v, n_terms, lead_c, exp_nodes, exp_eqs, cert, strict_w in specs:
        if len(cert) != n_terms or d_v != m_v * v_m - 1:
            fail("Cert metadata mismatch at i=" + str(i_v))
        lead_found = [c for a, b, c in cert if (a, b) == (d_v, 0)]
        if lead_found != [lead_c]:
            fail("Leading X^d coeff mismatch at i=" + str(i_v))
        for a, b, c in cert:
            if c == 0 or (b & 1) != 0:
                fail("Zero coeff or odd H power in cert")
            if (a, b) != (d_v, 0):
                if a >= d_v or 3 * a + b > 3 * d_v:
                    fail("Weighted degree bound exceeded")
                if strict_w and 3 * a + b >= 3 * d_v:
                    fail("Strict weighted degree bound violated")

        nodes = 0
        eqs = 0
        for s in range(3, i_v):
            for u in range(-s, s + 1, 2):
                nodes += 1
                for k_d in range(v_m):
                    for l_d in range(v_m - k_d):
                        eqs += 1
                        acc = 0
                        for a, b, c in cert:
                            if a >= k_d and b >= l_d:
                                w_kl = comb_int(a, k_d) * comb_int(b, l_d)  # MUT_TAG_X13
                                acc += c * w_kl * (s ** (a - k_d)) * (u ** (b - l_d))
                        if acc != 0:
                            fail("Non-zero Taylor derivative at i=" + str(i_v))
        if nodes != exp_nodes or eqs != exp_eqs:
            fail("Node/equation count mismatch at i=" + str(i_v))
        tot_eqs += eqs

        # Exact integer-cleared bounds E < B and (2^90 * i^3)^(mv - d) > 2^(mv)*((i-1)!)^v*(B+E)
        max_exp = 0
        for a, b, _ in cert:
            if (a, b) != (d_v, 0):
                e_sh0 = 30 * (b if b > 0 else 3)
                if e_sh0 > max_exp:
                    max_exp = e_sh0
        scale = 1 << max_exp
        b_scaled = abs(lead_c) * scale
        e_scaled = 0
        for a, b, c in cert:
            if (a, b) != (d_v, 0):
                e_sh = 30 * (b if b > 0 else 3)  # MUT_TAG_X14
                e_scaled += abs(c) * (1 << (max_exp - e_sh))
        if not (e_scaled < b_scaled):
            fail("E < B failed at i=" + str(i_v))
        lhs = ((1 << 90) * (i_v ** 3)) ** (m_v * v_m - d_v) * scale
        rhs = (1 << (m_v * v_m)) * (fact_int(i_v - 1) ** v_m) * (b_scaled + e_scaled)
        if not (lhs > rhs):
            fail("Contradiction margin inequality failed at i=" + str(i_v))

    if tot_eqs != 393:
        fail("Expected 393 Taylor equations, got " + str(tot_eqs))
    return tot_eqs


def poly_add(p, q):
    out = dict(p)
    for k, v in q.items():
        nv = out.get(k, 0) + v
        if nv == 0:
            out.pop(k, None)
        else:
            out[k] = nv
    return out


def poly_mul_mon(p, da, db, coeff):
    if coeff == 0:
        return {}
    return {(a + da, b + db): v * coeff for (a, b), v in p.items()}


def build_krawtchouk_polys(max_r):
    # P_0 = 1, P_1 = H, P_{r+1} = H*P_r - r*(X - r + 1)*P_{r-1}
    polys = [{(0, 0): 1}, {(0, 1): 1}]
    for r in range(1, max_r):
        t1 = poly_mul_mon(polys[r], 0, 1, 1)
        t2 = poly_mul_mon(polys[r - 1], 1, 0, -r)
        t3 = poly_mul_mon(polys[r - 1], 0, 0, r * (r - 1))  # MUT_TAG_X15
        polys.append(poly_add(poly_add(t1, t2), t3))
    return polys


def eval_bivar(poly, x_val, h_val):
    acc = 0
    for (a, b), c in poly.items():
        acc += c * (x_val ** a) * (h_val ** b)
    return acc


def verify_krawtchouk_and_sqrt_band(spf, primes):
    polys = build_krawtchouk_polys(40)

    # 1) 21,318 dual-column node vanishings for i = 2..39
    zero_checks = 0
    for i in range(2, 40):
        pi_p = polys[i]
        pi1_p = polys[i + 1]
        for s in range(i):
            for r0 in range(s + 1):
                u = s - 2 * r0
                if eval_bivar(pi_p, s, u) != 0 or eval_bivar(pi1_p, s, u) != 0:
                    fail("Krawtchouk node vanishing failed at i=" + str(i))
                zero_checks += 2
    if zero_checks != 21318:
        fail("Expected 21318 dual-column node checks, got " + str(zero_checks))

    # 2) Generating function & dual-column Q | P_k(n,h)//k! (including p=i+1 boundary test)
    q_transfers = 0
    for n in range(6, 46):
        for i in range(2, min(12, n // 2)):
            cni = comb_int(n, i)
            # Factor cni via primes up to n; Q_transfer excludes p <= i+1 AND primes dividing C(n,j)
            p_pows = []
            tmp = cni
            for p in primes:
                if p > n or tmp == 1:
                    break
                if tmp % p == 0:
                    pe = 1
                    while tmp % p == 0:
                        tmp //= p
                        pe *= p
                    if p > i + 1:  # MUT_TAG_X16
                        p_pows.append((p, pe))
            for j in range(i + 1, n // 2 + 1):
                h = n - 2 * j
                p_i = eval_bivar(polys[i], n, h)
                p_i1 = eval_bivar(polys[i + 1], n, h)
                if p_i == 0 and p_i1 == 0:
                    fail("Simultaneous vanishing of P_i and P_{i+1}")
                fi = fact_int(i)
                fi1 = fact_int(i + 1)
                if p_i % fi != 0 or p_i1 % fi1 != 0:
                    fail("P_k(n,h) not divisible by k!")
                # Q_sub = product of prime powers p^e || C(n,i) with p > i+1 and p \nmid C(n,j)
                q_sub = 1
                cnj = comb_int(n, j)
                for p, pe in p_pows:
                    if cnj % p != 0:
                        q_sub *= pe
                if q_sub > 1:
                    q_transfers += 1
                    if (p_i // fi) % q_sub != 0 or (p_i1 // fi1) % q_sub != 0:
                        fail("Q_sub failed to divide P_k(n,h)//k!")
    if q_transfers < 500:
        fail("Too few non-trivial Q transfer instances")

    # 3) 20 even columns P_{2d} (d = 1..20): weighted degree 2a+b <= 2d and closed form at H=0
    for d in range(1, 21):
        p2d = polys[2 * d]
        for (a, b), c in p2d.items():
            if c == 0 or 2 * a + b > 2 * d:
                fail("Weighted degree 2a+b <= 2d violated at d=" + str(d))
        # Build (-1)^d * (2d-1)!! * prod_{u=1}^d (X - 2u + 2)
        dfact = 1
        for odd in range(1, 2 * d, 2):
            dfact *= odd
        sign = -1 if (d & 1) else 1  # MUT_TAG_X17
        uni = {0: sign * dfact}
        for u in range(1, d + 1):
            sh = -2 * u + 2
            nxt = {}
            for deg_x, cv in uni.items():
                nxt[deg_x + 1] = nxt.get(deg_x + 1, 0) + cv
                if sh != 0:
                    nxt[deg_x] = nxt.get(deg_x, 0) + cv * sh
            uni = {k_x: v_x for k_x, v_x in nxt.items() if v_x != 0}
        got_h0 = {a: c for (a, b), c in p2d.items() if b == 0}
        if got_h0 != uni:
            fail("P_{2d}(X, 0) closed form mismatch at d=" + str(d))

    # 4) Square-root band critical set {4..9} and I = 2^112 integer exponent check
    tight_sqrt = [
        i for i in range(4, 250)
        if (i - pi_upto(i - 1, primes)) == ((i + 1) // 2)
    ]
    if tight_sqrt != [4, 5, 6, 7, 8, 9] or comb_int(9, 2) != 36:
        fail("Square-root tight BEG index set != [4..9]")
    i_big = 1 << 112
    # Using log(2) > 1/2 -> 112*log(2) >= 56 -> pi(i+1) <= 7*(i+1)/56 = (i+1)//8 <= i//4
    if 7 * (i_big + 1) > 56 * (i_big // 4):
        fail("I = 2^112 threshold pi(i+1) <= i/4 check failed")
    if 3 * (i_big - (i_big // 4)) < 2 * (i_big + 1):
        fail("I = 2^112 exponent >= 2/3 check failed")
    _ = spf
    return zero_checks, q_transfers


def lucas_divides_binom(n, j, p):
    nn, jj = n, j
    while jj > 0:
        if (jj % p) > (nn % p):  # MUT_TAG_X19
            return True
        nn //= p
        jj //= p
    return False


def run_quarter_modular_sieve():
    mod_m = {2: 128, 3: 27, 5: 25, 7: 49}
    cfg = ((4, (2, 3), 3), (6, (2, 3, 5), 10), (8, (2, 3, 5, 7), 31))
    out_periods = {}
    out_surv = {}
    for i_val, ps, k_max in cfg:
        periods = []
        pow_residues = {}
        for p in ps:
            mod_prod = 1
            for q in ps:
                if q != p:
                    mod_prod *= mod_m[q]
            seen = []
            cur = 1
            while True:
                cur = (cur * p) % mod_prod
                if cur in seen:
                    break
                seen.append(cur)
            periods.append(len(seen))
            pow_residues[p] = tuple(seen)
        out_periods[i_val] = tuple(periods)

        # Enumerate k vectors with gcd(k_p, p) == 1 and prod k_p <= k_max
        k_vecs = []

        def gen_k(idx, prod_so_far, acc):
            if idx == len(ps):
                k_vecs.append(tuple(acc))
                return
            p = ps[idx]
            lim = k_max // prod_so_far
            for kv in range(1, lim + 1):
                if kv % p != 0:
                    gen_k(idx + 1, prod_so_far * kv, acc + [kv])

        gen_k(0, 1, [])

        # Enumerate offset vectors d with d_2 = 0 and max(d) - min(d) <= i_val - 1
        d_vecs = []
        rng = range(-(i_val - 1), i_val)
        for rest in _cartesian_repeat(rng, len(ps) - 1):
            dv = (0,) + rest
            if max(dv) - min(dv) <= i_val - 1:  # MUT_TAG_X18
                d_vecs.append(dv)

        # Precompute achievable residue tuples mod (M_q : q != p) for each (p, kp)
        achievable = {}
        for p_idx, p in enumerate(ps):
            other_m = [mod_m[q] for q_idx, q in enumerate(ps) if q_idx != p_idx]
            distinct_kps = sorted(set(kv[p_idx] for kv in k_vecs))
            for kp in distinct_kps:
                s_tup = set()
                for r_pow in pow_residues[p]:
                    val = kp * r_pow
                    s_tup.add(tuple(val % mq for mq in other_m))
                achievable[(p_idx, kp)] = s_tup

        surv = []
        # Check rarest prime p_idx reversed (p=7 period 144 first!)
        rev_p = list(reversed(range(len(ps))))
        for dv in d_vecs:
            need_by_p = []
            for p_idx in range(len(ps)):
                dp = dv[p_idx]
                need_by_p.append(
                    tuple(
                        (dp - dv[q_idx]) % mod_m[q]
                        for q_idx, q in enumerate(ps)
                        if q_idx != p_idx
                    )
                )
            for kv in k_vecs:
                all_p_ok = True
                for p_idx in rev_p:
                    if need_by_p[p_idx] not in achievable[(p_idx, kv[p_idx])]:
                        all_p_ok = False
                        break
                if all_p_ok:
                    surv.append((kv, dv))
        surv.sort()
        out_surv[i_val] = tuple(surv)

    if out_periods[4] != (18, 32):
        fail("i=4 periods != (18, 32)")
    if out_periods[6] != (180, 160, 288):
        fail("i=6 periods != (180, 160, 288)")
    if out_periods[8] != (1260, 3360, 2016, 144):
        fail("i=8 periods != (1260, 3360, 2016, 144)")
    exp_s4 = (((1, 1), (0, 1)), ((1, 2), (0, 2)), ((3, 1), (0, 3)))
    exp_s6 = (((1, 1, 6), (0, -5, -2)),)
    if out_surv[4] != exp_s4 or out_surv[6] != exp_s6 or out_surv[8] != ():
        fail("Modular period sieve survivors mismatch: " + str(out_surv))
    return out_periods, out_surv


def active_large_part_and_good(n, i, j, spf):
    v_val = 1
    good = False
    for s in range(i):
        x = n - s
        while x > 1:
            p = spf[x]
            e = 0
            while x % p == 0:
                x //= p
                e += 1
            if p > i:
                v_val *= p ** e
                if not good and lucas_divides_binom(n, j, p):
                    good = True
            elif p == i and e >= 2:  # MUT_TAG_X20
                v_val *= p ** (e - 1)
                if not good and lucas_divides_binom(n, j, p):
                    good = True
    return v_val, good


def verify_upper_edge_small_probe(spf, primes):
    # Fast probe for mutation suite: modular sieve + boundary triples + j<=12 patch
    run_quarter_modular_sieve()
    for i in range(3, 200):
        p_c = pi_upto(i - 1, primes)
        if i not in (4, 6, 8) and 9 * p_c > 4 * i:
            fail("pi(i-1) <= 4i/9 failed")
        if i not in (4, 6, 8, 9) and 7 * p_c > 3 * i:
            fail("pi(i-1) <= 3i/7 failed")
    # Probe (10, 3, 5): C(10,3)=120 (3^1||10-1? No: slots 10,9,8 -> 3^2||9 so e=2 active! V=3*5=15, C(10,5)=252, gcd=3)
    # And probe (14, 3, 6): slots 14, 13, 12 -> 3^1||12 (e=1 INACTIVE!), C(14,3)=364=4*7*13 (3 \nmid 364!), V=7*13=91!
    v14, g14 = active_large_part_and_good(14, 3, 6, spf)
    if v14 != 91 or not g14:
        fail("Inactive p=i e=1 boundary probe (14,3,6) failed: V=" + str(v14))
    if active_large_part_and_good(6, 5, 3, spf)[1]:
        fail("Inactive p=i=5 e=1 falsely marked good on (6,5,3)")
    # Probe Lucas equal-digit non-divisibility: p=5, n=6 (11_5), j=1 (01_5) -> C(6,1)=6 not div by 5!
    if lucas_divides_binom(6, 1, 5):
        fail("Lucas falsely divided C(6,1) by 5")


def verify_upper_edge_and_patches(spf, primes):
    verify_upper_edge_small_probe(spf, primes)

    # 1) Full 118,141 half-square patch: j <= 31, 2n >= j^2, n <= j^2, 1 <= i < j <= n//2
    cnt_half = 0
    for j in range(2, 32):
        n_lo = max(2 * j, (j * j + 1) // 2)
        n_hi = j * j
        for n in range(n_lo, n_hi + 1):
            for i in range(1, j):
                cnt_half += 1
                _, good = active_large_part_and_good(n, i, j, spf)
                if not good:
                    fail("Bad triple in 118,141 patch")
    if cnt_half != 118141:
        fail("Half-square patch count != 118141: " + str(cnt_half))

    # 2) Full 481,855 quarter-square patch: j <= 256, 4n >= j^2, n <= j^2 (n < 4100 if i in {4,6,8})
    pi_arr = [0] * 260
    i_arr = [1] * 260
    for idx in range(1, 260):
        pi_arr[idx] = pi_upto(idx, primes)
        val = idx
        ip = 1
        for p in primes:
            if p >= idx:
                break
            while val % p == 0:
                val //= p
                ip *= p
        i_arr[idx] = ip

    cnt_quarter = 0
    v_surv = []
    for j in range(4, 257):
        n_lo = max(2 * j, (j * j + 3) // 4)
        n_hi = j * j
        for i in range(3, j):
            exp_n = i - pi_arr[i - 1]
            i_fac = i_arr[i]
            j_pow = j ** i
            hi = 4099 if (i in (4, 6, 8) and n_hi >= 4100) else n_hi
            for n in range(n_lo, hi + 1):
                if i_fac * (n ** exp_n) >= j_pow:
                    break
                cnt_quarter += 1
                v_val, good = active_large_part_and_good(n, i, j, spf)
                if not good:
                    fail("Bad triple in 481,855 patch")
                if comb_int(j, i) % v_val == 0:
                    v_surv.append((n, i, j, v_val, math.gcd(v_val, comb_int(n, j))))
    if cnt_quarter != 481855:
        fail("Quarter-square patch count != 481855: " + str(cnt_quarter))
    if v_surv != [(16, 3, 7, 35, 5)]:
        fail("Quarter-square V|C(j,i) survivor != [(16,3,7,35,5)]: " + str(v_surv))

    # 3) Verify all 8 witness points in Target B Section 7
    spf_big, _ = build_spf(150000)
    witnesses = (
        (18722, 3, 194, 37),
        (146073, 4, 541, 79),
        (146073, 5, 542, 79),
        (146073, 6, 542, 79),
        (146073, 8, 541, 367),
        (10287, 14, 140, 857),
        (17280, 20, 182, 2879),
        (10, 3, 5, 3),
    )
    for n, i, j, exp_pmax in witnesses:
        pmax = 1
        for s in range(i):
            x = n - s
            while x > 1:
                p = spf_big[x]
                e = 0
                while x % p == 0:
                    x //= p
                    e += 1
                if p > i or (p == i and e >= 2):
                    if lucas_divides_binom(n, j, p) and p > pmax:
                        pmax = p
                elif p < i:
                    # check Kummer carries on C(n,i) and C(n,j) only if needed
                    if lucas_divides_binom(n, i, p) and lucas_divides_binom(n, j, p):
                        if p > pmax:
                            pmax = p
        if pmax != exp_pmax:
            fail("Section 7 witness P^+(G) mismatch on " + str((n, i, j)))
    return cnt_half, cnt_quarter


# ==============================================================================
# SELF-HYGIENE AST AUDIT & 20 REAL EXECUTABLE SOURCE MUTATION NEGATIVE CONTROLS
# ==============================================================================


def verify_source_hygiene(script_path):
    raw = open(script_path, "rb").read()
    if raw.startswith(b"\xef\xbb\xbf"):
        fail("UTF-8 BOM detected")
    if b"\r" in raw:
        fail("CR byte detected (must be pure LF)")
    lines = raw.split(b"\n")
    max_line_b = max(len(ln) for ln in lines)
    if max_line_b > 240:
        fail("Line exceeds 240 UTF-8 bytes: " + str(max_line_b))
    src = raw.decode("utf-8")
    tree = ast.parse(src, filename=script_path, feature_version=(3, 9))
    match_cls = getattr(ast, "Match", None)
    for node in ast.walk(tree):
        if isinstance(node, ast.Assert):
            fail("ast.Assert forbidden")
        if match_cls is not None and isinstance(node, match_cls):
            fail("ast.Match forbidden")
        if isinstance(node, ast.Div):
            fail("ast.Div (float division /) forbidden")
        if isinstance(node, ast.Attribute) and node.attr == "bit_count":
            fail("int.bit_count forbidden in Python 3.9")
        if isinstance(node, ast.Constant) and type(node.value).__name__ in ("float", "complex"):
            fail("Float/complex literal forbidden")
        if isinstance(node, ast.Name) and node.id in ("float", "complex"):
            fail("float/complex builtin forbidden")
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow):
            rhs = node.right
            if isinstance(rhs, ast.UnaryOp) and isinstance(rhs.op, ast.USub):
                fail("Negative power exponent forbidden")
    return len(raw), len(lines) - (1 if lines[-1] == b"" else 0), max_line_b, src


def run_probe_a_core(ns):
    bf_u, fr_u = ns["build_universes"]()
    cb, cf = ns["build_abstract_wire_star_caps"](bf_u, fr_u)
    ns["verify_caps_and_realizations"](bf_u, fr_u, cb, cf)
    ns["verify_target_a_small_fast"](bf_u, fr_u, cb, cf)


def run_probe_a_ext(ns):
    bf_u, fr_u = ns["build_universes"]()
    cb, cf = ns["build_abstract_wire_star_caps"](bf_u, fr_u)
    n7, e7, p7 = ns["build_shore_from_kernel"](2, ((0, 1), (0, 1), (0, 1)), (1, 2, 2))
    b7, f7 = ns["shore_bf_fr_mitm"](n7, e7, p7, bf_u, fr_u)
    t7 = (n7, e7, p7, b7, f7, 192)
    # Include the n=11 K_{3,3} exception shore load (0,0,1,0,2,2,0,0,0)
    k33 = ((0, 3), (0, 4), (0, 5), (1, 3), (1, 4), (1, 5), (2, 3), (2, 4), (2, 5))
    n11, e11, p11 = ns["build_shore_from_kernel"](6, k33, (0, 0, 1, 0, 2, 2, 0, 0, 0))
    b11, f11 = ns["shore_bf_fr_mitm"](n11, e11, p11, bf_u, fr_u)
    # Only verify split-lock, theta7, and n=11 exception dominance + C5/Petersen
    c5_p, th_p, ep_p = ns["build_connected_caps"](bf_u, fr_u)
    _, f_p12 = ns["permute_pole_bitboards"](
        ep_p[0], ep_p[1], (0, 2, 1, 3, 4), bf_u, fr_u
    )
    if ns["check_joint_cap_dominance"](ep_p[0], f_p12, ep_p[0], ep_p[1], bf_u, fr_u):
        ns["fail"]("Split lock accepted")
    if not ns["check_joint_cap_dominance"](b11, f11, th_p[0], th_p[1], bf_u, fr_u):
        ns["fail"]("n=11 exception failed")
    _ = (t7, c5_p)
    ns["verify_c5_petersen_and_snarks"](bf_u, fr_u, cb, cf)


def run_probe_b_certs(ns, spf, primes):
    _ = spf
    ns["verify_wheel_prefix_and_certs"](primes)


def run_probe_b_kraw(ns, spf, primes):
    ns["verify_krawtchouk_and_sqrt_band"](spf, primes)


def run_probe_b_upper(ns, spf, primes):
    ns["verify_upper_edge_small_probe"](spf, primes)


def run_mutation_suite(src, spf, primes):
    specs = (
        (
            "MUT01_A_BF_COL_SUM",
            "if u > 2:  # MUT_TAG_X01",
            "if u > 1:  # MUT_TAG_X01",
            "A_CORE",
        ),
        (
            "MUT02_A_FR_TRIPLE_AND",
            "if (c[0] & c[1] & c[2]) == 0:  # MUT_TAG_X02",
            "if (c[0] & c[1]) == 0:  # MUT_TAG_X02",
            "A_CORE",
        ),
        (
            "MUT03_A_CAP_STAR_PARITY",
            "if ((m & wmask) in (0, wmask)) and POP32[m & smask] == 1:  # MUT_TAG_X03",
            "if ((m & wmask) in (0, wmask)) and POP32[m & smask] >= 1:  # MUT_TAG_X03",
            "A_CORE",
        ),
        (
            "MUT04_A_KERNEL_3CONN",
            "if cut < 3:  # MUT_TAG_X04",
            "if cut < 2:  # MUT_TAG_X04",
            "A_CORE",
        ),
        (
            "MUT05_A_ROBUST_RHS",
            "rhs = 5 - 3 * u_cnt + 2 * f_cnt  # MUT_TAG_X05",
            "rhs = 4 - 3 * u_cnt + 2 * f_cnt  # MUT_TAG_X05",
            "A_CORE",
        ),
        (
            "MUT06_A_BF_MITM_COMP",
            "if (all_e ^ d2, all_e ^ u2) in left:  # MUT_TAG_X06",
            "if (all_e ^ u2, all_e ^ d2) in left:  # MUT_TAG_X06",
            "A_CORE",
        ),
        (
            "MUT07_A_BRIDGE_SAFE_RULE",
            "if len(common_pairs) >= 3:  # MUT_TAG_X07",
            "if len(common_pairs) >= 2:  # MUT_TAG_X07",
            "A_CORE",
        ),
        (
            "MUT08_A_EXC_PERM_LOCK",
            "if (h_bf & cb) == cb and (h_fr & cf) == cf:  # MUT_TAG_X08",
            "if (h_bf & cb) == cb or (h_fr & cf) == cf:  # MUT_TAG_X08",
            "A_EXT",
        ),
        (
            "MUT09_A_C5_DOM_DIR",
            "sw_miss.append((popcnt(cb & ~c5_bf), popcnt(cf & ~c5_fr)))  # MUT_TAG_X09",
            "sw_miss.append((popcnt(c5_bf & ~cb), popcnt(c5_fr & ~cf)))  # MUT_TAG_X09",
            "A_EXT",
        ),
        (
            "MUT10_A_PETERSEN_BOND",
            "if popcnt(cm) != 5:  # MUT_TAG_X10",
            "if popcnt(cm) != 4:  # MUT_TAG_X10",
            "A_EXT",
        ),
        (
            "MUT11_B_WHEEL30_BOUND",
            "if not (15 * v_r - 4 * r <= 14):  # MUT_TAG_X11",
            "if not (15 * v_r - 4 * r <= 13):  # MUT_TAG_X11",
            "B_CERTS",
        ),
        (
            "MUT12_B_PARITY_PREFIX",
            "if not (3 * t_try >= s + 1):  # MUT_TAG_X12",
            "if not (3 * t_try >= s + 2):  # MUT_TAG_X12",
            "B_CERTS",
        ),
        (
            "MUT13_B_TAYLOR_DERIV",
            "w_kl = comb_int(a, k_d) * comb_int(b, l_d)  # MUT_TAG_X13",
            "w_kl = comb_int(a, k_d)  # MUT_TAG_X13",
            "B_CERTS",
        ),
        (
            "MUT14_B_TAIL_BOUND_EXP",
            "e_sh = 30 * (b if b > 0 else 3)  # MUT_TAG_X14",
            "e_sh = 30 * (b if b > 0 else 0)  # MUT_TAG_X14",
            "B_CERTS",
        ),
        (
            "MUT15_B_KRAWTCHOUK_REC",
            "t3 = poly_mul_mon(polys[r - 1], 0, 0, r * (r - 1))  # MUT_TAG_X15",
            "t3 = poly_mul_mon(polys[r - 1], 0, 0, r * r)  # MUT_TAG_X15",
            "B_KRAW",
        ),
        (
            "MUT16_B_Q_DIV_P_FACT",
            "if p > i + 1:  # MUT_TAG_X16",
            "if p >= i + 1:  # MUT_TAG_X16",
            "B_KRAW",
        ),
        (
            "MUT17_B_EVEN_COL_SIGN",
            "sign = -1 if (d & 1) else 1  # MUT_TAG_X17",
            "sign = 1  # MUT_TAG_X17",
            "B_KRAW",
        ),
        (
            "MUT18_B_SIEVE_SPAN",
            "if max(dv) - min(dv) <= i_val - 1:  # MUT_TAG_X18",
            "if max(dv) - min(dv) <= i_val - 2:  # MUT_TAG_X18",
            "B_UPPER",
        ),
        (
            "MUT19_B_LUCAS_DIGIT",
            "if (jj % p) > (nn % p):  # MUT_TAG_X19",
            "if (jj % p) >= (nn % p):  # MUT_TAG_X19",
            "B_UPPER",
        ),
        (
            "MUT20_B_ACTIVE_PEQ_I",
            "elif p == i and e >= 2:  # MUT_TAG_X20",
            "elif p == i and e >= 1:  # MUT_TAG_X20",
            "B_UPPER",
        ),
    )

    # Isolate core logic above mutation table so replacements hit exactly 1 site
    cut_marker = "def run_mutation_suite("
    pos = src.find(cut_marker)
    if pos < 0:
        fail("Could not locate mutation suite boundary")
    core_src = src[:pos]

    killed = 0
    for name, old_s, new_s, mode in specs:
        if core_src.count(old_s) != 1:
            fail("Mutation anchor not unique for " + name)
        mut_code = compile(core_src.replace(old_s, new_s, 1), "<" + name + ">", "exec")
        ns = {}
        exec(mut_code, ns)
        caught = False
        try:
            if mode == "A_CORE":
                run_probe_a_core(ns)
            elif mode == "A_EXT":
                run_probe_a_ext(ns)
            elif mode == "B_CERTS":
                run_probe_b_certs(ns, spf, primes)
            elif mode == "B_KRAW":
                run_probe_b_kraw(ns, spf, primes)
            elif mode == "B_UPPER":
                run_probe_b_upper(ns, spf, primes)
            else:
                fail("Unknown mutation probe mode")
        except RuntimeError:
            caught = True
        if not caught:
            fail("Destructive source mutation survived: " + name)
        killed += 1
    if killed != 20:
        fail("Expected 20 killed mutations")
    return killed


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")

    script_path = os.path.abspath(__file__)
    _, _, max_lb, src = verify_source_hygiene(script_path)

    # Target A clean-room verification
    bf_univ, fr_univ = build_universes()
    cap_bf, cap_fr = build_abstract_wire_star_caps(bf_univ, fr_univ)
    verify_caps_and_realizations(bf_univ, fr_univ, cap_bf, cap_fr)
    brute_cnt, theta7_rec, exc_ge11 = verify_kernels_and_all_3294_shores(
        bf_univ, fr_univ, cap_bf, cap_fr
    )
    tree_cnt = verify_bridge_tree_and_6_exceptions(
        bf_univ, fr_univ, theta7_rec, exc_ge11
    )
    verify_c5_petersen_and_snarks(bf_univ, fr_univ, cap_bf, cap_fr)

    # Target B clean-room verification
    spf, primes = build_spf(66000)
    taylor_eqs = verify_wheel_prefix_and_certs(primes)
    kraw_zeros, q_trans = verify_krawtchouk_and_sqrt_band(spf, primes)
    cnt_half, cnt_quarter = verify_upper_edge_and_patches(spf, primes)

    # 20 real compiled destructive source mutations (10 Target A + 10 Target B)
    killed = run_mutation_suite(src, spf, primes)

    report_lines = [
        "bf_erdos699_audit CLEAN-ROOM INDEPENDENT VERIFIER: PASS",
        "HYGIENE_PY39: zero_float=True zero_assert=True pure_lf=True max_line_bytes="
        + str(max_lb),
        "TARGET_A_UNIVERSE: odd_masks=16 BF=56 FR=380 wire_star_cap=6/37",
        "TARGET_A_SHORES: kernels=(1,1,2,4,14) types=(1,4,25,240,3024) total=3294 "
        "no_common=0 safe=(0,3,24,239,3020) brute_loads=" + str(brute_cnt),
        "TARGET_A_BRIDGES_C5: tree_configs=" + str(tree_cnt)
        + " exc_ge11=6 C5=16/145 Petersen_common=1/20 snarks11=(6,20,26,1,0,9,9,80,48,21,16)",
        "TARGET_B_CENTER: wheel30_max=14 prefix_gaps=(8,14,20) taylor_eqs="
        + str(taylor_eqs) + " cert14_bareiss_reconstructed=True",
        "TARGET_B_KRAWTCHOUK: node_zeros=" + str(kraw_zeros)
        + " q_transfers=" + str(q_trans)
        + " even_cols=20 sqrt_tight=(4,5,6,7,8,9)",
        "TARGET_B_UPPER: sieve_periods=((18,32),(180,160,288),(1260,3360,2016,144)) "
        "half_patch=" + str(cnt_half) + " quarter_patch=" + str(cnt_quarter)
        + " sole_V_survivor=(16,3,7,35,5) witnesses=8/8",
        "MUTATION_NEGATIVE_CONTROLS: killed=" + str(killed) + "/20",
    ]
    digest = hashlib.sha256("\n".join(report_lines).encode("utf-8")).hexdigest()
    for ln in report_lines:
        sys.stdout.write(ln + "\n")
    sys.stdout.write("CERTIFICATE_SHA256: " + digest + "\n")


if __name__ == "__main__":
    main()
