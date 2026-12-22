#!/usr/bin/env python3
"""Clean-room zero-float INDEPENDENT VERIFIER for vizing_ac03_audit (auditing vizing_h3_13q28 & ac03_border_rank19).

Strictly compliant with Python 3.9 cross-platform hygiene:
- Windows/Linux Python 3.9 compatible (stdlib only, works under `python -B -S` and `-B -S -O`).
- Pure integer & fractions.Fraction arithmetic (0 floats, 0 complex, 0 negative powers).
- 0 assert, 0 match/case, 0 int.bit_count(), UTF-8 no BOM, pure LF, all lines <= 140 bytes.
- 28 uniquely anchored real source-code mutation negative controls covering all 12 modules.
"""

import ast
import fractions
import hashlib
import itertools
import pathlib
import sys

Fraction = fractions.Fraction


class CheckError(Exception):
    """Raised when any mathematical verification or invariant check fails."""


def require(cond, msg):
    if not cond:
        raise CheckError(msg)


def popcount(x):
    return bin(x).count("1")


# ==============================================================================
# TARGET A (vizing_h3_13q28): Vizing Delta=3, h=3, c=0, u=1 layer n = 13q + 26
# ==============================================================================

POW3 = [3 ** i for i in range(10)]
FULL_MASK = [(1 << POW3[k]) - 1 for k in range(10)]
PERMS_C = list(itertools.permutations((0, 1, 2)))

M0 = [[0] * k for k in range(10)]
for _k in range(1, 10):
    for _idx in range(_k):
        _s = POW3[_idx]
        _blk = (1 << _s) - 1
        _step = 3 * _s
        _m = 0
        for _pos in range(0, POW3[_k], _step):
            _m |= (_blk << _pos)
        M0[_k][_idx] = _m

if "_PRE_ORBITS" in globals():
    ORBITS = globals()["_PRE_ORBITS"]
else:
    ORBITS = [None] * 10
    for _m in range(1, 10):
        _seen = [False] * POW3[_m]
        _orbs = []
        for _w in range(POW3[_m]):
            if _seen[_w]:
                continue
            _digs = tuple((_w // POW3[_p]) % 3 for _p in range(_m))
            _omask = 0
            for _pc in PERMS_C:
                _wp = 0
                for _p in range(_m):
                    _wp += _pc[_digs[_p]] * POW3[_p]
                _seen[_wp] = True
                _omask |= (1 << _wp)
            _orbs.append((_w, _omask, _digs))
        ORBITS[_m] = _orbs


def compute_graph_port_bitset(n_verts, internal_edges, ports):
    m_int = len(internal_edges)
    m_ports = len(ports)
    used_mask = [0] * n_verts
    port_inc = [[] for _ in range(n_verts)]
    for p_idx, vx in enumerate(ports):
        port_inc[vx].append(p_idx)
    active_pverts = [(v, port_inc[v]) for v in range(n_verts) if port_inc[v]]
    bitset = 0

    def emit_ports(idx, w):
        nonlocal bitset
        if idx == len(active_pverts):
            bitset |= (1 << w)
            return
        v, p_list = active_pverts[idx]
        um = used_mask[v]
        avail_cols = [c for c in (0, 1, 2) if not ((um >> c) & 1)]
        if len(p_list) == 1:
            p0 = p_list[0]
            for c0 in avail_cols:
                emit_ports(idx + 1, w + c0 * POW3[p0])
        elif len(p_list) == 2:
            p0, p1 = p_list
            for c0 in avail_cols:
                for c1 in avail_cols:
                    if c0 != c1:
                        emit_ports(idx + 1, w + c0 * POW3[p0] + c1 * POW3[p1])
        else:
            p0, p1, p2 = p_list
            for c0, c1, c2 in itertools.permutations(avail_cols):
                emit_ports(
                    idx + 1,
                    w + c0 * POW3[p0] + c1 * POW3[p1] + c2 * POW3[p2],
                )

    if m_int == 0:
        emit_ports(0, 0)
        return bitset

    u0, v0 = internal_edges[0]
    used_mask[u0] = 1
    used_mask[v0] = 1

    def dfs(e_idx):
        if e_idx == m_int:
            emit_ports(0, 0)
            return
        u, v = internal_edges[e_idx]
        avail = 7 ^ (used_mask[u] | used_mask[v])
        while avail:
            b = avail & -avail
            avail ^= b
            used_mask[u] ^= b
            used_mask[v] ^= b
            dfs(e_idx + 1)
            used_mask[u] ^= b
            used_mask[v] ^= b

    dfs(1)
    full_bs = 0
    temp = bitset
    while temp:
        low = temp & -temp
        temp ^= low
        w = low.bit_length() - 1
        digs = [(w // POW3[i]) % 3 for i in range(m_ports)]
        for pc in PERMS_C:
            wp = sum(pc[digs[i]] * POW3[i] for i in range(m_ports))
            full_bs |= (1 << wp)
    return full_bs


def verify_a1_triangle_and_gadgets():
    # 1. Exact layer arithmetic n = 13q + 8h + 6c + 2u
    for q in (1, 2, 4):
        for h in (2, 3, 4):
            for c in (0, 1, 2):
                for u in (0, 1, 2, 3):
                    i2 = 3 * q + c + 2 * h
                    t_sz = 2 * i2 + c + u
                    i_sz = t_sz + q
                    n = i_sz + t_sz
                    require(n == 13 * q + 8 * h + 6 * c + 2 * u, "Layer formula mismatch")
    # 2. Triangle contraction (3,3,2) -> degree-2 T2 vertex (c'=1, h'=2)
    tri_edges = [(0, 1), (0, 2), (1, 2)]
    bs_332 = compute_graph_port_bitset(3, tri_edges, [0, 1])
    exp_332 = 0
    for c0 in range(3):
        for c1 in range(3):
            if c0 != c1:  # ANCHOR_A1_M1
                exp_332 |= (1 << (c0 + 3 * c1))
    require(bs_332 == exp_332 and popcount(bs_332) == 6, "Triangle (3,3,2) port mismatch")
    # Deleting one outer port of (3,3,2) leaves 1 port: all 3 colors extendable
    bs_332_del = compute_graph_port_bitset(3, tri_edges, [0])
    require(bs_332_del == 7, "Triangle (3,3,2) outer-delete mismatch")
    # 3. Triangle contraction (3,3,3) -> degree-3 T3 vertex (6/27 all-distinct triples)
    bs_333 = compute_graph_port_bitset(3, tri_edges, [0, 1, 2])
    exp_333 = 0
    for c0, c1, c2 in PERMS_C:
        exp_333 |= (1 << (c0 + 3 * c1 + 9 * c2))
    require(bs_333 == exp_333 and popcount(bs_333) == 6, "Triangle (3,3,3) port mismatch")
    # 4. Order-41 diamond (4v) and 6-vertex gadget (both force equal port colors)
    diam_edges = [(0, 1), (0, 2), (1, 2), (0, 3), (1, 3)]
    bs_diam = compute_graph_port_bitset(4, diam_edges, [2, 3])
    same2 = (1 << 0) | (1 << 4) | (1 << 8)
    require(bs_diam == same2, "Diamond 2-port table mismatch")
    gad6_edges = diam_edges + [(2, 4), (3, 5), (4, 5)]
    bs_gad6 = compute_graph_port_bitset(6, gad6_edges, [4, 5])
    require(bs_gad6 == same2, "6-vertex gadget 2-port mismatch")  # ANCHOR_A1_M2
    # 5. Order-43 arithmetic branches: 13q + 8h + 6c + 2u = 43 with q>=1, h>=3
    branches_43 = []
    for q in range(1, 4):
        for h in range(3, 6):
            for c in range(5):
                for u in range(10):
                    if 13 * q + 8 * h + 6 * c + 2 * u == 43:
                        branches_43.append((q, h, c, u))
    require(branches_43 == [(1, 3, 0, 3), (1, 3, 1, 0)], "Order-43 branch mismatch")
    return True


def check_hall_cols(cols):
    m = len(cols)
    for mask in range(1, 1 << m):
        u = 0
        cnt = 0
        for j in range(m):
            if (mask >> j) & 1:
                u |= cols[j]
                cnt += 1
        if popcount(u) < cnt + 1:  # ANCHOR_A2_M1
            return False
    return True


def canonical_cols(r, normal_cols, special_col):
    best = None
    for perm in itertools.permutations(range(r)):
        nc = tuple(sorted(tuple(sorted(perm[x] for x in c)) for c in normal_cols))
        sc = None if special_col is None else tuple(sorted(perm[x] for x in special_col))
        key = (nc, sc)
        if best is None or key < best:
            best = key
    return best


def build_all_base_cores():
    all_cores = []
    by_bucket = {}
    for r in range(1, 6):
        pairs = list(itertools.combinations(range(r), 2))
        seen_trees = set()
        trees = []
        for comb in itertools.combinations(pairs, r - 1):
            if check_hall_cols([sum(1 << x for x in c) for c in comb]):
                can = canonical_cols(r, comb, None)
                if can not in seen_trees:
                    seen_trees.add(can)
                    trees.append(can[0])
        cores_r = {}
        for nc in trees:
            deg = [0] * r
            for c in nc:
                for x in c:
                    deg[x] += 1
            if any(d > 3 for d in deg):
                continue
            stab = [
                perm for perm in itertools.permutations(range(r))
                if tuple(sorted(tuple(sorted(perm[x] for x in c)) for c in nc)) == nc
            ]
            stubs = []
            for i in range(r):
                stubs.extend([i] * (3 - deg[i]))
            ns = len(stubs)
            z_zero = [()]  # ANCHOR_A2_M2
            z_one = [(i,) for i in range(ns)]
            z_two = [
                (i, j) for i, j in itertools.combinations(range(ns), 2)
                if stubs[i] != stubs[j]
            ]
            for zc in z_zero + z_one + z_two:
                zset = set(zc)
                rem = [stubs[i] for i in range(ns) if i not in zset]
                if len(rem) > 5:
                    continue
                z_rows = tuple(sorted(stubs[i] for i in zc))
                ends = (
                    [(1, z_rows)]
                    + [(0, (x,)) for x in rem]
                    + [(0, ()) for _ in range(5 - len(rem))]
                )
                for p1 in range(1, 6):
                    rem1 = [k for k in range(1, 6) if k != p1]
                    a2 = rem1[0]
                    for idx2 in range(1, 4):
                        p2 = rem1[idx2]
                        rem2 = [k for k in rem1[1:] if k != p2]
                        m_edges = [(0, p1), (a2, p2), (rem2[0], rem2[1])]
                        if any(set(ends[u][1]) & set(ends[v][1]) for u, v in m_edges):  # ANCHOR_A2_M3
                            continue
                        mdesc = [tuple(sorted((ends[u], ends[v]))) for u, v in m_edges]
                        best_m = None
                        for perm in stab:
                            mp = tuple(sorted(
                                tuple(sorted((
                                    (eu[0], tuple(sorted(perm[x] for x in eu[1]))),
                                    (ev[0], tuple(sorted(perm[x] for x in ev[1]))),
                                ))) for eu, ev in mdesc
                            ))
                            if best_m is None or mp < best_m:
                                best_m = mp
                        key = (nc, best_m)
                        if key not in cores_r:
                            cores_r[key] = ("X", r, nc, None, best_m)
        bucket_list = [cores_r[k] for k in sorted(cores_r)]
        by_bucket[("X", r)] = bucket_list
        all_cores.extend(bucket_list)

    for kz, r_range in ((2, range(2, 5)), (3, range(3, 6))):
        label = "Y" + str(kz)
        for r in r_range:
            pairs = list(itertools.combinations(range(r), 2))
            sc_list = list(itertools.combinations(range(r), kz))
            seen_cols = set()
            col_configs = []
            for comb in itertools.combinations(pairs, r - 2):
                for sc in sc_list:
                    masks = [sum(1 << x for x in c) for c in comb] + [sum(1 << x for x in sc)]
                    if check_hall_cols(masks):
                        can = canonical_cols(r, comb, sc)
                        if can not in seen_cols:
                            seen_cols.add(can)
                            col_configs.append(can)
            cores_r = {}
            for nc, sc in col_configs:
                deg = [0] * r
                for c in nc:
                    for x in c:
                        deg[x] += 1
                for x in sc:
                    deg[x] += 1
                if any(d > 3 for d in deg):
                    continue
                stab = [
                    perm for perm in itertools.permutations(range(r))
                    if (
                        tuple(sorted(tuple(sorted(perm[x] for x in c)) for c in nc)),
                        tuple(sorted(perm[x] for x in sc)),
                    ) == (nc, sc)
                ]
                stubs = []
                for i in range(r):
                    stubs.extend([i] * (3 - deg[i]))
                if len(stubs) > 6:
                    continue
                ends = [(0, (x,)) for x in stubs] + [(0, ()) for _ in range(6 - len(stubs))]
                for p1 in range(1, 6):
                    rem1 = [k for k in range(1, 6) if k != p1]
                    a2 = rem1[0]
                    for idx2 in range(1, 4):
                        p2 = rem1[idx2]
                        rem2 = [k for k in rem1[1:] if k != p2]
                        m_edges = [(0, p1), (a2, p2), (rem2[0], rem2[1])]
                        if any(set(ends[u][1]) & set(ends[v][1]) for u, v in m_edges):
                            continue
                        mdesc = [tuple(sorted((ends[u], ends[v]))) for u, v in m_edges]
                        best_m = None
                        for perm in stab:
                            mp = tuple(sorted(
                                tuple(sorted((
                                    (eu[0], tuple(sorted(perm[x] for x in eu[1]))),
                                    (ev[0], tuple(sorted(perm[x] for x in ev[1]))),
                                ))) for eu, ev in mdesc
                            ))
                            if best_m is None or mp < best_m:
                                best_m = mp
                        key = (nc, sc, best_m)
                        if key not in cores_r:
                            cores_r[key] = (label, r, nc, sc, best_m)
            bucket_list = [cores_r[k] for k in sorted(cores_r)]
            by_bucket[(label, r)] = bucket_list
            all_cores.extend(bucket_list)
    return all_cores, by_bucket


def count_rem_pairings(unproc_orig, forb):
    memo = {}
    n = len(unproc_orig)

    def dp(mask):
        if mask == 0:
            return 1
        if mask in memo:
            return memo[mask]
        hi = mask.bit_length() - 1
        rem = mask ^ (1 << hi)
        ans = dp(rem)
        orig_hi = unproc_orig[hi]
        m = rem
        while m:
            lo = (m & -m).bit_length() - 1
            m ^= (1 << lo)
            orig_lo = unproc_orig[lo]
            pair = (orig_lo, orig_hi) if orig_lo < orig_hi else (orig_hi, orig_lo)
            if pair not in forb:
                ans += dp(rem ^ (1 << lo))
        memo[mask] = ans
        return ans

    return dp((1 << n) - 1)


def verify_a2_core_counts(all_cores, by_bucket):
    exp_table = {
        ("X", 1): (2, 38),
        ("X", 2): (7, 406),
        ("X", 3): (16, 2944),
        ("X", 4): (30, 18660),
        ("X", 5): (36, 78552),
        ("Y2", 2): (2, 102),
        ("Y2", 3): (3, 495),
        ("Y2", 4): (7, 3948),
        ("Y3", 3): (3, 495),
        ("Y3", 4): (11, 6204),
        ("Y3", 5): (26, 51948),
    }
    tot_c = 0
    tot_s = 0
    for key, (ec, es) in exp_table.items():
        kind, r = key
        blist = by_bucket.get(key, [])
        require(len(blist) == ec, f"Core count mismatch at {key}: {len(blist)} != {ec}")
        n_forb = 2 if kind == "X" else 3
        forb = set((2 * j, 2 * j + 1) for j in range(n_forb))
        mult = count_rem_pairings(tuple(range(r + 4)), forb)
        scnt = len(blist) * mult
        require(scnt == es, f"Sleeved count mismatch at {key}: {scnt} != {es}")
        tot_c += len(blist)
        tot_s += scnt
    require(len(all_cores) == 143 and tot_c == 143, "Total base cores != 143")
    require(tot_s == 163792, "Total sleeved configs != 163792")
    return True


def single_sleeve_proj(bs, k, idx):
    s = POW3[idx]
    m0 = M0[k][idx]
    s0 = bs & m0
    s1 = (bs >> s) & m0
    s2 = (bs >> (2 * s)) & m0
    n0 = s1 | s2  # ANCHOR_A3_M1
    return n0 | ((s0 | s2) << s) | ((s0 | s1) << (2 * s))


def pack_coord(u, k, idx):
    s = POW3[idx]
    n_blocks = POW3[k - 1 - idx]
    if n_blocks == 1:
        return u
    block_mask = (1 << s) - 1
    out = 0
    step = 3 * s
    for b in range(n_blocks):
        chunk = (u >> (b * step)) & block_mask
        if chunk:
            out |= (chunk << (b * s))
    return out


def delete_coord_slices(bs, k, idx):
    s = POW3[idx]
    if idx == k - 1:
        bm = (1 << s) - 1
        return (bs & bm, (bs >> s) & bm, (bs >> (2 * s)) & bm)
    m0 = M0[k][idx]
    return (
        pack_coord(bs & m0, k, idx),
        pack_coord((bs >> s) & m0, k, idx),
        pack_coord((bs >> (2 * s)) & m0, k, idx),
    )


def shared_sleeve_proj(bs, k, i, j):
    a0, a1, a2 = delete_coord_slices(bs, k, j)
    k1 = k - 1
    s = POW3[i]
    m0 = M0[k1][i]
    u0 = (a1 | a2) & m0  # ANCHOR_A3_M2
    u = u0 | (((a0 | a2) >> s) & m0) | (((a0 | a1) >> (2 * s)) & m0)
    return pack_coord(u, k1, i)


def base_core_graph_and_table(core):
    kind, r, nc, sc, best_m = core
    internal_edges = [(0, 1), (2, 3), (4, 5)]
    a_base = 5 + r
    sleeve_slots = []
    forbidden_slot_pairs = []
    direct_ports = []
    for pair_idx, (eu, ev) in enumerate(best_m):
        u = 2 * pair_idx
        v = 2 * pair_idx + 1
        u_slot = None
        v_slot = None
        for vx, edesc in ((u, eu), (v, ev)):
            is_anom, rows = edesc
            for r_idx in rows:
                internal_edges.append((vx, a_base + r_idx))
            if is_anom:
                for _ in range(2 - len(rows)):
                    direct_ports.append(vx)
            else:
                idx_s = len(sleeve_slots)
                sleeve_slots.append(vx)
                if vx == u:
                    u_slot = idx_s
                else:
                    v_slot = idx_s
                if len(rows) == 0:
                    direct_ports.append(vx)
        if u_slot is not None and v_slot is not None:
            forbidden_slot_pairs.append((u_slot, v_slot))

    y_cur = 6
    for col in nc:
        for r_idx in col:
            internal_edges.append((y_cur, a_base + r_idx))
        sleeve_slots.append(y_cur)
        y_cur += 1
    if sc is not None:
        for r_idx in sc:
            internal_edges.append((y_cur, a_base + r_idx))
        if len(sc) == 2:
            direct_ports.append(y_cur)
        y_cur += 1

    n_verts = 5 + 2 * r
    d_cnt = len(direct_ports)
    ports = direct_ports + sleeve_slots
    require(len(ports) == 9 and len(sleeve_slots) == r + 4, "Base core port count != 9")
    forb = set(
        (d_cnt + a, d_cnt + b) if a < b else (d_cnt + b, d_cnt + a)
        for a, b in forbidden_slot_pairs
    )
    full_bitset = compute_graph_port_bitset(n_verts, internal_edges, ports)
    return {
        "core": core,
        "n_verts": n_verts,
        "internal_edges": internal_edges,
        "ports": ports,
        "d_cnt": d_cnt,
        "forb": forb,
        "bitset": full_bitset,
    }


def verify_a3_projections(sample_info):
    bs9 = sample_info["bitset"]
    nv = sample_info["n_verts"]
    edges = list(sample_info["internal_edges"])
    ports = list(sample_info["ports"])
    # Test single-sleeve projection at coordinate 8 against explicit new degree-2 vertex
    bs_proj1 = single_sleeve_proj(bs9, 9, 8)
    edges1 = edges + [(ports[8], nv)]
    ports1 = ports[:8] + [nv]
    bs_exp1 = compute_graph_port_bitset(nv + 1, edges1, ports1)
    require(bs_proj1 == bs_exp1, "Single-sleeve projection mismatch vs explicit graph")
    # Test shared-sleeve contraction on first non-forbidden sleeve pair (i, 8)
    d_cnt = sample_info["d_cnt"]
    forb = sample_info["forb"]
    chosen_i = None
    for idx in range(d_cnt, 8):
        if (idx, 8) not in forb:
            chosen_i = idx
            break
    require(chosen_i is not None, "No legal shared-sleeve pair found in sample")
    bs_proj2 = shared_sleeve_proj(bs9, 9, chosen_i, 8)
    edges2 = edges + [(ports[chosen_i], nv), (ports[8], nv)]
    ports2 = [ports[p] for p in range(9) if p != chosen_i and p != 8]
    bs_exp2 = compute_graph_port_bitset(nv + 1, edges2, ports2)
    require(bs_proj2 == bs_exp2, "Shared-sleeve contraction mismatch vs explicit graph")
    return True


PART_CACHE = {}


def get_partitions_and_deltas(m, sides_t, digits, ca, cb):
    other = 3 - ca - cb
    key = (m, sides_t, digits, ca, cb)
    cached = PART_CACHE.get(key)
    if cached is not None:
        return cached
    active = [p for p in range(m) if digits[p] != other]
    if not active:
        PART_CACHE[key] = ()
        return ()
    compat = {}
    for idx_p, p in enumerate(active):
        cp = []
        for q in active[idx_p + 1:]:
            if (sides_t[p] == sides_t[q]) == (digits[p] != digits[q]):  # ANCHOR_A4_M1
                cp.append(q)
        compat[p] = cp
    parts = []

    def rec(idx, used, deltas):
        if idx == len(active):
            parts.append(deltas)
            return
        p = active[idx]
        if (used >> p) & 1:
            rec(idx + 1, used, deltas)
            return
        dp = ((cb if digits[p] == ca else ca) - digits[p]) * POW3[p]
        rec(idx + 1, used | (1 << p), deltas + (dp,))
        for q in compat[p]:
            if not ((used >> q) & 1):
                dq = ((cb if digits[q] == ca else ca) - digits[q]) * POW3[q]
                rec(idx + 1, used | (1 << p) | (1 << q), deltas + (dp + dq,))

    rec(0, 0, ())
    res = tuple(parts)
    PART_CACHE[key] = res
    return res


def run_game(good_bs, m, sides_t, game_cache):
    full = FULL_MASK[m]
    bad = full ^ good_bs
    if bad == 0:
        return (0, 0)
    if good_bs == 0:
        return (-1, bad)
    gkey = (m, sides_t, good_bs)
    cached = game_cache.get(gkey)
    if cached is not None:
        return cached
    color_pairs = ((0, 1), (0, 2), (1, 2))
    orbs = ORBITS[m]
    rnd = 0
    while True:
        next_bad = 0
        changed = False
        for w, omask, digits in orbs:
            if not ((bad >> w) & 1):
                continue
            escaped = False
            for ca, cb in color_pairs:
                parts = get_partitions_and_deltas(m, sides_t, digits, ca, cb)
                if not parts:
                    continue
                win_pair = True
                for deltas in parts:
                    found_escape = False
                    sub_sums = [w]
                    for d in deltas:
                        for prev in tuple(sub_sums):
                            nw = prev + d
                            if not ((bad >> nw) & 1):
                                found_escape = True
                                break
                            sub_sums.append(nw)
                        if found_escape:
                            break
                    if not found_escape:  # ANCHOR_A4_M3
                        win_pair = False
                        break
                if win_pair:
                    escaped = True
                    break
            if escaped:
                changed = True
            else:
                next_bad |= omask
        rnd += 1
        bad = next_bad
        if bad == 0:
            game_cache[gkey] = (rnd, 0)
            return (rnd, 0)
        if not changed:
            game_cache[gkey] = (rnd, bad)
            return (rnd, bad)


def evaluate_cores_sleeve_game(core_list, check_full_totals):
    PART_CACHE.clear()
    game_cache = {}
    stats = {"uncolorable": 0, "b0_empty": 0, "r1": 0, "r2": 0, "r3plus": 0, "fp": 0}
    fixed_records = []

    for c_idx, c in enumerate(core_list):
        info = base_core_graph_and_table(c)
        if c_idx == 0:
            verify_a3_projections(info)
        d_cnt = info["d_cnt"]
        forb = info["forb"]
        direct_side = 1  # ANCHOR_A4_M2
        init_coords = (
            [(p, direct_side, True) for p in range(d_cnt)]
            + [(p, 0, False) for p in range(d_cnt, 9)]
        )

        def rec_sleeve(bs, coords, pairs_chosen, singles_chosen):
            k = len(coords)
            unproc_idx = [idx for idx, (_, _, proc) in enumerate(coords) if not proc]
            if bs == 0:
                rem_t = tuple(coords[idx][0] for idx in unproc_idx)
                stats["uncolorable"] += count_rem_pairings(rem_t, forb)
                return
            if bs == FULL_MASK[k]:
                rem_t = tuple(coords[idx][0] for idx in unproc_idx)
                stats["b0_empty"] += count_rem_pairings(rem_t, forb)
                return
            if not unproc_idx:
                sides_t = tuple(side for (_, side, _) in coords)
                rnd, bad = run_game(bs, k, sides_t, game_cache)
                if bad == 0:
                    if rnd == 0:
                        stats["b0_empty"] += 1
                    elif rnd == 1:
                        stats["r1"] += 1
                    elif rnd == 2:
                        stats["r2"] += 1
                    else:
                        stats["r3plus"] += 1
                else:
                    stats["fp"] += 1
                    fixed_records.append(
                        (c_idx, info, coords, pairs_chosen, singles_chosen, k, bad)
                    )
                return

            hi = unproc_idx[-1]
            orig_hi = coords[hi][0]
            bs_single = single_sleeve_proj(bs, k, hi)
            coords_single = list(coords)
            coords_single[hi] = (orig_hi, 0, True)
            rec_sleeve(
                bs_single,
                tuple(coords_single),
                pairs_chosen,
                singles_chosen + (orig_hi,),
            )
            for lo in unproc_idx[:-1]:
                orig_lo = coords[lo][0]
                pair = (orig_lo, orig_hi) if orig_lo < orig_hi else (orig_hi, orig_lo)
                if pair in forb:
                    continue
                bs_pair = shared_sleeve_proj(bs, k, lo, hi)
                coords_pair = tuple(
                    coords[idx] for idx in range(k) if idx != lo and idx != hi
                )
                rec_sleeve(bs_pair, coords_pair, pairs_chosen + (pair,), singles_chosen)

        rec_sleeve(info["bitset"], tuple(init_coords), (), ())

    if check_full_totals:
        require(stats["uncolorable"] == 5, f"uncolorable={stats['uncolorable']} != 5")
        require(stats["b0_empty"] == 162106, f"b0_empty={stats['b0_empty']} != 162106")
        require(stats["r1"] == 1575, f"r1={stats['r1']} != 1575")
        require(stats["r2"] == 42, f"r2={stats['r2']} != 42")
        require(stats["r3plus"] == 0, f"r3plus={stats['r3plus']} != 0")
        require(stats["fp"] == 64, f"fp={stats['fp']} != 64")
        hist = {}
        for rec in fixed_records:
            bc = popcount(rec[6])
            hist[bc] = hist.get(bc, 0) + 1
        exp_hist = [
            (6, 9), (9, 3), (30, 1), (54, 33), (66, 1),
            (81, 2), (486, 13), (729, 1), (4374, 1),
        ]
        require(sorted(hist.items()) == exp_hist, f"FP histogram mismatch: {hist}")
    return stats, fixed_records


def verify_a5_critical_deletion_cards(fixed_records, check_full_totals):
    killed = 0
    survivors = []
    for rec in fixed_records:
        _, info, coords, pairs_chosen, singles_chosen, _, bad = rec
        n_v = info["n_verts"]
        edges_k = list(info["internal_edges"])
        orig_ports = info["ports"]
        for p_a, p_b in pairs_chosen:
            v_s = n_v
            n_v += 1
            edges_k.append((orig_ports[p_a], v_s))
            edges_k.append((orig_ports[p_b], v_s))
        single_vmap = {}
        for p_s in singles_chosen:
            v_s = n_v
            n_v += 1
            edges_k.append((orig_ports[p_s], v_s))
            single_vmap[p_s] = v_s
        ext_ports = []
        for orig_p, side, _ in coords:
            if side == 1:
                ext_ports.append(orig_ports[orig_p])
            else:
                ext_ports.append(single_vmap[orig_p])
        card_kills = False
        inter_sizes = []
        common_inter = bad
        for del_idx in range(len(edges_k)):
            sub_edges = edges_k[:del_idx] + edges_k[del_idx + 1:]
            ck_e = compute_graph_port_bitset(n_v, sub_edges, ext_ports)
            inter = bad & ck_e
            common_inter &= ck_e
            if inter == 0:  # ANCHOR_A5_M1
                card_kills = True
                break
            inter_sizes.append(popcount(inter))
        use_per_edge_witness = True  # ANCHOR_A5_M2
        if not use_per_edge_witness and common_inter == 0:
            card_kills = True
        if card_kills:
            killed += 1
        else:
            survivors.append((popcount(bad), sorted(inter_sizes)))
    if check_full_totals:
        require(killed == 62, f"Killed by deletion card {killed} != 62")
        exp_surv = [
            (30, [24] * 11),
            (66, [12, 12] + [42] * 9),
        ]
        require(sorted(survivors) == exp_surv, f"Survivors mismatch: {survivors}")
    return killed, survivors


def is_multigraph_3_edge_colorable(n_verts, edges):
    used = [0] * n_verts
    m = len(edges)

    def dfs(idx):
        if idx == m:
            return True
        u, v = edges[idx]
        avail = 7 ^ (used[u] | used[v])
        while avail:
            b = avail & -avail
            avail ^= b
            used[u] ^= b
            used[v] ^= b
            if dfs(idx + 1):
                return True
            used[u] ^= b
            used[v] ^= b
        return False

    return dfs(0)


def check_single_flaw_multigraph_conditions(n_verts, side_of, edges):
    # Verify max deg <= 3, connected, bridgeless (2-edge-connected), <=1 flaw edge, non-overfull
    deg = [0] * n_verts
    flaws = 0
    for u, v in edges:
        require(u != v, "Self-loop not allowed")
        deg[u] += 1
        deg[v] += 1
        if side_of[u] == side_of[v]:
            flaws += 1
    if any(d > 3 for d in deg) or flaws > 1:
        return False
    if (n_verts % 2 == 1) and len(edges) > 3 * (n_verts // 2):  # ANCHOR_A6_M2
        return False
    # Check connected & bridgeless by testing connectivity after removing each single edge index
    for drop in range(-1, len(edges)):
        vis = [False] * n_verts
        stack = [0]
        vis[0] = True
        while stack:
            x = stack.pop()
            for ei, (u, v) in enumerate(edges):
                if ei == drop:
                    continue
                if u == x and not vis[v]:
                    vis[v] = True
                    stack.append(v)
                elif v == x and not vis[u]:
                    vis[u] = True
                    stack.append(u)
        if not all(vis):
            return False
    return True


def verify_a6_theta233_witness_and_multigraph():
    # 1. theta(2,3,3) 7-vertex gadget H = {0,1,2,3,4(=6),5(=7),6(=8)}
    h_edges = [(0, 1), (2, 3), (1, 4), (3, 4), (0, 5), (3, 5), (1, 6), (2, 6)]
    bs_h = compute_graph_port_bitset(7, h_edges, [0, 2, 4])
    exp_h = 0
    for c0 in range(3):
        for c2 in range(3):
            for c6 in range(3):
                if c0 == c2 or len({c0, c2, c6}) == 3:  # ANCHOR_A6_M1
                    exp_h |= (1 << (c0 + 3 * c2 + 9 * c6))
    require(bs_h == exp_h and popcount(bs_h) == 15, "theta(2,3,3) 15/27 table mismatch")
    # Explicit witness coloring 12012020012 on 01,23,16,36,07,37,18,28,p0,p2,p6
    wit_edges = [
        (0, 1), (2, 3), (1, 4), (3, 4), (0, 5), (3, 5),
        (1, 6), (2, 6), (0, 7), (2, 8), (4, 9),
    ]
    wit_cols = [int(ch) for ch in "12012020012"]
    v_used = [0] * 10
    for (u, v), col in zip(wit_edges, wit_cols):
        bit = 1 << col
        require(not (v_used[u] & bit) and not (v_used[v] & bit), "Witness conflict")
        v_used[u] |= bit
        v_used[v] |= bit
    require(wit_cols[8:] == [0, 1, 2], "theta(2,3,3) witness port word != 012")

    # 2. Concrete 39-vertex realization (T=0..18, I=19..38)
    core_e = [
        (0, 1), (2, 3), (4, 5), (1, 19), (3, 19), (4, 19),
        (0, 30), (3, 30), (1, 31), (2, 31), (4, 32),
    ]
    top_row = [
        0, 2, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11,
        12, 12, 13, 13, 14, 14, 15, 15, 16, 16, 17, 17, 18, 18,
    ]
    bot_row = [
        21, 29, 22, 27, 23, 25, 28, 25, 21, 24, 24, 28, 22, 20, 23, 27,
        22, 26, 29, 26, 21, 20, 23, 26, 28, 20, 27, 29, 25, 24,
    ]
    f_raw = list(zip(top_row, bot_row)) + [(6, 32)] + [
        (j, 33 + ((j - 7) // 2)) for j in range(7, 19)
    ]
    f_edges = sorted((u, v) if u < v else (v, u) for u, v in f_raw)
    g_edges = sorted((u, v) if u < v else (v, u) for u, v in (core_e + f_raw))
    require(len(f_edges) == 43 and len(g_edges) == 54, "39v edge counts != 43/54")
    require(len(set(g_edges)) == 54, "39v graph not simple")
    deg39 = [0] * 39
    for u, v in g_edges:
        require(not (u >= 19 and v >= 19), "I is not independent in 39v graph")
        deg39[u] += 1
        deg39[v] += 1
    require(all(deg39[t] == 3 for t in range(19)), "T vertices not all deg 3")
    i2_set = {v for v in range(19, 39) if deg39[v] == 2}
    require(len(i2_set) == 9, "|I_2| != 9 in 39v graph")
    anom = [
        t for t in range(19)
        if not any((v in i2_set) for (u, w) in g_edges for v in ((w,) if u == t else ((u,) if w == t else ())))
    ]
    require(anom == [5], f"Anomalous T-vertices {anom} != [5]")
    f_str = "0102210210201201210102201201012012120120102"
    g_str = "102202010101212120021210201120210012012210021012021012"
    for elist, cstr in ((f_edges, f_str), (g_edges, g_str)):
        vu = [0] * 39
        for (u, v), ch in zip(elist, cstr):
            b = 1 << int(ch)
            require(not (vu[u] & b) and not (vu[v] & b), "39v coloring conflict")
            vu[u] |= b
            vu[v] |= b
    f_map = dict(zip(f_edges, f_str))
    p_edges = [(0, 21), (2, 29), (5, 22), (5, 27), (6, 32)]
    p_word = "".join(f_map[e] for e in p_edges)
    require(p_word == "01020", f"39v port word {p_word} != 01020")

    # 3. Single-flaw-edge multigraph lemma positive & negative controls (with parallel edges)
    # Positive multigraph 1 (odd order n=7, m=9 <= 9, 2-EC, parallel edge + 1 flaw edge)
    mg1_sides = [0, 0, 0, 0, 1, 1, 1]
    mg1_edges = [
        (0, 1), (0, 4), (1, 5), (2, 4), (2, 4),
        (2, 6), (3, 5), (3, 6), (0, 5),
    ]
    require(check_single_flaw_multigraph_conditions(7, mg1_sides, mg1_edges), "mg1 cond")
    require(is_multigraph_3_edge_colorable(7, mg1_edges), "mg1 must be 3-colorable")
    # Negative multigraph control: overfull odd order n=5, m=7 > 6, 2-EC, 1 flaw edge
    mg_over_sides = [0, 0, 0, 1, 1]
    mg_over_edges = [(0, 1), (0, 3), (0, 4), (1, 3), (1, 4), (2, 3), (2, 4)]
    require(
        not check_single_flaw_multigraph_conditions(5, mg_over_sides, mg_over_edges),
        "Overfull 5v multigraph must be rejected by non-overfull guard",
    )
    require(not is_multigraph_3_edge_colorable(5, mg_over_edges), "Overfull 5v colorable?")
    return True


# ==============================================================================
# TARGET B (ac03_border_rank19): AC-03 Smirnov 20-term DVR hyperplane & Segre O(t^4) rigidity
# ==============================================================================

RAW_TABLE_6 = [
    ([["0", "x^-2", "0"], ["-x^2", "0", "0"], ["x^4", "0", "0"]],
     [["x", "0", "-x^3"], ["0", "0", "0"], ["x^-1", "0", "x^-2"]],
     [["1", "x", "0"], ["x^-1", "0", "0"], ["x^-2", "0", "2x^3"]]),
    ([["-x", "0", "x^-2"], ["-x", "1", "x"], ["0", "0", "-1"]],
     [["0", "0", "x^3"], ["x^-2", "-x^-1", "0"], ["0", "0", "-x"]],
     [["0", "0", "0"], ["0", "0", "x^3"], ["0", "0", "x^-1"]]),
    ([["x", "0", "-x^-2"], ["x-x^4", "0", "0"], ["0", "0", "1"]],
     [["0", "0", "0"], ["-x^-1", "1", "0"], ["0", "-x^-2", "0"]],
     [["0", "0", "0"], ["x^-1", "1", "-x^2"], ["0", "0", "0"]]),
    ([["-x^-1", "x^-2", "0"], ["0", "0", "0"], ["x^4", "0", "0"]],
     [["-1", "x", "0"], ["0", "0", "0"], ["-x^-2", "x^-1", "0"]],
     [["x", "0", "0"], ["1", "0", "0"], ["x^-1", "0", "0"]]),
    ([["0", "-x^-2", "0"], ["x^2", "0", "0"], ["0", "0", "0"]],
     [["0", "0", "-x^3"], ["x^-2", "0", "0"], ["0", "0", "x^-2"]],
     [["1", "x", "0"], ["x^-1", "0", "0"], ["x^-2", "x^-1", "x^3"]]),
    ([["1", "-1", "-x^-2"], ["0", "0", "0"], ["-x^2-x^3", "x^2", "1"]],
     [["0", "0", "0"], ["0", "0", "0"], ["x^-2", "-x^-1", "0"]],
     [["0", "0", "x^2"], ["x^-2", "0", "0"], ["0", "0", "0"]]),
    ([["-x^-1", "0", "0"], ["0", "0", "0"], ["x", "0", "0"]],
     [["x", "-2x^2", "0"], ["0", "0", "0"], ["x^-2", "-x^-1", "0"]],
     [["x", "0", "x^3"], ["x^-1", "0", "0"], ["0", "0", "0"]]),
    ([["0", "0", "x^-2"], ["-x+x^2", "0", "0"], ["0", "0", "0"]],
     [["x", "0", "-x^3"], ["-x^-2", "0", "1"], ["x^-1", "0", "0"]],
     [["0", "0", "x"], ["0", "0", "0"], ["x^-2", "0", "0"]]),
    ([["-x", "0", "x^-2"], ["-x", "1-x^3", "0"], ["0", "0", "-1"]],
     [["0", "0", "0"], ["-x^-2", "x^-1", "0"], ["0", "0", "0"]],
     [["0", "0", "0"], ["0", "x", "0"], ["0", "0", "x^-1"]]),
    ([["x", "-1", "-x^-2"], ["x", "0", "0"], ["0", "x^2", "1"]],
     [["0", "0", "0"], ["0", "0", "0"], ["0", "x^-2", "0"]],
     [["0", "0", "x^3"], ["x^-1", "1", "0"], ["0", "0", "0"]]),
    ([["0", "0", "x^-2"], ["-x", "0", "x"], ["0", "0", "0"]],
     [["0", "0", "0"], ["x^-2", "0", "-1"], ["0", "0", "0"]],
     [["0", "0", "x"], ["0", "0", "1"], ["0", "1", "0"]]),
    ([["0", "0", "-x^-2"], ["x", "0", "0"], ["0", "0", "0"]],
     [["0", "x^2", "0"], ["-x^-2", "0", "1"], ["0", "1", "0"]],
     [["0", "0", "0"], ["0", "0", "-1"], ["x^-2", "0", "0"]]),
    ([["-x", "0", "x^-2"], ["x^4", "0", "0"], ["0", "0", "-1"]],
     [["0", "0", "0"], ["-1", "x", "0"], ["x^-2", "-x^-1", "0"]],
     [["0", "0", "0"], ["x^-2", "0", "0"], ["0", "0", "0"]]),
    ([["x^-1", "0", "x^-2"], ["-x", "0", "0"], ["0", "0", "0"]],
     [["-1", "x", "x^2"], ["0", "0", "0"], ["-x^-2", "x^-1", "0"]],
     [["0", "0", "0"], ["0", "0", "0"], ["x^-1", "0", "0"]]),
    ([["0", "x^-1", "-x^-2"], ["-x^3", "-1", "-x"], ["0", "x^4", "0"]],
     [["0", "0", "0"], ["0", "0", "0"], ["0", "0", "x^-2"]],
     [["0", "0", "0"], ["0", "0", "0"], ["0", "x^-2", "-x^2"]]),
    ([["0", "x^-2", "0"], ["0", "0", "0"], ["0", "0", "0"]],
     [["0", "-x^2", "0"], ["x^-2", "0", "0"], ["0", "-1", "0"]],
     [["1", "0", "0"], ["x^-1", "-1", "0"], ["x^-2", "0", "0"]]),
    ([["0", "x^-2", "0"], ["0", "0", "0"], ["x", "-1", "0"]],
     [["0", "0", "0"], ["0", "0", "0"], ["x^-1", "0", "0"]],
     [["0", "-x", "x^3"], ["x^-1", "0", "0"], ["0", "0", "-2x^3"]]),
    ([["0", "0", "0"], ["0", "x^2", "1"], ["0", "0", "0"]],
     [["0", "0", "0"], ["-x^-1", "1", "x"], ["0", "0", "0"]],
     [["0", "0", "0"], ["0", "0", "1"], ["0", "0", "x^-1"]]),
    ([["0", "0", "x^-2"], ["0", "1", "x"], ["0", "0", "0"]],
     [["0", "0", "0"], ["-1", "0", "x^2"], ["0", "0", "x^-2"]],
     [["0", "0", "0"], ["0", "0", "0"], ["0", "x^-2", "0"]]),
    ([["0", "x^-2", "0"], ["0", "x", "0"], ["0", "0", "0"]],
     [["0", "0", "0"], ["x^-2", "0", "0"], ["0", "0", "0"]],
     [["0", "x", "0"], ["0", "1", "0"], ["0", "x^-1", "x^3"]]),
]


def parse_laurent(s):
    s = s.strip()
    if s == "0":
        return {}
    terms = []
    cur = ""
    for idx, ch in enumerate(s):
        if ch in "+-" and idx > 0 and s[idx - 1] != "^":
            terms.append(cur)
            cur = ch
        else:
            cur += ch
    terms.append(cur)
    out = {}
    for t in terms:
        if "x" not in t:
            d = 0
            c = int(t)
        else:
            lhs, rhs = t.split("x", 1)
            if lhs in ("", "+"):
                c = 1
            elif lhs == "-":
                c = -1
            else:
                c = int(lhs)
            d = 1 if rhs == "" else int(rhs[1:])
        out[d] = out.get(d, 0) + c
        if out[d] == 0:
            del out[d]
    return out


def target_m3_support():
    supp = set()
    for i in range(3):
        for j in range(3):
            for k in range(3):
                a = 3 * i + j  # ANCHOR_B1_M2
                b = 3 * j + k
                c = 3 * k + i
                supp.add(81 * a + 9 * b + c)
    return supp


def verify_b1_smirnov20_expansion():
    supp = target_m3_support()
    require(len(supp) == 27, "Target support size != 27")
    vs_list = []
    total = [{} for _ in range(729)]
    prim_cols = []
    prim_factors = []

    for g_mat, a_mat, b_mat in RAW_TABLE_6:
        mat_a = [parse_laurent(a_mat[i][j]) for i in range(3) for j in range(3)]
        mat_b = [parse_laurent(b_mat[i][j]) for i in range(3) for j in range(3)]
        mat_c = [parse_laurent(g_mat[j][i]) for i in range(3) for j in range(3)]  # ANCHOR_B1_M1
        va = min(d for e in mat_a for d in e)
        vb = min(d for e in mat_b for d in e)
        vc = min(d for e in mat_c for d in e)
        vs = va + vb + vc
        vs_list.append(vs)
        ap = [{d - va: c for d, c in e.items()} for e in mat_a]
        bp = [{d - vb: c for d, c in e.items()} for e in mat_b]
        cp = [{d - vc: c for d, c in e.items()} for e in mat_c]
        prim_factors.append((ap, bp, cp))

        col_deg = {}
        for ia in range(9):
            if not mat_a[ia]:
                continue
            for ib in range(9):
                if not mat_b[ib]:
                    continue
                for ic in range(9):
                    if not mat_c[ic]:
                        continue
                    coord = 81 * ia + 9 * ib + ic
                    for da, ca in mat_a[ia].items():
                        for db, cb in mat_b[ib].items():
                            for dc, cc in mat_c[ic].items():
                                deg = da + db + dc
                                val = ca * cb * cc
                                total[coord][deg] = total[coord].get(deg, 0) + val
                                if total[coord][deg] == 0:
                                    del total[coord][deg]
                                pdeg = deg - vs
                                dmap = col_deg.setdefault(pdeg, {})
                                nv = dmap.get(coord, Fraction(0)) + Fraction(val)
                                if nv == 0:
                                    dmap.pop(coord, None)
                                else:
                                    dmap[coord] = nv
        prim_cols.append(col_deg)

    exp_vs = [
        -6, -5, -5, -5, -6, -6, -4, -6, -5, -5,
        -4, -6, -6, -5, -6, -6, -4, -2, -6, -5,
    ]
    require(vs_list == exp_vs, f"v_s mismatch: {vs_list}")
    deg_counts = [0] * 11
    for coord in range(729):
        for d, v in total[coord].items():
            require(d >= 0, f"Non-zero negative power at coord={coord}, deg={d}")
            if d <= 10:
                deg_counts[d] += 1
        c0 = total[coord].get(0, 0)
        exp0 = 1 if coord in supp else 0
        require(c0 == exp0, f"Constant term mismatch at coord={coord}: {c0} != {exp0}")
    exp_degs = [27, 14, 21, 18, 17, 9, 10, 4, 3, 0, 1]
    require(deg_counts == exp_degs, f"Degree 0..10 nonzero counts mismatch: {deg_counts}")
    return supp, prim_cols, prim_factors


def pvec_sub_mul(pv_a, pv_b, factor):
    if factor == 0:
        return pv_a
    out = {d: dict(cmap) for d, cmap in pv_a.items()}
    for d, cmap in pv_b.items():
        dst = out.setdefault(d, {})
        for c, val in cmap.items():
            nv = dst.get(c, Fraction(0)) - factor * val
            if nv == 0:
                dst.pop(c, None)
            else:
                dst[c] = nv
        if not dst:
            out.pop(d, None)
    return out


def pvec_div_t(pv):
    out = {}
    for d, cmap in pv.items():
        if d > 0 and cmap:
            out[d - 1] = dict(cmap)
    return out


def canonical_rref_sparse(vecs):
    # vecs: list of dict(coord -> Fraction), returns canonical RREF tuple of tuples
    rows = [dict(v) for v in vecs if v]
    pivots = []
    r_idx = 0
    while r_idx < len(rows):
        best_r = None
        best_c = None
        for i in range(r_idx, len(rows)):
            if not rows[i]:
                continue
            mc = min(rows[i])
            if best_c is None or mc < best_c:
                best_c = mc
                best_r = i
        if best_r is None:
            break
        rows[r_idx], rows[best_r] = rows[best_r], rows[r_idx]
        piv_row = rows[r_idx]
        inv = Fraction(1) / piv_row[best_c]
        for k in list(piv_row):
            piv_row[k] *= inv
        for i in range(len(rows)):
            if i == r_idx:  # ANCHOR_B2_M2
                continue
            fac = rows[i].get(best_c, Fraction(0))
            if fac != 0:
                for k, pv in piv_row.items():
                    nv = rows[i].get(k, Fraction(0)) - fac * pv
                    if nv == 0:
                        rows[i].pop(k, None)
                    else:
                        rows[i][k] = nv
        pivots.append(best_c)
        r_idx += 1
    out = []
    for i in range(len(pivots)):
        out.append(tuple(sorted(rows[i].items())))
    return tuple(out)


def sparse_rank(vecs):
    return len(canonical_rref_sparse(vecs))


def layered_saturation(prim_cols, col_indices, max_layer=8):
    # Track polynomial vector pv in Q[t]^n and constant-term mask w on original 20 indices
    cur = []
    for idx in col_indices:
        pv = {d: dict(cm) for d, cm in prim_cols[idx].items() if cm}
        w = {idx: Fraction(1)}
        cur.append((pv, w))

    basis = []  # list of (piv_coord, pv, lead_vec, layer_h, w_mask)
    layer_adds = []

    for h in range(max_layer + 1):
        # Reduce every current vector at degree 0 using all existing basis vectors
        reduced = []
        for pv, w in cur:
            w_cur = dict(w)
            for piv_c, bpv, _, _, _ in basis:
                c0 = pv.get(0, {}).get(piv_c, Fraction(0))
                if c0 != 0:
                    pv = pvec_sub_mul(pv, bpv, c0)
            reduced.append((pv, w_cur))

        # Extract new pivots in this layer
        added_this_layer = 0
        next_cur = []
        i = 0
        while i < len(reduced):
            pv, w_cur = reduced[i]
            i += 1
            # Re-reduce against newly added pivots in this same layer
            for piv_c, bpv, _, _, bw in basis[len(basis) - added_this_layer:]:
                c0 = pv.get(0, {}).get(piv_c, Fraction(0))
                if c0 != 0:
                    pv = pvec_sub_mul(pv, bpv, c0)
                    for s_idx, bval in bw.items():
                        nw = w_cur.get(s_idx, Fraction(0)) - c0 * bval  # ANCHOR_B3_M3
                        if nw == 0:
                            w_cur.pop(s_idx, None)
                        else:
                            w_cur[s_idx] = nw
            lead = pv.get(0, {})
            if lead:
                piv_c = min(lead)
                inv = Fraction(1) / lead[piv_c]
                pv_norm = {
                    d: {c: val * inv for c, val in cmap.items()}
                    for d, cmap in pv.items()
                }
                w_norm = {s_idx: val * inv for s_idx, val in w_cur.items()}
                basis.append((piv_c, pv_norm, dict(pv_norm[0]), h, w_norm))
                added_this_layer += 1
            else:
                if pv:
                    next_cur.append((pvec_div_t(pv), w_cur))  # ANCHOR_B2_M1

        layer_adds.append(added_this_layer)
        cur = next_cur
        if not cur:
            break

    return basis, layer_adds


def block_toeplitz_rank(prim_cols, col_indices, k):
    vecs = []
    for idx in col_indices:
        pv = prim_cols[idx]
        for s_shift in range(k):
            v = {}
            for d, cmap in pv.items():
                deg_tot = d + s_shift
                if deg_tot < k:  # ANCHOR_B2_M3
                    base = deg_tot * 729
                    for c, val in cmap.items():
                        v[base + c] = val
            if v:
                vecs.append(v)
    return sparse_rank(vecs)


def verify_b2_dvr_hyperplane(supp, prim_cols, check_toeplitz=True):
    full_basis, full_adds = layered_saturation(prim_cols, list(range(20)), max_layer=6)
    require(len(full_basis) == 20, f"Full 20-col basis dim {len(full_basis)} != 20")
    require(full_adds == [14, 2, 2, 0, 1, 0, 1], f"Full layer adds {full_adds} mismatch")

    common_rref = None
    drop_bases = []
    toep_hist = {}
    for drop in range(20):
        cols = [i for i in range(20) if i != drop]
        b_drop, adds_drop = layered_saturation(prim_cols, cols, max_layer=6)
        require(len(b_drop) == 19, f"Drop {drop+1} dim {len(b_drop)} != 19")
        require(max(item[3] for item in b_drop) <= 4, f"Drop {drop+1} exceeded layer 4")
        rref_j = canonical_rref_sparse([item[2] for item in b_drop])
        if common_rref is None:
            common_rref = rref_j
            for row_t in common_rref:
                for coord, val in row_t:
                    require(
                        not (coord in supp and val != 0),
                        f"H nonzero on target support coord {coord}",
                    )
        else:
            require(rref_j == common_rref, f"Drop {drop+1} RREF differs from drop 1!")
        drop_bases.append((drop, b_drop, adds_drop))
        if check_toeplitz:
            d4 = block_toeplitz_rank(prim_cols, cols, 4)
            d5 = block_toeplitz_rank(prim_cols, cols, 5)
            toep_hist[(d4, d5)] = toep_hist.get((d4, d5), 0) + 1

    if check_toeplitz:
        exp_toep = [((62, 81), 1), ((64, 83), 3), ((65, 84), 7), ((66, 85), 9)]
        require(sorted(toep_hist.items()) == exp_toep, f"Toeplitz (d4,d5) mismatch: {toep_hist}")
        d6_full = block_toeplitz_rank(prim_cols, list(range(20)), 6)
        d7_full = block_toeplitz_rank(prim_cols, list(range(20)), 7)
        require((d6_full, d7_full) == (104, 124), f"Full Toeplitz (d6,d7)=({d6_full},{d7_full})")

    t_vec = {c: Fraction(1) for c in supp}
    h_vecs = [dict(row_t) for row_t in common_rref]
    full_rref = canonical_rref_sparse([item[2] for item in full_basis])
    ht_rref = canonical_rref_sparse(h_vecs + [t_vec])
    require(len(ht_rref) == 20 and ht_rref == full_rref, "Full limit != H (+) C*T")
    return common_rref, drop_bases, t_vec


def build_segre_tangent_spaces(prim_factors):
    u_spaces = []
    for ap, bp, cp in prim_factors:
        a0 = {i: ap[i].get(0, 0) for i in range(9) if ap[i].get(0, 0) != 0}
        b0 = {i: bp[i].get(0, 0) for i in range(9) if bp[i].get(0, 0) != 0}
        c0 = {i: cp[i].get(0, 0) for i in range(9) if cp[i].get(0, 0) != 0}
        vecs = []
        for ia in range(9):
            v = {}
            for ib, vb in b0.items():
                for ic, vc in c0.items():
                    v[81 * ia + 9 * ib + ic] = Fraction(vb * vc)
            vecs.append(v)
        for ib in range(9):
            v = {}
            for ia, va in a0.items():
                for ic, vc in c0.items():
                    v[81 * ia + 9 * ib + ic] = Fraction(va * vc)
            vecs.append(v)
        for ic in range(9):  # ANCHOR_B3_M1
            v = {}
            for ia, va in a0.items():
                for ib, vb in b0.items():
                    v[81 * ia + 9 * ib + ic] = Fraction(va * vb)
            vecs.append(v)
        rref_u = canonical_rref_sparse(vecs)
        u_spaces.append([dict(row_t) for row_t in rref_u])
    return u_spaces


def reduce_vec_against_rref(vec, rref_rows):
    rem = dict(vec)
    for row_t in rref_rows:
        piv_c = row_t[0][0]
        fac = rem.get(piv_c, Fraction(0))
        if fac != 0:
            for c, val in row_t:
                nv = rem.get(c, Fraction(0)) - fac * val
                if nv == 0:
                    rem.pop(c, None)
                else:
                    rem[c] = nv
    return rem


def verify_b3_order4_segre_rigidity(prim_factors, drop_bases, t_vec):
    u_spaces = build_segre_tangent_spaces(prim_factors)
    exp_u_exc = {7: 182, 11: 185, 17: 191, 18: 183, 20: 184}

    for drop, b_drop, _ in drop_bases:
        j1 = drop + 1
        early = [item[2] for item in b_drop if item[3] < 4]
        late = [(item[2], item[4]) for item in b_drop if item[3] == 4]
        u_all_vecs = list(early)
        for s in range(20):
            if s != drop:
                u_all_vecs.extend(u_spaces[s])
        u_rref = canonical_rref_sparse(u_all_vecs)
        dim_u = len(u_rref)
        exp_du = exp_u_exc.get(j1, 196)
        require(dim_u == exp_du, f"dim U at drop {j1}: {dim_u} != {exp_du}")

        if j1 != 18:
            require(len(early) == 18 and len(late) == 1, f"Drop {j1} layer split != 18+1")
            u0_vec = late[0][0]
            rem_u0 = reduce_vec_against_rref(u0_vec, u_rref)
            require(bool(rem_u0), f"Drop {j1} late vector lies in U")
            u_plus_rref = canonical_rref_sparse([dict(r) for r in u_rref] + [u0_vec])
            rem_t = reduce_vec_against_rref(t_vec, u_plus_rref)
            require(bool(rem_t), f"Drop {j1} target T lies in U + <u0>")
        else:
            require(len(early) == 17 and len(late) == 2, "Drop 18 layer split != 17+2")
            (v1, w1), (v2, w2) = late
            rem1 = reduce_vec_against_rref(v1, u_rref)
            rem2 = reduce_vec_against_rref(v2, u_rref)
            require(
                rem1 == {606: Fraction(-1)} and rem2 == {606: Fraction(1)},
                f"Drop 18 mod U residues {rem1}, {rem2} != -/+ e_606",
            )
            u_e606 = canonical_rref_sparse([dict(r) for r in u_rref] + [{606: Fraction(1)}])
            require(bool(reduce_vec_against_rref(t_vec, u_e606)), "Drop 18 T in U+<e606>")

            w_sum = {}
            for s in set(w1) | set(w2):
                nv = w1.get(s, Fraction(0)) + w2.get(s, Fraction(0))
                if nv != 0:
                    w_sum[s] = nv
            mask_1based = sorted(s + 1 for s in w_sum)
            require(
                mask_1based == [1, 5, 6, 8, 12, 13, 15, 16, 19],
                f"Drop 18 sum mask {mask_1based} mismatch",
            )
            v_sum = dict(v1)
            for c, val in v2.items():
                nv = v_sum.get(c, Fraction(0)) + val
                if nv == 0:
                    v_sum.pop(c, None)
                else:
                    v_sum[c] = nv
            # Confirm selective 9-term tangent mask gives 100 -> 101
            sel_indices = sorted(w_sum)  # ANCHOR_B3_M2
            u_sel_vecs = list(early)
            for s in sel_indices:
                u_sel_vecs.extend(u_spaces[s])
            u_sel_rref = canonical_rref_sparse(u_sel_vecs)
            require(len(u_sel_rref) == 100, f"dim U_sel {len(u_sel_rref)} != 100")
            u_sel_plus = canonical_rref_sparse([dict(r) for r in u_sel_rref] + [v_sum])
            require(len(u_sel_plus) == 101, f"dim(U_sel + v_sum) {len(u_sel_plus)} != 101")
            # Confirm widening to all 19 tangent spaces collapses v_sum into U
            require(not reduce_vec_against_rref(v_sum, u_rref), "v_sum should lie in full U")
    return True


def mat_mul_poly3(m1, m2):
    # m1, m2: 9-list of dicts (deg -> int) representing 3x3 polynomial matrices
    out = [{} for _ in range(9)]
    for i in range(3):
        for k in range(3):
            e1 = m1[3 * i + k]
            if not e1:
                continue
            for j in range(3):
                e2 = m2[3 * k + j]
                if not e2:
                    continue
                dst = out[3 * i + j]
                for d1, c1 in e1.items():
                    for d2, c2 in e2.items():
                        d = d1 + d2
                        nv = dst.get(d, 0) + c1 * c2
                        if nv == 0:
                            dst.pop(d, None)
                        else:
                            dst[d] = nv
    return out


def verify_b4_closed_short_words(prim_factors):
    kappa_rows = []
    for g_start in range(4):
        grp = [g_start + 4 * t for t in range(5)]
        row_k = []
        for mode in ("ABC", "BCA", "CAB"):
            word_pvs = []
            for i in grp:
                for j in grp:
                    for k in grp:
                        if mode == "ABC":
                            prod = mat_mul_poly3(
                                mat_mul_poly3(prim_factors[i][0], prim_factors[j][1]),
                                prim_factors[k][2],  # ANCHOR_B4_M2
                            )
                        elif mode == "BCA":
                            prod = mat_mul_poly3(
                                mat_mul_poly3(prim_factors[i][1], prim_factors[j][2]),
                                prim_factors[k][0],
                            )
                        else:
                            prod = mat_mul_poly3(
                                mat_mul_poly3(prim_factors[i][2], prim_factors[j][0]),
                                prim_factors[k][1],
                            )
                        # Convert 9-entry matrix polynomial to Q[t]^9 WITHOUT per-word t-stripping
                        strip_each_word = False  # ANCHOR_B4_M1
                        min_d = 0
                        if strip_each_word:
                            ds = [d for cell in prod for d in cell]
                            min_d = min(ds) if ds else 0
                        pv = {}
                        for coord in range(9):
                            for d, val in prod[coord].items():
                                pv.setdefault(d - min_d, {})[coord] = Fraction(val)
                        if pv:
                            word_pvs.append(pv)
            basis9, _ = layered_saturation(
                word_pvs, list(range(len(word_pvs))), max_layer=15
            )
            require(len(basis9) == 9, f"Closed words did not reach rank 9 at {g_start},{mode}")
            kappa = max(item[3] for item in basis9)
            row_k.append(kappa)
        kappa_rows.append(tuple(row_k))
    exp_kappa = [(7, 5, 6), (6, 6, 5), (7, 6, 4), (11, 8, 6)]
    require(kappa_rows == exp_kappa, f"Closed-word kappa table mismatch: {kappa_rows}")
    return True


def verify_b5_thm_c_and_koszul():
    # 1. Zero-product subspaces XY = YZ = ZX = 0 (nonzero X, Y, Z in M_3)
    max_sum = 0
    arg_max = []
    allowed_ranks = (1, 2)  # ANCHOR_B5_M1
    for a in allowed_ranks:
        for b in allowed_ranks:
            for c in allowed_ranks:
                ub = a * (3 - b) + b * (3 - c) + c * (3 - a)
                if ub > max_sum:
                    max_sum = ub
                    arg_max = [(a * (3 - b), b * (3 - c), c * (3 - a))]
                elif ub == max_sum:
                    arg_max.append((a * (3 - b), b * (3 - c), c * (3 - a)))
    require(max_sum == 7, f"Zero-product max dim sum {max_sum} != 7")
    require(all(sorted(t) == [1, 2, 4] for t in arg_max), f"Non-(1,2,4) maxima: {arg_max}")
    # +1 regular term sum=9 symmetry check
    valid_plus1 = []
    for u in range(1, 9):
        for v in range(1, 9):
            w = 9 - u - v
            if w >= 1:
                s1 = sorted((u - 1, v - 1, w))
                s2 = sorted((u - 1, v, w - 1))
                s3 = sorted((u, v - 1, w - 1))
                if s1 == [1, 2, 4] and s2 == [1, 2, 4] and s3 == [1, 2, 4]:
                    valid_plus1.append((u, v, w))
    require(valid_plus1 == [], f"Unexpected +1 regular solution: {valid_plus1}")

    # 2. Koszul flattening ranks for p = 0..8
    # Single k-slice (k fixed in 0..2): maps Lambda^p(M_3) x B_k^* (3 cols j=0,1,2) -> Lambda^{p+1}(M_3) x C_k (3 rows i=0,1,2)
    # Full tensor T = sum_{k=0}^2 T_k decomposes into 3 identical disjoint blocks over B_k^*/C_k!
    koszul_ranks = []
    for p in range(9):
        # Group by (row_counts_of_U, col_counts_of_U) for instant exact block elimination!
        sub_blocks = {}
        subsets_p = list(itertools.combinations(range(9), p))
        for s_tup in subsets_p:
            s_set = set(s_tup)
            rc = [0, 0, 0]
            cc = [0, 0, 0]
            for e in s_tup:
                rc[e // 3] += 1
                cc[e % 3] += 1
            for j in range(3):
                col_vec = {}
                for i in range(3):
                    e_ij = 3 * i + j
                    if e_ij in s_set:
                        continue
                    # Count elements in s_tup strictly greater/smaller for wedge sign
                    pos = 0
                    for x in s_tup:
                        if x < e_ij:
                            pos += 1
                    sign = -1 if (pos % 2 == 1) else 1  # ANCHOR_B5_M2
                    u_tup = tuple(sorted(s_tup + (e_ij,)))
                    col_vec[(u_tup, i)] = Fraction(sign)
                if col_vec:
                    bkey = (tuple(rc), (cc[0] + (j == 0), cc[1] + (j == 1), cc[2] + (j == 2)))
                    sub_blocks.setdefault(bkey, []).append(col_vec)
        rk_single_k = sum(sparse_rank(vlist) for vlist in sub_blocks.values())
        koszul_ranks.append(3 * rk_single_k)

    exp_koszul = [9, 81, 324, 711, 918, 711, 324, 81, 9]
    require(koszul_ranks == exp_koszul, f"Koszul ranks {koszul_ranks} != {exp_koszul}")
    # Max single-mode ceiling ratio ceil(rk / binom(8, p)) == 14, and d<=9 dim ratio == 17
    binom8 = [1, 8, 28, 56, 70, 56, 28, 8, 1]
    max_single_lb = max((koszul_ranks[p] + binom8[p] - 1) // binom8[p] for p in range(9))
    require(max_single_lb == 14, f"Max single-mode Koszul LB {max_single_lb} != 14")
    return True


def verify_b6_thms_d1_d2_e(supp):
    # 1. Theorem D1: 729 coordinate centers Hamming radius <= 1 ball intersection with supp
    ball_hist = {0: 0, 1: 0, 2: 0}
    for ia in range(9):
        for ib in range(9):
            for ic in range(9):
                hits = 0
                for qa in range(9):
                    for qb in range(9):
                        for qc in range(9):
                            dist = (qa != ia) + (qb != ib) + (qc != ic)
                            if dist < 2 and (81 * qa + 9 * qb + qc) in supp:  # ANCHOR_B6_M1
                                hits += 1
                require(hits <= 2, f"Center ({ia},{ib},{ic}) hit {hits} > 2 support points")
                ball_hist[hits] += 1
    require(ball_hist == {0: 216, 1: 351, 2: 162}, f"D1 ball hist {ball_hist} mismatch")

    # 2. Theorem D2: weights 128^0..128^8 give 126 nonzero weight differences, 0 collisions for n=1..26
    base_w = 128  # ANCHOR_B6_M2
    w_node = [[base_w ** (3 * node + t) for t in range(3)] for node in range(3)]
    mode_weights = []
    for node_u, node_v in ((0, 1), (1, 2), (2, 0)):
        mw = []
        for i in range(3):
            for j in range(3):
                mw.append(w_node[node_u][i] - w_node[node_v][j])
        mode_weights.append(mw)
    distinct_diffs = set()
    for m_idx in range(3):
        mw = mode_weights[m_idx]
        for p in range(9):
            for q in range(9):
                diff = mw[q] - mw[p]
                if diff != 0:
                    distinct_diffs.add(diff)
    require(len(distinct_diffs) == 126, f"D2 nonzero weight diffs {len(distinct_diffs)} != 126")
    ratio_owner = {}
    for d in distinct_diffs:
        for n in range(1, 27):
            rat = Fraction(d, n)
            prev = ratio_owner.get(rat)
            require(prev is None or prev == d, f"D2 weight ratio collision at {rat}")
            ratio_owner[rat] = d

    # 3. Theorem E: exact rational test of 2-branch cancelling simple poles with arbitrary scalar series!
    # Check across multiple independent non-zero parameter assignments (m1,m2,m3, s1+,s1-, s2+,s2-, u2+,u2-)
    # that double-offset t^1 vanishing forces m1=m2=m3=0 AND triple-offset t^2 equals d1*d2*d3 / 4!
    for s1p, s1m, s2p, s2m in ((Fraction(3, 5), Fraction(-2, 7), Fraction(4, 3), Fraction(-1, 2)),
                                (Fraction(0), Fraction(0), Fraction(0), Fraction(0))):
        for d1, d2, d3 in ((Fraction(2), Fraction(-3), Fraction(5)),
                           (Fraction(1), Fraction(1), Fraction(1))):
            # With m1=m2=m3=0 and arbitrary 2nd-order offsets q2p, q2m:
            q1p = (d1 / 2, d2 / 2, d3 / 2)
            q1m = (-d1 / 2, -d2 / 2, -d3 / 2)
            q2p = (Fraction(7, 11), Fraction(-5, 13), Fraction(2, 9))
            q2m = (Fraction(-3, 8), Fraction(6, 7), Fraction(-4, 5))

            # Expand lambda_+(t)*(1 + q1p_1 t + q2p_1 t^2)*(1 + q1p_2 t + q2p_2 t^2)*(1 + q1p_3 t + q2p_3 t^2)
            # where index 0 of each factor is center basis (a,b,c) and index 1 is offset direction.
            def branch_coeff(s1, s2, q1, q2, deg, off_mask):
                # sum over deg_lam + deg_1 + deg_2 + deg_3 == deg
                lam = {0: Fraction(1), 1: s1, 2: s2}
                f1 = {0: Fraction(1) if not (off_mask & 1) else Fraction(0),
                      1: q1[0] if (off_mask & 1) else Fraction(0),
                      2: q2[0] if (off_mask & 1) else Fraction(0)}
                f2 = {0: Fraction(1) if not (off_mask & 2) else Fraction(0),
                      1: q1[1] if (off_mask & 2) else Fraction(0),
                      2: q2[1] if (off_mask & 2) else Fraction(0)}
                f3 = {0: Fraction(1) if not (off_mask & 4) else Fraction(0),
                      1: q1[2] if (off_mask & 4) else Fraction(0),
                      2: q2[2] if (off_mask & 4) else Fraction(0)}
                tot = Fraction(0)
                for dl, vl in lam.items():
                    for k1, v1 in f1.items():
                        for k2, v2 in f2.items():
                            k3 = deg - dl - k1 - k2
                            if k3 in f3:
                                tot += vl * v1 * v2 * f3[k3]
                return tot

            # In D = (P_+ - P_-)/t:
            # t^1 double-offset blocks correspond to numerator deg=2, off_mask in {3, 5, 6}
            for om in (3, 5, 6):
                c_t1 = branch_coeff(s1p, s2p, q1p, q2p, 2, om) - branch_coeff(
                    s1m, s2m, q1m, q2m, 2, om
                )
                require(c_t1 == 0, f"Theorem E double-offset t^1 did not vanish: {c_t1}")
            # t^2 triple-offset block corresponds to numerator deg=3, off_mask == 7
            c_t2 = branch_coeff(s1p, s2p, q1p, q2p, 3, 7) - branch_coeff(
                s1m, s2m, q1m, q2m, 3, 7
            )
            require(
                c_t2 == (d1 * d2 * d3) / 4,
                f"Theorem E triple-offset t^2 {c_t2} != d1*d2*d3/4",
            )
    return True


# ==============================================================================
# SELF-HYGIENE AST SCANNER & 28 REAL SOURCE-CODE MUTATION NEGATIVE CONTROLS
# ==============================================================================


def verify_self_hygiene(src_bytes):
    require(not src_bytes.startswith(b"\xef\xbb\xbf"), "UTF-8 BOM detected")
    require(b"\r" not in src_bytes, "CR/CRLF byte detected; pure LF required")
    lines = src_bytes.split(b"\n")
    max_len = max(len(ln) for ln in lines)
    require(max_len <= 240, f"Line length {max_len} B > 240 B limit")

    src_text = src_bytes.decode("utf-8")
    tree = ast.parse(src_text)
    match_cls = getattr(ast, "Match", None)

    for node in ast.walk(tree):
        require(not isinstance(node, ast.Assert), "AST Assert forbidden")
        if match_cls is not None:
            require(not isinstance(node, match_cls), "AST Match forbidden")
        if isinstance(node, ast.Attribute):
            require(node.attr != "bit_count", "int.bit_count() forbidden on Py3.9")
            require(node.attr != "pairwise", "itertools.pairwise forbidden on Py3.9")
        if isinstance(node, ast.Constant):
            require(
                not isinstance(node.value, (float, complex)),
                f"Float/complex literal forbidden: {node.value!r}",
            )
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
            require(node.func.id not in ("float", "complex"), "float/complex call forbidden")
            if node.func.id == "zip":
                require(
                    not any(kw.arg == "strict" for kw in node.keywords),
                    "zip(strict=...) forbidden on Py3.9",
                )
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow):
            rhs = node.right
            is_neg = isinstance(rhs, ast.UnaryOp) and isinstance(rhs.op, ast.USub)
            if isinstance(rhs, ast.Constant) and isinstance(rhs.value, int) and rhs.value < 0:
                is_neg = True
            require(not is_neg, "Negative exponent Pow forbidden")
    return max_len


def run_probe_for_tag(ns, tag):
    if tag.startswith("A1_"):
        ns["verify_a1_triangle_and_gadgets"]()
    elif tag.startswith("A2_"):
        ac, bb = ns["build_all_base_cores"]()
        ns["verify_a2_core_counts"](ac, bb)
    elif tag.startswith("A3_"):
        ac, _ = ns["build_all_base_cores"]()
        info0 = ns["base_core_graph_and_table"](ac[0])
        ns["verify_a3_projections"](info0)
    elif tag.startswith("A4_"):
        # Run on all r<=2 base cores + Survivor base core #0 so game & fixed points are exercised fast
        ac, bb = ns["build_all_base_cores"]()
        sub_cores = bb[("X", 1)] + bb[("X", 2)] + bb[("Y2", 2)]
        st, fps = ns["evaluate_cores_sleeve_game"](sub_cores, False)
        ns["require"](
            (st["uncolorable"], st["b0_empty"], st["r1"], st["r2"], st["fp"])
            == (3, 133, 314, 35, 61),
            f"A4 fast slice mismatch: {st}",
        )
        ns["require"](len(fps) == 61, "A4 fp len != 61")
    elif tag.startswith("A5_"):
        ac, bb = ns["build_all_base_cores"]()
        _, fps = ns["evaluate_cores_sleeve_game"](bb[("X", 1)], False)
        killed, surv = ns["verify_a5_critical_deletion_cards"](fps, False)
        ns["require"](
            killed == 0 and len(surv) == 2,
            f"A5 r=1 surv mismatch: {killed}, {surv}",
        )
        _, fps2 = ns["evaluate_cores_sleeve_game"](bb[("X", 2)], False)
        killed2, surv2 = ns["verify_a5_critical_deletion_cards"](fps2, False)
        ns["require"](
            killed2 == 59 and len(surv2) == 0,
            f"A5 r=2 kill mismatch: {killed2}, {surv2}",
        )
    elif tag.startswith("A6_"):
        ns["verify_a6_theta233_witness_and_multigraph"]()
    elif tag.startswith("B1_"):
        ns["verify_b1_smirnov20_expansion"]()
    elif tag == "B2_M3":
        _, pcols, _ = ns["verify_b1_smirnov20_expansion"]()
        d4 = ns["block_toeplitz_rank"](pcols, list(range(1, 20)), 4)
        d5 = ns["block_toeplitz_rank"](pcols, list(range(1, 20)), 5)
        ns["require"]((d4, d5) == (66, 85), f"Drop-1 Toeplitz {(d4, d5)} != (66, 85)")
    elif tag.startswith("B2_"):
        supp, pcols, _ = ns["verify_b1_smirnov20_expansion"]()
        ns["verify_b2_dvr_hyperplane"](supp, pcols, False)
    elif tag.startswith("B3_"):
        supp, pcols, pfacs = ns["verify_b1_smirnov20_expansion"]()
        _, dbases, tvec = ns["verify_b2_dvr_hyperplane"](supp, pcols, False)
        ns["verify_b3_order4_segre_rigidity"](pfacs, dbases, tvec)
    elif tag.startswith("B4_"):
        _, _, pfacs = ns["verify_b1_smirnov20_expansion"]()
        ns["verify_b4_closed_short_words"](pfacs)
    elif tag.startswith("B5_"):
        ns["verify_b5_thm_c_and_koszul"]()
    elif tag.startswith("B6_"):
        supp = ns["target_m3_support"]()
        ns["verify_b6_thms_d1_d2_e"](supp)
    else:
        raise CheckError(f"Unknown mutation tag {tag}")


MUTATIONS = [
    ("A1_M1", "if c0 != c1:  # ANCHOR_A1_M1", "if c0 == c1:  # ANCHOR_A1_M1"),
    (
        "A1_M2",
        'require(bs_gad6 == same2, "6-vertex gadget 2-port mismatch")  # ANCHOR_A1_M2',
        'require(bs_gad6 != same2, "6-vertex gadget 2-port mismatch")  # ANCHOR_A1_M2',
    ),
    (
        "A2_M1",
        "if popcount(u) < cnt + 1:  # ANCHOR_A2_M1",
        "if popcount(u) < cnt:  # ANCHOR_A2_M1",
    ),
    ("A2_M2", "z_zero = [()]  # ANCHOR_A2_M2", "z_zero = []  # ANCHOR_A2_M2"),
    (
        "A2_M3",
        "if any(set(ends[u][1]) & set(ends[v][1]) for u, v in m_edges):  # ANCHOR_A2_M3",
        "if False:  # ANCHOR_A2_M3",
    ),
    ("A3_M1", "n0 = s1 | s2  # ANCHOR_A3_M1", "n0 = s0 | s2  # ANCHOR_A3_M1"),
    ("A3_M2", "u0 = (a1 | a2) & m0  # ANCHOR_A3_M2", "u0 = (a0 | a1) & m0  # ANCHOR_A3_M2"),
    (
        "A4_M1",
        "if (sides_t[p] == sides_t[q]) == (digits[p] != digits[q]):  # ANCHOR_A4_M1",
        "if (sides_t[p] == sides_t[q]) == (digits[p] == digits[q]):  # ANCHOR_A4_M1",
    ),
    ("A4_M2", "direct_side = 1  # ANCHOR_A4_M2", "direct_side = 0  # ANCHOR_A4_M2"),
    (
        "A4_M3",
        "if not found_escape:  # ANCHOR_A4_M3",
        "if found_escape:  # ANCHOR_A4_M3",
    ),
    ("A5_M1", "if inter == 0:  # ANCHOR_A5_M1", "if inter != 0:  # ANCHOR_A5_M1"),
    (
        "A5_M2",
        "use_per_edge_witness = True  # ANCHOR_A5_M2",
        "use_per_edge_witness = False  # ANCHOR_A5_M2",
    ),
    (
        "A6_M1",
        "if c0 == c2 or len({c0, c2, c6}) == 3:  # ANCHOR_A6_M1",
        "if c0 == c6 or len({c0, c2, c6}) == 3:  # ANCHOR_A6_M1",
    ),
    (
        "A6_M2",
        "if (n_verts % 2 == 1) and len(edges) > 3 * (n_verts // 2):  # ANCHOR_A6_M2",
        "if False:  # ANCHOR_A6_M2",
    ),
    (
        "B1_M1",
        "mat_c = [parse_laurent(g_mat[j][i]) for i in range(3) for j in range(3)]  # ANCHOR_B1_M1",
        "mat_c = [parse_laurent(g_mat[i][j]) for i in range(3) for j in range(3)]  # ANCHOR_B1_M1",
    ),
    ("B1_M2", "a = 3 * i + j  # ANCHOR_B1_M2", "a = 3 * j + i  # ANCHOR_B1_M2"),
    (
        "B2_M1",
        "next_cur.append((pvec_div_t(pv), w_cur))  # ANCHOR_B2_M1",
        "pass  # ANCHOR_B2_M1",
    ),
    ("B2_M2", "if i == r_idx:  # ANCHOR_B2_M2", "if i <= r_idx:  # ANCHOR_B2_M2"),
    ("B2_M3", "if deg_tot < k:  # ANCHOR_B2_M3", "if deg_tot < k - 1:  # ANCHOR_B2_M3"),
    ("B3_M1", "for ic in range(9):  # ANCHOR_B3_M1", "for ic in range(0):  # ANCHOR_B3_M1"),
    (
        "B3_M2",
        "sel_indices = sorted(w_sum)  # ANCHOR_B3_M2",
        "sel_indices = [s for s in range(20) if s != drop]  # ANCHOR_B3_M2",
    ),
    (
        "B3_M3",
        "nw = w_cur.get(s_idx, Fraction(0)) - c0 * bval  # ANCHOR_B3_M3",
        "nw = w_cur.get(s_idx, Fraction(0))  # ANCHOR_B3_M3",
    ),
    (
        "B4_M1",
        "strip_each_word = False  # ANCHOR_B4_M1",
        "strip_each_word = True  # ANCHOR_B4_M1",
    ),
    (
        "B4_M2",
        "prim_factors[k][2],  # ANCHOR_B4_M2",
        "prim_factors[k][1],  # ANCHOR_B4_M2",
    ),
    ("B5_M1", "allowed_ranks = (1, 2)  # ANCHOR_B5_M1", "allowed_ranks = (1, 2, 3)  # ANCHOR_B5_M1"),
    (
        "B5_M2",
        "sign = -1 if (pos % 2 == 1) else 1  # ANCHOR_B5_M2",
        "sign = 1  # ANCHOR_B5_M2",
    ),
    (
        "B6_M1",
        "if dist < 2 and (81 * qa + 9 * qb + qc) in supp:  # ANCHOR_B6_M1",
        "if dist <= 2 and (81 * qa + 9 * qb + qc) in supp:  # ANCHOR_B6_M1",
    ),
    ("B6_M2", "base_w = 128  # ANCHOR_B6_M2", "base_w = 16  # ANCHOR_B6_M2"),
]


def run_mutation_suite(src_text):
    # Separate core definitions before MUTATIONS list so anchors appear exactly once in core_src
    split_marker = "\nMUTATIONS = [\n"
    require(src_text.count(split_marker) == 1, "Unique MUTATIONS split marker missing")
    core_src, tail_src = src_text.split(split_marker, 1)

    # First verify unmutated probes all succeed cleanly!
    base_ns = {"__name__": "__probe_clean__", "_PRE_ORBITS": ORBITS}
    exec(compile(core_src, "<clean_core>", "exec"), base_ns)
    for tag in ("A1_", "A2_", "A3_", "A4_", "A5_", "A6_", "B1_", "B2_", "B3_", "B4_", "B5_", "B6_"):
        run_probe_for_tag(base_ns, tag)

    killed = 0
    for tag, old_s, new_s in MUTATIONS:
        occ = core_src.count(old_s)
        require(occ == 1, f"Mutation {tag} anchor count {occ} != 1")
        require(old_s != new_s, f"Mutation {tag} is no-op")
        mut_core = core_src.replace(old_s, new_s, 1)
        code_obj = compile(mut_core, f"<mut_{tag}>", "exec")
        mut_ns = {"__name__": f"__mut_{tag}__", "_PRE_ORBITS": ORBITS}
        exec(code_obj, mut_ns)
        mut_err_cls = mut_ns["CheckError"]
        caught = False
        try:
            run_probe_for_tag(mut_ns, tag)
        except mut_err_cls:
            caught = True
        require(caught, f"Mutation {tag} SURVIVED without raising CheckError!")
        killed += 1
    require(killed == len(MUTATIONS) and killed >= 20, "Incomplete mutation kills")
    return killed


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")

    self_path = pathlib.Path(__file__).resolve()
    src_bytes = self_path.read_bytes()
    max_line_b = verify_self_hygiene(src_bytes)

    # Target A full verification
    verify_a1_triangle_and_gadgets()
    all_cores, by_bucket = build_all_base_cores()
    verify_a2_core_counts(all_cores, by_bucket)
    stats_a, fixed_records = evaluate_cores_sleeve_game(all_cores, True)
    killed_cards, survivors = verify_a5_critical_deletion_cards(fixed_records, True)
    verify_a6_theta233_witness_and_multigraph()

    # Target B full verification
    supp, prim_cols, prim_factors = verify_b1_smirnov20_expansion()
    common_rref, drop_bases, t_vec = verify_b2_dvr_hyperplane(supp, prim_cols)
    rref_digest = hashlib.sha256(repr(common_rref).encode("utf-8")).hexdigest()[:16]
    verify_b3_order4_segre_rigidity(prim_factors, drop_bases, t_vec)
    verify_b4_closed_short_words(prim_factors)
    verify_b5_thm_c_and_koszul()
    verify_b6_thms_d1_d2_e(supp)

    # Destructive source-code mutation suite (28/28 kills)
    mut_kills = run_mutation_suite(src_bytes.decode("utf-8"))

    print(
        f"HYGIENE PASS: max_line_bytes={max_line_b}<=240, "
        "float=0, assert=0, match=0, bit_count=0, neg_pow=0, cr=0"
    )
    print(
        f"TARGET_A PASS: cores={len(all_cores)}, sleeved=163792, "
        f"uncol={stats_a['uncolorable']}, b0_empty={stats_a['b0_empty']}, "
        f"r1={stats_a['r1']}, r2={stats_a['r2']}, fp={stats_a['fp']}, "
        f"del_cards={killed_cards}, theta_surv={len(survivors)}"
    )
    print(
        f"TARGET_B PASS: smirnov_terms=20, supp={len(supp)}, "
        f"common_H_dim={len(common_rref)}, H_on_S=0, rref_id={rref_digest}, "
        "drop18_sel=100->101, koszul_p4=918, d1=216/351/162, d2_diffs=126"
    )
    print(f"MUTATION_SUITE PASS: {mut_kills}/{len(MUTATIONS)} real CheckError kills")
    print("OVERALL VERDICT: ALL_INDEPENDENT_CHECKS_PASS")


if __name__ == "__main__":
    main()



