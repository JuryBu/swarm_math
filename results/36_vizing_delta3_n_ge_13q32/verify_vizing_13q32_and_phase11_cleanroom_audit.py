"""Clean-room INDEPENDENT VERIFIER for nagata_p11 (Char-5 Nagata) and viz_13q32 (Vizing stage).  """
import ast
import hashlib
import itertools
import json
import sys
from pathlib import Path


class CheckError(Exception):
    pass


def must(cond, msg):
    if not cond:
        raise CheckError(msg)


def p5_norm(terms):
    acc = {}
    for exps, val in terms:
        c = val % 5
        if c:
            acc[exps] = (acc.get(exps, 0) + c) % 5
    return tuple(sorted((k, v) for k, v in acc.items() if v))


def p5_add(a, b, scale_b=1):
    sb = scale_b % 5
    return p5_norm(list(a) + [(e, sb * v) for e, v in b])


def p5_mul(a, b):
    if not a or not b:
        return ()
    raw = []
    for (ax, ay, az), av in a:
        for (bx, by, bz), bv in b:
            raw.append(((ax + bx, ay + by, az + bz), av * bv))
    return p5_norm(raw)


def p5_pow(a, exp):
    must(exp >= 0, "negative exponent forbidden")
    out = (((0, 0, 0), 1),)
    base = a
    e = exp
    while e > 0:
        if e & 1:
            out = p5_mul(out, base)
        e >>= 1
        if e > 0:
            base = p5_mul(base, base)
    return out


def p5_deg(a, weights=(1, 1, 1)):
    if not a:
        return -1
    wx, wy, wz = weights
    return max(ex * wx + ey * wy + ez * wz for (ex, ey, ez), _ in a)


def p5_deriv(a, axis):
    raw = []
    for exps, v in a:
        m = exps[axis]
        if m % 5 != 0:
            nxt = list(exps)
            nxt[axis] = m - 1
            raw.append((tuple(nxt), v * m))
    return p5_norm(raw)


def p5_eval3(poly, fx, fy, fz):
    px = {0: (((0, 0, 0), 1),)}
    py = {0: (((0, 0, 0), 1),)}
    pz = {0: (((0, 0, 0), 1),)}
    for (ix, iy, iz), _ in poly:
        while ix not in px:
            m = max(px)
            px[m + 1] = p5_mul(px[m], fx)
        while iy not in py:
            m = max(py)
            py[m + 1] = p5_mul(py[m], fy)
        while iz not in pz:
            m = max(pz)
            pz[m + 1] = p5_mul(pz[m], fz)
    out = ()
    for (ix, iy, iz), c in poly:
        term = p5_mul(px[ix], p5_mul(py[iy], pz[iz]))
        out = p5_add(out, term, c)
    return out


def p5_wedge2_deg(f, g):
    df = [p5_deriv(f, k) for k in range(3)]
    dg = [p5_deriv(g, k) for k in range(3)]
    best = -1
    for u, v in ((0, 1), (0, 2), (1, 2)):
        minor = p5_add(p5_mul(df[u], dg[v]), p5_mul(df[v], dg[u]), 4)
        if minor:
            d = p5_deg(minor) + 2
            if d > best:
                best = d
    return best


def p5_jac3(f, g, h):
    d = [[p5_deriv(p, k) for k in range(3)] for p in (f, g, h)]
    c0 = p5_add(p5_mul(d[1][1], d[2][2]), p5_mul(d[1][2], d[2][1]), 4)
    c1 = p5_add(p5_mul(d[1][2], d[2][0]), p5_mul(d[1][0], d[2][2]), 4)
    c2 = p5_add(p5_mul(d[1][0], d[2][1]), p5_mul(d[1][1], d[2][0]), 4)
    t0 = p5_mul(d[0][0], c0)
    t1 = p5_mul(d[0][1], c1)
    t2 = p5_mul(d[0][2], c2)
    return p5_add(p5_add(t0, t1), t2)


def audit_ray_scales(max_s, max_d):
    odd_hits = []
    even_or_low_hits = 0
    for s in range(1, max_s + 1):
        for t in range(1, max_s + 1):
            for d in range(1, max_d + 1):
                num = 2 * s * d
                if num % t != 0:
                    continue
                h = num // t
                if (s - 2) * d < h:
                    if s >= 3 and t >= 3 and (s & 1) and (t & 1):
                        odd_hits.append((s, t, d, h))
                    else:
                        even_or_low_hits += 1
    for s, t, d, h in odd_hits:
        ok33 = (s, t) == (3, 3) and h == 2 * d
        ok35 = (s, t) == (3, 5) and d % 5 == 0 and 5 * h == 6 * d
        ok53 = (s, t) == (5, 3) and d % 3 == 0 and 3 * h == 10 * d
        must(ok33 or ok35 or ok53, "unexpected odd ray solution")
    must(even_or_low_hits > 0, "missing non-odd boundary witnesses")
    return len(odd_hits), even_or_low_hits


def f25_mul(u, v):
    a0, a1 = u
    b0, b1 = v
    return ((a0 * b0 + 2 * a1 * b1) % 5, (a0 * b1 + a1 * b0) % 5)


def audit_cube_and_f25():
    nz_quad = 0
    for u in range(5):
        for v in range(5):
            if u != 0 or v != 0:
                val = (u * u + u * v + v * v) % 5
                must(val != 0, "F5 cyclotomic root impossible")
                nz_quad += 1
    vx = (((1, 0, 0), 1),)
    vy = (((0, 1, 0), 1),)
    vz = (((0, 0, 1), 1),)
    samples = [
        p5_add(p5_pow(vx, 2), vy),
        p5_add(p5_pow(vx, 2), vy, 2),
        p5_add(p5_add(p5_pow(vx, 3), p5_mul(vx, vy)), vz),
        p5_add(p5_add(p5_pow(vx, 5), vy), vz, 4),
        p5_add(p5_mul(p5_pow(vx, 2), vy), p5_pow(vz, 2), 3),
    ]
    cubes = {p5_pow(p, 3) for p in samples}
    must(len(cubes) == len(samples), "cubeInject failed on F5[x,y,z]")
    ratios = 0
    for c in range(1, 5):
        for d in range(1, 5):
            ks = [k for k in range(1, 5) if (d * k * k * k) % 5 == c]
            must(len(ks) == 1, "unique cube ratio in F5*")
            b = samples[2]
            z = p5_add((), b, ks[0])
            must(p5_add((), p5_pow(b, 3), c) == p5_add((), p5_pow(z, 3), d), "ratio mismatch")
            ratios += 1
    omega = (2, 2)
    om2 = f25_mul(omega, omega)
    om3 = f25_mul(om2, omega)
    cyc = ((1 + omega[0] + om2[0]) % 5, (omega[1] + om2[1]) % 5)
    must(omega != (1, 0) and om3 == (1, 0) and cyc == (0, 0), "F25 cube-root counterexample")
    return nz_quad, len(cubes), ratios


def audit_swapped_five_and_gates():
    vx = (((1, 0, 0), 1),)
    vy = (((0, 1, 0), 1),)
    vz = (((0, 0, 1), 1),)
    f1 = p5_add(p5_pow(vx, 5), p5_mul(p5_pow(vx, 2), vy))
    f3 = p5_add(p5_pow(vx, 2), vz)
    w_deg = p5_wedge2_deg(f1, f3)
    p_rel = p5_add(p5_pow(vx, 2), p5_pow(vy, 5), 4)
    cancelled = p5_eval3(p_rel, f1, f3, ())
    c_deg = p5_deg(cancelled)
    must(w_deg == 5 and c_deg == 3 * 1 + w_deg, "swappedFive virtual peak bound")
    f1_alt = p5_add(f1, p5_pow(f3, 2), 2)
    must(p5_wedge2_deg(f1_alt, f3) == w_deg, "wedgeUnique failed")
    g1 = p5_add(p5_mul(p5_pow(vx, 2), vy), vz)
    g3 = p5_add(p5_mul(vx, p5_pow(vy, 2)), vx)
    indep_cases = 0
    for ix in range(4):
        for iy in range(4):
            if ix == 0 and iy == 0:
                continue
            pol = p5_add((((ix, iy, 0), 2),), (((0, iy, 0), 2),))
            sub = p5_eval3(pol, g1, g3, ())
            lead_exp = max(e for e, _ in sub)
            must(lead_exp == (2 * ix + iy, ix + 2 * iy, 0), "2D multidegree maxTable")
            if ix > 0:
                must(p5_deg(sub) >= p5_deg(g1), "secondIndependent positive X budget")
            indep_cases += 1
    r_poly = p5_add(vx, p5_pow(vy, 2))
    f2_base = vy
    u1 = p5_add(p5_pow(vx, 4), vz)
    u3 = p5_add(p5_pow(vx, 2), vy)
    rx_sub = p5_eval3(p5_deriv(r_poly, 0), u1, u3, ())
    jac_base = p5_jac3(u1, u3, f2_base)
    jac_res = p5_jac3(p5_eval3(r_poly, u1, u3, ()), u3, f2_base)
    must(jac_base != () and jac_res == p5_mul(rx_sub, jac_base), "residual chain rule")
    r_sub = p5_eval3(r_poly, u1, u3, ())
    pow_checks = 0
    for n in (1, 2, 5, 25):
        p_sub = p5_pow(r_sub, n)
        must(p5_deg(p_sub) == n * p5_deg(r_sub), "domain power degree")
        if n % 5 == 0:
            must(all(p5_deriv(p_sub, ax) == () for ax in range(3)), "Frobenius zero d(R^5)")
        pow_checks += 1
    return w_deg, c_deg, indep_cases, pow_checks


def p5_five_cols(poly, a_z):
    a4 = p5_pow(a_z, 4)
    cols = [() for _ in range(5)]
    rem = poly
    while rem:
        top_e, top_c = max(rem, key=lambda kv: kv[0][0] * 1000 + kv[0][1] * 30 + kv[0][2])
        ex, ey, ez = top_e
        if ex < 5:
            for (rx, ry, rz), rc in rem:
                cols[rx] = p5_add(cols[rx], (((0, ry, rz), rc),))
            break
        shift_poly = (((ex - 5, ey + 1, ez), top_c),)
        corr_poly = p5_mul((((ex - 4, ey, ez), top_c),), a4)
        rem = p5_add(rem, shift_poly)
        rem = p5_add(rem, corr_poly)
        rem = p5_add(rem, ((top_e, 4 * top_c),))
    return tuple(cols)


def audit_proper_and_equal_words():
    vx = (((1, 0, 0), 1),)
    vy = (((0, 1, 0), 1),)
    vz = (((0, 0, 1), 1),)
    p_xy = p5_add(p5_mul(p5_pow(vx, 2), vy), vy)
    w_outer = p5_add(p5_pow(vz, 3), vz, 2)
    pull_v = p5_eval3(w_outer, (), (), p_xy)
    must(p5_deg(pull_v) == 3 * p5_deg(p_xy), "rigidOuter nonconstant pullback")
    r_yt = p5_add(p5_mul(vy, p5_pow(vz, 2)), vy)
    pull_u = p5_eval3(r_yt, (), vy, p_xy)
    max_x = max(e[0] for e, _ in pull_u)
    must(max_x == 2 * 2, "constantCuts x-degree witness")
    a_z = p5_add(vz, (((0, 0, 2), 2),))
    n_xz = p5_add(p5_pow(vx, 5), p5_mul(p5_pow(a_z, 4), vx), 4)
    shifted_n = p5_eval3(n_xz, p5_add(vx, a_z), vy, vz)
    must(shifted_n == n_xz, "norm translation invariance")
    col_coeff = p5_add(n_xz, (((0, 0, 0), 1),), 1)
    base0 = p5_mul((((0, 0, 1), 2),), n_xz)
    moved0 = p5_eval3(base0, p5_add(vx, a_z), vy, vz)
    cols = [None] + [p5_mul(col_coeff, p5_pow(vx, r)) for r in range(1, 5)]
    mcols = [None] + [p5_eval3(cols[r], p5_add(vx, a_z), vy, vz) for r in range(1, 5)]
    multi_fixed = 0
    for c1, c2, c3, c4 in itertools.product(range(5), repeat=4):
        poly = base0
        moved = moved0
        for r, cr in ((1, c1), (2, c2), (3, c3), (4, c4)):
            if cr:
                poly = p5_add(poly, cols[r], cr)
                moved = p5_add(moved, mcols[r], cr)
        is_inv = moved == poly
        must(is_inv == (c1 == 0 and c2 == 0 and c3 == 0 and c4 == 0), "multi-column translateFixed")
        if is_inv:
            multi_fixed += 1
    must(multi_fixed == 1, "unique invariant tuple in 625 multi-column grid")
    q_nz = p5_add(p5_mul(n_xz, n_xz), p5_mul(n_xz, vz), 3)
    t1_t2_y = p5_eval3(p5_add(vy, q_nz), p5_add(vx, a_z), vy, vz)
    t2_t1_y = p5_add(vy, q_nz)
    must(t1_t2_y == t2_t1_y, "commuteInvariant failed")
    mixed = p5_add(p5_add(cols[0] if cols[0] else base0, cols[2], 3), cols[4], 2)
    decomp = p5_five_cols(mixed, a_z)
    rebuilt = ()
    for r_idx in range(5):
        c_sub = p5_eval3(decomp[r_idx], (), n_xz, vz)
        rebuilt = p5_add(rebuilt, p5_mul(c_sub, p5_pow(vx, r_idx)))
    must(rebuilt == mixed and decomp[1] == () and decomp[3] == (), "normalFive multi-column sound")
    y_high = p5_add(vy, q_nz, 4)
    rank_before = p5_deg(vx) + p5_deg(y_high) + p5_deg(vz)
    y_after_t1 = p5_eval3(y_high, p5_add(vx, a_z), vy, vz)
    y_after_t2 = p5_add(y_after_t1, q_nz, 1)
    rank_after = p5_deg(p5_add(vx, a_z)) + p5_deg(y_after_t2) + p5_deg(vz)
    must(y_after_t2 == vy and rank_after < rank_before, "invariantLevelDescent failed")
    return max_x, 625


def word_canon(seq):
    remap = {}
    nxt = 0
    res = []
    for c in seq:
        if c not in remap:
            remap[c] = nxt
            nxt += 1
        res.append(remap[c])
    return tuple(res)


def pair_partitions(items):
    if not items:
        return ((),)
    head = items[0]
    rest = items[1:]
    out = [((head,),) + tail for tail in pair_partitions(rest)]
    for idx, mate in enumerate(rest):
        rem = rest[:idx] + rest[idx + 1:]
        for tail in pair_partitions(rem):
            out.append(((head, mate),) + tail)
    return tuple(out)


def kempe_defendable(word, c1, c2, bad_set):
    act = tuple(i for i, col in enumerate(word) if col == c1 or col == c2)
    for grouping in pair_partitions(act):
        holds = True
        for mask in range(1 << len(grouping)):
            cur = list(word)
            for bit, grp in enumerate(grouping):
                if (mask >> bit) & 1:
                    for pos in grp:
                        cur[pos] = c1 + c2 - cur[pos]
            if tuple(cur) not in bad_set:
                holds = False
                break
        if holds:
            return True
    return False


def kempe_fixpoint(initial_bad):
    cur = set(initial_bad)
    trace = [len(cur)]
    pairs = ((0, 1), (0, 2), (1, 2))
    while cur:
        survivors = {w for w in cur if all(kempe_defendable(w, a, b, cur) for a, b in pairs)}
        if len(survivors) == len(cur):
            break
        cur = survivors
        trace.append(len(cur))
    return tuple(trace)


def gate_zero_direct(w):
    for c in range(3):
        non_c = [i for i in range(5) if w[i] != c]
        if 2 <= len(non_c) <= 3:
            return True
    return False


def gate_one_direct(w, forbid_pair12, allow_square):
    c0 = w[0]
    for u in range(1, 5):
        for v in range(u + 1, 5):
            if forbid_pair12 and u == 1 and v == 2:
                continue
            rem = [k for k in range(1, 5) if k != u and k != v]
            if w[rem[0]] != c0 and w[rem[1]] != c0:
                bad_uv = (1 if w[u] != c0 else 0) + (1 if w[v] != c0 else 0)
                if bad_uv <= 1:
                    return True
    if not allow_square:
        return False
    for z, p, q in itertools.permutations(range(3)):
        if p == w[3] or q == w[4]:
            continue
        rem_x = [c for c in range(3) if c != c0]
        rem_y = [c for c in range(3) if c != z]
        for a, b in ((rem_x[0], rem_x[1]), (rem_x[1], rem_x[0])):
            for c, d in ((rem_y[0], rem_y[1]), (rem_y[1], rem_y[0])):
                if a != c and b != d and (3 - a - c) != w[1] and (3 - b - d) != w[2]:
                    return True
    return False


def audit_hall_unbounded(max_a):
    shapes = set()
    for a in range(1, max_a + 1):
        for f in range(min(2, a) + 1):
            rem = a - f
            for k_low in range(rem + 1):
                if 2 * k_low < rem or k_low > rem:
                    continue
                k_high = a - 1 - k_low
                if k_high < 0:
                    continue
                if 2 + 3 * k_high < 2 * a:
                    continue
                pairs = tuple(itertools.combinations(range(k_high + 1), 2))
                for multiedges in itertools.combinations_with_replacement(pairs, a):
                    degs = tuple(sum(1 for e in multiedges if v in e) for v in range(k_high + 1))
                    if degs[0] <= 2 and all(d <= 3 for d in degs[1:]):
                        shapes.add((a, f, k_low, degs))
    return tuple(sorted(shapes))


def audit_five_port_all():
    all_words = tuple(itertools.product(range(3), repeat=5))
    bad_5s = [w for w in all_words if not gate_zero_direct(w)]
    t_5s = kempe_fixpoint(bad_5s)
    t_plain = kempe_fixpoint([w for w in all_words if not gate_one_direct(w, False, False)])
    t_nosq = kempe_fixpoint([w for w in all_words if not gate_one_direct(w, True, False)])
    t_sq = kempe_fixpoint([w for w in all_words if not gate_one_direct(w, True, True)])
    hall = audit_hall_unbounded(8)
    must(t_5s == (33, 0), "zero-direct five-sleeve gate mismatch")
    must((t_plain, t_nosq, t_sq) == ((75, 0), (87, 18), (45, 0)), "one-direct four-sleeve mismatch")
    must(hall == ((2, 2, 0, (2, 2)), (4, 2, 1, (2, 3, 3))), "unbounded Hall shapes mismatch")
    return t_5s, t_plain, t_nosq, t_sq, hall


def tree_templates(k):
    must(1 <= k <= 5, "tree order out of range")
    line = tuple((i, i + 1) for i in range(k - 1))
    if k <= 3:
        return (line,)
    star = ((0, 1), (0, 2), (0, 3)) + (() if k == 4 else ((3, 4),))
    return (line, star)


def count_tree_orbits(sizes, dir_sites, root_masks):
    comp_of = tuple(ci for ci, sz in enumerate(sizes) for _ in range(sz))
    tot_v = len(comp_of)
    allowed_set = set(root_masks)
    good_port_masks = []
    for m in range(64):
        bits = [b for b in range(6) if (m >> b) & 1]
        ok = True
        for i in range(len(bits)):
            for j in range(i + 1, len(bits)):
                si, sj = dir_sites[bits[i]], dir_sites[bits[j]]
                if si == sj or (si ^ 1) == sj:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            good_port_masks.append((m, len(bits)))
    by_pop = {c: [m for m, p in good_port_masks if p == c] for c in range(4)}
    orbits = 0
    two_tree = len(sizes) == 2
    for tpl_pair in itertools.product(*(tree_templates(sz) for sz in sizes)):
        if two_tree and sizes[0] == sizes[1] and tpl_pair[1] < tpl_pair[0]:
            continue
        edges = []
        shift = 0
        for sz, tpl in zip(sizes, tpl_pair):
            for u, v in tpl:
                edges.append((u + shift, v + shift))
            shift += sz
        edge_set = set(edges)
        base_cap = [3 - sum(1 for e in edges if v in e) for v in range(tot_v)]
        auts = []
        for perm in itertools.permutations(range(tot_v)):
            if all((perm[u], perm[v]) in edge_set or (perm[v], perm[u]) in edge_set for u, v in edges):
                auts.append(perm)
        del_subsets = [()]+[(u,) for u in range(tot_v)] + [
            (u, v) for u in range(tot_v) for v in range(u + 1, tot_v)
        ]
        memo = {}
        fix_sum = 0
        for perm in auts:
            inv_subs = [s for s in del_subsets if tuple(sorted(perm[x] for x in s)) == s]
            sum_base = sum(base_cap)
            for d1 in inv_subs:
                l1 = len(d1)
                for d2 in inv_subs:
                    if sum_base - l1 - len(d2) > 6:
                        continue
                    rem = tuple(base_cap[v] - (1 if v in d1 else 0) - (1 if v in d2 else 0) for v in range(tot_v))
                    if min(rem) < 0:
                        continue
                    if any(rem[v] > 0 and perm[v] != v for v in range(tot_v)):
                        continue
                    if rem not in memo:
                        ways = 0
                        stk = [(0, 0, 0, 0)]
                        while stk:
                            idx, used, m0, m1 = stk.pop()
                            if idx == tot_v:
                                if m0 and (not two_tree or m1):
                                    b0 = [1 << k for k in range(6) if (m0 >> k) & 1]
                                    if two_tree:
                                        b1 = [1 << k for k in range(6) if (m1 >> k) & 1]
                                        if all((x | y) in allowed_set for x in b0 for y in b1):
                                            ways += 1
                                    else:
                                        if all(x in allowed_set for x in b0):
                                            ways += 1
                                continue
                            for pm in by_pop.get(rem[idx], ()):
                                if (pm & used) == 0:
                                    nm0 = m0 | (pm if comp_of[idx] == 0 else 0)
                                    nm1 = m1 | (pm if comp_of[idx] == 1 else 0)
                                    stk.append((idx + 1, used | pm, nm0, nm1))
                        memo[rem] = ways
                    fix_sum += memo[rem]
        must(fix_sum % len(auts) == 0, "Burnside non-integer quotient")
        orbits += fix_sum // len(auts)
    return orbits


def colorable_core(edge_list, port_verts, port_cols):
    nv = 1 + max(list(port_verts) + [v for e in edge_list for v in e])
    inc_mask = [0] * nv
    for pv, col in zip(port_verts, port_cols):
        bit = 1 << col
        if inc_mask[pv] & bit:
            return False
        inc_mask[pv] |= bit

    def backtrack(rem_edges):
        if not rem_edges:
            return True
        best_i = -1
        best_opts = 0
        best_cnt = 4
        for idx, (u, v) in enumerate(rem_edges):
            avail = 7 & ~(inc_mask[u] | inc_mask[v])
            if avail == 0:
                return False
            cnt = bin(avail).count("1")
            if cnt < best_cnt:
                best_cnt = cnt
                best_i = idx
                best_opts = avail
                if cnt == 1:
                    break
        u, v = rem_edges[best_i]
        nxt_edges = rem_edges[:best_i] + rem_edges[best_i + 1:]
        for bit in (1, 2, 4):
            if best_opts & bit:
                inc_mask[u] |= bit
                inc_mask[v] |= bit
                if backtrack(nxt_edges):
                    return True
                inc_mask[u] ^= bit
                inc_mask[v] ^= bit
        return False

    return backtrack(tuple(edge_list))


def outer_kempe_strip(bad_orbits, num_direct):
    cur = set(bad_orbits)
    pairs = ((0, 1), (0, 2), (1, 2))
    while cur:
        nxt = set()
        for w in cur:
            survives = True
            for a, b in pairs:
                for i, ci in enumerate(w):
                    if ci != a and ci != b:
                        continue
                    exits = set()
                    v_single = list(w)
                    v_single[i] = a + b - ci
                    exits.add(word_canon(v_single))
                    for j, cj in enumerate(w):
                        if j == i or (cj != a and cj != b):
                            continue
                        same_shore = (i < num_direct) == (j < num_direct)
                        valid_mate = (ci != cj) if same_shore else (ci == cj)
                        if valid_mate:
                            v_pair = list(w)
                            v_pair[i] = a + b - ci
                            v_pair[j] = a + b - cj
                            exits.add(word_canon(v_pair))
                    if not (exits & cur):
                        survives = False
                        break
                if not survives:
                    break
            if survives:
                nxt.add(w)
        if len(nxt) == len(cur):
            break
        cur = nxt
    return cur


def high_row_pairings(r_rows, num_shared, forbid_pairs):
    slots = r_rows + 2
    must(slots + (7 - r_rows) == 9 and slots <= 9, "direct port identity d = 7 - r violated")
    acc = 0
    for j in range(min(num_shared, forbid_pairs) + 1):
        rem_pairs = num_shared - j
        avail = slots - 2 * j
        if avail >= 2 * rem_pairs:
            choose_forb = 1
            for k in range(j):
                choose_forb = choose_forb * (forbid_pairs - k) // (k + 1)
            pair_ways = 1
            for k in range(rem_pairs):
                pair_ways = pair_ways * (avail - 2 * k) * (avail - 2 * k - 1) // (2 * (k + 1))
            term = choose_forb * pair_ways
            acc = acc - term if (j & 1) else acc + term
    return acc


def audit_vizing_lifts_and_high_rows():
    specs = (
        ((0, 2, 3, 4, 4, 5), (8, 9, 10, 12, 16, 17, 18, 20, 24, 32, 33, 34, 36, 40, 48)),
        ((0, 3, 3, 4, 4, 5), (8, 9, 10, 12, 16, 17, 18, 20, 32, 33, 34, 36)),
        ((0, 1, 2, 3, 4, 5), (3, 5, 6, 9, 10, 12, 17, 18, 20, 24, 33, 34, 36, 40, 48)),
        ((0, 1, 2, 3, 5, 5), (3, 5, 10, 12, 17, 18, 20, 24, 33, 34, 36, 40, 48)),
    )
    table = []
    for sites, masks in specs:
        has_single = any(bin(m).count("1") == 1 for m in masks)
        c1 = sum(count_tree_orbits((k,), sites, masks) for k in range(1, 6)) if has_single else 0
        c2 = sum(
            count_tree_orbits((a, b), sites, masks)
            for a in range(1, 6)
            for b in range(a, 7 - a)
        )
        table.append((c1, c2))
    must(table == [(306, 10032), (306, 969), (0, 60841), (0, 18634)], "Burnside table mismatch")
    e13 = (
        (0, 1), (2, 3), (4, 5), (1, 6), (3, 6), (5, 6), (0, 7),
        (1, 8), (2, 9), (7, 10), (9, 11), (12, 4), (12, 10), (12, 11),
    )
    p13 = (0, 2, 3, 4, 5, 10, 11, 8)
    orbits8 = sorted({word_canon(w) for w in itertools.product(range(3), repeat=8)})
    bad8 = {w for w in orbits8 if not colorable_core(e13, p13, w)}
    rem8 = outer_kempe_strip(bad8, 7)
    supps = {sum((1 << idx) for idx in range(7) if w[idx] == w[7]) for w in rem8}
    weights = {bin(s).count("1") for s in supps}
    must((len(orbits8), len(bad8), len(rem8), len(supps)) == (1094, 727, 42, 21), "13-pt counts")
    must(weights == {3}, "13-pt triple-root forcing failed")
    r6_f = (1008, 8904, 9175, 1255)
    r7_f = (1377, 13179, 15218, 2545)
    r6_vec = tuple(sum(z * high_row_pairings(6, m, h) for h, z in enumerate(r6_f)) for m in range(5))
    r7_vec = tuple(sum(z * high_row_pairings(7, m, h) for h, z in enumerate(r7_f)) for m in range(5))
    must(r6_vec == (20342, 538557, 3819475, 7224170, 1708190), "r=6 denominator mismatch")
    must(r7_vec == (32319, 1112234, 11163185, 35566675, 25495365), "r=7 denominator mismatch")
    return tuple(table), (len(orbits8), len(bad8), len(rem8), len(supps)), sum(r6_vec) + sum(r7_vec)
# END PRODUCTION


def probe_runner(env, fn_name):
    fn = env[fn_name]
    vx = (((1, 0, 0), 1),)
    vy = (((0, 1, 0), 1),)
    vz = (((0, 0, 1), 1),)
    if fn_name == "must":
        fn(True, "ok")
        try:
            fn(False, "boom")
        except env["CheckError"]:
            return ("raised",)
        return ("missed",)
    if fn_name == "p5_norm":
        return fn([((1, 0, 0), 7), ((1, 0, 0), 3), ((0, 1, 0), -2)])
    if fn_name == "p5_add":
        return fn(vx, vy, 3), fn(vx, vx, 4)
    if fn_name == "p5_mul":
        return fn(env["p5_add"](vx, vy, 2), env["p5_add"](vy, vz, 3))
    if fn_name == "p5_pow":
        return fn(env["p5_add"](vx, vy, 1), 5), fn(vx, 0)
    if fn_name == "p5_deg":
        return fn(()), fn((((2, 1, 3), 1),), (2, 3, 5))
    if fn_name == "p5_deriv":
        p = (((5, 1, 0), 2), ((2, 3, 0), 4))
        return fn(p, 0), fn(p, 1)
    if fn_name == "p5_eval3":
        p = (((2, 1, 1), 3), ((0, 2, 0), 4))
        return fn(p, env["p5_add"](vx, vy, 1), env["p5_add"](vy, vz, 2), vz)
    if fn_name == "p5_wedge2_deg":
        return fn(env["p5_add"](env["p5_pow"](vx, 3), vy, 1), env["p5_add"](env["p5_pow"](vx, 2), vz, 1))
    if fn_name == "p5_jac3":
        f = env["p5_add"](env["p5_add"](env["p5_pow"](vx, 2), vy, 1), env["p5_pow"](vz, 2), 1)
        g = env["p5_add"](env["p5_mul"](vx, vy), vz, 1)
        h = env["p5_add"](env["p5_add"](vx, vy, 2), env["p5_pow"](vz, 2), 1)
        return fn(f, g, h)
    if fn_name == "audit_ray_scales":
        return fn(9, 15)
    if fn_name == "f25_mul":
        return fn((2, 3), (4, 1)), fn((2, 2), (2, 2))
    if fn_name == "audit_cube_and_f25":
        return fn()
    if fn_name == "audit_swapped_five_and_gates":
        return fn()
    if fn_name == "p5_five_cols":
        az = env["p5_add"](vz, (((0, 0, 0), 2),), 1)
        pol = env["p5_add"](env["p5_add"](env["p5_pow"](vx, 7), env["p5_pow"](vx, 4), 2), env["p5_mul"](env["p5_pow"](vx, 6), vz), 3)
        return fn(pol, az)
    if fn_name == "audit_proper_and_equal_words":
        return fn()
    if fn_name == "word_canon":
        return tuple(fn(w) for w in itertools.product(range(3), repeat=3))
    if fn_name == "pair_partitions":
        return fn((0, 1, 2, 3))
    if fn_name == "kempe_defendable":
        bset = {w for w in itertools.product(range(3), repeat=4) if w[0] == w[1] or w[2] == 0}
        return tuple(fn(w, 0, 1, bset) for w in sorted(bset))
    if fn_name == "kempe_fixpoint":
        bset = [w for w in itertools.product(range(3), repeat=5) if not env["gate_zero_direct"](w)]
        return fn(bset)
    if fn_name == "gate_zero_direct":
        return tuple(fn(w) for w in itertools.product(range(3), repeat=5))
    if fn_name == "gate_one_direct":
        return tuple(
            fn(w, fb, sq)
            for w in itertools.product(range(3), repeat=5)
            for fb, sq in ((False, False), (True, False), (True, True))
        )
    if fn_name == "audit_hall_unbounded":
        return fn(6)
    if fn_name == "audit_five_port_all":
        return fn()
    if fn_name == "tree_templates":
        return tuple(fn(k) for k in range(1, 6))
    if fn_name == "count_tree_orbits":
        sites = (0, 2, 3, 4, 4, 5)
        masks = (8, 9, 10, 12, 16, 17, 18, 20, 24, 32, 33, 34, 36, 40, 48)
        return fn((2,), sites, masks), fn((1, 2), sites, masks)
    if fn_name == "colorable_core":
        es = ((0, 1), (1, 2), (2, 3), (3, 0))
        return tuple(fn(es, (0, 1, 2, 3), w) for w in itertools.product(range(3), repeat=4))
    if fn_name == "outer_kempe_strip":
        ws = {env["word_canon"](w) for w in itertools.product(range(3), repeat=4)}
        return tuple(sorted(fn(ws - {(0, 0, 1, 2)}, d)) for d in range(4))
    if fn_name == "high_row_pairings":
        return tuple(fn(r, m, h) for r in (6, 7) for m in range(5) for h in range(4))
    if fn_name == "audit_vizing_lifts_and_high_rows":
        return fn()
    raise CheckError("unhandled probe: " + fn_name)


MUTATION_SPEC = (
    ("must", "if not cond:", "if cond:", "raise CheckError(msg)", "return None"),
    ("p5_norm", "val % 5", "val % 3", "acc.get(exps, 0) + c", "acc.get(exps, 0) - c"),
    ("p5_add", "scale_b % 5", "(scale_b + 1) % 5", "sb * v", "sb + v"),
    ("p5_mul", "ax + bx, ay + by, az + bz", "ax + bx, ay + by, az", "av * bv", "av + bv"),
    ("p5_pow", "if e & 1:", "if not (e & 1):", "out = (((0, 0, 0), 1),)", "out = ()"),
    ("p5_deg", "return -1", "return 0", "ex * wx + ey * wy + ez * wz", "ex * wx + ey * wy"),
    ("p5_deriv", "if m % 5 != 0:", "if m % 5 == 0:", "v * m", "v"),
    ("p5_eval3", "p5_mul(py[iy], pz[iz])", "py[iy]", "p5_mul(px[ix],", "p5_add(px[ix],"),
    ("p5_wedge2_deg", "p5_deg(minor) + 2", "p5_deg(minor) + 1", "for u, v in ((0, 1), (0, 2), (1, 2)):", "for u, v in ((0, 1),):"),
    ("p5_jac3", "p5_add(p5_add(t0, t1), t2)", "p5_add(t0, t1)", "d[1][1], d[2][2]", "d[1][1], d[2][1]"),
    ("audit_ray_scales", "(s - 2) * d < h", "(s - 1) * d < h", "5 * h == 6 * d", "5 * h == 4 * d"),
    ("f25_mul", "2 * a1 * b1", "3 * a1 * b1", "a0 * b1 + a1 * b0", "a0 * b1 - a1 * b0"),
    ("audit_cube_and_f25", "u * u + u * v + v * v", "u * u + v * v", "omega = (2, 2)", "omega = (2, 1)"),
    ("audit_swapped_five_and_gates", "w_deg == 5", "w_deg == 4", "(2 * ix + iy, ix + 2 * iy, 0)", "(ix, iy, 0)"),
    ("p5_five_cols", "if ex < 5:", "if ex < 4:", "ex - 4, ey, ez", "ex - 3, ey, ez"),
    ("audit_proper_and_equal_words", "max_x == 2 * 2", "max_x == 2", "multi_fixed == 1", "multi_fixed == 5"),
    ("word_canon", "remap[c] = nxt", "remap[c] = c", "nxt += 1", "nxt += 2"),
    ("pair_partitions", "rest[:idx] + rest[idx + 1:]", "rest[idx + 1:]", "((head,),) + tail", "tail"),
    ("kempe_defendable", "c1 + c2 - cur[pos]", "cur[pos]", "if tuple(cur) not in bad_set:", "if tuple(cur) in bad_set:"),
    ("kempe_fixpoint", "if all(kempe_defendable", "if any(kempe_defendable", "trace.append(len(cur))", "trace.append(len(cur) + 1)"),
    ("gate_zero_direct", "2 <= len(non_c) <= 3", "1 <= len(non_c) <= 2", "for c in range(3):", "for c in range(2):"),
    ("gate_one_direct", "bad_uv <= 1", "bad_uv == 0", "(3 - a - c) != w[1]", "(3 - a - c) == w[1]"),
    ("audit_hall_unbounded", "degs[0] <= 2", "degs[0] <= 1", "2 * k_low < rem", "k_low < rem"),
    ("audit_five_port_all", "t_5s == (33, 0)", "t_5s == (30, 0)", "(45, 0)", "(45, 1)"),
    ("tree_templates", "if k <= 3:", "if k <= 4:", "(0, 1), (0, 2), (0, 3)", "(0, 1), (1, 2), (2, 3)"),
    ("count_tree_orbits", "fix_sum // len(auts)", "fix_sum", "(si ^ 1) == sj", "si == sj + 9"),
    ("colorable_core", "7 & ~(inc_mask[u] | inc_mask[v])", "7 & ~inc_mask[u]", "inc_mask[v] |= bit", "inc_mask[v] |= 0"),
    ("outer_kempe_strip", "(ci != cj) if same_shore else (ci == cj)", "ci == cj", "if not (exits & cur):", "if exits & cur:"),
    ("high_row_pairings", "slots = r_rows + 2", "slots = r_rows + 1", "if (j & 1) else acc + term", "if not (j & 1) else acc + term"),
    ("audit_vizing_lifts_and_high_rows", "weights == {3}", "weights == {2}", "(1094, 727, 42, 21)", "(1094, 727, 40, 21)"),
)


def sha_val(obj):
    return hashlib.sha256(repr(obj).encode("utf-8")).hexdigest()


def run_self_audit():
    raw = Path(__file__).read_bytes()
    must(not raw.startswith(b"\xef\xbb\xbf"), "BOM forbidden")
    must(b"\r" not in raw, "CR forbidden")
    must(all(len(line) <= 240 for line in raw.splitlines()), "line > 240 bytes")
    text = raw.decode("utf-8")
    prod_src = text.split("# END PRODUCTION", 1)[0]
    prod_ast = ast.parse(prod_src)
    prod_fns = {n.name: n for n in prod_ast.body if isinstance(n, ast.FunctionDef)}
    spec_fns = [row[0] for row in MUTATION_SPEC]
    must(len(spec_fns) == len(set(spec_fns)) and set(prod_fns) == set(spec_fns), "AST coverage gap")
    full_ast = ast.parse(text)
    for node in full_ast.body:
        if isinstance(node, ast.FunctionDef) and node.name == "probe_runner":
            leaked = [
                sub.id for sub in ast.walk(node)
                if isinstance(sub, ast.Name) and sub.id in prod_fns
            ]
            must(not leaked, "fixture globals bypass in probe_runner: " + ",".join(leaked))
    for node in ast.walk(full_ast):
        must(not isinstance(node, ast.Assert), "assert forbidden")
        must(not (isinstance(node, ast.Constant) and isinstance(node.value, float)), "float forbidden")
        must(not (isinstance(node, ast.BinOp) and isinstance(node.op, ast.Div)), "true div forbidden")
        must(not (isinstance(node, ast.Attribute) and node.attr == "bit_count"), "bit_count forbidden")
        must(type(node).__name__ != "Match", "match forbidden")
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow):
            must(not isinstance(node.right, ast.UnaryOp), "negative power forbidden")
    baseline = {fn: sha_val(probe_runner(globals(), fn)) for fn in spec_fns}
    kills = 0
    for fn, old1, new1, old2, new2 in MUTATION_SPEC:
        fn_seg = ast.get_source_segment(prod_src, prod_fns[fn])
        for old_s, new_s in ((old1, new1), (old2, new2)):
            must(prod_src.count(old_s) == 1 and fn_seg.count(old_s) == 1, "anchor not unique: " + fn)
            env = {"CheckError": CheckError}
            exec(compile(prod_src.replace(old_s, new_s, 1), "<mutant:" + fn + ">", "exec"), env)
            env["CheckError"] = CheckError
            try:
                got = sha_val(probe_runner(env, fn))
                if got != baseline[fn]:
                    raise CheckError("digest changed: " + fn)
            except CheckError:
                kills += 1
            else:
                raise CheckError("mutant survived: " + fn + " :: " + old_s)
    must(kills == 2 * len(prod_fns), "incomplete kill count")
    return len(prod_fns), kills


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    rays_odd, rays_nonodd = audit_ray_scales(17, 24)
    f5_quad, f5_cubes, f5_ratios = audit_cube_and_f25()
    w_deg, c_deg, indep_n, pow_n = audit_swapped_five_and_gates()
    proper_x, multi_cols = audit_proper_and_equal_words()
    five_res = audit_five_port_all()
    burn_tbl, lift13, high_tot = audit_vizing_lifts_and_high_rows()
    n_fns, n_kills = run_self_audit()
    report = {
        "nagata_p11_cleanroom": {
            "cube_f5_vs_f25": [f5_quad, f5_cubes, f5_ratios],
            "gates_wedge_indep_pow": [w_deg, c_deg, indep_n, pow_n],
            "proper_and_5col_grid": [proper_x, multi_cols],
            "rays_odd_vs_boundary": [rays_odd, rays_nonodd],
        },
        "viz_13q32_cleanroom": {
            "burnside_4cores": [list(x) for x in burn_tbl],
            "five_port_traces": [list(five_res[0]), list(five_res[1]), list(five_res[2]), list(five_res[3])],
            "high_row_total": high_tot,
            "lift_13pt": list(lift13),
        },
        "self_audit": {
            "CheckError_kills": n_kills,
            "production_functions": n_fns,
        },
    }
    print(json.dumps(report, sort_keys=True))


if __name__ == "__main__":
    main()
