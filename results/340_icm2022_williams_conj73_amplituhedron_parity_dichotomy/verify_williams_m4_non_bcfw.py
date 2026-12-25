"""Exact verifier for even-m double fibers, (3,4,9) parity-dual tile, and simplex links."""
from collections import Counter
from itertools import combinations as comb
from itertools import product
import math
import os
import pathlib
import subprocess
import sys
import tempfile


class CheckError(Exception):
    pass


def require(cond, tag):
    if not cond:
        raise CheckError(tag)


def iprod(vals):
    out = 1
    for v in vals:
        out *= v
    return out


def sgn(x):
    return (1 if x > 0 else 0) - (1 if x < 0 else 0)


def parity_sign(n):
    return -1 if (n & 1) else 1


def det(rows):
    a = [list(row) for row in rows]
    n = len(a)
    div = 1
    sign = 1
    for i in range(n - 1):
        if not a[i][i]:
            piv = next((j for j in range(i + 1, n) if a[j][i]), None)
            if piv is None:
                return 0
            a[i], a[piv] = a[piv], a[i]
            sign = -sign
        pivot = a[i][i]
        for j in range(i + 1, n):
            for h in range(i + 1, n):
                u = pivot * a[j][h] - a[j][i] * a[i][h]
                q, rem = divmod(u, div)
                require(rem == 0, "bareiss_exact")
                a[j][h] = q
        div = pivot
    return sign * a[-1][-1]


def vm(n, d):
    return [tuple(pow(i, j) for j in range(d)) for i in range(1, n + 1)]


def matmul(amat, bmat):
    bcols = list(zip(*bmat))
    return [tuple(sum(x * y for x, y in zip(r, c)) for c in bcols) for r in amat]


def idx(s):
    return tuple(int(ch) for ch in s)


def rot9(iset, d):
    return tuple(sorted(divmod(i - 1 + d, 9)[1] + 1 for i in iset))


def weak_sep(iset, jset):
    aset = sorted(set(iset) - set(jset))
    bset = sorted(set(jset) - set(iset))
    for a, c in comb(aset, 2):
        for b, d in comb(bset, 2):
            if a < b < c < d or b < a < d < c:
                return False
    return True


def necklace_and_window(groups, rank):
    n = len(groups)
    neck = []
    for start in range(n):
        seen = set()
        picked = []
        for off in range(n):
            pos = divmod(start + off, n)[1]
            g = groups[pos]
            if g not in seen:
                seen.add(g)
                picked.append(pos + 1)
                if len(picked) == rank:
                    break
        neck.append(tuple(sorted(picked)))
    win = []
    for i in range(n):
        seen = set()
        for j in range(i + 1, i + n + 1):
            g = groups[divmod(j, n)[1]]
            seen.add(g)
            if groups[i] in seen or len(seen) >= rank:
                win.append(j + 1)
                break
    return (tuple(neck), tuple(win))


def plabic_quiver(verts, n):
    all_idx = set(range(1, n + 1))
    faces = {}
    for iset in verts:
        for j in iset:
            key = (1, tuple(sorted(set(iset) - {j})))
            faces.setdefault(key, []).append((j, iset))
        for j in all_idx - set(iset):
            key = (-1, tuple(sorted(set(iset) | {j})))
            faces.setdefault(key, []).append((j, iset))
    edges = set()
    for (sval, _), vs in faces.items():
        if len(vs) >= 3:
            ids = [iset for _, iset in sorted(vs, reverse=(sval < 0))]
            edges.update(zip(ids, ids[1:] + ids[:1]))
    return Counter(edges)


def mutate_quiver(edges, v):
    new = Counter()
    for (a, b), cnt in edges.items():
        new[(b, a) if v in (a, b) else (a, b)] += cnt
    for (a, b), x in edges.items():
        if b == v:
            for (c, d), y in edges.items():
                if c == v:
                    new[(a, d)] += x * y
    return Counter({k: val - new[k[::-1]] for k, val in new.items() if val > new[k[::-1]]})


def exchange_terms(edges, v, pmap):
    lhs = iprod(pow(pmap[a], x) for (a, b), x in edges.items() if b == v)
    rhs = iprod(pow(pmap[b], x) for (a, b), x in edges.items() if a == v)
    return (lhs, rhs)


def gate_box():
    zmat = vm(8, 6)
    require(all(det(q) > 0 for q in comb(zmat, 6)), "box_z_pos")
    bvec = [parity_sign(i) * math.comb(7, i - 1) for i in range(1, 9)]
    gcols = [(v, (i + 1) * v) for i, v in enumerate(bvec)]
    dmat = list(zip(*gcols))
    require(all(x == 0 for row in matmul(dmat, zmat) for x in row), "box_left_kernel")
    ratios = set()
    hsigns = set()
    for i, j in comb(range(1, 9), 2):
        dij = det((gcols[i - 1], gcols[j - 1]))
        comp = [r for r in range(1, 9) if r not in (i, j)]
        zcomp = det([zmat[r - 1] for r in comp])
        den = parity_sign(i + j - 3) * zcomp
        gval = math.gcd(abs(dij), abs(den))
        num, sden = (divmod(dij, gval)[0], divmod(den, gval)[0])
        if sden < 0:
            num, sden = -num, -sden
        ratios.add((num, sden))
        hsigns.add(sgn(parity_sign(i + j) * dij))
    require(ratios == {(-7, 34560)} and hsigns == {1}, "box_complement_scale")

    ucols = []
    vcols = []
    cmat = []
    cpmat = []
    for i in range(0, 8, 2):
        xcol, ycol = gcols[i], gcols[i + 1]
        u = tuple(b - 2 * a for a, b in zip(xcol, ycol))
        v = tuple(b - a for a, b in zip(xcol, ycol))
        ucols.append(u)
        vcols.append(v)
        cmat.extend((u, u))
        cpmat.extend((v, tuple(2 * t for t in v)))
    require(ucols == [(9, 16), (77, 266), (91, 476), (15, 106)], "box_u_exact")
    require(vcols == [(8, 15), (56, 203), (56, 301), (8, 57)], "box_v_exact")
    for mat in (cmat, cpmat):
        for i, j in comb(range(8), 2):
            exp = 1 if divmod(i, 2)[0] != divmod(j, 2)[0] else 0
            require(sgn(det((mat[i], mat[j]))) == exp, "box_paired_positroid")
    diff_cols = [tuple(b - a for a, b in zip(x, y)) for x, y in zip(cmat, cpmat)]
    require(diff_cols == gcols, "box_diff_kernel")
    require(cmat[0] == cmat[1] and cpmat[0] != cpmat[1], "box_distinct_rows")
    ymat = matmul(zip(*cmat), zmat)
    ypmat = matmul(zip(*cpmat), zmat)
    require(ymat == ypmat and det([r[:2] for r in ymat]) > 0, "box_matrix_fiber")
    p1234 = det(ymat + [zmat[i] for i in range(4)])
    require(p1234 == 9700024320, "box_image_rank2")

    neck, win = necklace_and_window((1, 1, 2, 2, 3, 3, 4, 4), 2)
    exp_neck = tuple(idx(s) for s in ("13", "23", "35", "45", "57", "67", "17", "18"))
    require(neck == exp_neck and win == (2, 5, 4, 7, 6, 9, 8, 11), "box_window")

    z9 = vm(9, 6)
    c9 = cmat + [(0, 0)]
    cp9 = cpmat + [(0, 0)]
    require(matmul(zip(*c9), z9) == matmul(zip(*cp9), z9) == ymat, "box_zero_ext")
    return (len(ratios), p1234, win)


ALL9 = set(range(1, 10))
F9 = {rot9(idx("1234"), d) for d in range(9)}
G9 = {tuple(sorted((1, 4, 7, j))) for j in ALL9 - {1, 4, 7}}
H9 = {rot9(idx("1237"), d) for d in (0, 3, 6)}
HP9 = {rot9(idx("1489"), d) for d in (0, 3, 6)}
U9 = {rot9(idx("1279"), d) for d in (0, 3, 6)}
V9 = F9 | G9 | H9 | U9


def quad9(pmap, d):
    def val(s):
        return pmap[rot9(idx(s), d)]

    return val("1237") * val("1489") - val("1234") * val("1789")


def twist9(zmat, raw, weights):
    cols = []
    for vec, wt in zip(raw, weights):
        cols.extend(tuple(t * x for x in vec) for t in wt)
    ymat = matmul(zip(*cols), zmat)
    return {iset: det(ymat + [zmat[i - 1] for i in iset]) for iset in comb(range(1, 10), 4)}


def gate_tile():
    # Parity duality with (2,4,9) spurion window [2,3,7,5,6,10,8,9,13]
    sp_win = (2, 3, 7, 5, 6, 10, 8, 9, 13)
    fmap = {i: sp_win[i - 1] - 2 for i in range(1, 10)}
    finv = {}
    for j in range(1, 10):
        for i in range(1, 10):
            q, rem = divmod(j - fmap[i], 9)
            if rem == 0:
                finv[j] = i + 9 * q
    dual_win = tuple(3 + finv[j] for j in range(1, 10))
    groups = (1, 2, 2, 3, 4, 4, 5, 6, 6)
    neck, win = necklace_and_window(groups, 3)
    exp_neck = tuple(idx(s) for s in ("124", "245", "345", "457", "578", "678", "178", "128", "129"))
    require(neck == exp_neck and win == (5, 3, 7, 8, 6, 10, 11, 9, 13), "tile_window")
    require(dual_win == win, "parity_dual_spurion")

    # Non-BCFW 5-support obstruction
    bcfw_shapes = set()
    for i, j in product(range(9), repeat=2):
        pair = {divmod(i + l, 9)[1] + 1 for l in (0, 1)}
        triple = {divmod(j + l, 9)[1] + 1 for l in (0, 1, 2)}
        if not (pair & triple):
            bcfw_shapes.add(tuple(sorted(pair | triple)))
    require(len(bcfw_shapes) == 36, "bcfw_shape_count")
    five_sups = []
    for a, b in comb((2, 4, 6), 2):
        sup = tuple(i + 1 for i, g in enumerate(groups) if g not in (a, b))
        require(sup not in bcfw_shapes, "non_bcfw_obstruction")
        five_sups.append(sup)
    require(five_sups == [(1, 4, 7, 8, 9), (1, 4, 5, 6, 7), (1, 2, 3, 4, 7)], "tile_five_supports")

    # Initial 21-vertex plabic seed and 45-arrow quiver
    require(len(V9) == 21 and all(weak_sep(i, j) for i, j in comb(V9, 2)), "tile_weak_sep")
    qinit = plabic_quiver(V9, 9)
    require(sum(qinit.values()) == 45 and all(cnt == 1 for cnt in qinit.values()), "tile_quiver_arrows")
    for u in U9:
        ins = [a for (a, b) in qinit if b == u]
        outs = [b for (a, b) in qinit if a == u]
        require(len(ins) == 3 and len(outs) == 3 and not (set(ins + outs) & U9), "tile_u_isolated")

    zmat = vm(9, 7)
    require(all(det(zz) > 0 for zz in comb(zmat, 7)), "tile_z_pos")
    raw = vm(6, 3)

    # Exact rational inverse and exact quadratic factorization on asymmetric weights
    asym_w = ((1,), (2, 3), (1,), (5, 7), (1,), (11, 13))
    pa = twist9(zmat, raw, asym_w)

    def lbr(x):
        swaps = sum(1 for a in (1, 4, 7) if a > x)
        return parity_sign(swaps) * pa[tuple(sorted((1, 4, 7, x)))]

    for (u, v), (a, b) in zip(((2, 3), (5, 6), (8, 9)), (asym_w[1], asym_w[3], asym_w[5])):
        require(lbr(u) * lbr(v) < 0 and a * (-lbr(u)) == b * lbr(v), "tile_rational_inverse")

    def bmin(cols):
        return det([raw[i - 1] for i in cols])

    b246 = bmin((2, 4, 6))
    q0_lhs = quad9(pa, 0) * asym_w[1][0] * asym_w[5][0] * b246
    q0_rhs = -pa[(1, 3, 4, 7)] * pa[(1, 4, 7, 9)] * bmin((3, 4, 5))
    require(q0_lhs == q0_rhs, "tile_quad_factor_0")
    q1_lhs = quad9(pa, 3) * asym_w[3][0] * asym_w[1][0] * b246
    q1_rhs = -pa[(1, 4, 6, 7)] * pa[(1, 3, 4, 7)] * bmin((1, 5, 6))
    require(q1_lhs == q1_rhs, "tile_quad_factor_1")
    q2_lhs = quad9(pa, 6) * asym_w[5][0] * asym_w[3][0] * b246
    q2_rhs = pa[(1, 4, 7, 9)] * pa[(1, 4, 6, 7)] * bmin((1, 2, 3))
    require(q2_lhs == q2_rhs, "tile_quad_factor_2")

    # Three mutations at U9 -> exact A1^3 link and 24 strictly signed extended variables
    sym_w = ((1,), (1, 1), (1,), (1, 1), (1,), (1, 1))
    pp = twist9(zmat, raw, sym_w)
    pl_rhs = (
        pp[idx("1239")] * pp[idx("1247")] * pp[idx("1789")]
        + pp[idx("1237")] * pp[idx("1289")] * pp[idx("1479")]
    )
    require(pp[idx("1279")] * quad9(pp, 0) == pl_rhs, "tile_plucker_3term")
    pmap = dict(pp)
    edges = Counter(qinit)
    for d in (0, 3, 6):
        v = rot9(idx("1279"), d)
        qval = quad9(pp, d)
        lhs, rhs = exchange_terms(edges, v, pmap)
        require(qval * pmap[v] == lhs + rhs, "tile_u_exchange")
        pmap[v] = qval
        edges = mutate_quiver(edges, v)

    hp_signs = []
    q_signs = []
    h_signs = []
    for d in (0, 3, 6):
        v = rot9(idx("1237"), d)
        vp = rot9(idx("1489"), d)
        a, b, qslot = (rot9(idx(k), d) for k in ("1234", "1789", "1279"))
        exp_inc = Counter({(a, v): 1, (b, v): 1, (v, qslot): 1})
        got_inc = Counter({k: cnt for k, cnt in edges.items() if v in k})
        require(got_inc == exp_inc, "tile_frozen_link_a1_cube")
        lhs, rhs = exchange_terms(edges, v, pmap)
        require(lhs * rhs > 0 and lhs + rhs == pmap[v] * pp[vp], "tile_h_signed_exchange")
        q_signs.append(sgn(pmap[qslot]))
        h_signs.append(sgn(pmap[v]))
        hp_signs.append(sgn(pp[vp]))

    require(q_signs == [-1, 1, -1] and h_signs == [1, -1, -1] and hp_signs == [-1, -1, 1], "tile_orbit_signs")
    neg_f = {iset for iset in F9 if pp[iset] < 0}
    neg_g = {iset for iset in G9 if pp[iset] < 0}
    require(neg_f == {idx("1239"), idx("1789")}, "tile_f_signs")
    require(neg_g == {idx("1247"), idx("1467"), idx("1478")}, "tile_g_signs")
    ext_labels = F9 | G9 | U9 | H9 | HP9
    all_nz = all(pmap[x] != 0 for x in V9) and all(pp[x] != 0 for x in HP9)
    require(len(ext_labels) == 24 and all_nz, "tile_24_ext")

    # Twelve distinct codimension-1 boundary witnesses (6 endpoint + 6 cyclic core minor)
    def zero_facets(rmat, wts):
        pv = twist9(zmat, rmat, wts)
        out = {iset for iset in G9 if pv[iset] == 0}
        for d in (0, 3, 6):
            if pv[rot9(idx("1234"), d)] == 0:
                out.add(("p", d))
            if quad9(pv, d) == 0:
                out.add(("q", d))
        return out

    witnessed = set()
    for pos in (1, 3, 5):
        for pair in ((0, 1), (1, 0)):
            ww = list(sym_w)
            ww[pos] = pair
            zf = zero_facets(raw, ww)
            require(len(zf) == 1 and zf <= G9, "tile_endpoint_facet")
            witnessed |= zf
    for shift in range(6):
        rr = list(raw)
        rr[1] = tuple(x + y for x, y in zip(rr[0], rr[2]))
        rr = rr[shift:] + rr[:shift]
        ds = [det(sub) for sub in comb(rr, 3)]
        require(min(ds) == 0 and ds.count(0) == 1, "tile_single_core_minor")
        zf = zero_facets(rr, sym_w)
        require(len(zf) == 1 and not (zf <= G9), "tile_core_facet")
        witnessed |= zf
    require(len(witnessed) == 12, "tile_12_facets")
    return (len(V9), sum(qinit.values()), len(ext_labels), len(witnessed))


def gate_spurion():
    groups = (1, 1, 1, 2, 2, 2, 3, 3, 3)
    _, win = necklace_and_window(groups, 2)
    require(win == (2, 3, 7, 5, 6, 10, 8, 9, 13), "spurion_window")
    zmat = vm(9, 6)
    cmat = [(1, divmod(i - 1, 3)[0] + 1) for i in range(1, 10)]
    ymat = matmul(zip(*cmat), zmat)

    def br(tup):
        return det(ymat + [zmat[i - 1] for i in tup])

    checked = 0
    for d in (0, 3, 6):
        def rsh(tup):
            return tuple(divmod(x + d - 1, 9)[1] + 1 for x in tup)

        vals = []
        for a, b in ((6, 5), (6, 4), (5, 4)):
            t1 = br(rsh((1, 2, 3, a))) * br(rsh((b, 7, 8, 9)))
            t2 = br(rsh((1, 2, 3, b))) * br(rsh((a, 7, 8, 9)))
            vals.append(t1 - t2)
        require(all(vals) and sgn(vals[0]) == sgn(vals[2]) == -sgn(vals[1]), "spurion_chain_signs")
        checked += len(vals)
    return (win, checked)


def build_simplex_seed(n, m, support):
    facets = [tuple(x for x in support if x != j) for j in support]
    frozen = [tuple(sorted(divmod(i + j, n)[1] + 1 for j in range(m))) for i in range(n)]
    seed = list(dict.fromkeys(facets + frozen))
    target = m * (n - m) + 1
    for jset in comb(range(1, n + 1), m):
        if jset not in seed and all(weak_sep(jset, kset) for kset in seed):
            seed.append(jset)
            if len(seed) == target:
                break
    require(len(seed) == target, "simplex_seed_size")
    edges = plabic_quiver(seed, n)
    idx_of = {iset: i for i, iset in enumerate(seed)}
    sz = len(seed)
    bmat = [[0] * sz for _ in range(sz)]
    for (a, b), cnt in edges.items():
        ia, ib = idx_of[a], idx_of[b]
        bmat[ia][ib] += cnt
        bmat[ib][ia] -= cnt
    return (seed, set(facets) | set(frozen), bmat)


def gate_simplex():
    # Part A: exhaustive single-gap parity and common-cut star character across (8,4), (9,6), (10,6)
    incidences = 0
    for n, m in ((8, 4), (9, 6), (10, 6)):
        subs = list(comb(range(n), m))
        for iset in comb(range(n), m + 1):
            facets = [tuple(x for x in iset if x != j) for j in iset]
            legal = [jset for jset in subs if all(weak_sep(jset, f) for f in facets)]
            for jset in legal:
                diff = set(iset) - set(jset)
                signs = {divmod(sum(j < i for j in jset), 2)[1] for i in diff}
                require(len(signs) == 1, "simplex_single_gap")
                if len(diff) < 2:
                    continue
                nbrs = [kset for kset in legal if len(set(kset) - set(jset)) == 1]

                def fits(tcut, kset):
                    before = sum(2 * j < tcut for j in kset)
                    rep = next(iter(set(iset) - set(kset)))
                    return divmod(before - sum(j < rep for j in kset), 2)[1] == 0

                ok_cut = any(all(fits(2 * t + 1, kset) for kset in nbrs) for t in range(n))
                require(ok_cut, "simplex_common_cut")
                incidences += len(nbrs)

    # Part B: concrete infinite-type signed-seed construction, column-torus balance, and mutation playback
    total_muts = 0
    for n, m, sup in ((8, 4, (1, 2, 4, 6, 8)), (9, 6, (1, 2, 3, 5, 6, 8, 9))):
        seed, frozen_all, bmat = build_simplex_seed(n, m, sup)
        sz = len(seed)
        mut_idx = [i for i, iset in enumerate(seed) if iset not in frozen_all]
        require(len(mut_idx) >= 3, "simplex_has_mutable")
        zmat = vm(n, m + 1)
        yrow = [sum(i * zmat[i - 1][j] for i in sup) for j in range(m + 1)]
        vals = [det([yrow] + [zmat[x - 1] for x in iset]) for iset in seed]
        require(all(v != 0 for v in vals), "simplex_init_nonzero")
        dvec = [0 if v > 0 else 1 for v in vals]
        for k in mut_idx:
            require(divmod(sum(dvec[i] * bmat[i][k] for i in range(sz)), 2)[1] == 0, "simplex_init_dB")
            for col in range(1, n + 1):
                cbal = sum(bmat[i][k] for i in range(sz) if col in seed[i])
                require(cbal == 0, "simplex_col_homog")
        cur_vals = list(vals)
        cur_d = list(dvec)
        cur_b = [list(row) for row in bmat]
        walk = mut_idx + mut_idx[1:] + mut_idx[:1]
        seq = walk + list(reversed(walk))
        for k in seq:
            up = 1
            dn = 1
            pos_d = 0
            neg_d = 0
            for i in range(sz):
                bv = cur_b[i][k]
                if bv > 0:
                    up *= pow(cur_vals[i], bv)
                    pos_d = divmod(pos_d + bv * cur_d[i], 2)[1]
                elif bv < 0:
                    dn *= pow(cur_vals[i], -bv)
                    neg_d = divmod(neg_d + (-bv) * cur_d[i], 2)[1]
            require(pos_d == neg_d and sgn(up) == sgn(dn) and up != 0, "simplex_signed_terms")
            new_v, rem = divmod(up + dn, cur_vals[k])
            require(rem == 0 and new_v != 0, "simplex_exact_div")
            new_d = divmod(pos_d - cur_d[k], 2)[1]
            require((0 if new_v > 0 else 1) == new_d, "simplex_signed_predict")
            cur_vals[k] = new_v
            cur_d[k] = new_d
            nb = [[0] * sz for _ in range(sz)]
            for i in range(sz):
                for j in range(sz):
                    if i == k or j == k:
                        nb[i][j] = -cur_b[i][j]
                    else:
                        nb[i][j] = (
                            cur_b[i][j]
                            + max(0, cur_b[i][k]) * max(0, cur_b[k][j])
                            - max(0, -cur_b[i][k]) * max(0, -cur_b[k][j])
                        )
            cur_b = nb
            for j in mut_idx:
                require(divmod(sum(cur_d[i] * cur_b[i][j] for i in range(sz)), 2)[1] == 0, "simplex_mut_dB")
            total_muts += 1
        require(cur_vals == vals and cur_d == dvec and cur_b == bmat, "simplex_exact_return")
    return (incidences, total_muts)


def gate_square():
    zmat = vm(8, 8)
    cmat = vm(8, 2)
    ymat = matmul(zip(*cmat), zmat)
    dz = det(zmat)
    cnt = 0
    for iset in comb(range(8), 6):
        jset = sorted(set(range(8)) - set(iset))
        inv = sum(1 for j in jset for i in iset if j > i)
        exp = parity_sign(inv) * det([cmat[j] for j in jset]) * dz
        require(det(ymat + [zmat[i] for i in iset]) == exp, "square_complementary")
        cnt += 1
    require(cnt == 28, "square_count")
    return cnt


GATES = {
    "box": gate_box,
    "tile": gate_tile,
    "spurion": gate_spurion,
    "simplex": gate_simplex,
    "square": gate_square,
}


MUTANTS = (
    ("box", "u = tuple(b - 2 * a for a, b in zip(xcol, ycol))",
     "u = tuple(b + 2 * a for a, b in zip(xcol, ycol))", "box_u_exact"),
    ("box", "cpmat.extend((v, tuple(2 * t for t in v)))",
     "cpmat.extend((v, tuple(3 * t for t in v)))", "box_diff_kernel"),
    ("box", "hsigns.add(sgn(parity_sign(i + j) * dij))",
     "hsigns.add(sgn(dij))", "box_complement_scale"),
    ("box", "c9 = cmat + [(0, 0)]", "c9 = cmat + [(1, 0)]", "box_zero_ext"),
    ("tile", "dual_win = tuple(3 + finv[j] for j in range(1, 10))",
     "dual_win = tuple(2 + finv[j] for j in range(1, 10))", "parity_dual_spurion"),
    ("tile", 'return val("1237") * val("1489") - val("1234") * val("1789")',
     'return val("1237") * val("1489") + val("1234") * val("1789")', "tile_quad_factor_0"),
    ("tile", "if not (pair & triple):", "if len(pair & triple) <= 1:", "bcfw_shape_count"),
    ("tile", "a * (-lbr(u)) == b * lbr(v)", "a * lbr(u) == b * lbr(v)", "tile_rational_inverse"),
    ("tile", "q2_rhs = pa[(1, 4, 7, 9)] * pa[(1, 4, 6, 7)] * bmin((1, 2, 3))",
     "q2_rhs = -pa[(1, 4, 7, 9)] * pa[(1, 4, 6, 7)] * bmin((1, 2, 3))", "tile_quad_factor_2"),
    ("tile", "edges = mutate_quiver(edges, v)", "edges = edges", "tile_frozen_link_a1_cube"),
    ("tile", "lhs + rhs == pmap[v] * pp[vp]", "lhs - rhs == pmap[v] * pp[vp]", "tile_h_signed_exchange"),
    ("tile", "rr[1] = tuple(x + y for x, y in zip(rr[0], rr[2]))",
     "rr[1] = tuple(x - y for x, y in zip(rr[0], rr[2]))", "tile_single_core_minor"),
    ("spurion", "sgn(vals[0]) == sgn(vals[2]) == -sgn(vals[1])",
     "sgn(vals[0]) == sgn(vals[2]) == sgn(vals[1])", "spurion_chain_signs"),
    ("simplex", "signs = {divmod(sum(j < i for j in jset), 2)[1] for i in diff}",
     "signs = {sum(j < i for j in jset) for i in diff}", "simplex_single_gap"),
    ("simplex", "before = sum(2 * j < tcut for j in kset)",
     "before = sum(j < tcut for j in kset)", "simplex_common_cut"),
    ("simplex", "dvec = [0 if v > 0 else 1 for v in vals]",
     "dvec = [1 if i == 0 else (0 if v > 0 else 1) for i, v in enumerate(vals)]", "simplex_init_dB"),
    ("simplex", "new_d = divmod(pos_d - cur_d[k], 2)[1]",
     "new_d = divmod(pos_d + cur_d[k] + 1, 2)[1]", "simplex_signed_predict"),
    ("square", "inv = sum(1 for j in jset for i in iset if j > i)",
     "inv = sum(1 for j in jset for i in iset if j == i)", "square_complementary"),
)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    args = sys.argv[1:]
    if len(args) == 2 and args[0] == "--gate" and args[1] in GATES:
        try:
            GATES[args[1]]()
        except CheckError as exc:
            print("SEMANTIC_REJECT:" + str(exc))
            return 19
        return 0
    require(args in ([], ["--core"]), "usage")
    summary = {}
    for name, fn in GATES.items():
        summary[name] = fn()
    if args == ["--core"]:
        print("Williams Conj 7.3 even-m frontier core OK:", summary)
        return 0
    src = pathlib.Path(__file__).read_bytes().decode("ascii")
    head, tail = src.split(chr(10) + "MUTANTS = (", 1)
    killed = 0
    with tempfile.TemporaryDirectory() as tmp:
        for midx, (gate, old, new, expected_tag) in enumerate(MUTANTS):
            require(head.count(old) == 1 and old != new, "anchor_" + str(midx))
            mut = head.replace(old, new) + chr(10) + "MUTANTS = (" + tail
            fp = pathlib.Path(tmp).joinpath("m" + str(midx) + ".py")
            fp.write_bytes(mut.encode("ascii"))
            expected_out = ("SEMANTIC_REJECT:" + expected_tag).encode("ascii") + bytes([10])
            outs = []
            for flags in ([], ["-O"]):
                proc = subprocess.run(
                    [sys.executable, "-B", "-S"] + flags + [os.fspath(fp), "--gate", gate],
                    capture_output=True,
                    timeout=90,
                )
                require(
                    proc.returncode == 19 and proc.stderr == b"" and proc.stdout == expected_out,
                    "survivor_" + str(midx),
                )
                outs.append(proc.stdout)
            require(outs[0] == outs[1], "mode_mismatch_" + str(midx))
            killed += 1
    print("Williams Conj 7.3 even-m frontier OK:", summary, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
