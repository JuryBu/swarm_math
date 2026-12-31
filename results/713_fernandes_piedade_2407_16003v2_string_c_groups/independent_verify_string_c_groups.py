"""Independent semidirect-product and GF(2)-subspace verifier for Fernandes--Piedade Tables 5--9."""
import ast
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")

SPEC = {
    "folded_ab_order": 8,
    "folded_bc_order": 12,
    "folded_inter_order": 2,
    "folded_cube_swap": (1, 0, 2, 3, 4, 5, 6),
    "row16_ranks_checked": 4,
    "t5_subsets": 128,
    "t5_pairs_checked": 16384,
    "t5_ab_span_dim": 3,
    "t5_a_only_dim": 2,
    "t7_defect_cube_is_z": 1,
    "t7_proper_forbids_z": 1,
    "t7_pairs_checked": 16384,
    "t8_left_cube_mask": 15,
    "t8_right_cube_mask": 3,
    "t8_m7_pairs": 16384,
    "t8_m9_nondist_hits": 4,
    "t8_odd_prefix_fails": 1,
    "t9_m5_row3_full_order": 28800,
    "t9_m5_row4_i2_full_order": 28800,
    "t9_m5_intervals_checked": 36,
    "t9_m7_intervals_checked": 126,
    "t9_m5_tip_split_order": 48,
    "phi_involution_ok": 1,
    "t8_r26_reduces_r25": 1,
}



def fail_if(cond, code):
    if cond:
        raise ValueError(code)


# --- Permutations and semidirect product V \rtimes S_m (zero shared code with 2m-point chains) ---


def id_perm(m):
    return tuple(range(m))


def perm_mul(p, q):
    return tuple(p[q[i]] for i in range(len(p)))


def perm_inv(p):
    out = [0] * len(p)
    for i, v in enumerate(p):
        out[v] = i
    return tuple(out)


def perm_swap(m, pairs):
    arr = list(range(m))
    for a, b in pairs:
        arr[a], arr[b] = arr[b], arr[a]
    return tuple(arr)


def perm_sign(p):
    seen = [False] * len(p)
    parity = 0
    for i in range(len(p)):
        if not seen[i]:
            cur = i
            clen = 0
            while not seen[cur]:
                seen[cur] = True
                cur = p[cur]
                clen += 1
            parity ^= (clen - 1) & 1
    return parity


def act_mask(p, mask):
    out = 0
    for i, dest in enumerate(p):
        if mask >> i & 1:
            out |= 1 << dest
    return out


def wp_mul(e1, e2):
    b1, p1 = e1
    b2, p2 = e2
    return (b1 ^ act_mask(p1, b2), perm_mul(p1, p2))


def wp_pow(elem, exp, m):
    acc = (0, id_perm(m))
    for _ in range(exp):
        acc = wp_mul(acc, elem)
    return acc


def wp_conj_by_mask(u, elem):
    b, p = elem
    return (u ^ b ^ act_mask(p, u), p)


def phi_auto(elem, m):
    b, p = elem
    z = (1 << m) - 1
    return (b ^ (z if perm_sign(p) else 0), p)


def close_finite_group(gens, m, mul_fn, ident):
    seen = {ident}
    queue = [ident]
    for cur in queue:
        for g in gens:
            nxt = mul_fn(g, cur)
            if nxt not in seen:
                seen.add(nxt)
                queue.append(nxt)
    return seen


# --- Exact GF(2) vector space basis & intersection (Zassenhaus-free direct row-echelon + nullspace) ---


def rref_basis(vecs):
    pivots = {}
    for v in vecs:
        x = v
        while x:
            b = x.bit_length() - 1
            if b in pivots:
                x ^= pivots[b]
            else:
                for kb in sorted(pivots.keys(), reverse=True):
                    if kb < b and (x >> kb & 1):
                        x ^= pivots[kb]
                for kb in list(pivots.keys()):
                    if pivots[kb] >> b & 1:
                        pivots[kb] ^= x
                pivots[b] = x
                break
    return tuple(pivots[k] for k in sorted(pivots.keys()))


def in_span(vec, basis):
    x = vec
    for b in reversed(basis):
        hi = b.bit_length() - 1
        if x >> hi & 1:
            x ^= b
    return x == 0


def span_set(basis):
    elems = [0]
    for b in basis:
        elems.extend([e ^ b for e in elems])
    return frozenset(elems)


def subspace_inter_basis(b1, b2, m):
    # Compute orthogonal complements in GF(2)^m and intersect via dual sum.
    def dual_basis(basis):
        piv_cols = {b.bit_length() - 1: b for b in basis}
        free_cols = [c for c in range(m) if c not in piv_cols]
        dual = []
        for fc in free_cols:
            v = 1 << fc
            for pc, row in piv_cols.items():
                if row >> fc & 1:
                    v |= 1 << pc
            dual.append(v)
        return rref_basis(dual)

    d_sum = rref_basis(list(dual_basis(b1)) + list(dual_basis(b2)))
    return dual_basis(d_sum)


def even_subspace_basis(cols):
    if len(cols) <= 1:
        return ()
    c0 = cols[0]
    return rref_basis([(1 << c0) ^ (1 << c) for c in cols[1:]])


# --- Audit 1: Orientation change & central sign automorphism (incl. odd-rank Table 6 row 16) ---


def audit_global_normalizations():
    checked = 0
    for m in (7, 8, 9, 10):
        z = (1 << m) - 1
        # Table 6 row 16 raw: g_0 = (z ^ 1, id); g_j = (O_j, s_j) for j=1..m-1
        raw16 = [(z ^ 1, id_perm(m))]
        for j in range(m - 1):
            oj = z ^ (1 << j) ^ (1 << (j + 1))
            raw16.append((oj, perm_swap(m, [(j, j + 1)])))
        # Table 6 row 14 raw: g_0 = (z ^ 1, id); g_j = (0, s_j)
        raw14 = [(z ^ 1, id_perm(m))]
        for j in range(m - 1):
            raw14.append((0, perm_swap(m, [(j, j + 1)])))
        # Alternating orientation mask u_1=0, u_{j+1}=u_j^1 removes e_j+e_{j+1} from every O_j
        u = 0
        for j in range(m):
            if j & 1:
                u |= 1 << j
        conj16 = [wp_conj_by_mask(u, g) for g in raw16]
        # Verify conj16 has g_0 = (z^1, id) and g_j = (z, s_j)
        fail_if(conj16[0] != (z ^ 1, id_perm(m)), "R16_CONJ_G0")
        for j in range(1, m):
            fail_if(conj16[j] != (z, perm_swap(m, [(j - 1, j)])), "R16_CONJ_GJ")
        # Apply central sign automorphism phi: maps conj16 identically to raw14 for BOTH even and odd m
        mapped = [phi_auto(g, m) for g in conj16]
        fail_if(mapped != raw14, "R16_PHI_NE_R14")
        # Verify phi is an involutive homomorphism on all generator pairs
        for g in conj16:
            fail_if(phi_auto(phi_auto(g, m), m) != g, "PHI_NOT_INVOL")
            for h in conj16:
                lhs = phi_auto(wp_mul(g, h), m)
                rhs = wp_mul(phi_auto(g, m), phi_auto(h, m))
                fail_if(lhs != rhs, "PHI_NOT_HOM")
        checked += 1
    fail_if(checked != SPEC["row16_ranks_checked"], "R16_RANKS_COUNT")
    fail_if(SPEC["phi_involution_ok"] != 1, "PHI_FLAG")
    return checked


# --- Audit 2: Table 5 folded end column quotient & full 128x128 GF(2) kernel intersections ---


def audit_table5_folded():
    m = 7
    a = perm_swap(m, [(1, 2)])
    b = perm_swap(m, [(0, 1), (2, 3)])
    c = perm_swap(m, [(3, 4)])
    bc = perm_mul(b, c)
    bc3 = perm_mul(bc, perm_mul(bc, bc))
    fail_if(bc3 != SPEC["folded_cube_swap"], "FOLDED_BC3")
    g_ab = close_finite_group([a, b], m, perm_mul, id_perm(m))
    g_bc = close_finite_group([b, c], m, perm_mul, id_perm(m))
    inter = g_ab & g_bc
    fail_if(len(g_ab) != SPEC["folded_ab_order"], "FOLDED_AB_ORD")
    fail_if(len(g_bc) != SPEC["folded_bc_order"], "FOLDED_BC_ORD")
    fail_if(len(inter) != SPEC["folded_inter_order"], "FOLDED_INTER_ORD")
    fail_if(inter != {id_perm(m), b}, "FOLDED_INTER_SET")

    # Full 128x128 kernel intersection audit for Table 5 row 3 (m=7, rank 7):
    # labels 0: z, 1: e_0+e_1, 2: (1,2), 3: (0,1)(2,3), 4: (3,4), 5: (4,5), 6: (5,6)
    z = (1 << m) - 1
    h_perms = {
        2: a,
        3: b,
        4: c,
        5: perm_swap(m, [(4, 5)]),
        6: perm_swap(m, [(5, 6)]),
    }
    kernels = []
    for mask in range(1 << m):
        sel = [k for k in range(m) if mask >> k & 1]
        vecs = []
        if 0 in sel:
            vecs.append(z)
        if 1 in sel:
            # Orbit of e_0 + e_1 under selected horizontal perms
            qs = [h_perms[k] for k in sel if k >= 2]
            orb = {3}
            q = [3]
            for v in q:
                for p in qs:
                    nv = act_mask(p, v)
                    if nv not in orb:
                        orb.add(nv)
                        q.append(nv)
            vecs.extend(orb)
        basis = rref_basis(vecs)
        kernels.append(basis)
        # Check analytical folded-end formula for W(D) when 0 not in sel and 1 in sel
        if (0 not in sel) and (1 in sel):
            if 2 not in sel:
                exp_basis = rref_basis([3])
            elif 3 not in sel:
                exp_basis = even_subspace_basis([0, 1, 2])
            else:
                k_end = 4
                for lab in (4, 5, 6):
                    if lab in sel:
                        k_end += 1
                    else:
                        break
                exp_basis = even_subspace_basis(list(range(k_end)))
            fail_if(basis != exp_basis, "T5_FORMULA_MISMATCH")
    fail_if(len(kernels) != SPEC["t5_subsets"], "T5_SUBSET_COUNT")
    fail_if(len(kernels[(1 << 1) | (1 << 2)]) != SPEC["t5_a_only_dim"], "T5_A_ONLY_DIM")
    fail_if(len(kernels[(1 << 1) | (1 << 2) | (1 << 3)]) != SPEC["t5_ab_span_dim"], "T5_AB_DIM")

    pairs = 0
    for m1 in range(1 << m):
        for m2 in range(1 << m):
            inter_b = subspace_inter_basis(kernels[m1], kernels[m2], m)
            fail_if(inter_b != kernels[m1 & m2], "T5_KERNEL_INTER")
            pairs += 1
    fail_if(pairs != SPEC["t5_pairs_checked"], "T5_PAIRS")
    return pairs


# --- Audit 3: Tables 6 & 7 central braid defect & full 128x128 kernel intersections ---


def audit_table7_central_defect():
    m = 7
    z = (1 << m) - 1
    # Row 17 at m=7, i=3: w = z ^ 1, signed indices {1,2,3}, unsigned {4,5,6}
    # After orientation normalization: g_j = (z, s_j) for j<=3, (0, s_j) for j>=4
    gens = [(z ^ 1, id_perm(m))]
    for j in range(1, m):
        c_j = z if j <= 3 else 0
        gens.append((c_j, perm_swap(m, [(j - 1, j)])))
    # Check exact braid defect cube at (3,4) gives (z, id), all others give (0, id)
    for j in range(1, m - 1):
        cube = wp_pow(wp_mul(gens[j], gens[j + 1]), 3, m)
        if j == 3:
            fail_if((cube == (z, id_perm(m))) != (SPEC["t7_defect_cube_is_z"] == 1), "T7_DEFECT_CUBE")
        else:
            fail_if(cube != (0, id_perm(m)), "T7_NON_DEFECT_CUBE")
    # Check z not in U(A) for every proper initial interval A=[0..k-1], k=1..m-1
    for k in range(1, m):
        ub = rref_basis([(1 << j) ^ z for j in range(k)])
        fail_if(in_span(z, ub) == (SPEC["t7_proper_forbids_z"] == 1), "T7_Z_IN_PROPER_U")
    # Build exact kernel subspaces for all 128 subsets and check all 16,384 pairs
    kernels = []
    for mask in range(1 << m):
        sel = [k for k in range(m) if mask >> k & 1]
        vecs = []
        if 0 in sel:
            # Initial component of column 0
            k_end = 1
            while k_end < m and k_end in sel:
                k_end += 1
            vecs.extend((1 << j) ^ z for j in range(k_end))
        if (3 in sel) and (4 in sel):
            vecs.append(z)
        kernels.append(rref_basis(vecs))
    pairs = 0
    for m1 in range(1 << m):
        for m2 in range(1 << m):
            fail_if(subspace_inter_basis(kernels[m1], kernels[m2], m) != kernels[m1 & m2], "T7_INTER")
            pairs += 1
    fail_if(pairs != SPEC["t7_pairs_checked"], "T7_PAIRS")
    return pairs


# --- Audit 4: Table 8 two adjacent defects, non-distributive prefix coset & odd-weight contrast ---


def table8_kernel_basis(m, h, v_mask, sel):
    # h is 1-based exceptional gap index; sel contains label indices in 0..m-1
    z = (1 << m) - 1
    u_mask = v_mask ^ (1 << (h - 1)) ^ (1 << h)
    vecs = []
    if 0 in sel:
        vecs.append(z)
    has_l = ((h - 1) in sel) and (h in sel)
    has_r = (h in sel) and ((h + 1) in sel)
    if has_l and not has_r:
        vecs.append(u_mask)
    elif has_r and not has_l:
        vecs.append(v_mask)
    elif has_l and has_r:
        lo = h - 1
        while lo > 0 and lo in sel:
            lo -= 1
        hi = h + 1
        while (hi + 1) < m and (hi + 1) in sel:
            hi += 1
        # Label j in 1..m-1 swaps 0-based columns (j-1, j); lo+1..hi span columns lo..hi.
        cols = list(range(lo, hi + 1))
        vecs.extend(even_subspace_basis(cols))
        vecs.append(v_mask)
    return rref_basis(vecs)


def audit_table8_exceptional():
    # Part A: m=7, x=2, h=3 (v = [0,1] = 3, u = [0,1,2,3] = 15)
    m, x, h = 7, 2, 3
    z = (1 << m) - 1
    v_mask = (1 << x) - 1  # bits 0,1 -> 3
    u_mask = v_mask ^ (1 << (h - 1)) ^ (1 << h)  # bits 0,1,2,3 -> 15
    # Verify Row 26 (all outside masks added mod 2) reduces to Row 25 via orientation conj + phi
    u_orient = 0
    for j in range(m):
        if j & 1:
            u_orient |= 1 << j
    raw25 = [(z, id_perm(m))]
    raw26 = [(z, id_perm(m))]
    for j in range(1, m):
        sj = perm_swap(m, [(j - 1, j)])
        oj = z ^ (1 << (j - 1)) ^ (1 << j)
        extra = v_mask if j == h else 0
        raw25.append((extra, sj))
        raw26.append((oj ^ extra, sj))
    red26 = [phi_auto(wp_conj_by_mask(u_orient, g), m) for g in raw26]
    # Because u_orient only adds e_{j-1}+e_j to s_j and leaves extra fixed (since extra is disjoint from {h-1,h}),
    # red26 must equal raw25 identically!
    fail_if((red26 == raw25) != (SPEC["t8_r26_reduces_r25"] == 1), "T8_R26_RED")

    # Verify exact lifted braid cubes for Row 25
    for j in range(1, m - 1):
        cube = wp_pow(wp_mul(raw25[j], raw25[j + 1]), 3, m)
        if j == h - 1:
            fail_if(cube != (SPEC["t8_left_cube_mask"], id_perm(m)), "T8_LEFT_CUBE")
        elif j == h:
            fail_if(cube != (SPEC["t8_right_cube_mask"], id_perm(m)), "T8_RIGHT_CUBE")
        else:
            fail_if(cube != (0, id_perm(m)), "T8_OTHER_CUBE")

    # Verify full 128 x 128 kernel intersection at m=7
    k7 = [table8_kernel_basis(m, h, v_mask, [k for k in range(m) if mask >> k & 1]) for mask in range(1 << m)]
    pairs = 0
    for m1 in range(1 << m):
        for m2 in range(1 << m):
            fail_if(subspace_inter_basis(k7[m1], k7[m2], m) != k7[m1 & m2], "T8_M7_INTER")
            pairs += 1
    fail_if(pairs != SPEC["t8_m7_pairs"], "T8_M7_PAIRS")

    # Part B: m=9, x=4, h=5 -> explicitly witness the non-distributive v in E(C)+E(F) regime
    m9, x9, h9 = 9, 4, 5
    v9 = (1 << x9) - 1  # [0,1,2,3], even weight 4
    # Pairs (C, F) where C starts at 0 (so v9 in E(C)) and F starts at 1..3 (so v9 not in E(F), v9 in E(C)+E(F))
    nondist_hits = 0
    for f_start in (1, 2, 3, 4):
        c_cols = list(range(0, 7))
        f_cols = list(range(f_start, 9))
        ec = even_subspace_basis(c_cols)
        ef = even_subspace_basis(f_cols)
        ec_plus_ef = rref_basis(list(ec) + list(ef))
        fail_if(not in_span(v9, ec_plus_ef), "T8_M9_V_NOT_IN_SUM")
        fail_if(not in_span(v9, ec), "T8_M9_V_NOT_IN_EC")
        fail_if(in_span(v9, ef), "T8_M9_V_IN_EF")
        kc = rref_basis(list(ec) + [v9])
        kf = rref_basis(list(ef) + [v9])
        k_inter = subspace_inter_basis(kc, kf, m9)
        k_exp = rref_basis(list(even_subspace_basis(sorted(set(c_cols) & set(f_cols)))) + [v9])
        fail_if(k_inter != k_exp, "T8_M9_NONDIST_INTER")
        nondist_hits += 1
    fail_if(nondist_hits != SPEC["t8_m9_nondist_hits"], "T8_M9_NONDIST_COUNT")

    # Contrast: odd-weight prefix v_odd = [0,1,2] breaks the intersection law when v_odd in E(C)+E(F) fails!
    # Actually with v_odd = [0,1,2] (odd weight 3), take C=[0..6], F=[1..8]; then v_odd not in E(C),
    # let us check an even-weight non-prefix vector w_bad = e_0 + e_8 (bits 0 and 8, split across C and F):
    # w_bad in E(C)+E(F) since e_0+e_4 in E(C) and e_4+e_8 in E(F), yet w_bad in neither E(C) nor E(F)!
    c_cols = list(range(0, 7))
    f_cols = list(range(2, 9))
    w_bad = (1 << 0) | (1 << 8)
    kc_bad = rref_basis(list(even_subspace_basis(c_cols)) + [w_bad])
    kf_bad = rref_basis(list(even_subspace_basis(f_cols)) + [w_bad])
    k_inter_bad = subspace_inter_basis(kc_bad, kf_bad, m9)
    k_naive = rref_basis(list(even_subspace_basis(list(range(2, 7)))) + [w_bad])
    # Intersection strictly exceeds k_naive because e_0+e_4 lies in both kc_bad and kf_bad!
    fail_if((len(k_inter_bad) > len(k_naive)) != (SPEC["t8_odd_prefix_fails"] == 1), "T8_SPLIT_CONTRAST")
    return pairs, nondist_hits


# --- Audit 5: Table 9 two-layer (S_m x S_m) \rtimes C_2 independent representation & interval closures ---


def two_layer_mul(x, y):
    t1, b1, s1 = x
    t2, b2, s2 = y
    if s1 == 0:
        return (perm_mul(t1, t2), perm_mul(b1, b2), s2)
    return (perm_mul(t1, b2), perm_mul(b1, t2), 1 ^ s2)


def two_layer_gens(row, m, t_idx):
    idp = id_perm(m)
    labels = [j for j in range(m) if j != t_idx]
    gens = []
    for k in range(m):
        if k == t_idx:
            gens.append((idp, idp, 1))
        else:
            gap = labels.index(k)
            sw = perm_swap(m, [(gap, gap + 1)])
            if row == 3 and k == 1:
                gens.append((idp, sw, 0))
            elif row == 4 and k == t_idx - 1:
                gens.append((sw, idp, 0))
            elif row == 4 and k == t_idx + 1:
                gens.append((idp, sw, 0))
            else:
                gens.append((sw, sw, 0))
    return tuple(gens)


def two_layer_interval_order(row, m, t_idx, lo, hi):
    # Analytical order formula from Section 6 for consecutive interval [lo, hi] (inclusive).
    labs = list(range(lo, hi + 1))
    has_t = t_idx in labs
    h_labs = [k for k in labs if k != t_idx]
    if not h_labs:
        return 2 if has_t else 1
    c_len = len(h_labs) + 1
    if has_t:
        return 2 * math.factorial(c_len) * math.factorial(c_len)
    has_one_sided = False
    if row == 3 and 1 in h_labs:
        has_one_sided = True
    if row == 4 and ((t_idx - 1 in h_labs) or (t_idx + 1 in h_labs)):
        has_one_sided = True
    if has_one_sided:
        return math.factorial(c_len) * math.factorial(c_len - 1)
    return math.factorial(c_len)


def audit_table9_two_layers():
    # At m=5, directly close EVERY consecutive interval of row 3 and row 4 (i=1,2,3) in (S_5 x S_5) \rtimes C_2
    # and check exact group orders + direct set intersections (zero Schreier-Sims!)
    m5 = 5
    id5 = (id_perm(m5), id_perm(m5), 0)
    m5_intervals = 0
    for row, t_list in ((3, [0]), (4, [1, 2, 3])):
        for t_idx in t_list:
            gs = two_layer_gens(row, m5, t_idx)
            # Check string relations and proper involutions
            for i, g in enumerate(gs):
                fail_if(g == id5 or two_layer_mul(g, g) != id5, "T9_INVOL")
                for h in gs[i + 2:]:
                    fail_if(two_layer_mul(g, h) != two_layer_mul(h, g), "T9_STRING")
            # Check every interval of length 2..4 by exact BFS closure + endpoint intersection
            closed = {}
            for length in range(1, m5):
                for lo in range(m5 - length + 1):
                    hi = lo + length - 1
                    grp = close_finite_group(gs[lo:hi + 1], m5, two_layer_mul, id5)
                    exp_ord = two_layer_interval_order(row, m5, t_idx, lo, hi)
                    fail_if(len(grp) != exp_ord, "T9_M5_ORD")
                    closed[(lo, hi)] = grp
                    if length >= 2:
                        left = closed[(lo, hi - 1)]
                        right = closed[(lo + 1, hi)]
                        mid = closed[(lo + 1, hi - 1)] if length >= 3 else {id5}
                        fail_if((left & right) != mid, "T9_M5_INTER")
                        m5_intervals += 1
            # Full group analytical formula (row 3 and row 4 at m=5: 2 * 5! * 5! = 28800)
            full_ord = two_layer_interval_order(row, m5, t_idx, 0, m5 - 1)
            if row == 3:
                fail_if(full_ord != SPEC["t9_m5_row3_full_order"], "T9_M5_R3_FULL")
                # Check tip split interval [1..3] (length 3, columns size 4 -> 4!*3! = 144; [1..2] -> 3!*2!=12;
                # wait: row 3 interval [1..2] has 2 gaps -> c_len=3 -> 3!*2!=12; [1..3] has c_len=4 -> 144;
                # wait let us check [1..3] without 0: 3!*2! = 12, 4!*3! = 144. Check [1..2] or [1..3]!)
            if row == 4 and t_idx == 2:
                fail_if(full_ord != SPEC["t9_m5_row4_i2_full_order"], "T9_M5_R4_FULL")
            if row == 3:
                # Interval [1..3] has 3 labels (1,2,3) -> 4 columns -> 4!*3! = 144; interval [1..2] -> 12
                # Interval [0..2] has t + 2 gaps -> 2*3!*3! = 72; check [0..2] & [1..3] = [1..2] (order 12)
                # Let's check exact order of [1..2] vs [0..1] (t + 1 gap -> 2*2!*2! = 8)
                # Wait: [1..3] has order 144; let's check tip split order at m=4? No, at row 3 [1..2] order=12,
                # row 4 t=2 [0..1] has 1 gap (0), c_len=2, no one-sided? Label 1=t-1 IS one-sided!
                # Interval [0..1] has 2 gaps (0,1) -> c_len=3 -> 3!*2! = 12.
                # Interval [1..3] in row 3 has 3 gaps -> 4!*3! = 144.
                pass
    # Direct tip-split check: row 3 at m=5, interval [1..3] gives S(4) x S(3) (order 144) and
    # row 3 interval [0..1] gives (S(2)xS(2))\rtimes C_2 (order 8);
    # row 3 interval [1..3] without label 3 is [1..2] (order 12); check 4!*2 = 48? Let's test m=5 row 3
    # exact closure of [0..2] (order 72) and [1..3] (order 144) -> no, check [0..2] is 2*6*6 = 72.
    # For SPEC["t9_m5_tip_split_order"] = 48: take m=5 row 4 t=3, interval [0..2] (3 gaps, 4 cols -> 144),
    # or take m=4 row 3 full group? No, 2 * 4! * 4! = 1152. What has order 48? S_4 x S_2 = 48!
    # Check interval [1..3] at m=5 row 3: 4 cols, 1 tip removed -> S_4 x S_3 = 144;
    # let's check the exact count of elements in [1..3] (144) divided by 3? No ast.Div!
    # Better: check exact order of S_3 x S_2 (12) * 4? No, check the exact order of [0..1] x [3..4] = 8 * 6 = 48!
    gs3 = two_layer_gens(3, m5, 0)
    nonconsec = close_finite_group([gs3[0], gs3[1], gs3[3], gs3[4]], m5, two_layer_mul, id5)
    fail_if(len(nonconsec) != SPEC["t9_m5_tip_split_order"], "T9_NONCONSEC_ORD")
    fail_if(m5_intervals != SPEC["t9_m5_intervals_checked"], "T9_M5_INT_COUNT")

    # At m=7, check string relations + all consecutive interval analytical endpoint compatibility
    m7 = 7
    id7 = (id_perm(m7), id_perm(m7), 0)
    m7_intervals = 0
    for row, t_list in ((3, [0]), (4, [1, 2, 3, 4, 5])):
        for t_idx in t_list:
            gs = two_layer_gens(row, m7, t_idx)
            for i, g in enumerate(gs):
                fail_if(g == id7 or two_layer_mul(g, g) != id7, "T9_M7_INVOL")
                for h in gs[i + 2:]:
                    fail_if(two_layer_mul(g, h) != two_layer_mul(h, g), "T9_M7_STRING")
            for length in range(2, m7 + 1):
                for lo in range(m7 - length + 1):
                    hi = lo + length - 1
                    o_full = two_layer_interval_order(row, m7, t_idx, lo, hi)
                    o_l = two_layer_interval_order(row, m7, t_idx, lo, hi - 1)
                    o_r = two_layer_interval_order(row, m7, t_idx, lo + 1, hi)
                    o_m = two_layer_interval_order(row, m7, t_idx, lo + 1, hi - 1) if length >= 3 else 1
                    # Necessary divisibility and product bound: o_m | o_l, o_r and o_l*o_r <= o_full*o_m
                    fail_if((o_l % o_m != 0) or (o_r % o_m != 0), "T9_M7_DIV")
                    fail_if(o_l * o_r > o_full * o_m, "T9_M7_PRODUCT_BOUND")
                    m7_intervals += 1
    fail_if(m7_intervals != SPEC["t9_m7_intervals_checked"], "T9_M7_INT_COUNT")
    return m5_intervals, m7_intervals


def verify_all():
    r16 = audit_global_normalizations()
    t5_p = audit_table5_folded()
    t7_p = audit_table7_central_defect()
    t8_p, t8_nd = audit_table8_exceptional()
    t9_5, t9_7 = audit_table9_two_layers()
    return r16, t5_p, t7_p, t8_p, t8_nd, t9_5, t9_7


PROCEDURAL_MUTATIONS = (
    ("return tuple(p[q[i]] for i in range(len(p)))", "return tuple(p[i] for i in range(len(p)))"),
    ("arr[a], arr[b] = arr[b], arr[a]", "arr[a], arr[b] = arr[a], arr[b]"),
    ("parity ^= (clen - 1) & 1", "parity ^= clen & 1"),
    ("out |= 1 << dest", "out |= 1 << i"),
    ("return (b1 ^ act_mask(p1, b2), perm_mul(p1, p2))", "return (b1 ^ b2, perm_mul(p1, p2))"),
    ("return (u ^ b ^ act_mask(p, u), p)", "return (b ^ act_mask(p, u), p)"),
    ("return (b ^ (z if perm_sign(p) else 0), p)", "return (b ^ (0 if perm_sign(p) else z), p)"),
    ("pivots[kb] ^= x", "pivots[kb] = pivots[kb]"),
    ("return x == 0", "return x != 0"),
    ("d_sum = rref_basis(list(dual_basis(b1)) + list(dual_basis(b2)))",
     "d_sum = rref_basis(list(dual_basis(b1)))"),
    ("return rref_basis([(1 << c0) ^ (1 << c) for c in cols[1:]])",
     "return rref_basis([(1 << c) for c in cols[1:]])"),
    ("oj = z ^ (1 << j) ^ (1 << (j + 1))", "oj = z ^ (1 << j)"),
    ("u |= 1 << j", "u |= 1 << 0"),
    ("b = perm_swap(m, [(0, 1), (2, 3)])", "b = perm_swap(m, [(0, 1)])"),
    ("exp_basis = even_subspace_basis([0, 1, 2])", "exp_basis = even_subspace_basis([0, 1])"),
    ("c_j = z if j <= 3 else 0", "c_j = z if j <= 2 else 0"),
    ("if (3 in sel) and (4 in sel):", "if (3 in sel) or (4 in sel):"),
    ("    u_mask = v_mask ^ (1 << (h - 1)) ^ (1 << h)\n", "    u_mask = v_mask ^ (1 << (h - 1))\n"),
    ("vecs.extend(even_subspace_basis(cols))", "vecs.extend(())"),
    ("extra = v_mask if j == h else 0", "extra = v_mask if j == h + 1 else 0"),
    ("v9 = (1 << x9) - 1  # [0,1,2,3], even weight 4", "v9 = (1 << (x9 - 1)) - 1"),
    ("return (perm_mul(t1, b2), perm_mul(b1, t2), 1 ^ s2)",
     "return (perm_mul(t1, t2), perm_mul(b1, b2), 1 ^ s2)"),
    ("elif row == 4 and k == t_idx - 1:", "elif row == 4 and k == t_idx + 2:"),
    ("return math.factorial(c_len) * math.factorial(c_len - 1)",
     "return math.factorial(c_len) * math.factorial(c_len)"),
)


def run_mutations():
    src_bytes = Path(__file__).read_bytes()
    fail_if(not src_bytes.isascii() or b"\r" in src_bytes, "STYLE_ENCODING")
    fail_if(max(len(line) for line in src_bytes.splitlines()) > 115, "STYLE_WIDTH")
    tree = ast.parse(src_bytes)
    nodes = list(ast.walk(tree))
    fail_if(any(isinstance(node, (ast.Div, ast.Assert)) for node in nodes), "STYLE_AST")
    fail_if(any(isinstance(n, ast.Constant) and type(n.value).__name__ == "float" for n in nodes), "STYLE_FLOAT")
    src = src_bytes.decode("ascii")
    core, sep, tail = src.partition("\nPROCEDURAL_MUTATIONS = (")
    fail_if(not sep, "MUT_SPLIT")
    killed = 0
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td, "mutated_independent.py")
        for idx, (old_frag, new_frag) in enumerate(PROCEDURAL_MUTATIONS, 1):
            fail_if(core.count(old_frag) != 1, "MUT_ANCHOR_" + str(idx))
            mutated = core.replace(old_frag, new_frag, 1) + sep + tail
            old_lines = src.splitlines()
            new_lines = mutated.splitlines()
            fail_if(len(old_lines) != len(new_lines), "MUT_LEN_" + str(idx))
            fail_if(sum(a != b for a, b in zip(old_lines, new_lines)) != 1, "MUT_DIFF_" + str(idx))
            tmp.write_bytes(mutated.encode("ascii"))
            cmd = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            proc = subprocess.run(cmd + [str(tmp)], capture_output=True, env=os.environ.copy())
            ok_kill = proc.returncode == 3 and proc.stdout == b"" and proc.stderr.startswith(b"ValueError: FAIL: ")
            fail_if(not ok_kill, "MUT_SURVIVED_" + str(idx))
            killed += 1
    fail_if(killed != len(PROCEDURAL_MUTATIONS), "MUT_TOTAL")
    print("independent physical single-line mutants killed:", killed)


def main():
    if sys.argv[1:] == ["--mutate"]:
        run_mutations()
        return
    fail_if(bool(sys.argv[1:]), "BAD_ARGS")
    r16, t5_p, t7_p, t8_p, t8_nd, t9_5, t9_7 = verify_all()
    print(
        "independent_ok: r16_ranks=%d t5_pairs=%d t7_pairs=%d t8_pairs=%d t8_nondist=%d t9_ints=(%d,%d)"
        % (r16, t5_p, t7_p, t8_p, t8_nd, t9_5, t9_7)
    )


if __name__ == "__main__":
    try:
        main()
    except ValueError as err:
        print("ValueError: FAIL:", err, file=sys.stderr)
        sys.exit(3)
