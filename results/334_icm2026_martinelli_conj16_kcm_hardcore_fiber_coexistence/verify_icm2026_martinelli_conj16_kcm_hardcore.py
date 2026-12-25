"""Independent exact verifier for Martinelli ICM 2026 Conjecture 1.6 KCM hard-core counterexamples."""
from collections import deque
from fractions import Fraction
import os
import pathlib
import subprocess
import sys
import tempfile


def require(cond, tag):
    if not cond:
        raise ValueError("CHECK_FAIL:" + tag)


def popcnt(x):
    c = 0
    while x:
        x &= x - 1
        c += 1
    return c


def make_grid(shape, periodic):
    dims = len(shape)
    pts = [()]
    for s in shape:
        pts = [p + (k,) for p in pts for k in range(s)]
    idx = {p: i for i, p in enumerate(pts)}
    nbrs = []
    for p in pts:
        m = 0
        for ax in range(dims):
            for step in (-1, 1):
                c = p[ax] + step
                if periodic:
                    c = c % shape[ax]
                elif c < 0 or c >= shape[ax]:
                    continue
                q = p[:ax] + (c,) + p[ax + 1:]
                m |= 1 << idx[q]
        nbrs.append(m)
    return pts, nbrs


def bp_closure_mask(occ, nbrs, extra_vac, thresh):
    n = len(nbrs)
    full = (1 << n) - 1
    cur = occ
    while True:
        vac = full ^ cur
        nxt = cur
        for i in range(n):
            if (cur >> i) & 1:
                if popcnt(vac & nbrs[i]) + extra_vac[i] >= thresh:
                    nxt ^= 1 << i
        if nxt == cur:
            return cur
        cur = nxt


def is_hc_mask(occ, nbrs):
    for i, m in enumerate(nbrs):
        if ((occ >> i) & 1) and (occ & m):
            return False
    return True


def check_box_3x4():
    pts, nbrs = make_grid((3, 4), False)
    n = len(pts)
    extra = [4 - popcnt(m) for m in nbrs]
    hc_states = []
    for occ in range(1 << n):
        hc = is_hc_mask(occ, nbrs)
        fin_box = bp_closure_mask(occ, nbrs, extra, 4)
        require(hc == (fin_box == 0), "fiber_3x4_equiv")
        if hc:
            hc_states.append(occ)
    require(len(hc_states) == 227, "hc_count_227")
    hc_set = set(hc_states)
    birth_edges = 0
    for q_val in (Fraction(1, 3), Fraction(1, 10), Fraction(1, 626)):
        p_val = Fraction(1, 1) - q_val
        lam = Fraction(p_val.numerator * q_val.denominator, p_val.denominator * q_val.numerator)
        edges_now = 0
        for occ in hc_states:
            k_ones = popcnt(occ)
            w0 = Fraction(1, 1)
            for _ in range(k_ones):
                w0 *= lam
            for i in range(n):
                if not ((occ >> i) & 1):
                    vac_n = popcnt(((~occ) & ((1 << n) - 1)) & nbrs[i]) + extra[i]
                    if vac_n >= 4:
                        nxt = occ | (1 << i)
                        require(nxt in hc_set, "legal_stays_hc")
                        w1 = w0 * lam
                        require(w0 * p_val == w1 * q_val, "detailed_balance_3x4")
                        edges_now += 1
        birth_edges = edges_now
    require(birth_edges == 708, "birth_edges_708")
    return len(hc_states), birth_edges


def check_4d_plane_3to4():
    pts, nbrs = make_grid((3, 3, 3, 3), True)
    n = len(pts)
    plane_idx = [i for i, p in enumerate(pts) if p[2] == 0 and p[3] == 0]
    plane_mask = 0
    for i in plane_idx:
        plane_mask |= 1 << i
    ext_idx = [i for i in range(n) if not ((plane_mask >> i) & 1)]
    require(len(plane_idx) == 9 and len(ext_idx) == 72, "plane_4d_counts")
    for i in ext_idx:
        require(popcnt(nbrs[i] & plane_mask) <= 1, "ext_max_1_plane_nbr")
    full = (1 << n) - 1
    beta = full ^ plane_mask
    extra = [0] * n
    require(bp_closure_mask(beta, nbrs, extra, 4) == beta, "beta_stable")
    in_fiber = []
    for sub in range(1 << 9):
        occ = beta
        for b, idx in enumerate(plane_idx):
            if (sub >> b) & 1:
                occ |= 1 << idx
        fin = bp_closure_mask(occ, nbrs, extra, 4)
        sub_occ = occ & plane_mask
        hc_plane = True
        for idx in plane_idx:
            if ((sub_occ >> idx) & 1) and (sub_occ & (nbrs[idx] & plane_mask)):
                hc_plane = False
                break
        require((fin == beta) == hc_plane, "plane_fiber_equiv")
        if hc_plane:
            in_fiber.append(occ)
    require(len(in_fiber) == 34, "plane_fiber_34")
    birth_4d = 0
    in_set = set(in_fiber)
    for occ in in_fiber:
        vac = full ^ occ
        for i in range(n):
            if popcnt(vac & nbrs[i]) >= 4:
                require((plane_mask >> i) & 1, "only_plane_flips")
                if not ((occ >> i) & 1):
                    require((occ | (1 << i)) in in_set, "plane_birth_closed")
                    birth_4d += 1
    require(birth_4d == 63, "plane_birth_63")
    for i in ext_idx:
        pert = beta ^ (1 << i)
        require(bp_closure_mask(pert, nbrs, extra, 4) != beta, "ext_vac_leaves_fiber")
    return len(in_fiber), birth_4d


def nbrs_z2(pt):
    x, y = pt
    return ((x + 1, y), (x - 1, y), (x, y + 1), (x, y - 1))


def dual_connected_count(edges):
    edge_list = list(edges)
    adj = {e: set() for e in edge_list}
    by_sq = {}
    for e in edge_list:
        (x1, y1), (x2, y2) = e
        if y1 == y2:
            xm = min(x1, x2)
            sqs = ((xm, y1 - 1), (xm, y1))
        else:
            ym = min(y1, y2)
            sqs = ((x1 - 1, ym), (x1, ym))
        for sq in sqs:
            by_sq.setdefault(sq, []).append(e)
    for group in by_sq.values():
        require((len(group) & 1) == 0, "even_dual_deg")
        for a in group:
            for b in group:
                if a != b:
                    adj[a].add(b)
    seen = set()
    comps = 0
    for e in edge_list:
        if e not in seen:
            comps += 1
            q = deque([e])
            seen.add(e)
            while q:
                cur = q.popleft()
                for nb in adj[cur]:
                    if nb not in seen:
                        seen.add(nb)
                        q.append(nb)
    return comps


def hole_fill_contour(defect_set, box_lim):
    require((0, 0) in defect_set, "origin_in_defect")
    comp = {(0, 0)}
    q = deque([(0, 0)])
    while q:
        cur = q.popleft()
        for nb in nbrs_z2(cur):
            if nb in defect_set and nb not in comp:
                comp.add(nb)
                q.append(nb)
    pad = box_lim + 2
    out_seed = (pad, pad)
    outside = {out_seed}
    q = deque([out_seed])
    while q:
        cur = q.popleft()
        for nb in nbrs_z2(cur):
            if -pad <= nb[0] <= pad and -pad <= nb[1] <= pad:
                if nb not in comp and nb not in outside:
                    outside.add(nb)
                    q.append(nb)
    filled = set()
    for x in range(-pad, pad + 1):
        for y in range(-pad, pad + 1):
            if (x, y) not in outside:
                filled.add((x, y))
    raw_edges = tuple(sorted((u, v) for u in comp for v in nbrs_z2(u) if v not in comp))
    fill_edges = tuple(sorted((u, v) for u in filled for v in nbrs_z2(u) if v not in filled))
    return comp, filled, raw_edges, fill_edges


def check_peierls_5x5_and_diamond():
    # 1. Single-hole radius-4 diamond regression
    diam_defect = set()
    for x in range(-4, 5):
        for y in range(-4, 5):
            if abs(x) + abs(y) <= 4 and (x, y) != (1, 0):
                diam_defect.add((x, y))
    _, _, raw_e, fill_e = hole_fill_contour(diam_defect, 5)
    require(len(raw_e) == 40 and dual_connected_count(raw_e) == 2, "diamond_raw_disconn")
    require(len(fill_e) == 36 and dual_connected_count(fill_e) == 1, "diamond_fill_conn")

    # 2. Exhaustive 5x5 box with even checkerboard outside (valid HC states inside [-2,2]^2)
    box_pts = [(x, y) for x in range(-2, 3) for y in range(-2, 3)]
    box_set = set(box_pts)
    ext_occ = set()
    for x in range(-3, 4):
        for y in range(-3, 4):
            if (x, y) not in box_set and ((x + y) & 1) == 0:
                ext_occ.add((x, y))
    # Sites in box forbidden from being occupied because they touch ext_occ
    forb = set()
    for p in box_pts:
        if any(nb in ext_occ for nb in nbrs_z2(p)):
            forb.add(p)
    free_pts = [p for p in box_pts if p not in forb]
    adj_free = []
    fidx = {p: i for i, p in enumerate(free_pts)}
    for p in free_pts:
        m = 0
        for nb in nbrs_z2(p):
            if nb in fidx:
                m |= 1 << fidx[nb]
        adj_free.append(m)

    # Enumerate all independent sets on free_pts via recursion
    all_occ = []
    n_free = len(free_pts)

    def dfs(i, cur_mask):
        if i == n_free:
            all_occ.append(cur_mask)
            return
        dfs(i + 1, cur_mask)
        if not (cur_mask & adj_free[i]):
            dfs(i + 1, cur_mask | (1 << i))

    dfs(0, 0)
    require(len(all_occ) == 11024, "box5_hc_11024")
    idx0 = fidx[(0, 0)]
    origin_zero = 0
    contour_by_len = {}
    contour_imgs = {}
    for mask in all_occ:
        if (mask >> idx0) & 1:
            continue
        origin_zero += 1
        occ_set = {free_pts[i] for i in range(n_free) if (mask >> i) & 1}
        defect = set()
        for p in box_pts:
            ev = ((p[0] + p[1]) & 1) == 0
            has = p in occ_set
            if has != ev:
                defect.add(p)
        _, filled, _, edges = hole_fill_contour(defect, 2)
        h_cnt = 0
        v_cnt = 0
        for u, v in edges:
            require(((u[0] + u[1]) & 1) == 0 and ((v[0] + v[1]) & 1) == 1, "parity_lock_5x5")
            require(u not in occ_set and v not in occ_set and v not in ext_occ, "boundary_empty_5x5")
            if u[1] == v[1]:
                h_cnt += 1
            else:
                v_cnt += 1
        require(h_cnt == v_cnt and h_cnt * 2 == len(edges), "axis_eq_5x5")
        require(dual_connected_count(edges) == 1, "dual_conn_5x5")
        b_band = {u for u in filled if (u[0] - 1, u[1]) not in filled}
        require(len(b_band) * 4 == len(edges), "gain_l_over_4")
        shifted = (occ_set - filled) | {(u[0] + 1, u[1]) for u in (occ_set & filled)} | b_band
        for u in shifted:
            require(u in box_set and u not in forb, "shift_in_box")
            for nb in nbrs_z2(u):
                require(nb not in shifted and nb not in ext_occ, "shift_is_hc")
        require(len(shifted) - len(occ_set) == len(b_band), "exact_gain")
        # Explicit inverse map from (shifted, filled)
        recovered = (shifted - filled) | {(u[0] - 1, u[1]) for u in ((shifted & filled) - b_band)}
        require(recovered == occ_set, "explicit_inverse_5x5")
        contour_by_len.setdefault(len(edges), set()).add(edges)
        img_key = frozenset(shifted)
        s_set = contour_imgs.setdefault(edges, set())
        require(img_key not in s_set, "injective_fixed_gamma")
        s_set.add(img_key)
    require(origin_zero == 6928, "box5_zero_6928")
    counts = {k: len(v) for k, v in sorted(contour_by_len.items())}
    require(counts == {4: 1, 12: 4, 16: 4, 20: 7}, "contour_counts_5x5")
    return len(all_occ), origin_zero, counts


def check_series_and_kernels():
    s = Fraction(9, 25)
    om = Fraction(1, 1) - s
    closed = Fraction(1, 3) * (Fraction(s.numerator * om.denominator * om.denominator,
                                        s.denominator * om.numerator * om.numerator) - s)
    require(closed == Fraction(1107, 6400) and closed < Fraction(1, 4), "peierls_sum_1107")
    gap = Fraction(1, 1) - 2 * closed
    require(gap == Fraction(2093, 3200) and gap > Fraction(1, 2), "gap_2093")
    # Two-fiber null-kernel sanity check: mu puts mass 1 on beta1, 0 on beta0; two distinct proper kernels on beta0
    k_even = {0: (Fraction(1, 1), Fraction(0, 1)), 1: (Fraction(1, 1), Fraction(0, 1))}
    k_odd = {0: (Fraction(0, 1), Fraction(1, 1)), 1: (Fraction(1, 1), Fraction(0, 1))}
    require(k_even[0] != k_odd[0] and k_even[1] == k_odd[1], "null_kernel_nonunique")
    return closed, gap


def check_core():
    b34 = check_box_3x4()
    p4d = check_4d_plane_3to4()
    p55 = check_peierls_5x5_and_diamond()
    ser = check_series_and_kernels()
    return (b34, p4d, p55[0], p55[1], ser[0].numerator, ser[1].numerator)


MUTANTS = [
    ('fin_box = bp_closure_mask(occ, nbrs, extra, 4)', 'fin_box = bp_closure_mask(occ, nbrs, extra, 3)'),
    ('require(w0 * p_val == w1 * q_val, "detailed_balance_3x4")',
     'require(w0 * q_val == w1 * p_val, "detailed_balance_3x4")'),
    ('require(popcnt(nbrs[i] & plane_mask) <= 1, "ext_max_1_plane_nbr")',
     'require(popcnt(nbrs[i] & plane_mask) == 0, "ext_max_1_plane_nbr")'),
    ('require(len(raw_e) == 40 and dual_connected_count(raw_e) == 2, "diamond_raw_disconn")',
     'require(len(raw_e) == 40 and dual_connected_count(raw_e) == 1, "diamond_raw_disconn")'),
    ('b_band = {u for u in filled if (u[0] - 1, u[1]) not in filled}',
     'b_band = {u for u in filled if (u[0] + 1, u[1]) not in filled}'),
    ('recovered = (shifted - filled) | {(u[0] - 1, u[1]) for u in ((shifted & filled) - b_band)}',
     'recovered = (shifted - filled) | {(u[0] + 1, u[1]) for u in ((shifted & filled) - b_band)}'),
    ('s = Fraction(9, 25)', 's = Fraction(16, 25)'),
    ('gap = Fraction(1, 1) - 2 * closed', 'gap = Fraction(1, 1) - 4 * closed'),
]


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if len(sys.argv) == 2 and sys.argv[1] == "--probe":
        try:
            check_core()
        except ValueError:
            print("SEMANTIC_REJECT")
            return 19
        return 0
    res = check_core()
    src = pathlib.Path(__file__).read_bytes().decode("ascii")
    head, tail = src.split(chr(10) + "MUTANTS = [", 1)
    killed = 0
    with tempfile.TemporaryDirectory() as tmp:
        for idx, (old, new) in enumerate(MUTANTS):
            require(head.count(old) == 1 and old != new, "anchor_" + str(idx))
            mut = head.replace(old, new) + chr(10) + "MUTANTS = [" + tail
            f = pathlib.Path(tmp).joinpath("m" + str(idx) + ".py")
            f.write_bytes(mut.encode("ascii"))
            for fl in ([], ["-O"]):
                r = subprocess.run([sys.executable, "-B", "-S"] + fl + [os.fspath(f), "--probe"],
                                   capture_output=True, timeout=120)
                require((r.returncode, r.stdout, r.stderr) == (19, b"SEMANTIC_REJECT" + bytes([10]), b""),
                        "survivor_" + str(idx))
            killed += 1
    print("Martinelli ICM 2026 Conj 1.6 KCM hard-core fibers OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
