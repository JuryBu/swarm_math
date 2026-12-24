"""Independent pure-integer verification for Simon Brezovnik and Janez Zerovnik
(arXiv:2612.39457v1): abelian homomorphism 1-perfect codes on multidimensional
tori (T(3,3,3,3), A_min(15), A_min(45)), exhaustive nonlinear rigidity on
C_5 x C_m, d=3 cyclotomic spectral blindspot modulo Phi_12, and exact Bareiss
protected spanning-tree counts matching 3^(5b-1) * 5b * F_(5b)^2.

Pure Python 3.9+ stdlib only, zero floats, zero slash characters, zero assert statements.
Runs identically under -B -S and -B -S -O with PYTHONUTF8=0.
"""
import os
import subprocess
import sys
import tempfile


def fail(msg):
    sys.stderr.write("FAIL: " + msg + chr(10))
    sys.exit(1)


def req_eq(a, b, tag):
    if a != b:
        fail(tag + " got=" + str(a) + " expected=" + str(b))


def req_true(cond, tag):
    if not cond:
        fail(tag)


def igcd(a, b):
    if a < 0:
        a = -a
    if b < 0:
        b = -b
    while b != 0:
        _, r = divmod(a, b)
        a = b
        b = r
    return a


def exact_det(mat):
    n = len(mat)
    if n == 0:
        return 1
    a = [list(row) for row in mat]
    sign = 1
    prev_pivot = 1
    for k in range(n - 1):
        if a[k][k] == 0:
            swap_row = -1
            for r in range(k + 1, n):
                if a[r][k] != 0:
                    swap_row = r
                    break
            if swap_row == -1:
                return 0
            a[k], a[swap_row] = a[swap_row], a[k]
            sign = -sign
        pivot = a[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                num = a[i][j] * pivot - a[i][k] * a[k][j]
                quot, rem = divmod(num, prev_pivot)
                req_eq(rem, 0, "bareiss_exact_div")
                a[i][j] = quot
        prev_pivot = pivot
    return sign * a[n - 1][n - 1]


def poly_mod_monic(poly, mod_poly):
    res = list(poly)
    mdeg = len(mod_poly) - 1
    req_eq(mod_poly[mdeg], 1, "monic_modulus")
    while len(res) >= len(mod_poly):
        coeff = res[-1]
        shift = len(res) - len(mod_poly)
        if coeff != 0:
            for idx in range(len(mod_poly)):
                res[shift + idx] = res[shift + idx] - coeff * mod_poly[idx]
        res.pop()
    return res


def lee_dist_vec(u, v, moduli):
    total = 0
    for idx in range(len(moduli)):
        m = moduli[idx]
        diff = (u[idx] - v[idx]) % m
        alt = m - diff
        if alt < diff:
            total = total + alt
        else:
            total = total + diff
    return total


def verify_4d_torus_z3sq():
    gens = [(1, 0), (0, 1), (1, 1), (1, 2)]
    req_eq(len(gens), 4, "z3sq_pair_count")
    covered_nonzero = set()
    for g in gens:
        cur = (0, 0)
        ord_g = 0
        for step in range(1, 10):
            cur = ((cur[0] + g[0]) % 3, (cur[1] + g[1]) % 3)
            if cur == (0, 0):
                ord_g = step
                break
        req_eq(ord_g, 3, "z3sq_gen_order")
        neg_g = ((-g[0]) % 3, (-g[1]) % 3)
        req_true(g != neg_g, "distinct_inverse")
        covered_nonzero.add(g)
        covered_nonzero.add(neg_g)
    req_eq(len(covered_nonzero), 8, "z3sq_nonzero_cover")

    moduli = (3, 3, 3, 3)
    verts = []
    for x0 in range(3):
        for x1 in range(3):
            for x2 in range(3):
                for x3 in range(3):
                    verts.append((x0, x1, x2, x3))
    req_eq(len(verts), 81, "t3333_verts")

    code = []
    for v in verts:
        s0 = 0
        s1 = 0
        for idx in range(4):
            s0 = (s0 + v[idx] * gens[idx][0]) % 3
            s1 = (s1 + v[idx] * gens[idx][1]) % 3
        if s0 == 0 and s1 == 0:
            code.append(v)
    req_eq(len(code), 9, "t3333_code_size")

    min_d = 99
    for i in range(len(code)):
        for j in range(i + 1, len(code)):
            d = lee_dist_vec(code[i], code[j], moduli)
            if d < min_d:
                min_d = d
    req_eq(min_d, 3, "t3333_min_lee_dist")

    code_set = set(code)
    for v in verts:
        cov = 0
        for c in code:
            if lee_dist_vec(v, c, moduli) <= 1:
                cov = cov + 1
        req_eq(cov, 1, "t3333_exact_cover")

    k_val = 3
    roman_weight = 0
    for v in verts:
        if v in code_set:
            roman_weight = roman_weight + k_val + 1
        else:
            has_heavy = False
            for axis in range(4):
                for step in (-1, 1):
                    nbr = list(v)
                    nbr[axis] = (nbr[axis] + step) % 3
                    if tuple(nbr) in code_set:
                        has_heavy = True
            req_true(has_heavy, "t3333_3roman")
    req_eq(roman_weight, 36, "t3333_3roman_weight")
    return roman_weight


def verify_abelian_min_moduli():
    ord_counts_15 = {}
    for a in range(3):
        for b in range(5):
            if a == 0 and b == 0:
                continue
            ca, cb = 0, 0
            ord_el = 0
            for step in range(1, 16):
                ca = (ca + a) % 3
                cb = (cb + b) % 5
                if ca == 0 and cb == 0:
                    ord_el = step
                    break
            ord_counts_15[ord_el] = ord_counts_15.get(ord_el, 0) + 1
    pair3_15, rem3_15 = divmod(ord_counts_15.get(3, 0), 2)
    pair5_15, rem5_15 = divmod(ord_counts_15.get(5, 0), 2)
    pair15_15, rem15_15 = divmod(ord_counts_15.get(15, 0), 2)
    req_true(rem3_15 == 0 and rem5_15 == 0 and rem15_15 == 0, "amin15_even")
    req_eq(pair3_15, 1, "amin15_ord3")
    req_true(pair5_15 == 2 and pair15_15 == 4, "amin15_ord5_15")

    ord_counts_45 = {}
    for a0 in range(3):
        for a1 in range(3):
            for b in range(5):
                if a0 == 0 and a1 == 0 and b == 0:
                    continue
                c0, c1, cb = 0, 0, 0
                ord_el = 0
                for step in range(1, 46):
                    c0 = (c0 + a0) % 3
                    c1 = (c1 + a1) % 3
                    cb = (cb + b) % 5
                    if c0 == 0 and c1 == 0 and cb == 0:
                        ord_el = step
                        break
                ord_counts_45[ord_el] = ord_counts_45.get(ord_el, 0) + 1
    pair3_45, _ = divmod(ord_counts_45.get(3, 0), 2)
    pair5_45, _ = divmod(ord_counts_45.get(5, 0), 2)
    pair15_45, _ = divmod(ord_counts_45.get(15, 0), 2)
    req_true(pair3_45 == 4 and pair5_45 == 2 and pair15_45 == 16, "amin45_spectrum")
    req_eq(ord_counts_45.get(45, 0), 0, "amin45_zero_45")
    return pair15_45


def count_pinned_1perfect_c5_cm(m):
    n_verts = 5 * m
    ball_masks = []
    conflict_masks = []
    ball_lists = []
    for idx in range(n_verts):
        x, y = divmod(idx, m)
        b_list = []
        b_mask = 0
        c_mask = 0
        for idx2 in range(n_verts):
            x2, y2 = divmod(idx2, m)
            d = lee_dist_vec((x, y), (x2, y2), (5, m))
            if d <= 1:
                b_mask = b_mask | (1 << idx2)
                b_list.append(idx2)
            if d <= 2:
                c_mask = c_mask | (1 << idx2)
        ball_masks.append(b_mask)
        conflict_masks.append(c_mask)
        ball_lists.append(b_list)
    full_mask = (1 << n_verts) - 1

    def solve(covered_mask, forbidden_mask):
        if covered_mask == full_mask:
            return 1
        rem = full_mask & (~covered_mask)
        best_u = -1
        best_cands = None
        for u in range(n_verts):
            if (rem >> u) & 1:
                cands = []
                for w in ball_lists[u]:
                    if ((forbidden_mask >> w) & 1) == 0:
                        if (ball_masks[w] & covered_mask) == 0:
                            cands.append(w)
                if len(cands) == 0:
                    return 0
                if best_cands is None or len(cands) < len(best_cands):
                    best_u = u
                    best_cands = cands
                    if len(best_cands) == 1:
                        break
        req_true(best_u >= 0, "valid_uncovered")
        total = 0
        for w in best_cands:
            total = total + solve(covered_mask | ball_masks[w], forbidden_mask | conflict_masks[w])
        return total

    return solve(ball_masks[0], conflict_masks[0])


def verify_2d_rigidity_and_cyclotomic_barrier():
    c5_count = count_pinned_1perfect_c5_cm(5)
    req_eq(c5_count, 2, "c5c5_pinned_count")
    incompat_sum = 0
    for m in (3, 4, 6, 7):
        incompat_sum = incompat_sum + count_pinned_1perfect_c5_cm(m)
    req_eq(incompat_sum, 0, "c5cm_incompat_zero")

    phi12 = [1, 0, -1, 0, 1]
    sphere_poly = [1, 0, 0, 2, 1, 0, 0, 0, 1, 2]
    rem = poly_mod_monic(sphere_poly, phi12)
    req_true(all(c == 0 for c in rem), "lee_sphere_vanish_phi12")
    req_eq(igcd(12, 7), 1, "coprime_12_7")
    return c5_count


def fib_number(n):
    a, b = 0, 1
    for _ in range(n):
        a, b = b, a + b
    return a


def compute_protected_trees_c5a_c5b(a, b, expected_mult):
    m1 = 5 * a
    m2 = 5 * b
    centers = []
    for x in range(m1):
        for y in range(m2):
            if (x + 2 * y) % 5 == 0:
                centers.append((x, y))
    n_stars = len(centers)
    req_eq(n_stars, 5 * a * b, "star_count")

    owner = {}
    star_edges = set()
    for cid in range(n_stars):
        cx, cy = centers[cid]
        owner[(cx, cy)] = cid
        nbrs = (
            ((cx + 1) % m1, cy),
            ((cx - 1) % m1, cy),
            (cx, (cy + 1) % m2),
            (cx, (cy - 1) % m2),
        )
        for nx, ny in nbrs:
            req_true((nx, ny) not in owner, "disjoint_stars")
            owner[(nx, ny)] = cid
            u = (cx, cy)
            v = (nx, ny)
            star_edges.add((u, v) if u < v else (v, u))
    req_eq(len(owner), m1 * m2, "stars_cover_torus")
    req_eq(len(star_edges), 4 * n_stars, "star_edge_count")

    torus_edges = set()
    for x in range(m1):
        for y in range(m2):
            u = (x, y)
            for v in (((x + 1) % m1, y), (x, (y + 1) % m2)):
                torus_edges.add((u, v) if u < v else (v, u))
    req_eq(len(torus_edges), 2 * m1 * m2, "torus_edge_count")

    quot_adj = [[0 for _ in range(n_stars)] for _ in range(n_stars)]
    for u, v in torus_edges:
        if (u, v) in star_edges:
            continue
        cu = owner[u]
        cv = owner[v]
        req_true(cu != cv, "cross_star_edge")
        quot_adj[cu][cv] = quot_adj[cu][cv] + 1
        quot_adj[cv][cu] = quot_adj[cv][cu] + 1

    for i in range(n_stars):
        simple_deg = 0
        for j in range(n_stars):
            if quot_adj[i][j] != 0:
                simple_deg = simple_deg + 1
                req_eq(quot_adj[i][j], expected_mult, "quot_mult_3")
        req_eq(simple_deg, 4, "quot_4_regular")

    lap_sub = [[0 for _ in range(n_stars - 1)] for _ in range(n_stars - 1)]
    for i in range(n_stars - 1):
        lap_sub[i][i] = sum(quot_adj[i])
        for j in range(n_stars - 1):
            if i != j:
                lap_sub[i][j] = -quot_adj[i][j]
    return exact_det(lap_sub), star_edges


def verify_protected_spanning_trees():
    trees_11, star_edges_0 = compute_protected_trees_c5a_c5b(1, 1, 3)
    f5 = fib_number(5)
    formula_11 = (3 ** 4) * 5 * f5 * f5
    req_true(trees_11 == 10125 and formula_11 == 10125, "c5c5_trees_10125")

    trees_12, _ = compute_protected_trees_c5a_c5b(1, 2, 3)
    f10 = fib_number(10)
    formula_12 = (3 ** 9) * 10 * f10 * f10
    req_eq(trees_12, formula_12, "c5c10_formula_match")
    req_eq(trees_12, 595410750, "c5c10_exact_value")

    shifted_edges = set()
    for x in range(5):
        for y in range(5):
            if (x + 2 * y) % 5 == 1:
                u = (x, y)
                for v in (((x + 1) % 5, y), ((x - 1) % 5, y), (x, (y + 1) % 5), (x, (y - 1) % 5)):
                    shifted_edges.add((u, v) if u < v else (v, u))
    shared = len(star_edges_0.intersection(shifted_edges))
    req_true(shared == 5 and shared < len(star_edges_0), "strict_subset_witness")
    return trees_11, trees_12


def run_all_math_checks():
    rw = verify_4d_torus_z3sq()
    p15 = verify_abelian_min_moduli()
    c5 = verify_2d_rigidity_and_cyclotomic_barrier()
    t11, t12 = verify_protected_spanning_trees()
    return rw, p15, c5, t11, t12


MUTATIONS = (
    ("M01_bareiss_sign", "num = a[i][j] * pivot - a[i][k] * a[k][j]", "num = a[i][j] * pivot + a[i][k] * a[k][j]"),
    ("M02_lee_min", "if alt < diff:", "if alt > diff:"),
    ("M03_z3sq_gens", "gens = [(1, 0), (0, 1), (1, 1), (1, 2)]", "gens = [(1, 0), (0, 1), (1, 1), (1, 1)]"),
    ("M04_t3333_size", "req_eq(len(code), 9, 't3333_code_size')".replace("'", chr(34)), "req_eq(len(code), 8, 't3333_code_size')".replace("'", chr(34))),
    ("M05_t3333_dist", "req_eq(min_d, 3, 't3333_min_lee_dist')".replace("'", chr(34)), "req_eq(min_d, 4, 't3333_min_lee_dist')".replace("'", chr(34))),
    ("M06_t3333_roman", "req_eq(roman_weight, 36, 't3333_3roman_weight')".replace("'", chr(34)), "req_eq(roman_weight, 35, 't3333_3roman_weight')".replace("'", chr(34))),
    ("M07_amin15_ord3", "req_eq(pair3_15, 1, 'amin15_ord3')".replace("'", chr(34)), "req_eq(pair3_15, 2, 'amin15_ord3')".replace("'", chr(34))),
    ("M08_amin15_5_15", "req_true(pair5_15 == 2 and pair15_15 == 4, 'amin15_ord5_15')".replace("'", chr(34)), "req_true(pair5_15 == 2 and pair15_15 == 5, 'amin15_ord5_15')".replace("'", chr(34))),
    ("M09_amin45_spec", "req_true(pair3_45 == 4 and pair5_45 == 2 and pair15_45 == 16, 'amin45_spectrum')".replace("'", chr(34)), "req_true(pair3_45 == 4 and pair5_45 == 2 and pair15_45 == 15, 'amin45_spectrum')".replace("'", chr(34))),
    ("M10_amin45_no45", "req_eq(ord_counts_45.get(45, 0), 0, 'amin45_zero_45')".replace("'", chr(34)), "req_eq(ord_counts_45.get(45, 0), 1, 'amin45_zero_45')".replace("'", chr(34))),
    ("M11_c5c5_cnt", "req_eq(c5_count, 2, 'c5c5_pinned_count')".replace("'", chr(34)), "req_eq(c5_count, 3, 'c5c5_pinned_count')".replace("'", chr(34))),
    ("M12_c5cm_zero", "req_eq(incompat_sum, 0, 'c5cm_incompat_zero')".replace("'", chr(34)), "req_eq(incompat_sum, 1, 'c5cm_incompat_zero')".replace("'", chr(34))),
    ("M13_phi12_poly", "phi12 = [1, 0, -1, 0, 1]", "phi12 = [1, 0, 1, 0, 1]"),
    ("M14_sphere_poly", "sphere_poly = [1, 0, 0, 2, 1, 0, 0, 0, 1, 2]", "sphere_poly = [1, 0, 0, 2, 1, 0, 0, 0, 1, 1]"),
    ("M15_fib_step", "a, b = b, a + b", "a, b = b, a + 2 * b"),
    ("M16_quot_mult", "trees_11, star_edges_0 = compute_protected_trees_c5a_c5b(1, 1, 3)", "trees_11, star_edges_0 = compute_protected_trees_c5a_c5b(1, 1, 2)"),
    ("M17_c5c5_10125", "req_true(trees_11 == 10125 and formula_11 == 10125, 'c5c5_trees_10125')".replace("'", chr(34)), "req_true(trees_11 == 10124 and formula_11 == 10124, 'c5c5_trees_10125')".replace("'", chr(34))),
    ("M18_c5c10_form", "formula_12 = (3 ** 9) * 10 * f10 * f10", "formula_12 = (3 ** 8) * 10 * f10 * f10"),
    ("M19_c5c10_exact", "req_eq(trees_12, 595410750, 'c5c10_exact_value')".replace("'", chr(34)), "req_eq(trees_12, 595410751, 'c5c10_exact_value')".replace("'", chr(34))),
    ("M20_strict_sub", "req_true(shared == 5 and shared < len(star_edges_0), 'strict_subset_witness')".replace("'", chr(34)), "req_true(shared == 6 and shared < len(star_edges_0), 'strict_subset_witness')".replace("'", chr(34))),
)


def run_mutations():
    src = open(__file__, "r", encoding="utf-8").read()
    marker = "MUTATIONS = ("
    pos = src.find(marker)
    req_true(pos > 0, "mutation_marker_missing")
    head = src[:pos]
    tail = src[pos:]
    killed = 0
    env = dict(os.environ)
    env["PYTHONUTF8"] = "0"
    env.pop("PYTHONIOENCODING", None)
    with tempfile.TemporaryDirectory() as td:
        for name, old, new in MUTATIONS:
            req_eq(head.count(old), 1, "mut_anchor_unique_" + name)
            mut_src = head.replace(old, new, 1) + tail
            mp = os.path.join(td, name + ".py")
            with open(mp, "w", encoding="utf-8", newline=chr(10)) as f:
                f.write(mut_src)
            p = subprocess.run([sys.executable, "-B", "-S", mp, "--no-mutations"], capture_output=True, env=env, timeout=25)
            if p.returncode == 0:
                fail("mutation_survived_" + name)
            killed = killed + 1
    return killed


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    rw, p15, c5, t11, t12 = run_all_math_checks()
    if "--no-mutations" in sys.argv:
        return
    killed = run_mutations()
    req_eq(killed, len(MUTATIONS), "mutations_total")
    sys.stdout.write(
        "BREZOVNIK_2612_39457_TORUS_VERIFIED" + chr(10)
        + "T3333_3ROMAN=" + str(rw) + " AMIN45_ORD15_PAIRS=" + str(p15) + " C5C5_PINNED=" + str(c5) + " PHI12_BLINDSPOT=PASS" + chr(10)
        + "PROTECTED_TREES_B1=" + str(t11) + " PROTECTED_TREES_B2=" + str(t12) + " STRICT_SUBSET=PASS" + chr(10)
        + "PHYSICAL_MUTATIONS_KILLED=" + str(killed) + "_OF_" + str(len(MUTATIONS)) + chr(10)
    )


if __name__ == "__main__":
    main()
