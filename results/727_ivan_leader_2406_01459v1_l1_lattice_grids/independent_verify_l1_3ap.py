"""Independent zero-shared-code verifier for monochromatic affine Manhattan grids."""

import ast
import itertools
import math
import os
import subprocess
import sys
import tempfile
from fractions import Fraction

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def require(cond, msg):
    if not cond:
        raise ValueError(msg)


def gcd_two(a, b):
    return math.gcd(a, b)


def lcm_list(vals):
    acc = 1
    for v in vals:
        acc = (acc // gcd_two(acc, v)) * v
    return acc


def solve_vandermonde_gj(r, m):
    """Independent Gauss-Jordan solver over Q for sum_{i=1}^r c_i * i^(2j) = M^(-2j)."""
    mat = []
    for j in range(1, r + 1):
        row = [Fraction(i ** (2 * j), 1) for i in range(1, r + 1)]
        row.append(Fraction(1, m ** (2 * j)))
        mat.append(row)
    for col in range(r):
        piv = col
        while piv < r and mat[piv][col] == 0:
            piv += 1
        require(piv < r, "singular Vandermonde matrix")
        if piv != col:
            mat[col], mat[piv] = mat[piv], mat[col]
        scale = mat[col][col]
        mat[col] = [val * Fraction(1, 1) * scale ** (-1) for val in mat[col]]
        for row_idx in range(r):
            if row_idx != col and mat[row_idx][col] != 0:
                fac = mat[row_idx][col]
                mat[row_idx] = [mat[row_idx][c] - fac * mat[col][c] for c in range(r + 1)]
    return [mat[i][r] for i in range(r)]


def build_signed_marginal(r, m):
    coeffs = solve_vandermonde_gj(r, m)
    den = lcm_list([c.denominator for c in coeffs])
    poly = {1: den, -1: den, 0: -2 * den}
    for i, c in enumerate(coeffs, 1):
        k = int(c * den)
        poly[i * m] = poly.get(i * m, 0) - k
        poly[-i * m] = poly.get(-i * m, 0) - k
        poly[0] = poly.get(0, 0) + 2 * k
    return {e: v for e, v in poly.items() if v != 0}


def poly_div_y_minus_1_desc(poly):
    """Independent descending-degree synthetic division by (Y - 1)."""
    lo = min(poly)
    hi = max(poly)
    shifted = [poly.get(lo + idx, 0) for idx in range(hi - lo + 1)]
    deg = len(shifted) - 1
    quot = [0] * deg
    carry = 0
    for idx in range(deg, 0, -1):
        cur = shifted[idx] + carry
        quot[idx - 1] = cur
        carry = cur
    rem = shifted[0] + carry
    require(rem == 0, "nonzero remainder dividing by Y-1")
    return {lo + idx: val for idx, val in enumerate(quot) if val != 0}


def expand_bivariate_sparse(r, m, j_len):
    """Directly expand F(X,Y) * sum_{u=0}^{J-1} X^u into an exact sparse signed dictionary."""
    d_poly = build_signed_marginal(r, m)
    for p in range(2 * r + 1):
        mom = sum(val * (exp ** p) for exp, val in d_poly.items())
        require(mom == 0, "vanishing moment check failed")
    p_poly = dict(d_poly)
    for _ in range(2 * r + 1):
        p_poly = poly_div_y_minus_1_desc(p_poly)
    arr = {(0, v): val for v, val in p_poly.items()}
    for j in range(-r, r + 1):
        nxt = {}
        for (x, v), val in arr.items():
            nxt[(x, v + 1)] = nxt.get((x, v + 1), 0) + val
            nxt[(x + j, v)] = nxt.get((x + j, v), 0) - val
        arr = {k: val for k, val in nxt.items() if val != 0}
    conv = {}
    for (x, v), val in arr.items():
        for u in range(j_len):
            key = (x + u, v)
            conv[key] = conv.get(key, 0) + val
    return {k: val for k, val in conv.items() if val != 0}


def expand_bivariate_tables(r, m, j_len):
    """Materialize explicit row lists T_minus, T_plus from sparse signed array."""
    conv = expand_bivariate_sparse(r, m, j_len)
    t_minus = []
    t_plus = []
    for (x, v), val in sorted(conv.items()):
        if val < 0:
            t_minus.extend([(x, v)] * (-val))
        else:
            t_plus.extend([(x, v)] * val)
    return t_minus, t_plus


def verify_sparse_exact(conv, r):
    pos_rows = sum(val for val in conv.values() if val > 0)
    neg_rows = sum(-val for val in conv.values() if val < 0)
    require(pos_rows == neg_rows and pos_rows > 0, "sparse row count mismatch")
    for j in range(-r, r + 1):
        proj = {}
        for (x, v), val in conv.items():
            z = x + j * v
            proj[z] = proj.get(z, 0) + val
        require(all(v == 0 for v in proj.values()), "sparse projection nonzero")
    sq_diff = sum(val * v * v for (_, v), val in conv.items())
    require(sq_diff == 0, "sparse squared slope mismatch")
    cost_m = sum((-val) * abs(v) for (_, v), val in conv.items() if val < 0)
    cost_p = sum(val * abs(v) for (_, v), val in conv.items() if val > 0)
    return pos_rows, cost_m, cost_p


def verify_tables_exact(t_minus, t_plus, r):
    require(len(t_minus) == len(t_plus) and len(t_minus) > 0, "row count mismatch")
    for j in range(-r, r + 1):
        col_m = sorted(x + j * v for x, v in t_minus)
        col_p = sorted(x + j * v for x, v in t_plus)
        require(col_m == col_p, "sorted column multiset mismatch")
    cost_m = sum(abs(v) for _, v in t_minus)
    cost_p = sum(abs(v) for _, v in t_plus)
    sq_m = sum(v * v for _, v in t_minus)
    sq_p = sum(v * v for _, v in t_plus)
    require(sq_m == sq_p, "squared slope sum must match")
    return len(t_minus), cost_m, cost_p, sq_m


def build_tent_lists(m):
    t_minus = []
    t_plus = []
    for x in range(1 - m, m):
        w = m - abs(x)
        t_plus.extend([(x, -1)] * w)
        t_plus.extend([(x, 1)] * w)
        if x == 0:
            t_minus.extend([(0, 0)] * (2 * w - 2))
            t_minus.append((0, -m))
            t_minus.append((0, m))
        else:
            t_minus.extend([(x, 0)] * (2 * w))
    return t_minus, t_plus


def lcg_perm(length, seed):
    arr = list(range(length))
    state = seed
    for i in range(length - 1, 0, -1):
        state = (1103515245 * state + 12345) & 0x7FFFFFFF
        j = state % (i + 1)
        arr[i], arr[j] = arr[j], arr[i]
    return arr


def verify_end_to_end_switch():
    """Verify full Section 4 switching + Lemma 2 affine map Phi with non-trivial S_L permutations."""
    configs = [(1, 2, 3, 4), (1, 3, 2, 3)]
    for r, t, h_hj, m in configs:
        t_lo, t_hi = build_tent_lists(m)
        s_rows, a_cost, b_cost, _ = verify_tables_exact(t_lo, t_hi, r)
        require(a_cost == 2 * m and b_cost == 2 * m * m, "tent cost formula")
        r_copies = b_cost - a_cost
        require(b_cost > h_hj * a_cost, "ratio condition b > H*a")
        l_dim = h_hj * t * r_copies * s_rows
        h_rep = 2
        n_blocks = 3
        perms = [lcg_perm(l_dim, 1009 + 97 * idx + t * 13) for idx in range(h_rep)]
        const_blocks = [[(idx + pos) % 5 for pos in range(l_dim)] for idx in range(n_blocks - h_rep)]

        def apply_phi(vec):
            out = []
            for p_idx in range(h_rep):
                pm = perms[p_idx]
                out.extend(vec[pm[k]] for k in range(l_dim))
            for blk in const_blocks:
                out.extend(blk)
            return out

        def apply_linear_b(vec):
            out = []
            for p_idx in range(h_rep):
                pm = perms[p_idx]
                out.extend(vec[pm[k]] for k in range(l_dim))
            out.extend([0] * (l_dim * (n_blocks - h_rep)))
            return out

        for q in range(1, h_hj + 1):
            sq = (h_hj - q) * a_cost
            require(0 <= sq <= q * r_copies, "slot feasibility")
            orig_rows = []
            sw_rows = []
            for l_dir in range(t):
                chosen_count = 0
                for pos in range(h_hj):
                    is_var = pos < q
                    for _copy in range(r_copies):
                        use_hi = is_var and chosen_count < sq
                        if use_hi:
                            chosen_count += 1
                        tbl_sw = t_hi if use_hi else t_lo
                        for (x_val, v_val) in t_lo:
                            orig_rows.append((x_val, v_val if is_var else 0, l_dir))
                        for (x_val, v_val) in tbl_sw:
                            sw_rows.append((x_val, v_val if is_var else 0, l_dir))
                require(chosen_count == sq, "exact chosen count")
            require(len(orig_rows) == l_dim and len(sw_rows) == l_dim, "dimension match")
            z0 = [x_val for x_val, _, _ in sw_rows]
            v_gens = [
                [v_val if lab == l_dir else 0 for _, v_val, lab in sw_rows]
                for l_dir in range(t)
            ]
            x0 = apply_phi(z0)
            u_gens = [apply_linear_b(vg) for vg in v_gens]
            expected_d = h_rep * h_hj * r_copies * a_cost
            for ug in u_gens:
                require(sum(abs(c) for c in ug) == expected_d, "generator l1 norm")
            for coord in range(len(x0)):
                nz = sum(1 for ug in u_gens if ug[coord] != 0)
                require(nz <= 1, "disjoint supports violated")
            box_points = {}
            for lam in itertools.product(range(-r, r + 1), repeat=t):
                z_orig = [x_val + v_val * lam[lab] for x_val, v_val, lab in orig_rows]
                z_sw = [x_val + v_val * lam[lab] for x_val, v_val, lab in sw_rows]
                require(sorted(z_orig) == sorted(z_sw), "S_L orbit multiset mismatch")
                phi_sw = apply_phi(z_sw)
                aff_pt = [
                    x0[idx] + sum(lam[l_dir] * u_gens[l_dir][idx] for l_dir in range(t))
                    for idx in range(len(x0))
                ]
                require(phi_sw == aff_pt, "affine grid identity failed")
                box_points[lam] = aff_pt
            # Verify metric scaling ||F(lam)-F(mu)||_1 = d * ||lam-mu||_1 on sample pairs
            keys = sorted(box_points)
            for idx_a in range(len(keys)):
                la = keys[idx_a]
                pa = box_points[la]
                for idx_b in range(idx_a + 1, min(len(keys), idx_a + 3)):
                    lb = keys[idx_b]
                    pb = box_points[lb]
                    dist_out = sum(abs(a - b) for a, b in zip(pa, pb))
                    dist_in = sum(abs(a - b) for a, b in zip(la, lb))
                    require(dist_out == expected_d * dist_in, "scaled l1 isometry")


def verify_precedent_distinctions_and_obstructions():
    # A2 distinction: metric l1 3-point isometric copy of {0,1,2} in Z^2 that is NOT an AP
    p0, p1, p2 = (0, 0), (1, 0), (1, 1)
    d01 = sum(abs(a - b) for a, b in zip(p0, p1))
    d12 = sum(abs(a - b) for a, b in zip(p1, p2))
    d02 = sum(abs(a - b) for a, b in zip(p0, p2))
    require((d01, d12, d02) == (1, 1, 2), "metric midpoint distances")
    require((p0[0] + p2[0], p0[1] + p2[1]) != (2 * p1[0], 2 * p1[1]), "not affine midpoint")

    # E1 obstruction: parity 2-coloring in Z^3 avoids every odd l1 step d in {1,3,5,7}
    for d in (1, 3, 5, 7):
        vecs = [
            v for v in itertools.product(range(-d, d + 1), repeat=3)
            if sum(abs(c) for c in v) == d
        ]
        require(len(vecs) > 0, "nonempty odd step vectors")
        for v in vecs:
            for x in ((0, 0, 0), (1, 2, -1)):
                c0 = sum(x) % 2
                c1 = sum(a + b for a, b in zip(x, v)) % 2
                require(c0 != c1, "parity coloring must separate x and x+v")

    # Planar Z^2 obstruction for d=2, k=2 via c(a,b) = ((3a+b)//4) % 2
    for x0 in range(-3, 4):
        for y0 in range(-3, 4):
            for vx in range(-2, 3):
                for vy in range(-2, 3):
                    if abs(vx) + abs(vy) == 2:
                        cols = set()
                        for s in (-1, 0, 1):
                            cols.add(((3 * (x0 + s * vx) + (y0 + s * vy)) // 4) % 2)
                        require(len(cols) == 2, "Z^2 strip coloring must avoid d=2 3-AP")


def solve_nae_backtrack(num_v, triples):
    """Independent array-based NAE-3SAT backtracking solver (zero bitmask sharing)."""
    adj = [[] for _ in range(num_v)]
    for tidx, (a, b, c) in enumerate(triples):
        adj[a].append(tidx)
        adj[b].append(tidx)
        adj[c].append(tidx)
    color = [-1] * num_v
    if num_v == 0:
        return []
    color[0] = 0
    trail = [0]

    def propagate(start_idx):
        q_idx = start_idx
        while q_idx < len(trail):
            u = trail[q_idx]
            q_idx += 1
            for tidx in adj[u]:
                a, b, c = triples[tidx]
                ca, cb, cc = color[a], color[b], color[c]
                vals = (ca, cb, cc)
                if -1 not in vals:
                    if ca == cb == cc:
                        return False
                else:
                    assigned = [v for v in vals if v != -1]
                    if len(assigned) == 2 and assigned[0] == assigned[1]:
                        forced = 1 - assigned[0]
                        target = a if ca == -1 else (b if cb == -1 else c)
                        color[target] = forced
                        trail.append(target)
        return True

    def undo(mark):
        while len(trail) > mark:
            color[trail.pop()] = -1

    def search():
        best_v = -1
        best_deg = -1
        for v in range(num_v):
            if color[v] == -1:
                score = 0
                for tidx in adj[v]:
                    a, b, c = triples[tidx]
                    ca, cb, cc = color[a], color[b], color[c]
                    if (ca == 0 or cb == 0 or cc == 0) and (ca == 1 or cb == 1 or cc == 1):
                        continue
                    cnt = (ca != -1) + (cb != -1) + (cc != -1)
                    score += 5 if cnt == 1 else 1
                if score > best_deg:
                    best_deg = score
                    best_v = v
        if best_v == -1:
            return list(color)
        for val in (0, 1):
            mark = len(trail)
            color[best_v] = val
            trail.append(best_v)
            if propagate(mark):
                res = search()
                if res is not None:
                    return res
            undo(mark)
        return None

    if not propagate(0):
        return None
    return search()


def verify_z3_cube_threshold():
    for side, expected_n, expected_e, expect_sat in [(4, 32, 48, True), (5, 63, 177, False)]:
        pts = [p for p in itertools.product(range(side), repeat=3) if sum(p) % 2 == 0]
        idx = {p: i for i, p in enumerate(pts)}
        steps = [
            v for v in itertools.product(range(-2, 3), repeat=3)
            if sum(abs(c) for c in v) == 2 and v > (0, 0, 0)
        ]
        triples = []
        for x in pts:
            for v in steps:
                u = (x[0] - v[0], x[1] - v[1], x[2] - v[2])
                w = (x[0] + v[0], x[1] + v[1], x[2] + v[2])
                if u in idx and w in idx:
                    triples.append((idx[u], idx[x], idx[w]))
        require((len(pts), len(triples)) == (expected_n, expected_e), "Z^3 slice counts")
        sol = solve_nae_backtrack(len(pts), triples)
        require((sol is not None) == expect_sat, "Z^3 threshold decision")
        if expect_sat:
            for a, b, c in triples:
                require(len({sol[a], sol[b], sol[c]}) == 2, "invalid Z^3 coloring")


def run_all_checks():
    # 1. Exact explicit table verification matching referee check (r=2, M=4, J=16) + r=1, r=3
    t_m, t_p = expand_bivariate_tables(2, 4, 16)
    rows, c_m, c_p, _ = verify_tables_exact(t_m, t_p, 2)
    require((rows, c_m, c_p) == (36156, 21324, 44620), "r=2 M=4 J=16 referee benchmark")
    require(c_p > 2 * c_m, "strict ratio > 2 for r=2 M=4 J=16")

    t_m1, t_p1 = expand_bivariate_tables(1, 3, 8)
    r1, cm1, cp1, _ = verify_tables_exact(t_m1, t_p1, 1)
    require(r1 > 0 and 0 < cm1 < cp1, "r=1 M=3 J=8 explicit tables")

    conv3 = expand_bivariate_sparse(3, 5, 16)
    r3, cm3, cp3 = verify_sparse_exact(conv3, 3)
    require(r3 > 0 and 0 < cm3 < cp3, "r=3 M=5 J=16 sparse exact tables")

    # 2. Tent tables for m = 2..12
    for m in range(2, 13):
        tm, tp = build_tent_lists(m)
        rc, cm, cp, sq = verify_tables_exact(tm, tp, 1)
        require((rc, cm, cp, sq) == (2 * m * m, 2 * m, 2 * m * m, 2 * m * m), "tent exact specs")

    # 3. Full end-to-end switching + Lemma 2 Phi + scaled l1 isometry
    verify_end_to_end_switch()

    # 4. Precedent distinctions (A2 metric vs affine, E1 parity & planar obstructions)
    verify_precedent_distinctions_and_obstructions()

    # 5. Independent array-based NAE-3SAT check for Z^3 cube threshold (side 4 SAT, side 5 UNSAT)
    verify_z3_cube_threshold()

    print("PASS: independent GJ+descending-div explicit tables (r=2,M=4,J=16: 36156 rows, 21324 vs 44620).")
    print("PASS: r=1,2,3 explicit sorted-column multisets, equal l2 squares, and m=2..12 tent tables.")
    print("PASS: end-to-end Section 4 switch + Lemma 2 Phi orbit/affine/isometry + A2/E1 + Z^3 threshold.")


MUTANTS = [
    ("Fraction(i ** (2 * j), 1)", "Fraction(i ** j, 1)"),
    ("Fraction(1, m ** (2 * j))", "Fraction(1, m ** j)"),
    ("mat[row_idx][c] - fac * mat[col][c]", "mat[row_idx][c] + fac * mat[col][c]"),
    ("poly = {1: den, -1: den, 0: -2 * den}", "poly = {1: den, -1: den, 0: -den}"),
    ("poly[i * m] = poly.get(i * m, 0) - k", "poly[i * m] = poly.get(i * m, 0) + k"),
    ("poly[-i * m] = poly.get(-i * m, 0) - k", "poly[-i * m] = poly.get(-i * m, 0) + k"),
    ("poly[0] = poly.get(0, 0) + 2 * k", "poly[0] = poly.get(0, 0) + k"),
    ("cur = shifted[idx] + carry", "cur = shifted[idx] - carry"),
    ("rem = shifted[0] + carry", "rem = shifted[0] - carry"),
    ("for _ in range(2 * r + 1):", "for _ in range(2 * r):"),
    ("nxt[(x, v + 1)] = nxt.get((x, v + 1), 0) + val", "nxt[(x, v + 2)] = nxt.get((x, v + 2), 0) + val"),
    ("nxt[(x + j, v)] = nxt.get((x + j, v), 0) - val", "nxt[(x + j, v)] = nxt.get((x + j, v), 0) + val"),
    ("key = (x + u, v)", "key = (x + 2 * u, v)"),
    ("col_m = sorted(x + j * v for x, v in t_minus)", "col_m = sorted(x + (j + 1) * v for x, v in t_minus)"),
    ("sq_m = sum(v * v for _, v in t_minus)", "sq_m = sum(v * v for _, v in t_minus) + 1"),
    ("w = m - abs(x)", "w = m - abs(x) + 1"),
    ("t_minus.extend([(0, 0)] * (2 * w - 2))", "t_minus.extend([(0, 0)] * (2 * w - 1))"),
    ("t_minus.append((0, m))", "t_minus.append((0, m + 1))"),
    ("sq = (h_hj - q) * a_cost", "sq = (h_hj - q) * b_cost"),
    ("use_hi = is_var and chosen_count < sq", "use_hi = is_var and chosen_count <= sq"),
    ("expected_d = h_rep * h_hj * r_copies * a_cost", "expected_d = h_rep * h_hj * r_copies * b_cost"),
    ("dist_out == expected_d * dist_in", "dist_out == (expected_d + 1) * dist_in"),
    ("p0, p1, p2 = (0, 0), (1, 0), (1, 1)", "p0, p1, p2 = (0, 0), (1, 0), (2, 0)"),
    ("for d in (1, 3, 5, 7):", "for d in (1, 2, 3, 5):"),
    ("((3 * (x0 + s * vx) + (y0 + s * vy)) // 4) % 2", "((3 * (x0 + s * vx) + (y0 + s * vy)) // 8) % 2"),
    ("forced = 1 - assigned[0]", "forced = assigned[0]"),
    ("if sum(p) % 2 == 0]", "if sum(p) % 2 == 1]"),
    ("sum(abs(c) for c in v) == 2 and v > (0, 0, 0)", "sum(abs(c) for c in v) == 4 and v > (0, 0, 0)"),
]


def run_mutations():
    with open(__file__, "r", encoding="ascii") as fh:
        src = fh.read()
    body, tail = src.split("\nMUTANTS = [", 1)
    with tempfile.TemporaryDirectory() as tmp:
        for idx, (old, new) in enumerate(MUTANTS, 1):
            require(body.count(old) == 1 and old != new, "bad mutant anchor: " + old)
            mutated = body.replace(old, new) + "\nMUTANTS = [" + tail
            diff_lines = sum(1 for a, b in zip(src.splitlines(), mutated.splitlines()) if a != b)
            require(diff_lines == 1, "mutant touched multiple lines: " + old)
            ast.parse(mutated)
            out_path = os.path.join(tmp, "mut_%02d.py" % idx)
            with open(out_path, "wb") as out:
                out.write(mutated.encode("ascii"))
            proc = subprocess.run(
                [sys.executable, "-B", "-S", out_path, "--child"],
                capture_output=True,
                timeout=60,
            )
            require(proc.returncode != 0 and b"ValueError" in proc.stderr, "mutant survived: " + old)
            require(b"ValueError: source" not in proc.stderr, "nonsemantic kill: " + old)
    print("PASS: %d/%d independent single-line physical mutants killed." % (len(MUTANTS), len(MUTANTS)))


def main():
    with open(__file__, "rb") as fh:
        raw = fh.read()
    text = raw.decode("ascii")
    require(b"\r" not in raw and raw.endswith(b"\n") and not raw.startswith(b"#!"), "source format")
    require(max(len(line) for line in text.splitlines()) <= 115, "source width")
    for node in ast.walk(ast.parse(text)):
        require(type(node).__name__ not in {"Div", "Assert"}, "source syntax")
        if isinstance(node, ast.Constant):
            require(type(node.value).__name__ != "float", "source float")
    require(sys.argv[1:] in ([], ["--mutate"], ["--child"]), "unexpected cli args")
    run_all_checks()
    if sys.argv[1:] == ["--mutate"]:
        run_mutations()


if __name__ == "__main__":
    main()
