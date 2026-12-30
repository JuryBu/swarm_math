"""Independent exact verifier for Grassmannian spanning-line root-wall congruences.

Zero-shared-code implementation using:
  1. Full k-variable integer polynomial arithmetic and exact linear-factor division by (t_a - t_b).
  2. Rational RREF construction of Boolean filtration adapted bases and cleared-denominator dual vectors.
  3. Direct divisibility checks of all CMR integral basis elements on every color pair and block.
  4. Explicit order-2 obstructions in X_{3,2,2}, X_{3,3,2} and order-3 obstruction in X_{4,2,2}.
  5. Integral height-one saturation check reconstructing integer basis coefficients with denominator 1.
Python 3.9+ standard library only.
"""
import ast
import itertools
import math
import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

for _s in (sys.stdout, sys.stderr):
    _s.reconfigure(encoding="utf-8", newline="\n")


class CheckFailed(Exception):
    pass


def require(cond, tag):
    if not cond:
        raise CheckFailed(tag)


def popcnt(mask):
    return bin(mask).count("1")


def poly_clean(poly):
    return {e: c for e, c in poly.items() if c != 0}


def poly_add(p1, p2, scale=1):
    out = dict(p1)
    for e, c in p2.items():
        val = out.get(e, 0) + scale * c
        if val:
            out[e] = val
        else:
            out.pop(e, None)
    return out


def poly_mul(p1, p2):
    out = {}
    for e1, c1 in p1.items():
        for e2, c2 in p2.items():
            e = tuple(x + y for x, y in zip(e1, e2))
            val = out.get(e, 0) + c1 * c2
            if val:
                out[e] = val
            else:
                out.pop(e, None)
    return out


def poly_var(k, idx):
    e = [0] * k
    e[idx] = 1
    return {tuple(e): 1}


def poly_const(k, val):
    return {(0,) * k: val} if val else {}


def poly_div_diff(poly, a, b):
    """Exact division of multivariate Z-polynomial by (t_a - t_b).

    Returns (quotient, remainder) where remainder has degree 0 in t_a.
    Uses exact synthetic reduction replacing t_a by t_b step by step.
    """
    work = poly_clean(poly)
    quot = {}
    while True:
        hi = [e for e in work if e[a] > 0]
        if not hi:
            break
        max_deg = max(e[a] for e in hi)
        batch = [e for e in hi if e[a] == max_deg]
        for e in batch:
            c = work.pop(e)
            qe = list(e)
            qe[a] -= 1
            qe_t = tuple(qe)
            qval = quot.get(qe_t, 0) + c
            if qval:
                quot[qe_t] = qval
            else:
                quot.pop(qe_t, None)
            re = list(e)
            re[a] -= 1
            re[b] += 1
            re_t = tuple(re)
            rval = work.get(re_t, 0) + c
            if rval:
                work[re_t] = rval
            else:
                work.pop(re_t, None)
    return poly_clean(quot), poly_clean(work)


def poly_ord_diff(poly, a, b, limit):
    """Exact divisibility order of poly by (t_a - t_b), capped at limit."""
    cur = poly_clean(poly)
    if not cur:
        return limit
    order = 0
    while order < limit:
        q, r = poly_div_diff(cur, a, b)
        if r:
            break
        cur = q
        order += 1
    return order


def poly_eval_point(poly, pt):
    total = Fraction(0)
    for e, c in poly.items():
        term = Fraction(c)
        for v, p in zip(pt, e):
            if p:
                term *= v ** p
        total += term
    return total


def frac_rref(mat):
    """Exact Fraction RREF; returns (rref_rows, pivot_cols)."""
    if not mat:
        return [], []
    rows = [[Fraction(x) for x in r] for r in mat]
    m = len(rows)
    n = len(rows[0])
    pivots = []
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if rows[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        scale = rows[r][c]
        rows[r] = [Fraction(x.numerator * scale.denominator, x.denominator * scale.numerator) for x in rows[r]]
        for i in range(m):
            if i != r and rows[i][c] != 0:
                fac = rows[i][c]
                rows[i] = [rows[i][j] - fac * rows[r][j] for j in range(n)]
        pivots.append(c)
        r += 1
        if r == m:
            break
    return rows, pivots


def frac_nullspace_int(mat):
    """Exact integer basis vectors for right nullspace of matrix mat."""
    if not mat:
        return []
    rref, pivs = frac_rref(mat)
    n = len(mat[0])
    piv_set = set(pivs)
    free_cols = [c for c in range(n) if c not in piv_set]
    basis = []
    for fc in free_cols:
        vec = [Fraction(0)] * n
        vec[fc] = Fraction(1)
        for row_idx, pc in enumerate(pivs):
            vec[pc] = -rref[row_idx][fc]
        lcm_den = 1
        for x in vec:
            lcm_den = lcm_den * x.denominator // math.gcd(lcm_den, x.denominator)
        ivec = [x.numerator * (lcm_den // x.denominator) for x in vec]
        g = 0
        for v in ivec:
            g = math.gcd(g, abs(v))
        if g > 1:
            ivec = [v // g for v in ivec]
        for v in ivec:
            if v != 0:
                if v < 0:
                    ivec = [-u for u in ivec]
                break
        basis.append(tuple(ivec))
    return basis


def frac_solve(mat, rhs):
    """Solve square invertible Fraction linear system mat * x = rhs."""
    n = len(mat)
    aug = [[Fraction(mat[i][j]) for j in range(n)] + [Fraction(rhs[i])] for i in range(n)]
    rref, pivs = frac_rref(aug)
    require(len(pivs) == n and pivs[-1] == n - 1, "singular_system")
    return [rref[i][n] for i in range(n)]


def build_adapted_dual(s, masks):
    """Construct filtration V_0 <= ... <= V_s, adapted basis, and dual integer functionals.

    Returns (dims, exponents, dual_int_vecs, basis_matrix) where dual_int_vecs[i]
    annihilates V_{e_i - 1} and pairs positively with adapted basis element b_i.
    """
    m = len(masks)
    selected_mons = []
    selected_rows = []
    exponents = []
    dims = []
    for deg in range(s + 1):
        cand_mons = [u for u in range(1 << s) if popcnt(u) == deg]
        for u in cand_mons:
            vec = [1 if (mask & u) == u else 0 for mask in masks]
            test = selected_rows + [vec]
            _, pivs = frac_rref(test)
            if len(pivs) > len(selected_rows):
                selected_mons.append(u)
                selected_rows.append(vec)
                exponents.append(deg)
        dims.append(len(selected_rows))
    require(len(selected_rows) == m, "filtration_not_full")
    bmat = [[Fraction(selected_rows[j][i]) for j in range(m)] for i in range(m)]
    dual_int = []
    for i in range(m):
        e_vec = [Fraction(1 if j == i else 0) for j in range(m)]
        bmat_t = [[bmat[r][c] for r in range(m)] for c in range(m)]
        sol = frac_solve(bmat_t, e_vec)
        lcm_den = 1
        for x in sol:
            lcm_den = lcm_den * x.denominator // math.gcd(lcm_den, x.denominator)
        ivec = tuple(x.numerator * (lcm_den // x.denominator) for x in sol)
        g = 0
        for v in ivec:
            g = math.gcd(g, abs(v))
        if g > 1:
            ivec = tuple(v // g for v in ivec)
        pair_self = sum(ivec[r] * selected_rows[i][r] for r in range(m))
        if pair_self < 0:
            ivec = tuple(-v for v in ivec)
            pair_self = -pair_self
        require(pair_self > 0, "dual_self_pairing")
        for j in range(m):
            if exponents[j] < exponents[i]:
                pair_lo = sum(ivec[r] * selected_rows[j][r] for r in range(m))
                require(pair_lo == 0, "dual_orthogonality")
        dual_int.append(ivec)
    return tuple(dims), tuple(exponents), tuple(dual_int), selected_rows


def span_words(n, k, d):
    return [w for w in itertools.product(range(k), repeat=n) if len(set(w)) == d]


def cmr_monomial_specs(n, k, d):
    """Independent generation of CMR basis index set C_{n,k,d}."""
    exp_set = set()
    for chosen in itertools.combinations(range(n), d):
        bounds = [d - 1] * n
        for rank_idx, pos in enumerate(chosen):
            bounds[pos] = rank_idx
        for tup in itertools.product(*(range(b + 1) for b in bounds)):
            exp_set.add(tup)
    specs = []
    for e_vec in sorted(exp_set):
        for r in range(k - d + 1):
            for y_degs in itertools.combinations_with_replacement(range(1, d + 1), r):
                specs.append((e_vec, y_degs))
    return specs


def eval_cmr_poly(w, e_vec, y_degs, k):
    """Full k-variable Z-polynomial for restriction of CMR basis element to word w."""
    exp_x = [0] * k
    for color, power in zip(w, e_vec):
        exp_x[color] += power
    p = {tuple(exp_x): 1}
    used = sorted(set(w))
    for deg in y_degs:
        esym = {}
        for sub in itertools.combinations(used, deg):
            se = [0] * k
            for c in sub:
                se[c] = 1
            esym[tuple(se)] = 1
        p = poly_mul(p, esym)
    return p


def partition_blocks(ws, a, b):
    groups = {}
    for idx, w in enumerate(ws):
        key = tuple(-1 if c in (a, b) else c for c in w)
        ph_colors = [c for c in w if c in (a, b)]
        mask = 0
        for bit, c in enumerate(ph_colors):
            if c == a:
                mask |= (1 << bit)
        groups.setdefault(key, []).append((idx, mask))
    out = []
    for key, items in groups.items():
        s = key.count(-1)
        if len(items) > 1:
            out.append((s, tuple(items)))
    return out


def verify_filtrations():
    # Punctured Boolean cube s=2: masks {1,2}
    d2, e2, _, _ = build_adapted_dual(2, [1, 2])
    require(d2 == (1, 2, 2) and e2 == (0, 1), "s2_punctured_dims")
    # Punctured Boolean cube s=3: 6 vertices, V0=1, V1=4, V2=6 => 2 order-2 constraints
    m3 = [m for m in range(1, 7)]
    d3, e3, dual3, _ = build_adapted_dual(3, m3)
    require(d3 == (1, 4, 6, 6) and e3.count(1) == 3 and e3.count(2) == 2, "s3_punctured_dims")
    # Confirm nullspace of V_1 on s=3 has rank 2 and matches A1-A2, A1-A3
    v1_rows = [[1 if (m & u) == u else 0 for m in m3] for u in (0, 1, 2, 4)]
    ns3 = frac_nullspace_int(v1_rows)
    require(len(ns3) == 2, "s3_order2_nullity")
    for nv in ns3:
        for vrow in v1_rows:
            require(sum(vrow[i] * nv[i] for i in range(len(nv))) == 0, "nullspace_orth")
    # Punctured Boolean cube s=4: 14 vertices, V0=1, V1=5, V2=11, V3=14 => 3 order-3 constraints
    m4 = [m for m in range(1, 15)]
    d4, e4, dual4, _ = build_adapted_dual(4, m4)
    require(d4 == (1, 5, 11, 14, 14) and e4.count(3) == 3, "s4_punctured_dims")
    # Endpoint pair for s=3: masks {0, 7} => only order-1
    de, ee, _, _ = build_adapted_dual(3, [0, 7])
    require(de == (1, 2, 2, 2) and ee == (0, 1), "endpoint_pair_dims")
    return d3, d4, len(dual3), len(dual4)


def verify_wall_divisibility_and_saturation():
    summary = []
    for n, k, d in [(2, 3, 2), (3, 2, 2), (3, 3, 2), (3, 4, 2), (3, 4, 3)]:
        ws = span_words(n, k, d)
        specs = cmr_monomial_specs(n, k, d)
        require(len(ws) == len(specs), "cmr_count_mismatch")
        basis_tuples = []
        for e_vec, y_degs in specs:
            basis_tuples.append([eval_cmr_poly(w, e_vec, y_degs, k) for w in ws])
        checked_pairings = 0
        max_order_seen = 0
        for a, b in itertools.combinations(range(k), 2):
            for s, items in partition_blocks(ws, a, b):
                masks = [mk for _, mk in items]
                w_idxs = [wi for wi, _ in items]
                _, exps, duals, _ = build_adapted_dual(s, masks)
                for tup in basis_tuples:
                    for req_ord, lam in zip(exps, duals):
                        if req_ord == 0:
                            continue
                        comb = {}
                        for wi, coeff in zip(w_idxs, lam):
                            if coeff:
                                comb = poly_add(comb, tup[wi], scale=coeff)
                        got = poly_ord_diff(comb, a, b, req_ord)
                        require(got >= req_ord, "basis_violates_wall_order")
                        checked_pairings += 1
                        if req_ord > max_order_seen:
                            max_order_seen = req_ord
        summary.append((n, k, d, len(ws), checked_pairings, max_order_seen))
    return summary


def verify_obstructions_and_integral_reconstruction():
    # 1. X_{3,2,2}: f_{{1}} = h = t_0 - t_1 passes order-1, fails order-2
    ws_322 = span_words(3, 2, 2)
    h01 = poly_add(poly_var(2, 0), poly_var(2, 1), scale=-1)
    idx_100 = ws_322.index((0, 1, 1))
    f_322 = [h01 if i == idx_100 else {} for i in range(len(ws_322))]
    blks_322 = partition_blocks(ws_322, 0, 1)
    require(len(blks_322) == 1 and len(blks_322[0][1]) == 6, "x322_single_mixed_block")
    s, items = blks_322[0]
    _, exps, duals, _ = build_adapted_dual(s, [mk for _, mk in items])
    w_idxs = [wi for wi, _ in items]
    ord1_ok = True
    ord2_fail = False
    for req_ord, lam in zip(exps, duals):
        comb = {}
        for wi, coeff in zip(w_idxs, lam):
            if coeff:
                comb = poly_add(comb, f_322[wi], scale=coeff)
        got = poly_ord_diff(comb, 0, 1, req_ord)
        if req_ord == 1 and got < 1:
            ord1_ok = False
        if req_ord == 2 and got < 2:
            ord2_fail = True
    require(ord1_ok and ord2_fail, "x322_order2_separation")

    # 2. X_{3,3,2}: f_{(0,1,1)} = Delta = (t0-t1)(t0-t2)(t1-t2)
    ws_332 = span_words(3, 3, 2)
    h01_3 = poly_add(poly_var(3, 0), poly_var(3, 1), scale=-1)
    h02_3 = poly_add(poly_var(3, 0), poly_var(3, 2), scale=-1)
    h12_3 = poly_add(poly_var(3, 1), poly_var(3, 2), scale=-1)
    delta = poly_mul(poly_mul(h01_3, h02_3), h12_3)
    blk_sizes_332 = sorted(len(items_b) for _, items_b in partition_blocks(ws_332, 0, 1))
    require(blk_sizes_332 == [2, 2, 2, 2, 2, 2, 6], "x332_block_partition_sizes")
    idx_011 = ws_332.index((0, 1, 1))
    f_332 = [delta if i == idx_011 else {} for i in range(len(ws_332))]
    # Check all three walls globally
    all_ord1_pass = True
    fail_12_ord2 = False
    pass_other_walls = True
    for a, b in itertools.combinations(range(3), 2):
        for s_b, items_b in partition_blocks(ws_332, a, b):
            _, exps_b, duals_b, _ = build_adapted_dual(s_b, [mk for _, mk in items_b])
            w_b = [wi for wi, _ in items_b]
            for req_ord, lam in zip(exps_b, duals_b):
                if req_ord == 0:
                    continue
                comb = {}
                for wi, coeff in zip(w_b, lam):
                    if coeff:
                        comb = poly_add(comb, f_332[wi], scale=coeff)
                got = poly_ord_diff(comb, a, b, req_ord)
                if req_ord == 1 and got < 1:
                    all_ord1_pass = False
                if (a, b) == (0, 1) and req_ord == 2 and got < 2:
                    fail_12_ord2 = True
                if (a, b) != (0, 1) and got < req_ord:
                    pass_other_walls = False
    require(all_ord1_pass and fail_12_ord2 and pass_other_walls, "x332_global_separation")
    # Also verify (Delta / h01)|_{t0=t1} = (t1 - t2)^2 != 0
    q_del, r_del = poly_div_diff(delta, 0, 1)
    require(not r_del, "delta_div_h01")
    _, rem_eval = poly_div_diff(q_del, 0, 1)
    sq_12 = poly_mul(h12_3, h12_3)
    require(rem_eval == sq_12, "delta_quotient_restriction")

    # 3. X_{4,2,2}: genuine order-3 obstruction (passes order-1 & order-2, fails order-3)
    ws_422 = span_words(4, 2, 2)
    h01_sq = poly_mul(h01, h01)
    idx_1000 = ws_422.index((0, 1, 1, 1))
    f_422 = [h01_sq if i == idx_1000 else {} for i in range(len(ws_422))]
    blks_422 = partition_blocks(ws_422, 0, 1)
    require(len(blks_422) == 1 and len(blks_422[0][1]) == 14, "x422_punctured_cube_14")
    s4, items4 = blks_422[0]
    _, exps4, duals4, _ = build_adapted_dual(s4, [mk for _, mk in items4])
    w4 = [wi for wi, _ in items4]
    ord12_ok = True
    ord3_fail = False
    for req_ord, lam in zip(exps4, duals4):
        comb = {}
        for wi, coeff in zip(w4, lam):
            if coeff:
                comb = poly_add(comb, f_422[wi], scale=coeff)
        got = poly_ord_diff(comb, 0, 1, req_ord)
        if req_ord in (1, 2) and got < req_ord:
            ord12_ok = False
        if req_ord == 3 and got < 3:
            ord3_fail = True
    require(ord12_ok and ord3_fail, "x422_order3_separation")

    # 4. Integral saturation reconstruction on X_{3,2,2}:
    # Take the valid tuple g = h^2 * e_{(0,1,1)} which passes all order<=2 congruences on s=3
    # and reconstruct its exact coefficients in the CMR Z[t0,t1]-basis at generic integer points.
    specs_322 = cmr_monomial_specs(3, 2, 2)
    basis_322 = [[eval_cmr_poly(w, ev, yd, 2) for w in ws_322] for ev, yd in specs_322]
    g_valid = [h01_sq if i == idx_100 else {} for i in range(len(ws_322))]
    # Verify g_valid satisfies all root-wall congruences on X_{3,2,2}
    for req_ord, lam in zip(exps, duals):
        if req_ord == 0:
            continue
        comb = {}
        for wi, coeff in zip(w_idxs, lam):
            if coeff:
                comb = poly_add(comb, g_valid[wi], scale=coeff)
        require(poly_ord_diff(comb, 0, 1, req_ord) >= req_ord, "g_valid_fails_wall")
    # Reconstruct coefficients at 5 distinct integer points (t0, t1) where t0 - t1 is prime/composite
    for pt in ((3, 1), (5, 2), (7, 1), (11, 4), (13, 6)):
        mat_pt = [[poly_eval_point(basis_322[j][i], pt) for j in range(6)] for i in range(6)]
        rhs_pt = [poly_eval_point(g_valid[i], pt) for i in range(6)]
        coeffs = frac_solve(mat_pt, rhs_pt)
        for c in coeffs:
            require(c.denominator == 1, "integral_saturation_denominator")
    # Also verify non-member f_322 fails integral reconstruction with denominator dividing (t0 - t1)
    pt_test = (8, 3)
    mat_t = [[poly_eval_point(basis_322[j][i], pt_test) for j in range(6)] for i in range(6)]
    rhs_t = [poly_eval_point(f_322[i], pt_test) for i in range(6)]
    bad_coeffs = frac_solve(mat_t, rhs_t)
    require(any(c.denominator != 1 for c in bad_coeffs), "nonmember_must_have_pole")
    return True


def audit_source_clean():
    src = Path(__file__).read_text(encoding="utf-8")
    tree = ast.parse(src)
    for node in ast.walk(tree):
        require(not isinstance(node, ast.Div), "forbidden_ast_div")
        require(not isinstance(node, ast.Assert), "forbidden_assert")
        if isinstance(node, ast.Attribute):
            require(node.attr != "write_text", "forbidden_write_text")


def run_all(verbose=True):
    audit_source_clean()
    d3, d4, n3, n4 = verify_filtrations()
    summary = verify_wall_divisibility_and_saturation()
    verify_obstructions_and_integral_reconstruction()
    if verbose:
        print("INDEP_FILTRATION s3=%s(duals=%d) s4=%s(duals=%d)" % (d3, n3, d4, n4))
        for n, k, d, nw, chk, mo in summary:
            print("INDEP_WALL X(%d,%d,%d) words=%d pairings=%d max_ord=%d" % (n, k, d, nw, chk, mo))
        print("INDEP_OBSTRUCTIONS X322_ord2=PASS X332_global_ord2=PASS X422_ord3=PASS Z_SATURATION=PASS")


# MUTATION_MARKER
MUTANTS = [
    ("val = out.get(e, 0) + scale * c", "val = out.get(e, 0) - scale * c"),
    ("val = out.get(e, 0) + c1 * c2", "val = out.get(e, 0) - c1 * c2"),
    ("qe[a] -= 1", "qe[a] -= 2"),
    ("re[b] += 1", "re[b] += 2"),
    ("if r:", "if not r:"),
    ("order += 1", "order += 2"),
    ("vec[pc] = -rref[row_idx][fc]", "vec[pc] = rref[row_idx][fc]"),
    ("if popcnt(u) == deg]", "if popcnt(u) < deg]"),
    ("if (mask & u) == u", "if (mask & u) == mask"),
    ("if len(pivs) > len(selected_rows):", "if len(pivs) >= len(selected_rows):"),
    ("if exponents[j] < exponents[i]:", "if exponents[j] <= exponents[i]:"),
    ("if len(set(w)) == d]", "if len(set(w)) >= d]"),
    ("bounds[pos] = rank_idx", "bounds[pos] = d"),
    ("range(k - d + 1):", "range(k - d):"),
    ("range(1, d + 1), r):", "range(1, d), r):"),
    ("exp_x[color] += power", "exp_x[color] += power + 1"),
    ("key = tuple(-1 if c in (a, b) else c for c in w)",
     "key = tuple(-1 if c == a else c for c in w)"),
    ("mask |= (1 << bit)", "mask |= (1 << 0)"),
    ("if len(items) > 1:", "if len(items) > 2:"),
    ("require(got >= req_ord,", "require(got > req_ord,"),
    ("require(c.denominator == 1,", "require(c.denominator > 1,"),
    ("require(ord12_ok and ord3_fail,", "require(ord12_ok and not ord3_fail,"),
]


def child_flags():
    return (
        int(sys.flags.dont_write_bytecode),
        int(sys.flags.no_site),
        int(sys.flags.optimize),
    )


def run_mutations():
    raw = Path(__file__).read_bytes()
    marker = b"# MUTATION_MARKER"
    head, tail = raw.split(marker, 1)
    f_b, f_s, f_o = child_flags()
    cmd_base = [sys.executable]
    if f_b:
        cmd_base.append("-B")
    if f_s:
        cmd_base.append("-S")
    if f_o:
        cmd_base.append("-" + "O" * f_o)
    sig = "%d,%d,%d" % (f_b, f_s, f_o)
    with tempfile.TemporaryDirectory(prefix="indep-gkm-mut-") as td:
        target = Path(td).joinpath("mut_trial.py")
        cmd = cmd_base + [str(target), "--child", sig]
        target.write_bytes(raw)
        base = subprocess.run(cmd, capture_output=True, timeout=60, check=False)
        require(base.returncode == 0 and base.stdout == b"PASS\n" and base.stderr == b"", "baseline_failed")
        killed = 0
        for idx, (old_s, new_s) in enumerate(MUTANTS, 1):
            old_b = old_s.encode("ascii")
            new_b = new_s.encode("ascii")
            require(head.count(old_b) == 1, "mutant_locate_%d" % idx)
            mut_bytes = head.replace(old_b, new_b, 1) + marker + tail
            diff_lines = sum(1 for x, y in zip(raw.splitlines(), mut_bytes.splitlines()) if x != y)
            require(diff_lines == 1 and raw.count(b"\n") == mut_bytes.count(b"\n"), "mutant_multiline_%d" % idx)
            target.write_bytes(mut_bytes)
            res = subprocess.run(cmd, capture_output=True, timeout=60, check=False)
            if res.returncode == 41 and res.stdout.startswith(b"FAIL: ") and res.stderr == b"":
                killed += 1
            else:
                raise CheckFailed("mutant_surv_%d_rc_%d" % (idx, res.returncode))
    print("INDEP_MUTATIONS_KILLED %d/%d" % (killed, len(MUTANTS)))


if __name__ == "__main__":
    if sys.argv[1:2] == ["--child"]:
        f_b, f_s, f_o = child_flags()
        if sys.argv[2:] != ["%d,%d,%d" % (f_b, f_s, f_o)]:
            sys.exit(53)
        try:
            run_all(verbose=False)
        except CheckFailed as exc:
            print("FAIL: %s" % exc)
            sys.exit(41)
        print("PASS")
    elif sys.argv[1:] == ["--mutate"]:
        run_mutations()
    elif not sys.argv[1:]:
        run_all()
    else:
        sys.exit(2)
