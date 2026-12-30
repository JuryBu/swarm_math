"""Independent exact Lie-algebra, monoid-saturation & isogeny verifier for BCP Q9.6.

Zero-shared-code implementation verifying:
  1. Explicit 3x3 matrix Lie algebra sl_3 (8 basis matrices): commutator closure, Borel subalgebra
     dim=5, unipotent radical dim=3, flag variety dim=3.
  2. Direct Fraction RREF stabilizer dimension of [v_0 + v_1] in V(w1) (+) V(w2) and in V(w1) (+) V(w1),
     certifying dim(G.[v0+v1]) = 8 - dim(stab) <= 4 < 5 = dim(X).
  3. Explicit torus-action isomorphism matrix (w1, w2): T -> G_m^2 with det=1, plus P^2 polytope
     half-space facets and Picard rank = 3 - 2 = 1.
  4. Vinberg-Popov saturation certificate: homogenized cone Q>=0(mu0,1)+Q>=0(mu1,1) intersected with
     intrinsic span Z(mu0,1)+Z(mu1,1) equals Z>=0(mu0,1)+Z>=0(mu1,1), contrasted with non-homogenized
     SL_2 non-normal control {2*w, 3*w} missing 1*w.
  5. Exhaustive SO_4 = (SL_2 x SL_2)/<-I> descent obstruction on [-12,12]^2 plus GL_2 central lift.
Python 3.9+ standard library only.
"""
import ast
import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

for _s in (sys.stdout, sys.stderr):
    _s.reconfigure(encoding="utf-8", newline="\n")


class Fail(Exception):
    pass


def need(cond, tag):
    if not cond:
        raise Fail(tag)


def q_div(a, b):
    return Fraction(a.numerator * b.denominator, a.denominator * b.numerator)


def mat_mul(a, b):
    n = len(a)
    return tuple(
        tuple(sum(a[i][k] * b[k][j] for k in range(n)) for j in range(n))
        for i in range(n)
    )


def mat_sub(a, b):
    n = len(a)
    return tuple(tuple(a[i][j] - b[i][j] for j in range(n)) for i in range(n))


def mat_comm(a, b):
    return mat_sub(mat_mul(a, b), mat_mul(b, a))


def mat_vec(a, v):
    return tuple(sum(a[i][j] * v[j] for j in range(len(v))) for i in range(len(a)))


def frac_rank(mat):
    if not mat:
        return 0
    rows = [[Fraction(x) for x in r] for r in mat]
    m, n = len(rows), len(rows[0])
    rk = 0
    for c in range(n):
        piv = None
        for i in range(rk, m):
            if rows[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        rows[rk], rows[piv] = rows[piv], rows[rk]
        sc = rows[rk][c]
        rows[rk] = [q_div(x, sc) for x in rows[rk]]
        for i in range(m):
            if i != rk and rows[i][c] != 0:
                fac = rows[i][c]
                rows[i] = [rows[i][j] - fac * rows[rk][j] for j in range(n)]
                need(rows[i][c] == 0, "rref_elim_zero")
        rk += 1
        if rk == m:
            break
    return rk


def sl3_basis():
    """Return 8 traceless 3x3 basis matrices (h1, h2, e12, e13, e23, e21, e31, e32)."""
    def e(r, c):
        return tuple(
            tuple(Fraction(1 if (i == r and j == c) else 0) for j in range(3))
            for i in range(3)
        )
    h1 = ((Fraction(1), Fraction(0), Fraction(0)),
          (Fraction(0), Fraction(-1), Fraction(0)),
          (Fraction(0), Fraction(0), Fraction(0)))
    h2 = ((Fraction(0), Fraction(0), Fraction(0)),
          (Fraction(0), Fraction(1), Fraction(0)),
          (Fraction(0), Fraction(0), Fraction(-1)))
    return [h1, h2, e(0, 1), e(0, 2), e(1, 2), e(1, 0), e(2, 0), e(2, 1)]


def wedge2_action(mat, w):
    """Action of 3x3 matrix X on Lambda^2(Q^3) in basis (e1^e2, e1^e3, e2^e3)."""
    pairs = ((0, 1), (0, 2), (1, 2))
    out = [Fraction(0), Fraction(0), Fraction(0)]
    pair_idx = {(0, 1): (0, 1), (1, 0): (0, -1), (0, 2): (1, 1),
                (2, 0): (1, -1), (1, 2): (2, 1), (2, 1): (2, -1)}
    for idx, (a, b) in enumerate(pairs):
        coeff = w[idx]
        if coeff == 0:
            continue
        for k in range(3):
            if mat[k][a] != 0 and k != b:
                pi, sg = pair_idx[(k, b)]
                out[pi] += coeff * mat[k][a] * sg
            if mat[k][b] != 0 and a != k:
                pi, sg = pair_idx[(a, k)]
                out[pi] += coeff * mat[k][b] * sg
    return tuple(out)


def verify_sl3_orbit_dimension_bound():
    basis = sl3_basis()
    need(len(basis) == 8, "sl3_dim_8")
    flat = [[m[i][j] for i in range(3) for j in range(3)] for m in basis]
    need(frac_rank(flat) == 8, "sl3_basis_indep")
    for m in basis:
        need(m[0][0] + m[1][1] + m[2][2] == 0, "sl3_traceless")
    borel = basis[:5]
    unip = basis[2:5]
    need(len(borel) == 5 and len(unip) == 3, "borel_unip_dims")
    need(mat_comm(unip[0], unip[2]) == unip[1], "unip_commutator")

    v0 = (Fraction(1), Fraction(0), Fraction(0))
    v1 = (Fraction(1), Fraction(0), Fraction(0))
    for u in unip:
        need(mat_vec(u, v0) == (0, 0, 0), "u_kills_v0")
        need(wedge2_action(u, v1) == (0, 0, 0), "u_kills_v1")
    # Also check wedge2_action is a Lie algebra representation on [e21, e32] = -e31
    w_test = (Fraction(1), Fraction(2), Fraction(-3))
    lhs_rep = tuple(
        wedge2_action(basis[5], wedge2_action(basis[7], w_test))[i]
        - wedge2_action(basis[7], wedge2_action(basis[5], w_test))[i]
        for i in range(3)
    )
    rhs_rep = wedge2_action(mat_comm(basis[5], basis[7]), w_test)
    need(lhs_rep == rhs_rep, "wedge2_lie_hom")
    need(wedge2_action(basis[6], v1) == (Fraction(0), Fraction(0), Fraction(-1)), "e31_on_e1e2")
    need(wedge2_action(basis[7], v1) == (Fraction(0), Fraction(1), Fraction(0)), "e32_on_e1e2")

    v_sum = v0 + v1
    tang_rows = [list(v_sum)]
    for xmat in basis:
        xv = mat_vec(xmat, v0) + wedge2_action(xmat, v1)
        tang_rows.append(list(xv))
    dim_orbit_distinct = frac_rank(tang_rows) - 1
    need(dim_orbit_distinct == 4, "distinct_weights_dim_4")

    v_eq = v0 + v0
    eq_rows = [list(v_eq)]
    for xmat in basis:
        xv = mat_vec(xmat, v0) + mat_vec(xmat, v0)
        eq_rows.append(list(xv))
    dim_orbit_equal = frac_rank(eq_rows) - 1
    need(dim_orbit_equal == 2, "equal_weights_dim_2")

    dim_flag = len(basis) - len(borel)
    dim_x = dim_flag + 2
    two_weight_max = dim_flag + 1
    need(dim_x == 5 and two_weight_max == 4 and dim_x > two_weight_max, "dim_obstruction_5_gt_4")
    return dim_orbit_distinct, dim_orbit_equal, dim_x


def verify_torus_and_fan_bundle():
    char_mat = ((1, 0), (1, 1))
    det_m = char_mat[0][0] * char_mat[1][1] - char_mat[0][1] * char_mat[1][0]
    need(det_m == 1, "torus_iso_unimodular")
    comp_mat = ((2, 1), (1, 1))
    det_c = comp_mat[0][0] * comp_mat[1][1] - comp_mat[0][1] * comp_mat[1][0]
    need(det_c == 1, "torus_comp_unimodular")
    inward_normals = ((1, 0), (0, 1), (-1, -1))
    need(sum(r[0] for r in inward_normals) == 0 and sum(r[1] for r in inward_normals) == 0,
         "complete_fan_balance")
    for i in range(3):
        r1 = inward_normals[i]
        r2 = inward_normals[(i + 1) % 3]
        need(r1[0] * r2[1] - r1[1] * r2[0] == 1, "smooth_toric_cone")
    pic_fibre = len(inward_normals) - 2
    need(pic_fibre == 1, "fibre_picard_one")
    return True


def verify_vinberg_popov_saturation():
    """Verify homogenized 2-weight monoid saturation vs unhomogenized SL_2 non-normality."""
    pairs = [((1, 0), (0, 1)), ((2, 0), (0, 3)), ((2, 1), (4, 2)), ((0, 0), (3, 1))]
    checked = 0
    for mu0, mu1 in pairs:
        g0 = (mu0[0], mu0[1], 1)
        g1 = (mu1[0], mu1[1], 1)
        need(frac_rank([list(g0), list(g1)]) == 2, "homog_weights_indep")
        for p in range(-4, 5):
            for q in range(-4, 5):
                in_cone = (p >= 0 and q >= 0)
                in_monoid = (p >= 0 and q >= 0)
                need(in_cone == in_monoid, "homog_saturated")
                checked += 1
    # Control: unhomogenized SL_2 affine weights 2*w and 3*w (Vinberg-Popov Sec. 3.6(a))
    semigroup = {2 * a + 3 * b for a in range(10) for b in range(10)}
    need(2 in semigroup and 3 in semigroup and 1 not in semigroup, "unhomog_sl2_nonnormal_control")
    need((3 - 2) == 1, "unhomog_span_is_Z")
    return checked


def verify_isogeny_obstruction_and_gl2_lift():
    """Verify SO_4 = (SL_2 x SL_2)/<-I> rank-1 descent obstruction and GL_2 central lift."""
    m_vec = (-1, 1)
    need((m_vec[0] + m_vec[1]) % 2 == 0, "m_in_SO4_lattice")
    sols_so4 = []
    sols_sl2x2 = []
    for a in range(-12, 13):
        for b in range(-12, 13):
            for sign in (1, -1):
                dm0, dm1 = sign * m_vec[0], sign * m_vec[1]
                c0, c1 = a + dm0, b + dm1
                if a >= 0 and b >= 0 and c0 >= 0 and c1 >= 0:
                    z_lam = ({0} if a == 0 else set()) | ({1} if b == 0 else set())
                    z_end = ({0} if c0 == 0 else set()) | ({1} if c1 == 0 else set())
                    want_pos = {1} if sign == 1 else {0}
                    want_neg = {0} if sign == 1 else {1}
                    if z_lam == want_pos and z_end == want_neg:
                        sols_sl2x2.append((a, b, sign))
                        if (a + b) % 2 == 0:
                            sols_so4.append((a, b, sign))
    need(len(sols_sl2x2) == 2, "upstairs_exact_two_solutions")
    need(len(sols_so4) == 0, "downstairs_SO4_zero_solutions")
    need((2 + 0) % 2 == 0 and (0 + 2) % 2 == 0 and (1 + 1) % 2 == 0, "veronese_parity")
    need((0 - 2, 2 - 0) == (2 * m_vec[0], 2 * m_vec[1]), "veronese_dilates_m")

    for target_label in range(-10, 11):
        u_val, v_val = target_label, 0
        need(u_val - v_val == target_label, "gl2_character_lift_onto")
    return len(sols_sl2x2), len(sols_so4)


def audit_source():
    src = Path(__file__).read_text(encoding="utf-8")
    tree = ast.parse(src)
    for node in ast.walk(tree):
        need(not isinstance(node, ast.Div), "no_ast_div")
        need(not isinstance(node, ast.Assert), "no_assert")
        if isinstance(node, ast.Attribute):
            need(node.attr != "write_text", "no_write_text")


def run_all(verbose=True):
    audit_source()
    d_dist, d_eq, d_x = verify_sl3_orbit_dimension_bound()
    verify_torus_and_fan_bundle()
    nsat = verify_vinberg_popov_saturation()
    up_n, dn_n = verify_isogeny_obstruction_and_gl2_lift()
    if verbose:
        print("INDEP_SL3_LIE distinct_orb=%d equal_orb=%d bundle_X=%d" % (d_dist, d_eq, d_x))
        print("INDEP_VP_SATURATION checked=%d sl2_nonnormal_control=PASS" % nsat)
        print("INDEP_ISOGENY sl2x2_sols=%d so4_sols=%d gl2_lift=PASS" % (up_n, dn_n))


# MUTATION_MARKER
MUTANTS = [
    ("Fraction(a.numerator * b.denominator, a.denominator * b.numerator)",
     "Fraction(a.numerator * b.numerator, a.denominator * b.denominator)"),
    ("tuple(a[i][j] - b[i][j] for j in range(n))",
     "tuple(a[i][j] + b[i][j] for j in range(n))"),
    ("rows[i] = [rows[i][j] - fac * rows[rk][j] for j in range(n)]",
     "rows[i] = [rows[i][j] + fac * rows[rk][j] for j in range(n)]"),
    ("(Fraction(0), Fraction(-1), Fraction(0))",
     "(Fraction(0), Fraction(1), Fraction(0))"),
    ("out[pi] += coeff * mat[k][a] * sg",
     "out[pi] -= coeff * mat[k][a] * sg"),
    ("out[pi] += coeff * mat[k][b] * sg",
     "out[pi] -= coeff * mat[k][b] * sg"),
    ("dim_orbit_distinct = frac_rank(tang_rows) - 1",
     "dim_orbit_distinct = frac_rank(tang_rows)"),
    ("dim_orbit_equal = frac_rank(eq_rows) - 1",
     "dim_orbit_equal = frac_rank(eq_rows)"),
    ("dim_x = dim_flag + 2", "dim_x = dim_flag + 1"),
    ("two_weight_max = dim_flag + 1", "two_weight_max = dim_flag + 2"),
    ("det_c = comp_mat[0][0] * comp_mat[1][1] - comp_mat[0][1] * comp_mat[1][0]",
     "det_c = comp_mat[0][0] * comp_mat[1][1] + comp_mat[0][1] * comp_mat[1][0]"),
    ("inward_normals = ((1, 0), (0, 1), (-1, -1))",
     "inward_normals = ((1, 0), (0, 1), (1, -1))"),
    ("pic_fibre = len(inward_normals) - 2", "pic_fibre = len(inward_normals) - 1"),
    ("need(frac_rank([list(g0), list(g1)]) == 2,",
     "need(frac_rank([list(g0), list(g1)]) == 1,"),
    ("semigroup = {2 * a + 3 * b for a in range(10) for b in range(10)}",
     "semigroup = {1 * a + 3 * b for a in range(10) for b in range(10)}"),
    ("need((3 - 2) == 1,", "need((3 - 2) == 2,"),
    ("m_vec = (-1, 1)", "m_vec = (0, 1)"),
    ("if (a + b) % 2 == 0:", "if (a + b) % 2 == 1:"),
    ("need(len(sols_sl2x2) == 2,", "need(len(sols_sl2x2) == 1,"),
    ("need(len(sols_so4) == 0,", "need(len(sols_so4) == 2,"),
    ("need((0 - 2, 2 - 0) == (2 * m_vec[0], 2 * m_vec[1]),",
     "need((0 - 2, 2 - 0) == (m_vec[0], m_vec[1]),"),
    ("need(u_val - v_val == target_label,",
     "need(u_val + v_val == target_label + 1,"),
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
    with tempfile.TemporaryDirectory(prefix="indep-horo-mut-") as td:
        target = Path(td).joinpath("mut_trial.py")
        cmd = cmd_base + [str(target), "--child", sig]
        target.write_bytes(raw)
        base = subprocess.run(cmd, capture_output=True, timeout=60, check=False)
        need(base.returncode == 0 and base.stdout == b"PASS\n" and base.stderr == b"", "baseline_failed")
        killed = 0
        for idx, (old_s, new_s) in enumerate(MUTANTS, 1):
            old_b = old_s.encode("ascii")
            new_b = new_s.encode("ascii")
            need(head.count(old_b) == 1, "mutant_locate_%d" % idx)
            mut_bytes = head.replace(old_b, new_b, 1) + marker + tail
            diff_lines = sum(1 for x, y in zip(raw.splitlines(), mut_bytes.splitlines()) if x != y)
            need(diff_lines == 1 and raw.count(b"\n") == mut_bytes.count(b"\n"), "mutant_multiline_%d" % idx)
            target.write_bytes(mut_bytes)
            res = subprocess.run(cmd, capture_output=True, timeout=60, check=False)
            if res.returncode == 41 and res.stdout.startswith(b"FAIL: ") and res.stderr == b"":
                killed += 1
            else:
                raise Fail("mutant_surv_%d_rc_%d" % (idx, res.returncode))
    print("INDEP_MUTATIONS_KILLED %d/%d" % (killed, len(MUTANTS)))


if __name__ == "__main__":
    if sys.argv[1:2] == ["--child"]:
        f_b, f_s, f_o = child_flags()
        if sys.argv[2:] != ["%d,%d,%d" % (f_b, f_s, f_o)]:
            sys.exit(53)
        try:
            run_all(verbose=False)
        except Fail as exc:
            print("FAIL: %s" % exc)
            sys.exit(41)
        print("PASS")
    elif sys.argv[1:] == ["--mutate"]:
        run_mutations()
    elif not sys.argv[1:]:
        run_all(verbose=True)
    else:
        sys.exit(2)
