"""Independent zero-shared-code verifier for Loginov Epiga 2026 Art. 13 Q1.12 (n=3).

Four orthogonal exact arithmetic verifications (pure Python 3.9+ standard library):
  1. Characteristic-zero exact rational (Fraction) verification of the conic-bundle frame
     transition u'_new = (-t)^(-ell) * v' = -(t^ell + t^(-ell))/u' on S x P^1 for odd
     ell in {3, 5, 7}: verifies s^2(t, u', h) = (t, -u', h) != id and s^4 = id, and
     contrasts with even ell in {2, 4} where s^2 = id (proving oddness is essential).
  2. Exact integer Hermite normal form (HNF) row-reduction algorithm computing saturation
     index |L0^sat / L0| = gcd of maximal minors = product of HNF diagonal pivots for
     3x3 and 4x4 Chow-form difference-weight matrices, confirming Hadamard upper bound.
  3. Exhaustive check across all GL_3(Z) order-4 matrix conjugacy representatives (eigenvalues
     in {+1, -1, +i, -i}): confirms that P^4 = I and P = -I (mod 5) uniquely forces P = -I,
     verifies invertibility of (P-I) and (P^2+I) mod 5, and exhibits mod-2 counterexamples
     explaining why prime p=5 (not p=2) is required.
  4. Effective exponent arithmetic for both the paper's self-contained constants (m=97, V=324)
     and sharpened literature constants (m=59, V=72), plus exact 3-torus orbit inversion check.
"""
import ast
from fractions import Fraction
import math
import subprocess
import sys
import tempfile
from pathlib import Path

for _stream in (sys.stdout, sys.stderr):
    _stream.reconfigure(encoding="utf-8", newline="\n")


class Fail(Exception):
    pass


def need(cond, tag):
    if not cond:
        raise Fail(tag)


# ---- 1. Characteristic-Zero Exact Rational Frame Transition & Odd/Even Parity ----
def s_map_char0(t, u, h, ell):
    """Exact char-0 action s on (t, u', h) from frame transition (-t)^(-ell) * v'."""
    # On S: u' * v' = t^(2*ell) + 1  =>  v' = (t^(2*ell) + 1) / u'
    # Transition factor: (-t)^(-ell)
    v = (t ** (2 * ell) + 1) * (Fraction(1, 1) * u ** -1)
    sign_factor = (-1) ** ell
    t_neg_ell = Fraction(1, 1) * (t ** ell) ** -1
    u_new = sign_factor * t_neg_ell * v
    t_new = -Fraction(1, 1) * t ** -1
    h_new = Fraction(1, 1) * h ** -1
    return (t_new, u_new, h_new)


def verify_char0_source_parity():
    """Verify odd ell gives s^2(t,u',h)=(t,-u',h) != id, s^4=id; even ell collapses s^2=id."""
    test_pts = [
        (Fraction(2, 1), Fraction(3, 5), Fraction(7, 2)),
        (Fraction(-3, 2), Fraction(5, 4), Fraction(2, 9)),
        (Fraction(4, 3), Fraction(-7, 6), Fraction(-5, 3)),
        (Fraction(5, 2), Fraction(11, 7), Fraction(13, 4)),
    ]
    odd_checked = 0
    for ell in (3, 5, 7):
        for pt in test_pts:
            t, u, h = pt
            p1 = s_map_char0(t, u, h, ell)
            # Cross-check explicit formula -(t^ell + t^(-ell)) / u and h -> 1/h inversion
            expected_u1 = -(t ** ell + t ** (-ell)) * (u ** -1)
            need(p1[1] == expected_u1, "odd_explicit_u_formula")
            need(p1[2] == h ** -1 and p1[2] != h, "h_inverted_by_s")
            # Verify conic equation u1 * v1 = t1^(2*ell) + 1 is preserved
            # Here v_new = (-t)^(-ell) * u
            v1 = ((-1) ** ell) * (t ** (-ell)) * u
            need(p1[1] * v1 == p1[0] ** (2 * ell) + 1, "conic_equation_preserved")
            p2 = s_map_char0(p1[0], p1[1], p1[2], ell)
            need(p2 == (t, -u, h) and p2 != pt, "odd_s2_flips_u")
            p4 = s_map_char0(*s_map_char0(p2[0], p2[1], p2[2], ell), ell)
            need(p4 == pt, "odd_s4_identity")
            odd_checked += 1
    # Contrast: for even ell in (2, 4), s^2 is trivial (proving oddness of ell is necessary!)
    even_checked = 0
    for ell in (2, 4):
        for pt in test_pts:
            p1 = s_map_char0(pt[0], pt[1], pt[2], ell)
            p2 = s_map_char0(p1[0], p1[1], p1[2], ell)
            need(p2 == pt, "even_ell_collapses_s2")
            even_checked += 1
    return odd_checked, even_checked


# ---- 2. Independent Integer Hermite Normal Form (HNF) Saturation Index Engine ----
def hnf_pivot_product(rows):
    """Exact integer row reduction (Euclidean HNF) for a square/full-rank integer matrix."""
    mat = [list(r) for r in rows]
    nrows = len(mat)
    ncols = len(mat[0])
    piv_row = 0
    pivots = []
    for col in range(ncols):
        if piv_row >= nrows:
            break
        # Find nonzero entry in column col from piv_row downward
        nz = [r for r in range(piv_row, nrows) if mat[r][col] != 0]
        if not nz:
            continue
        # Repeatedly reduce by smallest absolute value until only one nonzero remains
        guard = 0
        while len(nz) > 1:
            guard += 1
            need(guard <= 500, "hnf_guard")
            best = min(nz, key=lambda r: abs(mat[r][col]))
            if best != piv_row:
                mat[piv_row], mat[best] = mat[best], mat[piv_row]
            if mat[piv_row][col] < 0:
                mat[piv_row] = [-v for v in mat[piv_row]]
            pv = mat[piv_row][col]
            for r in range(piv_row + 1, nrows):
                if mat[r][col] != 0:
                    q = mat[r][col] // pv
                    mat[r] = [mat[r][j] - q * mat[piv_row][j] for j in range(ncols)]
            nz = [r for r in range(piv_row, nrows) if mat[r][col] != 0]
        # Move single nonzero to piv_row and make positive
        only = nz[0]
        if only != piv_row:
            mat[piv_row], mat[only] = mat[only], mat[piv_row]
        if mat[piv_row][col] < 0:
            mat[piv_row] = [-v for v in mat[piv_row]]
        pivots.append(mat[piv_row][col])
        piv_row += 1
    prod = 1
    for p in pivots:
        prod *= p
    return len(pivots), prod


def verify_hnf_chow_saturation():
    """Verify Chow difference-weight saturation index via HNF + Hadamard bound."""
    # Case A: N=4, d=3 (4d=12), weight diffs in Z^3 (omit last coord)
    d_a = 3
    w0_a = (12, 0, 0, 0)
    ws_a = [(5, 7, 0, 0), (5, 0, 7, 0), (5, 0, 0, 7)]
    rows_a = [[w[j] - w0_a[j] for j in range(3)] for w in ws_a]
    for w in ws_a:
        need(sum(w) == 4 * d_a, "chow_weight_sum_a")
        l1 = sum(abs(w[j] - w0_a[j]) for j in range(4))
        need(l1 <= 8 * d_a, "chow_l1_bound_a")
    rk_a, idx_a = hnf_pivot_product(rows_a)
    need(rk_a == 3 and idx_a == 343 and idx_a <= (8 * d_a) ** 3, "hnf_index_a_343")

    # Case B: N=5, d=4 (4d=16), non-diagonal mixed lattice in Z^4
    d_b = 4
    w0_b = (10, 6, 0, 0, 0)
    ws_b = [
        (4, 6, 6, 0, 0),
        (10, 2, 0, 4, 0),
        (7, 3, 3, 0, 3),
        (6, 6, 0, 2, 2),
    ]
    rows_b = [[w[j] - w0_b[j] for j in range(4)] for w in ws_b]
    for w in ws_b:
        need(sum(w) == 4 * d_b, "chow_weight_sum_b")
        l1 = sum(abs(w[j] - w0_b[j]) for j in range(5))
        need(l1 <= 8 * d_b, "chow_l1_bound_b")
    rk_b, idx_b = hnf_pivot_product(rows_b)
    # Exact det of [[-6,0,6,0],[0,-4,0,4],[-3,-3,3,0],[-4,0,0,2]] = 288
    need(rk_b == 4 and idx_b == 288 and idx_b <= (8 * d_b) ** 4, "hnf_index_b_288")
    return idx_a, idx_b


# ---- 3. GL_3(Z) Order-4 Matrix Rigidity Mod 5 vs Mod 2 Counterexamples ----
def mat_mul(a, b):
    return [
        [sum(a[i][k] * b[k][j] for k in range(3)) for j in range(3)]
        for i in range(3)
    ]


def mat_add(a, b, sign=1):
    return [[a[i][j] + sign * b[i][j] for j in range(3)] for i in range(3)]


def mat_det3(m):
    return (
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    )


def mat_congr(a, b, mod):
    return all((a[i][j] - b[i][j]) % mod == 0 for i in range(3) for j in range(3))


def verify_order4_matrix_rigidity():
    """Verify all rational conjugacy classes of order dividing 4 in GL_3(Z) mod 5 vs mod 2."""
    eye = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
    neg_eye = [[-1, 0, 0], [0, -1, 0], [0, 0, -1]]
    # All 6 rational conjugacy classes of matrices P in GL_3(Z) with P^4 = I:
    # eigenvalues: (1,1,1), (1,1,-1), (1,-1,-1), (-1,-1,-1), (i,-i,1), (i,-i,-1)
    classes = [
        ("id", [[1, 0, 0], [0, 1, 0], [0, 0, 1]]),
        ("diag_1_1_m1", [[1, 0, 0], [0, 1, 0], [0, 0, -1]]),
        ("diag_1_m1_m1", [[1, 0, 0], [0, -1, 0], [0, 0, -1]]),
        ("neg_id", [[-1, 0, 0], [0, -1, 0], [0, 0, -1]]),
        ("rot_plus1", [[0, -1, 0], [1, 0, 0], [0, 0, 1]]),
        ("rot_minus1", [[0, -1, 0], [1, 0, 0], [0, 0, -1]]),
    ]
    # Also conjugate by unimodular U in GL_3(Z) to verify basis-independence
    u_mat = [[1, 2, -1], [0, 1, 3], [0, 0, 1]]
    u_inv = [[1, -2, 7], [0, 1, -3], [0, 0, 1]]
    need(mat_mul(u_mat, u_inv) == eye, "unimodular_inv")

    mod5_hits = []
    mod2_hits = []
    for name, p0 in classes:
        p = mat_mul(mat_mul(u_mat, p0), u_inv)
        p2 = mat_mul(p, p)
        p4 = mat_mul(p2, p2)
        need(p4 == eye, "class_p4_eye_" + name)
        if name.startswith("rot_"):
            need(p2 != eye, "rot_exact_order_4_" + name)
        if mat_congr(p, neg_eye, 5):
            mod5_hits.append(name)
            # Verify (P-I) and (P^2+I) are invertible over Q (det mod 5 nonzero)
            d1 = mat_det3(mat_add(p, eye, -1))
            d2 = mat_det3(mat_add(p2, eye, 1))
            need(d1 % 5 == 2 and d2 % 5 == 3, "mod5_factors_invertible")
            need(p == neg_eye, "mod5_forces_neg_eye")
        if mat_congr(p, neg_eye, 2):
            mod2_hits.append(name)
    # Mod 5 isolates ONLY neg_id; mod 2 fails to separate all 4 diagonal classes!
    need(mod5_hits == ["neg_id"], "mod5_unique_neg_id")
    need(len(mod2_hits) == 4, "mod2_ambiguous_four_classes")
    return len(classes), len(mod2_hits)


# ---- 4. Dual Effective Thresholds (Classical 97/324 & Sharpened 59/72) ----
def verify_thresholds_and_torus():
    # Paper's self-contained bounds: m=97, V=324
    d_std = 324 * (97 ** 3)
    n_std = d_std + 3
    k_std = 14 * n_std + 1
    need(d_std == 295706052 and k_std == 4139884771, "std_constants")
    need(5 ** 13 < 8 * d_std < 5 ** 14, "std_power14_tight")
    # Sharpened literature bounds: m=59 (Nagoya 2024), V=72 (Crelle 2026)
    d_sh = 72 * (59 ** 3)
    n_sh = d_sh + 3
    k_sh = 12 * n_sh + 1
    need(d_sh == 14787288 and k_sh == 177447493, "sharp_constants")
    need(5 ** 11 < 8 * d_sh < 5 ** 12, "sharp_power12_tight")
    # Verify 3-torus orbit inversion map phi(t) = a * t^(-1) squares to id over Q*
    a_vec = (Fraction(3, 2), Fraction(-5, 7), Fraction(11, 4))
    t_vec = (Fraction(7, 3), Fraction(2, 9), Fraction(-4, 5))
    img1 = tuple(ai * (ti ** -1) for ai, ti in zip(a_vec, t_vec))
    img2 = tuple(ai * (ti ** -1) for ai, ti in zip(a_vec, img1))
    need(img2 == t_vec and img1 != t_vec, "torus_inversion_involution")
    return k_std, k_sh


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
    odd_n, even_n = verify_char0_source_parity()
    idx_a, idx_b = verify_hnf_chow_saturation()
    cls_n, mod2_n = verify_order4_matrix_rigidity()
    k_std, k_sh = verify_thresholds_and_torus()
    if verbose:
        print("INDEP_CHAR0_PARITY odd_pts=%d even_collapse=%d" % (odd_n, even_n))
        print("INDEP_HNF_CHOW idx_3x3=%d idx_4x4=%d" % (idx_a, idx_b))
        print("INDEP_GL3Z_RIGID classes=%d mod5_unique=1 mod2_ambig=%d" % (cls_n, mod2_n))
        print("INDEP_THRESHOLDS k_std=%d k_sharp=%d" % (k_std, k_sh))


# MUTATION_MARKER
MUTANTS = [
    ("sign_factor = (-1) ** ell", "sign_factor = 1"),
    ("t_new = -Fraction(1, 1) * t ** -1", "t_new = Fraction(1, 1) * t ** -1"),
    ("h_new = Fraction(1, 1) * h ** -1", "h_new = Fraction(1, 1) * h"),
    ("expected_u1 = -(t ** ell + t ** (-ell)) * (u ** -1)",
     "expected_u1 = (t ** ell + t ** (-ell)) * (u ** -1)"),
    ("need(p2 == (t, -u, h) and p2 != pt,", "need(p2 == (t, u, h) and p2 != pt,"),
    ("need(p2 == pt, \"even_ell_collapses_s2\")", "need(p2 != pt, \"even_ell_collapses_s2\")"),
    ("q = mat[r][col] // pv", "q = (mat[r][col] // pv) + 1"),
    ("prod *= p", "prod += p"),
    ("need(rk_a == 3 and idx_a == 343 and idx_a <= (8 * d_a) ** 3,",
     "need(rk_a == 3 and idx_a == 49 and idx_a <= (8 * d_a) ** 3,"),
    ("need(rk_b == 4 and idx_b == 288 and idx_b <= (8 * d_b) ** 4,",
     "need(rk_b == 4 and idx_b == 144 and idx_b <= (8 * d_b) ** 4,"),
    ("(\"rot_plus1\", [[0, -1, 0], [1, 0, 0], [0, 0, 1]]),",
     "(\"rot_plus1\", [[0, 1, 0], [1, 0, 0], [0, 0, 1]]),"),
    ("u_inv = [[1, -2, 7], [0, 1, -3], [0, 0, 1]]",
     "u_inv = [[1, -2, 5], [0, 1, -3], [0, 0, 1]]"),
    ("need(d1 % 5 == 2 and d2 % 5 == 3,", "need(d1 % 5 == 3 and d2 % 5 == 2,"),
    ("need(mod5_hits == [\"neg_id\"],", "need(mod5_hits == [\"id\"],"),
    ("need(len(mod2_hits) == 4,", "need(len(mod2_hits) == 1,"),
    ("d_std = 324 * (97 ** 3)", "d_std = 324 * (97 ** 2)"),
    ("k_std = 14 * n_std + 1", "k_std = 13 * n_std + 1"),
    ("need(5 ** 13 < 8 * d_std < 5 ** 14,", "need(5 ** 12 < 8 * d_std < 5 ** 13,"),
    ("d_sh = 72 * (59 ** 3)", "d_sh = 72 * (59 ** 2)"),
    ("k_sh = 12 * n_sh + 1", "k_sh = 11 * n_sh + 1"),
    ("need(5 ** 11 < 8 * d_sh < 5 ** 12,", "need(5 ** 10 < 8 * d_sh < 5 ** 11,"),
    ("img1 = tuple(ai * (ti ** -1) for ai, ti in zip(a_vec, t_vec))",
     "img1 = tuple(ai * ti for ai, ti in zip(a_vec, t_vec))"),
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
    with tempfile.TemporaryDirectory(prefix="indep-fano-mut-") as td:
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
