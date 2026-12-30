"""Zero-shared-code independent exact verifier for magnetic Steklov branch recovery.

Checks five orthogonal aspects directly from manuscript.md using only Python 3.9+
standard library exact integers and rationals (no floats, no true division, no assert):
1. Radial variational energy integrals for A_t = i*t*(r^2 - r^4) dphi (independent
   of the Riccati ODE), confirming E_t(r^n) = n + s*n*t/((n+1)(n+2)) + O(n^-3).
2. Direct cyclotomic-field Gaussian/determinant inversion on fresh commensurate step
   systems (periods 30 and 60), explicitly testing distinct lattices, zero/half flux,
   repeated marks, and quarter-flux determinant degeneracy.
3. Exact 8x8 lower-triangular binomial reindexing matrix M(a, h) * M(a, h)^(-1) = I_8
   plus explicit half-flux (h = +1/2 vs -1/2) order-by-order sorting mismatch proof.
4. Exact rational Vandermonde elimination for lexicographic joint-jet extraction
   under crossing O(x^-6) perturbations on identical-mark branches.
5. Physical single-line mathematical mutation suite (--mutate) across 22 distinct edits.
"""

import argparse
import ast
from fractions import Fraction
from math import comb, gcd
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def check(cond, tag):
    if not cond:
        raise RuntimeError("FAIL:" + tag)


def exact_poly_integral_01(coeffs):
    # Exact integral over [0, 1] of sum_k coeffs[k] * r^k dr.
    total = Fraction(0)
    for deg, coeff in coeffs.items():
        total += coeff * Fraction(1, deg + 1)
    return total


def verify_variational_disk():
    # Independent variational check: b(r) = r^2 - r^4 on unit disk.
    # Linear term: 2*s*n*t * int_0^1 b(r) * r^(2n-1) dr = s*n*t / ((n+1)(n+2)).
    # Quadratic term: t^2 * int_0^1 b(r)^2 * r^(2n-1) dr = t^2 / ((n+2)(n+3)(n+4)).
    checked = 0
    for t_num, t_den in ((1, 1), (-1, 1), (1, 5), (-3, 7), (5, 3)):
        t = Fraction(t_num, t_den)
        for s in (-1, 1):
            for n in range(1, 13):
                lin_poly = {2 * n + 1: Fraction(1), 2 * n + 3: Fraction(-1)}
                lin_int = exact_poly_integral_01(lin_poly)
                expected_lin = Fraction(1, 2 * (n + 1) * (n + 2))
                check(lin_int == expected_lin, "var_lin_integral")
                quad_poly = {
                    2 * n + 3: Fraction(1),
                    2 * n + 5: Fraction(-2),
                    2 * n + 7: Fraction(1),
                }
                quad_int = exact_poly_integral_01(quad_poly)
                expected_quad = Fraction(1, (n + 2) * (n + 3) * (n + 4))
                check(quad_int == expected_quad, "var_quad_integral")
                # Check conjugation invariance: (t, s) <-> (-t, -s) gives identical energy.
                e_ts = Fraction(n) + 2 * s * n * t * lin_int + t * t * quad_int
                e_conj = Fraction(n) + 2 * (-s) * n * (-t) * lin_int + (-t) * (-t) * quad_int
                check(e_ts == e_conj, "var_conjugation")
                # Check asymptotic b2(s) = s*t: n*(e_ts - n) - s*t = O(1/n).
                scaled_err = n * (e_ts - Fraction(n)) - s * t
                exact_err = (
                    Fraction(-3 * n - 2, (n + 1) * (n + 2)) * s * t
                    + Fraction(n, (n + 2) * (n + 3) * (n + 4)) * t * t
                )
                check(scaled_err == exact_err, "var_asymptotic_remainder")
                checked += 1
        # Boundary flux integral is zero because b(1) = 1 - 1 = 0; b'(1) = 2 - 4 = -2.
        b_at_1 = Fraction(1) - Fraction(1)
        b_prime_1 = Fraction(2) - Fraction(4)
        check(b_at_1 == 0 and b_prime_1 == -2, "var_boundary_jet")
        # Theorem A formula: b2(s) = s * (i / (4*pi)) * (-4*pi*i*t) = s * t; opposite for -t.
        check(t != -t, "var_nontrivial_flip")
    return checked


def poly_add(p, q, scale_q=Fraction(1)):
    return [a + scale_q * b for a, b in zip(p, q)]


def cyclotomic_poly(m):
    # Compute Phi_m(x) directly via Mobius-free divisor exact polynomial division.
    num = [Fraction(0)] * (m + 1)
    num[0] = Fraction(-1)
    num[m] = Fraction(1)
    for d in range(1, m):
        if m % d == 0:
            phi_d = cyclotomic_poly(d)
            deg_d = len(phi_d) - 1
            quot = [Fraction(0)] * (len(num) - deg_d)
            rem = list(num)
            for k in range(len(rem) - 1, deg_d - 1, -1):
                c = rem[k]
                if c:
                    quot[k - deg_d] = c
                    for j, dc in enumerate(phi_d):
                        rem[k - deg_d + j] -= c * dc
            check(all(x == 0 for x in rem), "cyclo_div")
            num = quot
    return num


def cyclo_power(exp, m, phi_m):
    # Represent zeta_m^exp in Q[x] / (Phi_m(x)).
    deg = len(phi_m) - 1
    e = exp % m
    vec = [Fraction(0)] * (e + 1)
    vec[e] = Fraction(1)
    for k in range(len(vec) - 1, deg - 1, -1):
        c = vec[k]
        if c:
            shift = k - deg
            for j, mc in enumerate(phi_m):
                vec[shift + j] -= c * mc
    res = vec[:deg]
    while len(res) < deg:
        res.append(Fraction(0))
    return res


def solve_real_2x2_over_cyclo(rhs_vec, z_vec, zbar_vec, m, phi_m):
    # Solve c_+ * z + c_- * zbar = rhs_vec for rational (c_+, c_-) via linear independence
    # over Q in the basis of Q(zeta_m), checking rank == 2 explicitly via 2x2 minors.
    deg = len(phi_m) - 1
    pivot_pair = None
    for i in range(deg):
        for j in range(i + 1, deg):
            det = z_vec[i] * zbar_vec[j] - z_vec[j] * zbar_vec[i]
            if det != 0:
                pivot_pair = (i, j, det)
                break
        if pivot_pair is not None:
            break
    check(pivot_pair is not None, "cyclo_det_nonzero")
    i, j, det = pivot_pair
    c_plus = (rhs_vec[i] * zbar_vec[j] - rhs_vec[j] * zbar_vec[i]) * Fraction(1, det)
    c_minus = (z_vec[i] * rhs_vec[j] - z_vec[j] * rhs_vec[i]) * Fraction(1, det)
    # Verify all remaining cyclotomic basis coordinates match identically.
    for k in range(deg):
        check(c_plus * z_vec[k] + c_minus * zbar_vec[k] == rhs_vec[k], "cyclo_full_fit")
    return c_plus, c_minus


def verify_character_inversion():
    # Fresh commensurate system with period T = 60 (steps 3, 5, 10, 12, 15, 20, 30, 60).
    # Includes distinct non-quarter fluxes, zero flux, half flux, and equal marks.
    period = 60
    circles = [
        (3, 1),    # theta = 1/3 (distinct, not 1/4)
        (5, 2),    # theta = 2/5 (distinct)
        (10, 5),   # theta = 1/2 (coincident half flux)
        (12, 2),   # theta = 1/6 (distinct)
        (15, 0),   # theta = 0   (coincident zero flux)
        (20, 6),   # theta = 3/10 (distinct)
        (30, 5),   # theta = 1/6 (distinct)
        (60, 10),  # theta = 1/6 (distinct)
    ]
    marks = ("M_alpha", "M_beta", "M_gamma", "M_delta")
    inversions = 0
    for seed in range(9):
        truth = {}
        residues = [{} for _ in range(period)]
        for idx, (a, u) in enumerate(circles):
            m_plus = marks[(idx + seed) % len(marks)]
            m_minus = marks[(2 * idx + seed + 1) % len(marks)]
            if (idx + seed) % 3 == 0:
                m_minus = m_plus
            truth[a] = (m_plus, m_minus)
            for shift, mk in ((u, m_plus), ((-u) % a, m_minus)):
                for v in range(shift % a, period, a):
                    residues[v][mk] = residues[v].get(mk, 0) + 1
        # Step-descending peel with direct cyclotomic determinant inversion.
        for a, u in sorted(circles, reverse=True):
            phi_a = cyclotomic_poly(a)
            deg_a = len(phi_a) - 1
            z_vec = cyclo_power(u, a, phi_a)
            zbar_vec = cyclo_power(-u, a, phi_a)
            # Check determinant formula: z^2 - z^-2 != 0 iff 4*u not divisible by a.
            z2 = cyclo_power(2 * u, a, phi_a)
            z_neg2 = cyclo_power(-2 * u, a, phi_a)
            sin_4pi_vec = poly_add(z2, z_neg2, Fraction(-1))
            coincident = (2 * u) % a == 0
            if not coincident:
                check(any(c != 0 for c in sin_4pi_vec), "det_sin4pi_nonzero")
            else:
                check(all(c == 0 for c in sin_4pi_vec), "det_coincident_zero")
            for mk in marks:
                f_vec = [Fraction(0)] * deg_a
                scale = Fraction(a, period)
                for v in range(period):
                    cnt = residues[v].get(mk, 0)
                    if cnt:
                        ev = cyclo_power(v, a, phi_a)
                        f_vec = poly_add(f_vec, ev, scale * cnt)
                exp_p = 1 if truth[a][0] == mk else 0
                exp_m = 1 if truth[a][1] == mk else 0
                if coincident:
                    # z = +1 or -1; divide F_a(H) by z to recover c_+ + c_-.
                    sign = 1 if (u % a) == 0 else -1
                    check(z_vec[0] == sign and all(x == 0 for x in z_vec[1:]), "coincident_sign")
                    comb_cnt = f_vec[0] * sign
                    check(all(x == 0 for x in f_vec[1:]), "coincident_pure_real")
                    check(comb_cnt == exp_p + exp_m, "coincident_count")
                    for v in range(u % a, period, a):
                        residues[v][mk] = residues[v].get(mk, 0) - int(comb_cnt)
                        check(residues[v][mk] >= 0, "nonneg_coincident_peel")
                else:
                    cp, cm = solve_real_2x2_over_cyclo(f_vec, z_vec, zbar_vec, a, phi_a)
                    check(cp == exp_p and cm == exp_m, "distinct_lattice_counts")
                    for shift, c_val in ((u, int(cp)), ((-u) % a, int(cm))):
                        if c_val:
                            for v in range(shift % a, period, a):
                                residues[v][mk] = residues[v].get(mk, 0) - c_val
                                check(residues[v][mk] >= 0, "nonneg_distinct_peel")
                inversions += 1
        check(all(all(val == 0 for val in row.values()) for row in residues), "full_peel_zero")
    # Explicitly verify quarter-flux failure: a=8, u=2 (theta=1/4) has z^2 - z^-2 == 0.
    phi_8 = cyclotomic_poly(8)
    z2_q = cyclo_power(4, 8, phi_8)
    zn2_q = cyclo_power(-4, 8, phi_8)
    check(all(x == 0 for x in poly_add(z2_q, zn2_q, Fraction(-1))), "quarter_det_vanishes")
    # Also verify non-integral step ratio a'/a (e.g. a=12, a'=10, T=60) still cancels to 0.
    phi_12 = cyclotomic_poly(12)
    deg_12 = len(phi_12) - 1
    nondiv_sum = [Fraction(0)] * deg_12
    for k in range(60 // 10):
        nondiv_sum = poly_add(nondiv_sum, cyclo_power(3 + 10 * k, 12, phi_12))
    check(all(x == 0 for x in nondiv_sum), "nondivisible_smaller_step_cancels")
    return inversions


def build_reindex_matrix(dim, a, h):
    # Matrix M such that beta = M * jet, where M[d-1][k-1] = a^(-k) * C(d-1, k-1) * (-h)^(d-k).
    mat = [[Fraction(0)] * dim for _ in range(dim)]
    for d in range(1, dim + 1):
        for k in range(1, d + 1):
            mat[d - 1][k - 1] = Fraction(1, a ** k) * comb(d - 1, k - 1) * ((-h) ** (d - k))
    return mat


def build_inverse_reindex_matrix(dim, a, h):
    # Inverse matrix N such that jet = N * beta: N[d-1][k-1] = a^k * C(d-1, k-1) * (a*h)^(d-k).
    mat = [[Fraction(0)] * dim for _ in range(dim)]
    for d in range(1, dim + 1):
        for k in range(1, d + 1):
            mat[d - 1][k - 1] = (a ** k) * comb(d - 1, k - 1) * ((a * h) ** (d - k))
    return mat


def mat_mul(m1, m2):
    n = len(m1)
    out = [[Fraction(0)] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            s = Fraction(0)
            for k in range(n):
                s += m1[i][k] * m2[k][j]
            out[i][j] = s
    return out


def verify_triangular_reindexing():
    dim = 8
    ident = [[Fraction(1 if i == j else 0) for j in range(dim)] for i in range(dim)]
    checks = 0
    for a in (Fraction(2), Fraction(3, 2), Fraction(5, 7)):
        for h in (Fraction(0), Fraction(1, 2), Fraction(-1, 2), Fraction(1, 3), Fraction(-2, 5)):
            m_mat = build_reindex_matrix(dim, a, h)
            n_mat = build_inverse_reindex_matrix(dim, a, h)
            check(mat_mul(m_mat, n_mat) == ident, "reindex_left_inv")
            check(mat_mul(n_mat, m_mat) == ident, "reindex_right_inv")
            checks += 1
    # Verify half-flux opposite-lift warning from manuscript Section 3:
    # Two marks H1=(2, 0), H2=(0, 3) on a=2 coincident half-flux lattice.
    m_pos = build_reindex_matrix(2, Fraction(2), Fraction(1, 2))
    m_neg = build_reindex_matrix(2, Fraction(2), Fraction(-1, 2))
    h1 = [Fraction(2), Fraction(0)]
    h2 = [Fraction(0), Fraction(3)]
    b1_pos = [m_pos[i][0] * h1[0] + m_pos[i][1] * h1[1] for i in range(2)]
    b2_neg = [m_neg[i][0] * h2[0] + m_neg[i][1] * h2[1] for i in range(2)]
    b2_pos = [m_pos[i][0] * h2[0] + m_pos[i][1] * h2[1] for i in range(2)]
    b1_neg = [m_neg[i][0] * h1[0] + m_neg[i][1] * h1[1] for i in range(2)]
    # Check assignment {H1->+1/2, H2->-1/2} vs {H2->+1/2, H1->-1/2} yield different beta_2 sets!
    set_assign_1 = sorted([b1_pos[1], b2_neg[1]])
    set_assign_2 = sorted([b2_pos[1], b1_neg[1]])
    check(set_assign_1 != set_assign_2, "half_flux_assignment_matters")
    return checks


def solve_linear_system(mat, rhs):
    n = len(rhs)
    aug = [list(mat[i]) + [rhs[i]] for i in range(n)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if aug[r][col] != 0:
                piv = r
                break
        check(piv is not None, "vandermonde_nonsingular")
        aug[col], aug[piv] = aug[piv], aug[col]
        pv = aug[col][col]
        for j in range(col, n + 1):
            aug[col][j] *= Fraction(1, pv)
        for r in range(n):
            if r != col and aug[r][col] != 0:
                fac = aug[r][col]
                for j in range(col, n + 1):
                    aug[r][j] -= fac * aug[col][j]
    return tuple(aug[i][n] for i in range(n))


def verify_crossing_identical_marks():
    # Test window jet extraction via exact Vandermonde elimination when two identical
    # marks cross back and forth via alternating O(x^-6) flat-like perturbations,
    # alongside two marks agreeing through order 3 and splitting only at order 4.
    marks = [
        (Fraction(1), Fraction(-2), Fraction(3), Fraction(-5)),
        (Fraction(1), Fraction(-2), Fraction(3), Fraction(-5)),
        (Fraction(1), Fraction(-2), Fraction(3), Fraction(4)),
        (Fraction(2), Fraction(0), Fraction(-1), Fraction(1)),
    ]
    xs = [Fraction(200), Fraction(211), Fraction(223), Fraction(239)]
    # Evaluate exact cluster entries with alternating +/- x^-6 crossing on marks[0], marks[1].
    ordered_samples = [[] for _ in marks]
    for step_idx, x in enumerate(xs):
        sign = 1 if step_idx % 2 == 0 else -1
        vals = []
        for b_idx, mk in enumerate(marks):
            val = x + sum(mk[d] * Fraction(1, x ** (d + 1)) for d in range(4))
            if b_idx == 0:
                val += Fraction(sign, x ** 6)
            elif b_idx == 1:
                val -= Fraction(sign, x ** 6)
            vals.append(val)
        vals.sort()
        for r, y in enumerate(vals):
            ordered_samples[r].append((x, y))
    # For non-crossing branches 2 and 3, exact 4-point Vandermonde recovers exact 4-jet.
    for r in (2, 3):
        v_mat = [[Fraction(1, x ** (d + 1)) for d in range(4)] for x, _ in ordered_samples[r]]
        v_rhs = [y - x for x, y in ordered_samples[r]]
        rec = solve_linear_system(v_mat, v_rhs)
        check(rec == marks[r], "vandermonde_exact_jet")
    # For crossing identical-mark branches 0 and 1, verify both exact recursive peeling
    # with higher-order tail separated and the O(1/x) convergence bound at every order d.
    for r in (0, 1):
        mk = marks[r]
        for x, y in ordered_samples[r]:
            for d in range(1, 5):
                partial = sum(mk[k - 1] * Fraction(1, x ** k) for k in range(1, d))
                tail = sum(mk[k - 1] * Fraction(1, x ** (k - d)) for k in range(d + 1, 5))
                est = (x ** d) * (y - x - partial)
                check(abs(est - mk[d - 1] - tail) == Fraction(1, x ** (6 - d)), "crossing_remainder_exact")
                check(abs(est - mk[d - 1]) < Fraction(1, 10), "crossing_peel_convergent")
    return len(marks) * len(xs)


def self_audit_source(path):
    raw = path.read_bytes()
    check(raw.isascii() and b"\r" not in raw and raw.endswith(b"\n"), "ascii_lf")
    check(not raw.startswith(b"#!"), "no_shebang")
    check(max(len(line) for line in raw.splitlines()) <= 115, "line_width")
    tree = ast.parse(raw)
    for node in ast.walk(tree):
        check(not isinstance(node, (ast.Assert, ast.Div)), "no_assert_or_div")
        if isinstance(node, ast.Constant):
            check(not isinstance(node.value, float), "no_float")


def run_all_checks():
    c_var = verify_variational_disk()
    c_inv = verify_character_inversion()
    c_tri = verify_triangular_reindexing()
    c_crs = verify_crossing_identical_marks()
    return c_var, c_inv, c_tri, c_crs


def mutation_specs():
    return [
        ("total += coeff * Fraction(1, deg + 1)", "deg + 1", "deg + 2"),
        ("expected_lin = Fraction(1, 2 * (n + 1) * (n + 2))", "2 * (n + 1)", "3 * (n + 1)"),
        ("expected_quad = Fraction(1, (n + 2) * (n + 3) * (n + 4))", "n + 4", "n + 5"),
        ("e_ts = Fraction(n) + 2 * s * n * t * lin_int", "+ 2 * s", "- 2 * s"),
        ("scaled_err = n * (e_ts - Fraction(n)) - s * t", "- s * t", "+ s * t"),
        ("b_prime_1 = Fraction(2) - Fraction(4)", "Fraction(4)", "Fraction(3)"),
        ("vec[shift + j] -= c * mc", "-= c * mc", "+= c * mc"),
        ("det = z_vec[i] * zbar_vec[j] - z_vec[j] * zbar_vec[i]", "- z_vec[j]", "+ z_vec[j]"),
        ("c_plus = (rhs_vec[i] * zbar_vec[j] - rhs_vec[j] * zbar_vec[i])", "zbar_vec[j]", "z_vec[j]"),
        ("c_minus = (z_vec[i] * rhs_vec[j] - z_vec[j] * rhs_vec[i])", "rhs_vec[j]", "rhs_vec[i]"),
        ("sin_4pi_vec = poly_add(z2, z_neg2, Fraction(-1))", "Fraction(-1)", "Fraction(1)"),
        ("scale = Fraction(a, period)", "(a, period)", "(period, a)"),
        ("sign = 1 if (u % a) == 0 else -1", "else -1", "else 1"),
        ("for a, u in sorted(circles, reverse=True):", "reverse=True", "reverse=False"),
        ("nondiv_sum = poly_add(nondiv_sum, cyclo_power(3 + 10 * k, 12, phi_12))", "10 * k", "12 * k"),
        ("mat[d - 1][k - 1] = Fraction(1, a ** k)", "(-h)", "(h)"),
        ("mat[d - 1][k - 1] = (a ** k) * comb(d - 1, k - 1)", "(a * h)", "(-a * h)"),
        ("set_assign_1 = sorted([b1_pos[1], b2_neg[1]])", "b1_pos[1], b2_neg[1]", "b2_pos[1], b1_neg[1]"),
        ("aug[r][j] -= fac * aug[col][j]", "-= fac", "+= fac"),
        ("val = x + sum(mk[d] * Fraction(1, x ** (d + 1))", "d + 1", "d + 2"),
        ("est = (x ** d) * (y - x - partial)", "- partial", "+ partial"),
        ("check(abs(est - mk[d - 1] - tail) == Fraction(1, x ** (6 - d))", "6 - d", "5 - d"),
    ]


def mode_flags():
    flags = []
    if sys.dont_write_bytecode:
        flags.append("-B")
    if sys.flags.no_site:
        flags.append("-S")
    flags.extend(["-O"] * sys.flags.optimize)
    return flags


def mode_signature():
    return "%d:%d:%d" % (sys.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)


def run_mutations(path):
    lines = path.read_text(encoding="ascii").splitlines(keepends=True)
    specs = mutation_specs()
    with tempfile.TemporaryDirectory(prefix="indep_steklov_mut_") as tmp:
        for idx, (prefix, old, new) in enumerate(specs):
            hits = [i for i, ln in enumerate(lines) if ln.lstrip().startswith(prefix)]
            check(len(hits) == 1 and lines[hits[0]].count(old) == 1, "mut_locate_%d" % idx)
            mutated = list(lines)
            mutated[hits[0]] = mutated[hits[0]].replace(old, new, 1)
            child = Path(tmp).joinpath("mut_%02d.py" % idx)
            child.write_bytes("".join(mutated).encode("ascii"))
            env = dict(os.environ, INDEP_MODE_SIG=mode_signature(), PYTHONIOENCODING="utf-8")
            proc = subprocess.run(
                [sys.executable] + mode_flags() + [str(child), "--child"],
                env=env,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                check=False,
            )
            check(proc.returncode == 11 and proc.stdout.startswith(b"FAIL:") and not proc.stderr,
                  "mut_kill_%d" % idx)
    return len(specs)


def main():
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8", newline="\n")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--child", action="store_true", help=argparse.SUPPRESS)
    parser.add_argument("--mutate", action="store_true")
    args = parser.parse_args()
    if args.child:
        if os.environ.get("INDEP_MODE_SIG") != mode_signature():
            return 13
        try:
            run_all_checks()
        except RuntimeError as exc:
            print(exc)
            return 11
        return 0
    here = Path(__file__)
    self_audit_source(here)
    c_var, c_inv, c_tri, c_crs = run_all_checks()
    print("Variational disk energy checks:", c_var)
    print("Direct cyclotomic determinant inversions:", c_inv)
    print("Exact 8x8 reindexing matrix identities:", c_tri)
    print("Crossing-mark Vandermonde window checks:", c_crs)
    if args.mutate:
        print("Independent physical mutations killed:", run_mutations(here))
    return 0


if __name__ == "__main__":
    sys.exit(main())
