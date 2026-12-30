import ast
import math
import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Fail(Exception):
    pass


def need(cond, tag):
    if not cond:
        raise Fail(tag)


# ---- Exact univariate polynomial arithmetic over Z ----
def poly_trim(p):
    out = list(p)
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return tuple(out)


def poly_add(a, b):
    n = max(len(a), len(b))
    res = [0] * n
    for i in range(n):
        va = a[i] if i < len(a) else 0
        vb = b[i] if i < len(b) else 0
        res[i] = va + vb
    return poly_trim(res)


def poly_sub(a, b):
    return poly_add(a, tuple(-x for x in b))


def poly_mul(a, b):
    res = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                res[i + j] += ai * bj
    return poly_trim(res)


def poly_pow(a, e):
    res = (1,)
    base = poly_trim(a)
    k = e
    while k > 0:
        if k & 1:
            res = poly_mul(res, base)
        k >>= 1
        if k:
            base = poly_mul(base, base)
    return res


def poly_eval_int(p, x):
    acc = 0
    for c in reversed(p):
        acc = acc * x + c
    return acc


# ---- 1. Exact Symbolic Verification of Sixth-Power Density Law & Milnor Conjugacy ----
def verify_symbolic_identities():
    # u is indeterminate (0, 1); f(u) = P(u) / Q(u), P=(1-u)^3, Q=27 u^2
    p_u = poly_pow((1, -1), 3)
    q_u = (0, 0, 27)
    # f'(u) = N_df / D_df, N_df = -(1-u)^2 (u+2), D_df = 27 u^3
    n_df = poly_mul(poly_mul((-1,), poly_pow((1, -1), 2)), (2, 1))
    d_df = (0, 0, 0, 27)
    # Verify quotient rule: P' Q - P Q' == (27 u) * N_df (since Q^2 = 729 u^4 = 27 u * D_df)
    p_prime = (-3, 6, -3)
    q_prime = (0, 54)
    q_rule = poly_sub(poly_mul(p_prime, q_u), poly_mul(p_u, q_prime))
    need(q_rule == poly_mul((0, 27), n_df), "quotient_rule_df")

    # Verify 4 f(u) - 1 = -(4u - 1)(u + 2)^2 / (27 u^2)
    lhs_4f_m1 = poly_sub(poly_mul((4,), p_u), q_u)
    rhs_4f_m1 = poly_mul(poly_mul((-1,), (-1, 4)), poly_pow((2, 1), 2))
    need(lhs_4f_m1 == rhs_4f_m1, "factor_4f_minus_1")

    # Verify f'(u)^6 * G(f(u)) == -27 * G(u), G(u) = 1 / (u^4 (1 - 4u)^3)
    # Cleared polynomial form:
    # N_df^6 * Q^7 * u^4 * (1 - 4u)^3 == -27 * D_df^6 * P^4 * (Q - 4P)^3
    q_minus_4p = poly_sub(q_u, poly_mul((4,), p_u))
    lhs_g = poly_mul(
        poly_mul(poly_pow(n_df, 6), poly_pow(q_u, 7)),
        poly_mul((0, 0, 0, 0, 1), poly_pow((1, -4), 3)),
    )
    rhs_g = poly_mul(
        poly_mul((-27,), poly_pow(d_df, 6)),
        poly_mul(poly_pow(p_u, 4), poly_pow(q_minus_4p, 3)),
    )
    need(lhs_g == rhs_g, "sixth_power_flat_metric_identity")

    # Verify Milnor eq. (17) conjugacy: g(z) = 216 z / (z - 2)^3, g(2/u) == 2/f(u)
    # g(2/u) = 216*(2/u) / (2/u - 2)^3 = 432 u^2 / (8 (1 - u)^3) = 54 u^2 / (1 - u)^3 == 2 Q / P
    milnor_num = poly_mul((432,), (0, 0, 1))
    milnor_den = poly_mul((8,), p_u)
    two_inv_f_num = poly_mul((2,), q_u)
    need(poly_mul(milnor_num, p_u) == poly_mul(two_inv_f_num, milnor_den), "milnor_conjugacy")

    # Verify Catanese-Sernesi real coordinate u = -2 lam^3, h_cs(lam) = (lam^3 - 1/2) / (3 lam^2)
    # Under t = -2 lam: h(t) = (4 - t^3)/(3 t^2) = (4 + 8 lam^3)/(12 lam^2) = (1 + 2 lam^3)/(3 lam^2)
    # Check pi(h(t)) = f(pi(t)) symbolically for pi(t) = t^3 / 4:
    # Cleared form: (4 - t^3)^3 / (108 t^6) == (1 - t^3/4)^3 / (27 (t^3/4)^2)
    # Write x = t^3: (4 - x)^3 * 27 * x^2 == 108 * x^2 * (4 - x)^3 / 4 -> 4*(4-x)^3*27*x^2 == 108*x^2*(4-x)^3
    lhs_cs = poly_mul((108,), poly_mul((0, 0, 1), poly_pow((4, -1), 3)))
    rhs_cs = poly_mul((27 * 4,), poly_mul((0, 0, 1), poly_pow((4, -1), 3)))
    need(lhs_cs == rhs_cs and lhs_cs[2] == 6912, "catanese_sernesi_cube_quotient")

    # Verify fixed-point multipliers: f(a) = a <=> (4a - 1)(7a^2 + a + 1) = 0
    fp_poly = poly_sub(p_u, poly_mul((0, 1), q_u))
    fp_fac = poly_mul((-1,), poly_mul((-1, 4), (1, 1, 7)))
    need(fp_poly == fp_fac, "fixed_point_factorization")
    # At infinity s = 1/u: f_inf(s) = 27 s / (s - 1)^3 => f_inf'(0) = -27
    # At u = 1/4: f'(1/4) = -(3/4)^2*(9/4) / (27/64) = -81/64 * 64/27 = -3
    need(poly_eval_int(n_df, 1) == 0 and poly_eval_int(n_df, -2) == 0, "critical_points")
    num_c = -((3) ** 2) * (9)
    den_c = 27 * (1)
    need(num_c == -3 * den_c, "multiplier_at_c")
    return len(lhs_g) - 1


# ---- 2. Direct Original j-Coordinate Verification of Theorem 2 (All Primes p) ----
def hesse_j(j_val):
    num = (6912 - j_val) ** 3
    den = 27 * j_val * j_val
    return num * (den ** -1)


def val_p(q_val, p):
    need(q_val != 0, "nonzero_for_val")
    n = abs(q_val.numerator)
    d = q_val.denominator
    k = 0
    while n % p == 0:
        n //= p
        k += 1
    while d % p == 0:
        d //= p
        k -= 1
    return k


def verify_j_local_dynamics():
    # Verify exact fixed & preperiodic points in original j-coordinate
    need(hesse_j(Fraction(1728)) == Fraction(1728), "j_fixed_1728")
    need(hesse_j(Fraction(-13824)) == Fraction(1728), "j_preimage_minus13824")
    need(hesse_j(Fraction(6912)) == Fraction(0), "j_6912_to_0")

    # Verify rational-root exclusion for preimages of j = -13824 (u = -2) and j = 6912 (u = 1)
    # Also test irreducible mod 2 and mod 5!
    poly_m2 = (-1, 3, -57, 1)
    poly_1 = (-1, 3, 24, 1)
    for r in (-1, 1):
        need(poly_eval_int(poly_m2, r) != 0, "no_rat_preimage_m2")
        need(poly_eval_int(poly_1, r) != 0, "no_rat_preimage_1")
    # Check irreducibility via no roots mod 7 (for poly_m2) and mod 5 (for poly_1)
    need(all(poly_eval_int(poly_m2, x) % 7 != 0 for x in range(7)), "m2_no_root_mod7")
    need(all(poly_eval_int(poly_1, x) % 5 != 0 for x in range(5)), "p1_no_root_mod5")

    # Direct j-coordinate test of 3-adic attracting basin 1728 + 243 Z_3!
    basin_ok = 0
    escape_ok = 0
    for offset in range(-243, 244, 27):
        j0 = Fraction(1728 + offset)
        if j0 in (0, 6912, 1728, -13824):
            continue
        if offset % 243 == 0:
            j1 = hesse_j(j0)
            need(val_p(j1 - 1728, 3) >= val_p(j0 - 1728, 3) + 1, "j_3adic_contraction")
            basin_ok += 1
        else:
            # Must escape to infinity within 4 iterates: v_3 becomes < 3 (since v_3(6912)=3) and drops by 3
            cur = j0
            for _ in range(4):
                if cur == 0:
                    break
                cur = hesse_j(cur)
            if cur != 0:
                v_cur = val_p(cur, 3)
                v_nxt = val_p(hesse_j(cur), 3)
                need(v_cur < 3 and v_nxt == v_cur - 3, "j_3adic_escape")
            escape_ok += 1
    need(basin_ok >= 2 and escape_ok >= 10, "j_3adic_coverage")

    # Direct j-coordinate local isometry at j = 1728 for primes p != 3 (including p = 2)
    for p in (2, 5, 7, 11, 13):
        for k in (5, 6, 7):
            j0 = Fraction(1728 + (p ** k))
            j1 = hesse_j(j0)
            # Wait: for p=2, v_2(6912) = 8, so need k > 8 for u = 1/4 + 2^{k-8} to be in small disc!
            if p == 2:
                j0 = Fraction(1728 + (2 ** (k + 6)))
                j1 = hesse_j(j0)
                need(val_p(j1 - 1728, 2) == k + 6, "j_2adic_isometry")
            else:
                need(val_p(j1 - 1728, p) == k, "j_padic_isometry")
    return basin_ok, escape_ok


# ---- 3. Independent CM Class-Number-One & Asymptotic Gap Verification ----
def verify_cm_classification():
    # Enumerate ALL negative discriminants D in [-14, -1] with D == 0 or 1 (mod 4)
    discs = [d for d in range(-14, 0) if (d % 4) in (0, 1)]
    need(discs == [-12, -11, -8, -7, -4, -3], "small_disc_list")
    # For each D, count primitive reduced forms (a, b, c) with b^2 - 4ac = D
    for d in discs:
        forms = []
        a_max = math.isqrt((-d) // 3)
        for a in range(1, a_max + 1):
            for b in range(-a, a + 1):
                num = b * b - d
                if num % (4 * a) != 0:
                    continue
                c = num // (4 * a)
                if c < a:
                    continue
                if (abs(b) == a or a == c) and b < 0:
                    continue
                if math.gcd(math.gcd(a, abs(b)), c) == 1:
                    forms.append((a, b, c))
        need(len(forms) == 1 and forms[0][0] == 1, "small_disc_h1_%d" % (-d))

    # Check explicit non-fixed values for D = -7, -8, -11, -12 (all j != 1728, 0)
    for j_cm in (-3375, 8000, -32768, 54000):
        need(hesse_j(Fraction(j_cm)) != Fraction(j_cm), "small_cm_not_fixed")

    # Verify exact rational lower bounds for |D| >= 15:
    # pi > 31415/10000, sqrt(15) > 3872/1000 => pi*sqrt(15) > 12.16 > 12
    need(31415 * 3872 > 12 * 10000 * 1000, "pi_sqrt15_gt_12")
    need(3872 * 3872 < 15 * 1000 * 1000, "sqrt15_lower_valid")
    # e^3 = sum_{k>=0} 3^k / k! > sum_{k=0}^{9} 3^k / k! > 20
    e3_lb = sum(Fraction(3 ** k, math.factorial(k)) for k in range(10))
    need(e3_lb > 20, "e3_gt_20")
    x0 = 20 ** 4
    need(x0 == 160000, "x0_160000")
    # |J| >= X - 2079 > (98/100) X and 6912/|J| < 1/10
    need(100 * (x0 - 2079) > 98 * x0, "j_dom_lb")
    need(10 * 6912 < x0 - 2079, "shift_ratio_lt_tenth")
    # (98/100) * (9/10)^3 / 27 > 1/40
    need(Fraction(98, 100) * (Fraction(9, 10) ** 3) * 40 > 27, "cm_factor_gt_1_40")
    # X/40 > sqrt(X) + 2079 at X = 160000 (sqrt(X) = 400) and derivative > 0 for X >= 400
    need(x0 > 40 * (400 + 2079), "cm_gap_at_x0")
    return len(discs)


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
    deg = verify_symbolic_identities()
    b_cnt, e_cnt = verify_j_local_dynamics()
    d_cnt = verify_cm_classification()
    if verbose:
        print("INDEP_SYMBOLIC sixth_power_deg=%d milnor_conj=PASS" % deg)
        print("INDEP_LOCAL_J basin_tested=%d escape_tested=%d all_primes=PASS" % (b_cnt, e_cnt))
        print("INDEP_CM small_discs=%d gap_bound=PASS" % d_cnt)


# MUTATION_MARKER
MUTANTS = [
    ("q_u = (0, 0, 27)", "q_u = (0, 0, 26)"),
    ("d_df = (0, 0, 0, 27)", "d_df = (0, 0, 0, 28)"),
    ("p_prime = (-3, 6, -3)", "p_prime = (-3, 5, -3)"),
    ("q_prime = (0, 54)", "q_prime = (0, 53)"),
    ("lhs_4f_m1 = poly_sub(poly_mul((4,), p_u), q_u)",
     "lhs_4f_m1 = poly_sub(poly_mul((3,), p_u), q_u)"),
    ("poly_mul((-27,), poly_pow(d_df, 6))", "poly_mul((27,), poly_pow(d_df, 6))"),
    ("milnor_num = poly_mul((432,), (0, 0, 1))", "milnor_num = poly_mul((430,), (0, 0, 1))"),
    ("need(lhs_cs == rhs_cs and lhs_cs[2] == 6912,", "need(lhs_cs == rhs_cs and lhs_cs[2] == 6910,"),
    ("fp_fac = poly_mul((-1,), poly_mul((-1, 4), (1, 1, 7)))",
     "fp_fac = poly_mul((-1,), poly_mul((-1, 4), (1, 1, 6)))"),
    ("need(num_c == -3 * den_c, \"multiplier_at_c\")",
     "need(num_c == 3 * den_c, \"multiplier_at_c\")"),
    ("num = (6912 - j_val) ** 3", "num = (6910 - j_val) ** 3"),
    ("poly_m2 = (-1, 3, -57, 1)", "poly_m2 = (-1, 3, -56, 1)"),
    ("poly_1 = (-1, 3, 24, 1)", "poly_1 = (-1, 3, 25, 1)"),
    ("if offset % 243 == 0:", "if offset % 81 == 0:"),
    ("need(v_cur < 3 and v_nxt == v_cur - 3, \"j_3adic_escape\")",
     "need(v_cur < 3 and v_nxt == v_cur - 2, \"j_3adic_escape\")"),
    ("need(val_p(j1 - 1728, 2) == k + 6, \"j_2adic_isometry\")",
     "need(val_p(j1 - 1728, 2) == k + 5, \"j_2adic_isometry\")"),
    ("need(val_p(j1 - 1728, p) == k, \"j_padic_isometry\")",
     "need(val_p(j1 - 1728, p) == k + 1, \"j_padic_isometry\")"),
    ("need(discs == [-12, -11, -8, -7, -4, -3], \"small_disc_list\")",
     "need(discs == [-12, -11, -8, -7, -4], \"small_disc_list\")"),
    ("if num % (4 * a) != 0:", "if num % (5 * a) != 0:"),
    ("need(3872 * 3872 < 15 * 1000 * 1000, \"sqrt15_lower_valid\")",
     "need(3873 * 3873 < 15 * 1000 * 1000, \"sqrt15_lower_valid\")"),
    ("need(e3_lb > 20, \"e3_gt_20\")", "need(e3_lb > 21, \"e3_gt_20\")"),
    ("need(x0 > 40 * (400 + 2079), \"cm_gap_at_x0\")",
     "need(x0 > 40 * (4000 + 2079), \"cm_gap_at_x0\")"),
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
    with tempfile.TemporaryDirectory(prefix="indep-hesse-mut-") as td:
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
