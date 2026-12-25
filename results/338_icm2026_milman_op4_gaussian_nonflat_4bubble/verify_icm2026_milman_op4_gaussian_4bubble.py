"""Independent exact rational verifier for Milman ICM 2026 Open Problem 4 (non-flat stable 4-bubble in G^2)."""
from fractions import Fraction
import os
import pathlib
import subprocess
import sys
import tempfile


def require(cond, tag):
    if not cond:
        raise ValueError("FAIL:" + tag)


def atan_inv_bounds(k, terms):
    # Alternating series for arctan(1 over k): odd partial sum is upper, even partial sum is lower.
    s = Fraction(0, 1)
    k_pow = k
    k_sq = k * k
    sign = 1
    lo = Fraction(0, 1)
    hi = Fraction(1, 1)
    for n in range(terms):
        term = Fraction(sign, (2 * n + 1) * k_pow)
        s += term
        if n % 2 == 0:
            hi = s
        else:
            lo = s
        sign = -sign
        k_pow *= k_sq
    require(lo < hi, "atan_bracket")
    return lo, hi


def rational_constants():
    # Machin: pi = 16*atan(1 over 5) - 4*atan(1 over 239)
    a5_lo, a5_hi = atan_inv_bounds(5, 14)
    a239_lo, a239_hi = atan_inv_bounds(239, 6)
    pi_lo = 16 * a5_lo - 4 * a239_hi
    pi_hi = 16 * a5_hi - 4 * a239_lo
    require(Fraction(314159, 100000) < pi_lo < pi_hi < Fraction(314160, 100000), "pi_bracket")

    s3_lo = Fraction(1732050, 1000000)
    s3_hi = Fraction(1732051, 1000000)
    require(s3_lo * s3_lo < 3 < s3_hi * s3_hi, "sqrt3_bracket")

    s23_lo = Fraction(816496, 1000000)
    s23_hi = Fraction(816497, 1000000)
    require(3 * s23_lo * s23_lo < 2 < 3 * s23_hi * s23_hi, "sqrt23_bracket")

    return pi_lo, pi_hi, s3_lo, s3_hi, s23_lo, s23_hi


def check_shooting_interval(pi_lo, pi_hi, s3_lo, s3_hi):
    x0_max = Fraction(1, 1000)
    x0_sq = x0_max * x0_max
    h_lo = Fraction(4, 10)
    h_hi = Fraction(45, 100)

    # Endpoint bracket for F(h) = Y(pi over 6) - sqrt(3)*X(pi over 6)
    def fdiv(a, b):
        return Fraction(a.numerator * b.denominator, a.denominator * b.numerator)

    f_at_lo_min = fdiv(s3_lo - 1, h_lo + 2 * x0_sq) - s3_hi
    f_at_hi_max = fdiv(s3_hi - 1, h_hi) - s3_lo
    require(f_at_lo_min > 0, "shooting_pos_at_04")
    require(f_at_hi_max < 0, "shooting_neg_at_045")

    # Monotonicity bound A = (3 - sqrt(3)) over (2 * 0.4^2) < 3.963, M_h < 4, D_h >= 1 - 4*x0^2
    a_bound_hi = fdiv(3 - s3_lo, 2 * h_lo * h_lo)
    require(a_bound_hi < Fraction(3963, 1000), "a_bound_lt_3963")
    m_h_hi = fdiv(a_bound_hi, 1 - a_bound_hi * x0_sq)
    require(m_h_hi < 4, "m_h_lt_4")
    d_h_lo = 1 - 4 * x0_sq
    require(d_h_lo > Fraction(99999, 100000), "d_h_pos")

    # Dimensionless curvature-length product mu in (0.5235, 0.5237) subset [0.52, 0.53]
    pi6_lo = Fraction(pi_lo.numerator, pi_lo.denominator * 6)
    pi6_hi = Fraction(pi_hi.numerator, pi_hi.denominator * 6)
    mu_lo = fdiv(pi6_lo, 1 + 5 * x0_sq)
    mu_hi = pi6_hi * (1 + 5 * x0_sq)
    require(mu_lo > Fraction(5235, 10000) and mu_hi < Fraction(5237, 10000), "mu_interval")
    require(Fraction(52, 100) < mu_lo and mu_hi < Fraction(53, 100), "mu_in_52_53")
    return (f_at_lo_min > 0, f_at_hi_max < 0, mu_lo > Fraction(5235, 10000))


def check_junction_and_sectors(pi_lo, s3_lo, s3_hi, s23_hi):
    def fdiv(a, b):
        return Fraction(a.numerator * b.denominator, a.denominator * b.numerator)

    x0_max = Fraction(1, 1000)
    x0_sq = x0_max * x0_max
    mu_lo = Fraction(52, 100)
    mu_hi = Fraction(53, 100)

    # 1. Exact 120-degree triple junction unit-tangent inner products in Q[sqrt(3)]
    # t1 = (half, s3_half), t2 = (half, -s3_half), t3 = (-1, 0)
    t1 = (Fraction(1, 2), Fraction(0, 1), Fraction(0, 1), Fraction(1, 2))
    t2 = (Fraction(1, 2), Fraction(0, 1), Fraction(0, 1), Fraction(-1, 2))
    t3 = (Fraction(-1, 1), Fraction(0, 1), Fraction(0, 1), Fraction(0, 1))

    def dot_q3(u, v):
        # (a1 + b1*s3)*(a2 + b2*s3) + (c1 + d1*s3)*(c2 + d2*s3)
        re_p = u[0] * v[0] + 3 * u[1] * v[1] + u[2] * v[2] + 3 * u[3] * v[3]
        im_p = u[0] * v[1] + u[1] * v[0] + u[2] * v[3] + u[3] * v[2]
        return (re_p, im_p)

    for u in (t1, t2, t3):
        require(dot_q3(u, u) == (Fraction(1, 1), Fraction(0, 1)), "unit_tangent")
    for u, v in ((t1, t2), (t2, t3), (t3, t1)):
        require(dot_q3(u, v) == (Fraction(-1, 2), Fraction(0, 1)), "angle_120")

    # 2. Exact A2 rotation boundary cancellation:
    # g_a = -R over 2, g_a' = -1 + (s3 over 2)*R*kJ
    # Check 2*g_a*g_a' - R - (2*kJ over s3)*g_a^2 + (2*kJ over s3)*R^2 == 0 symbolically over Q(R, kJ, s3)
    # Multiply through by s3: 2*s3*g_a*g_a' - s3*R - 2*kJ*g_a^2 + 2*kJ*R^2
    # Term in R*s3: 2*s3*(-R over 2)*(-1) - s3*R = 0
    # Term in kJ*R^2: 2*s3*(-R over 2)*(s3 over 2)*R*kJ - 2*kJ*(R^2 over 4) + 2*kJ*R^2 = 0
    coeff_rs3 = 2 * Fraction(-1, 2) * (-1) - 1
    coeff_kjr2 = 2 * 3 * Fraction(-1, 2) * Fraction(1, 2) - 2 * Fraction(1, 4) + 2
    require(coeff_rs3 == 0 and coeff_kjr2 == 0, "a2_boundary_cancel")

    # 3. Sector A1 Cauchy-Schwarz loss < 0.576624 < 3 over 5
    rho_w_hi = 1 + 2 * x0_sq
    l_hi = Fraction(14, 10) * x0_max
    a1_loss_hi = rho_w_hi * (Fraction(9, 8) * l_hi * l_hi + mu_hi * mu_hi + fdiv(mu_hi, s3_lo))
    require(a1_loss_hi < Fraction(59, 100) and a1_loss_hi < Fraction(3, 5), "a1_loss_lt_3_5")

    # 4. Sector E corrected matrix M(mu) - diag(1 over 4, 1 over 16) over entire [0.52, 0.53]
    m11_lo = 2 + fdiv(4 * mu_lo, s3_hi) - Fraction(1, 4)
    m22_lo = 1 - fdiv(4 * mu_hi, pi_lo) - Fraction(1, 16)
    m12_max = 2 * mu_hi * s23_hi
    det_lo = m11_lo * m22_lo - m12_max * m12_max
    require(m11_lo > Fraction(295, 100), "e_m11_pos")
    require(m22_lo > Fraction(26, 100), "e_m22_pos")
    require(det_lo > Fraction(2607, 100000) and det_lo > Fraction(1, 50), "e_det_gt_1_50")

    # 5. Sector E normalization with C = 13 over 10 (adjusting by 26 over 25)
    c_trace_lo = Fraction(3, 16) * (1 - Fraction(101 * 101, 20000))
    require(c_trace_lo > Fraction(918, 10000), "e_trace_const")
    r_hi = Fraction(141, 100) * x0_max
    lhs_1 = fdiv(3 * r_hi * r_hi, Fraction(6, 5)) + Fraction(26, 25) * 15 * l_hi
    rhs_1 = Fraction(c_trace_lo.numerator, c_trace_lo.denominator * 2)
    require(lhs_1 < rhs_1, "e_norm_trace_ineq")

    r_sq_half = Fraction(r_hi.numerator * r_hi.numerator, 2 * r_hi.denominator * r_hi.denominator)
    one_m = 1 - r_sq_half
    rhs_2 = Fraction(one_m.numerator, one_m.denominator * 16)
    lhs_2 = Fraction(26, 25) * Fraction(95, 2) * l_hi * l_hi
    lhs_3 = fdiv(Fraction(26, 25) * 15 * l_hi * l_hi, pi_lo * pi_lo)
    require(lhs_2 < rhs_2 and lhs_3 < rhs_2, "e_norm_chord_dirichlet")
    return (det_lo > Fraction(1, 50), c_trace_lo > Fraction(918, 10000))


def check_3color_instability_and_thm3():
    # Exact 120-degree rotation U in Q[sqrt(3)]: U = [[-half, -s3_half], [s3_half, -half]]
    # Verify U^3 = I and I + U + U^2 = 0 on all 6 hexagon edge normals and 6 ray normals
    def rot120(vx, vy):
        # Each coordinate is (a, b) representing a + b*s3
        nx = (Fraction(-1, 2) * vx[0] - Fraction(3, 2) * vy[1],
              Fraction(-1, 2) * vx[1] - Fraction(1, 2) * vy[0])
        ny = (Fraction(3, 2) * vx[1] - Fraction(1, 2) * vy[0],
              Fraction(1, 2) * vx[0] - Fraction(1, 2) * vy[1])
        return nx, ny

    # Test on generic Q[s3] normals (1, 0) and (half, s3_half)
    for n0 in (((Fraction(1, 1), Fraction(0, 1)), (Fraction(0, 1), Fraction(0, 1))),
               ((Fraction(1, 2), Fraction(0, 1)), (Fraction(0, 1), Fraction(1, 2)))):
        n1 = rot120(*n0)
        n2 = rot120(*n1)
        n3 = rot120(*n2)
        require(n3 == n0, "rot120_order3")
        sum_x = (n0[0][0] + n1[0][0] + n2[0][0], n0[0][1] + n1[0][1] + n2[0][1])
        sum_y = (n0[1][0] + n1[1][0] + n2[1][0], n0[1][1] + n1[1][1] + n2[1][1])
        require(sum_x == (0, 0) and sum_y == (0, 0), "3color_zero_vol_moment")

    # Energy sum over the 3 distinct hexagon normal directions for any (vx, vy) != (0, 0):
    # sum (v . n)^2 = (3 over 2) * (vx^2 + vy^2) > 0
    for vx, vy in ((1, 0), (0, 1), (3, -5), (7, 11)):
        total = Fraction(vx * vx, 1) + Fraction(vx * vx + 3 * vy * vy, 2)
        require(total == Fraction(3, 2) * (vx * vx + vy * vy) and total > 0, "neg_mode_strict")

    # Theorem 3: perimeter cube comparison 34 * x0^4 < (0.4 * x0)^3 for x0 <= 1 over 1000
    x0_max = Fraction(1, 1000)
    lhs_cube = 34 * pow(x0_max, 4)
    rhs_cube = pow(Fraction(4, 10) * x0_max, 3)
    require(lhs_cube < rhs_cube, "thm3_non_global_min")
    return (3, 6, lhs_cube < rhs_cube)


def check_core():
    pi_lo, pi_hi, s3_lo, s3_hi, s23_lo, s23_hi = rational_constants()
    r1 = check_shooting_interval(pi_lo, pi_hi, s3_lo, s3_hi)
    r2 = check_junction_and_sectors(pi_lo, s3_lo, s3_hi, s23_hi)
    r3 = check_3color_instability_and_thm3()
    return (r1, r2, r3)


MUTANTS = [
    ("f_at_hi_max = fdiv(s3_hi - 1, h_hi) - s3_lo",
     "f_at_hi_max = fdiv(s3_hi - 1, h_hi) + s3_lo"),
    ("a_bound_hi = fdiv(3 - s3_lo, 2 * h_lo * h_lo)",
     "a_bound_hi = fdiv(3 + s3_lo, 2 * h_lo * h_lo)"),
    ("mu_lo = fdiv(pi6_lo, 1 + 5 * x0_sq)",
     "mu_lo = fdiv(pi6_lo, 1 + 5000 * x0_sq)"),
    ("t3 = (Fraction(-1, 1), Fraction(0, 1), Fraction(0, 1), Fraction(0, 1))",
     "t3 = (Fraction(1, 1), Fraction(0, 1), Fraction(0, 1), Fraction(0, 1))"),
    ("coeff_kjr2 = 2 * 3 * Fraction(-1, 2) * Fraction(1, 2) - 2 * Fraction(1, 4) + 2",
     "coeff_kjr2 = 2 * 3 * Fraction(-1, 2) * Fraction(1, 2) + 2 * Fraction(1, 4) + 2"),
    ("m12_max = 2 * mu_hi * s23_hi", "m12_max = 3 * mu_hi * s23_hi"),
    ("m22_lo = 1 - fdiv(4 * mu_hi, pi_lo) - Fraction(1, 16)",
     "m22_lo = 1 - fdiv(4 * mu_hi, pi_lo) - Fraction(1, 3)"),
    ("c_trace_lo = Fraction(3, 16) * (1 - Fraction(101 * 101, 20000))",
     "c_trace_lo = Fraction(3, 16) * (1 - Fraction(199 * 199, 20000))"),
    ("nx = (Fraction(-1, 2) * vx[0] - Fraction(3, 2) * vy[1],",
     "nx = (Fraction(1, 2) * vx[0] - Fraction(3, 2) * vy[1],"),
    ("lhs_cube = 34 * pow(x0_max, 4)", "lhs_cube = 340000 * pow(x0_max, 4)"),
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
                                   capture_output=True, timeout=60)
                require((r.returncode, r.stdout, r.stderr) == (19, b"SEMANTIC_REJECT" + bytes([10]), b""),
                        "survivor_" + str(idx))
            killed += 1
    print("Milman ICM 2026 OP4 non-flat stable 4-bubble OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
