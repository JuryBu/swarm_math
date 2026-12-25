"""Independent zero-float rational verifier for Bialy-Mironov ICM 2026 Sec 9.7(3) smooth cone billiards."""
from fractions import Fraction
from itertools import combinations
import os
import pathlib
import subprocess
import sys
import tempfile


def require(cond, tag):
    if not cond:
        raise ValueError("FAIL:" + tag)


def fdiv(a, b):
    return Fraction(a.numerator * b.denominator, a.denominator * b.numerator)


def dot(a, b):
    return sum((x * y for x, y in zip(a, b)), Fraction(0, 1))


def vsub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def vscale(a, s):
    return tuple(x * s for x in a)


def wedge_sq(a, b):
    return sum(((a[i] * b[j] - a[j] * b[i]) * (a[i] * b[j] - a[j] * b[i])
                for i, j in combinations(range(len(a)), 2)), Fraction(0, 1))


def refl(v, n):
    c = fdiv(2 * dot(v, n), dot(n, n))
    return vsub(v, vscale(n, c))


def cone_normal(u, v, f_val, gu, gv):
    return (-gu, -gv, Fraction(1, 1), u * gu + v * gv - f_val)


def hermite_rem(g0, g1, d0, d1):
    return d1 + d0 - 2 * (g1 - g0)


def finite_type_model(m, r):
    a_val = sum((1 - pow(r, j) for j in range(1, m)), Fraction(0, 1))
    b_val = sum((pow(r, m - 1 - j) * (1 - pow(r, j)) for j in range(1, m)), Fraction(0, 1))
    s_val = sum((fdiv((1 - pow(r, j)) * (1 - pow(r, j)), pow(r, j)) for j in range(1, m)), Fraction(0, 1))
    return a_val, b_val, s_val


def gmetric(x, y, a, b):
    num = a * a + b * b + (x * b - y * a) * (x * b - y * a)
    den = 1 + x * x + y * y
    return fdiv(num, den * den)


def mix_lambda(rho):
    return fdiv(40 * rho - 11, Fraction(18, 1))


def off_axis_spin(a_coord, b_coord, rad, cos_t, sin_t):
    return (-rad + (rad + a_coord) * cos_t, b_coord, (rad + a_coord) * sin_t)


def check_core():
    # 1. Lagrange identity, specular reflection, and angular momentum invariance in dims 3, 4, 7
    for n_dim in (3, 4, 7):
        p = (Fraction(1, 1), Fraction(2, 1)) + tuple(Fraction(i + 1, 1) for i in range(n_dim - 2))
        n_vec = (Fraction(2, 1), Fraction(-1, 1)) + (Fraction(0, 1),) * (n_dim - 2)
        v = tuple(Fraction(4 - i, 3) for i in range(n_dim))
        z = refl(v, n_vec)
        require(dot(z, n_vec) == -dot(v, n_vec), "refl_normal_flip")
        require(dot(z, p) == dot(v, p) and dot(z, z) == dot(v, v), "refl_radial_speed")
        require(wedge_sq(p, v) == dot(p, p) * dot(v, v) - dot(p, v) * dot(p, v), "lagrange_id")
        require(wedge_sq(p, v) == wedge_sq(p, z), "ang_mom_invariance")

    # 2. Exact rational cone-to-sphere lifting with Pythagorean angles (sin a = 4 over 5, cos a = -3 over 5;
    #    sin b = 3 over 5, cos b = 4 over 5 -> theta = a - b has cos theta = 0, sin theta = 1)
    sin_a, cos_a = Fraction(4, 5), Fraction(-3, 5)
    sin_b, cos_b = Fraction(3, 5), Fraction(4, 5)
    cos_th = cos_a * cos_b + sin_a * sin_b
    sin_th = sin_a * cos_b - cos_a * sin_b
    require(cos_th == 0 and sin_th == 1, "pythagorean_angle_diff")
    rad_r = Fraction(12, 1)
    p0 = (fdiv(rad_r, sin_a), Fraction(0, 1))
    p1 = (fdiv(rad_r, sin_b) * cos_th, fdiv(rad_r, sin_b) * sin_th)
    chord = vsub(p1, p0)
    flight_sq = dot(chord, chord)
    flight_formula = fdiv(rad_r * sin_th, sin_a * sin_b)
    require(flight_sq == flight_formula * flight_formula, "cone_flight_length")
    v_unit = vscale(chord, fdiv(Fraction(1, 1), flight_formula))
    require(dot(v_unit, v_unit) == 1, "unit_velocity")
    require(dot(v_unit, (Fraction(1, 1), Fraction(0, 1))) == cos_a, "angle_a_match")
    require(dot(v_unit, (cos_th, sin_th)) == cos_b, "angle_b_match")
    require(wedge_sq(p0, v_unit) == rad_r * rad_r, "lift_ang_mom")

    # 3. 4D cone normal orthogonality and Hermite remainder on monomials p = 3..11
    u0, v0 = Fraction(2, 5), Fraction(-1, 3)
    f0 = u0 * u0 + 3 * u0 * v0 - 2 * v0 * v0 + pow(u0, 3)
    gu0 = 2 * u0 + 3 * v0 + 3 * u0 * u0
    gv0 = 3 * u0 - 4 * v0
    q_pt = (u0, v0, f0, Fraction(1, 1))
    n4 = cone_normal(u0, v0, f0, gu0, gv0)
    require(dot(q_pt, n4) == 0, "cone_normal_radial")
    require(dot(n4, (Fraction(1, 1), Fraction(0, 1), gu0, Fraction(0, 1))) == 0, "cone_normal_tu")
    require(dot(n4, (Fraction(0, 1), Fraction(1, 1), gv0, Fraction(0, 1))) == 0, "cone_normal_tv")
    for p_deg in range(3, 12):
        lhs_h = hermite_rem(Fraction(0, 1), Fraction(1, 1), Fraction(0, 1), Fraction(p_deg, 1))
        coeff_h = Fraction(p_deg * (p_deg - 1) * (p_deg - 2), 1)
        rhs_h = coeff_h * (Fraction(1, p_deg - 1) - Fraction(1, p_deg))
        require(lhs_h == rhs_h, "hermite_monomial")

    # 4. Theorem 3 exact finite-type model identities and Cauchy-Schwarz lower bound
    for m_ord in range(2, 13):
        for r_val in (Fraction(1, 97), Fraction(2, 5), Fraction(3, 4), Fraction(998, 999)):
            a_v, b_v, s_v = finite_type_model(m_ord, r_val)
            geom = fdiv(1 - pow(r_val, m_ord), 1 - r_val)
            require(a_v == m_ord - geom and b_v == geom - m_ord * pow(r_val, m_ord - 1), "model_ab")
            require(fdiv(b_v, pow(r_val, m_ord - 1)) - a_v == s_v, "model_squares")
            require(s_v * (m_ord - 1) >= a_v * (1 - r_val), "model_cs_bound")

    # 5. Exact gnomonic pullback metric equivalence and squared rational bisector law
    for x, y in ((Fraction(7, 100), Fraction(1, 10000)), (Fraction(1, 10), Fraction(2, 1)),
                 (Fraction(2, 5), Fraction(-2, 1)), (Fraction(1, 5), Fraction(5, 1))):
        p_vec = (x, y, Fraction(1, 1))
        d_sq = dot(p_vec, p_vec)
        for a, b in ((Fraction(1, 1), Fraction(1, 2)), (Fraction(-3, 10), Fraction(1, 1))):
            dv = (a, b, Fraction(0, 1))
            t_vec = vsub(dv, vscale(p_vec, fdiv(dot(dv, p_vec), d_sq)))
            require(gmetric(x, y, a, b) == fdiv(dot(t_vec, t_vec), d_sq), "gnomonic_metric_id")

    # Exact rational bisector at (0, 0): m0 = 3 over 4 (norm 5 over 4), m1 = 0 (norm 1)
    # Bisector slope s = (m0 * 1 + m1 * (5 over 4)) over (1 + 5 over 4) = 1 over 3
    m0_ex, m1_ex = Fraction(3, 4), Fraction(0, 1)
    n0_ex, n1_ex = Fraction(5, 4), Fraction(1, 1)
    require(gmetric(Fraction(0, 1), Fraction(0, 1), Fraction(1, 1), m0_ex) == n0_ex * n0_ex, "norm_m0")
    require(gmetric(Fraction(0, 1), Fraction(0, 1), Fraction(1, 1), m1_ex) == n1_ex * n1_ex, "norm_m1")
    s_bis = fdiv(m0_ex * n1_ex + m1_ex * n0_ex, n1_ex + n0_ex)
    require(s_bis == Fraction(1, 3), "bisector_origin")
    u_dir = (Fraction(1, 1), m0_ex, Fraction(0, 1))
    v_dir = (Fraction(1, 1), m1_ex, Fraction(0, 1))
    t_dir = (Fraction(1, 1), s_bis, Fraction(0, 1))
    require(dot(u_dir, t_dir) * dot(u_dir, t_dir) * dot(v_dir, v_dir)
            == dot(v_dir, t_dir) * dot(v_dir, t_dir) * dot(u_dir, u_dir), "bisector_eq_angle")
    # Translation countertest: shifting (0, 0) to (0, 2) breaks equal gnomonic angle for same slopes
    p_sh = (Fraction(0, 1), Fraction(2, 1), Fraction(1, 1))
    d_sh = dot(p_sh, p_sh)

    def proj_sh(slope_val):
        dv = (Fraction(1, 1), slope_val, Fraction(0, 1))
        return vsub(dv, vscale(p_sh, fdiv(dot(dv, p_sh), d_sh)))

    u_sh, v_sh, t_sh = proj_sh(m0_ex), proj_sh(m1_ex), proj_sh(s_bis)
    lhs_sh = dot(u_sh, t_sh) * dot(u_sh, t_sh) * dot(v_sh, v_sh)
    rhs_sh = dot(v_sh, t_sh) * dot(v_sh, t_sh) * dot(u_sh, u_sh)
    require(lhs_sh != rhs_sh, "translation_breaks_gnomonic_bisector")

    # 6. Theorem 4A Fubini mixture moments (11 over 40 to 29 over 40) containing limit rho = 1 over 3
    mom_l0 = Fraction(1, 10) * Fraction(1, 2) + Fraction(9, 10) * Fraction(1, 4)
    mom_l1 = Fraction(1, 10) * Fraction(1, 2) + Fraction(9, 10) * Fraction(3, 4)
    require(mom_l0 == Fraction(11, 40) and mom_l1 == Fraction(29, 40), "fubini_moments")
    lam_third = mix_lambda(Fraction(1, 3))
    require(lam_third == Fraction(7, 54) and 0 < lam_third < 1, "rho_third_interior")
    require(mom_l0 + lam_third * (mom_l1 - mom_l0) == Fraction(1, 3), "mixture_exact_match")

    # 7. Theorem 4B off-axis in-place rotation keeps phi=0 pointwise fixed and phi=pi strictly separated
    a_val, b_val, rad_spin = Fraction(5, 4), Fraction(3, 1), Fraction(5, 1)
    pt_zero = off_axis_spin(a_val, b_val, rad_spin, Fraction(1, 1), Fraction(0, 1))
    require(pt_zero == (a_val, b_val, Fraction(0, 1)), "spin_slice_fixed")
    pt_pi = off_axis_spin(a_val, b_val, rad_spin, Fraction(-1, 1), Fraction(0, 1))
    require(pt_pi[0] < -rad_spin and a_val > -rad_spin, "spin_antipodal_sep")
    for cos_p, sin_p in ((Fraction(3, 5), Fraction(4, 5)), (Fraction(-5, 13), Fraction(12, 13))):
        px, pb, pw = off_axis_spin(Fraction(-4, 5), Fraction(2, 1), Fraction(3, 1), cos_p, sin_p)
        r_eff = Fraction(3, 1) + Fraction(-4, 5)
        require((px + 3) * (px + 3) + pw * pw == r_eff * r_eff and pb == 2, "spin_circle_exact")

    return (3, 11, 12, lam_third.numerator, lam_third.denominator)


MUTANTS = [
    ("return vsub(v, vscale(n, c))", "return vsub(v, vscale(n, fdiv(c, Fraction(2, 1))))"),
    ("return sum(((a[i] * b[j] - a[j] * b[i]) * (a[i] * b[j] - a[j] * b[i])",
     "return sum(((a[i] * b[j] + a[j] * b[i]) * (a[i] * b[j] + a[j] * b[i])"),
    ("return (-gu, -gv, Fraction(1, 1), u * gu + v * gv - f_val)",
     "return (-gu, -gv, Fraction(1, 1), u * gu + v * gv + f_val)"),
    ("return d1 + d0 - 2 * (g1 - g0)", "return d1 + d0 - 3 * (g1 - g0)"),
    ("a_val = sum((1 - pow(r, j) for j in range(1, m)), Fraction(0, 1))",
     "a_val = sum((1 - pow(r, j + 1) for j in range(1, m)), Fraction(0, 1))"),
    ("b_val = sum((pow(r, m - 1 - j) * (1 - pow(r, j)) for j in range(1, m)), Fraction(0, 1))",
     "b_val = sum((pow(r, m - j) * (1 - pow(r, j)) for j in range(1, m)), Fraction(0, 1))"),
    ("num = a * a + b * b + (x * b - y * a) * (x * b - y * a)",
     "num = a * a + b * b + (x * b + y * a) * (x * b + y * a)"),
    ("return fdiv(40 * rho - 11, Fraction(18, 1))", "return fdiv(40 * rho - 10, Fraction(18, 1))"),
    ("return (-rad + (rad + a_coord) * cos_t, b_coord, (rad + a_coord) * sin_t)",
     "return (rad + (rad + a_coord) * cos_t, b_coord, (rad + a_coord) * sin_t)"),
    ('require(lhs_sh != rhs_sh, "translation_breaks_gnomonic_bisector")',
     'require(lhs_sh == rhs_sh, "translation_breaks_gnomonic_bisector")'),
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
    print("Bialy-Mironov ICM 2026 Q9.7(3) smooth cone billiards OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
