"""Zero-float verifier for Bialy-Mironov ICM 2026 Sec 9.7(3) errata, phase boxes, and monotone-curvature core."""
from fractions import Fraction
import os
import pathlib
import subprocess
import sys
import tempfile


def check(cond, tag):
    if not cond:
        raise ValueError("CHECK:" + tag)


def fdiv(a, b):
    fa = Fraction(a)
    fb = Fraction(b)
    return Fraction(fa.numerator * fb.denominator, fa.denominator * fb.numerator)


def fact(n):
    res = 1
    for i in range(2, n + 1):
        res *= i
    return res


def dot(v, w):
    return sum((x * y for x, y in zip(v, w)), Fraction(0, 1))


def cross(u, v):
    x, y, z = u
    a, b, c = v
    return (y * c - z * b, z * a - x * c, x * b - y * a)


def vmul(s, v):
    return tuple(s * x for x in v)


def vsub(v, w):
    return tuple(x - y for x, y in zip(v, w))


def vsq(v):
    return dot(v, v)


def atan_bounds(x):
    acc = Fraction(0, 1)
    for j in range(8):
        sign = 1 if j % 2 == 0 else -1
        acc += sign * pow(x, 2 * j + 1) * Fraction(1, 2 * j + 1)
    return acc, acc + pow(x, 17) * Fraction(1, 17)


def check_phase_boxes():
    a = Fraction(1, 8)
    d = pow(a, 3) * Fraction(1, 12)
    t_min = 65536
    v_max = Fraction(1, t_min)

    a_lo, a_hi = atan_bounds(Fraction(1, 5))
    c_lo, c_hi = atan_bounds(Fraction(1, 239))
    w_lo = 8 * (4 * a_lo - c_hi)
    w_hi = 8 * (4 * a_hi - c_lo)
    check(Fraction(628, 100) < w_lo < w_hi < Fraction(629, 100), "pi_bracket")

    q_lo = sum((pow(a, i) * Fraction(1, fact(i)) for i in range(5)), Fraction(0, 1))
    q_hi = q_lo + fdiv(pow(a, 5), fact(5) * (1 - a * Fraction(1, 6)))

    # Uniform interval over ALL w = 1 over t in [0, 1 over 65536].
    h0 = q_lo - 1
    h1 = fdiv(q_hi, 1 - v_max) - 1 + v_max
    l0 = 1 - fdiv(Fraction(1, 1), q_lo)
    l1 = 1 + v_max - fdiv(Fraction(1, 1), q_hi * (1 + v_max))
    e_hi = fdiv(Fraction(1, 1), 1 + a * t_min)
    n_hi = 1 + 7 * e_hi * e_hi

    for sign in (1, -1):
        p_lo = a + min(sign * w_lo * d, sign * w_hi * d)
        p_hi = a + 2 * v_max + max(sign * w_lo * d, sign * w_hi * d)
        check(l1 < p_lo < p_hi < h0, "phase_brackets")
        low_gap = (p_lo - l1) - (h1 - p_lo) * n_hi
        high_gap = (p_hi - l0) * n_hi - (h0 - p_hi)
        check(low_gap > Fraction(1, 1000) if sign == 1 else high_gap < Fraction(-1, 500), "phase_barriers")

    # Cross-check exact rational manuscript constants.
    curv_floor = a * a * (1 - d) - 14 * a * d - 49 * d
    slope_floor = a * (1 - d) - 7 * d
    pos_margin = 6 * d - fdiv(pow(a, 3), 6 * (1 - a * a))
    neg_margin = -6 * d
    tail_err = Fraction(5, t_min - 1) + 7 * e_hi * e_hi
    check(curv_floor == Fraction(965, 131072) and slope_floor == Fraction(6087, 49152), "curvature_margin")
    check(pos_margin == Fraction(125, 193536) and neg_margin == Fraction(-1, 1024), "phase_margins")
    check(tail_err == Fraction(22405666, 293270212881) and tail_err < min(pos_margin, -neg_margin),
          "tail_error")
    return (curv_floor.numerator, pos_margin.numerator, tail_err.numerator)


def secants(t, q):
    h_s = fdiv(q * t, t - 1) - fdiv(t - 1, t)
    l_s = fdiv(t + 1, t) - fdiv(t, q * (t + 1))
    return h_s, l_s


def check_secants():
    cnt = 0
    for j in range(1, 5):
        q = 1 + Fraction(j, 32)
        for k in (32, 129, 65536):
            for ph in (Fraction(1, 4), Fraction(3, 4)):
                t = k + ph
                xm = fdiv(Fraction(1, 1), t - 1)
                x0 = fdiv(Fraction(1, 1), t)
                xp = fdiv(Fraction(1, 1), t + 1)
                ex_h = fdiv(q * xm * xm - x0 * x0, xm - x0)
                ex_l = fdiv(x0 * x0 - fdiv(xp * xp, q), x0 - xp)
                got_h, got_l = secants(t, q)
                check(got_h == ex_h, "secants_h")
                check(got_l == ex_l, "secants_l")
                mean_diff = abs((got_h + got_l) * Fraction(1, 2) - (q - fdiv(Fraction(1, 1), q)) * Fraction(1, 2))
                check(mean_diff < fdiv(Fraction(3, 1), t - 1), "secants_mean")
                cnt += 1
    return cnt


def sphere_pt(g, h):
    r = 1 + g * g + h * h
    return (fdiv(2 * g, r), fdiv(2 * h, r), fdiv(1 - g * g - h * h, r))


def jacobi_twist(p_vec, q_vec, x_tan, y_tan):
    u = cross(p_vec, q_vec)
    return -dot(x_tan, u) * dot(y_tan, u)


def check_twist_and_gram():
    cnt = 0
    for i in range(1, 8):
        p_v = sphere_pt(Fraction(i, 13), Fraction(i - 2, 15))
        q_v = sphere_pt(Fraction(2 * i + 1, 17), Fraction(3 - i, 14))
        x_t = cross(p_v, (Fraction(2, 1), Fraction(3, 1), Fraction(-1, 1)))
        y_t = cross(q_v, (Fraction(-1, 1), Fraction(4, 1), Fraction(3, 1)))
        c_val = dot(p_v, q_v)
        check(vsq(p_v) == 1 and vsq(q_v) == 1 and 1 - c_val * c_val > 0, "sphere_unit")
        scaled = -(1 - c_val * c_val) * dot(x_t, y_t) - c_val * dot(x_t, q_v) * dot(p_v, y_t)
        check(scaled == jacobi_twist(p_v, q_v, x_t, y_t), "twist_sign")

        x_p, y_p = Fraction(i, 7), Fraction(i + 2, 7)
        u_c = cross((x_p, x_p * x_p, Fraction(1, 1)), (y_p, y_p * y_p, Fraction(1, 1)))
        check(dot((Fraction(1, 1), 2 * x_p, Fraction(0, 1)), u_c)
              * dot((Fraction(1, 1), 2 * y_p, Fraction(0, 1)), u_c) < 0, "convex_twist")
        cnt += 1

    # Gram positive-definiteness numerator: C*(A + 2*B*m + C*m^2) - (B + C*m)^2 = A*C - B^2 > 0.
    for a_g, b_g, c_g in ((2, 1, 4), (9, -4, 3), (1, 0, 1)):
        for m_val in (Fraction(2, 7), Fraction(-1, 2), Fraction(8, 1)):
            num_g = c_g * (a_g + 2 * b_g * m_val + c_g * m_val * m_val) - pow(b_g + c_g * m_val, 2)
            check(num_g == a_g * c_g - b_g * b_g and num_g > 0, "gram_pos")
    return cnt


def metric_num(m, x, y):
    return 1 + m * m + (x * m - y) * (x * m - y)


def check_grazing_errata():
    cnt = 0
    for i in range(1, 9):
        x, z = Fraction(i, 13), Fraction(i + 3, 13)
        p_pt = (x, pow(x, 4), Fraction(1, 1))
        b_pt = (z, pow(z, 4), Fraction(1, 1))
        m_sl = fdiv(b_pt[1] - p_pt[1], z - x)
        e_vec = (Fraction(1, 1), m_sl, Fraction(0, 1))
        check(metric_num(m_sl, p_pt[0], p_pt[1]) == vsq(p_pt) * vsq(e_vec) - pow(dot(p_pt, e_vec), 2),
              "metric_num")
        for o_pt, k_pt, r_val in ((p_pt, b_pt, x), (b_pt, p_pt, z)):
            n_vec = (-4 * pow(r_val, 3), Fraction(1, 1), 3 * pow(r_val, 4))
            w_tan = vsub(k_pt, vmul(fdiv(dot(o_pt, k_pt), vsq(o_pt)), o_pt))
            expected_sq = fdiv(pow(dot(w_tan, n_vec), 2), vsq(w_tan) * vsq(n_vec))
            delta = k_pt[1] - o_pt[1] - 4 * pow(r_val, 3) * (k_pt[0] - r_val)
            q_sq_factor = vsq(o_pt)
            actual_sq = fdiv(q_sq_factor * delta * delta, vsq(cross(o_pt, k_pt)) * vsq(n_vec))
            check(expected_sq == actual_sq and actual_sq > 0, "grazing_errata")
            cnt += 1

    # Explicit errata countertest on F(x) = x^2 from x = 0 to x = h: exact sin^2 = h^2 over (1 + h^2).
    h_ex = Fraction(1, 5)
    p0 = (Fraction(0, 1), Fraction(0, 1), Fraction(1, 1))
    p1 = (h_ex, h_ex * h_ex, Fraction(1, 1))
    n0 = (Fraction(0, 1), Fraction(1, 1), Fraction(0, 1))
    exact_sq = fdiv(vsq(p0) * pow(h_ex * h_ex, 2), vsq(cross(p0, p1)) * vsq(n0))
    wrong_sq = fdiv((1 + vsq(p0)) * pow(h_ex * h_ex, 2), vsq(cross(p0, p1)) * vsq(n0))
    check(exact_sq == fdiv(h_ex * h_ex, 1 + h_ex * h_ex) and wrong_sq == 2 * exact_sq, "grazing_countertest")
    return cnt


def laurent_derive(poly_dict, a):
    # d over dx of exp(-a over x) * sum c_j * x^j as sparse Laurent map.
    out = {}
    for j, coeff in poly_dict.items():
        out[j - 1] = out.get(j - 1, Fraction(0, 1)) + j * coeff
        out[j - 2] = out.get(j - 2, Fraction(0, 1)) + a * coeff
    return {j: c for j, c in out.items() if c}


def check_monotone_and_ang_mom():
    a = Fraction(1, 8)
    prof = {2: Fraction(1, 1)}
    for _ in range(3):
        prof = laurent_derive(prof, a)
    check(prof == {-4: pow(a, 3)}, "monotone_profile")

    n_curv = 0
    for i in range(1, 9):
        z = Fraction(i, 9)
        for j in range(1, 5):
            h_step = Fraction(j, 13)
            l_step = fdiv(z, 1 + j)
            l_sl = fdiv(pow(z, 4) - pow(z - l_step, 4), l_step)
            h_sl = fdiv(pow(z + h_step, 4) - pow(z, 4), h_step)
            norm_in = fdiv(h_sl - 4 * pow(z, 3), h_step)
            norm_out = fdiv(4 * pow(z, 3) - l_sl, l_step)
            check(norm_out < 6 * z * z < norm_in, "weighted_curvature")
            n_curv += 1

    # Horizontal angular momentum U x V_U invariance under free flight and radial-graph reflection.
    n_rot = 0
    for i in range(1, 9):
        u_pos = (Fraction(i, 1), Fraction(i + 1, 1), Fraction(2 - i, 1))
        v_vel = (Fraction(3 - i, 1), Fraction(i - 1, 1), Fraction(1, 1))
        step_dt, imp = Fraction(2, 7), Fraction(-5, 13)
        u_next = vsub(u_pos, vmul(-step_dt, v_vel))
        v_next = vsub(v_vel, vmul(-imp, u_next))
        check(cross(u_pos, v_vel) == cross(u_next, v_next), "horizontal_ang_mom")
        n_rot += 1
    return (n_curv, n_rot)


def time_regime(residual):
    return "infinite" if residual == 0 else "finite"


def check_lifts_bisectors_and_ballard():
    def cs_rat(t_val):
        den = 1 + t_val * t_val
        return (fdiv(1 - t_val * t_val, den), fdiv(2 * t_val, den))

    n_lift = 0
    for i in range(1, 8):
        r_ang = Fraction(i + 5, 8)
        u_ang = Fraction(i, 20)
        ca, sa = cs_rat(r_ang)
        cd, sd = cs_rat(u_ang)
        cb, sb = ca * cd + sa * sd, sa * cd - ca * sd
        rad = Fraction(5, 3)
        p0 = (fdiv(rad, sa), Fraction(0, 1))
        v0 = (ca, sa)
        p1 = (fdiv(rad * cd, sb), fdiv(rad * sd, sb))
        dt = rad * (fdiv(cb, sb) - fdiv(ca, sa))
        check(sb > 0 and dt > 0, "lift_step")
        check(vsub(p1, p0) == vmul(dt, v0) and dot(p1, v0) - dot(p0, v0) == dt, "time_telescoping")
        n_lift += 1

    # Time-regime errata: alpha_1 = L (residual = 0) gives infinite time; L < alpha_1 < pi gives finite time.
    for i in (2, 8, 64, 512):
        c_v, s_v = cs_rat(Fraction(1, i))
        cot_v = fdiv(c_v, s_v)
        check(cot_v == Fraction(i * i - 1, 2 * i) and cot_v > Fraction(i, 2) - 1, "cot_growth")
    check(time_regime(Fraction(0, 1)) == "infinite" and time_regime(Fraction(1, 3)) == "finite",
          "time_class_errata")

    # Signed first variation at exact gnomonic bisector: pullback metric diag(1, 25 over 16) at (3 over 4, 0).
    k_met = Fraction(25, 16)

    def slope_norm(s_par):
        den = 1 - s_par * s_par
        return (fdiv(2 * s_par, Fraction(5, 4) * den), fdiv(1 + s_par * s_par, den))

    n_bis = 0
    for i in range(1, 7):
        l_s, nl = slope_norm(Fraction(i, 16))
        h_s, nh = slope_norm(Fraction(i + 2, 16))
        bis_slope = fdiv(h_s * nl + l_s * nh, nl + nh)
        for sgn in (-1, 0, 1):
            m_test = bis_slope + sgn * fdiv(h_s - l_s, Fraction(7, 1))
            first_v = fdiv(1 + k_met * m_test * h_s, nh) - fdiv(1 + k_met * m_test * l_s, nl)
            check((1 if first_v > 0 else (-1 if first_v < 0 else 0)) == sgn, "bisector_first_var")
            n_bis += 1

    # Ballard geodesic contact-reaction positivity: phi_lead < 0 forces c > 0 in the Taylor leading term.
    for j_ord in range(0, 6):
        grad_sq = Fraction(5 + j_ord, 3)
        phi_lead = Fraction(-(j_ord + 1), 7)
        c_react = fdiv(-phi_lead * (j_ord + 1) * (j_ord + 2), grad_sq)
        check(c_react > 0 and fdiv(-c_react * grad_sq, (j_ord + 1) * (j_ord + 2)) == phi_lead,
              "ballard_reaction")
    return (n_lift, n_bis)


def check_core():
    r1 = check_phase_boxes()
    r2 = check_secants()
    r3 = check_twist_and_gram()
    r4 = check_grazing_errata()
    r5 = check_monotone_and_ang_mom()
    r6 = check_lifts_bisectors_and_ballard()
    return (r1, r2, r3, r4, r5, r6)


MUTANTS = (
    ("w_lo = 8 * (4 * a_lo - c_hi)", "w_lo = 4 * (4 * a_lo - c_hi)", "pi_bracket"),
    ("p_lo = a + min(sign * w_lo * d, sign * w_hi * d)",
     "p_lo = a + min(-sign * w_lo * d, -sign * w_hi * d)", "phase_barriers"),
    ("curv_floor = a * a * (1 - d) - 14 * a * d - 49 * d",
     "curv_floor = a * a * (1 - d) - 7 * a * d - 49 * d", "curvature_margin"),
    ("tail_err = Fraction(5, t_min - 1) + 7 * e_hi * e_hi",
     "tail_err = Fraction(5, t_min) + 7 * e_hi * e_hi", "tail_error"),
    ("h_s = fdiv(q * t, t - 1) - fdiv(t - 1, t)",
     "h_s = fdiv(q * t, t - 1) + fdiv(t - 1, t)", "secants_h"),
    ("l_s = fdiv(t + 1, t) - fdiv(t, q * (t + 1))",
     "l_s = fdiv(t + 1, t) - fdiv(t * q, t + 1)", "secants_l"),
    ("return -dot(x_tan, u) * dot(y_tan, u)", "return dot(x_tan, u) * dot(y_tan, u)", "twist_sign"),
    ("check(dot((Fraction(1, 1), 2 * x_p, Fraction(0, 1)), u_c)",
     "check(dot((Fraction(1, 1), 2 * y_p, Fraction(0, 1)), u_c)", "convex_twist"),
    ("return 1 + m * m + (x * m - y) * (x * m - y)",
     "return 1 + m * m + (x * m + y) * (x * m + y)", "metric_num"),
    ("q_sq_factor = vsq(o_pt)", "q_sq_factor = 1 + vsq(o_pt)", "grazing_errata"),
    ("out[j - 2] = out.get(j - 2, Fraction(0, 1)) + a * coeff",
     "out[j - 2] = out.get(j - 2, Fraction(0, 1)) - a * coeff", "monotone_profile"),
    ("norm_out = fdiv(4 * pow(z, 3) - l_sl, l_step)",
     "norm_out = fdiv(4 * pow(z, 3) + l_sl, l_step)", "weighted_curvature"),
    ("cb, sb = ca * cd + sa * sd, sa * cd - ca * sd",
     "cb, sb = ca * cd + sa * sd, sa * cd + ca * sd", "time_telescoping"),
    ("dt = rad * (fdiv(cb, sb) - fdiv(ca, sa))",
     "dt = rad * (fdiv(ca, sa) - fdiv(cb, sb))", "lift_step"),
    ('return "infinite" if residual == 0 else "finite"',
     'return "infinite" if residual != 0 else "finite"', "time_class_errata"),
    ("bis_slope = fdiv(h_s * nl + l_s * nh, nl + nh)",
     "bis_slope = fdiv(h_s * nh + l_s * nl, nl + nh)", "bisector_first_var"),
    ("v_next = vsub(v_vel, vmul(-imp, u_next))",
     "v_next = vsub(v_vel, vmul(-imp, u_pos))", "horizontal_ang_mom"),
)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if len(sys.argv) == 2 and sys.argv[1] == "--probe":
        try:
            check_core()
        except ValueError as exc:
            print(str(exc))
            return 19
        return 0
    check(len(sys.argv) == 1, "bad_args")
    res = check_core()
    src = pathlib.Path(__file__).read_bytes().decode("ascii")
    sep = chr(10) + "MUTANTS = ("
    head, tail = src.split(sep, 1)
    flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
    killed = 0
    with tempfile.TemporaryDirectory() as tmp:
        for idx, (old, new, expected_tag) in enumerate(MUTANTS):
            check(head.count(old) == 1 and old != new, "anchor_" + str(idx))
            mut = head.replace(old, new) + sep + tail
            f = pathlib.Path(tmp).joinpath("m" + str(idx) + ".py")
            f.write_bytes(mut.encode("ascii"))
            r = subprocess.run([sys.executable] + flags + [os.fspath(f), "--probe"],
                               capture_output=True, timeout=60)
            want = ("CHECK:" + expected_tag + chr(10)).encode("ascii")
            check((r.returncode, r.stdout, r.stderr) == (19, want, b""), "survivor_" + str(idx))
            killed += 1
    print("Bialy-Mironov ICM 2026 Q9.7(3) phase-box + errata OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
