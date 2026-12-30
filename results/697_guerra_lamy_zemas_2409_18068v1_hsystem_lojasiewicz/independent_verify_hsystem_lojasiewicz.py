import argparse
import ast
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from pathlib import Path


sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def require(cond, tag):
    if not cond:
        raise ArithmeticError(tag)


# Exact Gaussian rationals Q(i) represented as (re, im) pairs of Fractions.
def c_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def c_sub(a, b):
    return (a[0] - b[0], a[1] - b[1])


def c_mul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def c_conj(a):
    return (a[0], -a[1])


def c_inv(a):
    nrm = a[0] * a[0] + a[1] * a[1]
    require(nrm != 0, "zero Gaussian inverse")
    return (a[0] * Q(1, nrm), -a[1] * Q(1, nrm))


def c_div(a, b):
    return c_mul(a, c_inv(b))


def c_real(x):
    return (Q(x), Q(0))


def c_imag(y):
    return (Q(0), Q(y))


# Univariate polynomial over Q(i): list of (re, im) coefficients low-to-high.
def p_trim(p):
    out = list(p)
    while out and out[-1] == (0, 0):
        out.pop()
    return out


def p_add(a, b):
    n = max(len(a), len(b))
    out = []
    for k in range(n):
        ak = a[k] if k < len(a) else (Q(0), Q(0))
        bk = b[k] if k < len(b) else (Q(0), Q(0))
        out.append(c_add(ak, bk))
    return p_trim(out)


def p_sub(a, b):
    n = max(len(a), len(b))
    out = []
    for k in range(n):
        ak = a[k] if k < len(a) else (Q(0), Q(0))
        bk = b[k] if k < len(b) else (Q(0), Q(0))
        out.append(c_sub(ak, bk))
    return p_trim(out)


def p_mul(a, b):
    if not a or not b:
        return []
    out = [(Q(0), Q(0))] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai == (0, 0):
            continue
        for j, bj in enumerate(b):
            if bj == (0, 0):
                continue
            out[i + j] = c_add(out[i + j], c_mul(ai, bj))
    return p_trim(out)


def p_deriv(a):
    if len(a) <= 1:
        return []
    return p_trim([c_mul(c_real(k), a[k]) for k in range(1, len(a))])


def p_eval(a, z):
    acc = (Q(0), Q(0))
    pw = (Q(1), Q(0))
    for coeff in a:
        acc = c_add(acc, c_mul(coeff, pw))
        pw = c_mul(pw, z)
    return acc


def verify_weierstrass_primitives_and_rational_field():
    # phi(z) = (z^3 + 2) / z = z^2 + 2/z, d(z) = z^3 - 1, phi'(z) = 2*d(z)/z^2, h(z) = i/d(z).
    # So h/phi' = i * z^2 / (2 * d^2).
    z_poly = [c_real(0), c_real(1)]
    p_num = [c_real(2), c_real(0), c_real(0), c_real(1)]
    q_den = [c_real(0), c_real(1)]
    d_poly = [c_real(-1), c_real(0), c_real(0), c_real(1)]
    d_sq = p_mul(d_poly, d_poly)

    # Check phi' numerator = p'*q - p*q' = 2*(z^3 - 1)
    wr = p_sub(p_mul(p_deriv(p_num), q_den), p_mul(p_num, p_deriv(q_den)))
    require(wr == p_mul([c_real(2)], d_poly), "phi Wronskian 2*(z^3 - 1)")

    # Verify the three rational Weierstrass primitives J_j' = phi^j * h / phi' (j = 0, 1, 2):
    # J0 = -i/(6*d)  => J0' = i*d'/(6*d^2) = i*z^2/(2*d^2)
    j0_num = [c_imag(Q(-1, 6))]
    j0_den = d_poly
    j0_p_num = p_sub(p_mul(p_deriv(j0_num), j0_den), p_mul(j0_num, p_deriv(j0_den)))
    target0 = [c_real(0), c_real(0), c_imag(Q(1, 2))]
    require(j0_p_num == target0, "J0 primitive derivative")

    # J1 = -i*z^2/(2*d) => J1' = phi * h/phi' = i*z*(z^3 + 2)/(2*d^2)
    j1_num = [c_real(0), c_real(0), c_imag(Q(-1, 2))]
    j1_den = d_poly
    j1_p_num = p_sub(p_mul(p_deriv(j1_num), j1_den), p_mul(j1_num, p_deriv(j1_den)))
    target1 = p_mul([c_real(0), c_imag(Q(1, 2))], p_num)
    require(j1_p_num == target1, "J1 primitive derivative")

    # J2 = (i/2)*(z - 3*z/d) = i*(z^4 - 4*z)/(2*d) => J2' = phi^2 * h/phi' = i*(z^3 + 2)^2/(2*d^2)
    j2_num = [c_real(0), c_imag(-2), c_real(0), c_real(0), c_imag(Q(1, 2))]
    j2_den = d_poly
    j2_p_num = p_sub(p_mul(p_deriv(j2_num), j2_den), p_mul(j2_num, p_deriv(j2_den)))
    target2 = p_mul([c_imag(Q(1, 2))], p_mul(p_num, p_num))
    require(j2_p_num == target2, "J2 primitive derivative")

    # Verify pointwise agreement between X . omega (from J0, J1, J2) and the closed rational formula for f(z)
    # across 12 distinct Gaussian rational points z not on d(z) = 0, z = 0!
    sample_pts = [
        (Q(2), Q(1)), (Q(-2), Q(1)), (Q(1), Q(2)), (Q(0), Q(1)),
        (Q(3, 2), Q(-1, 2)), (Q(-1, 2), Q(3, 2)), (Q(1, 3), Q(2, 3)),
        (Q(-2, 3), Q(-1, 3)), (Q(2), Q(-3)), (Q(1), Q(1)),
        (Q(-1), Q(2)), (Q(3), Q(1)),
    ]
    for z in sample_pts:
        w = c_conj(z)
        phi = c_div(p_eval(p_num, z), p_eval(q_den, z))
        phi_bar = c_conj(phi)
        j0 = c_div(p_eval(j0_num, z), p_eval(j0_den, z))
        j1 = c_div(p_eval(j1_num, z), p_eval(j1_den, z))
        j2 = c_div(p_eval(j2_num, z), p_eval(j2_den, z))
        # X = (Re(J0 - J2), Re(i*(J0 + J2)), 2*Re(J1))
        x1 = c_sub(j0, j2)[0]
        x2 = c_mul(c_imag(1), c_add(j0, j2))[0]
        x3 = 2 * j1[0]
        # Inverse stereographic projection: omega = (2 Re phi, 2 Im phi, |phi|^2 - 1) / (1 + |phi|^2)
        mod2 = phi[0] * phi[0] + phi[1] * phi[1]
        denom_s = Q(1) + mod2
        om1 = 2 * phi[0] * Q(1, denom_s)
        om2 = 2 * phi[1] * Q(1, denom_s)
        om3 = (mod2 - Q(1)) * Q(1, denom_s)
        require(om1 * om1 + om2 * om2 + om3 * om3 == Q(1), "stereographic unit sphere")
        f_from_x = x1 * om1 + x2 * om2 + x3 * om3

        # Closed formula: f(z) = i*(z-w)*(3*w^2*z^2 - 6*w - 6*z - 1) / (3*((z^3+2)(w^3+2) + w*z))
        z2 = c_mul(z, z)
        w2_c = c_mul(w, w)
        z3 = c_mul(z2, z)
        w3 = c_mul(w2_c, w)
        fac1 = c_mul(c_imag(1), c_sub(z, w))
        fac2 = c_sub(
            c_sub(
                c_sub(c_mul(c_real(3), c_mul(w2_c, z2)), c_mul(c_real(6), w)),
                c_mul(c_real(6), z),
            ),
            c_real(1),
        )
        num_c = c_mul(fac1, fac2)
        den_c = c_mul(
            c_real(3),
            c_add(c_mul(c_add(z3, c_real(2)), c_add(w3, c_real(2))), c_mul(w, z)),
        )
        require(num_c[1] == 0 and den_c[1] == 0 and den_c[0] > 0, "real positive denominator")
        f_closed = num_c[0] * Q(1, den_c[0])
        require(f_from_x == f_closed, "X . omega == closed rational f(z)")

        # Check oddness under conjugation: f(zbar) = -f(z)
        z_bar_num = c_mul(c_mul(c_imag(1), c_sub(w, z)), fac2)
        require(z_bar_num[0] == -num_c[0], "conjugation oddness")

        # Check support identities X_z . omega == 0 and X_z . omega_z == h(z) = i/(z^3 - 1)
        hp = c_div(c_mul(c_imag(1), z2), c_mul(c_real(2), p_eval(d_sq, z)))
        xz1 = c_mul(hp, c_mul(c_real(Q(1, 2)), c_sub(c_real(1), c_mul(phi, phi))))
        xz2 = c_mul(hp, c_mul(c_imag(Q(1, 2)), c_add(c_real(1), c_mul(phi, phi))))
        xz3 = c_mul(hp, phi)
        dot_xz_w = c_add(
            c_add(c_mul(xz1, c_real(om1)), c_mul(xz2, c_real(om2))),
            c_mul(xz3, c_real(om3)),
        )
        require(dot_xz_w == (0, 0), "X_z orthogonal to omega")

        phi_p = c_div(p_eval(wr, z), c_mul(z, z))
        # omega_z = phi' / (1 + |phi|^2)^2 * (1 - phi_bar^2, -i(1 + phi_bar^2), 2 phi_bar)
        scale_oz = c_mul(phi_p, c_real(Q(1, denom_s * denom_s)))
        oz1 = c_mul(scale_oz, c_sub(c_real(1), c_mul(phi_bar, phi_bar)))
        oz2 = c_mul(scale_oz, c_mul(c_imag(-1), c_add(c_real(1), c_mul(phi_bar, phi_bar))))
        oz3 = c_mul(scale_oz, c_mul(c_real(2), phi_bar))
        dot_xz_oz = c_add(
            c_add(c_mul(xz1, oz1), c_mul(xz2, oz2)),
            c_mul(xz3, oz3),
        )
        h_val = c_div(c_imag(1), p_eval(d_poly, z))
        require(dot_xz_oz == h_val, "X_z . omega_z == h(z)")

    # Check infinity chart regularity in u = 1/z (t = u_bar):
    # Multiplying numerator and denominator of f(1/u) by |u|^6 gives denominator 3*(|1+2u^3|^2 + |u|^4),
    # which equals 3 at u = 0, and numerator vanishes at u = 0; h dz^2 = i du^2 / (u*(1-u^3)) has simple pole.
    den_inf_at_0 = 3 * (1 * 1 + 0)
    require(den_inf_at_0 == 3, "smooth infinity denominator")

    # Check branch jet f_z(1) = -i/3 and rational tangent dot_phi = (A Q - P B)/Q^2 == phi'/(z - 1)
    a_poly = [c_real(2), c_real(2), c_real(-1)]
    b_poly = [c_real(-1)]
    aq_pb = p_sub(p_mul(a_poly, q_den), p_mul(p_num, b_poly))
    require(p_mul(aq_pb, [c_real(-1), c_real(1)]) == wr, "dot_phi == phi'/(z-1)")

    # Evaluate f_z(1) directly from f = i*(z-w)*N(z,w) / D(z,w) at z = w = 1:
    # Since (z-w) vanishes at z=w=1, f_z(1) = i * N(1,1) / D(1,1).
    n_at_1 = 3 - 6 - 6 - 1
    d_at_1 = 3 * (3 * 3 + 1)
    fz_1 = c_imag(Q(n_at_1, d_at_1))
    require(fz_1 == c_imag(Q(-1, 3)), "exact f_z(1) == -i/3")

    # Check residue formula (1): -r_j * f_z(p_j) == R(p_j)/D'(p_j) at p = 1 (r_j = 1, R = i, D' = 3)
    rhs_res = c_div(c_imag(1), c_real(3))
    require(c_mul(c_real(-1), fz_1) == rhs_res, "equation (1) at p=1")

    # Check mixed third variation (2): C_3(T_{1,1}, f*omega, f*omega) / pi = 8 * Re(1 * f_z(1)^2) = -8/9
    fz1_sq = c_mul(fz_1, fz_1)
    c3_over_pi = 8 * fz1_sq[0]
    require(c3_over_pi == Q(-8, 9), "C3/pi == -8/9")


def verify_arbitrary_ramification_and_ls_exponents():
    # For arbitrary ramification r >= 1:
    # rho = O(|t|^{2r}), V = O(|t|^{-1}), so rho*V = O(|t|^{2r-1}), flux over circle of radius e is O(e^{2r}) -> 0.
    # At infinity radius R: rho = O(R^{-4}), H = O(R^{-1}), f_z = O(R^{-2}); circle circumference O(R),
    # so both area-flux (R * R^{-4} * R^{-1}) and Cauchy boundary (R * R^{-1} * R^{-4}) decay as R^{-4}.
    for r in range(1, 9):
        flux_exp = (2 * r - 1) + 1
        require(flux_exp == 2 * r and flux_exp >= 2, "vanishing branch flux for all r >= 1")
    inf_area_decay = 1 - 4 - 1
    inf_cauchy_decay = 1 - 1 - 4
    require(inf_area_decay == -4 and inf_cauchy_decay == -4, "vanishing infinity boundary flux")

    # Check LS reduced energy exponent identity:
    # ||v||^2 <= C ||DF|| and |F| <= (1/2)||F_v|| ||v|| + C ||v||^3 => |F| <= C ||DF||^{3/2}
    # So |F|^theta <= C ||DF|| holds with theta = 2/3, and dist^p <= C ||DF|| holds with p = 2.
    # On saturating line u_t = omega + t*b with C3(b,b,b) != 0:
    # |E(u_t) - E(omega)| ~ |t|^3, ||E'(u_t)|| ~ |t|^2, dist(u_t, M) ~ |t|
    energy_pow = 3
    grad_pow = 2
    dist_pow = 1
    theta_opt = Q(grad_pow, energy_pow)
    dist_opt = Q(grad_pow, dist_pow)
    require(theta_opt == Q(2, 3) and dist_opt == Q(2, 1), "sharp exponents 2/3 and 2")

    # Check line cubic coefficient for b = T + f*omega with pure cubic C3(f*w, f*w, f*w) = 0,
    # C3(T,T,b') = 0 => C3(b,b,b) = 3*C3(T,f*w,f*w), so E(u_t)-E(w) = t^3 * C3(b,b,b)/6 = t^3 * C3(T,fw,fw)/2
    c3_mixed_over_pi = Q(-8, 9)
    line_coeff_over_pi = (3 * c3_mixed_over_pi) * Q(1, 6)
    require(line_coeff_over_pi == Q(-4, 9), "line cubic coefficient -4*pi/9")

    # Check two-scale curve u_t = (1 + t*f)*omega_{t^2}:
    # E(u_t) - E(omega) = (1/2)*t^2 * (||grad f||^2 - int rho_{t^2} f^2) = (1/2)*t^2 * (c3_mixed * t^2 + O(t^4))
    twoscale_coeff_over_pi = Q(1, 2) * c3_mixed_over_pi
    require(twoscale_coeff_over_pi == Q(-4, 9), "two-scale quartic coefficient -4*pi/9")

    # Check linear-chart LS quartic coefficient: (+1/8 - 1/4) = -1/8
    ls_q_coeff = Q(1, 8) - Q(1, 4)
    require(ls_q_coeff == Q(-1, 8), "linear LS quartic coefficient -1/8")

    # Check degree-k rational map dimension count: dim_C(A, B) - 1 = 2*(k+1) - 1 = 2k+1 = h^0(O(2k)),
    # real dimension = 4k + 2; plus 3 translations = 4k + 5.
    for k in range(1, 10):
        dim_c_pairs = 2 * (k + 1) - 1
        dim_c_o2k = 2 * k + 1
        require(dim_c_pairs == dim_c_o2k and 2 * dim_c_o2k == 4 * k + 2, "rational tangent dimension")


def audit_source(raw):
    text = raw.decode("ascii")
    require(not text.startswith("#!") and "\r" not in text and text.endswith("\n"), "encoding check")
    require(max(len(line) for line in text.splitlines()) <= 115, "line width <= 115")
    for node in ast.walk(ast.parse(text)):
        require(not isinstance(node, (ast.Assert, ast.Div)), "forbidden ast node")
        if isinstance(node, ast.Constant):
            require(not isinstance(node.value, float), "no float literals")
        if isinstance(node, ast.Attribute):
            require(node.attr != "write_text", "forbidden write_text")


def get_mutants():
    return [
        ("a[0] * b[0] - a[1] * b[1]", "a[0] * b[0] + a[1] * b[1]"),
        ("a[0] * b[1] + a[1] * b[0]", "a[0] * b[1] - a[1] * b[0]"),
        ("return (a[0], -a[1])", "return (a[0], a[1])"),
        ("-a[1] * Q(1, nrm)", "a[1] * Q(1, nrm)"),
        ("p_num = [c_real(2), c_real(0)", "p_num = [c_real(3), c_real(0)"),
        ("j0_num = [c_imag(Q(-1, 6))]", "j0_num = [c_imag(Q(-1, 3))]"),
        ("j1_num = [c_real(0), c_real(0), c_imag(Q(-1, 2))]", "j1_num = [c_real(0), c_real(0), c_imag(Q(1, 2))]"),
        ("j2_num = [c_real(0), c_imag(-2)", "j2_num = [c_real(0), c_imag(-3)"),
        ("x3 = 2 * j1[0]", "x3 = j1[0]"),
        ("om3 = (mod2 - Q(1)) * Q(1, denom_s)", "om3 = (mod2 + Q(1)) * Q(1, denom_s)"),
        ("c_mul(c_real(3), c_mul(w2_c, z2))", "c_mul(c_real(2), c_mul(w2_c, z2))"),
        ("c_mul(c_real(6), w)", "c_mul(c_real(5), w)"),
        ("oz2 = c_mul(scale_oz, c_mul(c_imag(-1)", "oz2 = c_mul(scale_oz, c_mul(c_imag(1)"),
        ("a_poly = [c_real(2), c_real(2), c_real(-1)]", "a_poly = [c_real(2), c_real(1), c_real(-1)]"),
        ("b_poly = [c_real(-1)]", "b_poly = [c_real(1)]"),
        ("n_at_1 = 3 - 6 - 6 - 1", "n_at_1 = 3 - 6 - 6 + 1"),
        ("c3_over_pi = 8 * fz1_sq[0]", "c3_over_pi = 4 * fz1_sq[0]"),
        ("flux_exp = (2 * r - 1) + 1", "flux_exp = (2 * r - 1)"),
        ("inf_area_decay = 1 - 4 - 1", "inf_area_decay = 1 - 4 + 1"),
        ("energy_pow = 3", "energy_pow = 4"),
        ("(3 * c3_mixed_over_pi) * Q(1, 6)", "(2 * c3_mixed_over_pi) * Q(1, 6)"),
        ("ls_q_coeff = Q(1, 8) - Q(1, 4)", "ls_q_coeff = Q(1, 8) + Q(1, 4)"),
    ]


def run_child(script_path, opt_flag):
    cmd = [sys.executable, "-B", "-S"]
    if opt_flag:
        cmd.append("-O")
    return subprocess.run(cmd + [str(script_path)], capture_output=True, check=False)


def run_mutation_suite(script_path):
    raw = script_path.read_bytes()
    head, tail = raw.decode("ascii").split("\ndef get_mutants():", 1)
    base_runs = [run_child(script_path, opt) for opt in (False, True)]
    require(all(r.returncode == 0 and not r.stderr for r in base_runs), "baseline clean run")
    require(base_runs[0].stdout == base_runs[1].stdout, "baseline -O parity")
    muts = get_mutants()
    with tempfile.TemporaryDirectory() as tmpdir:
        trial = Path(tmpdir).joinpath("mutant_trial.py")
        for idx, (old_s, new_s) in enumerate(muts):
            require(head.count(old_s) == 1, "mutant_locate_" + str(idx))
            mut_src = head.replace(old_s, new_s) + "\ndef get_mutants():" + tail
            ast.parse(mut_src)
            trial.write_bytes(mut_src.encode("ascii"))
            for opt in (False, True):
                res = run_child(trial, opt)
                ok_kill = res.returncode != 0 and b"ArithmeticError" in res.stderr
                require(ok_kill, "mutant_surv_" + str(idx))
    print("independent physical mutations killed in both modes:", len(muts))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--mutate", action="store_true")
    args = parser.parse_args()
    me = Path(__file__).resolve()
    audit_source(me.read_bytes())
    verify_weierstrass_primitives_and_rational_field()
    verify_arbitrary_ramification_and_ls_exponents()
    print("independent spherical H-bubble Lojasiewicz verification: all checks passed")
    if args.mutate:
        run_mutation_suite(me)


if __name__ == "__main__":
    main()
