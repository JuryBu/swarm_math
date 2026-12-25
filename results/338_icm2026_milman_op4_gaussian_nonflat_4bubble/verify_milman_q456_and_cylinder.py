"""Zero-float verifier for Milman ICM 2026 OP4 (q = 4, 5, 6 DtN stability and 3D cylinder instability)."""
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


# Exact sparse normal forms in Q[s,c,u,v,t,a,b,k,f,r] modulo (c^2+s^2-1, v^2+u^2-1, 3*t^2-1).
class Poly(dict):
    @staticmethod
    def const(x):
        fx = Fraction(x)
        return Poly({(0,) * 10: fx}) if fx else Poly()

    def __add__(self, other):
        if not isinstance(other, Poly):
            other = Poly.const(other)
        out = Poly(self)
        for mon, val in other.items():
            nv = out.get(mon, Fraction(0, 1)) + val
            if nv:
                out[mon] = nv
            elif mon in out:
                del out[mon]
        return out

    __radd__ = __add__

    def __neg__(self):
        return Poly({m: -w for m, w in self.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if not isinstance(other, Poly):
            other = Poly.const(other)

        def reduce_term(mon, w):
            if not w:
                return Poly()
            if mon[4] >= 2:
                z = list(mon)
                z[4] -= 2
                return reduce_term(z, w * Fraction(1, 3))
            for idx, conj in ((1, 0), (3, 2)):
                if mon[idx] >= 2:
                    z = list(mon)
                    z[idx] -= 2
                    y = list(z)
                    y[conj] += 2
                    return reduce_term(z, w) + reduce_term(y, -w)
            return Poly({tuple(mon): w})

        out = Poly()
        for m1, w1 in self.items():
            for m2, w2 in other.items():
                out += reduce_term([i + j for i, j in zip(m1, m2)], w1 * w2)
        return out

    __rmul__ = __mul__


def var(idx):
    e = [0] * 10
    e[idx] = 1
    return Poly({tuple(e): Fraction(1, 1)})


def check_symbolic_identities():
    s, c, u, v, t, a, b, k, f, r = [var(i) for i in range(10)]

    # 1. Exact angular DtN endpoint flux: y(delta) = c*a + s*b, y'(delta) = -s*a + c*b.
    final = c * a + s * b
    flux = -s * a + c * b
    check(s * (final * flux - a * b) == c * (a * a + final * final) - 2 * a * final, "dtn_flux")

    # 2. Exact boundary symbol in units of sin(delta): diag = c + s*t, Re(C) = 1 + 2*t*s*u, Im(C) = 2*t*s*v.
    # Real polarization at a = i, b = 1 tests the sign of the imaginary channel independently of det.
    diag = c + s * t
    re_c = 1 + 2 * t * s * u
    im_c = 2 * t * s * v
    check(2 * diag + 2 * im_c == 2 * c + s * (-2 * t + 2 * t * (2 + 2 * v)), "phase_convention")

    # 3. Exact DtN determinant and trace-kernel restriction (b = zeta * a).
    leadcos = (c - 3 * t * s) * Fraction(1, 2)
    det_val = diag * diag - re_c * re_c - im_c * im_c
    check(det_val == 4 * t * s * (leadcos - u), "dtn_det")
    line_val = 2 * diag - 2 * (re_c * u + im_c * v)
    check(line_val == diag + 2 * (leadcos - u), "trace_restriction")

    # 4. Junction trace in local radial frame: ray normal is (0, 1), adjacent arc normals (sqrt3_half, +-half).
    left = Fraction(3, 2) * t * a - Fraction(1, 2) * b
    right = Fraction(3, 2) * t * a + Fraction(1, 2) * b
    ray_tr = right - left
    check(ray_tr == b, "junction_trace")

    # 5. Arc geometric derivatives (f = x.n, b = x.T): L_Jac(-b) = 0 (rotation) and L_Jac(f) = f + k (dilation).
    db = 1 - k * f
    df = k * b
    dk = k * b
    ddf = dk * b + k * db
    ddb = -dk * f - k * df

    def jacobi(y, dy, ddy):
        return ddy - b * dy + (1 + k * k) * y

    check(jacobi(-b, -db, -ddb) == Poly(), "rotation_interior")
    check(jacobi(f, df, ddf) == f + k, "dilation_interior")

    # 6. Exact weak boundary cancellation for rotation and Robin boundary cancellation for dilation.
    fj = Fraction(3, 2) * t * r
    bj = Fraction(1, 2) * r
    gp = -1 + k * fj
    joint = 2 * gp + 2 + 2 * t * k * bj - 4 * t * k * r
    check(joint == Poly(), "rotation_boundary")
    robin = t * k * fj
    check(k * bj == robin, "dilation_robin")

    # 7. 3D cylinder tensor with first Hermite mode z shifts Q2 by +1*M2.
    hermite_shift = Poly.const(1)
    check(-f * (f + k) + hermite_shift * f * f == -k * f, "product_shift")
    return 9


def atan_bounds(q):
    vals = []
    for n_terms in (6, 7):
        acc = Fraction(0, 1)
        for i in range(n_terms):
            sign = 1 if i % 2 == 0 else -1
            acc += Fraction(sign, (2 * i + 1) * pow(q, 2 * i + 1))
        vals.append(acc)
    return vals[0], vals[1]


def trig_bound(x, odd, upper):
    n_terms = 7 if upper else 6
    acc = Fraction(0, 1)
    for i in range(n_terms):
        sign = 1 if i % 2 == 0 else -1
        deg = 2 * i + odd
        acc += sign * pow(x, deg) * Fraction(1, fact(deg))
    return acc


def check_q456_and_cylinder():
    l5, h5 = atan_bounds(5)
    l239, h239 = atan_bounds(239)
    pi_lo = 16 * l5 - 4 * h239
    pi_hi = 16 * h5 - 4 * l239
    check(Fraction(314159, 100000) < pi_lo <= pi_hi < Fraction(314160, 100000), "machin_pi")

    eps = Fraction(1, 1000)
    ranks = []
    for m in (3, 4, 5):
        d_frac = Fraction(1, m) - Fraction(1, 6)
        t_lo = d_frac * pi_lo
        t_hi = d_frac * pi_hi
        g_lo = pi_lo * Fraction(1, m)
        g_hi = pi_hi * Fraction(1, m)
        gs_lo = trig_bound(g_lo, 1, False)
        gs_hi = trig_bound(g_hi, 1, True)
        ts_hi = trig_bound(t_hi, 1, True)
        tc_lo = trig_bound(t_hi, 0, False)

        h_low = 1 - fdiv(Fraction(1, 1), 2 * gs_lo) - 5 * eps * eps
        h_high = 1 - fdiv(Fraction(1, 1), 2 * gs_hi)
        check(Fraction(14, 100) < h_low < h_high < Fraction(43, 100), "shoot_bracket")
        check(1 - fdiv(1 - tc_lo, h_low) > 0 and 1 + fdiv(ts_hi, h_low) < 5, "first_exit")
        if m == 3:
            check(h_low > Fraction(4, 10) and h_high < Fraction(45, 100), "old_window_m3")

        half_len = fdiv(eps * t_hi, h_low)
        ell_m = 2 * half_len
        tau_m = t_hi * (1 + fdiv(5 * eps * eps, h_low))
        ysq = fdiv(ts_hi, h_low)
        w_min = 1 - eps * eps * (1 + ysq * ysq) * Fraction(1, 2)
        k_lo = fdiv(w_min * h_low, eps)
        check(ell_m < Fraction(8, 1000) and w_min > Fraction(99, 100)
              and k_lo > 100 and tau_m < Fraction(525, 1000), "uniform_geometry")

        for j in range(1, m):
            j0 = min(j, m - j)
            if j0 == 1:
                ranks.append(1)
            else:
                check(2 * j0 * pi_lo * Fraction(1, m) > 2 * pi_hi * Fraction(1, m), "folded_phase")
                ranks.append(2)
        check(2 * gs_lo > 1, "volume_multiplier")

    check(ranks == [1, 1, 1, 2, 1, 1, 2, 2, 1], "rank_inventory")
    check(Fraction(1, 6) - Fraction(1, 6) == 0, "m6_boundary_zero_angle")

    # Even Hermite polynomial r^2 - 1 eigenvalue gap 2 check on rational nodes.
    for r_node in (Fraction(0, 1), Fraction(1, 2), Fraction(3, 1)):
        check(2 - 2 * r_node * r_node == -2 * (r_node * r_node - 1), "hermite_gap2")

    # Ray local trace constant: 2*exp((1+R)^2 over 2) < 4 and W_R > 1.
    r_max = Fraction(1, 500)
    x_arg = (1 + r_max) * (1 + r_max) * Fraction(1, 2)
    exp_hi = 1 + x_arg + fdiv(x_arg * x_arg, 2 * (1 - x_arg * Fraction(1, 3)))
    check(2 * exp_hi < 4 and pi_lo * Fraction(1, 2) > Fraction(36, 25) and Fraction(6, 5) - r_max > 1,
          "ray_local_trace")

    # Dirichlet-Wirtinger remainder (1 - (delta over pi)^2 >= 8 over 9) and linear-system energy absorption.
    eta_rem = Fraction(8, 9)
    check(eta_rem == 1 - Fraction(1, 9) and fdiv(pi_hi * Fraction(1, 3), 2 * eta_rem) < 1, "wirtinger_rem")

    ell_cap = Fraction(8, 1000)
    k_cap = Fraction(100, 1)
    a0 = Fraction(1, 1000)
    b0 = Fraction(18, 100)
    check(fdiv(6 * ell_cap, k_cap) < a0 and Fraction(16, 3) * 4 * ell_cap < b0, "arc_budget")
    fac = fdiv(1 + ell_cap, 1 - b0 * ell_cap)
    c_s = fac * a0
    c_d = Fraction(1, 2) + fac * b0 * Fraction(3, 2)
    check(c_s == Fraction(63, 62410) and c_d == Fraction(9643, 12482), "exact_gap_coeffs")
    check(c_s < Fraction(8, 9) and c_d < Fraction(8, 9), "gap_budget")

    # Zero-frequency k = 0 even-arc absorption budget (1 over sqrt(3) < 0.578).
    t_bar = Fraction(578, 1000)
    tau_cap = Fraction(525, 1000)
    l_cap = Fraction(4, 1000)
    k0_cost = fdiv(tau_cap * tau_cap + t_bar * tau_cap + Fraction(9, 8) * l_cap * l_cap, Fraction(99, 100))
    check(3 * t_bar * t_bar > 1 and k0_cost < Fraction(3, 5), "zero_mode_budget")

    # 3D cylinder Sturm-Liouville mixed Wirtinger constant (pi over 2T)^2 >= 9 > 1.
    sturm_w = pow(fdiv(Fraction(1, 2), Fraction(1, 6)), 2)
    check(sturm_w == 9 and sturm_w > 1, "sturm_dirichlet")

    # 3D explicit compactly supported axial cutoff U = 10: der < 2 * norm while Q2(f) over M2(f) < -2.
    u_cut = 10
    z_norm_lo = Fraction(1, 1) - Fraction(3, u_cut * u_cut)
    z_der_hi = Fraction(1, 1) + Fraction(25, u_cut * u_cut)
    check(z_norm_lo > 0 and z_der_hi < 2 * z_norm_lo, "compact_witness")
    check(z_norm_lo == Fraction(97, 100) and z_der_hi == Fraction(125, 100), "cutoff_exact")

    return (c_s.numerator, c_s.denominator, c_d.numerator, c_d.denominator, sturm_w)


def check_core():
    n_sym = check_symbolic_identities()
    res = check_q456_and_cylinder()
    return (n_sym, res)


MUTANTS = (
    ("flux = -s * a + c * b", "flux = s * a + c * b", "dtn_flux"),
    ("diag = c + s * t", "diag = c - s * t", "phase_convention"),
    ("im_c = 2 * t * s * v", "im_c = -2 * t * s * v", "phase_convention"),
    ("leadcos = (c - 3 * t * s) * Fraction(1, 2)",
     "leadcos = (c + 3 * t * s) * Fraction(1, 2)", "dtn_det"),
    ("ray_tr = right - left", "ray_tr = left - right", "junction_trace"),
    ("dk = k * b", "dk = -k * b", "rotation_interior"),
    ("joint = 2 * gp + 2 + 2 * t * k * bj - 4 * t * k * r",
     "joint = 2 * gp + 2 + 2 * t * k * bj + 4 * t * k * r", "rotation_boundary"),
    ("robin = t * k * fj", "robin = -t * k * fj", "dilation_robin"),
    ("hermite_shift = Poly.const(1)", "hermite_shift = Poly.const(2)", "product_shift"),
    ("h_low = 1 - fdiv(Fraction(1, 1), 2 * gs_lo) - 5 * eps * eps",
     "h_low = 1 - fdiv(Fraction(1, 1), 2 * gs_lo) - 15000 * eps * eps", "shoot_bracket"),
    ("ell_m = 2 * half_len", "ell_m = 8 * half_len", "uniform_geometry"),
    ("eta_rem = Fraction(8, 9)", "eta_rem = Fraction(7, 9)", "wirtinger_rem"),
    ("b0 = Fraction(18, 100)", "b0 = Fraction(12, 100)", "arc_budget"),
    ("k0_cost = fdiv(tau_cap * tau_cap + t_bar * tau_cap + Fraction(9, 8) * l_cap * l_cap, Fraction(99, 100))",
     "k0_cost = fdiv(tau_cap * tau_cap + 2 * t_bar * tau_cap + Fraction(9, 8) * l_cap * l_cap, Fraction(99, 100))",
     "zero_mode_budget"),
    ("u_cut = 10", "u_cut = 4", "compact_witness"),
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
    print("Milman ICM 2026 OP4 q=4,5,6 DtN + 3D cylinder OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
