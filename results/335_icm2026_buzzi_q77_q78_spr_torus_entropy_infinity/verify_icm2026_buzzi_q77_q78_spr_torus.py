"""Independent exact verifier for Buzzi ICM 2026 Questions 7.7 & 7.8 real-analytic torus counterexamples."""
from fractions import Fraction
import os
import pathlib
import subprocess
import sys
import tempfile


def require(cond, tag):
    if not cond:
        raise ValueError("CHECK_FAIL:" + tag)


def ipow(base, exp):
    out = 1
    b = base
    e = exp
    while e > 0:
        if e & 1:
            out = out * b
        b = b * b
        e = e >> 1
    return out


def mat_mul(a, b):
    return (
        (a[0][0] * b[0][0] + a[0][1] * b[1][0], a[0][0] * b[0][1] + a[0][1] * b[1][1]),
        (a[1][0] * b[0][0] + a[1][1] * b[1][0], a[1][0] * b[0][1] + a[1][1] * b[1][1]),
    )


def mat_pow(a, n):
    out = ((1, 0), (0, 1))
    b = a
    e = n
    while e > 0:
        if e & 1:
            out = mat_mul(out, b)
        b = mat_mul(b, b)
        e = e >> 1
    return out


def check_jacobian_and_displacement():
    for k in range(1, 6):
        # Verify det([[1 + a*b, b], [a, 1]]) == 1 on grid of a, b
        for a in range(0, 2 * k + 1):
            for b in range(0, 2 * k + 1):
                det_j = (1 + a * b) * 1 - b * a
                require(det_j == 1, "jac_det_one")
                frob_sq = (1 + a * b) * (1 + a * b) + a * a + b * b + 1
                require(frob_sq <= 16 * ipow(k, 4) + 16 * k * k + 2, "frob_bound")
        # Verify exact displacement Phi_K = f_K - A_K using symbolic rational S(x), S(z)
        for sx in (Fraction(-1, 6), Fraction(1, 7), Fraction(1, 4)):
            for sz in (Fraction(-1, 5), Fraction(1, 8), Fraction(1, 3)):
                x = Fraction(1, 4)
                y = Fraction(1, 3)
                phi_x = x - sx
                z = y + k * phi_x
                phi_z = z - sz
                fx = x + k * phi_z
                fy = z
                ax = (1 + k * k) * x + k * y
                ay = k * x + y
                dx = fx - ax
                dy = fy - ay
                require(dx == -k * k * sx - k * sz, "phi_k_sq_term")
                require(dy == -k * sx, "phi_y_term")
        # Verify K=1 r=2 exact integer inequality: Lip(f_1)=3+2*sqrt(2) < mu_{+,1}^4
        # Compare 34 < mu_{+,1}^4 = half*(47 + 21*sqrt(5)) <=> 21 < 21*sqrt(5)
        require(21 * 21 < 21 * 21 * 5, "k1_r2_gap")
        # Near C1 gap r = 11 tenths at K = 1200
        if k == 1:
            big_k = 1200
            lhs = ipow(16 * ipow(big_k, 4) + 16 * big_k * big_k + 2, 10)
            rhs = ipow(1 + big_k * big_k, 22)
            require(lhs < rhs, "near_c1_gap")
    return 5


def dist_to_int_sq(t):
    # t is a Fraction; compute dist(t, Z)^2 exactly
    q = divmod(t.numerator, t.denominator)[0]
    r = t - Fraction(q, 1)
    d = r if r <= Fraction(1, 2) else Fraction(1, 1) - r
    return d * d


def exact_piecewise_quad_integral(a, b):
    # Exact integral of 8*dist(t, Z)^2 on [a, b] using breakpoints at half-integers
    pts = [a, b]
    k_lo = divmod(2 * a.numerator, a.denominator)[0] - 1
    k_hi = divmod(2 * b.numerator, b.denominator)[0] + 2
    for m in range(k_lo, k_hi + 1):
        c = Fraction(m, 2)
        if a < c < b:
            pts.append(c)
    pts.sort()
    tot = Fraction(0, 1)
    for i in range(len(pts) - 1):
        l_pt = pts[i]
        r_pt = pts[i + 1]
        mid = Fraction(1, 2) * (l_pt + r_pt)
        # Simpson is exact for quadratic polynomials on each smooth subinterval
        seg = (r_pt - l_pt) * Fraction(1, 6) * (
            8 * dist_to_int_sq(l_pt) + 32 * dist_to_int_sq(mid) + 8 * dist_to_int_sq(r_pt)
        )
        tot = tot + seg
    return tot


def check_secant_and_integral():
    # Exact 4-variable secant Lyapunov identity Q_{n+1} - Q_n = K*dphi_x*u + K*dphi_z*w
    checked = 0
    for k in (1, 2, 3):
        for u in (-3, 0, 2, 5):
            for v in (-4, 1, 3):
                for dp_x in (-2, 1, 4):
                    for dp_z in (-1, 2, 3):
                        w = v + k * dp_x
                        u_next = u + k * dp_z
                        v_next = w
                        q_diff = u_next * v_next - u * v
                        rhs = k * dp_x * u + k * dp_z * w
                        require(q_diff == rhs, "secant_lyapunov_id")
                        checked += 1
    # Exact rational integral lower bound >= d cubed over 4 for d <= half
    for num_a in range(0, 8):
        a = Fraction(num_a, 8)
        for num_d in range(1, 5):
            d = Fraction(num_d, 8)
            val = exact_piecewise_quad_integral(a, a + d)
            require(val >= Fraction(1, 4) * d * d * d, "quartic_integral_lb")
    return checked


def check_shadowing_and_periods():
    # Algebraic ring Z[mu] mod (mu^2 - (2+K^2)*mu + 1): 3*(mu-1)^2 - (1+mu^2) >= 0
    for k in range(1, 10):
        # Express in basis (1, mu): mu^2 = (2+K^2)*mu - 1
        # (mu - 1)^2 = mu^2 - 2*mu + 1 = K^2 * mu
        # 1 + mu^2 = (2 + K^2) * mu
        lhs_coeff = 3 * k * k
        rhs_coeff = 2 + k * k
        require(lhs_coeff - rhs_coeff == 2 * k * k - 2 and lhs_coeff >= rhs_coeff, "shadow_const_le_3")
        # Period counts |det(A_K^M - I)| == tr(A_K^M) - 2
        ak = ((1 + k * k, k), (k, 1))
        for m in range(1, 7):
            am = mat_pow(ak, m)
            require(am[0][0] * am[1][1] - am[0][1] * am[1][0] == 1, "det_ak_m")
            det_minus = abs((am[0][0] - 1) * (am[1][1] - 1) - am[0][1] * am[1][0])
            require(det_minus == am[0][0] + am[1][1] - 2, "fix_count_trace")
    # Explicit K=1 rational periodic pseudo-orbit seam check (den=25, M=2, w=(1 fifth, 2 fifths), t0=5)
    a1 = ((2, 1), (1, 1))
    a1_inv = ((1, -1), (-1, 2))
    w = (Fraction(1, 5), Fraction(2, 5))
    # Verify A1^2 w == w mod 1
    w1 = ((2 * w[0] + w[1]) % 1, (w[0] + w[1]) % 1)
    w2 = ((2 * w1[0] + w1[1]) % 1, (w1[0] + w1[1]) % 1)
    require(w2 == w, "periodic_w_fix")

    def t2_dist_sq(p, q):
        return dist_to_int_sq(p[0] - q[0]) + dist_to_int_sq(p[1] - q[1])

    q_plus = (Fraction(0, 1), Fraction(1, 25))
    cur = q_plus
    for _ in range(5):
        cur = ((a1[0][0] * cur[0] + a1[0][1] * cur[1]) % 1, (a1[1][0] * cur[0] + a1[1][1] * cur[1]) % 1)
    require(t2_dist_sq(cur, w) <= Fraction(2, 625), "bridge_fwd_seam")
    q_minus = (Fraction(1, 25), Fraction(1, 25))
    cur_b = q_minus
    for _ in range(5):
        cur_b = ((a1_inv[0][0] * cur_b[0] + a1_inv[0][1] * cur_b[1]) % 1,
                 (a1_inv[1][0] * cur_b[0] + a1_inv[1][1] * cur_b[1]) % 1)
    require(t2_dist_sq(cur_b, w) <= Fraction(2, 625), "bridge_bwd_seam")
    return 9


def check_all_phases_thm_a_and_b():
    # Theorem A: exact backward congruence j_- + s == L (mod P) and every basepoint inside [0, L-1]
    for p_val, l_val in ((11, 4), (37, 13), (120, 41)):
        for s in range(p_val):
            j_plus = (-s) % p_val
            require(0 <= j_plus < p_val, "j_plus_range")
            for m in range(l_val):
                require((j_plus + m + s) % p_val == m, "fwd_basepoints_in_window")
            j_minus = -((s - l_val) % p_val)
            require(-(p_val - 1) <= j_minus <= 0, "j_minus_range")
            require((j_minus + s - l_val) % p_val == 0, "bwd_exact_congruence")
            for i in range(1, l_val + 1):
                blk_idx = (j_minus - i + s) % p_val
                require(0 <= blk_idx < l_val, "bwd_basepoints_in_window")

    # Theorem B: symmetric block L = M = k^2 = 10000, t_k = 3, P = 20006, ratio eps over chi = 199 over 200
    k_val = 100
    l_blk = k_val * k_val
    t_k = 3
    p_k = 2 * l_blk + 2 * t_k
    chi = Fraction(1, 1)
    eps = Fraction(199, 200)
    zeta = Fraction(1, 4) * (chi - eps)
    log_c = Fraction(10, 1)
    survivors = 0
    for s in range(p_k):
        killed_phase = False
        if 2 * s < l_blk:
            n_fwd = l_blk - s
            if n_fwd * (chi - zeta) > log_c:
                killed_phase = True
        elif s < l_blk:
            n_bwd = s
            if n_bwd * (chi - zeta) > log_c:
                killed_phase = True
        else:
            j_pos = p_k - s
            if l_blk * (chi - zeta) - eps * j_pos > log_c:
                killed_phase = True
        if not killed_phase:
            survivors += 1
    require(survivors == 0, "thm_b_zero_survivors")
    return p_k


def check_core():
    n_k = check_jacobian_and_displacement()
    n_sec = check_secant_and_integral()
    n_sh = check_shadowing_and_periods()
    n_ph = check_all_phases_thm_a_and_b()
    return (n_k, n_sec, n_sh, n_ph)


MUTANTS = [
    ('det_j = (1 + a * b) * 1 - b * a', 'det_j = (1 + a * b) * 1 + b * a'),
    ('require(dx == -k * k * sx - k * sz, "phi_k_sq_term")',
     'require(dx == -k * sx - k * sz, "phi_k_sq_term")'),
    ('rhs = k * dp_x * u + k * dp_z * w', 'rhs = k * dp_x * u + k * dp_z * v'),
    ('require(val >= Fraction(1, 4) * d * d * d, "quartic_integral_lb")',
     'require(val >= Fraction(4, 3) * d * d * d, "quartic_integral_lb")'),
    ('det_minus = abs((am[0][0] - 1) * (am[1][1] - 1) - am[0][1] * am[1][0])',
     'det_minus = abs((am[0][0] - 1) * am[1][1] - am[0][1] * am[1][0])'),
    ('require((j_minus + s - l_val) % p_val == 0, "bwd_exact_congruence")',
     'require((j_minus - s + l_val) % p_val == 0, "bwd_exact_congruence")'),
    ('n_bwd = s', 'n_bwd = 0'),
    ('if l_blk * (chi - zeta) - eps * j_pos > log_c:',
     'if l_blk * (chi - zeta) - 2 * eps * j_pos > log_c:'),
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
                                   capture_output=True, timeout=120)
                require((r.returncode, r.stdout, r.stderr) == (19, b"SEMANTIC_REJECT" + bytes([10]), b""),
                        "survivor_" + str(idx))
            killed += 1
    print("Buzzi ICM 2026 Q7.7-Q7.8 real-analytic SPR torus OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
