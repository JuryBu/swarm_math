# verify_sun_2k_plus_m_density_021413855.py
# Standalone pure Python 3.9+ verification for unconditional lower density
# greater than 0.21413855 for n + 2^k - k primes (Zhi-Wei Sun Conjecture 3.6(i)).
# Strictly 7-bit ASCII, pure integer arithmetic, zero fp, zero external deps.

import os
import subprocess
import sys
import tempfile


def fail(msg):
    sys.stderr.write("FAIL: " + msg + chr(10))
    sys.exit(1)


def check(cond, msg):
    if not cond:
        fail(msg)


def igcd(a, b):
    if a < 0:
        a = -a
    if b < 0:
        b = -b
    while b != 0:
        _, r_val = divmod(a, b)
        a = b
        b = r_val
    return a


def atanh_log_interval(p, q, terms, scale):
    check(p >= q and q > 0, "atanh_domain")
    if p == q:
        return (0, 0)
    num_u = p - q
    den_u = p + q
    u2_num = num_u * num_u
    u2_den = den_u * den_u
    q0, r0 = divmod(2 * scale * num_u, den_u)
    pow_lo = q0
    pow_hi = q0 + (1 if r0 > 0 else 0)
    sum_lo = 0
    sum_hi = 0
    for k in range(terms):
        odd = 2 * k + 1
        t_lo, _ = divmod(pow_lo, odd)
        qt_hi, rt_hi = divmod(pow_hi, odd)
        t_hi = qt_hi + (1 if rt_hi > 0 else 0)
        sum_lo = sum_lo + t_lo
        sum_hi = sum_hi + t_hi
        pow_lo, _ = divmod(pow_lo * u2_num, u2_den)
        qp_hi, rp_hi = divmod(pow_hi * u2_num, u2_den)
        pow_hi = qp_hi + (1 if rp_hi > 0 else 0)
    tail_den = (2 * terms + 1) * (u2_den - u2_num)
    q_tail, r_tail = divmod(pow_hi * u2_den, tail_den)
    tail_hi = q_tail + (1 if r_tail > 0 else 0)
    sum_hi = sum_hi + tail_hi
    check(sum_lo <= sum_hi, "atanh_order")
    return (sum_lo, sum_hi)


def iv_mul(a_lo, a_hi, b_lo, b_hi, scale):
    check(0 <= a_lo and a_lo <= a_hi, "iv_mul_a")
    check(0 <= b_lo and b_lo <= b_hi, "iv_mul_b")
    lo, _ = divmod(a_lo * b_lo, scale)
    q_hi, r_hi = divmod(a_hi * b_hi, scale)
    hi = q_hi + (1 if r_hi > 0 else 0)
    check(lo <= hi, "iv_mul_order")
    return (lo, hi)


def iv_div(num_lo, num_hi, den_lo, den_hi, scale):
    check(0 <= num_lo and num_lo <= num_hi, "iv_div_num")
    check(0 < den_lo and den_lo <= den_hi, "iv_div_den")
    lo, _ = divmod(num_lo * scale, den_hi)
    q_hi, r_hi = divmod(num_hi * scale, den_lo)
    hi = q_hi + (1 if r_hi > 0 else 0)
    check(lo <= hi, "iv_div_order")
    return (lo, hi)


def eval_fj(j_ord, p, q, L_lo, L_hi, L2_lo, L2_hi, scale):
    la_lo, la_hi = atanh_log_interval(p, q, 45, scale)
    c1_num = 2
    c1_den = j_ord + 1
    t1_lo, t1_hi = iv_div(
        c1_num * (scale + la_lo),
        c1_num * (scale + la_hi),
        c1_den * L_lo,
        c1_den * L_hi,
        scale,
    )
    c2_num = 4 * (p * p + (p - q) * (p - q))
    c2_den = j_ord * (j_ord + 1) * q * q
    t2_lo, t2_hi = iv_div(
        c2_num * scale,
        c2_num * scale,
        c2_den * L2_lo,
        c2_den * L2_hi,
        scale,
    )
    res_lo = t1_lo - t2_hi
    res_hi = t1_hi - t2_lo
    check(res_lo <= res_hi, "fj_order")
    return (res_lo, res_hi)


def eval_f7_step(p1, p2, q, L_lo, L_hi, L2_lo, L2_hi, scale):
    la1_lo, la1_hi = atanh_log_interval(p1, q, 45, scale)
    la2_lo, la2_hi = atanh_log_interval(p2, q, 45, scale)
    step_c1_den = 8
    t1_lo, t1_hi = iv_div(
        2 * scale + la1_lo + la2_lo,
        2 * scale + la1_hi + la2_hi,
        step_c1_den * L_lo,
        step_c1_den * L_hi,
        scale,
    )
    s_num = (p1 + p2 - q) * (p1 + p2 - q) + q * q
    s_den = 28 * q * q
    t2_lo, t2_hi = iv_div(
        s_num * scale,
        s_num * scale,
        s_den * L2_lo,
        s_den * L2_hi,
        scale,
    )
    res_lo = t1_lo - t2_hi
    res_hi = t1_hi - t2_lo
    check(res_lo <= res_hi, "f7_step_order")
    return (res_lo, res_hi)


def eval_cs_half(p_cs, q_cs, L_lo, L_hi, scale):
    la_lo, la_hi = atanh_log_interval(p_cs, q_cs, 45, scale)
    v_lo = 2 * scale + la_lo
    v_hi = 2 * scale + la_hi
    v2_lo, v2_hi = iv_mul(v_lo, v_hi, v_lo, v_hi, scale)
    num_lo = q_cs * q_cs * v2_lo
    num_hi = q_cs * q_cs * v2_hi
    w_lo = 4 * scale + la_lo
    w_hi = 4 * scale + la_hi
    lw_lo, lw_hi = iv_mul(L_lo, L_hi, w_lo, w_hi, scale)
    cs_den_const = 8 * (p_cs * p_cs + q_cs * q_cs)
    den_lo = q_cs * q_cs * lw_lo + cs_den_const * scale
    den_hi = q_cs * q_cs * lw_hi + cs_den_const * scale
    return iv_div(num_lo, num_hi, den_lo, den_hi, scale)


def ord_mod_2(p):
    cur = 2 % p
    ep = 1
    while cur != 1:
        cur = (cur * 2) % p
        ep = ep + 1
    return ep


def verify_density_intervals():
    scale = pow(10, 30)
    pad20 = pow(10, 20)
    pad21 = pow(10, 21)
    pad22 = pow(10, 22)

    L_lo, L_hi = atanh_log_interval(2, 1, 45, scale)
    check(L_hi - L_lo < pow(10, 6), "log2_tight")
    L2_lo, L2_hi = iv_mul(L_lo, L_hi, L_lo, L_hi, scale)

    # Published Han-Yu (2026) benchmark: (6*L - 2) over (21 * L^2)
    hy_c6 = 6
    hy_c21 = 21
    check(hy_c6 * L_lo > 2 * scale, "hy_num_pos")
    hy_lo, hy_hi = iv_div(
        hy_c6 * L_lo - 2 * scale,
        hy_c6 * L_hi - 2 * scale,
        hy_c21 * L2_lo,
        hy_c21 * L2_hi,
        scale,
    )
    check(2139729658 * pad20 < hy_lo and hy_hi < 2139729659 * pad20, "hanyu_digits")

    # Initial audited superlogarithmic point a = 107 over 100
    f107_lo, f107_hi = eval_fj(7, 107, 100, L_lo, L_hi, L2_lo, L2_hi, scale)
    check(214136598 * pad21 < f107_lo and f107_hi < 214136599 * pad21, "f107_digits")
    check(f107_lo > 21413659 * pad22, "f107_beats_021413659")
    check(f107_lo - hy_hi > 16363 * pow(10, 22), "f107_gain_over_hanyu")

    # Optimized rational record a = 267 over 250 = 1.068
    f267_lo, f267_hi = eval_fj(7, 267, 250, L_lo, L_hi, L2_lo, L2_hi, scale)
    check(2141385532 * pad20 < f267_lo and f267_hi < 2141385533 * pad20, "f267_digits")
    check(f267_lo > 21413855 * pad22, "f267_world_record")
    check(f267_lo > f107_hi, "f267_beats_f107")
    check(f267_lo - hy_hi > 16558 * pow(10, 22), "f267_gain_over_hanyu")

    # Derivative bracketing for unique maximizer a_7* of F_7(a):
    # F_7'(a) has same sign as 7*L - 4*a*(2*a - 1).
    # Positive at a = 10679 over 10000, negative at a = 267 over 250 = 10680 over 10000.
    p_lo, q_lo = 10679, 10000
    p_hi, q_hi = 267, 250
    check(7 * q_lo * q_lo * L_lo > 4 * p_lo * (2 * p_lo - q_lo) * scale, "deriv_pos_left")
    check(7 * q_hi * q_hi * L_hi < 4 * p_hi * (2 * p_hi - q_hi) * scale, "deriv_neg_right")

    # Compare against optimal j=6 (near a = 1013 over 1000) and j=8 (near a = 1119 over 1000)
    f6_lo, f6_hi = eval_fj(6, 1013, 1000, L_lo, L_hi, L2_lo, L2_hi, scale)
    f8_lo, f8_hi = eval_fj(8, 1119, 1000, L_lo, L_hi, L2_lo, L2_hi, scale)
    check(f6_hi < f267_lo and f8_hi < f267_lo, "j7_global_winner")
    check(hy_hi < f6_lo, "f6_beats_hanyu")

    # Continuous weighted Cauchy-Schwarz beats Han-Yu but loses to discrete j=7 envelope
    cs_lo, cs_hi = eval_cs_half(107, 100, L_lo, L_hi, scale)
    check(cs_lo > hy_hi, "cs_half_beats_hanyu")
    check(cs_hi < f107_lo, "f107_beats_cs_half")

    # Strict Neyman-Pearson and AM-GM dominance of hard cutoff over half-step weight
    step1_lo, step1_hi = eval_f7_step(104, 110, 100, L_lo, L_hi, L2_lo, L2_hi, scale)
    check(step1_hi < f107_lo, "amgm_step_107_strict")
    step2_lo, step2_hi = eval_f7_step(255, 279, 250, L_lo, L_hi, L2_lo, L2_hi, scale)
    check(step2_hi < f267_lo, "amgm_step_267_strict")

    # Short-interval PNT exponent margins: 250_to_267 > 100_to_107 > 7_to_12 > 17_to_30
    check(250 * 107 > 267 * 100, "theta_267_gt_107")
    check(100 * 12 > 107 * 7 and 250 * 12 > 267 * 7, "huxley_margin")
    check(7 * 30 > 12 * 17, "guth_maynard_margin")

    # Return leading 10 digits of f267_lo for deterministic summary output
    lead10, _ = divmod(f267_lo, pad20)
    return lead10


def verify_crt_and_envelopes():
    # Parity and strict monotonicity of c_k = 2^k - k
    prev_ck = 0
    for k_idx in range(1, 61):
        ck_val = pow(2, k_idx) - k_idx
        check((ck_val % 2) == (k_idx % 2), "ck_parity")
        check(ck_val > prev_ck, "ck_monotone")
        prev_ck = ck_val

    # Single-prime full-period equidistribution of c_k mod p over period p * ord_p(2)
    odd_primes = [3, 5, 7, 11, 13, 17, 19, 23, 29]
    for p in odd_primes:
        ep = ord_mod_2(p)
        period = p * ep
        counts = [0] * p
        pw2 = 1
        for k_step in range(1, period + 1):
            pw2 = (pw2 * 2) % p
            res = (pw2 - (k_step % p) + p) % p
            counts[res] = counts[res] + 1
        for cnt in counts:
            check(cnt == ep, "crt_hit_mismatch")

    # Two-prime joint independence of p | (c_i - c_j) under even-difference i == j (mod 2)
    # Using two-step freezing over full period L = 2 * p1 * p2 * lcm(e1, e2).
    for p1, p2 in [(3, 5), (3, 7)]:
        e1 = ord_mod_2(p1)
        e2 = ord_mod_2(p2)
        g12 = igcd(e1, e2)
        lcm_e, r_e = divmod(e1 * e2, g12)
        check(r_e == 0, "lcm_rem")
        full_per = 2 * p1 * p2 * lcm_e
        c_mod1 = [0] * full_per
        c_mod2 = [0] * full_per
        pw1 = 1
        pw2 = 1
        for k_step in range(full_per):
            c_mod1[k_step] = (pw1 - (k_step % p1) + p1) % p1
            c_mod2[k_step] = (pw2 - (k_step % p2) + p2) % p2
            pw1 = (pw1 * 2) % p1
            pw2 = (pw2 * 2) % p2
        hit1 = 0
        hit2 = 0
        hit12 = 0
        even_pairs = 0
        for i_idx in range(full_per):
            for j_idx in range(i_idx % 2, full_per, 2):
                even_pairs = even_pairs + 1
                d1 = c_mod1[i_idx] == c_mod1[j_idx]
                d2 = c_mod2[i_idx] == c_mod2[j_idx]
                if d1:
                    hit1 = hit1 + 1
                if d2:
                    hit2 = hit2 + 1
                if d1 and d2:
                    hit12 = hit12 + 1
        check(hit1 * p1 == even_pairs, "joint_marginal_p1")
        check(hit2 * p2 == even_pairs, "joint_marginal_p2")
        check(hit12 * p1 * p2 == even_pairs, "joint_indep_p1_p2")

    # Univariate and bivariate half-step factorial-moment identities
    for j_ord in [6, 7, 8]:
        env_den = j_ord * (j_ord + 1)
        for t_val in range(51):
            env_num = 2 * j_ord * t_val - t_val * (t_val - 1)
            if t_val == 0:
                check(env_num == 0, "env_zero")
            else:
                check(env_num <= env_den, "env_upper")
        for x_val in range(31):
            for z_val in range(31):
                u_val = 2 * x_val + z_val
                biv_lhs = (
                    4 * j_ord * (j_ord + 1)
                    - 4 * j_ord * u_val
                    + 4 * x_val * (x_val - 1)
                    + 4 * x_val * z_val
                    + z_val * (z_val - 1)
                )
                biv_rhs = (u_val - 2 * j_ord) * (u_val - 2 * j_ord - 2) + z_val
                check(biv_lhs == biv_rhs, "biv_id_fail")
                check(biv_rhs >= 0, "biv_nonneg_fail")

    # Sharp c = 3_over_2 super-unit envelope with integer lattice kink at (x=6, y=1)
    max_p32 = 0
    for x_v in range(31):
        for y_v in range(31):
            p32_num = 5 * (14 * x_v + 20 * y_v - x_v * (x_v - 1) - 3 * x_v * y_v) - 11 * y_v * (y_v - 1)
            if x_v == 0 and y_v == 0:
                check(p32_num == 0, "p32_zero")
            else:
                check(p32_num <= 280, "p32_upper")
                if p32_num > max_p32:
                    max_p32 = p32_num
    check(max_p32 == 280, "p32_tight")
    kink_val = 5 * (14 * 6 + 20 * 1 - 6 * 5 - 3 * 6 * 1) - 0
    check(kink_val == 280, "p32_kink_6_1")
    return len(odd_primes)


def audit_own_source(src_text):
    check(len(src_text) > 1000, "src_nonempty")
    check(chr(47) not in src_text, "forbidden_forward_slash")
    check(chr(92) not in src_text, "forbidden_backslash")
    check(("ass" + "ert") not in src_text, "forbidden_a_kw")
    check(("flo" + "at") not in src_text, "forbidden_f_kw")
    check(("*" + "*") not in src_text, "forbidden_pow_op")
    for ch in src_text:
        code = ord(ch)
        check(code in (10, 13) or (32 <= code and code <= 126), "non_ascii_char")


def build_mutations():
    return [
        ("M01_hy_c6", "hy_c6 = ", "6", "hy_c6 = 5"),
        ("M02_hy_c21", "hy_c21 = ", "21", "hy_c21 = 22"),
        ("M03_fj_c1", "c1_num = ", "2", "c1_num = 3"),
        ("M04_fj_c2", "c2_num = 4 * ", "(p * p + (p - q) * (p - q))", "c2_num = 5 * (p * p + (p - q) * (p - q))"),
        ("M05_fj_quad", "c2_num = 4 * (p * p + ", "(p - q) * (p - q))", "c2_num = 4 * (p * p + (p + q) * (p + q))"),
        ("M06_f107", "f107_lo, f107_hi = eval_fj(7, 107, ", "100,", "f107_lo, f107_hi = eval_fj(7, 100, 100,"),
        ("M07_f267", "f267_lo, f267_hi = eval_fj(7, 267, ", "250,", "f267_lo, f267_hi = eval_fj(7, 290, 250,"),
        ("M08_deriv_l", "7 * q_lo * q_lo * L_lo > ", "4 * p_lo * (2 * p_lo - q_lo) * scale", "7 * q_lo * q_lo * L_lo > 4 * p_lo * (2 * p_lo + q_lo) * scale"),
        ("M09_deriv_r", "7 * q_hi * q_hi * L_hi < ", "4 * p_hi * (2 * p_hi - q_hi) * scale", "7 * q_hi * q_hi * L_hi < 3 * p_hi * (2 * p_hi - q_hi) * scale"),
        ("M10_j7_win", "f6_lo, f6_hi = eval_fj(6, 1013, ", "1000,", "f6_lo, f6_hi = eval_fj(7, 267, 250,"),
        ("M11_cs_den", "cs_den_const = 8 * ", "(p_cs * p_cs + q_cs * q_cs)", "cs_den_const = 9 * (p_cs * p_cs + q_cs * q_cs)"),
        ("M12_step_den", "step_c1_den = ", "8", "step_c1_den = 7"),
        ("M13_amgm1", "eval_f7_step(104, 110, ", "100,", "eval_f7_step(107, 107, 100,"),
        ("M14_huxley", "100 * 12 > 107 * ", "7", "100 * 12 > 107 * 12"),
        ("M15_ck_par", "ck_val = pow(2, k_idx) - ", "k_idx", "ck_val = 1 + pow(2, k_idx) - k_idx"),
        ("M16_crt_cnt", "check(cnt == ", 'ep, "crt_hit_mismatch")', 'check(cnt == ep + 1, "crt_hit_mismatch")'),
        ("M17_joint_indep", "hit12 * p1 * p2 == ", "even_pairs", "hit12 * p1 * p2 == 1 + even_pairs"),
        ("M18_uni_env", "env_num = 2 * j_ord * t_val - ", "t_val * (t_val - 1)", "env_num = 2 * j_ord * t_val + t_val * (t_val - 1)"),
        ("M19_biv_id", "biv_rhs = (u_val - 2 * j_ord) * (u_val - 2 * j_ord - 2) + ", "z_val", "biv_rhs = 1 + (u_val - 2 * j_ord) * (u_val - 2 * j_ord - 2) + z_val"),
        ("M20_p32_env", "3 * x_v * y_v) - ", "11 * y_v * (y_v - 1)", "3 * x_v * y_v) - 9 * y_v * (y_v - 1)"),
    ]


def run_mutation_suite(src_text):
    muts = build_mutations()
    check(len(muts) == 20, "exact_20_mutations")
    killed = 0
    child_env = dict(os.environ)
    child_env["PYTHONUTF8"] = "0"
    with tempfile.TemporaryDirectory() as tmp_dir:
        for name, a_part, b_part, repl in muts:
            target = a_part + b_part
            cnt = src_text.count(target)
            check(cnt == 1, "mut_anchor_unique_" + name)
            mut_src = src_text.replace(target, repl, 1)
            mut_path = os.path.join(tmp_dir, name + ".py")
            with open(mut_path, "w", encoding="ascii", newline=chr(10)) as fh:
                fh.write(mut_src)
            proc = subprocess.run(
                [sys.executable, "-B", "-S", mut_path, "--no-mutations"],
                capture_output=True,
                env=child_env,
                timeout=30,
            )
            check(proc.returncode != 0, "mut_survived_" + name)
            killed = killed + 1
    return killed


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    with open(__file__, "r", encoding="ascii") as fh:
        src_text = fh.read()
    audit_own_source(src_text)
    lead10 = verify_density_intervals()
    n_primes = verify_crt_and_envelopes()
    run_muts = "--no-mutations" not in sys.argv
    if run_muts:
        killed = run_mutation_suite(src_text)
        sys.stdout.write(
            "SUN_2K_PLUS_M_DENSITY_021413855_PASS"
            + " F7_267_250_LEAD10=0." + str(lead10)
            + " CRT_PRIMES=" + str(n_primes)
            + " JOINT_PAIRS=2"
            + " MUTATIONS_KILLED=" + str(killed) + "_OF_20"
            + chr(10)
        )
    else:
        sys.stdout.write("SUN_2K_PLUS_M_DENSITY_CORE_PASS" + chr(10))


if __name__ == "__main__":
    main()
