# verify_fokkink_2612_33655_drw.py
# Standalone pure Python 3.9+ verification for Robbert Fokkink arXiv:2612.33655v2 Sec. 9:
# GL_2(F_2) continued-fraction parity criterion for quadratic BR-numbers and
# zero-fp integer square-root negative-dive certificates for golden ratio conjugate.
# Strictly 7-bit ASCII, pure integer arithmetic, zero fp, zero external deps.

import math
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


def verify_gl2_br_parity():
    # For any BR-number: odd-index partial quotients a_{2i+1} are even (parity 0),
    # even-index partial quotients a_{2i+2} are arbitrary (parity 0 or 1).
    # Test all 2^8 = 256 parity patterns for a_2, a_4, ..., a_16.
    m0 = ((0, 1), (1, 0))
    m1 = ((1, 1), (1, 0))
    patterns = 0
    for mask in range(256):
        q_cur = 1
        q_prev = 0
        for step in range(1, 17):
            if (step % 2) == 1:
                mat = m0
            else:
                bit_idx, _ = divmod(step, 2)
                bit = (mask >> (bit_idx - 1)) & 1
                mat = m1 if bit == 1 else m0
            nxt_cur = (mat[0][0] * q_cur + mat[0][1] * q_prev) % 2
            nxt_prev = (mat[1][0] * q_cur + mat[1][1] * q_prev) % 2
            q_cur, q_prev = nxt_cur, nxt_prev
            if (step % 2) == 1:
                check(q_cur == 0 and q_prev == 1, "br_odd_step_parity")
            else:
                check(q_cur == 1 and q_prev == 0, "br_even_step_parity")
        patterns = patterns + 1
    check(patterns == 256, "br_256_patterns")
    return patterns


def floor_quad_step(j, d_rad, a_int, b_den, r_off, s_off):
    # Compute floor(2 * j * (sqrt(d_rad) - a_int) over b_den + r_off over s_off)
    # = floor((2 * j * s_off * sqrt(d_rad) - 2 * j * a_int * s_off + b_den * r_off) over (b_den * s_off))
    # Since d_rad is non-square (2, 3, 5), 4 * j^2 * s_off^2 * d_rad is never a square.
    rad_arg = 4 * j * j * s_off * s_off * d_rad
    root_fl = math.isqrt(rad_arg)
    check(root_fl * root_fl < rad_arg and (root_fl + 1) * (root_fl + 1) > rad_arg, "irrational_bracket")
    num = root_fl - 2 * j * a_int * s_off + b_den * r_off
    den = b_den * s_off
    q_val, _ = divmod(num, den)
    return q_val


def verify_br_walks_zero_offset():
    # Three explicit quadratic BR-numbers at gamma = 0 up to n = 408:
    # 1) sqrt(2) - 1 = [0; bar(2)], odd-index q_k: 2, 12, 70, 408
    # 2) (sqrt(3) - 1) over 2 = [0; bar(2, 1)], odd-index q_k: 2, 8, 30, 112
    # 3) sqrt(5) - 2 = [0; bar(4)], odd-index q_k: 4, 72
    specs = [
        (2, 1, 1, [2, 12, 70, 408], [1, 5, 29, 169]),
        (3, 1, 2, [2, 8, 30, 112], [1, 3, 11, 41, 153]),
        (5, 2, 1, [4, 72], [1, 17, 305]),
    ]
    n_max = 408
    for d_rad, a_int, b_den, zero_qs, one_qs in specs:
        s_val = 0
        zero_set = set(zero_qs)
        one_set = set(one_qs)
        for j in range(1, n_max + 1):
            fl = floor_quad_step(j, d_rad, a_int, b_den, 0, 1)
            step_val = 1 if (fl % 2) == 0 else -1
            s_val = s_val + step_val
            check(s_val >= 0, "br_walk_nonneg")
            if j in zero_set:
                check(s_val == 0, "br_odd_q_zero")
            if j in one_set:
                check(s_val == 1, "br_even_q_one")
    return len(specs)


def first_negative_dive_golden(r_off, s_off, n_limit):
    # xi = (sqrt(5) - 1) over 2:
    # floor(2*j*xi + r over s) = floor((isqrt(5 * j^2 * s^2) + r) over s) - j
    s_val = 0
    for j in range(1, n_limit + 1):
        rad_arg = 5 * j * j * s_off * s_off
        t_j = math.isqrt(rad_arg)
        check(t_j * t_j < rad_arg and (t_j + 1) * (t_j + 1) > rad_arg, "golden_bracket")
        q_val, _ = divmod(t_j + r_off, s_off)
        fl = q_val - j
        step_val = 1 if (fl % 2) == 0 else -1
        s_val = s_val + step_val
        if s_val < 0:
            return (j, s_val)
    return (-1, s_val)


def verify_golden_rational_offsets():
    # Integer offsets: even -> n=1, odd -> n=5
    n_ev, v_ev = first_negative_dive_golden(0, 1, 50)
    n_od, v_od = first_negative_dive_golden(1, 1, 50)
    check(n_ev == 1 and v_ev == -1, "golden_even_int")
    check(n_od == 5 and v_od == -1, "golden_odd_int")

    # All 12 reduced rationals r over s in [0, 1) with 1 <= s <= 6
    expected_01 = {
        (0, 1): 1,
        (1, 2): 1,
        (1, 3): 1,
        (2, 3): 1,
        (1, 4): 1,
        (3, 4): 1,
        (1, 5): 1,
        (2, 5): 1,
        (3, 5): 1,
        (4, 5): 23,
        (1, 6): 1,
        (5, 6): 5,
    }
    cnt_01 = 0
    for s_den in range(1, 7):
        for r_num in range(s_den):
            if igcd(r_num, s_den) != 1:
                continue
            n_min, val_min = first_negative_dive_golden(r_num, s_den, 100)
            check(expected_01[(r_num, s_den)] == n_min and val_min == -1, "golden_01_dive")
            cnt_01 = cnt_01 + 1
    check(cnt_01 == 12, "golden_01_count_12")

    # All 12 reduced rationals 1 + r over s in [1, 2) with 1 <= s <= 6
    cnt_12 = 0
    max_dive_12 = 0
    for s_den in range(1, 7):
        for r_num in range(s_den):
            if igcd(r_num, s_den) != 1:
                continue
            n_min, val_min = first_negative_dive_golden(s_den + r_num, s_den, 5000)
            check(n_min >= 1 and val_min == -1, "golden_12_dive")
            if n_min > max_dive_12:
                max_dive_12 = n_min
            cnt_12 = cnt_12 + 1
    check(cnt_12 == 12, "golden_12_count_12")
    check(max_dive_12 >= 5, "golden_12_max_ge5")

    # Explicit near-square boundary witnesses for gamma = 4 over 5 at j = 11, 22, 23
    check(122 * 122 < 5 * 11 * 11 * 25 and 5 * 11 * 11 * 25 < 123 * 123, "near_sq_j11")
    check(245 * 245 < 5 * 22 * 22 * 25 and 5 * 22 * 22 * 25 < 246 * 246, "near_sq_j22")
    check(257 * 257 < 5 * 23 * 23 * 25 and 5 * 23 * 23 * 25 < 258 * 258, "near_sq_j23")
    # Explicit witness for gamma = 5 over 6 at j = 5
    check(67 * 67 < 5 * 5 * 5 * 36 and 5 * 5 * 5 * 36 < 68 * 68, "near_sq_56_j5")
    return (cnt_01 + cnt_12, expected_01[(4, 5)], expected_01[(5, 6)])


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
        ("M01_m0_mat", "m0 = ((0, 1), (1, ", "0))", "m0 = ((1, 1), (1, 0))"),
        ("M02_m1_mat", "m1 = ((1, 1), (1, ", "0))", "m1 = ((0, 1), (0, 1))"),
        ("M03_br_odd_chk", "check(q_cur == 0 and q_prev == ", '1, "br_odd_step_parity")', 'check(q_cur == 1 and q_prev == 1, "br_odd_step_parity")'),
        ("M04_br_cnt", "check(patterns == ", '256, "br_256_patterns")', 'check(patterns == 255, "br_256_patterns")'),
        ("M05_quad_rad", "rad_arg = 4 * j * j * s_off * s_off * ", "d_rad", "rad_arg = 4 * j * j * s_off * s_off * (d_rad + 1)"),
        ("M06_quad_num", "num = root_fl - 2 * j * a_int * s_off + ", "b_den * r_off", "num = 1 + root_fl - 2 * j * a_int * s_off + b_den * r_off"),
        ("M07_br_sqrt2", "(2, 1, 1, [2, 12, 70, ", "408],", "(2, 1, 1, [2, 12, 70, 407],"),
        ("M08_br_sqrt3", "(3, 1, 2, [2, 8, 30, ", "112],", "(3, 1, 2, [2, 8, 30, 111],"),
        ("M09_br_sqrt5", "(5, 2, 1, [4, ", "72],", "(5, 2, 1, [4, 71],"),
        ("M10_br_odd_q", "check(s_val == ", '0, "br_odd_q_zero")', 'check(s_val == 1, "br_odd_q_zero")'),
        ("M11_gold_rad", "rad_arg = 5 * j * j * ", "s_off * s_off", "rad_arg = 7 * j * j * s_off * s_off"),
        ("M12_gold_fl", "fl = q_val - ", "j", "fl = 1 + q_val - j"),
        ("M13_gold_ev", "check(n_ev == 1 and ", 'v_ev == -1, "golden_even_int")', 'check(n_ev == 2 and v_ev == -1, "golden_even_int")'),
        ("M14_gold_od", "check(n_od == 5 and ", 'v_od == -1, "golden_odd_int")', 'check(n_od == 6 and v_od == -1, "golden_odd_int")'),
        ("M15_dive_4_5", "(4, 5): ", "23,", "(4, 5): 22,"),
        ("M16_dive_5_6", "(5, 6): ", "5,", "(5, 6): 6,"),
        ("M17_cnt_01", "check(cnt_01 == ", '12, "golden_01_count_12")', 'check(cnt_01 == 13, "golden_01_count_12")'),
        ("M18_near_j11", "check(122 * 122 < 5 * 11 * 11 * ", "25", "check(123 * 123 < 5 * 11 * 11 * 25"),
        ("M19_near_j22", "check(245 * 245 < 5 * 22 * 22 * ", "25", "check(246 * 246 < 5 * 22 * 22 * 25"),
        ("M20_near_56", "check(67 * 67 < 5 * 5 * 5 * ", "36", "check(68 * 68 < 5 * 5 * 5 * 36"),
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
    pat_cnt = verify_gl2_br_parity()
    br_cnt = verify_br_walks_zero_offset()
    cosets, d45, d56 = verify_golden_rational_offsets()
    run_muts = "--no-mutations" not in sys.argv
    if run_muts:
        killed = run_mutation_suite(src_text)
        sys.stdout.write(
            "FOKKINK_2612_33655_DRW_PASS"
            + " BR_PATTERNS=" + str(pat_cnt)
            + " BR_WALKS=" + str(br_cnt)
            + " GOLDEN_COSETS=" + str(cosets)
            + " DIVE_4_5=" + str(d45)
            + " DIVE_5_6=" + str(d56)
            + " MUTATIONS_KILLED=" + str(killed) + "_OF_20"
            + chr(10)
        )
    else:
        sys.stdout.write("FOKKINK_2612_33655_CORE_PASS" + chr(10))


if __name__ == "__main__":
    main()
