"""Independent pure-integer verification for Richard M. Low (arXiv:2612.36820v1)
Section 9: sharp z-independent losing-gap and preperiod bounds for x|y,
(y,z)-independent sharp bounds for z-y=2rx, tight transient high middle-move
edge threshold mu+x+y, exhaustive primitive triple scan z<=22, and the mod-4
cyclic initial-value barrier (0132)^inf for S={1,3,6}.

Pure Python 3.9+ stdlib only, zero floats, zero slash characters, zero assert statements.
Runs identically under -B -S and -B -S -O with PYTHONUTF8=0.
"""
import os
import subprocess
import sys
import tempfile


def fail(msg):
    sys.stderr.write("FAIL: " + msg + chr(10))
    sys.exit(1)


def req_eq(a, b, tag):
    if a != b:
        fail(tag + " got=" + str(a) + " expected=" + str(b))


def req_true(cond, tag):
    if not cond:
        fail(tag)


def gcd_int(a, b):
    while b != 0:
        _, r = divmod(a, b)
        a = b
        b = r
    return a


def grundy_seq(x, y, z, limit_n):
    b = [0] * limit_n
    n = x
    while n < limit_n:
        s0 = b[n - x]
        s1 = b[n - y] if n >= y else -1
        s2 = b[n - z] if n >= z else -1
        if s0 != 0 and s1 != 0 and s2 != 0:
            b[n] = 0
        elif s0 != 1 and s1 != 1 and s2 != 1:
            b[n] = 1
        elif s0 != 2 and s1 != 2 and s2 != 2:
            b[n] = 2
        else:
            b[n] = 3
        n = n + 1
    return b


def period_and_preperiod(seq, window_z):
    n_len = len(seq)
    seen = {}
    idx = window_z
    found_p = 0
    found_at = 0
    while idx + window_z <= n_len:
        st = tuple(seq[idx:idx + window_z])
        if st in seen:
            prev = seen[st]
            found_p = idx - prev
            found_at = prev
            break
        seen[st] = idx
        idx = idx + 1
    req_true(found_p > 0, "period_found")
    p = 1
    while p <= found_p:
        _, r_div = divmod(found_p, p)
        if r_div == 0:
            ok = True
            j = 0
            while j < found_p:
                if seq[found_at + j] != seq[found_at + j + p]:
                    ok = False
                    break
                j = j + 1
            if ok:
                break
        p = p + 1
    mu = found_at
    while mu > 0 and seq[mu - 1] == seq[mu - 1 + p]:
        mu = mu - 1
    return p, mu


def max_same_class_gap_and_run(b, x):
    n_len = len(b)
    max_k = 0
    max_run = 0
    r = 0
    while r < x:
        last_lose = -1
        cur_run = 0
        pos = r
        while pos < n_len:
            val = b[pos]
            if val == 0:
                if last_lose >= 0:
                    diff = pos - last_lose
                    k_step, rem = divmod(diff, x)
                    req_eq(rem, 0, "same_class_mod_x")
                    if k_step > max_k:
                        max_k = k_step
                last_lose = pos
            if val >= 2:
                cur_run = cur_run + 1
                if cur_run > max_run:
                    max_run = cur_run
            else:
                cur_run = 0
            pos = pos + x
        r = r + 1
    return max_k, max_run


def verify_regime_a():
    checked = 0
    x = 1
    while x <= 4:
        k = 2
        while k <= 6:
            y = k * x
            z = y + 1
            while z <= y + 18:
                b = grundy_seq(x, y, z, 360)
                max_k, max_run = max_same_class_gap_and_run(b, x)
                req_true(2 <= max_k and max_k <= k + 2, "regime_a_k_bound")
                req_true(max_run <= k, "regime_a_run_bound")
                checked = checked + 1
                z = z + 1
            k = k + 1
        x = x + 1
    req_eq(checked, 360, "regime_a_count")
    k_eq = 2
    while k_eq <= 9:
        b_eq = grundy_seq(1, k_eq, k_eq + 1, 240)
        p_b, mu_b = period_and_preperiod(b_eq, k_eq + 1)
        pi_eq = [1 if v == 0 else 0 for v in b_eq]
        q_pi, mu_pi = period_and_preperiod(pi_eq, k_eq + 1)
        mk, mr = max_same_class_gap_and_run(b_eq, 1)
        req_eq(p_b, q_pi, "regime_a_eq_period")
        req_true(mu_b == 0 and mu_pi == 0, "regime_a_pure_periodic")
        req_eq(mk, k_eq + 2, "regime_a_sharp_k")
        req_eq(mr, k_eq, "regime_a_sharp_run")
        _, odd_k = divmod(k_eq, 2)
        expected_p = 2 * k_eq + odd_k
        req_eq(p_b, expected_p, "regime_a_exact_period")
        k_eq = k_eq + 1
    return checked


def verify_regime_b():
    checked = 0
    x = 1
    while x <= 3:
        r = 1
        while r <= 4:
            y = x + 1
            while y <= 20:
                z = y + 2 * r * x
                b = grundy_seq(x, y, z, 420)
                max_k, max_run = max_same_class_gap_and_run(b, x)
                req_true(2 <= max_k and max_k <= 2 * r + 1, "regime_b_k_bound")
                req_true(max_run <= 2 * r - 1, "regime_b_run_bound")
                checked = checked + 1
                y = y + 1
            r = r + 1
        x = x + 1
    req_eq(checked, 216, "regime_b_count")
    r_eq = 1
    while r_eq <= 6:
        b_eq = grundy_seq(1, 2 * r_eq, 4 * r_eq, 360)
        p_b, mu_b = period_and_preperiod(b_eq, 4 * r_eq)
        mk, mr = max_same_class_gap_and_run(b_eq, 1)
        req_eq(mu_b, 0, "regime_b_pure_periodic")
        req_eq(mk, 2 * r_eq + 1, "regime_b_sharp_k")
        req_eq(mr, 2 * r_eq - 1, "regime_b_sharp_run")
        exp_p = 3 if r_eq == 1 else 6 * r_eq
        req_eq(p_b, exp_p, "regime_b_exact_period")
        r_eq = r_eq + 1
    b_odd = grundy_seq(1, 10, 11, 240)
    mk_odd, mr_odd = max_same_class_gap_and_run(b_odd, 1)
    req_true(mk_odd == 12 and mr_odd == 10, "odd_diff_divergence_witness")
    return checked


def verify_middle_move_edges():
    boundary_cases = (
        (2, 7, 8, 5, 10, 12, 18, 2, 3),
        (1, 4, 10, 11, 11, 16, 15, 3, 2),
        (2, 5, 11, 13, 12, 14, 18, 2, 3),
    )
    for x, y, z, q_exp, mu_exp, mug_exp, n_bnd, bn_exp, bny_exp in boundary_cases:
        b = grundy_seq(x, y, z, 300)
        pi = [1 if v == 0 else 0 for v in b]
        q_pi, mu_pi = period_and_preperiod(pi, z)
        p_b, mu_b = period_and_preperiod(b, z)
        req_true(q_pi == q_exp and p_b == q_exp, "boundary_period")
        req_true(mu_pi == mu_exp and mu_b == mug_exp, "boundary_preperiod")
        req_eq(n_bnd, mu_pi + x + y - 1, "boundary_sharp_index")
        req_true(b[n_bnd] == bn_exp and b[n_bnd - y] == bny_exp, "boundary_transient_edge")
        n_chk = mu_pi + x + y
        while n_chk < mu_pi + x + y + q_pi:
            req_true(not (b[n_chk] >= 2 and b[n_chk - y] >= 2), "boundary_no_periodic_edge")
            n_chk = n_chk + 1

    prim_checked = 0
    z = 3
    while z <= 22:
        y = 2
        while y < z:
            x = 1
            while x < y:
                if gcd_int(gcd_int(x, y), z) == 1:
                    b = grundy_seq(x, y, z, 700)
                    pi = [1 if v == 0 else 0 for v in b]
                    q_pi, mu_pi = period_and_preperiod(pi, z)
                    n_chk = mu_pi + x + y
                    req_true(n_chk + q_pi <= 700, "scan_window_enough")
                    while n_chk < mu_pi + x + y + q_pi:
                        req_true(b[n_chk] < 2 or b[n_chk - y] < 2, "primitive_no_late_y_edge")
                        n_chk = n_chk + 1
                    prim_checked = prim_checked + 1
                x = x + 1
            y = y + 1
        z = z + 1
    req_eq(prim_checked, 1336, "primitive_triple_count_z22")

    cyc_word = [0, 1, 3, 2]
    moves_cyc = (1, 3, 6)
    idx = 0
    while idx < 4:
        opts = set()
        for mv in moves_cyc:
            _, rem_i = divmod(idx - mv, 4)
            opts.add(cyc_word[rem_i])
        mex_v = 0
        while mex_v in opts:
            mex_v = mex_v + 1
        req_eq(mex_v, cyc_word[idx], "cyclic_mod4_mex")
        idx = idx + 1
    _, y_target = divmod(2 - 3, 4)
    req_true(cyc_word[2] == 3 and cyc_word[y_target] == 2, "cyclic_y_arc")
    phi_2 = (cyc_word[2] - 2) ^ (1 - (1 if cyc_word[y_target] == 0 else 0))
    req_eq(phi_2, 0, "cyclic_zero_phase")
    return prim_checked


def run_all_math_checks():
    ra = verify_regime_a()
    rb = verify_regime_b()
    pm = verify_middle_move_edges()
    return ra, rb, pm


MUTATIONS = (
    ("M01_mex_zero", "if s0 != 0 and s1 != 0 and s2 != 0:", "if s0 != 0 and s1 != 0:"),
    ("M02_mex_one", "elif s0 != 1 and s1 != 1 and s2 != 1:", "elif s0 != 1 and s1 != 1:"),
    ("M03_mex_two", "elif s0 != 2 and s1 != 2 and s2 != 2:", "elif s0 != 2 and s1 != 2 and s2 != 3:"),
    ("M04_period_div", "if seq[found_at + j] != seq[found_at + j + p]:", "if seq[found_at + j] == seq[found_at + j + p]:"),
    ("M05_gap_step", "if k_step > max_k:", "if k_step < max_k:"),
    ("M06_run_cond", "if val >= 2:", "if val >= 3:"),
    ("M07_reg_a_k_bnd", "req_true(2 <= max_k and max_k <= k + 2, 'regime_a_k_bound')".replace("'", chr(34)), "req_true(2 <= max_k and max_k <= k + 1, 'regime_a_k_bound')".replace("'", chr(34))),
    ("M08_reg_a_run", "req_true(max_run <= k, 'regime_a_run_bound')".replace("'", chr(34)), "req_true(max_run <= k - 1, 'regime_a_run_bound')".replace("'", chr(34))),
    ("M09_reg_a_cnt", "req_eq(checked, 360, 'regime_a_count')".replace("'", chr(34)), "req_eq(checked, 359, 'regime_a_count')".replace("'", chr(34))),
    ("M10_reg_a_exp_p", "expected_p = 2 * k_eq + odd_k", "expected_p = 2 * k_eq"),
    ("M11_reg_b_k_bnd", "req_true(2 <= max_k and max_k <= 2 * r + 1, 'regime_b_k_bound')".replace("'", chr(34)), "req_true(2 <= max_k and max_k <= 2 * r, 'regime_b_k_bound')".replace("'", chr(34))),
    ("M12_reg_b_run", "req_true(max_run <= 2 * r - 1, 'regime_b_run_bound')".replace("'", chr(34)), "req_true(max_run <= 2 * r - 2, 'regime_b_run_bound')".replace("'", chr(34))),
    ("M13_reg_b_cnt", "req_eq(checked, 216, 'regime_b_count')".replace("'", chr(34)), "req_eq(checked, 215, 'regime_b_count')".replace("'", chr(34))),
    ("M14_reg_b_exp_p", "exp_p = 3 if r_eq == 1 else 6 * r_eq", "exp_p = 6 * r_eq"),
    ("M15_odd_witness", "req_true(mk_odd == 12 and mr_odd == 10, 'odd_diff_divergence_witness')".replace("'", chr(34)), "req_true(mk_odd == 11 and mr_odd == 10, 'odd_diff_divergence_witness')".replace("'", chr(34))),
    ("M16_bnd_sharp", "req_eq(n_bnd, mu_pi + x + y - 1, 'boundary_sharp_index')".replace("'", chr(34)), "req_eq(n_bnd, mu_pi + x + y, 'boundary_sharp_index')".replace("'", chr(34))),
    ("M17_prim_cnt", "req_eq(prim_checked, 1336, 'primitive_triple_count_z22')".replace("'", chr(34)), "req_eq(prim_checked, 1335, 'primitive_triple_count_z22')".replace("'", chr(34))),
    ("M18_cyc_word", "cyc_word = [0, 1, 3, 2]", "cyc_word = [0, 1, 2, 3]"),
    ("M19_cyc_moves", "moves_cyc = (1, 3, 6)", "moves_cyc = (1, 2, 6)"),
    ("M20_cyc_phase", "req_eq(phi_2, 0, 'cyclic_zero_phase')".replace("'", chr(34)), "req_eq(phi_2, 1, 'cyclic_zero_phase')".replace("'", chr(34))),
)


def run_mutations():
    src = open(__file__, "r", encoding="utf-8").read()
    marker = "MUTATIONS = ("
    pos = src.find(marker)
    req_true(pos > 0, "mutation_marker_missing")
    head = src[:pos]
    tail = src[pos:]
    killed = 0
    env = dict(os.environ)
    env["PYTHONUTF8"] = "0"
    env.pop("PYTHONIOENCODING", None)
    with tempfile.TemporaryDirectory() as td:
        for name, old, new in MUTATIONS:
            req_eq(head.count(old), 1, "mut_anchor_unique_" + name)
            mut_src = head.replace(old, new, 1) + tail
            mp = os.path.join(td, name + ".py")
            with open(mp, "w", encoding="utf-8", newline=chr(10)) as f:
                f.write(mut_src)
            p = subprocess.run([sys.executable, "-B", "-S", mp, "--no-mutations"], capture_output=True, env=env, timeout=25)
            if p.returncode == 0:
                fail("mutation_survived_" + name)
            killed = killed + 1
    return killed


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    ra, rb, pm = run_all_math_checks()
    if "--no-mutations" in sys.argv:
        return
    killed = run_mutations()
    req_eq(killed, len(MUTATIONS), "mutations_total")
    sys.stdout.write(
        "LOW_2612_36820_SUBTRACTION_VERIFIED" + chr(10)
        + "REGIME_A=" + str(ra) + " TIGHT_K_2_9=PASS REGIME_B=" + str(rb) + " TIGHT_R_1_6=PASS" + chr(10)
        + "BOUNDARY_WITNESSES=3 PRIMITIVE_Z22_NO_LATE_Y=" + str(pm) + " CYCLIC_MOD4_BARRIER=PASS" + chr(10)
        + "PHYSICAL_MUTATIONS_KILLED=" + str(killed) + "_OF_" + str(len(MUTATIONS)) + chr(10)
    )


if __name__ == "__main__":
    main()
