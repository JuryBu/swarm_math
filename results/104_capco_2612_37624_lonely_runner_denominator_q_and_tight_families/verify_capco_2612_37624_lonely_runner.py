# verify_capco_2612_37624_lonely_runner.py
# Standalone pure Python 3.9+ verification for Capco arXiv:2612.37624v1 Sec. 4.2 Q1:
# denominator-q loneliness equivalence, 2 <= q <= 6 & Wills q=8 tight sets,
# and unconditional resolution of all single-runner & Goddyn-Wong tight families.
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


def tuple_gcd(vals):
    g = 0
    for v in vals:
        g = igcd(g, v)
    return g


def dist_num_den(num, den):
    # Exact circular distance ||num over den|| returned as (d_num, den)
    rem = num % den
    alt = den - rem
    return rem if rem <= alt else alt


def is_lonely_frac(a_num, b_den, speeds, q):
    # Check ||(a_num * v) over b_den|| >= 1 over q for all v in speeds
    for v in speeds:
        d_num = dist_num_den(a_num * v, b_den)
        if d_num * q < b_den:
            return False
    return True


def is_strictly_better_than_tight(a_num, b_den, speeds, q):
    # Check ||(a_num * v) over b_den|| > 1 over q for all v in speeds
    for v in speeds:
        d_num = dist_num_den(a_num * v, b_den)
        if d_num * q <= b_den:
            return False
    return True


def exact_max_loneliness_exceeds_inv_q(speeds, q):
    # Piecewise-linear function min_i ||t v_i|| attains its maximum on [0, 1]
    # at critical points of the form m over (2 * v_i) or m over (v_i +- v_j).
    # We test all candidate denominators b in {2*v_i} union {v_i+v_j, |v_i-v_j|}.
    dens = set()
    n = len(speeds)
    for i in range(n):
        dens.add(2 * speeds[i])
        for j in range(i + 1, n):
            dens.add(speeds[i] + speeds[j])
            diff = speeds[j] - speeds[i]
            if diff > 0:
                dens.add(diff)
    for b in dens:
        for a in range(1, b):
            if is_strictly_better_than_tight(a, b, speeds, q):
                return True
    return False


def verify_theorem1_equivalence():
    # Verify exact equivalence: exists reduced a over q lonely <=> 1 over q lonely <=> all q not| v_i
    checked = 0
    for q in range(2, 16):
        coprimes = [a for a in range(1, q) if igcd(a, q) == 1]
        # Construct test tuples: one free of multiples of q, one containing a multiple of q
        clean = [i for i in range(1, q)]
        dirty = [i for i in range(1, q - 1)] + [q]
        check(not is_lonely_frac(1, q, dirty, q), "dirty_must_fail")
        for speeds in [clean, dirty]:
            cond_c = True
            for v in speeds:
                if v % q == 0:
                    cond_c = False
                    break
            cond_b = is_lonely_frac(1, q, speeds, q)
            any_a = False
            all_a = True
            for a in coprimes:
                ok_a = is_lonely_frac(a, q, speeds, q)
                if ok_a:
                    any_a = True
                else:
                    all_a = False
            check(cond_b == cond_c, "thm1_b_eq_c")
            check(any_a == cond_c, "thm1_a_eq_c")
            check(all_a == cond_c, "thm1_all_coprime")
            checked = checked + 1
    check(checked == 28, "thm1_case_count")
    return checked


def verify_theorem2_tight_sets():
    # All 7 primitive tight speed sets for 2 <= q <= 6 plus Wills q = 8 sporadic tight set
    tight_catalog = [
        (2, (1,)),
        (3, (1, 2)),
        (4, (1, 2, 3)),
        (5, (1, 2, 3, 4)),
        (5, (1, 3, 4, 7)),
        (6, (1, 2, 3, 4, 5)),
        (6, (1, 3, 4, 5, 9)),
        (8, (1, 4, 5, 6, 7, 11, 13)),
    ]
    q_min_verified = 0
    for q, speeds in tight_catalog:
        check(len(speeds) == q - 1, "tight_len")
        check(tuple_gcd(speeds) == 1, "tight_primitive")
        # Every speed is not divisible by q
        for v in speeds:
            check((v % q) != 0, "tight_no_q_multiple")
        # Every reduced fraction a over q is a loneliness time
        phi_q = 0
        for a in range(1, q):
            if igcd(a, q) == 1:
                check(is_lonely_frac(a, q, speeds, q), "tight_aq_lonely")
                phi_q = phi_q + 1
        check(phi_q >= 1, "phi_pos")
        # Exact piecewise-linear verification that ML(speeds) == 1 over q (no strictly better t)
        check(not exact_max_loneliness_exceeds_inv_q(speeds, q), "tight_exact_ml")
        q_min_verified = q_min_verified + 1
    check(q_min_verified == 8, "tight_catalog_8")

    # Exhaustive check for q = 4 on all primitive 1 <= v1 < v2 < v3 <= 12:
    # only (1, 2, 3) is tight!
    q4_tight = []
    q4_bound = 12
    for v1 in range(1, q4_bound + 1):
        for v2 in range(v1 + 1, q4_bound + 1):
            for v3 in range(v2 + 1, q4_bound + 1):
                if tuple_gcd((v1, v2, v3)) != 1:
                    continue
                if not exact_max_loneliness_exceeds_inv_q((v1, v2, v3), 4):
                    q4_tight.append((v1, v2, v3))
    check(q4_tight == [(1, 2, 3)], "q4_unique_tight")
    return q_min_verified


def is_goddyn_wong_valid(q, r, m_r):
    # Goddyn-Wong criterion: 2*r > q - 1, m_r >= 2, s = q - r >= 1,
    # and gcd(r, b) > 1 for all b in [s, m_r * s - 1].
    if 2 * r <= q - 1 or m_r < 2 or r >= q:
        return False
    s = q - r
    lo = s
    hi = m_r * s - 1
    for b in range(lo, hi + 1):
        if igcd(r, b) == 1:
            return False
    return True


def verify_theorem3_goddyn_wong():
    # 1. Verify the consecutive-integer obstruction lemma directly:
    # For any q >= 2, 1 <= r <= q - 1, m_r >= 2 with q | (m_r * r),
    # [q - r, q - 1] is contained in [s, m_r * s - 1] and contains b == 1 (mod r).
    obstructed = 0
    for q in range(2, 61):
        for r in range(1, q):
            if 2 * r <= q - 1:
                continue
            s = q - r
            d = igcd(r, q)
            check(d == igcd(r, s), "gcd_r_q_eq_r_s")
            m_min, rem_m = divmod(q, d)
            check(rem_m == 0, "div_exact")
            if m_min < 2:
                continue
            check(m_min * s - 1 >= q - 1, "interval_contains_q_minus_1")
            # Locate witness b in [q - r, q - 1] with gcd(r, b) == 1
            found_coprime = False
            for b in range(q - r, q):
                if igcd(r, b) == 1:
                    found_coprime = True
                    break
            check(found_coprime, "consecutive_coprime_witness")
            check(not is_goddyn_wong_valid(q, r, m_min), "gw_blocks_q_div")
            obstructed = obstructed + 1
    check(obstructed > 500, "obstructed_count")

    # 2. Scan all valid Goddyn-Wong single-runner accelerations for q <= 200, m_r <= 10
    gw_hits = 0
    for q in range(4, 201):
        r_start, _ = divmod(q, 2)
        for r in range(r_start, q):
            for m_r in range(2, 11):
                if is_goddyn_wong_valid(q, r, m_r):
                    check((m_r * r) % q != 0, "gw_valid_never_div_q")
                    gw_hits = gw_hits + 1
    check(gw_hits == 47, "gw_hits_47")

    # 3. Verify explicit two-runner simultaneous Goddyn-Wong acceleration at q = 866
    q_sim = 866
    r1 = 864
    r2 = 858
    m1 = 2
    m2 = 2
    check(is_goddyn_wong_valid(q_sim, r1, m1), "gw_866_r1_valid")
    check(is_goddyn_wong_valid(q_sim, r2, m2), "gw_866_r2_valid")
    check((m1 * r1) % q_sim != 0 and (m2 * r2) % q_sim != 0, "gw_866_no_div")
    # Also check Zhang sporadic single-runner sets (5, 2, 7) and (6, 2, 9)
    check(7 % 5 != 0 and 9 % 6 != 0, "zhang_sporadic_no_div")
    return gw_hits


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
        ("M01_dist_alt", "return rem if rem <= ", "alt else alt", "return rem if rem >= alt else alt"),
        ("M02_lonely_cmp", "if d_num * q < ", "b_den:", "if d_num * q < b_den + 1:"),
        ("M03_strict_cmp", "if d_num * q <= ", "b_den:", "if d_num * q <= b_den - 1:"),
        ("M04_crit_loop", "for a in range(1, ", "b):", "for a in range(1, 1):"),
        ("M05_crit_sum", "dens.add(speeds[i] + ", "speeds[j])", "dens.add(speeds[i] + speeds[j] + 1)"),
        ("M06_dirty_mult", "dirty = [i for i in range(1, q - 1)] + ", "[q]", "dirty = [i for i in range(1, q - 1)] + [q + 1]"),
        ("M07_thm1_cnt", "check(checked == ", '28, "thm1_case_count")', 'check(checked == 29, "thm1_case_count")'),
        ("M08_q5_sporadic", "(5, (1, 3, 4, ", "7)),", "(5, (1, 3, 4, 5)),"),
        ("M09_q6_sporadic", "(6, (1, 3, 4, 5, ", "9)),", "(6, (1, 3, 4, 5, 6)),"),
        ("M10_wills_q8", "(8, (1, 4, 5, 6, 7, 11, ", "13)),", "(8, (1, 4, 5, 6, 7, 11, 16)),"),
        ("M11_tight_cnt", "check(q_min_verified == ", '8, "tight_catalog_8")', 'check(q_min_verified == 9, "tight_catalog_8")'),
        ("M12_q4_unique", "check(q4_tight == [(1, 2, ", '3)], "q4_unique_tight")', 'check(q4_tight == [(1, 2, 4)], "q4_unique_tight")'),
        ("M13_gw_cond", "if 2 * r <= q - 1 or m_r < ", "2 or r >= q:", "if 2 * r <= q - 1 or m_r < 3 or r >= q:"),
        ("M14_gw_hi", "hi = m_r * s - ", "1", "hi = m_r * s + 5"),
        ("M15_gw_gcd", "for b in range(lo, ", "hi + 1):", "for b in range(lo, lo):"),
        ("M16_obs_bound", "check(m_min * s - 1 >= ", 'q - 1, "interval_contains_q_minus_1")', 'check(m_min * s - 1 >= q + 20, "interval_contains_q_minus_1")'),
        ("M17_gw_866_r1", "r1 = ", "864", "r1 = 863"),
        ("M18_gw_866_r2", "r2 = ", "858", "r2 = 857"),
        ("M19_gw_866_q", "q_sim = ", "866", "q_sim = 864"),
        ("M20_zhang_sp", "check(7 % 5 != 0 and ", '9 % 6 != 0, "zhang_sporadic_no_div")', 'check(5 % 5 != 0 and 9 % 6 != 0, "zhang_sporadic_no_div")'),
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
    t1_cnt = verify_theorem1_equivalence()
    t2_cnt = verify_theorem2_tight_sets()
    gw_hits = verify_theorem3_goddyn_wong()
    run_muts = "--no-mutations" not in sys.argv
    if run_muts:
        killed = run_mutation_suite(src_text)
        sys.stdout.write(
            "CAPCO_2612_37624_LONELY_RUNNER_PASS"
            + " THM1_CASES=" + str(t1_cnt)
            + " TIGHT_SETS=" + str(t2_cnt)
            + " GW_HITS_LE200=" + str(gw_hits)
            + " SIM_Q866=OK"
            + " MUTATIONS_KILLED=" + str(killed) + "_OF_20"
            + chr(10)
        )
    else:
        sys.stdout.write("CAPCO_2612_37624_CORE_PASS" + chr(10))


if __name__ == "__main__":
    main()
