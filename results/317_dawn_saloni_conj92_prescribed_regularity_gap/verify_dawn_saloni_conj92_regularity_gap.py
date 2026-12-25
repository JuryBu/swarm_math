"""Independent exact verifier for Dawn-Saloni 2612.35244v1 Conj 9.2 prescribed regularity gap m."""
import math
import os
import pathlib
import subprocess
import sys
import tempfile


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


def closure_has_defect(h_mask, d, n):
    # A monomial x^u y^v (u+v >= n*d) outside I^n corresponds to an empty interval [lo, hi] in [0, n*d]
    # avoiding H_n; it lies in RR(I^n) iff both endpoint localizations hit [lo, hi].
    limit = n * d
    full = (1 << (limit + 1)) - 1
    left = h_mask
    right = h_mask
    step = d
    while step <= limit:
        left |= left >> step
        right |= (right << step) & full
        step *= 2
    holes = full ^ h_mask
    a_bits = left & holes
    b_bits = right & holes
    jump = 1
    walk = holes
    while True:
        if a_bits & b_bits:
            return True
        if jump > limit or not walk:
            return False
        a_bits |= (a_bits << jump) & walk
        b_bits |= (b_bits << jump) & walk
        walk &= walk << jump
        jump *= 2


def raw_fiber_and_ratliff_rush(s_set, d):
    # Independently compute reg F(I) and reg R(I) from raw powers nS and Ratliff-Rush closure (no Thm C)
    h_cur = 1
    gen_count = 1
    r_val = 0
    while True:
        nxt = 0
        for s in s_set:
            nxt |= (h_cur << s)
        # New generators in layer r+1 not divisible by x^d (h_cur) or y^d (h_cur << d)
        from_ends = h_cur | (h_cur << d)
        new_gens = nxt & (~from_ends)
        if new_gens == 0:
            break
        # Count set bits in new_gens via Kernighan loop
        x = new_gens
        while x:
            x &= x - 1
            gen_count += 1
        h_cur = nxt
        r_val += 1
    # Free k[x^d, y^d]-module of rank d iff total minimal generators == d
    require(gen_count == d, "free_cm_rank")
    reg_f = r_val
    n_cur = r_val
    while closure_has_defect(h_cur, d, n_cur):
        n_cur += 1
        nxt = 0
        for s in s_set:
            nxt |= (h_cur << s)
        h_cur = nxt
        require(n_cur <= r_val + 20, "rr_converge")
    return reg_f, n_cur


def check_core():
    # 1) Exact identities, Apery ceiling, and Frobenius gap formulas for m = 1..20
    for m in range(1, 21):
        p = m + 2
        q = p * p + 1
        b = m + (m + 1) * (m + 1) * q
        d = (b + m + 1) * q + 1
        require(p * (q - p) == (m + 1) * q + 1, "id1")
        require(b * p * (q - p) + 1 == (m + 1) * d, "id2")
        require(math.gcd(p, q) == 1 and math.gcd(b, d) == 1, "coprime")
        require(0 < b * p < b * q < d and b * p > 1 and d - b * q > 1, "order_non_triv")

        # Verify Q size = d and max c(N) = b + q - 2 across both blocks
        cnt_q = 0
        max_c = -1
        max_n = -1
        max_theta_gap = -1
        for a in range(q):
            j_lim = (b + m + 1) if a < (q - p) else (b - 1)
            cnt_q += j_lim + 1
            # Corner at j = j_lim
            c_top = a + j_lim
            n_top = a * p + j_lim * q
            if c_top > max_c:
                max_c = c_top
            if n_top > max_n:
                max_n = n_top
            tg = (c_top - 1) * d - b * n_top
            if tg > max_theta_gap:
                max_theta_gap = tg
        require(cnt_q == d, "apery_size_d")
        require(max_c == b + q - 2, "reg_f_formula")
        require(max_n == d + p * q - p - q, "max_q_formula")
        s_frob = b * max_n - d
        t_frob = (b + q - 3) * d - b * (d + p * p - p - q)
        require(max_theta_gap == t_frob, "theta_frob_match")
        quo, rem = divmod(s_frob + t_frob + 1, d)
        require(rem == 0 and quo == b + q + m - 3, "thm_c_ii_exact")
        reg_r = quo + 1
        require(reg_r - max_c == m, "gap_eq_m")

    # 2) Independent raw ideal power + Ratliff-Rush closure check (NO Theorem C!) for m = 0, 1, 2
    rf0, rr0 = raw_fiber_and_ratliff_rush((0, 1, 2), 2)
    require((rf0, rr0) == (1, 1), "raw_m0")
    # m = 1: p=3, q=10, b=41, d=431
    rf1, rr1 = raw_fiber_and_ratliff_rush((0, 123, 410, 431), 431)
    require((rf1, rr1) == (49, 50), "raw_m1")
    # m = 2: p=4, q=17, b=155, d=2687
    rf2, rr2 = raw_fiber_and_ratliff_rush((0, 620, 2635, 2687), 2687)
    require((rf2, rr2) == (170, 172), "raw_m2")
    return 20, (rf0, rr0), (rf1, rr1), (rf2, rr2)


MUTANTS = [
    ("q = p * p + 1", "q = p * p + 2"),
    ("d = (b + m + 1) * q + 1", "d = (b + m + 1) * q + 2"),
    ("require((rf0, rr0) == (1, 1)", "require((rf0, rr0) == (0, 0)"),
    ("require((rf1, rr1) == (49, 50)", "require((rf1, rr1) == (49, 49)"),
    ("j_lim = (b + m + 1) if a < (q - p) else (b - 1)", "j_lim = (b + m) if a < (q - p) else (b - 1)"),
    ("if a_bits & b_bits:", "if False and a_bits & b_bits:"),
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
    print("Dawn-Saloni Conj 9.2 prescribed regularity gap OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
