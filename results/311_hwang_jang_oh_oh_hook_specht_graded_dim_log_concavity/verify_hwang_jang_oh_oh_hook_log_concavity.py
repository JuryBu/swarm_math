"""Independent exact verifier for Hwang-Jang-Oh-Oh 2612.40405v1 Conj 2(2) hook graded-dim log-concavity."""
import math
import os
import pathlib
import subprocess
import sys
import tempfile


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


def poly_mul(p, q):
    out = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if a:
            for j, b in enumerate(q):
                out[i + j] += a * b
    return out


def poly_pow(p, exp):
    res = [1]
    base = list(p)
    e = exp
    while e > 0:
        if e & 1:
            res = poly_mul(res, base)
        base = poly_mul(base, base)
        e >>= 1
    return res


def strip_zeros(seq):
    lo = 0
    while lo < len(seq) and seq[lo] == 0:
        lo += 1
    hi = len(seq) - 1
    while hi >= lo and seq[hi] == 0:
        hi -= 1
    return seq[lo:hi + 1]


def is_log_concave_full(seq):
    tr = strip_zeros(seq)
    if not tr:
        return False
    for v in tr:
        if v <= 0:
            return False
    for j in range(1, len(tr) - 1):
        if tr[j] * tr[j] < tr[j - 1] * tr[j + 1]:
            return False
    return True


def hook_grdim_syt(m, n, e):
    # Direct SYT residue branching eq. (2.5) of 2612.40405v1 for hook (m+1, 1^n)
    def delta_node(a, b, in_row):
        ar, ac = (1, a + 1) if in_row else (b + 1, 1)
        ares = (ac - ar) % e
        addable = [(1, a + 2)]
        if a > 0 and b > 0:
            addable.append((2, 2))
            addable.append((b + 2, 1))
        elif a > 0:
            addable.append((2, 1))
        elif b > 0:
            addable.append((b + 2, 1))
        else:
            addable.append((2, 1))
        removable = [(1, 1)] if (a == 0 and b == 0) else (
            ([(1, a + 1)] if a > 0 else []) + ([(b + 1, 1)] if b > 0 else [])
        )
        c_add = sum(1 for r, c in addable if r > ar and (c - r) % e == ares)
        c_rem = sum(1 for r, c in removable if r > ar and (c - r) % e == ares)
        return c_add - c_rem

    dp = {(0, 0): {0: 1}}
    for s in range(1, m + n + 1):
        for a in range(max(0, s - n), min(m, s) + 1):
            b = s - a
            cur = {}
            if a > 0:
                d = delta_node(a, b, True)
                for deg, cnt in dp[(a - 1, b)].items():
                    cur[deg + d] = cur.get(deg + d, 0) + cnt
            if b > 0:
                d = delta_node(a, b, False)
                for deg, cnt in dp[(a, b - 1)].items():
                    cur[deg + d] = cur.get(deg + d, 0) + cnt
            dp[(a, b)] = cur
    dmap = dp[(m, n)]
    lo, hi = min(dmap), max(dmap)
    return [dmap.get(k, 0) for k in range(lo, hi + 1)]


def hook_subset_coeffs(m, n, e):
    tot = m + n
    t = min(m, n)
    b_cnt = divmod(tot + 1, e)[0]
    c_cnt = divmod(tot, e)[0]
    a_cnt = tot - b_cnt - c_cnt
    coeffs = [0] * (2 * t + 1)
    for kb in range(min(b_cnt, t) + 1):
        rem = t - kb
        for kc in range(min(c_cnt, rem) + 1):
            ka = rem - kc
            if 0 <= ka <= a_cnt:
                coeffs[ka + 2 * kc] += math.comb(b_cnt, kb) * math.comb(a_cnt, ka) * math.comb(c_cnt, kc)
    return coeffs, (b_cnt, a_cnt, c_cnt)


def check_core():
    # 1) Direct SYT residue definition vs (B, A, C) subset model across e in {3, 4, 5, 6}, m+n <= 12
    syt_cnt = 0
    for e in (3, 4, 5, 6):
        for m in range(10):
            for n in range(10):
                if m + n > 12:
                    continue
                s_seq = hook_grdim_syt(m, n, e)
                c_seq, _ = hook_subset_coeffs(m, n, e)
                c_tr = strip_zeros(c_seq)
                require(s_seq == c_tr or s_seq == list(reversed(c_tr)), "syt_reduction_match")
                syt_cnt += 1
    require(syt_cnt == 316, "syt_count")

    # 2) Uniform cubic regime e >= 4: 2L >= t(t-1)(t+1) intermediate Newton + union bound + bridging
    e4_cnt = 0
    for e in (4, 5, 6, 8):
        for t in range(2, 7):
            l_crit = divmod(t * (t - 1) * (t + 1), 2)[0]
            ft = math.factorial(t)
            ct2 = divmod(t * (t - 1), 2)[0]
            for l_val in (l_crit, l_crit + 1):
                for r in range(e):
                    tot = e * l_val + r
                    c_seq, (b_cnt, a_cnt, c_cnt) = hook_subset_coeffs(tot - t, t, e)
                    v_seq = [x * ft for x in c_seq]
                    u_seq = poly_pow([b_cnt, a_cnt, c_cnt], t)
                    deg = 2 * t
                    require(a_cnt * a_cnt >= 4 * b_cnt * c_cnt, "real_root_disc")
                    for j in range(deg + 1):
                        require(0 < v_seq[j] <= u_seq[j], "pos_and_ub")
                        require(l_val * v_seq[j] >= (l_val - ct2) * u_seq[j], "union_lb")
                        require((t + 1) * v_seq[j] >= t * u_seq[j], "factor_t_over_tp1")
                    for j in range(1, deg):
                        require(t * t * u_seq[j] * u_seq[j] >= (t + 1) * (t + 1) * u_seq[j - 1] * u_seq[j + 1],
                                "newton_uniform")
                        require(v_seq[j] * v_seq[j] >= u_seq[j - 1] * u_seq[j + 1], "bridge_v2_uu")
                        require(v_seq[j] * v_seq[j] >= v_seq[j - 1] * v_seq[j + 1], "e4_lc")
                    e4_cnt += 1

    # Negative controls: non-real-rooted log-concave witness (e=4, M=4, t=2 -> [2, 2, 2]) and broken A < max(B, C)
    nrr_seq, _ = hook_subset_coeffs(2, 2, 4)
    nrr_tr = strip_zeros(nrr_seq)
    require(nrr_tr == [2, 2, 2] and is_log_concave_full(nrr_tr), "non_real_rooted_lc")
    require(nrr_tr[1] * nrr_tr[1] < 4 * nrr_tr[0] * nrr_tr[2], "non_real_rooted_disc")
    bad_b, bad_a, bad_c = 5, 1, 5
    bad_seq = [math.comb(bad_b, 2), bad_a * bad_b, bad_b * bad_c + math.comb(bad_a, 2),
               bad_a * bad_c, math.comb(bad_c, 2)]
    require(not is_log_concave_full(bad_seq), "neg_ctrl_small_a")

    # 3) e = 3 strict Turan gaps >= 1 for (1 + x + x^2)^t (t = 2..10) and exact perturbation at critical L
    for t in range(2, 11):
        p_seq = poly_pow([1, 1, 1], t)
        deg = 2 * t
        for j in range(deg + 1):
            left = p_seq[j - 1] if j > 0 else 0
            right = p_seq[j + 1] if j < deg else 0
            require(p_seq[j] * p_seq[j] - left * right >= 1, "e3_turan_gap")

    e3_cnt = 0
    for t in (2, 3):
        p_seq = poly_pow([1, 1, 1], t)
        h_t = math.comb(t, 2) * pow(3, t - 1) + 2 * t * pow(5, t - 1)
        l_crit = 8 * pow(3, t) * h_t
        ft = math.factorial(t)
        for l_val in (t, 50, l_crit):
            lp_t = pow(l_val, t)
            lp_tm1 = pow(l_val, t - 1)
            for r in (0, 1, 2):
                tot = 3 * l_val + r
                c_seq, _ = hook_subset_coeffs(tot - t, t, 3)
                v_seq = [x * ft for x in c_seq]
                for j in range(2 * t + 1):
                    require(abs(v_seq[j] - lp_t * p_seq[j]) <= lp_tm1 * h_t, "e3_pert_bound")
                require(is_log_concave_full(v_seq), "e3_lc")
                e3_cnt += 1

    # 4) Full-scale t <= 2 for all e in [3, 15], M in [2t, 55]
    t2_cnt = 0
    for e in range(3, 16):
        for t in (0, 1, 2):
            for tot in range(2 * t, 56):
                c_seq, _ = hook_subset_coeffs(tot - t, t, e)
                require(is_log_concave_full(c_seq), "t_le_2_lc")
                t2_cnt += 1
    return syt_cnt, e4_cnt, e3_cnt, t2_cnt


MUTANTS = [
    ("c_add - c_rem", "c_add + c_rem"),
    ("l_crit = divmod(t * (t - 1) * (t + 1), 2)[0]", "l_crit = max(t, t - 1)"),
    ("require(not is_log_concave_full(bad_seq)", "require(is_log_concave_full(bad_seq)"),
    ("p_seq[j] * p_seq[j] - left * right >= 1", "p_seq[j] * p_seq[j] - left * right >= 2"),
    ("h_t = math.comb(t, 2) * pow(3, t - 1) + 2 * t * pow(5, t - 1)", "h_t = 1"),
    ("nrr_tr == [2, 2, 2]", "nrr_tr == [1, 2, 1]"),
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
    print("Hwang-Jang-Oh-Oh Conj 2(2) hook graded-dim log-concavity OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
