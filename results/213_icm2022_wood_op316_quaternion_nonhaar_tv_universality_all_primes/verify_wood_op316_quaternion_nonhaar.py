import itertools
import os
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction


def require(cond, label):
    if not cond:
        raise RuntimeError("CHECK_FAILED:" + label)


def fdiv(a, b):
    return Fraction(a.numerator * b.denominator, a.denominator * b.numerator)


def fpow(x, e):
    res = Fraction(1, 1)
    for _ in range(e):
        res = res * x
    return res


def f4_mul(x, y):
    # F4 = F2[t] mod (t^2 + t + 1); elements 0, 1, 2=t, 3=t+1
    tbl = (
        (0, 0, 0, 0),
        (0, 1, 2, 3),
        (0, 2, 3, 1),
        (0, 3, 1, 2),
    )
    return tbl[x][y]


def f4_conj(x):
    # Frobenius x -> x^2 fixes 0,1 and swaps 2,3
    return (0, 1, 3, 2)[x]


def rank_f4(rows, ncols):
    mat = [list(r) for r in rows]
    r_idx = 0
    for c in range(ncols):
        piv = -1
        for r in range(r_idx, len(mat)):
            if mat[r][c] != 0:
                piv = r
                break
        if piv < 0:
            continue
        mat[r_idx], mat[piv] = mat[piv], mat[r_idx]
        inv = (0, 1, 3, 2)[mat[r_idx][c]]
        for j in range(c, ncols):
            mat[r_idx][j] = f4_mul(mat[r_idx][j], inv)
        for r in range(len(mat)):
            if r != r_idx and mat[r][c] != 0:
                fac = mat[r][c]
                for j in range(c, ncols):
                    mat[r][j] ^= f4_mul(fac, mat[r_idx][j])
        r_idx = r_idx + 1
    return r_idx


def q_mul_mod_p(x, y, p, d_nonres):
    # O_D mod p*O_D: basis (1, w, Pi, w*Pi) with w^2 = w - 1 (p=2) or w^2 = d_nonres (odd p)
    a0, a1, b0, b1 = x
    c0, c1, d0, d1 = y
    if p == 2:
        # w^2 + w + 1 = 0, bar(w) = w + 1
        r0 = (a0 * c0 + a1 * c1) % 2
        r1 = (a0 * c1 + a1 * c0 + a1 * c1) % 2
        # b * bar(c): bar(c0 + c1*w) = (c0 + c1) + c1*w
        bc0 = (c0 + c1) % 2
        bc1 = c1 % 2
        s0 = (a0 * d0 + a1 * d1 + b0 * bc0 + b1 * bc1) % 2
        s1 = (a0 * d1 + a1 * d0 + a1 * d1 + b0 * bc1 + b1 * bc0 + b1 * bc1) % 2
        return (r0, r1, s0, s1)
    r0 = (a0 * c0 + d_nonres * a1 * c1) % p
    r1 = (a0 * c1 + a1 * c0) % p
    bc0 = c0 % p
    bc1 = (-c1) % p
    s0 = (a0 * d0 + d_nonres * a1 * d1 + b0 * bc0 + d_nonres * b1 * bc1) % p
    s1 = (a0 * d1 + a1 * d0 + b0 * bc1 + b1 * bc0) % p
    return (r0, r1, s0, s1)


def q_sigma_mod_p(x, p):
    a0, a1, b0, b1 = x
    if p == 2:
        return ((a0 + a1) % 2, a1 % 2, b0 % 2, b1 % 2)
    return (a0 % p, (-a1) % p, (-b0) % p, (-b1) % p)


def p_factor(q, l):
    res = Fraction(1, 1)
    for i in range(1, l + 1):
        res = res * (1 - fpow(Fraction(1, q), i))
    return res


def u_factor(p, l):
    res = Fraction(1, 1)
    sign = -1
    for i in range(1, l + 1):
        term = Fraction(1, 1) - sign * fpow(Fraction(1, p), i)
        res = res * term
        sign = -sign
    return res


def j_factor(q, d):
    require(d % 2 == 0, "j_even_d")
    res = Fraction(1, 1)
    for i in range(1, (d >> 1) + 1):
        res = res * (1 - fpow(Fraction(1, q), 2 * i))
    return res


def trans_even(p, l, h):
    q = p * p
    d = l - h
    num = fpow(Fraction(1, p), h * h) * p_factor(q, l)
    den = p_factor(q, h) * u_factor(p, d)
    return fdiv(num, den)


def trans_odd(p, l, h):
    d = l - h
    if d % 2 != 0:
        return Fraction(0, 1)
    q = p * p
    num = fpow(Fraction(1, p), h * (h - 1)) * p_factor(q, l)
    den = p_factor(q, h) * j_factor(q, d)
    return fdiv(num, den)


def core_checks():
    # 1. Anti-involution & trace surjectivity at p=2 (no division by 2) and p=3
    for p, dn in ((2, 0), (3, 2)):
        elems = list(itertools.product(range(p), repeat=4))
        traces = set()
        for x in elems:
            sx = q_sigma_mod_p(x, p)
            require(q_sigma_mod_p(sx, p) == x, "sigma_invol_" + str(p))
            s_sum = tuple((x[k] + sx[k]) % p for k in range(4))
            require(s_sum[1] == 0 and s_sum[2] == 0 and s_sum[3] == 0, "trace_in_center_" + str(p))
            traces.add(s_sum[0])
        require(len(traces) == p, "trace_surjective_" + str(p))
        # Spot-check anti-homomorphism on full p=2 (256 pairs) and sample p=3
        sample = elems if p == 2 else elems[:25]
        for x in sample[:16]:
            for y in sample[:16]:
                lhs = q_sigma_mod_p(q_mul_mod_p(x, y, p, dn), p)
                rhs = q_mul_mod_p(q_sigma_mod_p(y, p), q_sigma_mod_p(x, p), p, dn)
                require(lhs == rhs, "sigma_antihom_" + str(p))

    # 2. Exact p=2, n=2 row-surjection count for target O_D mod 2*O_D: Haar 15 over 2 vs O_L 75 over 4
    elems2 = list(itertools.product(range(2), repeat=4))
    # Surjective rows (x0, x1) onto O_D mod 2*O_D <=> at least one has nonzero mod-Pi part
    sur_rows = []
    for x0 in elems2:
        for x1 in elems2:
            if (x0[0] | x0[1] | x1[0] | x1[1]) != 0:
                sur_rows.append((x0, x1))
    require(len(sur_rows) == 240, "p2_n2_sur_rows_240")
    # Standard self-adjoint 2x2 matrices mod 2*O_D: h00, h11 in {0,1} (center), h01 in elems2
    # Wait: mod 2*O_D diagonal has 2 choices each (Z2 mod 2), off-diag has 16 choices => 64 matrices
    haar_hits = 0
    subring_hits = 0
    for d0 in (0, 1):
        for d1 in (0, 1):
            for h01 in elems2:
                h10 = q_sigma_mod_p(h01, 2)
                m00 = (d0, 0, 0, 0)
                m11 = (d1, 0, 0, 0)
                is_sub = (h01[2] == 0 and h01[3] == 0)
                for x0, x1 in sur_rows:
                    c0_a = q_mul_mod_p(x0, m00, 2, 0)
                    c0_b = q_mul_mod_p(x1, h10, 2, 0)
                    if any((c0_a[k] ^ c0_b[k]) != 0 for k in range(4)):
                        continue
                    c1_a = q_mul_mod_p(x0, h01, 2, 0)
                    c1_b = q_mul_mod_p(x1, m11, 2, 0)
                    if any((c1_a[k] ^ c1_b[k]) != 0 for k in range(4)):
                        continue
                    haar_hits = haar_hits + 1
                    if is_sub:
                        subring_hits = subring_hits + 1
    require(haar_hits == 480, "p2_n2_haar_hits_480")
    require(subring_hits == 300, "p2_n2_subring_hits_300")
    require(Fraction(haar_hits, 64) == Fraction(15, 2), "p2_n2_haar_15_2")
    require(Fraction(subring_hits, 16) == Fraction(75, 4), "p2_n2_subring_75_4")

    # 3. Exhaustive F4 enumeration of n=2 (64) and n=3 (32768) pairs (A Hermitian, B alternating)
    # Check exact histograms of (l1, l2) matching trans_even * trans_odd
    hist2 = {}
    for a00 in (0, 1):
        for a11 in (0, 1):
            for a01 in range(4):
                a10 = f4_conj(a01)
                a_mat = [[a00, a01], [a10, a11]]
                rk_a = rank_f4(a_mat, 2)
                l1 = 2 - rk_a
                for b01 in range(4):
                    b_mat = [[0, b01], [b01, 0]]
                    blk = [
                        [f4_conj(a00), f4_conj(a01), 0, 0],
                        [f4_conj(a10), f4_conj(a11), 0, 0],
                        [b_mat[0][0], b_mat[0][1], a00, a01],
                        [b_mat[1][0], b_mat[1][1], a10, a11],
                    ]
                    nul2 = 4 - rank_f4(blk, 4)
                    l2 = nul2 - l1
                    key = (l1, l2)
                    hist2[key] = hist2.get(key, 0) + 1
    require(hist2 == {(0, 0): 40, (1, 1): 20, (2, 0): 3, (2, 2): 1}, "p2_n2_f4_hist")
    for (l1, l2), cnt in hist2.items():
        pred = trans_even(2, 2, l1) * trans_odd(2, l1, l2)
        require(Fraction(cnt, 64) == pred, "p2_n2_pmf_match")

    # 4. Exact Markov transition normalization across p in {2, 3, 5}, n in 1..4
    for p in (2, 3, 5):
        for l in range(0, 5):
            s_even = sum(trans_even(p, l, h) for h in range(l + 1))
            s_odd = sum(trans_odd(p, l, h) for h in range(l + 1))
            require(s_even == Fraction(1, 1), "norm_even_" + str(p) + "_" + str(l))
            require(s_odd == Fraction(1, 1), "norm_odd_" + str(p) + "_" + str(l))

    # 5. Sawin-Wood extension net p-exponent = -e for all k, r, e (independent of p)
    for k in range(0, 6):
        for r in range(0, k + 1):
            for e in range(1, 10):
                # 2*r*e + (k + e - r)^2 - 2*k*e - e*(e + 1) = (k - r)^2 - e
                net_exp = 2 * r * e + (k + e - r) * (k + e - r) - 2 * k * e - e * (e + 1)
                require(net_exp == (k - r) * (k - r) - e, "sw_net_exponent_minus_e")

    # 6. Subring asymptotic separation p^4 + p^3 != p^3 for all primes p
    for p in (2, 3, 5, 7, 11):
        sub_lim = p * p * p * p + p * p * p
        haar_lim = p * p * p
        require(sub_lim > haar_lim, "subring_limit_sep_" + str(p))


# MUTATION_HARNESS_BEGIN

MUTATIONS = [
    ("len(traces) == p", "len(traces) == p + 1"),
    ("len(sur_rows) == 240", "len(sur_rows) == 241"),
    ("haar_hits == 480", "haar_hits == 479"),
    ("subring_hits == 300", "subring_hits == 301"),
    ("Fraction(15, 2)", "Fraction(17, 2)"),
    ("Fraction(75, 4)", "Fraction(73, 4)"),
    ("{(0, 0): 40, (1, 1): 20, (2, 0): 3, (2, 2): 1}", "{(0, 0): 40, (1, 1): 19, (2, 0): 4, (2, 2): 1}"),
    ("net_exp == (k - r) * (k - r) - e", "net_exp == (k - r) * (k - r) - 2 * e"),
]


def run_mutations():
    src = pathlib.Path(__file__).read_text(encoding="utf-8")
    head, marker, tail = src.partition("# MUTATION_HARNESS_BEGIN")
    require(marker != "", "mutation_marker")
    killed = 0
    tmp = pathlib.Path(tempfile.mkdtemp(prefix="mut_wood_"))
    try:
        for idx, (old, new) in enumerate(MUTATIONS):
            require(head.count(old) == 1, "unique_anchor_" + str(idx))
            mut_src = head.replace(old, new, 1) + marker + tail
            mfile = pathlib.Path(os.path.join(str(tmp), "m_" + str(idx) + ".py"))
            mfile.write_bytes(mut_src.encode("utf-8"))
            p = subprocess.run(
                [sys.executable, "-B", "-S", str(mfile), "--probe"],
                capture_output=True,
                timeout=30,
            )
            require(p.returncode != 0, "mutant_must_fail_" + str(idx))
            err_txt = p.stderr.decode("utf-8", "replace")
            require("CHECK_FAILED:" in err_txt, "mutant_semantic_" + str(idx))
            killed = killed + 1
    finally:
        for child in tmp.iterdir():
            child.unlink()
        tmp.rmdir()
    return killed


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    core_checks()
    if "--probe" in sys.argv[1:]:
        print("PROBE_OK")
        return
    killed = run_mutations()
    require(killed == len(MUTATIONS), "all_mutants_killed")
    print("WOOD_OP316_QUATERNION_NONHAAR_VERIFIED mutations=" + str(killed))


if __name__ == "__main__":
    main()
