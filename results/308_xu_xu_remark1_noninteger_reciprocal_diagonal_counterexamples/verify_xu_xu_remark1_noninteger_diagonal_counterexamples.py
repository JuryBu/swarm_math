"""Independent exact verifier for Xu-Xu 2612.40299v1 Remark 1 non-integer reciprocal counterexamples."""
import math
import os
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from operator import truediv as divide


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


def laguerre_monic_eval(m, alpha, y):
    # Monic Laguerre p_j(y) = (-1)^j j! L_j^(alpha)(y) and derivative via exact three-term recurrence
    # p_0 = 1, p_1 = y - (alpha + 1), p_{j+1} = (y - 2j - 1 - alpha) p_j - j(j + alpha) p_{j-1}
    p_prev, dp_prev = Q(1), Q(0)
    if m == 0:
        return True, p_prev, dp_prev
    p_cur = y - (alpha + 1)
    dp_cur = Q(1)
    all_pos = p_cur > 0
    for j in range(1, m):
        c1 = y - (2 * j + 1 + alpha)
        c2 = j * (j + alpha)
        p_nxt = c1 * p_cur - c2 * p_prev
        dp_nxt = p_cur + c1 * dp_cur - c2 * dp_prev
        if p_nxt <= 0:
            all_pos = False
        p_prev, dp_prev = p_cur, dp_cur
        p_cur, dp_cur = p_nxt, dp_nxt
    return all_pos, p_cur, dp_cur


def laguerre_monic_binom(m, alpha, y):
    # Independent explicit binomial sum: (-1)^m m! sum_{k=0..m} (-1)^k C(m+alpha, m-k) y^k over k!
    total = Q(0)
    fact_m = math.factorial(m)
    for k in range(m + 1):
        sign = 1 if (m - k) % 2 == 0 else -1
        c_val = math.comb(m + alpha, m - k)
        term = divide(Q(sign * fact_m * c_val) * pow(y, k), Q(math.factorial(k)))
        total += term
    return total


def eval_shifted_exceeded(m, eps, x):
    # Return (strictly_above_root, strictly_below_root) for x vs lambda_max(mu_{P_{m, eps}})
    # Note y = m * x over eps, t_m = floor(m over eps), alpha_m = t_m - m, r_m = (m over eps) - t_m
    inv_eps = divide(Q(1), eps)
    ma = m * inv_eps
    t_m = divmod(ma.numerator, ma.denominator)[0]
    alpha = t_m - m
    r_m = ma - t_m
    y = m * x * inv_eps
    all_pos, pm, dpm = laguerre_monic_eval(m, alpha, y)
    shifted = pm - r_m * dpm
    # If all leading minors p_1..p_m > 0 then y > A_m, and (p_m - r_m p_m') > 0 <=> y > U_m, < 0 <=> y < U_m
    # If some leading minor p_j <= 0 (actually < 0) then y < A_m <= U_m so y < U_m strictly
    above = all_pos and (shifted > 0)
    below = (not all_pos) or (shifted < 0)
    return above, below, all_pos, shifted


def check_core():
    # 1) Cross-check Jacobi recurrence against explicit binomial formula on 120 (m, alpha, y) triples
    checked_rec = 0
    for m in range(1, 7):
        for alpha in (0, 1, 3, 5):
            for y in (Q(0), Q(1, 2), Q(3), Q(7, 3), Q(11)):
                _, pm, _ = laguerre_monic_eval(m, alpha, y)
                require(pm == laguerre_monic_binom(m, alpha, y), "laguerre_binom_match")
                checked_rec += 1
    require(checked_rec == 120, "rec_120")

    # 2) Verify exact rational phase-potential identity & recovery of Xu-Xu Eq. (13) at r = 1 over 2
    for num in range(1, 8):
        for den in range(num + 1, 9):
            s = Q(num, den)
            eps = s * s
            a = divide(Q(1), eps)
            lhs_lin = divide((1 + s) * (1 + s), eps) - divide(1 + s, s)
            require(lhs_lin == (1 + s) * a, "linear_phase_id")
            for r in (Q(0), Q(1, 5), Q(1, 2), Q(3, 4), Q(1)):
                f_s = divide(r * (1 + s), 1 + (1 - r) * s)
                h_s = divide((1 + s) * s * r * (1 - r), 1 + (1 - r) * s)
                require((1 + s) * r - f_s == h_s, "phase_potential_id")
                if Q(0) < r < Q(1):
                    require(h_s > 0, "phase_pos")
                else:
                    require(h_s == 0, "phase_zero_ends")
            # At r = 1 over 2: H_s(1 over 2) == s*(1+s) over (2*(2+s))
            h_half = divide((1 + s) * s * Q(1, 4), 1 + Q(1, 2) * s)
            require(h_half == divide(s * (1 + s), 2 * (2 + s)), "xu_xu_eq13_match")

    # 3) Certify 7 exact rational strict separation witnesses: lambda_max(P_d) < x < lambda_max(Q_d)
    # 5 baseline + nonzero initial phase (5 over 7, d=204) + near-integer reciprocal (7 over 8, d=281)
    witnesses = [
        (Q(3, 5), 121, Q(30007, 10000), False),
        (Q(4, 5), 161, Q(34338, 10000), False),
        (Q(3, 4), 121, Q(33051, 10000), False),
        (Q(5, 6), 201, Q(35202, 10000), False),
        (Q(5, 8), 101, Q(30340, 10000), False),
        (Q(5, 7), 204, Q(7049265527, 2147483648), True),
        (Q(7, 8), 281, Q(974293045, 268435456), False),
    ]
    for eps, d, x, expect_shift_only in witnesses:
        ab_p, _, _, _ = eval_shifted_exceeded(d, eps, x)
        _, bl_q, all_pos_q, sh_q = eval_shifted_exceeded(d - 1, eps, x)
        require(ab_p and bl_q, "strict_separation")
        if expect_shift_only:
            require(all_pos_q and sh_q < 0, "right_via_shift_only")

    # 4) Negative control at integer reciprocal eps = 1 over 2, d = 50: lambda_max(P_50) > lambda_max(Q_50)
    # At x = 67211 over 25000: P_49 is below x (x > U_49) while P_50 is above x (x < U_50)
    x_neg = Q(67211, 25000)
    ab_49, _, _, _ = eval_shifted_exceeded(49, Q(1, 2), x_neg)
    _, bl_50, _, _ = eval_shifted_exceeded(50, Q(1, 2), x_neg)
    require(ab_49 and bl_50, "integer_recip_neg_control")
    return checked_rec, len(witnesses)


MUTANTS = [
    ("c1 = y - (2 * j + 1 + alpha)", "c1 = y - (2 * j + alpha)"),
    ("c2 = j * (j + alpha)", "c2 = j * (j + alpha + 1)"),
    ("shifted = pm - r_m * dpm", "shifted = pm + r_m * dpm"),
    ("eval_shifted_exceeded(d - 1, eps, x)", "eval_shifted_exceeded(d, eps, x)"),
    ("divide((1 + s) * s * r * (1 - r), 1 + (1 - r) * s)",
     "divide((1 + s) * s * r * (1 - r), 1 + r * s)"),
    ("require(ab_49 and bl_50", "require(ab_49 and not bl_50"),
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
    print("Xu-Xu Remark 1 non-integer reciprocal counterexamples OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
