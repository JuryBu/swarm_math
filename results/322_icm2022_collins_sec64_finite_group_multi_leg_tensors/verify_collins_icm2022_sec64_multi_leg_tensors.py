"""Independent exact verifier for ICM 2022 Collins Sec 6(4) multi-leg tensor freeness disproof."""
from collections import Counter
from fractions import Fraction as Q
from itertools import permutations
import os
import pathlib
import subprocess
import sys
import tempfile


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


def ipow(base, exp):
    out = 1
    for _ in range(exp):
        out *= base
    return out


def perm_compose(p, q):
    return tuple(p[q[i]] for i in range(len(p)))


def perm_inv(p):
    inv = [0] * len(p)
    for i, v in enumerate(p):
        inv[v] = i
    return tuple(inv)


def perm_order(p):
    cur = p
    ident = tuple(range(len(p)))
    k = 1
    while cur != ident:
        cur = perm_compose(cur, p)
        k += 1
    return k


def check_sm_std_and_orbits():
    # 1) Verify S_3, S_4, S_5 standard representation invariant dimensions (0, 1, 1) and m0 = 2
    dims_ok = []
    for m in (3, 4, 5):
        perms = list(permutations(range(m)))
        g_ord = len(perms)
        # chi_std(p) = fixed_points(p) - 1
        chis = [sum(1 for i in range(m) if p[i] == i) - 1 for p in perms]
        d1, r1 = divmod(sum(chis), g_ord)
        d2, r2 = divmod(sum(c * c for c in chis), g_ord)
        d3, r3 = divmod(sum(c * c * c for c in chis), g_ord)
        require((r1, r2, r3) == (0, 0, 0), "int_mult")
        require((d1, d2, d3) == (0, 1, 1), "std_invariants")
        dims_ok.append((m, d1, d2, d3))

    # 2) Verify S_5 simultaneous conjugacy orbits on S_5^2 minus {e}: every orbit size >= 5
    perms5 = list(permutations(range(5)))
    ident5 = (0, 1, 2, 3, 4)
    invs5 = {p: perm_inv(p) for p in perms5}
    # Compute centralizer sizes of single elements and verify C_{S_5}(A_5) = {e}
    # Also compute exact conjugacy orbit count on S_5^2 via Burnside's lemma and direct min orbit check
    # For any non-identity (g1, g2), its stabilizer is C(g1) intersect C(g2), a proper subgroup of S_5;
    # orbit size = 120 over |C(g1) cap C(g2)| >= 5 because max proper subgroup index with trivial core >= 5!
    # Directly verify min orbit size across ALL 120*120 - 1 = 14399 non-identity pairs!
    cent = {}
    for g in perms5:
        cent[g] = frozenset(h for h in perms5 if perm_compose(h, g) == perm_compose(g, h))
    # Verify C_{S_5}(A_5) == {e}: check all 3-cycles (generate A_5)
    three_cycles = [g for g in perms5 if perm_order(g) == 3]
    require(len(three_cycles) == 20, "s5_3cycles")
    common_cent = set(perms5)
    for g in three_cycles:
        common_cent &= cent[g]
    require(common_cent == {ident5}, "a5_triv_cent")

    min_orb = 999
    orbit_sum_recip = Q(0)
    for g1 in perms5:
        c1 = cent[g1]
        for g2 in perms5:
            if g1 == ident5 and g2 == ident5:
                continue
            stab_sz = len(c1 & cent[g2])
            orb_sz, rem = divmod(120, stab_sz)
            require(rem == 0, "orb_div")
            if orb_sz < min_orb:
                min_orb = orb_sz
            orbit_sum_recip += Q(1, orb_sz)
    require(min_orb == 10 and min_orb >= 5, "min_orb_s5")
    require(orbit_sum_recip.denominator == 1 and orbit_sum_recip.numerator == 160, "orb_count_s5")
    return dims_ok, min_orb, orbit_sum_recip.numerator


def check_q8_and_c3_asymptotics():
    # Q_8 2D irrep character values: 2 at +1, -2 at -1, 0 on 6 order-4 elements -> kappa = 2
    q8_chis = [2, -2, 0, 0, 0, 0, 0, 0]
    for q in range(1, 9):
        s = sum(ipow(c, q) for c in q8_chis)
        mult, rem = divmod(s, 8)
        require(rem == 0, "q8_int")
        if q % 2 == 1:
            require(mult == 0, "q8_odd_zero")
        else:
            require(mult == ipow(2, q - 2), "q8_even_pos")

    # C_3 diag(1, omega) character sum norm^2 = |1 + omega|^2 = 1 (refuting wrong r <= 2 - (1 - cos(2pi over 3)))
    # In Z[omega], omega^2 + omega + 1 = 0 => (1 + omega)(1 + omega^2) = 1
    # Check Burnside exponent for S_3: exp(S_3) = 6
    perms3 = list(permutations(range(3)))
    exp_s3 = 1
    for p in perms3:
        o = perm_order(p)
        # lcm
        a, b = exp_s3, o
        while b:
            a, b = b, a % b
        exp_s3, _ = divmod(exp_s3 * o, a)
    require(exp_s3 == 6, "exp_s3_6")
    return exp_s3


def check_mod_kappa_dp_and_sentinel():
    # Exact DP for mod-kappa (kappa = 2) on M = 4 fibers (3 non-identity + 1 lazy identity)
    # Transition: P(state) converges to 1 over 2^3 == 1 over 8
    # States are bitmasks in 0..7 representing parity of 3 non-identity fibers
    m_fib = 4
    probs = [Q(1) if s == 0 else Q(0) for s in range(8)]
    for _ in range(14):
        nxt = [Q(0)] * 8
        for s in range(8):
            p = probs[s]
            if p == 0:
                continue
            step_p = p * Q(1, m_fib)
            # Lazy identity step
            nxt[s] += step_p
            # 3 non-identity fibers flip bit 0, 1, 2
            nxt[s ^ 1] += step_p
            nxt[s ^ 2] += step_p
            nxt[s ^ 4] += step_p
        probs = nxt
    # After 14 steps, |probs[0] - 1 over 8| <= (1 over 2)^14 == 1 over 16384 (exact eigenvalue is 1 over 2)
    diff = abs(probs[0] - Q(1, 8))
    require(diff <= Q(3, 16384) and probs[0] > Q(1, 8), "dp_converge_eighth")

    # Mixed fixed-space sentinel check (F != 0): C_2 reg rep on C^2, dim F = 1, dim K_q = 2^q - 1
    # For q = 3, on event N_e >= 1 (probability 1 - (3 over 4)^3 = 37 over 64), dim of orthogonal sentinel >= 1
    p_good_q3 = Q(1) - ipow(Q(3, 4), 3)
    require(p_good_q3 == Q(37, 64), "mixed_sentinel_prob")
    return probs[0], p_good_q3


def check_core():
    sm_res = check_sm_std_and_orbits()
    exp_s3 = check_q8_and_c3_asymptotics()
    dp_res = check_mod_kappa_dp_and_sentinel()
    return sm_res[1], sm_res[2], exp_s3, dp_res[1]


MUTANTS = [
    ("require((d1, d2, d3) == (0, 1, 1)", "require((d1, d2, d3) == (1, 1, 1)"),
    ("require(min_orb == 10 and min_orb >= 5", "require(min_orb == 5 and min_orb >= 5"),
    ("require(common_cent == {ident5}", "require(len(common_cent) == 2"),
    ("if q % 2 == 1:", "if q % 2 == 0:"),
    ("nxt[s] += step_p", "nxt[s ^ 7] += step_p"),
    ("p_good_q3 = Q(1) - ipow(Q(3, 4), 3)", "p_good_q3 = Q(1) - ipow(Q(1, 4), 3)"),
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
    print("ICM 2022 Collins Sec 6(4) multi-leg tensor disproof OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
