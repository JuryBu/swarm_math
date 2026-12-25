"""Independent exact verifier for Johnston 2612.40891v1 Prob 5 Boolean cube exact covering < 243."""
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


def private_pattern_exact(vecs, priv_cols, d):
    # Construct integer affine hyperplane weights for vectors with private columns, verify exactness on Q_d
    non_priv = [c for c in range(d) if c not in priv_cols]
    m_pow = 1 << len(non_priv)
    weights = [0] * d
    for bit_idx, c in enumerate(non_priv):
        weights[c] = 1 << bit_idx
    for v, pc in zip(vecs, priv_cols):
        tail_code = sum(weights[c] * v[c] for c in non_priv)
        weights[pc] = 2 * m_pow - tail_code
    target = 2 * m_pow
    require(any(w != 0 for w in weights), "nonzero_normal")
    hits = set()
    for mask in range(1 << d):
        vec = tuple((mask >> i) & 1 for i in range(d))
        if sum(weights[i] * vec[i] for i in range(d)) == target:
            hits.add(vec)
    require(hits == set(vecs), "exact_private_pattern")
    return weights, target


def check_core():
    # 1) Exact integer entropy threshold H(3 over 20) < 5 over 8 and Sauer-Shelah sums for d = 1..120
    require(pow(20, 160) < pow(2, 100) * pow(3, 24) * pow(17, 136), "entropy_3_20")
    for d in range(1, 121):
        s_lim = divmod(3 * d, 20)[0]
        trunc_sum = sum(math.comb(d, j) for j in range(s_lim + 1))
        require(pow(trunc_sum, 8) < (1 << (5 * d)), "sauer_shelah_all_d")

    # 2) Exact rational proof of constant < 728 over 3 < 243 and tight bracket [241.9538, 241.9539]
    require(pow(40, 8) < (1 << 15) * pow(11, 8), "pow2_15_8_ub")
    # ln(2) = 2 * sum_{k>=0} 1 over ((2k+1) * 3^(2k+1))
    ln2_lo = Q(0)
    for k in range(16):
        ln2_lo += Q(2, (2 * k + 1) * pow(3, 2 * k + 1))
    # Tail bounded above by geometric series with ratio 1 over 9: next_term * 9 over 8
    ln2_hi = ln2_lo + Q(2, 33 * pow(3, 33)) * Q(9, 8)
    require(ln2_lo > Q(56, 81) and Q(56, 81) > Q(11, 16), "ln2_simple_lb")
    # Crude bound matches report: 200 + (320 over 3) * (11 over 40) * (16 over 11) = 728 over 3 < 243
    crude = Q(200) + Q(320, 3) * Q(11, 40) * Q(16, 11)
    require(crude == Q(728, 3) and crude < 243, "crude_243")
    # Tight rational bracket for 2^(-15 over 8) via 8th-power integer check
    lo_x0 = Q(2726269, 10000000)
    hi_x0 = Q(2726270, 10000000)
    require(pow(lo_x0, 8) * (1 << 15) < 1 < pow(hi_x0, 8) * (1 << 15), "tight_x0")
    c_lo = Q(200) + divide(Q(320, 3) * lo_x0, ln2_hi)
    c_hi = Q(200) + divide(Q(320, 3) * hi_x0, ln2_lo)
    require(Q(2419538, 10000) < c_lo < c_hi < Q(2419539, 10000), "tight_const_241_95")

    # 3) Exhaustive private-coordinate and Cartesian product exact hyperplane verification (512 points in Q_9)
    vecs_a = [
        (1, 0, 0, 1, 0),
        (0, 1, 0, 0, 1),
        (0, 0, 1, 1, 1),
    ]
    wa, ta = private_pattern_exact(vecs_a, (0, 1, 2), 5)
    vecs_b = [
        (1, 0, 1, 0),
        (0, 1, 0, 1),
    ]
    wb, tb = private_pattern_exact(vecs_b, (0, 1), 4)
    # Also verify degenerate single-point & full-private (m=0) cases
    private_pattern_exact([(1, 0, 1)], (0,), 3)
    private_pattern_exact([(1, 0, 0), (0, 1, 0), (0, 0, 1)], (0, 1, 2), 3)
    # Cartesian product equation f(x) + K * g(y) = 0 on Q_9 (512 vertices)
    max_abs_f = max(abs(sum(wa[i] * ((m >> i) & 1) for i in range(5)) - ta) for m in range(1 << 5))
    k_big = max_abs_f + 1
    prod_hits = set()
    for mx in range(1 << 5):
        fx = sum(wa[i] * ((mx >> i) & 1) for i in range(5)) - ta
        for my in range(1 << 4):
            gy = sum(wb[j] * ((my >> j) & 1) for j in range(4)) - tb
            if fx + k_big * gy == 0:
                vx = tuple((mx >> i) & 1 for i in range(5))
                vy = tuple((my >> j) & 1 for j in range(4))
                prod_hits.add((vx, vy))
    want_prod = {(va, vb) for va in vecs_a for vb in vecs_b}
    require(prod_hits == want_prod, "cartesian_product_512")

    # 4) Exhaustive replacement DRC check on a 4x4 bipartite graph (t = 3 -> 64 ordered samples, 4^3=64)
    # Left vertices 0..3, right vertices 0..3, edges with density x = 10 over 16
    adj = [
        {0, 1, 2, 3},
        {0, 1, 2},
        {0, 1},
        {2},
    ]
    a_sz, b_sz, t_s = 4, 4, 3
    x_dens = Q(sum(len(s) for s in adj), a_sz * b_sz)
    sum_u = 0
    bad_pairs = [(u1, u2) for u1 in range(a_sz) for u2 in range(u1 + 1, a_sz) if len(adj[u1] & adj[u2]) < 2]
    sum_bad = 0
    best_surv = -1
    for s0 in range(b_sz):
        for s1 in range(b_sz):
            for s2 in range(b_sz):
                samp = {s0, s1, s2}
                u_set = [u for u in range(a_sz) if samp <= adj[u]]
                u_cnt = len(u_set)
                b_cnt = sum(1 for p, q in bad_pairs if p in u_set and q in u_set)
                sum_u += u_cnt
                sum_bad += b_cnt
                if u_cnt - b_cnt > best_surv:
                    best_surv = u_cnt - b_cnt
    eu = Q(sum_u, pow(b_sz, t_s))
    eb = Q(sum_bad, pow(b_sz, t_s))
    require(eu >= a_sz * pow(x_dens, t_s), "jensen_drc")
    require(best_surv >= 1 and Q(best_surv) >= eu - eb, "drc_existence")

    # 5) Counting lower-bound inequality sum_{j=0..n} C(2^n, j) <= (n + 1) * (2^n)^n over n! for n = 1..14
    for n in range(1, 15):
        nn = 1 << n
        m_sum = sum(math.comb(nn, j) for j in range(n + 1))
        rhs_num = (n + 1) * pow(nn, n)
        require(m_sum * math.factorial(n) <= rhs_num, "count_lb_ineq")
    return 120, len(prod_hits), best_surv


MUTANTS = [
    ("weights[pc] = 2 * m_pow - tail_code", "weights[pc] = 2 * m_pow + tail_code"),
    ("k_big = max_abs_f + 1", "k_big = 1"),
    ("Q(2419538, 10000) < c_lo", "Q(2419539, 10000) < c_lo"),
    ("pow(20, 160) < pow(2, 100)", "pow(20, 160) > pow(2, 100)"),
    ("crude == Q(728, 3)", "crude == Q(727, 3)"),
    ("m_sum * math.factorial(n) <= rhs_num", "m_sum * math.factorial(n + 1) <= rhs_num"),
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
    print("Johnston Prob 5 Boolean cube exact covering < 243 OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
