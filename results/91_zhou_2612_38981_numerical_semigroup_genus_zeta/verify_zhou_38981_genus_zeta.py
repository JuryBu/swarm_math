import ast
import hashlib
import math
import os
import subprocess
import sys
import tempfile


def fail(msg):
    raise SystemExit(31)


def qdiv(a, b):
    q, r = divmod(a, b)
    if r != 0:
        fail("inexact_qdiv")
    return q


def rat_norm(n, d):
    if d < 0:
        n = -n
        d = -d
    g = math.gcd(abs(n), d)
    return (qdiv(n, g), qdiv(d, g))


def rat_add(p, q):
    return rat_norm(p[0] * q[1] + q[0] * p[1], p[1] * q[1])


def rat_sub(p, q):
    return rat_norm(p[0] * q[1] - q[0] * p[1], p[1] * q[1])


def rat_mul(p, q):
    return rat_norm(p[0] * q[0], p[1] * q[1])


def rat_lt(p, q):
    return p[0] * q[1] < q[0] * p[1]


def stern_brocot_cell(i, a, j, b):
    l_num, r_den = 0, 1
    h_num, s_den = 1, 1
    while True:
        p_num = l_num + h_num
        q_den = r_den + s_den
        lhs_x = i * q_den
        rhs_x = a * p_num
        lhs_y = j * q_den
        rhs_y = b * p_num
        if lhs_x <= rhs_x and rhs_y <= lhs_y:
            return (l_num, r_den, h_num, s_den, p_num, q_den)
        if lhs_y < rhs_y:
            h_num, s_den = p_num, q_den
        else:
            l_num, r_den = p_num, q_den


def true_apery_genus_frob(a, b, c):
    inf_val = a * b + a + b + c
    ap = [inf_val] * a
    ap[0] = 0
    for step in (b, c):
        g = math.gcd(a, step)
        loops = qdiv(a, g)
        for start in range(g):
            idx = start
            for _ in range(loops * 2):
                nxt = idx + step
                _, nidx = divmod(nxt, a)
                cand = ap[idx] + step
                if cand < ap[nidx]:
                    ap[nidx] = cand
                idx = nidx
    s_ap = sum(ap)
    max_ap = max(ap)
    frob = max_ap - a
    two_g = qdiv(2 * s_ap, a) - (a - 1)
    g_val = qdiv(two_g, 2)
    return (g_val, frob)


def check_zhou_lshape():
    pairs_cnt = 0
    triples_cnt = 0
    sym_cnt = 0
    total_genus_sum = 0
    for b in range(3, 29):
        for a in range(2, b):
            if math.gcd(a, b) != 1:
                continue
            pairs_cnt += 1
            gaps_seen = 0
            for i in range(1, a):
                for j in range(1, b):
                    c = a * j - b * i
                    if c <= 0:
                        continue
                    gaps_seen += 1
                    triples_cnt += 1
                    l_num, r_den, h_num, s_den, p_num, q_den = stern_brocot_cell(i, a, j, b)
                    if r_den * h_num - s_den * l_num != 1:
                        fail("farey_det")
                    cap_a = r_den * j - l_num * b
                    cap_b = h_num * a - s_den * i
                    cap_w = h_num * b - s_den * j
                    cap_z = r_den * i - l_num * a
                    if cap_a * cap_b - cap_w * cap_z != c:
                        fail("area_c")
                    if (cap_a - cap_w) * a + (cap_b - cap_z) * b != q_den * c:
                        fail("qc_rel")
                    if cap_a < cap_w or cap_b < cap_z:
                        fail("lshape_neg")
                    num_2g = cap_a * a + cap_b * b - q_den * cap_w * cap_z - a - b - c + 1
                    g_formula = qdiv(num_2g, 2)
                    min_wz = cap_w * a if cap_w * a <= cap_z * b else cap_z * b
                    f_formula = cap_a * a + cap_b * b - min_wz - a - b - c
                    g_true, f_true = true_apery_genus_frob(a, b, c)
                    if g_formula != g_true or f_formula != f_true:
                        fail("closed_mismatch")
                    nari_lhs = 2 * g_true - 1 - f_true
                    nari_rhs = min_wz - q_den * cap_w * cap_z
                    if nari_lhs != nari_rhs or nari_lhs < 0:
                        fail("nari_identity")
                    is_sym = (nari_lhs == 0)
                    is_rect = (cap_a == cap_w or cap_b == cap_z)
                    if is_sym != is_rect:
                        fail("sym_iff")
                    if is_sym:
                        sym_cnt += 1
                    total_genus_sum += g_true
            if 2 * gaps_seen != (a - 1) * (b - 1):
                fail("gap_count")
    if pairs_cnt != 214 or triples_cnt != 20781:
        fail("totals_anchor")
    if sym_cnt != 3450 or total_genus_sum != 2432944:
        fail("sym_gsum_anchor")
    return (pairs_cnt, triples_cnt, sym_cnt, total_genus_sum)


def atan_inv_bounds(m, terms_even):
    s = (0, 1)
    m2 = m * m
    p_m = m
    for k in range(terms_even):
        denom = (2 * k + 1) * p_m
        term = (1, denom) if (k % 2 == 0) else (-1, denom)
        s = rat_add(s, term)
        p_m *= m2
    lo = s
    hi = rat_add(lo, (1, (2 * terms_even + 1) * p_m))
    return (lo, hi)


def check_zeta_and_ob():
    a5_lo, a5_hi = atan_inv_bounds(5, 10)
    a239_lo, a239_hi = atan_inv_bounds(239, 4)
    pi_lo = rat_mul((4, 1), rat_sub(rat_mul((4, 1), a5_lo), a239_hi))
    pi_hi = rat_mul((4, 1), rat_sub(rat_mul((4, 1), a5_hi), a239_lo))
    z2_lo = rat_mul(rat_mul(pi_lo, pi_lo), (1, 6))
    z2_hi = rat_mul(rat_mul(pi_hi, pi_hi), (1, 6))

    s3 = (0, 1)
    binom = 1
    for k in range(1, 15):
        binom = qdiv(binom * (2 * k - 1) * (2 * k), k * k)
        denom = 2 * (k * k * k) * binom
        term = (5, denom) if (k % 2 == 1) else (-5, denom)
        s3 = rat_add(s3, term)
    z3_lo = s3
    binom15 = qdiv(binom * 29 * 30, 225)
    z3_hi = rat_add(z3_lo, (5, 2 * 3375 * binom15))

    e5 = (0, 1)
    for k in range(1, 81):
        k5 = k * k * k * k * k
        term = (1, k5) if (k % 2 == 1) else (-1, k5)
        e5 = rat_add(e5, term)
    e5_lo = e5
    e5_hi = rat_add(e5_lo, (1, 81 * 81 * 81 * 81 * 81))
    z5_lo = rat_mul((16, 15), e5_lo)
    z5_hi = rat_mul((16, 15), e5_hi)

    cg_lo = rat_sub(rat_mul(rat_mul(z2_lo, z3_lo), (z5_hi[1], z5_hi[0])), (5, 3))
    cg_hi = rat_sub(rat_mul(rat_mul(z2_hi, z3_hi), (z5_lo[1], z5_lo[0])), (5, 3))

    if not rat_lt((24022061, 100000000), cg_lo):
        fail("zeta_lo_bound")
    if not rat_lt(cg_hi, (24022063, 100000000)):
        fail("zeta_hi_bound")

    # Also certify Zhou Frobenius mean ratio from zeta(2), zeta(3), zeta(5) in (0.271257, 0.271259)
    cf_lo = rat_sub(rat_mul(rat_mul((2, 3), rat_mul(z2_lo, z3_lo)), (z5_hi[1], z5_hi[0])), (1, 1))
    cf_hi = rat_sub(rat_mul(rat_mul((2, 3), rat_mul(z2_hi, z3_hi)), (z5_lo[1], z5_lo[0])), (1, 1))
    if not rat_lt((271257, 1000000), cf_lo):
        fail("frob_mean_lo")
    if not rat_lt(cf_hi, (271259, 1000000)):
        fail("frob_mean_hi")

    checked_ob = 0
    for a, b in ((21, 34), (34, 55), (41, 43)):
        g0 = qdiv((a - 1) * (b - 1), 2)
        drop_sum = 0
        for i in range(1, a):
            for j in range(1, b):
                c = a * j - b * i
                if c <= 0:
                    continue
                l_num, r_den, h_num, s_den, p_num, q_den = stern_brocot_cell(i, a, j, b)
                cap_a = r_den * j - l_num * b
                cap_b = h_num * a - s_den * i
                cap_w = h_num * b - s_den * j
                cap_z = r_den * i - l_num * a
                g_c = qdiv(cap_a * a + cap_b * b - q_den * cap_w * cap_z - a - b - c + 1, 2)
                drop_sum += (g0 - g_c)
        mean_drop = rat_norm(drop_sum, g0)
        asymp_lo = rat_mul((a * b, 2), cg_lo)
        asymp_hi = rat_mul((a * b, 2), cg_hi)
        diff1 = rat_sub(mean_drop, asymp_lo)
        diff2 = rat_sub(asymp_hi, mean_drop)
        bound = (a + b, 1)
        if not (rat_lt(diff1, bound) and rat_lt(diff2, bound)):
            fail("ob_uniform")
        checked_ob += 1
    if checked_ob != 3:
        fail("ob_count")
    return 24022062


def get_mutations():
    return [
        ("r_den * h_num - s_den * l_num" + " != 1", "r_den * h_num - s_den * l_num" + " == 1"),
        ("cap_a * cap_b - cap_w * cap_z" + " != c", "cap_a * cap_b - cap_w * cap_z" + " != 1 + c"),
        ("(cap_a - cap_w) * a + (cap_b - cap_z) * b" + " != q_den * c", "(cap_a - cap_w) * a + (cap_b - cap_z) * b" + " != 1 + q_den * c"),
        ("num_2g = cap_a * a + cap_b * b - q_den * cap_w * cap_z" + " - a - b - c + 1", "num_2g = cap_a * a + cap_b * b - q_den * cap_w * cap_z" + " - a - b - c + 3"),
        ("f_formula = cap_a * a + cap_b * b - min_wz" + " - a - b - c", "f_formula = cap_a * a + cap_b * b - min_wz" + " - a - b - c + 1"),
        ("nari_rhs = min_wz - q_den" + " * cap_w * cap_z", "nari_rhs = min_wz + q_den" + " * cap_w * cap_z + 1"),
        ("is_sym != is_rect" + ":", "is_sym == is_rect" + ":"),
        ("2 * gaps_seen != (a - 1)" + " * (b - 1)", "2 * gaps_seen != 1 + (a - 1)" + " * (b - 1)"),
        ("pairs_cnt != 214 or triples_cnt" + " != 20781", "pairs_cnt != 214 or triples_cnt" + " != 20782"),
        ("sym_cnt != 3450 or total_genus_sum" + " != 2432944", "sym_cnt != 3451 or total_genus_sum" + " != 2432944"),
        ("rat_lt((24022061," + " 100000000), cg_lo)", "rat_lt((24022065," + " 100000000), cg_lo)"),
        ("rat_lt(cg_hi, (24022063," + " 100000000))", "rat_lt(cg_hi, (24022060," + " 100000000))"),
        ("rat_lt((271257," + " 1000000), cf_lo)", "rat_lt((271260," + " 1000000), cf_lo)"),
        ("rat_lt(cf_hi, (271259," + " 1000000))", "rat_lt(cf_hi, (271256," + " 1000000))"),
        ("z5_lo = rat_mul((16," + " 15), e5_lo)", "z5_lo = rat_mul((15," + " 15), e5_lo)"),
        ("cg_lo = rat_sub(rat_mul(rat_mul(z2_lo, z3_lo), (z5_hi[1], z5_hi[0])), (5," + " 3))", "cg_lo = rat_sub(rat_mul(rat_mul(z2_lo, z3_lo), (z5_hi[1], z5_hi[0])), (6," + " 3))"),
        ("bound = (a + b," + " 1)", "bound = (1," + " 100)"),
        ("checked_ob" + " != 3", "checked_ob" + " != 4"),
    ]


def self_static_and_mutation_audit():
    me = os.path.abspath(__file__)
    with open(me, "rb") as fh:
        raw = fh.read()
    if any(b >= 128 for b in raw):
        fail("non_ascii_byte")
    if 47 in raw:
        fail("slash_byte_present")
    src = raw.decode("ascii")
    tree = ast.parse(src)
    banned_node_names = {"As" + "sert", "D" + "iv", "Flo" + "orD" + "iv"}
    flt_type_name = "fl" + "oat"
    byt_type_name = "by" + "tes"
    for node in ast.walk(tree):
        if type(node).__name__ in banned_node_names:
            fail("banned_ast_node")
        if isinstance(node, ast.Constant):
            vtype = type(node.value).__name__
            if vtype == flt_type_name or vtype == byt_type_name:
                fail("banned_const_kind")

    muts = get_mutations()
    if len(muts) < 18:
        fail("too_few_muts")
    killed = 0
    with tempfile.TemporaryDirectory() as tmpd:
        for idx, (old_s, new_s) in enumerate(muts):
            if src.count(old_s) != 1:
                fail("anchor_not_unique")
            mut_src = src.replace(old_s, new_s, 1)
            mut_file = os.path.join(tmpd, "mut_" + str(idx) + ".py")
            with open(mut_file, "w", encoding="utf-8", newline=chr(10)) as mfh:
                mfh.write(mut_src)
            proc = subprocess.run(
                [sys.executable, "-B", "-S", mut_file, "--mut-child"],
                capture_output=True,
                text=True,
                encoding="utf-8",
                timeout=30,
            )
            if proc.returncode != 31 or proc.stderr != "":
                fail("mutant_survived")
            killed += 1
    return killed


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    is_child = ("--mut-child" in sys.argv)
    r1a = check_zhou_lshape()
    r1z = check_zeta_and_ob()
    if is_child:
        return
    killed = self_static_and_mutation_audit()
    payload = "|".join([
        "ZHOU_2612_38981_GENUS_ZETA_VERIFIED",
        "PAIRS=" + str(r1a[0]),
        "TRIPLES=" + str(r1a[1]),
        "SYM=" + str(r1a[2]),
        "GSUM=" + str(r1a[3]),
        "ZETA_PCT_E6=" + str(r1z),
        "MUTATIONS=" + str(killed),
    ])
    digest = hashlib.sha256(payload.encode("ascii")).hexdigest()[:16]
    sys.stdout.write(payload + "|SHA16=" + digest + chr(10))


if __name__ == "__main__":
    main()
