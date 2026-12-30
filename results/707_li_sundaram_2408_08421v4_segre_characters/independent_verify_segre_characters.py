"""Independent zero-shared-code verifier for Li-Sundaram ECA 2025 Conjectures 4.24-4.26.

Four orthogonal exact algebraic checks (pure Python 3.9+ standard library):
  1. Full Specht irreducible character tables of S_3 and S_4 (independently verifying row/column
     orthogonality), decomposing V_t via Young permutation modules M^lambda into exact Specht
     multiplicities m_lambda(t): directly confirms the regular sector lower bound
     m_lambda(t) >= (n!)^(t-2) * dim(S^lambda) > 0 for t >= 2 (Conjecture 4.26 / Prop. 4)
     and verifies [e_n] = (-1)^(n-1) chi(n-cycle) = 1 (Conjecture 4.24 / Cor. 2).
  2. Exact Fraction identity reconciling FPSAC 2025 Prop. 4.13(3) with (D_t - 1 + 6k)/24
     for t=2..7 and verifying the printed ECA discrepancy 12^(t-2) - 2^(t-2) (= 10 at t=3).
  3. Explicit integer chain-complex matrix verification of the split retraction r o s = id
     on B_3^(1) -> B_3^(2) across all rank sets J, checking R*S = I and d*S = S*d, d*R = R*d
     over Z (arbitrary coefficient ring, Conjecture 4.25 / Prop. 3).
  4. Odd-characteristic finite-field subspace lattice over F_3^3 (28 subspaces) with explicit
     Singer matrix for x^3 - x + 1 (order 26) vs. coordinate-swap matrix over F_3^2 and F_2^2.
"""
import ast
from fractions import Fraction
import math
import subprocess
import sys
import tempfile
from pathlib import Path

for _stream in (sys.stdout, sys.stderr):
    _stream.reconfigure(encoding="utf-8", newline="\n")


class Fail(Exception):
    pass


def need(cond, tag):
    if not cond:
        raise Fail(tag)


# ---- 1. Full S_3 & S_4 Character Tables, Specht Multiplicities & Regular Sector Bound ----
# Conjugacy classes of S_3: (1,1,1), (2,1), (3) with sizes 1, 3, 2
S3_CLASSES = ((1, 1, 1), (2, 1), (3,))
S3_SIZES = (1, 3, 2)
S3_IRREPS = {
    (3,): (1, 1, 1),
    (2, 1): (2, 0, -1),
    (1, 1, 1): (1, -1, 1),
}
# Young permutation characters M^lambda on S_3 classes and coefficients c_lambda in Thm 4.20(3)
# For B_3: c_(3) = 1, c_(2,1) = -2, c_(1,1,1) = 1
S3_YOUNG = (
    ((3,), 1, (1, 1, 1)),
    ((2, 1), -2, (3, 1, 0)),
    ((1, 1, 1), 1, (6, 0, 0)),
)

# Conjugacy classes of S_4: (1^4), (2,1,1), (2,2), (3,1), (4) with sizes 1, 6, 3, 8, 6
S4_CLASSES = ((1, 1, 1, 1), (2, 1, 1), (2, 2), (3, 1), (4,))
S4_SIZES = (1, 6, 3, 8, 6)
S4_IRREPS = {
    (4,): (1, 1, 1, 1, 1),
    (3, 1): (3, 1, -1, 0, -1),
    (2, 2): (2, 0, 2, -1, 0),
    (2, 1, 1): (3, -1, -1, 0, 1),
    (1, 1, 1, 1): (1, -1, 1, 1, -1),
}
S4_YOUNG = (
    ((4,), -1, (1, 1, 1, 1, 1)),
    ((3, 1), 2, (4, 2, 0, 1, 0)),
    ((2, 2), 1, (6, 2, 2, 0, 0)),
    ((2, 1, 1), -3, (12, 2, 0, 0, 0)),
    ((1, 1, 1, 1), 1, (24, 0, 0, 0, 0)),
)


def verify_orthogonality(sizes, irreps, order):
    need(sum(sizes) == order, "group_order_sum")
    keys = list(irreps.keys())
    for i, k1 in enumerate(keys):
        for j, k2 in enumerate(keys):
            v1 = irreps[k1]
            v2 = irreps[k2]
            inner = sum(s * a * b for s, a, b in zip(sizes, v1, v2))
            need(inner == (order if i == j else 0), "char_ortho")


def decompose_specht(sizes, irreps, order, chi):
    mults = {}
    for shape, irr in irreps.items():
        num = sum(s * a * b for s, a, b in zip(sizes, chi, irr))
        need(num % order == 0, "integral_specht_mult")
        mults[shape] = num // order
    return mults


def verify_specht_and_regular_sector():
    verify_orthogonality(S3_SIZES, S3_IRREPS, 6)
    verify_orthogonality(S4_SIZES, S4_IRREPS, 24)

    # S_3 for t = 1, 2, 3
    for t in (1, 2, 3):
        chi3 = tuple(
            sum(coeff * (row[idx] ** t) for _, coeff, row in S3_YOUNG)
            for idx in range(3)
        )
        # Conjecture 4.24 detector: [e_3] = (-1)^2 * chi3(3-cycle) = 1
        need(((-1) ** 2) * chi3[2] == 1, "s3_conj424_en_eq_1")
        mults3 = decompose_specht(S3_SIZES, S3_IRREPS, 6, chi3)
        if t == 2:
            need(chi3[0] == 19, "s3_t2_dim_19")
            need(mults3 == {(3,): 3, (2, 1): 6, (1, 1, 1): 4}, "s3_t2_specht_exact")
        if t >= 2:
            reg_copies = 6 ** (t - 2)
            for sh, irr in S3_IRREPS.items():
                need(mults3[sh] >= reg_copies * irr[0], "s3_regular_sector_bound")

    # S_4 for t = 1, 2, 3, 4
    s4_t2_sum = 0
    for t in (1, 2, 3, 4):
        chi4 = tuple(
            sum(coeff * (row[idx] ** t) for _, coeff, row in S4_YOUNG)
            for idx in range(5)
        )
        # Conjecture 4.24 detector: [e_4] = (-1)^3 * chi4(4-cycle) = 1
        need(((-1) ** 3) * chi4[4] == 1, "s4_conj424_en_eq_1")
        mults4 = decompose_specht(S4_SIZES, S4_IRREPS, 24, chi4)
        # Reconstruct dimension from Specht multiplicities
        dim_check = sum(mults4[sh] * S4_IRREPS[sh][0] for sh in S4_IRREPS)
        need(dim_check == chi4[0], "s4_dim_reconstruct")
        if t == 2:
            need(chi4[0] == 211, "s4_t2_dim_211")
            s4_t2_sum = sum(mults4.values())
            need(all(m >= 1 for m in mults4.values()), "s4_t2_full_support")
        if t >= 2:
            reg_copies = 24 ** (t - 2)
            for sh, irr in S4_IRREPS.items():
                need(mults4[sh] >= reg_copies * irr[0], "s4_regular_sector_bound")
    return s4_t2_sum


# ---- 2. Exact FPSAC 2025 vs ECA 2025 Quartic Errata Reconciliation ----
def verify_quartic_fpsac_eca_reconciliation():
    expected_gamma = (0, 9, 375, 11309, 301085, 7591669, 186637045)
    for t in range(1, 8):
        k = (2 ** (t - 1)) - 1
        d_t = (24 ** t) - 3 * (12 ** t) + (6 ** t) + 2 * (4 ** t) - 1
        gamma_char = Fraction(d_t - 1 + 6 * k, 24)
        need(gamma_char.denominator == 1 and int(gamma_char) == expected_gamma[t - 1], "gamma_exact")
        if t >= 2:
            # FPSAC 2025 Prop. 4.13(3) closed expression:
            # (4^(t-1) - 1)/3 + (3 * 6^(t-2) + 2^(t-2))/2 - 18 * 12^(t-2) + 24^(t-1)
            fpsac_expr = (
                Fraction((4 ** (t - 1)) - 1, 3)
                + Fraction(3 * (6 ** (t - 2)) + (2 ** (t - 2)), 2)
                - 18 * (12 ** (t - 2))
                + (24 ** (t - 1))
            )
            need(fpsac_expr == gamma_char, "fpsac_matches_gamma")
            # Printed ECA discrepancy = 12^(t-2) - 2^(t-2) (equals 10 at t=3 => 385 vs 375)
            eca_err = (12 ** (t - 2)) - (2 ** (t - 2))
            if t == 3:
                need(int(gamma_char) + eca_err == 385 and eca_err == 10, "eca_t3_385_vs_375")
    return expected_gamma[2]


# ---- 3. Explicit Z-Linear Chain-Complex Retraction R*S = I & Boundary Commutation ----
def segre_elements(n, t, rank):
    elems = []
    # Proper subsets of {0..n-1} of cardinality rank
    subs = [m for m in range(1, (1 << n) - 1) if bin(m).count("1") == rank]
    if t == 1:
        return [(s,) for s in subs]
    if t == 2:
        return [(a, b) for a in subs for b in subs]
    raise Fail("unsupported_t")


def poset_le(u, v):
    return all((a & b) == a for a, b in zip(u, v))


def build_chains(n, t, ranks):
    """Build ALL strict chains of poset B_n^(t)(ranks), grouped by chain length k=0..len(ranks)."""
    all_ch = [()]
    for r in ranks:
        lv = segre_elements(n, t, r)
        all_ch = all_ch + [ch + (el,) for ch in all_ch for el in lv if not ch or poset_le(ch[-1], el)]
    by_len = {k: [] for k in range(len(ranks) + 1)}
    for ch in all_ch:
        by_len[len(ch)].append(ch)
    return by_len


def boundary_matrix(high_chains, low_chains):
    low_idx = {ch: i for i, ch in enumerate(low_chains)}
    mat = [[0] * len(high_chains) for _ in range(len(low_chains))]
    for j, ch in enumerate(high_chains):
        for i in range(len(ch)):
            face = ch[:i] + ch[i + 1:]
            sign = 1 if (i % 2 == 0) else -1
            mat[low_idx[face]][j] += sign
    return mat


def mat_mul_int(a, b):
    nrows = len(a)
    ncols = len(b[0]) if b else 0
    mid = len(b)
    out = [[0] * ncols for _ in range(nrows)]
    for i in range(nrows):
        ai = a[i]
        oi = out[i]
        for k in range(mid):
            aik = ai[k]
            if aik:
                bk = b[k]
                for j in range(ncols):
                    oi[j] += aik * bk[j]
    return out


def verify_integer_chain_retraction():
    """Verify R*S = I and boundary commutation d*S = S*d, d*R = R*d over Z on B_3^(1)->B_3^(2)."""
    checked_ranks = 0
    for ranks in ((1,), (2,), (1, 2)):
        c1 = build_chains(3, 1, ranks)
        c2 = build_chains(3, 2, ranks)
        exp1 = 6 if ranks == (1, 2) else 3
        exp2 = 36 if ranks == (1, 2) else 9
        need(len(c1[len(ranks)]) == exp1, "chain_count_b3_1")
        need(len(c2[len(ranks)]) == exp2, "chain_count_b3_2")
        # Build chain map matrices S_k: C_k(B3^(1)) -> C_k(B3^(2)) and R_k: C_k(B3^(2)) -> C_k(B3^(1))
        s_mats = {}
        r_mats = {}
        for k in range(len(ranks) + 1):
            idx1 = {ch: i for i, ch in enumerate(c1[k])}
            idx2 = {ch: i for i, ch in enumerate(c2[k])}
            s_m = [[0] * len(c1[k]) for _ in range(len(c2[k]))]
            r_m = [[0] * len(c2[k]) for _ in range(len(c1[k]))]
            for j, ch in enumerate(c1[k]):
                img = tuple((el[0], el[0]) for el in ch)
                need(img in idx2, "retraction_img_in_poset")
                s_m[idx2[img]][j] = 1
            for j, ch in enumerate(c2[k]):
                img = tuple((el[0],) for el in ch)
                r_m[idx1[img]][j] = 1
            # Verify R_k * S_k == I over Z!
            rs = mat_mul_int(r_m, s_m)
            eye = [[1 if i == j else 0 for j in range(len(c1[k]))] for i in range(len(c1[k]))]
            need(rs == eye, "retraction_RS_eq_I")
            s_mats[k] = s_m
            r_mats[k] = r_m
        # Verify boundary commutation d_k * S_k == S_{k-1} * d_k, d_k * R_k == R_{k-1} * d_k, and d^2 == 0
        d1_mats = {}
        d2_mats = {}
        for k in range(1, len(ranks) + 1):
            d1 = boundary_matrix(c1[k], c1[k - 1])
            d2 = boundary_matrix(c2[k], c2[k - 1])
            d1_mats[k] = d1
            d2_mats[k] = d2
            need(mat_mul_int(d2, s_mats[k]) == mat_mul_int(s_mats[k - 1], d1), "chain_map_S")
            need(mat_mul_int(d1, r_mats[k]) == mat_mul_int(r_mats[k - 1], d2), "chain_map_R")
            if k >= 2:
                z1 = [[0] * len(c1[k]) for _ in range(len(c1[k - 2]))]
                z2 = [[0] * len(c2[k]) for _ in range(len(c2[k - 2]))]
                need(mat_mul_int(d1_mats[k - 1], d1) == z1, "boundary_sq_zero_b1")
                need(mat_mul_int(d2_mats[k - 1], d2) == z2, "boundary_sq_zero_b2")
        checked_ranks += 1
    return checked_ranks


# ---- 4. Odd-Characteristic F_3^3 Singer Cycle (Order 26) & Coordinate Swap Counterexample ----
def vec_add_mod(u, v, q):
    return tuple((a + b) % q for a, b in zip(u, v))


def vec_scale_mod(c, u, q):
    return tuple((c * a) % q for a in u)


def mat_vec_mod(m, v, q):
    return tuple(sum(row[j] * v[j] for j in range(len(v))) % q for row in m)


def verify_f3_singer_and_swap():
    """Verify Singer matrix of x^3 - x + 1 over F_3^3 (order 26) and swap lines over F_3^2 / F_2^2."""
    # All vectors in F_3^3 (27 vectors)
    vecs3 = [(a, b, c) for a in range(3) for b in range(3) for c in range(3)]
    # Companion matrix of primitive polynomial x^3 - x + 1 = x^3 + 2x + 1 over F_3:
    # x^3 = x - 1 = x + 2 (mod 3)
    singer = (
        (0, 0, 2),
        (1, 0, 1),
        (0, 1, 0),
    )
    # Check exact multiplicative order = 26 on nonzero vector (1, 0, 0)
    v = (1, 0, 0)
    orb = set()
    for step in range(1, 27):
        v = mat_vec_mod(singer, v, 3)
        orb.add(v)
        if step < 26:
            need(v != (1, 0, 0), "singer_not_early_period")
    need(v == (1, 0, 0) and len(orb) == 26, "singer_order_26")

    # Enumerate all 1D lines (13) and 2D planes (13) in F_3^3
    lines = set()
    for w in vecs3:
        if w != (0, 0, 0):
            sp = frozenset(vec_scale_mod(c, w, 3) for c in range(3))
            lines.add(sp)
    planes = set()
    for l1 in lines:
        w1 = next(x for x in l1 if x != (0, 0, 0))
        for l2 in lines:
            if l2 == l1:
                continue
            w2 = next(x for x in l2 if x != (0, 0, 0))
            pl = frozenset(
                vec_add_mod(vec_scale_mod(a, w1, 3), vec_scale_mod(b, w2, 3), 3)
                for a in range(3)
                for b in range(3)
            )
            planes.add(pl)
    need(len(lines) == 13 and len(planes) == 13, "f3_3_subspace_counts")

    # Verify Singer matrix fixes ZERO proper subspaces (0 lines, 0 planes)
    fixed_lines = [s for s in lines if frozenset(mat_vec_mod(singer, x, 3) for x in s) == s]
    fixed_planes = [s for s in planes if frozenset(mat_vec_mod(singer, x, 3) for x in s) == s]
    need(len(fixed_lines) == 0 and len(fixed_planes) == 0, "singer_no_proper_fixed")

    # Verify coordinate swap in F_q^2: q=3 fixes 2 lines => [e_2] = 1 - 2^t; q=2 fixes 1 line => 0
    swap2 = ((0, 1), (1, 0))
    fixed_counts = {}
    for q in (2, 3, 5):
        lines2 = set()
        for a in range(q):
            for b in range(q):
                if a or b:
                    sp = frozenset(((c * a) % q, (c * b) % q) for c in range(q))
                    lines2.add(sp)
        need(len(lines2) == q + 1, "fq2_line_count")
        fl = [s for s in lines2 if frozenset(mat_vec_mod(swap2, x, q) for x in s) == s]
        fixed_counts[q] = len(fl)
    need(fixed_counts == {2: 1, 3: 2, 5: 2}, "swap_fixed_lines_parity")
    # For t=2: odd char trace on H_0 is 2^2 - 1 = 3, so [e_2] = -3 != 1; char 2 gives 0 != 1
    e2_odd_t2 = -(fixed_counts[3] ** 2 - 1)
    e2_even_t2 = -(fixed_counts[2] ** 2 - 1)
    need(e2_odd_t2 == -3 and e2_even_t2 == 0, "swap_e2_counterexample")
    return len(lines), len(planes)


def audit_source():
    src = Path(__file__).read_text(encoding="utf-8")
    tree = ast.parse(src)
    for node in ast.walk(tree):
        need(not isinstance(node, ast.Div), "no_ast_div")
        need(not isinstance(node, ast.Assert), "no_assert")
        if isinstance(node, ast.Attribute):
            need(node.attr != "write_text", "no_write_text")


def run_all(verbose=True):
    audit_source()
    s4_sum = verify_specht_and_regular_sector()
    g3 = verify_quartic_fpsac_eca_reconciliation()
    rk_n = verify_integer_chain_retraction()
    ln_n, pl_n = verify_f3_singer_and_swap()
    if verbose:
        print("INDEP_SPECHT_REG s4_t2_mult_sum=%d regular_sector=PASS" % s4_sum)
        print("INDEP_FPSAC_ECA gamma3=%d discrepancy_t3=10" % g3)
        print("INDEP_Z_RETRACT ranks_checked=%d F3_3_lines=%d planes=%d" % (rk_n, ln_n, pl_n))


# MUTATION_MARKER
MUTANTS = [
    ("(2, 1): (2, 0, -1),", "(2, 1): (2, 0, 1),"),
    ("((2, 1), -2, (3, 1, 0)),", "((2, 1), 2, (3, 1, 0)),"),
    ("((2, 1, 1), -3, (12, 2, 0, 0, 0)),", "((2, 1, 1), -2, (12, 2, 0, 0, 0)),"),
    ("need(chi3[0] == 19, \"s3_t2_dim_19\")", "need(chi3[0] == 18, \"s3_t2_dim_19\")"),
    ("reg_copies = 6 ** (t - 2)", "reg_copies = 6 ** (t - 1)"),
    ("need(((-1) ** 3) * chi4[4] == 1,", "need(((-1) ** 2) * chi4[4] == 1,"),
    ("need(chi4[0] == 211, \"s4_t2_dim_211\")", "need(chi4[0] == 210, \"s4_t2_dim_211\")"),
    ("reg_copies = 24 ** (t - 2)", "reg_copies = 24 ** (t - 1)"),
    ("k = (2 ** (t - 1)) - 1", "k = (2 ** t) - 1"),
    ("gamma_char = Fraction(d_t - 1 + 6 * k, 24)", "gamma_char = Fraction(d_t + 1 + 6 * k, 24)"),
    ("- 18 * (12 ** (t - 2))", "- 17 * (12 ** (t - 2))"),
    ("eca_err = (12 ** (t - 2)) - (2 ** (t - 2))", "eca_err = (12 ** (t - 2)) + (2 ** (t - 2))"),
    ("return all((a & b) == a for a, b in zip(u, v))",
     "return all((a | b) == a for a, b in zip(u, v))"),
    ("sign = 1 if (i % 2 == 0) else -1", "sign = 1"),
    ("img = tuple((el[0], el[0]) for el in ch)", "img = tuple((el[0], 1) for el in ch)"),
    ("(0, 0, 2),", "(0, 0, 1),"),
    ("(1, 0, 1),", "(1, 0, 2),"),
    ("need(v == (1, 0, 0) and len(orb) == 26,", "need(v == (1, 0, 0) and len(orb) == 13,"),
    ("need(len(lines) == 13 and len(planes) == 13,", "need(len(lines) == 12 and len(planes) == 13,"),
    ("need(len(fixed_lines) == 0 and len(fixed_planes) == 0,",
     "need(len(fixed_lines) == 1 and len(fixed_planes) == 0,"),
    ("swap2 = ((0, 1), (1, 0))", "swap2 = ((1, 0), (0, 1))"),
    ("need(e2_odd_t2 == -3 and e2_even_t2 == 0,", "need(e2_odd_t2 == 1 and e2_even_t2 == 0,"),
]


def child_flags():
    return (
        int(sys.flags.dont_write_bytecode),
        int(sys.flags.no_site),
        int(sys.flags.optimize),
    )


def run_mutations():
    raw = Path(__file__).read_bytes()
    marker = b"# MUTATION_MARKER"
    head, tail = raw.split(marker, 1)
    f_b, f_s, f_o = child_flags()
    cmd_base = [sys.executable]
    if f_b:
        cmd_base.append("-B")
    if f_s:
        cmd_base.append("-S")
    if f_o:
        cmd_base.append("-" + "O" * f_o)
    sig = "%d,%d,%d" % (f_b, f_s, f_o)
    with tempfile.TemporaryDirectory(prefix="indep-segre-mut-") as td:
        target = Path(td).joinpath("mut_trial.py")
        cmd = cmd_base + [str(target), "--child", sig]
        target.write_bytes(raw)
        base = subprocess.run(cmd, capture_output=True, timeout=60, check=False)
        need(base.returncode == 0 and base.stdout == b"PASS\n" and base.stderr == b"", "baseline_failed")
        killed = 0
        for idx, (old_s, new_s) in enumerate(MUTANTS, 1):
            old_b = old_s.encode("ascii")
            new_b = new_s.encode("ascii")
            need(head.count(old_b) == 1, "mutant_locate_%d" % idx)
            mut_bytes = head.replace(old_b, new_b, 1) + marker + tail
            diff_lines = sum(1 for x, y in zip(raw.splitlines(), mut_bytes.splitlines()) if x != y)
            need(diff_lines == 1 and raw.count(b"\n") == mut_bytes.count(b"\n"), "mutant_multiline_%d" % idx)
            target.write_bytes(mut_bytes)
            res = subprocess.run(cmd, capture_output=True, timeout=60, check=False)
            if res.returncode == 41 and res.stdout.startswith(b"FAIL: ") and res.stderr == b"":
                killed += 1
            else:
                raise Fail("mutant_surv_%d_rc_%d" % (idx, res.returncode))
    print("INDEP_MUTATIONS_KILLED %d/%d" % (killed, len(MUTANTS)))


if __name__ == "__main__":
    if sys.argv[1:2] == ["--child"]:
        f_b, f_s, f_o = child_flags()
        if sys.argv[2:] != ["%d,%d,%d" % (f_b, f_s, f_o)]:
            sys.exit(53)
        try:
            run_all(verbose=False)
        except Fail as exc:
            print("FAIL: %s" % exc)
            sys.exit(41)
        print("PASS")
    elif sys.argv[1:] == ["--mutate"]:
        run_mutations()
    elif not sys.argv[1:]:
        run_all(verbose=True)
    else:
        sys.exit(2)
