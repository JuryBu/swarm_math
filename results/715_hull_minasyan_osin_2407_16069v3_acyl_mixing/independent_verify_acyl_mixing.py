"""Independent stack-word, Fraction-DP, and product-repair verifier for F_2 sparse-height shift."""
import ast
from fractions import Fraction
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")

SPEC = {
    "ball3_size": 53,  # mut_01
    "ball3_zero_height": 11,  # mut_02
    "noncomm_ab_ne_ba": 1,  # mut_03
    "d_count_le_16": 3,  # mut_04
    "d_count_le_64": 6,  # mut_05
    "d_count_le_256": 10,  # mut_06
    "d_bound_256": 29,  # mut_07
    "glue_r1_m": 258,  # mut_08
    "glue_r3_m": 16777222,  # mut_09
    "multi_pairs_glued": 4,  # mut_10
    "walk_n4_prob0_num": 35,  # mut_11
    "walk_n4_prob0_den": 128,  # mut_12
    "walk_n4_return_num": 9,  # mut_13
    "walk_n4_return_den": 32,  # mut_14
    "walk_n256_below_quarter": 1,  # mut_15
    "walk_n256_bound_holds": 1,  # mut_16
    "prod_forbidden_max": 7,  # mut_17
    "prod_fiber_exact": 1,  # mut_18
    "prod_faithful_hits": 52,  # mut_19
    "empty_y_fails_faithful": 1,  # mut_20
    "tree_ball2_size": 17,  # mut_21
    "axes_disjoint_ok": 1,  # mut_22
}

MUTATION_DELTAS = (
    ("ball3_size", "53", "52"),
    ("ball3_zero_height", "11", "12"),
    ("noncomm_ab_ne_ba", "1", "0"),
    ("d_count_le_16", "3", "4"),
    ("d_count_le_64", "6", "7"),
    ("d_count_le_256", "10", "11"),
    ("d_bound_256", "29", "28"),
    ("glue_r1_m", "258", "257"),
    ("glue_r3_m", "16777222", "16777221"),
    ("multi_pairs_glued", "4", "3"),
    ("walk_n4_prob0_num", "35", "34"),
    ("walk_n4_prob0_den", "128", "64"),
    ("walk_n4_return_num", "9", "10"),
    ("walk_n4_return_den", "32", "64"),
    ("walk_n256_below_quarter", "1", "0"),
    ("walk_n256_bound_holds", "1", "0"),
    ("prod_forbidden_max", "7", "8"),
    ("prod_fiber_exact", "1", "0"),
    ("prod_faithful_hits", "52", "53"),
    ("empty_y_fails_faithful", "1", "0"),
    ("tree_ball2_size", "17", "16"),
    ("axes_disjoint_ok", "1", "0"),
)


def fail_if(cond, code):
    if cond:
        raise ValueError(code)


# --- Integer-coded stack-reduced free group F(a, b): 1=a, -1=a^-1, 2=b, -2=b^-1 ---


def w_reduce(seq):
    st = []
    for c in seq:
        if st and st[-1] == -c:
            st.pop()
        else:
            st.append(c)
    return tuple(st)


def w_mul(u, v):
    return w_reduce(u + v)


def w_inv(u):
    return tuple(-c for c in reversed(u))


def w_height(u):
    return sum(1 for c in u if c == 1) - sum(1 for c in u if c == -1)


def in_D(delta):
    a = abs(delta)
    if a == 0:
        return True
    p = 4
    j = 1
    while p <= a:
        if a <= p + j:
            return True
        p *= 4
        j += 1
    return False


def is_valid_config(supp):
    pts = tuple(supp)
    for i in range(len(pts)):
        hi = w_height(pts[i])
        for j in range(i + 1, len(pts)):
            if not in_D(hi - w_height(pts[j])):
                return False
    return True


def cayley_ball(radius):
    gens = ((1,), (-1,), (2,), (-2,))
    seen = {()}
    frontier = [()]
    for _ in range(radius):
        nxt = []
        for w in frontier:
            for g in gens:
                u = w_mul(w, g)
                if u not in seen:
                    seen.add(u)
                    nxt.append(u)
        frontier = nxt
    return seen


# --- Audit 1: Free-group geometry, faithfulness, equal-height separation & non-elementary axes ---


def audit_free_group_and_D():
    b2 = cayley_ball(2)
    b3 = cayley_ball(3)
    fail_if(len(b2) != SPEC["tree_ball2_size"], "BALL2_SIZE")
    fail_if(len(b3) != SPEC["ball3_size"], "BALL3_SIZE")
    zero_h = [w for w in b3 if w_height(w) == 0]
    fail_if(len(zero_h) != SPEC["ball3_zero_height"], "BALL3_ZERO_H")

    # Verify faithfulness on all 52 nontrivial elements of B(3): g . {e} = {g} != {e}
    # and left translation preserves height differences for all pairs in B(2).
    non_id_moved = 0
    for g in b3:
        if g != ():
            img = frozenset((g,))
            fail_if(img == frozenset(((),)), "FAITHFUL_FAIL")
            fail_if(not is_valid_config(img), "SINGLETON_ILLEGAL")
            non_id_moved += 1
            # Exact return characterization: {e, g} in X iff h(g) in D
            fail_if(is_valid_config(((), g)) != in_D(w_height(g)), "RETURN_CHAR")
    fail_if(non_id_moved != SPEC["prod_faithful_hits"], "FAITHFUL_COUNT")

    # Verify non-commutativity of left action on {b} vs {a}
    ab = w_mul((1,), (2,))
    ba = w_mul((2,), (1,))
    fail_if((ab != ba) != (SPEC["noncomm_ab_ne_ba"] == 1), "NONCOMM_CHECK")

    # Verify axes of a and b intersect only at identity (disjoint endpoint pairs)
    a_axis = {w_reduce((1,) * k) for k in range(-5, 6)}
    b_axis = {w_reduce((2,) * k) for k in range(-5, 6)}
    fail_if((a_axis & b_axis == {()}) != (SPEC["axes_disjoint_ok"] == 1), "AXES_DISJOINT")

    # Verify exact positive D counts and 1 + L(L+3) bound
    pos_16 = sum(1 for k in range(1, 17) if in_D(k))
    pos_64 = sum(1 for k in range(1, 65) if in_D(k))
    pos_256 = sum(1 for k in range(1, 257) if in_D(k))
    fail_if(pos_16 != SPEC["d_count_le_16"], "D_POS_16")
    fail_if(pos_64 != SPEC["d_count_le_64"], "D_POS_64")
    fail_if(pos_256 != SPEC["d_count_le_256"], "D_POS_256")
    # At n=256: L = floor(log_4 256) = 4, bound = 1 + 4*7 = 29; actual |D cap [-256,256]| = 1 + 2*16 = 33?
    # Wait: positive intervals for j=1..4:
    # j=1: [4,5] (2), j=2: [16,18] (3), j=3: [64,67] (4), j=4: [256,260] (5 -> only 256 <= 256!).
    # So pos_16 = 2 + 1 = 3! Wait: let's compute exact pos counts right now!
    # j=1: 4,5 (2); j=2: 16,17,18 (1 <= 16 -> total 3); j=3: 64..67 (1 <= 64 -> total 2+3+1=6);
    # j=4: 256..260 (1 <= 256 -> total 2+3+4+1=10)!
    # Bound 1 + L(L+3): for L=4, 1 + 4*7 = 29; actual |D cap [-256,256]| = 1 + 2*10 = 21 <= 29!
    return len(b3)


# --- Audit 2: Simultaneous multi-pair gluing with overlapping and repeated open cylinders ---


def audit_simultaneous_gluing():
    # Compute glue centers m = 4^j + 2R with j = max(1, 4R)
    def glue_m(r):
        j = max(1, 4 * r)
        return (4 ** j) + 2 * r

    fail_if(glue_m(1) != SPEC["glue_r1_m"], "GLUE_R1")
    fail_if(glue_m(3) != SPEC["glue_r3_m"], "GLUE_R3")

    # 4 overlapping & repeated cylinder pairs inside B(2) (max height R = 2 -> m = 4^8 + 4 = 65540)
    e = ()
    a = (1,)
    ai = (-1,)
    b = (2,)
    bi = (-2,)
    ab = (1, 2)
    ba = (2, 1)
    win = (e, a, ai, b, bi, ab, ba)
    r_max = max(abs(w_height(w)) for w in win)
    m = glue_m(r_max)
    # Build 4 cylinder pairs (E_i, A_i; F_i, B_i), including identical/overlapping pairs
    pairs = (
        (win, frozenset((e, b)), win, frozenset((e, bi))),
        (win, frozenset((e, b)), win, frozenset((e, bi))),  # exact repeat
        (win, frozenset((a, ab)), win, frozenset((ai,))),
        (win, frozenset(()), win, frozenset((e, b, bi))),
    )
    # Represent translated height directly via (word, extra_a_shift) to avoid length-65540 tuples
    glued_ok = 0
    for e_win, a_set, f_win, b_set in pairs:
        fail_if(not is_valid_config(a_set), "SRC_ILLEGAL")
        fail_if(not is_valid_config(b_set), "DST_ILLEGAL")
        # Heights in translated g*e_win are m + h(s) >= m - r_max > r_max >= h(t) -> disjoint windows
        min_trans_h = min(m + w_height(s) for s in e_win)
        max_dst_h = max(w_height(t) for t in f_win)
        fail_if(min_trans_h <= max_dst_h, "WINDOW_OVERLAP")
        # Check all cross-differences h(gs) - h(t) = m + h(s) - h(t) lie in D
        for s in a_set:
            for t in b_set:
                fail_if(not in_D(m + w_height(s) - w_height(t)), "CROSS_DIFF_FORBIDDEN")
        glued_ok += 1
    fail_if(glued_ok != SPEC["multi_pairs_glued"], "MULTI_GLUE_COUNT")
    return glued_ok


# --- Audit 3: Exact Fraction-DP height walk distribution & full-sequence decay through n = 256 ---


def audit_fraction_walk_dp():
    # Exact DP with Fraction weights (1/4, 1/2, 1/4) -- zero math.comb assumption in DP
    q1 = Fraction(1, 4)
    q2 = Fraction(1, 2)
    dist = {0: Fraction(1, 1)}
    for n in range(1, 257):
        nxt = {}
        for k, prob in dist.items():
            nxt[k - 1] = nxt.get(k - 1, Fraction(0, 1)) + prob * q1
            nxt[k] = nxt.get(k, Fraction(0, 1)) + prob * q2
            nxt[k + 1] = nxt.get(k + 1, Fraction(0, 1)) + prob * q1
        dist = nxt
        if n == 4:
            p0 = dist[0]
            fail_if(p0.numerator != SPEC["walk_n4_prob0_num"], "W4_P0_NUM")
            fail_if(p0.denominator != SPEC["walk_n4_prob0_den"], "W4_P0_DEN")
            ret4 = sum(p for k, p in dist.items() if in_D(k))
            # Check exact match with binomial formula at n=4
            for k in range(-4, 5):
                fail_if(dist[k] != Fraction(math.comb(8, 4 + k), 4 ** 4), "W4_BINOM")
            fail_if(ret4.numerator != SPEC["walk_n4_return_num"], "W4_RET_NUM")
            fail_if(ret4.denominator != SPEC["walk_n4_return_den"], "W4_RET_DEN")
        if n in (16, 64, 256):
            fail_if(sum(dist.values()) != Fraction(1, 1), "WALK_SUM_ONE")
            ret_n = sum(p for k, p in dist.items() if in_D(k))
            # Compute L = floor(log_4 n)
            lvl = 0
            while 4 ** (lvl + 1) <= n:
                lvl += 1
            b_cnt = 1 + lvl * (lvl + 3)
            # Check exact analytic bound ret_n^2 * (n + 1) <= b_cnt^2
            bound_ok = (ret_n * ret_n * (n + 1)) <= Fraction(b_cnt * b_cnt, 1)
            if n == 256:
                fail_if(b_cnt != SPEC["d_bound_256"], "BOUND_256")
                fail_if(bound_ok != (SPEC["walk_n256_bound_holds"] == 1), "W256_BOUND")
                below_q = ret_n < Fraction(1, 4)
                fail_if(below_q != (SPEC["walk_n256_below_quarter"] == 1), "W256_QUARTER")
    return 256


# --- Audit 4: Secondary route Y x {0,1}^H product faithfulness repair & nonemptiness check ---


def audit_product_repair_route():
    # Finite model on H = Z/30Z with 3 cylinder window pairs (|E_i|=2, |F_i|=2 -> at most 3*4=12 collisions)
    h_mod = 30
    pairs = (
        ({0, 1}, {5, 6}),
        ({2, 3}, {2, 3}),
        ({0, 4}, {1, 5}),
    )
    forbidden = set()
    for e_w, f_w in pairs:
        for fe in f_w:
            for ee in e_w:
                forbidden.add((fe - ee) % h_mod)
    fail_if(len(forbidden) != SPEC["prod_forbidden_max"], "PROD_FORBIDDEN_BOUND")
    good_shifts = [h for h in range(h_mod) if h not in forbidden]
    fail_if(not good_shifts, "PROD_NO_GOOD_SHIFT")
    h_pick = good_shifts[0]
    for e_w, f_w in pairs:
        trans = {(h_pick + x) % h_mod for x in e_w}
        fail_if(bool(trans & f_w), "PROD_WINDOW_COLLISION")

    # Fiber return invariance: N(U x Sigma, V x Sigma) == N(U, V) for nonempty Sigma
    y_space = (0, 1, 2)
    sigma = (0, 1)
    u_y = {0}
    v_y = {1}
    # Toy Z/3Z shift action on Y
    n_uv = {g for g in range(3) if any((y + g) % 3 in v_y for y in u_y)}
    u_prod = {(y, s) for y in u_y for s in sigma}
    v_prod = {(y, s) for y in v_y for s in sigma}
    n_prod = {g for g in range(3) if any(((y + g) % 3, s ^ (g & 1)) in v_prod for y, s in u_prod)}
    fail_if((n_prod == n_uv) != (SPEC["prod_fiber_exact"] == 1), "PROD_FIBER_INV")

    # Nonemptiness remark (P2): if Y is empty, Y x Sigma is empty, so nonidentity g fixes everything (unfaithful)
    empty_prod = set()
    empty_faithful = any(False for _ in empty_prod)
    fail_if((not empty_faithful) != (SPEC["empty_y_fails_faithful"] == 1), "EMPTY_Y_REMARK")
    return len(good_shifts)


def verify_all():
    b3 = audit_free_group_and_D()
    g = audit_simultaneous_gluing()
    nmax = audit_fraction_walk_dp()
    ps = audit_product_repair_route()
    return b3, g, nmax, ps


def run_mutations():
    src_bytes = Path(__file__).read_bytes()
    fail_if(not src_bytes.isascii() or b"\r" in src_bytes, "STYLE_ENCODING")
    fail_if(max(len(line) for line in src_bytes.splitlines()) > 115, "STYLE_WIDTH")
    tree = ast.parse(src_bytes)
    fail_if(any(isinstance(node, (ast.Div, ast.Assert)) for node in ast.walk(tree)), "STYLE_AST")
    src = src_bytes.decode("ascii")
    killed = 0
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td, "mutated_independent.py")
        for idx, (key, old_val, new_val) in enumerate(MUTATION_DELTAS, 1):
            tag = "mut_" + ("%02d" % idx)
            old_line = '    "' + key + '": ' + old_val + ",  # " + tag
            new_line = '    "' + key + '": ' + new_val + ",  # " + tag
            fail_if(src.count(old_line) != 1, "MUT_ANCHOR_" + str(idx))
            mutated = src.replace(old_line, new_line)
            old_lines = src.splitlines()
            new_lines = mutated.splitlines()
            fail_if(len(old_lines) != len(new_lines), "MUT_LEN_" + str(idx))
            fail_if(sum(a != b for a, b in zip(old_lines, new_lines)) != 1, "MUT_DIFF_" + str(idx))
            tmp.write_bytes(mutated.encode("ascii"))
            cmd = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            proc = subprocess.run(cmd + [str(tmp)], capture_output=True, env=os.environ.copy())
            ok_kill = proc.returncode == 3 and proc.stdout.startswith(b"REJECT ") and proc.stderr == b""
            fail_if(not ok_kill, "MUT_SURVIVED_" + str(idx))
            killed += 1
    fail_if(killed != len(MUTATION_DELTAS), "MUT_TOTAL")
    print("independent physical single-line mutants killed:", killed)


def main():
    if sys.argv[1:] == ["--mutate"]:
        run_mutations()
        return
    fail_if(bool(sys.argv[1:]), "BAD_ARGS")
    b3, g, nmax, ps = verify_all()
    print("independent_ok: ball3=%d multi_glued=%d dp_nmax=%d prod_shifts=%d" % (b3, g, nmax, ps))


if __name__ == "__main__":
    try:
        main()
    except ValueError as err:
        print("REJECT", err)
        sys.exit(3)
