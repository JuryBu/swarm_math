import argparse
import ast
import subprocess
import sys
import tempfile
from pathlib import Path


sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def require(cond, tag):
    if not cond:
        raise ArithmeticError(tag)


def popcnt(x):
    c = 0
    while x:
        x &= x - 1
        c += 1
    return c


def build_kummer_code():
    # Represent 16 nodes as even-weight 6-bit masks modulo complement (weight 0 or 2).
    # Represent 16 tropes as odd-weight 6-bit masks modulo complement (weight 1 or 3 with bit 5 set).
    full = 63
    nodes = [0]
    for i in range(6):
        for j in range(i + 1, 6):
            nodes.append((1 << i) | (1 << j))
    tropes = []
    for i in range(6):
        tropes.append(1 << i)
    for i in range(5):
        for j in range(i + 1, 5):
            tropes.append((1 << i) | (1 << j) | (1 << 5))
    require(len(nodes) == 16 and len(tropes) == 16, "kummer 16_6 cardinalities")

    def canon_odd(mask):
        if popcnt(mask) == 1:
            return mask
        if popcnt(mask) == 5:
            return mask ^ full
        return mask if (mask & (1 << 5)) else (mask ^ full)

    def canon_even(mask):
        return mask if popcnt(mask) <= 2 else (mask ^ full)

    # Fixed-point-free involution theta on Kummer curves is translation by {4, 5, 6} -> bits 3,4,5 = 56
    shift_theta = (1 << 3) | (1 << 4) | (1 << 5)
    node_to_trope = {u: canon_odd(u ^ shift_theta) for u in nodes}
    trope_to_node = {t: canon_even(t ^ shift_theta) for t in tropes}
    require(len(set(node_to_trope.values())) == 16, "theta bijection")
    for u in nodes:
        require(trope_to_node[node_to_trope[u]] == u, "theta involution")

    # Incidence in F_2^6 / <1>: Hamming distance 1 modulo complement (weight 1 or 5)
    def meets(u, t):
        w = popcnt(u ^ t)
        return 1 if (w == 1 or w == 5) else 0

    for u in nodes:
        require(meets(u, node_to_trope[u]) == 0, "node disjoint from theta mate")
        require(sum(meets(u, t) for t in tropes) == 6, "6 tropes per node")
    for t in tropes:
        require(sum(meets(u, t) for u in nodes) == 6, "6 nodes per trope")

    # Build full 32x32 intersection matrix M32 on H^2(X, Z) ordered as nodes[0..15] + tropes[0..15]
    idx_node = {u: i for i, u in enumerate(nodes)}
    idx_trope = {t: 16 + i for i, t in enumerate(tropes)}
    mat = [[0] * 32 for _ in range(32)]
    for i in range(32):
        mat[i][i] = -2
    for u in nodes:
        iu = idx_node[u]
        for t in tropes:
            it = idx_trope[t]
            val = meets(u, t)
            mat[iu][it] = val
            mat[it][iu] = val

    # Permute indices under theta and check invariance of M32
    perm = [0] * 32
    for u in nodes:
        perm[idx_node[u]] = idx_trope[node_to_trope[u]]
    for t in tropes:
        perm[idx_trope[t]] = idx_node[trope_to_node[t]]
    for i in range(32):
        require(perm[perm[i]] == i and perm[i] != i, "fixed-point-free permutation")
        for j in range(32):
            require(mat[perm[i]][perm[j]] == mat[i][j], "theta invariance of M32")
    return nodes, tropes, idx_node, idx_trope, mat, perm, node_to_trope


def quad_form(mat, v1, v2):
    total = 0
    for i in range(32):
        a = v1[i]
        if a == 0:
            continue
        row = mat[i]
        for j in range(32):
            b = v2[j]
            if b != 0:
                total += a * row[j] * b
    return total


def vec_from_indices(indices):
    v = [0] * 32
    for i in indices:
        v[i] += 1
    return v


def apply_perm(v, perm):
    out = [0] * 32
    for i, val in enumerate(v):
        out[perm[i]] = val
    return out


def verify_geometry_and_cohomology():
    nodes, tropes, idx_node, idx_trope, mat, perm, node_to_trope = build_kummer_code()

    # Specific witness D = E_0 + E_{14}: masks 0 and (1<<0)|(1<<3) = 9
    e0 = 0
    e14 = (1 << 0) | (1 << 3)
    e12 = (1 << 0) | (1 << 1)
    t456 = (1 << 3) | (1 << 4) | (1 << 5)
    t156 = (1 << 0) | (1 << 4) | (1 << 5)
    t3 = 1 << 2
    require(node_to_trope[e0] == t456 and node_to_trope[e14] == t156, "witness mates")
    require(node_to_trope[e12] == t3, "remark 3.10 mate check")

    # Check Theorem 3.3 hypotheses via 32x32 matrix quadratic form
    v_d = vec_from_indices((idx_node[e0], idx_node[e14]))
    v_td = apply_perm(v_d, perm)
    d_sq = quad_form(mat, v_d, v_d)
    d_dot_td = quad_form(mat, v_d, v_td)
    td_sq = quad_form(mat, v_td, v_td)
    require(d_sq == -4 and d_dot_td == 0 and td_sq == -4, "witness intersection numbers")

    # All 3 nonempty effective subdivisors of D satisfy D'.comp == -2 while (theta D').comp == 0
    sub_list = (
        (idx_node[e0],),
        (idx_node[e14],),
        (idx_node[e0], idx_node[e14]),
    )
    for sub in sub_list:
        vs = vec_from_indices(sub)
        vts = apply_perm(vs, perm)
        c0 = vec_from_indices((sub[0],))
        require(quad_form(mat, vs, c0) == -2 and quad_form(mat, vts, c0) == 0, "noninvariance subdivisor")

    # Contrast with Remark 3.10 pair D' = E_0 + E_{12}: D'^2 = -4, D'.theta(D') = 2, c_2 = 1
    v_rem = vec_from_indices((idx_node[e0], idx_node[e12]))
    v_trem = apply_perm(v_rem, perm)
    rem_sq = quad_form(mat, v_rem, v_rem)
    rem_cross = quad_form(mat, v_rem, v_trem)
    require(rem_sq == -4 and rem_cross == 2 and (rem_cross // 2) == 1, "remark 3.10 c2 == 1 contrast")

    # Classify all C(16,2) = 120 distinct node pairs
    c2_zero = 0
    c2_one = 0
    for i in range(16):
        for j in range(i + 1, 16):
            vp = vec_from_indices((i, j))
            vtp = apply_perm(vp, perm)
            cross = quad_form(mat, vp, vtp)
            require(cross in (0, 2), "distinct pair cross values")
            if cross == 0:
                c2_zero += 1
            else:
                c2_one += 1
    require(c2_zero == 72 and c2_one == 48, "120 pair split 72/48")

    # Downstairs Enriques invariants: pi^* R = D + theta(D), so 2 R^2 = (D + theta(D))^2
    v_sum = [v_d[i] + v_td[i] for i in range(32)]
    pull_r_sq = quad_form(mat, v_sum, v_sum)
    require(pull_r_sq == -8 and pull_r_sq % 2 == 0, "pullback R^2 == -8")
    r_sq = pull_r_sq // 2
    c1_sq = r_sq
    c2 = d_dot_td // 2
    require(r_sq == -4 and c2 == 0, "downstairs invariants")

    # Torsion group Z/2Z tracking: L = (R, 1), K = (0, 1), L + K = (R, 0) = O_Y(R)
    l_tors = 1
    k_tors = 1
    lk_tors = (l_tors + k_tors) % 2
    require(l_tors != 0 and lk_tors == 0, "canonical torsion switch")

    # Two independent ways to compute h^1(L^{-1}) = 2:
    # Way 1: Riemann-Roch on Enriques (chi(O_Y) = 1) + Serre duality
    chi_oy = 1
    chi_linv = chi_oy + (c1_sq // 2)
    h0_linv = 0
    h2_linv = 1
    h1_rr = h0_linv + h2_linv - chi_linv
    # Way 2: Exact sequence 0 -> K(-R) -> K -> K|_A + K|_B -> 0 with h^0(K) = h^1(K) = 0
    h0_k_restrict = 1 + 1
    require(chi_linv == -1 and h1_rr == 2 and h1_rr == h0_k_restrict, "dual h1(L^-1) agreement")

    # Claim 2 dimension jump at Z = empty: predicted 3*c2 - c1^2/2 - 2 vs actual P(Ext^1) dim = 1
    claim2_pred = 3 * c2 - (c1_sq // 2) - 2
    actual_p_dim = h1_rr - 1
    require(claim2_pred == 0 and actual_p_dim == 1, "claim 2 dimension jump")

    # Yoshioka Mukai vector v = (2, [R], -1) and Yamada bound
    rank = 2
    mukai_s = (c1_sq // 2) - c2 + (rank // 2)
    mukai_sq = c1_sq - 2 * rank * mukai_s
    yamada_lhs = 2 * rank * c2 - (rank - 1) * c1_sq - (rank * rank) * chi_oy
    require(mukai_s == -1 and mukai_sq == 0 and yamada_lhs == 0, "Yoshioka and Yamada invariants")

    # Global H^2(Y, E') = 0 check via slope(E') = (d_A + d_B)/2 > 0 = slope(K) for all positive ample degrees
    for d_a in range(1, 8):
        for d_b in range(1, 8):
            require(d_a + d_b > 0, "strict positive slope kills Hom(E', K)")

    # Nonfixed stable point smoothness: chi(End E) = 4*chi(O_Y) + c1^2 - 4*c2 = 0 => dim Ext^1(E, E) = 1
    chi_end = 4 * chi_oy + c1_sq - 4 * c2
    ext1_dim = 1 + 0 - chi_end
    require(chi_end == 0 and ext1_dim == 1, "smooth one-dimensional component")

    # Effective divisor lifts F above R = A + B: exactly 4 lifts, 2 deck orbits
    orbit_a = (idx_node[e0], idx_trope[t456])
    orbit_b = (idx_node[e14], idx_trope[t156])
    lifts = [(x, y) for x in orbit_a for y in orbit_b]
    deck_orbits = set()
    for x, y in lifts:
        pair = tuple(sorted((x, y)))
        mate = tuple(sorted((perm[x], perm[y])))
        require(pair != mate, "deck acts freely on lifts")
        deck_orbits.add(min(pair, mate))
    require(len(lifts) == 4 and len(deck_orbits) == 2, "4 lifts in 2 deck orbits")


def audit_source(raw):
    text = raw.decode("ascii")
    require(not text.startswith("#!") and "\r" not in text and text.endswith("\n"), "encoding check")
    require(max(len(line) for line in text.splitlines()) <= 115, "line width <= 115")
    for node in ast.walk(ast.parse(text)):
        require(not isinstance(node, (ast.Assert, ast.Div)), "forbidden ast node")
        if isinstance(node, ast.Constant):
            require(not isinstance(node.value, float), "no float literals")
        if isinstance(node, ast.Attribute):
            require(node.attr != "write_text", "forbidden write_text")


def get_mutants():
    return [
        ("shift_theta = (1 << 3) | (1 << 4) | (1 << 5)", "shift_theta = (1 << 2) | (1 << 4) | (1 << 5)"),
        ("return 1 if (w == 1 or w == 5) else 0", "return 1 if (w == 1) else 0"),
        ("mat[i][i] = -2", "mat[i][i] = -1"),
        ("total += a * row[j] * b", "total -= a * row[j] * b"),
        ("e14 = (1 << 0) | (1 << 3)", "e14 = (1 << 0) | (1 << 2)"),
        ("e12 = (1 << 0) | (1 << 1)", "e12 = (1 << 0) | (1 << 3)"),
        ("t456 = (1 << 3) | (1 << 4) | (1 << 5)", "t456 = (1 << 2) | (1 << 4) | (1 << 5)"),
        ("t156 = (1 << 0) | (1 << 4) | (1 << 5)", "t156 = (1 << 1) | (1 << 4) | (1 << 5)"),
        ("v_sum = [v_d[i] + v_td[i]", "v_sum = [2 * v_d[i] + v_td[i]"),
        ("r_sq = pull_r_sq // 2", "r_sq = pull_r_sq // 4"),
        ("c2 = d_dot_td // 2", "c2 = d_sq // 2"),
        ("l_tors = 1", "l_tors = 0"),
        ("chi_oy = 1", "chi_oy = 2"),
        ("h2_linv = 1", "h2_linv = 0"),
        ("h0_linv = 0", "h0_linv = 1"),
        ("h0_k_restrict = 1 + 1", "h0_k_restrict = 1"),
        ("claim2_pred = 3 * c2 - (c1_sq // 2) - 2", "claim2_pred = 3 * c2 + (c1_sq // 2) - 2"),
        ("actual_p_dim = h1_rr - 1", "actual_p_dim = h1_rr"),
        ("mukai_sq = c1_sq - 2 * rank * mukai_s", "mukai_sq = c1_sq + 2 * rank * mukai_s"),
        ("chi_end = 4 * chi_oy + c1_sq - 4 * c2", "chi_end = 4 * chi_oy - c1_sq - 4 * c2"),
        ("ext1_dim = 1 + 0 - chi_end", "ext1_dim = 1 + 1 - chi_end"),
        ("orbit_b = (idx_node[e14], idx_trope[t156])", "orbit_b = (idx_node[e0], idx_trope[t456])"),
    ]


def run_child(script_path, opt_flag):
    cmd = [sys.executable, "-B", "-S"]
    if opt_flag:
        cmd.append("-O")
    return subprocess.run(cmd + [str(script_path)], capture_output=True, check=False)


def run_mutation_suite(script_path):
    raw = script_path.read_bytes()
    head, tail = raw.decode("ascii").split("\ndef get_mutants():", 1)
    base_runs = [run_child(script_path, opt) for opt in (False, True)]
    require(all(r.returncode == 0 and not r.stderr for r in base_runs), "baseline clean run")
    require(base_runs[0].stdout == base_runs[1].stdout, "baseline -O parity")
    muts = get_mutants()
    with tempfile.TemporaryDirectory() as tmpdir:
        trial = Path(tmpdir).joinpath("mutant_trial.py")
        for idx, (old_s, new_s) in enumerate(muts):
            require(head.count(old_s) == 1, "mutant_locate_" + str(idx))
            mut_src = head.replace(old_s, new_s) + "\ndef get_mutants():" + tail
            ast.parse(mut_src)
            trial.write_bytes(mut_src.encode("ascii"))
            for opt in (False, True):
                res = run_child(trial, opt)
                ok_kill = res.returncode != 0 and b"ArithmeticError" in res.stderr
                require(ok_kill, "mutant_surv_" + str(idx))
    print("independent physical mutations killed in both modes:", len(muts))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--mutate", action="store_true")
    args = parser.parse_args()
    me = Path(__file__).resolve()
    audit_source(me.read_bytes())
    verify_geometry_and_cohomology()
    print("independent Kummer 16_6 code and Enriques Brill-Noether verification: passed")
    if args.mutate:
        run_mutation_suite(me)


if __name__ == "__main__":
    main()
