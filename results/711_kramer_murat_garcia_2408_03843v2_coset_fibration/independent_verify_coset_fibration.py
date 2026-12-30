import ast
import itertools
import subprocess
import sys
import tempfile
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Fail(Exception):
    pass


def need(cond, tag):
    if not cond:
        raise Fail(tag)


# ---- 1. Permutation Group Helpers (zero shared code) ----
def perm_mul(p, q):
    return tuple(p[q[i]] for i in range(len(p)))


def perm_inv(p):
    inv = [0] * len(p)
    for i, v in enumerate(p):
        inv[v] = i
    return tuple(inv)


def perm_parity(p):
    n = len(p)
    seen = [False] * n
    par = 0
    for i in range(n):
        if not seen[i]:
            cyc = 0
            cur = i
            while not seen[cur]:
                seen[cur] = True
                cur = p[cur]
                cyc += 1
            par ^= (cyc - 1) & 1
    return par


def left_coset(g, sub_list):
    return frozenset(perm_mul(g, h) for h in sub_list)


def verify_double_coset_pieces(group, sub_l, sub_k, sub_h, tag):
    g_set = set(group)
    l_set = set(sub_l)
    k_set = set(sub_k)
    h_set = set(sub_h)
    need(k_set.issubset(l_set) and h_set.issubset(l_set) and l_set.issubset(g_set), tag + "_chain")
    # Check normal core of K in L is trivial (so Goodwillie open-core condition fails analogously)
    core = set(k_set)
    for ell in sub_l:
        ell_inv = perm_inv(ell)
        conj = {perm_mul(perm_mul(ell, k), ell_inv) for k in sub_k}
        core &= conj
    need(len(core) == 1, tag + "_trivial_core")

    # Compute H-orbits on L/K
    lk_cosets = sorted({left_coset(ell, sub_k) for ell in sub_l}, key=lambda s: min(s))
    need(len(lk_cosets) * len(sub_k) == len(sub_l), tag + "_lk_index")
    orbits = []
    visited = set()
    for c in lk_cosets:
        if c in visited:
            continue
        orb = set()
        for h in sub_h:
            hc = frozenset(perm_mul(h, x) for x in c)
            orb.add(hc)
        need(orb.isdisjoint(visited), tag + "_orb_disjoint")
        visited |= orb
        orbits.append(sorted(orb, key=lambda s: min(s)))
    need(len(visited) == len(lk_cosets), tag + "_orb_cover")
    orb_sizes = sorted(len(o) for o in orbits)

    # Choose a section S of G/L containing identity, set V = S * H (so V^{-1} V cap L == H!)
    gl_cosets = sorted({left_coset(g, sub_l) for g in group}, key=lambda s: min(s))
    ident = tuple(range(len(group[0])))
    reps = []
    for cos in gl_cosets:
        reps.append(ident if ident in cos else min(cos))
    v_set = {perm_mul(s, h) for s in reps for h in sub_h}
    # Verify V^{-1} V cap L == H exactly
    v_inv_v_l = set()
    for v1 in v_set:
        v1i = perm_inv(v1)
        for v2 in v_set:
            prod = perm_mul(v1i, v2)
            if prod in l_set:
                v_inv_v_l.add(prod)
    need(v_inv_v_l == h_set, tag + "_v_inv_v_cap_l_eq_h")

    # Build pieces E_O = {v * ell * K : v in V, ell K in O} in G/K
    pieces = []
    for orb in orbits:
        piece = set()
        for v in v_set:
            for lk in orb:
                piece.add(frozenset(perm_mul(v, x) for x in lk))
        pieces.append(piece)

    # Verify pieces are pairwise disjoint and partition all of G/K
    gk_all = {left_coset(g, sub_k) for g in group}
    union_pieces = set()
    for idx, pc in enumerate(pieces):
        need(pc.isdisjoint(union_pieces), tag + "_piece_disjoint_%d" % idx)
        union_pieces |= pc
    need(union_pieces == gk_all, tag + "_piece_cover_all")

    # Verify over EVERY base point u in G/L, piece E_O has constant fibre size |O|
    for base_cos in gl_cosets:
        for idx, pc in enumerate(pieces):
            fib = [c for c in pc if c.issubset(base_cos)]
            need(len(fib) == len(orbits[idx]), tag + "_const_fibre_%d" % idx)
    return orb_sizes, len(gk_all)


def verify_nonnormal_finite_models():
    # Model A: G = S_5 (120), L = Stab(4) ~ S_4 (24), K = Stab(4,0) ~ S_3 (6), H = Stab(4,3) ~ S_3 (6)
    s5 = list(itertools.permutations(range(5)))
    l_s5 = [p for p in s5 if p[4] == 4]
    k_s5 = [p for p in l_s5 if p[0] == 0]
    h_s5 = [p for p in l_s5 if p[3] == 3]
    need(set(h_s5) != set(k_s5), "s5_h_ne_k")
    sizes_s5, n_gk_s5 = verify_double_coset_pieces(s5, l_s5, k_s5, h_s5, "s5")
    need(sizes_s5 == [1, 3] and n_gk_s5 == 20, "s5_expected_orbits")

    # Model B: G = A_5 (60), L = Stab(4) in A_5 ~ A_4 (12), K = Stab(4,0) ~ C_3 (3), H = V_4 in A_4 (4)
    a5 = [p for p in s5 if perm_parity(p) == 0]
    l_a5 = [p for p in a5 if p[4] == 4]
    k_a5 = [p for p in l_a5 if p[0] == 0]
    # Klein 4-subgroup of A_4 fixing 4: identity + 3 double transpositions on {0,1,2,3}
    h_a5 = [p for p in l_a5 if perm_mul(p, p) == (0, 1, 2, 3, 4)]
    need(len(a5) == 60 and len(l_a5) == 12 and len(k_a5) == 3 and len(h_a5) == 4, "a5_orders")
    sizes_a5, n_gk_a5 = verify_double_coset_pieces(a5, l_a5, k_a5, h_a5, "a5")
    need(sizes_a5 == [4] and n_gk_a5 == 20, "a5_expected_orbits")
    return sizes_s5, sizes_a5


# ---- 2. Independent Finite Torus Shift Semidirect Product & Zero-Slice Pullback ----
def shift_vec(vec, n, r):
    # (sigma^n x)_j = x_{(j - n) mod r}
    return tuple(vec[(j - n) % r] for j in range(r))


def sd_mul(g1, g2, mod_a, r):
    a1, n1 = g1
    a2, n2 = g2
    sa2 = shift_vec(a2, n1, r)
    a_out = tuple((a1[j] + sa2[j]) % mod_a for j in range(r))
    return (a_out, (n1 + n2) % r)


def sd_inv(g, mod_a, r):
    a, n = g
    neg_a = tuple((-x) % mod_a for x in a)
    return (shift_vec(neg_a, -n, r), (-n) % r)


def verify_shift_torus_and_pullback():
    total_checked = 0
    for r, m in ((3, 2), (4, 2), (3, 3)):
        mod_a = 2 * m
        # Build all elements of A = (Z/2m)^r, C = {0, m}^r, K = {(c, 0) : c_0 == 0}
        # Verify semidirect group axioms on representative elements
        e_id = (tuple([0] * r), 0)
        gens = [
            (tuple(1 if j == 0 else 0 for j in range(r)), 1),
            (tuple(1 if j == 1 else 0 for j in range(r)), 0),
            (tuple(m if j == 0 else 0 for j in range(r)), r - 1),
        ]
        for x in gens:
            xi = sd_inv(x, mod_a, r)
            need(sd_mul(x, xi, mod_a, r) == e_id, "sd_right_inv")
            need(sd_mul(xi, x, mod_a, r) == e_id, "sd_left_inv")
            for y in gens:
                for z in gens:
                    lhs = sd_mul(sd_mul(x, y, mod_a, r), z, mod_a, r)
                    rhs = sd_mul(x, sd_mul(y, z, mod_a, r), mod_a, r)
                    need(lhs == rhs, "sd_assoc")

        # Verify K conjugation by (0, n) lands in C_n = {c in C : c_n == 0}
        c_elems = list(itertools.product((0, m), repeat=r))
        k_elems = [(c, 0) for c in c_elems if c[0] == 0]
        need(len(k_elems) == 2 ** (r - 1), "k_size")
        core_k = set(k_elems)
        for n in range(r):
            sh = (tuple([0] * r), n)
            sh_i = sd_inv(sh, mod_a, r)
            conj_n = {sd_mul(sd_mul(sh, k, mod_a, r), sh_i, mod_a, r) for k in k_elems}
            expected_cn = {(c, 0) for c in c_elems if c[n] == 0}
            need(conj_n == expected_cn, "shift_conj_cn")
            core_k &= conj_n
        need(core_k == {e_id}, "shift_trivial_core")

        # Verify loop monodromy in layer n along coordinate j:
        # Base loop in A/C ~ (Z/m)^r adds 1 (mod m) to coord j for m steps -> lift adds 1 (mod 2m) m times = m
        # Lift endpoint from (0, n) K is (m * e_j, n) K.
        # Same coset as (0, n) K iff (0, n)^{-1} (m * e_j, n) in K iff sigma^{-n}(m * e_j) has coord 0 == 0
        # Since (sigma^{-n}(m * e_j))_0 = (m * e_j)_n, this holds iff j != n!
        open_lifts = 0
        closed_lifts = 0
        for n in range(r):
            start = (tuple([0] * r), n)
            start_inv = sd_inv(start, mod_a, r)
            for j in range(r):
                # Single winding: add m at coord j
                end1 = (tuple(m if idx == j else 0 for idx in range(r)), n)
                delta1 = sd_mul(start_inv, end1, mod_a, r)
                in_k1 = (delta1 in k_elems)
                if j == n:
                    need(not in_k1, "layer_n_coord_n_must_not_close")
                    open_lifts += 1
                else:
                    need(in_k1, "layer_n_other_coord_must_close")
                    closed_lifts += 1
                # Double winding: add 2m == 0 (mod 2m) -> always closes
                end2 = (tuple((2 * m) % mod_a if idx == j else 0 for idx in range(r)), n)
                delta2 = sd_mul(start_inv, end2, mod_a, r)
                need(delta2 in k_elems, "double_winding_closes")
                total_checked += 1
        need(open_lifts == r and closed_lifts == r * (r - 1), "monodromy_counts")

    # Product ambient group G x Z/5 pullback check: embedding L, K at 0 in Z/5 preserves exact monodromy
    r, m, q_ext = 3, 2, 5
    mod_a = 2 * m
    k_prod = {((c, 0), 0) for c in itertools.product((0, m), repeat=r) if c[0] == 0}
    for n in range(r):
        for z_val in range(q_ext):
            # Zero slice z_val == 0 vs shifted slice z_val != 0
            start_g = (tuple([0] * r), n)
            start_gi = sd_inv(start_g, mod_a, r)
            end_g = (tuple(m if idx == n else 0 for idx in range(r)), n)
            delta_g = sd_mul(start_gi, end_g, mod_a, r)
            delta_z = (z_val - z_val) % q_ext
            need((delta_g, delta_z) not in k_prod, "product_pullback_open")
    return total_checked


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
    s5_sz, a5_sz = verify_nonnormal_finite_models()
    tot = verify_shift_torus_and_pullback()
    if verbose:
        print("INDEP_DOUBLE_COSETS s5_orbits=%s a5_orbits=%s PASS" % (s5_sz, a5_sz))
        print("INDEP_SHIFT_TORUS checked_pairs=%d product_pullback=PASS" % tot)


# MUTATION_MARKER
MUTANTS = [
    ("need(len(core) == 1, tag + \"_trivial_core\")",
     "need(len(core) == 2, tag + \"_trivial_core\")"),
    ("need(len(lk_cosets) * len(sub_k) == len(sub_l), tag + \"_lk_index\")",
     "need(len(lk_cosets) * len(sub_k) == len(sub_l) + 1, tag + \"_lk_index\")"),
    ("need(v_inv_v_l == h_set, tag + \"_v_inv_v_cap_l_eq_h\")",
     "need(v_inv_v_l == l_set, tag + \"_v_inv_v_cap_l_eq_h\")"),
    ("need(len(fib) == len(orbits[idx]), tag + \"_const_fibre_%d\" % idx)",
     "need(len(fib) == len(orbits[idx]) + 1, tag + \"_const_fibre_%d\" % idx)"),
    ("need(sizes_s5 == [1, 3] and n_gk_s5 == 20, \"s5_expected_orbits\")",
     "need(sizes_s5 == [2, 2] and n_gk_s5 == 20, \"s5_expected_orbits\")"),
    ("need(sizes_a5 == [4] and n_gk_a5 == 20, \"a5_expected_orbits\")",
     "need(sizes_a5 == [2, 2] and n_gk_a5 == 20, \"a5_expected_orbits\")"),
    ("need(len(a5) == 60 and len(l_a5) == 12 and len(k_a5) == 3 and len(h_a5) == 4, \"a5_orders\")",
     "need(len(a5) == 60 and len(l_a5) == 12 and len(k_a5) == 3 and len(h_a5) == 5, \"a5_orders\")"),
    ("return tuple(vec[(j - n) % r] for j in range(r))",
     "return tuple(vec[(j + n) % r] for j in range(r))"),
    ("return (a_out, (n1 + n2) % r)",
     "return (a_out, (n1 - n2) % r)"),
    ("return (shift_vec(neg_a, -n, r), (-n) % r)",
     "return (shift_vec(neg_a, n, r), (-n) % r)"),
    ("need(sd_mul(x, xi, mod_a, r) == e_id, \"sd_right_inv\")",
     "need(sd_mul(x, xi, mod_a, r) != e_id, \"sd_right_inv\")"),
    ("need(lhs == rhs, \"sd_assoc\")",
     "need(lhs != rhs, \"sd_assoc\")"),
    ("need(len(k_elems) == 2 ** (r - 1), \"k_size\")",
     "need(len(k_elems) == 2 ** r, \"k_size\")"),
    ("need(conj_n == expected_cn, \"shift_conj_cn\")",
     "need(conj_n != expected_cn, \"shift_conj_cn\")"),
    ("need(core_k == {e_id}, \"shift_trivial_core\")",
     "need(len(core_k) == 2, \"shift_trivial_core\")"),
    ("need(not in_k1, \"layer_n_coord_n_must_not_close\")",
     "need(in_k1, \"layer_n_coord_n_must_not_close\")"),
    ("need(in_k1, \"layer_n_other_coord_must_close\")",
     "need(not in_k1, \"layer_n_other_coord_must_close\")"),
    ("need(delta2 in k_elems, \"double_winding_closes\")",
     "need(delta2 not in k_elems, \"double_winding_closes\")"),
    ("need(open_lifts == r and closed_lifts == r * (r - 1), \"monodromy_counts\")",
     "need(open_lifts == r + 1 and closed_lifts == r * (r - 1), \"monodromy_counts\")"),
    ("need((delta_g, delta_z) not in k_prod, \"product_pullback_open\")",
     "need((delta_g, delta_z) in k_prod, \"product_pullback_open\")"),
    ("end1 = (tuple(m if idx == j else 0 for idx in range(r)), n)",
     "end1 = (tuple(0 for idx in range(r)), n)"),
    ("h_s5 = [p for p in l_s5 if p[3] == 3]",
     "h_s5 = [p for p in l_s5 if p[0] == 0]"),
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
    with tempfile.TemporaryDirectory(prefix="indep-coset-mut-") as td:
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
