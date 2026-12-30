"""Independent offline verifier for height-one non-Slupecki idempotent-trivial posets."""
import ast
import itertools
import os
import subprocess
import sys
import tempfile
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")

SPEC = {
    "k33_e1_edges": 8,  # mut_01
    "k33_e1_prod_pairs": 196,  # mut_02
    "k33_e1_diag_size": 4,  # mut_03
    "k33_e2_edges": 7,  # mut_04
    "k33_e2_prod_pairs": 169,  # mut_05
    "k33_e2_diag_size": 4,  # mut_06
    "leaf4_diag_size": 4,  # mut_07
    "leaf4_min_deg": 1,  # mut_08
    "k33_e1_idem_bin": 2,  # mut_09
    "k33_e2_idem_bin": 2,  # mut_10
    "k22_surj_bin": 8,  # mut_11
    "k23_surj_bin": 24,  # mut_12
    "c6_surj_bin": 12,  # mut_13
    "iso_n4_total": 1,  # mut_14
    "iso_n5_total": 1,  # mut_15
    "iso_n6_total": 5,  # mut_16
    "iso_n6_counterexamples": 2,  # mut_17
    "family_checked_count": 12,  # mut_18
    "arity3_tuples": 216,  # mut_19
    "s_row_upper_target": 1,  # mut_20
    "t_row_lower_target": 0,  # mut_21
    "k33_e1_deg_profile": (2, 2, 3, 3, 3, 3),  # mut_22
    "k33_e2_deg_profile": (2, 2, 2, 2, 3, 3),  # mut_23
    "leaf4_deg_profile": (1, 1, 2, 2),  # mut_24
}

MUTATION_DELTAS = (
    ("k33_e1_edges", "8", "9"),
    ("k33_e1_prod_pairs", "196", "195"),
    ("k33_e1_diag_size", "4", "6"),
    ("k33_e2_edges", "7", "8"),
    ("k33_e2_prod_pairs", "169", "170"),
    ("k33_e2_diag_size", "4", "5"),
    ("leaf4_diag_size", "4", "3"),
    ("leaf4_min_deg", "1", "2"),
    ("k33_e1_idem_bin", "2", "3"),
    ("k33_e2_idem_bin", "2", "3"),
    ("k22_surj_bin", "8", "10"),
    ("k23_surj_bin", "24", "26"),
    ("c6_surj_bin", "12", "14"),
    ("iso_n4_total", "1", "2"),
    ("iso_n5_total", "1", "2"),
    ("iso_n6_total", "5", "4"),
    ("iso_n6_counterexamples", "2", "3"),
    ("family_checked_count", "12", "11"),
    ("arity3_tuples", "216", "215"),
    ("s_row_upper_target", "1", "0"),
    ("t_row_lower_target", "0", "1"),
    ("k33_e1_deg_profile", "(2, 2, 3, 3, 3, 3)", "(2, 2, 2, 3, 3, 3)"),
    ("k33_e2_deg_profile", "(2, 2, 2, 2, 3, 3)", "(2, 2, 2, 3, 3, 3)"),
    ("leaf4_deg_profile", "(1, 1, 2, 2)", "(1, 2, 2, 2)"),
)


def fail_if(cond, code):
    if cond:
        raise ValueError(code)


def build_poset(a_size, b_size, holes):
    n = a_size + b_size
    strict = frozenset(
        (i, j)
        for i in range(a_size)
        for j in range(a_size, n)
        if (i, j) not in holes
    )
    le = strict | frozenset((i, i) for i in range(n))
    return n, strict, le


def degree_profile(n, strict):
    deg = [0] * n
    for x, y in strict:
        deg[x] += 1
        deg[y] += 1
    return tuple(sorted(deg))


def build_four_row_op(a_size, b_size, s, t, u, v):
    n = a_size + b_size
    s_hi = v if SPEC["s_row_upper_target"] == 1 else u
    t_lo = u if SPEC["t_row_lower_target"] == 0 else v
    grid = []
    for x in range(n):
        row = []
        for y in range(n):
            if x == s:
                row.append(y if y < a_size else s_hi)
            elif x < a_size:
                row.append(u)
            elif x == t:
                row.append(t_lo if y < a_size else y)
            else:
                row.append(v)
        grid.append(tuple(row))
    return tuple(grid)


def check_binary_witness(n, le, grid, require_non_idempotent):
    prod_pairs = 0
    for x1, x2 in le:
        for y1, y2 in le:
            prod_pairs += 1
            fail_if((grid[x1][y1], grid[x2][y2]) not in le, "NOT_ISOTONE")
    image = {grid[x][y] for x in range(n) for y in range(n)}
    fail_if(image != set(range(n)), "NOT_SURJECTIVE")
    dep_first = any(grid[x1][y] != grid[x2][y] for x1 in range(n) for x2 in range(n) for y in range(n))
    dep_second = any(grid[x][y1] != grid[x][y2] for x in range(n) for y1 in range(n) for y2 in range(n))
    fail_if(not (dep_first and dep_second), "ESSENTIALLY_UNARY")
    diag_vals = {grid[x][x] for x in range(n)}
    if require_non_idempotent:
        fail_if(all(grid[x][x] == x for x in range(n)), "UNEXPECTED_IDEMPOTENT")
    return prod_pairs, len(diag_vals)


def count_binary_idempotents(a_size, b_size, strict):
    n = a_size + b_size
    upper_adj = [0] * n
    lower_adj = [0] * n
    for x, y in strict:
        upper_adj[x] |= 1 << y
        lower_adj[y] |= 1 << x
    le_above = [(1 << x) | upper_adj[x] for x in range(n)]
    le_below = [(1 << x) | lower_adj[x] for x in range(n)]
    all_mask = (1 << n) - 1

    # Enumerate on A x A, B x B, A x B, B x A with propagation on Hasse arcs.
    pairs = [(x, y) for x in range(n) for y in range(n)]
    idx_of = {p: k for k, p in enumerate(pairs)}
    up_edges = [[] for _ in pairs]
    dn_edges = [[] for _ in pairs]
    for k, (x, y) in enumerate(pairs):
        for nx in range(a_size, n):
            if upper_adj[x] >> nx & 1:
                m = idx_of[(nx, y)]
                up_edges[k].append(m)
                dn_edges[m].append(k)
        for ny in range(a_size, n):
            if upper_adj[y] >> ny & 1:
                m = idx_of[(x, ny)]
                up_edges[k].append(m)
                dn_edges[m].append(k)

    def allowed_up(mask):
        out = 0
        for v in range(n):
            if mask >> v & 1:
                out |= le_above[v]
        return out

    def allowed_dn(mask):
        out = 0
        for v in range(n):
            if mask >> v & 1:
                out |= le_below[v]
        return out

    found = []

    def search(dom, dirty):
        while dirty:
            u = dirty.pop()
            up_b = allowed_up(dom[u])
            for w in up_edges[u]:
                nm = dom[w] & up_b
                if not nm:
                    return
                if nm != dom[w]:
                    dom[w] = nm
                    dirty.append(w)
            dn_b = allowed_dn(dom[u])
            for w in dn_edges[u]:
                nm = dom[w] & dn_b
                if not nm:
                    return
                if nm != dom[w]:
                    dom[w] = nm
                    dirty.append(w)
        best_i = -1
        best_c = n + 1
        for i, m in enumerate(dom):
            if m & (m - 1):
                c = bin(m).count("1")
                if c < best_c:
                    best_c = c
                    best_i = i
        if best_i == -1:
            found.append(tuple(m.bit_length() - 1 for m in dom))
            return
        m = dom[best_i]
        for v in range(n):
            if m >> v & 1:
                nxt = dom[:]
                nxt[best_i] = 1 << v
                search(nxt, [best_i])

    init = [all_mask] * len(pairs)
    q = []
    for x in range(n):
        k = idx_of[(x, x)]
        init[k] = 1 << x
        q.append(k)
    search(init, q)
    proj1 = tuple(x for x, _ in pairs)
    proj2 = tuple(y for _, y in pairs)
    fail_if(set(found) != {proj1, proj2}, "NON_PROJECTION_IDEMPOTENT")
    return len(found)


def count_binary_surjective_slupecki(a_size, b_size, strict):
    n = a_size + b_size
    le = strict | frozenset((i, i) for i in range(n))
    # First list all order automorphisms (must preserve A and B for connected height-one).
    autos = []
    for pa in itertools.permutations(range(a_size)):
        for pb in itertools.permutations(range(a_size, n)):
            perm = pa + pb
            if all((perm[x], perm[y]) in strict for x, y in strict):
                autos.append(perm)
    expected = set()
    for perm in autos:
        expected.add(tuple(perm[x] for x in range(n) for _ in range(n)))
        expected.add(tuple(perm[y] for _ in range(n) for y in range(n)))

    # Independent backtracking over all binary isotone maps, checking surjectivity and Slupecki property.
    pairs = [(x, y) for x in range(n) for y in range(n)]
    idx_of = {p: k for k, p in enumerate(pairs)}
    upper_adj = [0] * n
    lower_adj = [0] * n
    for x, y in strict:
        upper_adj[x] |= 1 << y
        lower_adj[y] |= 1 << x
    le_above = [(1 << x) | upper_adj[x] for x in range(n)]
    le_below = [(1 << x) | lower_adj[x] for x in range(n)]
    up_edges = [[] for _ in pairs]
    dn_edges = [[] for _ in pairs]
    for k, (x, y) in enumerate(pairs):
        for nx in range(a_size, n):
            if upper_adj[x] >> nx & 1:
                m = idx_of[(nx, y)]
                up_edges[k].append(m)
                dn_edges[m].append(k)
        for ny in range(a_size, n):
            if upper_adj[y] >> ny & 1:
                m = idx_of[(x, ny)]
                up_edges[k].append(m)
                dn_edges[m].append(k)

    full = (1 << n) - 1
    up_cache = [0] * (full + 1)
    dn_cache = [0] * (full + 1)
    for mask in range(1, full + 1):
        lsb = mask & -mask
        bit = lsb.bit_length() - 1
        up_cache[mask] = up_cache[mask - lsb] | le_above[bit]
        dn_cache[mask] = dn_cache[mask - lsb] | le_below[bit]

    surj = []

    def dfs(dom, dirty):
        while dirty:
            u = dirty.pop()
            ub = up_cache[dom[u]]
            for w in up_edges[u]:
                nm = dom[w] & ub
                if not nm:
                    return
                if nm != dom[w]:
                    dom[w] = nm
                    dirty.append(w)
            db = dn_cache[dom[u]]
            for w in dn_edges[u]:
                nm = dom[w] & db
                if not nm:
                    return
                if nm != dom[w]:
                    dom[w] = nm
                    dirty.append(w)
        union_mask = 0
        best_i = -1
        best_c = n + 1
        for i, m in enumerate(dom):
            union_mask |= m
            if m & (m - 1):
                c = bin(m).count("1")
                if c < best_c:
                    best_c = c
                    best_i = i
        if union_mask != full:
            return
        if best_i == -1:
            surj.append(tuple(m.bit_length() - 1 for m in dom))
            return
        # Order-preserving pruning: if some value only appears in one cell, force it immediately.
        for v in range(n):
            bit = 1 << v
            holders = [i for i, m in enumerate(dom) if m & bit]
            if len(holders) == 1:
                hi = holders[0]
                if dom[hi] != bit:
                    nxt = dom[:]
                    nxt[hi] = bit
                    dfs(nxt, [hi])
                    return
        m = dom[best_i]
        for v in range(n):
            if m >> v & 1:
                nxt = dom[:]
                nxt[best_i] = 1 << v
                dfs(nxt, [best_i])

    dfs([full] * len(pairs), [])
    fail_if(set(surj) != expected, "NON_SLUPECKI_POSITIVE_CASE")
    return len(surj)


def canonical_up_to_duality(a_size, b_size, strict):
    forms = []
    # Direct orientation (A -> B)
    for pa in itertools.permutations(range(a_size)):
        for pb in itertools.permutations(range(a_size, a_size + b_size)):
            edges_rel = tuple(sorted((pa.index(x), pb.index(y)) for x, y in strict))
            forms.append((a_size, b_size, edges_rel))
    # Dual orientation (B -> A)
    for pb in itertools.permutations(range(a_size, a_size + b_size)):
        for pa in itertools.permutations(range(a_size)):
            edges_rel = tuple(sorted((pb.index(y), pa.index(x)) for x, y in strict))
            forms.append((b_size, a_size, edges_rel))
    return min(forms)


def is_connected(n, strict):
    adj = [set() for _ in range(n)]
    for x, y in strict:
        adj[x].add(y)
        adj[y].add(x)
    seen = {0}
    stack = [0]
    while stack:
        u = stack.pop()
        for w in adj[u]:
            if w not in seen:
                seen.add(w)
                stack.append(w)
    return len(seen) == n


def classify_small_orders():
    counts = {}
    ce_classes = set()
    for n in (4, 5, 6):
        classes = {}
        for a_size in range(2, n - 1):
            b_size = n - a_size
            all_edges = [(i, j) for i in range(a_size) for j in range(a_size, n)]
            for mask in range(1 << len(all_edges)):
                strict = frozenset(all_edges[k] for k in range(len(all_edges)) if mask >> k & 1)
                if min(degree_profile(n, strict)) < 2:
                    continue
                if not is_connected(n, strict):
                    continue
                canon = canonical_up_to_duality(a_size, b_size, strict)
                if canon not in classes:
                    classes[canon] = (a_size, b_size, strict)
        counts[n] = len(classes)
        for canon, (a_size, b_size, strict) in classes.items():
            full_e = {(i, j) for i in range(a_size) for j in range(a_size, n)}
            holes = sorted(full_e - set(strict))
            if not holes:
                continue
            if len(holes) == 3 and a_size == 3 and b_size == 3:
                fail_if(degree_profile(n, strict) != (2, 2, 2, 2, 2, 2), "NOT_CROWN_6")
                continue
            univ_a = [i for i in range(a_size) if all((i, j) in strict for j in range(a_size, n))]
            univ_b = [j for j in range(a_size, n) if all((i, j) in strict for i in range(a_size))]
            fail_if(not univ_a or not univ_b, "MISSING_UNIVERSAL")
            s, t = holes[0]
            le = strict | frozenset((i, i) for i in range(n))
            grid = build_four_row_op(a_size, b_size, s, t, univ_a[0], univ_b[0])
            check_binary_witness(n, le, grid, True)
            ce_classes.add(canon)
    fail_if(counts[4] != SPEC["iso_n4_total"], "ISO_N4")
    fail_if(counts[5] != SPEC["iso_n5_total"], "ISO_N5")
    fail_if(counts[6] != SPEC["iso_n6_total"], "ISO_N6")
    fail_if(len(ce_classes) != SPEC["iso_n6_counterexamples"], "ISO_N6_CE")
    return counts, len(ce_classes)


def verify_all():
    # 1. Minimal six-element counterexample 1: K_{3,3} \ e
    n1, s1, le1 = build_poset(3, 3, {(0, 3)})
    fail_if(len(s1) != SPEC["k33_e1_edges"], "K33_E1_EDGES")
    fail_if(degree_profile(n1, s1) != SPEC["k33_e1_deg_profile"], "K33_E1_DEG")
    g1 = build_four_row_op(3, 3, 0, 3, 1, 4)
    p1, d1 = check_binary_witness(n1, le1, g1, True)
    fail_if(p1 != SPEC["k33_e1_prod_pairs"], "K33_E1_PROD")
    fail_if(d1 != SPEC["k33_e1_diag_size"], "K33_E1_DIAG")
    # Restoring missing edge must break isotonicity
    _, _, le_full = build_poset(3, 3, set())
    try:
        check_binary_witness(n1, le_full, g1, True)
    except ValueError as err:
        fail_if(str(err) != "NOT_ISOTONE", "RESTORE_E1_WRONG_ERR")
    else:
        raise ValueError("RESTORE_E1_ACCEPTED")

    # 2. Minimal six-element counterexample 2: K_{3,3} - 2K_2
    n2, s2, le2 = build_poset(3, 3, {(0, 3), (1, 4)})
    fail_if(len(s2) != SPEC["k33_e2_edges"], "K33_E2_EDGES")
    fail_if(degree_profile(n2, s2) != SPEC["k33_e2_deg_profile"], "K33_E2_DEG")
    g2 = build_four_row_op(3, 3, 0, 3, 2, 5)
    p2, d2 = check_binary_witness(n2, le2, g2, True)
    fail_if(p2 != SPEC["k33_e2_prod_pairs"], "K33_E2_PROD")
    fail_if(d2 != SPEC["k33_e2_diag_size"], "K33_E2_DIAG")

    # 3. Four-element boundary remark (K_{2,2} \ e): idempotent witness exists, but poset has leaves
    n4, s4, le4 = build_poset(2, 2, {(0, 2)})
    deg4 = degree_profile(n4, s4)
    fail_if(deg4 != SPEC["leaf4_deg_profile"], "LEAF4_DEG")
    fail_if(min(deg4) != SPEC["leaf4_min_deg"], "LEAF4_MIN_DEG")
    g4 = build_four_row_op(2, 2, 0, 2, 1, 3)
    _, d4 = check_binary_witness(n4, le4, g4, False)
    fail_if(d4 != SPEC["leaf4_diag_size"], "LEAF4_DIAG")
    fail_if(not all(g4[x][x] == x for x in range(n4)), "LEAF4_NOT_IDEM")

    # 4. Higher-arity (k=3) projection-extension witness on K_{3,3} \ e
    triples = list(itertools.product(range(n1), repeat=3))
    fail_if(len(triples) != SPEC["arity3_tuples"], "ARITY3_COUNT")
    vals3 = {t: g1[t[0]][t[1]] for t in triples}
    fail_if(set(vals3.values()) != set(range(n1)), "ARITY3_ONTO")
    for x1, x2 in le1:
        for y1, y2 in le1:
            for z1, z2 in le1:
                fail_if((vals3[(x1, y1, z1)], vals3[(x2, y2, z2)]) not in le1, "ARITY3_ORDER")

    # 5. Infinite family slice: K_{m,n} \ e and K_{m,n} - 2K_2 for (m,n) in 6 shapes
    shapes = ((3, 3), (3, 4), (4, 3), (4, 4), (3, 5), (5, 3))
    fam_checked = 0
    for m, n in shapes:
        # Delete 1 edge
        nt, st, let = build_poset(m, n, {(0, m)})
        gt = build_four_row_op(m, n, 0, m, m - 1, m + n - 1)
        _, dt = check_binary_witness(nt, let, gt, True)
        fail_if(dt != 4, "FAMILY_E1_DIAG")
        fam_checked += 1
        # Delete 2 disjoint edges
        nt2, st2, let2 = build_poset(m, n, {(0, m), (1, m + 1)})
        gt2 = build_four_row_op(m, n, 0, m, m - 1, m + n - 1)
        _, dt2 = check_binary_witness(nt2, let2, gt2, True)
        fail_if(dt2 != 4, "FAMILY_E2_DIAG")
        fam_checked += 1
    fail_if(fam_checked != SPEC["family_checked_count"], "FAMILY_COUNT")

    # 6. Independent binary idempotency check on both 6-element counterexamples
    ib1 = count_binary_idempotents(3, 3, s1)
    ib2 = count_binary_idempotents(3, 3, s2)
    fail_if(ib1 != SPEC["k33_e1_idem_bin"], "K33_E1_IDEM")
    fail_if(ib2 != SPEC["k33_e2_idem_bin"], "K33_E2_IDEM")

    # 7. Independent Slupecki verification on positive small cases: K_{2,2}, K_{2,3}, C_6
    _, s_k22, _ = build_poset(2, 2, set())
    _, s_k23, _ = build_poset(2, 3, set())
    _, s_c6, _ = build_poset(3, 3, {(0, 3), (1, 4), (2, 5)})
    sk22 = count_binary_surjective_slupecki(2, 2, s_k22)
    sk23 = count_binary_surjective_slupecki(2, 3, s_k23)
    sc6 = count_binary_surjective_slupecki(3, 3, s_c6)
    fail_if(sk22 != SPEC["k22_surj_bin"], "K22_SURJ")
    fail_if(sk23 != SPEC["k23_surj_bin"], "K23_SURJ")
    fail_if(sc6 != SPEC["c6_surj_bin"], "C6_SURJ")

    # 8. Exact isomorphism-plus-duality classification for n = 4, 5, 6
    iso_counts, ce_count = classify_small_orders()

    return {
        "k33_e1_prod": p1,
        "k33_e2_prod": p2,
        "fam_checked": fam_checked,
        "idem": (ib1, ib2),
        "positive_surj": (sk22, sk23, sc6),
        "iso_counts": iso_counts,
        "ce_count": ce_count,
    }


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
    summary = verify_all()
    print(
        "independent_ok: prod=(%d,%d) fam=%d idem=%s pos_surj=%s iso=%s ce=%d"
        % (
            summary["k33_e1_prod"],
            summary["k33_e2_prod"],
            summary["fam_checked"],
            summary["idem"],
            summary["positive_surj"],
            tuple(summary["iso_counts"][k] for k in (4, 5, 6)),
            summary["ce_count"],
        )
    )


if __name__ == "__main__":
    try:
        main()
    except ValueError as err:
        print("REJECT", err)
        sys.exit(3)
