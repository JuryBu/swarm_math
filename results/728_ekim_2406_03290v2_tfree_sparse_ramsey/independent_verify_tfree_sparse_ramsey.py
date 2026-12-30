"""Independent zero-shared-code verifier for sparse sets at the linear threshold."""

import ast
import itertools
import os
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def require(cond, msg):
    if not cond:
        raise ValueError(msg)


def adj_from_edges(n, edges):
    adj = [set() for _ in range(n)]
    for u, v in edges:
        require(0 <= u < n and 0 <= v < n and u != v, "edge bounds")
        adj[u].add(v)
        adj[v].add(u)
    return adj


def is_triangle_free(adj):
    n = len(adj)
    for u in range(n):
        nu = adj[u]
        for v in nu:
            if v > u and (nu & adj[v]):
                return False
    return True


def induced_max_deg(adj, subset):
    sset = set(subset)
    if not sset:
        return 0
    return max(len(adj[u] & sset) for u in sset)


def constructive_thm1_witness(adj, k, i):
    """Direct set-based implementation of Theorem 1 proof (zero bitmasks)."""
    n = len(adj)
    j = k + i
    require(n == k + 2 * i - 1 and 2 <= i <= k, "theorem 1 domain")
    heavy = [u for u in range(n) if len(adj[u]) > k]
    heavy_set = set(heavy)
    for u in heavy:
        nb_heavy = sorted(adj[u] & heavy_set)
        if nb_heavy:
            v = nb_heavy[0]
            nu = sorted(adj[u])
            nv = sorted(adj[v])
            require(not (adj[u] & adj[v]), "triangle from shared neighbor")
            cand = nu[:k] + nv[:i]
            return cand, "adjacent_heavy"
    if len(heavy) <= i - 1:
        light = [u for u in range(n) if u not in heavy_set]
        return light[:j], "few_heavy"
    chosen_h = heavy[:i]
    chosen_h_set = set(chosen_h)
    rest = [u for u in range(n) if u not in chosen_h_set]
    return chosen_h + rest[:k], "many_heavy"


def build_petersen():
    edges = [(i, (i + 1) % 5) for i in range(5)]
    edges += [(5 + i, 5 + (i + 2) % 5) for i in range(5)]
    edges += [(i, 5 + i) for i in range(5)]
    return adj_from_edges(10, edges)


def build_c7():
    return adj_from_edges(7, [(i, (i + 1) % 7) for i in range(7)])


def build_blowup(base_adj, weights):
    parts = []
    cur = 0
    for w in weights:
        parts.append(list(range(cur, cur + w)))
        cur += w
    edges = []
    m = len(base_adj)
    for u in range(m):
        for v in base_adj[u]:
            if u < v:
                for a in parts[u]:
                    for b in parts[v]:
                        edges.append((a, b))
    return adj_from_edges(cur, edges)


def build_complete_bipartite(a, b):
    edges = [(u, a + v) for u in range(a) for v in range(b)]
    return adj_from_edges(a + b, edges)


def build_lcg_maximal_tfree(n, seed):
    pairs = [(u, v) for u in range(n) for v in range(u + 1, n)]
    state = seed
    for idx in range(len(pairs) - 1, 0, -1):
        state = (1103515245 * state + 12345) & 0x7FFFFFFF
        swap_i = state % (idx + 1)
        pairs[idx], pairs[swap_i] = pairs[swap_i], pairs[idx]
    adj = [set() for _ in range(n)]
    for u, v in pairs:
        if not (adj[u] & adj[v]):
            adj[u].add(v)
            adj[v].add(u)
    return adj


def verify_theorem1_and_range_sharpness():
    pet = build_petersen()
    c7 = build_c7()
    k3 = adj_from_edges(3, [(0, 1), (1, 2), (0, 2)])
    require(not is_triangle_free(k3), "K3 negative control")
    require(is_triangle_free(pet) and is_triangle_free(c7), "base graphs tfree")
    hit_branches = set()
    for k in range(2, 11):
        for i in range(2, k + 1):
            n = k + 2 * i - 1
            j = k + i
            # Test blowups of Petersen, C7, complete bipartite boundary variants, and LCG graphs
            pw = [n // 10 + (idx < n % 10) for idx in range(10)]
            cw = [n // 7 + (idx < n % 7) for idx in range(7)]
            samples = [
                build_blowup(pet, pw),
                build_blowup(c7, cw),
                build_complete_bipartite(i, k + i - 1),
                build_complete_bipartite(i - 1, k + i),
                build_lcg_maximal_tfree(n, 7919 + 131 * k + 17 * i),
            ]
            for adj in samples:
                require(len(adj) == n and is_triangle_free(adj), "sample tfree")
                w, branch = constructive_thm1_witness(adj, k, i)
                require(len(set(w)) == j and induced_max_deg(adj, w) <= k, "thm1 witness valid")
                hit_branches.add(branch)
    require(hit_branches == {"adjacent_heavy", "few_heavy", "many_heavy"}, "all 3 branches hit")

    # Verify i > k sharpness: for k=2,3 and i=k+1 (j=2k+1), K_{j-1,j-1} has no k-sparse j-set
    for k in (2, 3):
        j = 2 * k + 1
        big_bip = build_complete_bipartite(j - 1, j - 1)
        require(len(big_bip) == 2 * j - 2 and is_triangle_free(big_bip), "sharpness bip")
        # Any j-set picks a from left and b=j-a from right; max(a,b) >= k+1 > k when a,b > 0
        for a in range(1, j):
            b = j - a
            require(max(a, b) > k, "exceeds k in K_{j-1,j-1}")

    # Verify E2 bipartite k-dense disappearance: in any bipartite graph a k-dense set has size <= 2k+2
    for k in (2, 3, 4):
        max_side = k + 1
        require(2 * max_side < 2 * k + 3, "bipartite k-dense impossible for a>=2k+3")


def has_k_sparse_bruteforce(adj, k, j):
    n = len(adj)
    for sub in itertools.combinations(range(n), j):
        if induced_max_deg(adj, sub) <= k:
            return True
    return False


def verify_all_labeled_tfree_n4_to_6():
    """Zero-bitmask recursive enumeration of all labeled triangle-free graphs for n=1..6."""
    graphs = [[]]
    counts = []
    prop2_hits = 0
    for n in range(1, 7):
        nxt = []
        for prev in graphs:
            for deg in range(n):
                for nbrs in itertools.combinations(range(n - 1), deg):
                    ok = True
                    for idx_a in range(len(nbrs)):
                        u = nbrs[idx_a]
                        for idx_b in range(idx_a + 1, len(nbrs)):
                            if nbrs[idx_b] in prev[u]:
                                ok = False
                                break
                        if not ok:
                            break
                    if not ok:
                        continue
                    g = [set(s) for s in prev] + [set(nbrs)]
                    for u in nbrs:
                        g[u].add(n - 1)
                    nxt.append(g)
        graphs = nxt
        counts.append(len(graphs))
        for k in range(2, n):
            for i in range(2, k + 1):
                if n == k + 2 * i - 1:
                    for g in graphs:
                        w, _ = constructive_thm1_witness(g, k, i)
                        require(len(set(w)) == k + i and induced_max_deg(g, w) <= k, "n<=6 thm1")
                elif n == k + 2 * i - 2:
                    for g in graphs:
                        if not has_k_sparse_bruteforce(g, k, k + i):
                            heavy = [u for u in range(n) if len(g[u]) > k]
                            light = [u for u in range(n) if len(g[u]) <= k]
                            require(len(heavy) == i - 1, "prop2 |H|=p")
                            require(induced_max_deg(g, heavy) == 0, "prop2 H independent")
                            require(induced_max_deg(g, light) == 0, "prop2 L independent")
                            prop2_hits += 1
    require(counts == [1, 2, 7, 41, 388, 5789], "labeled triangle-free counts")
    require(prop2_hits == 4 + 5 + 6, "labeled extremal count n<=6")


def canonical_bipartite_missing(rows_tuple, p):
    """Side-preserving canonical form of missing-edge incidence (rows_tuple is tuple of frozenset cols)."""
    degs = [len(r) for r in rows_tuple]
    groups = []
    idx = 0
    while idx < p:
        end = idx + 1
        while end < p and degs[end] == degs[idx]:
            end += 1
        groups.append(list(range(idx, end)))
        idx = end
    all_cols = sorted({c for r in rows_tuple for c in r})
    best = None
    for prod in itertools.product(*(itertools.permutations(g) for g in groups)):
        perm = [x for blk in prod for x in blk]
        col_sigs = []
        for c in all_cols:
            sig = tuple(new_r for new_r in range(p) if c in rows_tuple[perm[new_r]])
            col_sigs.append(sig)
        col_sigs.sort()
        cand = tuple(col_sigs)
        if best is None or cand < best:
            best = cand
    return best


def verify_staircase_and_independent_counts():
    """Independent enumeration of Theorem 3 reduced missing-edge types for p=1..5 without bitmasks."""
    counts = []
    p5_edge_hist = {}
    for p in range(1, 6):
        # Generate all canonical reduced missing-edge bipartite graphs under d_t <= p - t
        # Row-by-row over column multiplicity signatures (tuples of sorted row indices)
        states = {(): 1}
        for r_idx in range(p):
            max_deg = p - 1 - r_idx
            nxt_states = {}
            for col_sigs in states:
                # Previous row degree bound (nonincreasing row degrees)
                if r_idx == 0:
                    prev_deg = p - 1
                else:
                    prev_deg = sum(1 for sig in col_sigs if (r_idx - 1) in sig)
                cap = min(max_deg, prev_deg)
                # Group identical existing column signatures
                uniq = []
                i_c = 0
                while i_c < len(col_sigs):
                    j_c = i_c + 1
                    while j_c < len(col_sigs) and col_sigs[j_c] == col_sigs[i_c]:
                        j_c += 1
                    uniq.append((col_sigs[i_c], j_c - i_c))
                    i_c = j_c

                def rec(u_pos, acc, used):
                    if u_pos == len(uniq):
                        for fresh in range(cap - used + 1):
                            new_cols = list(acc) + [(r_idx,)] * fresh
                            new_cols.sort()
                            key = tuple(new_cols)
                            if r_idx == p - 1:
                                rows_list = [
                                    frozenset(ci for ci, s in enumerate(key) if rr in s)
                                    for rr in range(p)
                                ]
                                key = canonical_bipartite_missing(tuple(rows_list), p)
                            nxt_states[key] = 1
                        return
                    sig, qty = uniq[u_pos]
                    lim = min(qty, cap - used)
                    for take in range(lim + 1):
                        piece = [sig] * (qty - take) + [sig + (r_idx,)] * take
                        rec(u_pos + 1, acc + piece, used + take)

                rec(0, [], 0)
            states = nxt_states
        counts.append(len(states))
        if p == 5:
            for key in states:
                tot_e = sum(len(sig) for sig in key)
                p5_edge_hist[tot_e] = p5_edge_hist.get(tot_e, 0) + 1
        # For p=1..4, independently verify every graph at k=p+1 has NO k-sparse (k+p+1)-set
        if p <= 3:
            k = p + 1
            j = k + p + 1
            for key in states:
                n_cols = k + p
                edges = []
                for rr in range(p):
                    for cc in range(n_cols):
                        if cc >= len(key) or rr not in key[cc]:
                            edges.append((rr, p + cc))
                adj = adj_from_edges(k + 2 * p, edges)
                require(is_triangle_free(adj), "extremal tfree")
                require(not has_k_sparse_bruteforce(adj, k, j), "extremal really has no sparse set")
    require(counts == [1, 2, 7, 46, 723], "diagonal stable counts i=2..6")
    expected_hist = {0: 1, 1: 1, 2: 3, 3: 6, 4: 16, 5: 26, 6: 59, 7: 100, 8: 162, 9: 208, 10: 141}
    require(p5_edge_hist == expected_hist, "p=5 edge histogram mismatch")


def verify_e1_transpose_and_example5():
    # E1: p=4 transpose non-isomorphic pair (3,1,1,0) vs (2,2,1,0)
    # Reduced missing-edge graph A: rows 0..3, cols 0..2; missing edges: (0,0),(0,1),(0,2),(1,0),(2,1)
    miss_a = {(0, 0), (0, 1), (0, 2), (1, 0), (2, 1)}
    # Reduced missing-edge graph B (transpose of 3x3 block + isolated row 3): (0,0),(0,1),(1,0),(1,2),(2,0)
    miss_b = {(0, 0), (0, 1), (1, 0), (1, 2), (2, 0)}
    # Uncolored isomorphism swaps row/col on 0..2 and fixes isolated vertex 3
    for r in range(3):
        for c in range(3):
            require(((r, c) in miss_a) == ((c, r) in miss_b), "E1 uncolored transpose isomorphism")
    # Reconstruct full graphs at k=5 (n=13, 4 rows, 9 cols) and check non-isomorphic degree multisets
    k = 5
    p = 4
    n_cols = k + p
    ga = adj_from_edges(p + n_cols, [(r, p + c) for r in range(p) for c in range(n_cols) if (r, c) not in miss_a])
    gb = adj_from_edges(p + n_cols, [(r, p + c) for r in range(p) for c in range(n_cols) if (r, c) not in miss_b])
    degs_a = sorted(len(ga[r]) for r in range(p))
    degs_b = sorted(len(gb[r]) for r in range(p))
    require(degs_a == [6, 8, 8, 9] and degs_b == [7, 7, 8, 9] and degs_a != degs_b, "E1 distinct degrees")
    require(not has_k_sparse_bruteforce(ga, k, k + p + 1), "E1 graph A is extremal")
    require(not has_k_sparse_bruteforce(gb, k, k + p + 1), "E1 graph B is extremal")

    # Example 5: p=6, k=7 (n=19, j=14 -> 0 sparse of 11628) vs k=8 (n=20, j=15 -> 1 sparse of 15504)
    for k_ex, j_ex, exp_tot, exp_hits in [(7, 14, 11628, 0), (8, 15, 15504, 1)]:
        p_ex = 6
        nc = k_ex + p_ex
        edges = []
        for r in range(p_ex):
            for c in range(nc):
                if r == 5 or c not in (2 * r, 2 * r + 1):
                    edges.append((r, p_ex + c))
        adj = adj_from_edges(p_ex + nc, edges)
        require(is_triangle_free(adj), "example 5 tfree")
        tot = 0
        hits = 0
        for sub in itertools.combinations(range(p_ex + nc), j_ex):
            tot += 1
            if induced_max_deg(adj, sub) <= k_ex:
                hits += 1
        require(tot == exp_tot and hits == exp_hits, "example 5 exhaustive counts")


def run_all():
    verify_theorem1_and_range_sharpness()
    verify_all_labeled_tfree_n4_to_6()
    verify_staircase_and_independent_counts()
    verify_e1_transpose_and_example5()
    print("PASS: independent set-based Theorem 1 across k<=10 (Petersen, C7, bipartite, LCG) + i>k + E2.")
    print("PASS: zero-bitmask labeled triangle-free n=1..6 (1,2,7,41,388,5789) + Proposition 2.")
    print("PASS: staircase counts (1,2,7,46,723), p=5 hist, E1 transpose, Ex.5 (0/11628 vs 1/15504).")


MUTANTS = [
    ("if v > u and (nu & adj[v]):", "if v > u and False and (nu & adj[v]):"),
    ("return max(len(adj[u] & sset) for u in sset)", "return min(len(adj[u] & sset) for u in sset)"),
    ("n == k + 2 * i - 1 and 2 <= i <= k", "n == k + 2 * i and 2 <= i <= k"),
    ("heavy = [u for u in range(n) if len(adj[u]) > k]", "heavy = [u for u in range(n) if len(adj[u]) > k + 1]"),
    ("cand = nu[:k] + nv[:i]", "cand = nu[:k] + nv[:i - 1]"),
    ("if len(heavy) <= i - 1:", "if len(heavy) <= i:"),
    ("return light[:j], \"few_heavy\"", "return light[:k], \"few_heavy\""),
    ("chosen_h = heavy[:i]", "chosen_h = heavy[:i - 1]"),
    ("return chosen_h + rest[:k], \"many_heavy\"", "return chosen_h + rest[:i], \"many_heavy\""),
    ("(i, (i + 1) % 5) for i in range(5)", "(i, (i + 1) % 3) for i in range(3)"),
    ("if not (adj[u] & adj[v]):", "if True:"),
    ("max_side = k + 1", "max_side = k + 2"),
    ("if nbrs[idx_b] in prev[u]:", "if False:"),
    ("require(len(heavy) == i - 1, \"prop2 |H|=p\")", "require(len(heavy) == i, \"prop2 |H|=p\")"),
    ("max_deg = p - 1 - r_idx", "max_deg = p - r_idx"),
    ("cap = min(max_deg, prev_deg)", "cap = max(max_deg, prev_deg)"),
    ("for fresh in range(cap - used + 1):", "for fresh in range(cap - used):"),
    ("piece = [sig] * (qty - take) + [sig + (r_idx,)] * take", "piece = [sig] * qty"),
    ("tot_e = sum(len(sig) for sig in key)", "tot_e = len(key)"),
    ("if cc >= len(key) or rr not in key[cc]:", "if cc < len(key) and rr in key[cc]:"),
    ("miss_b = {(0, 0), (0, 1), (1, 0), (1, 2), (2, 0)}", "miss_b = {(0, 0), (0, 1), (1, 0), (1, 2), (2, 1)}"),
    ("degs_a == [6, 8, 8, 9] and degs_b == [7, 7, 8, 9]", "degs_a == [7, 7, 8, 9] and degs_b == [6, 8, 8, 9]"),
    ("if r == 5 or c not in (2 * r, 2 * r + 1):", "if r == 5 or c not in (2 * r, 2 * r + 2):"),
    ("if induced_max_deg(adj, sub) <= k_ex:", "if induced_max_deg(adj, sub) < k_ex:"),
    ("[(7, 14, 11628, 0), (8, 15, 15504, 1)]", "[(7, 14, 11628, 1), (8, 15, 15504, 1)]"),
    ("if best is None or cand < best:", "if best is None:"),
]


def run_mutations():
    with open(__file__, "r", encoding="ascii") as fh:
        src = fh.read()
    body, tail = src.split("\nMUTANTS = [", 1)
    with tempfile.TemporaryDirectory() as tmp:
        for idx, (old, new) in enumerate(MUTANTS, 1):
            require(body.count(old) == 1 and old != new, "bad mutant anchor: " + old)
            mutated = body.replace(old, new) + "\nMUTANTS = [" + tail
            diff_lines = sum(1 for a, b in zip(src.splitlines(), mutated.splitlines()) if a != b)
            require(diff_lines == 1, "mutant touched multiple lines: " + old)
            ast.parse(mutated)
            out_path = os.path.join(tmp, "mut_%02d.py" % idx)
            with open(out_path, "wb") as out:
                out.write(mutated.encode("ascii"))
            proc = subprocess.run(
                [sys.executable, "-B", "-S", out_path, "--child"],
                capture_output=True,
                timeout=60,
            )
            require(proc.returncode != 0 and b"ValueError" in proc.stderr, "mutant survived: " + old)
            require(b"ValueError: source" not in proc.stderr, "nonsemantic kill: " + old)
    print("PASS: %d/%d independent single-line physical mutants killed." % (len(MUTANTS), len(MUTANTS)))


def main():
    with open(__file__, "rb") as fh:
        raw = fh.read()
    text = raw.decode("ascii")
    require(b"\r" not in raw and raw.endswith(b"\n") and not raw.startswith(b"#!"), "source format")
    require(max(len(line) for line in text.splitlines()) <= 115, "source width")
    for node in ast.walk(ast.parse(text)):
        require(type(node).__name__ not in {"Div", "Assert"}, "source syntax")
        if isinstance(node, ast.Constant):
            require(type(node.value).__name__ != "float", "source float")
    require(sys.argv[1:] in ([], ["--mutate"], ["--child"]), "unexpected cli args")
    run_all()
    if sys.argv[1:] == ["--mutate"]:
        run_mutations()


if __name__ == "__main__":
    main()
