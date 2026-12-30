"""Independent zero-shared-code verifier for delooping polyhedral coproducts."""

import ast
import itertools
import math
import os
import subprocess
import sys
import tempfile
from fractions import Fraction

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def require(cond, msg):
    if not cond:
        raise ValueError(msg)


def is_shifted_sets(faces):
    """Set-based shiftedness check (zero bitmasks)."""
    for f in faces:
        for v in f:
            for u in range(v):
                if u not in f:
                    shifted_f = (f - {v}) | {u}
                    if shifted_f not in faces:
                        return False
    return True


def critical_faces_sets(faces, supp):
    """Return critical faces sigma <= supp with p=min(supp) not in sigma and sigma U {p} not in faces."""
    p_min = min(supp)
    out = []
    for f in faces:
        if f.issubset(supp) and p_min not in f and (f | {p_min}) not in faces:
            out.append(f)
    return sorted(out, key=lambda s: (len(s), sorted(s)))


def rank_gj_fraction(mat):
    """Independent Gauss-Jordan matrix rank over Q using Fraction."""
    if not mat or not mat[0]:
        return 0
    rows = [[Fraction(x, 1) for x in r] for r in mat]
    n_rows = len(rows)
    n_cols = len(rows[0])
    piv_r = 0
    for col in range(n_cols):
        found = -1
        for r in range(piv_r, n_rows):
            if rows[r][col] != 0:
                found = r
                break
        if found == -1:
            continue
        if found != piv_r:
            rows[piv_r], rows[found] = rows[found], rows[piv_r]
        inv = rows[piv_r][col] ** (-1)
        rows[piv_r] = [v * inv for v in rows[piv_r]]
        for r in range(n_rows):
            if r != piv_r and rows[r][col] != 0:
                fac = rows[r][col]
                rows[r] = [rows[r][c] - fac * rows[piv_r][c] for c in range(n_cols)]
        piv_r += 1
        if piv_r == n_rows:
            break
    return piv_r


def verify_shifted_complex(faces, n):
    """Verify Section 3 critical cubes, relative cohomology, and disjoint-axis separation."""
    require(is_shifted_sets(faces), "complex must be shifted")
    all_crit = []
    dim_counts = [0] * (n + 1)
    verts = list(range(n))
    for sz in range(1, n + 1):
        for comb in itertools.combinations(verts, sz):
            supp = frozenset(comb)
            p = min(supp)
            k_i = [f for f in faces if f.issubset(supp)]
            k_i_set = set(k_i)
            crits = critical_faces_sets(faces, supp)
            for sig in crits:
                require(len(sig) >= 1 and len(sig) < len(supp), "critical face dimension bound")
                # Check maximality in K_I
                for v in supp:
                    if v not in sig:
                        require((sig | {v}) not in k_i_set, "critical face not maximal in K_I")
                # Check every proper face of sig lies in closed star of p
                for v in sig:
                    proper = sig - {v}
                    require((proper | {p}) in k_i_set, "proper face outside closed star")
                all_crit.append((supp, sig))
                dim_counts[len(sig)] += 1
            # Verify reduced Betti numbers of K_I match critical counts at every degree
            # Reduced chain complex C_d(K_I) has faces of size d+1 (empty face at d=-1)
            by_sz = {k: sorted([f for f in k_i if len(f) == k], key=lambda s: sorted(s)) for k in range(sz + 2)}
            crit_by_sz = {k: sum(1 for sig in crits if len(sig) == k) for k in range(sz + 2)}
            for k in range(1, sz + 1):
                cur = by_sz[k]
                lo = by_sz[k - 1]
                hi = by_sz[k + 1]
                lo_idx = {f: idx for idx, f in enumerate(lo)}
                bd_down = [[0] * len(cur) for _ in range(len(lo))]
                for c_i, f in enumerate(cur):
                    sf = sorted(f)
                    for pos, v in enumerate(sf):
                        sub = f - {v}
                        bd_down[lo_idx[sub]][c_i] = -1 if (pos % 2) else 1
                cur_idx = {f: idx for idx, f in enumerate(cur)}
                bd_up = [[0] * len(hi) for _ in range(len(cur))]
                for c_i, f in enumerate(hi):
                    sf = sorted(f)
                    for pos, v in enumerate(sf):
                        sub = f - {v}
                        bd_up[cur_idx[sub]][c_i] = -1 if (pos % 2) else 1
                # Verify d^2 = 0
                for r_i in range(len(lo)):
                    for c_i in range(len(hi)):
                        val = sum(bd_down[r_i][m] * bd_up[m][c_i] for m in range(len(cur)))
                        require(val == 0, "chain boundary squared nonzero")
                betti = len(cur) - rank_gj_fraction(bd_down) - rank_gj_fraction(bd_up)
                require(betti == crit_by_sz[k], "reduced homology mismatch vs critical faces")

    # Verify cross-support separation: disjoint critical faces cannot have union in K
    for idx_a in range(len(all_crit)):
        _, s1 = all_crit[idx_a]
        for idx_b in range(idx_a + 1, len(all_crit)):
            _, s2 = all_crit[idx_b]
            if not (s1 & s2):
                require((s1 | s2) not in faces, "disjoint critical cubes met inside a face")

    # Assign explicit disjoint rational intervals (2^(-2j), 2^(-2j+1)) and test single-axis activation
    intervals = {}
    for j_idx, pair in enumerate(all_crit, 1):
        intervals[pair] = (Fraction(1, 1 << (2 * j_idx)), Fraction(1, 1 << (2 * j_idx - 1)))
    # Test midpoint of each critical box: exactly one box activates
    for target in all_crit:
        lo_t, hi_t = intervals[target]
        mid = (lo_t + hi_t) * Fraction(1, 2)
        pt = [mid if v in target[1] else Fraction(0, 1) for v in range(n)]
        active = []
        for pair in all_crit:
            lo_p, hi_p = intervals[pair]
            if all(lo_p < pt[v] < hi_p for v in pair[1]):
                active.append(pair)
        require(active == [target], "single-axis box activation violated")
    return tuple(dim_counts)


def bfs_components(nodes, adj_map):
    seen = set()
    comps = 0
    for u in nodes:
        if u not in seen:
            comps += 1
            queue = [u]
            seen.add(u)
            while queue:
                cur = queue.pop()
                for nb in adj_map.get(cur, ()):
                    if nb in nodes and nb not in seen:
                        seen.add(nb)
                        queue.append(nb)
    return comps


def mcs_peo(n, adj):
    """Maximum Cardinality Search (MCS) to construct a Perfect Elimination Ordering."""
    weight = [0] * n
    unnumbered = set(range(n))
    order = []
    while unnumbered:
        best = max(unnumbered, key=lambda v: (weight[v], -v))
        unnumbered.remove(best)
        order.append(best)
        for nb in adj[best]:
            if nb in unnumbered:
                weight[nb] += 1
    peo_list = list(reversed(order))
    pos = {v: i for i, v in enumerate(peo_list)}
    for v in peo_list:
        later = [u for u in adj[v] if pos[u] > pos[v]]
        for a_i in range(len(later)):
            for b_i in range(a_i + 1, len(later)):
                if later[b_i] not in adj[later[a_i]]:
                    return None
    return peo_list


def clique_tree_from_peo(n, adj, peo_list):
    """Independent clique tree construction directly via PEO elimination (not Kruskal)."""
    # Build in reverse PEO order (adding simplicial vertices one by one)
    cliques = []
    tree_edges = []
    seen = set()
    for v in reversed(peo_list):
        nbrs = frozenset(u for u in adj[v] if u in seen)
        seen.add(v)
        new_c = nbrs | {v}
        if not cliques:
            cliques.append(new_c)
            continue
        # Find an existing maximal clique containing nbrs
        parent = -1
        for idx, clq in enumerate(cliques):
            if nbrs.issubset(clq):
                parent = idx
                break
        require(parent >= 0, "no parent clique containing simplicial neighborhood")
        if cliques[parent] == nbrs:
            cliques[parent] = new_c
        else:
            new_idx = len(cliques)
            cliques.append(new_c)
            tree_edges.append((parent, new_idx))
    return cliques, tree_edges


def flag_faces_from_adj(n, adj):
    faces = {frozenset()}
    for sz in range(1, n + 1):
        for comb in itertools.combinations(range(n), sz):
            ok = True
            for i in range(sz):
                for j in range(i + 1, sz):
                    if comb[j] not in adj[comb[i]]:
                        ok = False
                        break
                if not ok:
                    break
            if ok:
                faces.add(frozenset(comb))
    return faces


def verify_chordal_graph(n, edges):
    adj = [set() for _ in range(n)]
    for u, v in edges:
        adj[u].add(v)
        adj[v].add(u)
    peo_list = mcs_peo(n, adj)
    require(peo_list is not None, "graph is not chordal")
    cliques, tree_edges = clique_tree_from_peo(n, adj, peo_list)
    m_c = len(cliques)
    require(len(tree_edges) == m_c - 1, "clique graph must be a tree")
    faces = flag_faces_from_adj(n, adj)

    # Check running-intersection property for every face tau (including empty face)
    for tau in faces:
        nodes = {i for i in range(m_c) if tau.issubset(cliques[i])}
        require(len(nodes) >= 1, "face missing from clique tree")
        sub_adj = {i: set() for i in nodes}
        for a, b in tree_edges:
            if a in nodes and b in nodes and tau.issubset(cliques[a] & cliques[b]):
                sub_adj[a].add(b)
                sub_adj[b].add(a)
        require(bfs_components(nodes, sub_adj) == 1, "running-intersection subtree disconnected")

    # For every nonempty support I, verify quotient graph rank equals c_I - 1
    ranks = []
    for sz in range(1, n + 1):
        for comb in itertools.combinations(range(n), sz):
            supp = frozenset(comb)
            u_nodes = {i for i in range(m_c) if cliques[i] & supp}
            out_nodes = set(range(m_c)) - u_nodes
            out_edges = [(a, b) for a, b in tree_edges if not ((cliques[a] & cliques[b]) & supp)]
            # Contract all u_nodes into a single basepoint vertex (-1)
            q_nodes = set(out_nodes) | {-1}
            q_adj = {u: [] for u in q_nodes}
            for a, b in out_edges:
                qa = -1 if a in u_nodes else a
                qb = -1 if b in u_nodes else b
                q_adj[qa].append(qb)
                q_adj[qb].append(qa)
            require(bfs_components(q_nodes, q_adj) == 1, "quotient T/U_I must be connected")
            cycle_rank = len(out_edges) - len(out_nodes)
            # Compare with components of induced subgraph K_I minus 1
            sub_g_adj = {v: adj[v] & supp for v in supp}
            c_i = bfs_components(supp, sub_g_adj)
            require(cycle_rank == c_i - 1, "quotient graph rank != c_I - 1")
            ranks.append(cycle_rank)
    return tuple(ranks)


def mobius(k):
    n = k
    primes = 0
    d = 2
    while d * d <= n:
        if n % d == 0:
            n //= d
            if n % d == 0:
                return 0
            primes += 1
        d += 1
    if n > 1:
        primes += 1
    return -1 if (primes % 2) else 1


def witt_multidegree_dim(mults, letter_mults):
    """Independent Witt formula for free Lie algebra multidegree dimension (zero Lyndon enumeration)."""
    total = sum(mults)
    if total == 0:
        return 0
    g = 0
    for m in mults:
        g = math.gcd(g, m)
    acc = 0
    for d in range(1, g + 1):
        if g % d != 0:
            continue
        mu = mobius(d)
        if mu == 0:
            continue
        term = math.factorial(total // d)
        for m, l_cnt in zip(mults, letter_mults):
            q = m // d
            term //= math.factorial(q)
            term *= l_cnt ** q
        acc += mu * term
    require(acc % total == 0, "Witt divisibility")
    return acc // total


def witt_rational_ranks(n, edges, cap):
    """Compute rational homotopy ranks of P_K for chordal graph K via pure Witt formula."""
    adj = [set() for _ in range(n)]
    for u, v in edges:
        adj[u].add(v)
        adj[v].add(u)
    labels = []
    for sz in range(2, n + 1):
        for comb in itertools.combinations(range(n), sz):
            labels.append((frozenset(comb), sz - 1))
    ranks = [0] * (cap + 1)

    def rec(idx, rem_wt, chosen_m, chosen_l, supp_acc):
        if idx == len(labels):
            wt = cap - rem_wt
            if wt == 0:
                return
            sub_adj = {v: adj[v] & supp_acc for v in supp_acc}
            c_i = bfs_components(supp_acc, sub_adj) - 1
            if c_i <= 0:
                return
            dim = witt_multidegree_dim(chosen_m, chosen_l)
            ranks[wt] += dim * c_i
            if wt % 2 == 1 and 2 * wt <= cap:
                ranks[2 * wt] += dim * c_i
            return
        lbl, l_cnt = labels[idx]
        lbl_sz = len(lbl)
        # Skip this label
        rec(idx + 1, rem_wt, chosen_m, chosen_l, supp_acc)
        # Include m >= 1 copies
        max_m = rem_wt // lbl_sz
        for m in range(1, max_m + 1):
            rec(idx + 1, rem_wt - m * lbl_sz, chosen_m + (m,), chosen_l + (l_cnt,), supp_acc | lbl)

    rec(0, cap, (), (), frozenset())
    return tuple(ranks)


def verify_referee_stress_cases_and_obstruction_bounds():
    # 1. Zero-vertex complex K = {empty}: no nonempty supports, empty product
    empty_faces = {frozenset()}
    require(is_shifted_sets(empty_faces), "empty complex is shifted")

    # 2. Disconnected shifted complex with maximal faces {0,1}, {2}, {3}
    disc_shifted = {frozenset(), frozenset([0]), frozenset([1]), frozenset([2]), frozenset([3]), frozenset([0, 1])}
    dc = verify_shifted_complex(disc_shifted, 4)
    # For I={0,1,2,3}, critical faces are {2} and {3} -> S^1 v S^1
    crit_0123 = critical_faces_sets(disc_shifted, frozenset([0, 1, 2, 3]))
    require(crit_0123 == [frozenset([2]), frozenset([3])], "disc shifted")
    require(dc[1] >= 3, "disconnected shifted 1-spheres")

    # 3. Shifted non-flag complex: boundary of 2-simplex dDelta^2
    bd_tri = {frozenset(c) for r in range(3) for c in itertools.combinations(range(3), r)}
    require(verify_shifted_complex(bd_tri, 3) == (0, 0, 1, 0), "boundary of 2-simplex")

    # 4. C4 negative control: NOT chordal and exhibits disjoint critical box collision
    c4_edges = [(0, 1), (1, 2), (2, 3), (3, 0)]
    c4_adj = [set() for _ in range(4)]
    for u, v in c4_edges:
        c4_adj[u].add(v)
        c4_adj[v].add(u)
    require(mcs_peo(4, c4_adj) is None, "C4 must fail chordality")
    c4_faces = flag_faces_from_adj(4, c4_adj)
    require(not is_shifted_sets(c4_faces), "C4 not shifted")
    # Disjoint critical vertices {2} (in {0,2}) and {3} (in {1,3}) share edge {2,3} in C4
    require(critical_faces_sets(c4_faces, frozenset([0, 2])) == [frozenset([2])], "C4 crit 02")
    require(critical_faces_sets(c4_faces, frozenset([1, 3])) == [frozenset([3])], "C4 crit 13")
    require(frozenset([2, 3]) in c4_faces, "C4 disjoint critical collision")

    # 5. Three isolated points (P2-1 stress test): infinitely many full-support words
    iso3_ranks = witt_rational_ranks(3, [], 8)
    require(all(iso3_ranks[w] > 0 for w in range(2, 9)), "3 isolated points high-weight")
    # Verify obstruction vanishing inequality: for every (|I|, w_b >= |I|, s >= 2), either s <= w_b or s > |I|
    for m_size in range(2, 7):
        for w_b in range(m_size, m_size + 5):
            for s in range(2, m_size + 5):
                # pi_s(Z_b) = 0 when s <= w_b; H^s(Sigma|K_I|) = 0 when s > |I|
                vanishes = (s <= w_b) or (s > m_size)
                require(vanishes, "obstruction group must vanish")


def run_all():
    # Exhaustive chordal graph census n=1..4 via MCS + PEO clique tree
    chordal_counts = []
    for n in range(1, 5):
        all_pairs = list(itertools.combinations(range(n), 2))
        cnt = 0
        for mask in range(1 << len(all_pairs)):
            es = [all_pairs[i] for i in range(len(all_pairs)) if (mask >> i) & 1]
            adj = [set() for _ in range(n)]
            for u, v in es:
                adj[u].add(v)
                adj[v].add(u)
            if mcs_peo(n, adj) is not None:
                verify_chordal_graph(n, es)
                cnt += 1
        chordal_counts.append(cnt)
    require(chordal_counts == [1, 2, 8, 61], "chordal census n=1..4")

    # Exhaustive shifted complex census n=1..4 via set-based enumeration
    shifted_counts = []
    for n in range(1, 5):
        base = {frozenset()} | {frozenset([i]) for i in range(n)}
        cand_faces = [frozenset(c) for r in range(2, n + 1) for c in itertools.combinations(range(n), r)]
        pool = [base]
        for f in cand_faces:
            nxt = []
            for cx in pool:
                nxt.append(cx)
                if all((f - {v}) in cx for v in f):
                    cand_cx = cx | {f}
                    if is_shifted_sets(cand_cx):
                        nxt.append(cand_cx)
            pool = nxt
        for cx in pool:
            verify_shifted_complex(cx, n)
        shifted_counts.append(len(pool))
    require(shifted_counts == [1, 2, 5, 17], "shifted census n=1..4")

    # Independent Witt-formula rational homotopy ranks for P3 and P4
    p3_ranks = witt_rational_ranks(3, [(0, 1), (1, 2)], 6)
    p4_ranks = witt_rational_ranks(4, [(0, 1), (1, 2), (2, 3)], 6)
    require(p3_ranks == (0, 0, 1, 0, 0, 0, 0), "P3 Witt rational ranks")
    require(p4_ranks == (0, 0, 3, 4, 6, 12, 22), "P4 Witt rational ranks")

    # P4 chordal rank sum check (5 non-face disconnected supports: 02,03,13,013,023)
    require(sum(verify_chordal_graph(4, [(0, 1), (1, 2), (2, 3)])) == 5, "P4 total circles")

    # Referee stress cases & obstruction vanishing
    verify_referee_stress_cases_and_obstruction_bounds()

    print("PASS: independent MCS+PEO clique trees for all chordal graphs n=1..4 (1,2,8,61).")
    print("PASS: set-based shifted complexes n=1..4 (1,2,5,17) + Fraction GJ Betti + disjoint boxes.")
    print("PASS: pure Witt-Mobius ranks P3=(0,0,1,0,0,0,0), P4=(0,0,3,4,6,12,22) + referee stress cases.")


MUTANTS = [
    ("shifted_f = (f - {v}) | {u}", "shifted_f = (f - {u}) | {v}"),
    ("p_min = min(supp)", "p_min = max(supp)"),
    ("p_min not in f and (f | {p_min}) not in faces", "p_min not in f and (f | {p_min}) in faces"),
    ("return piv_r", "return max(0, piv_r - 1)"),
    ("bd_down[lo_idx[sub]][c_i] = -1 if (pos % 2) else 1", "bd_down[lo_idx[sub]][c_i] = 1"),
    ("len(cur) - rank_gj_fraction(bd_down) - rank_gj_fraction(bd_up)",
     "len(cur) - rank_gj_fraction(bd_down)"),
    ("(Fraction(1, 1 << (2 * j_idx)), Fraction(1, 1 << (2 * j_idx - 1)))",
     "(Fraction(0, 1), Fraction(1, 1))"),
    ("if all(lo_p < pt[v] < hi_p for v in pair[1]):",
     "if all(pt[v] <= hi_p for v in pair[1]):"),
    ("max(unnumbered, key=lambda v: (weight[v], -v))",
     "min(unnumbered, key=lambda v: (weight[v], -v))"),
    ("if later[b_i] not in adj[later[a_i]]:", "if False:"),
    ("if nbrs.issubset(clq):", "if clq.issubset(nbrs):"),
    ("new_c = nbrs | {v}", "new_c = nbrs"),
    ("if tau.issubset(cliques[i])", "if tau.issubset(cliques[i]) and False"),
    ("not ((cliques[a] & cliques[b]) & supp)", "not ((cliques[a] | cliques[b]) & supp)"),
    ("cycle_rank = len(out_edges) - len(out_nodes)", "cycle_rank = len(out_edges) - len(out_nodes) + 1"),
    ("require(cycle_rank == c_i - 1", "require(cycle_rank == c_i"),
    ("return -1 if (primes % 2) else 1", "return 1"),
    ("term *= l_cnt ** q", "term *= l_cnt"),
    ("acc += mu * term", "acc += term"),
    ("return acc // total", "return acc"),
    ("labels.append((frozenset(comb), sz - 1))", "labels.append((frozenset(comb), sz))"),
    ("ranks[wt] += dim * c_i", "ranks[wt] += dim * (c_i + 1)"),
    ("if wt % 2 == 1 and 2 * wt <= cap:", "if wt % 2 == 0 and 2 * wt <= cap:"),
    ("c4_edges = [(0, 1), (1, 2), (2, 3), (3, 0)]", "c4_edges = [(0, 1), (1, 2), (2, 3), (3, 0), (0, 2)]"),
    ("vanishes = (s <= w_b) or (s > m_size)", "vanishes = (s < w_b) and (s > m_size)"),
    ("p4_ranks == (0, 0, 3, 4, 6, 12, 22)", "p4_ranks == (0, 0, 3, 4, 6, 12, 21)"),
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
