"""Independent Union-Find and rational-weight verifier for Holder complex threshold normal forms."""
import ast
from fractions import Fraction
import itertools
import os
import subprocess
import sys
import tempfile
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")

SPEC = {
    "growth_v_before": 2,  # mut_01
    "growth_v_after": 6,  # mut_02
    "growth_e_before": 6,  # mut_03
    "growth_e_after": 10,  # mut_04
    "growth_steps": 1,  # mut_05
    "equal_wt_digons_v": 3,  # mut_06
    "equal_wt_digons_e": 4,  # mut_07
    "multi_comp_isolated_v": 7,  # mut_08
    "multi_comp_isolated_k": 3,  # mut_09
    "multi_comp_steps": 4,  # mut_10
    "multi_comp_beta_before": 5,  # mut_11
    "multi_comp_beta_heavy": 1,  # mut_12
    "multi_comp_beta_after": 4,  # mut_13
    "nonrev_n1_v": 1,  # mut_14
    "nonrev_n1_e": 0,  # mut_15
    "nonrev_n2_v": 2,  # mut_16
    "nonrev_n2_e": 2,  # mut_17
    "nonrev_distinct": 1,  # mut_18
    "chain_compat_pairs": 10,  # mut_19
    "heavy_bridge_steps": 3,  # mut_20
    "heavy_bridge_out_v": 1,  # mut_21
    "heavy_bridge_beta_after": 0,  # mut_22
}

MUTATION_DELTAS = (
    ("growth_v_before", "2", "3"),
    ("growth_v_after", "6", "5"),
    ("growth_e_before", "6", "7"),
    ("growth_e_after", "10", "9"),
    ("growth_steps", "1", "2"),
    ("equal_wt_digons_v", "3", "2"),
    ("equal_wt_digons_e", "4", "2"),
    ("multi_comp_isolated_v", "7", "6"),
    ("multi_comp_isolated_k", "3", "2"),
    ("multi_comp_steps", "4", "3"),
    ("multi_comp_beta_before", "5", "4"),
    ("multi_comp_beta_heavy", "1", "2"),
    ("multi_comp_beta_after", "4", "3"),
    ("nonrev_n1_v", "1", "2"),
    ("nonrev_n1_e", "0", "2"),
    ("nonrev_n2_v", "2", "1"),
    ("nonrev_n2_e", "2", "0"),
    ("nonrev_distinct", "1", "0"),
    ("chain_compat_pairs", "10", "9"),
    ("heavy_bridge_steps", "3", "2"),
    ("heavy_bridge_out_v", "1", "2"),
    ("heavy_bridge_beta_after", "0", "1"),
)


def fail_if(cond, code):
    if cond:
        raise ValueError(code)


# --- Independent Union-Find + explicit edge-occurrence multigraph representation ---


class DisjointSet:
    def __init__(self, items):
        self.parent = {x: x for x in items}

    def find(self, x):
        while self.parent[x] != x:
            self.parent[x] = self.parent[self.parent[x]]
            x = self.parent[x]
        return x

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            if ra > rb:
                ra, rb = rb, ra
            self.parent[rb] = ra
            return True
        return False

    def components(self):
        groups = {}
        for x in self.parent:
            groups.setdefault(self.find(x), []).append(x)
        return [sorted(g) for g in groups.values()]


def component_count(verts, edges):
    ds = DisjointSet(verts)
    for _, u, v, _ in edges:
        ds.union(u, v)
    return len(ds.components())


def is_bridge_uf(verts, edges, target_eid):
    # Independent bridge test by counting Union-Find components with/without target_eid.
    base_k = component_count(verts, edges)
    rem = [e for e in edges if e[0] != target_eid]
    return component_count(verts, rem) > base_k


def beta1(verts, edges):
    return len(edges) - len(verts) + component_count(verts, edges)


def normal_form_uf(verts, edges, thresh):
    br_ids = {e[0] for e in edges if is_bridge_uf(verts, edges, e[0])}
    d_ids = {e[0] for e in edges if (e[3] > thresh) or (e[0] in br_ids)}
    ds = DisjointSet(verts)
    for eid, u, v, _ in edges:
        if eid in d_ids:
            ds.union(u, v)
    comps = ds.components()
    rep = {v: ("B", min(c)) for c in comps for v in c}
    out_v = sorted(set(rep.values()))
    out_e = []
    next_eid = 0
    for eid, u, v, w in edges:
        if eid in d_ids:
            continue
        ru, rv = rep[u], rep[v]
        if ru != rv:
            a, b = (ru, rv) if ru < rv else (rv, ru)
            out_e.append((next_eid, a, b, w))
            next_eid += 1
        else:
            aux = ("S", eid)
            out_v.append(aux)
            a, b = (ru, aux) if ru < aux else (aux, ru)
            out_e.append((next_eid, a, b, w))
            next_eid += 1
            out_e.append((next_eid, a, b, w))
            next_eid += 1
    out_v = sorted(out_v)
    steps = len(verts) - len(comps)
    return out_v, out_e, steps


def canonical_iso(verts, edges):
    # Exact canonical weighted-multigraph fingerprint up to arbitrary vertex/edge relabeling.
    sigs = {}
    for v in verts:
        inc = tuple(sorted(w for _, a, b, w in edges if a == v or b == v))
        sigs.setdefault(inc, []).append(v)
    buckets = [sigs[k] for k in sorted(sigs.keys())]
    best = None
    for prod in itertools.product(*(itertools.permutations(b) for b in buckets)):
        order = [v for grp in prod for v in grp]
        pos = {v: i for i, v in enumerate(order)}
        ekey = tuple(sorted((min(pos[a], pos[b]), max(pos[a], pos[b]), w) for _, a, b, w in edges))
        if best is None or ekey < best:
            best = ekey
    return (len(verts), best)


def legal_bundles(verts, edges, thresh):
    # Group parallel edges between unordered vertex pairs; return all valid A or B target pairs.
    bundles = {}
    for e in edges:
        _, u, v, _ = e
        key = (u, v) if u < v else (v, u)
        bundles.setdefault(key, []).append(e)
    valid = []
    for pair in sorted(bundles.keys()):
        grp = bundles[pair]
        if any(e[3] > thresh for e in grp):
            valid.append((pair, "B"))
        elif len(grp) == 1 and is_bridge_uf(verts, edges, grp[0][0]):
            valid.append((pair, "A"))
    return valid


def apply_move(verts, edges, pair, kind, thresh, next_aux_id):
    u, v = pair
    merged = u
    new_v = [x for x in verts if x != v]
    new_e = []
    nxt_eid = 0
    aux_id = next_aux_id
    for _, a, b, w in edges:
        key = (a, b) if a < b else (b, a)
        if key == pair:
            if kind == "B" and w <= thresh:
                aux = ("A", aux_id)
                aux_id += 1
                new_v.append(aux)
                p1, p2 = (merged, aux) if merged < aux else (aux, merged)
                new_e.append((nxt_eid, p1, p2, w))
                nxt_eid += 1
                new_e.append((nxt_eid, p1, p2, w))
                nxt_eid += 1
        else:
            na = merged if a == v else a
            nb = merged if b == v else b
            fail_if(na == nb, "LOOP_CREATED")
            p1, p2 = (na, nb) if na < nb else (nb, na)
            new_e.append((nxt_eid, p1, p2, w))
            nxt_eid += 1
    return sorted(new_v), new_e, aux_id


def check_all_histories(verts, edges, thresh):
    nf_v, nf_e, exp_steps = normal_form_uf(verts, edges, thresh)
    nf_key = canonical_iso(nf_v, nf_e)
    # Check cycle rank identity beta1(N_b(G)) == beta1(G) - beta1((V, H))
    heavy_e = [e for e in edges if e[3] > thresh]
    fail_if(beta1(nf_v, nf_e) != beta1(verts, edges) - beta1(verts, heavy_e), "CYCLE_RANK_MISMATCH")
    # Exhaust all maximal sequences by DFS
    stack = [(verts, edges, 0, 0)]
    seen = set()
    terminals = 0
    while stack:
        cv, ce, depth, aux_id = stack.pop()
        ck = (canonical_iso(cv, ce), depth)
        if ck in seen:
            continue
        seen.add(ck)
        moves = legal_bundles(cv, ce, thresh)
        if not moves:
            fail_if(depth != exp_steps, "WRONG_STEP_COUNT")
            fail_if(canonical_iso(cv, ce) != nf_key, "TERMINAL_ISO_MISMATCH")
            terminals += 1
        else:
            for pair, kind in moves:
                nv, ne, naux = apply_move(cv, ce, pair, kind, thresh, aux_id)
                stack.append((nv, ne, depth + 1, naux))
    fail_if(terminals == 0, "NO_TERMINAL")
    return nf_v, nf_e, exp_steps, terminals


def make_graph(n, raw_edges):
    verts = [("V", i) for i in range(n)]
    edges = []
    for idx, (u, v, w) in enumerate(raw_edges):
        fail_if(u == v, "SELF_LOOP")
        a, b = (("V", u), ("V", v)) if u < v else (("V", v), ("V", u))
        edges.append((idx, a, b, w))
    return verts, edges


def verify_all():
    f1 = Fraction(1, 1)
    f32 = Fraction(3, 2)
    f2 = Fraction(2, 1)
    f52 = Fraction(5, 2)
    f3 = Fraction(3, 1)

    # 1. B-move vertex/edge growth: 2 verts, 1 heavy + 5 light -> 6 verts, 10 edges
    v1, e1 = make_graph(2, [(0, 1, f3)] + [(0, 1, f32)] * 5)
    nf_v1, nf_e1, st1, _ = check_all_histories(v1, e1, f2)
    fail_if(len(v1) != SPEC["growth_v_before"], "GROWTH_VB")
    fail_if(len(nf_v1) != SPEC["growth_v_after"], "GROWTH_VA")
    fail_if(len(e1) != SPEC["growth_e_before"], "GROWTH_EB")
    fail_if(len(nf_e1) != SPEC["growth_e_after"], "GROWTH_EA")
    fail_if(st1 != SPEC["growth_steps"], "GROWTH_ST")

    # 2. Equal-weight boundary companions (x = y = b = 2) yield two distinct digons
    v2, e2 = make_graph(2, [(0, 1, f52), (0, 1, f2), (0, 1, f2)])
    nf_v2, nf_e2, _, _ = check_all_histories(v2, e2, f2)
    fail_if(len(nf_v2) != SPEC["equal_wt_digons_v"], "EQ_DIG_V")
    fail_if(len(nf_e2) != SPEC["equal_wt_digons_e"], "EQ_DIG_E")

    # 3. Disconnected multigraph: isolated v6, heavy+light triangle, light bridge, and digon
    # H = {(0,1,3),(1,2,5/2),(0,2,3),(4,5,3)} has beta1=1; D adds bridge (2,3,1);
    # Components of (V,D): {0,1,2,3}, {4,5}, {6} (p=3, steps=4, s=4 -> out_v=7, beta1=5-1=4).
    v3, e3 = make_graph(
        7,
        [
            (0, 1, f3), (0, 1, f32), (0, 1, f1),
            (1, 2, f52),
            (0, 2, f3), (0, 2, f2),
            (2, 3, f1),
            (4, 5, f3), (4, 5, f2),
        ],
    )
    nf_v3, nf_e3, st3, _ = check_all_histories(v3, e3, f2)
    fail_if(len(nf_v3) != SPEC["multi_comp_isolated_v"], "MC_OUT_V")
    fail_if(component_count(nf_v3, nf_e3) != SPEC["multi_comp_isolated_k"], "MC_OUT_K")
    fail_if(st3 != SPEC["multi_comp_steps"], "MC_STEPS")
    fail_if(beta1(v3, e3) != SPEC["multi_comp_beta_before"], "MC_BETA_B")
    fail_if(beta1(v3, [e for e in e3 if e[3] > f2]) != SPEC["multi_comp_beta_heavy"], "MC_BETA_H")
    fail_if(beta1(nf_v3, nf_e3) != SPEC["multi_comp_beta_after"], "MC_BETA_A")

    # 4. Tree with mixed heavy and light bridges (4 verts -> 1 vert in 3 steps)
    v4, e4 = make_graph(4, [(0, 1, f3), (1, 2, f1), (2, 3, f52)])
    nf_v4, nf_e4, st4, _ = check_all_histories(v4, e4, f2)
    fail_if(st4 != SPEC["heavy_bridge_steps"], "HB_STEPS")
    fail_if(len(nf_v4) != SPEC["heavy_bridge_out_v"], "HB_OUT_V")
    fail_if(beta1(nf_v4, nf_e4) != SPEC["heavy_bridge_beta_after"], "HB_BETA_A")

    # 5. Decreasing-threshold compatibility N_c(N_b(G)) ~= N_c(G) over 10 pairs c <= b
    thresh_grid = (f1, f32, f2, f52)
    compat_pairs = 0
    for i, c in enumerate(thresh_grid):
        for b in thresh_grid[i:]:
            nb_v, nb_e, _ = normal_form_uf(v3, e3, b)
            two_v, two_e, _ = normal_form_uf(nb_v, nb_e, c)
            one_v, one_e, _ = normal_form_uf(v3, e3, c)
            fail_if(canonical_iso(two_v, two_e) != canonical_iso(one_v, one_e), "SCALE_COMPAT")
            compat_pairs += 1
    fail_if(compat_pairs != SPEC["chain_compat_pairs"], "SCALE_COUNT")

    # 6. Non-reversibility counterexample: two weight-2 parallel edges with c=1 < b=2
    vr, er = make_graph(2, [(0, 1, f2), (0, 1, f2)])
    n1_v, n1_e, _ = normal_form_uf(vr, er, f1)
    n2_of_n1_v, n2_of_n1_e, _ = normal_form_uf(n1_v, n1_e, f2)
    n2_v, n2_e, _ = normal_form_uf(vr, er, f2)
    fail_if(len(n2_of_n1_v) != SPEC["nonrev_n1_v"], "NR_V1")
    fail_if(len(n2_of_n1_e) != SPEC["nonrev_n1_e"], "NR_E1")
    fail_if(len(n2_v) != SPEC["nonrev_n2_v"], "NR_V2")
    fail_if(len(n2_e) != SPEC["nonrev_n2_e"], "NR_E2")
    distinct = int(canonical_iso(n2_of_n1_v, n2_of_n1_e) != canonical_iso(n2_v, n2_e))
    fail_if(distinct != SPEC["nonrev_distinct"], "NR_DISTINCT")

    return st1, st3, st4, compat_pairs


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
    st1, st3, st4, cp = verify_all()
    print("independent_ok: steps=(%d,%d,%d) compat_pairs=%d" % (st1, st3, st4, cp))


if __name__ == "__main__":
    try:
        main()
    except ValueError as err:
        print("REJECT", err)
        sys.exit(3)
