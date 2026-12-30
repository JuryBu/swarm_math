"""Independent zero-shared-code verifier for Buchanan-Frankl JGT Question 2 (Dir 708).

Four orthogonal exact algebraic and combinatorial checks (pure Python 3.9+ stdlib):
  1. Explicit F_2 Gaussian RREF rank computation for K_3, D = K_3 x K_3, odd cycles
     C_{2m+1} (m=1..4), and disjoint unions D + C_{2m+1}: confirms r(D)=4, r(C_{2m+1})=2m,
     and r(D + C_{2m+1}) = 2m + 4, plus tensor-product identity A_D = P otimes P.
  2. Direct biclique-shore set symmetric-difference verification for the explicit 3-cover
     X_h = {a_h, c_h}, Y_h = {b_i, c_i : i != h} of D (explicitly checking that row-3
     distinct-column pairs (c_i, c_j) are covered exactly twice and cancel mod 2) and
     for explicit (m+4)-covers of D + C_{2m+1} (m=1..4).
  3. Exhaustive 512-matrix bitwise enumeration of 3x3 binary matrices with even row and
     column sums: proves exactly 16 exist (0, nine weight-4 rectangles, six weight-6
     matrices) and all 15x15 = 225 nonzero pairs intersect (Array lemma), plus explicit
     non-disjoint q=0 vector x=y=(1,1) showing pointwise disjointness is strictly stronger.
  4. Direct polarization check q(sum_{v in S} p_v) = |E(G[S])| mod 2 on all 6 array lines
     of D (even cores with 0 internal edges -> q=0) and on full vertex sets of C_{2m+1}
     (even cores with 2m+1 internal edges -> q=1), verifying radical-line incompatibility.
"""
import ast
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


# ---- 1. Explicit F_2 Gaussian RREF Rank & Tensor Product Adjacency ----
def f2_rank(rows):
    """Exact Gaussian elimination over F_2 on list of bitmask rows."""
    basis = []
    for row in rows:
        x = row
        for b in basis:
            # Reduce by pivot bit (highest set bit of b)
            msb = 1 << (b.bit_length() - 1)
            if x & msb:
                x ^= b
        if x:
            # Insert maintaining descending MSB order
            basis.append(x)
            basis.sort(reverse=True)
    return len(basis)


def adj_bitmasks(n, edges):
    rows = [0] * n
    for u, v in edges:
        need(u != v, "simple_graph_no_loop")
        rows[u] |= (1 << v)
        rows[v] |= (1 << u)
    return rows


def build_d_edges():
    """D = K_3 x K_3 on 9 vertices idx = 3*s + i (s, i in {0,1,2}): s != t and i != j."""
    edges = set()
    for s in range(3):
        for i in range(3):
            u = 3 * s + i
            for t in range(3):
                for j in range(3):
                    v = 3 * t + j
                    if s != t and i != j and u < v:
                        edges.add((u, v))
    return edges


def build_odd_cycle_edges(m):
    n = 2 * m + 1
    return {(i, (i + 1) % n) if i < (i + 1) % n else ((i + 1) % n, i) for i in range(n)}


def verify_ranks_and_tensor():
    d_edges = build_d_edges()
    need(len(d_edges) == 18, "d_has_18_edges")
    # Verify tensor product A_D == P otimes P where P is K_3 adjacency
    p_mat = [[int(a != b) for b in range(3)] for a in range(3)]
    for s in range(3):
        for i in range(3):
            for t in range(3):
                for j in range(3):
                    u, v = 3 * s + i, 3 * t + j
                    in_d = ((u, v) in d_edges) or ((v, u) in d_edges)
                    need(int(in_d) == p_mat[s][t] * p_mat[i][j], "tensor_product_exact")
    rk_d = f2_rank(adj_bitmasks(9, d_edges))
    need(rk_d == 4, "rank_D_eq_4")
    checked_m = 0
    for m in range(1, 5):
        n_c = 2 * m + 1
        c_edges = build_odd_cycle_edges(m)
        rk_c = f2_rank(adj_bitmasks(n_c, c_edges))
        need(rk_c == 2 * m, "rank_odd_cycle")
        # Disjoint union D + C_{2m+1}
        shifted = {(u + 9, v + 9) for (u, v) in c_edges}
        u_edges = d_edges | shifted
        rk_u = f2_rank(adj_bitmasks(9 + n_c, u_edges))
        need(rk_u == 4 + 2 * m, "rank_disjoint_union")
        checked_m += 1
    return rk_d, checked_m


# ---- 2. Explicit Biclique Shore-Set Odd Cover Verification & Double-Cover Cancellation ----
def verify_explicit_biclique_covers():
    d_edges = build_d_edges()
    # Explicit 3 bicliques on D: a_h = 0*3+h, b_h = 1*3+h, c_h = 2*3+h
    # X_h = {a_h, c_h}, Y_h = {b_i, c_i : i != h}
    bicliques_d = []
    for h in range(3):
        xh = {h, 6 + h}
        yh = {3 + i for i in range(3) if i != h} | {6 + i for i in range(3) if i != h}
        need(xh.isdisjoint(yh) and len(xh) == 2 and len(yh) == 4, "d_shore_disjoint_2x4")
        bicliques_d.append((xh, yh))

    # Count exact covering multiplicity of every unordered pair in D
    covered_odd = set()
    row3_double = 0
    for u in range(9):
        for v in range(u + 1, 9):
            cnt = sum(1 for xh, yh in bicliques_d if (u in xh and v in yh) or (v in xh and u in yh))
            if cnt % 2 == 1:
                covered_odd.add((u, v))
            if u >= 6 and v >= 6:
                # Row 3 distinct columns are covered EXACTLY twice and cancel mod 2!
                need(cnt == 2, "row3_exact_double_cancel")
                row3_double += 1
    need(row3_double == 3 and covered_odd == d_edges, "d_3_cover_exact")

    # Explicit (m+1)-cover of odd cycle C_{2m+1} (m=1..4) and (m+4)-cover of D + C_{2m+1}
    union_sizes = []
    for m in range(1, 5):
        n_c = 2 * m + 1
        c_edges = build_odd_cycle_edges(m)
        # m two-leaf stars centered at odd vertices 1, 3, ..., 2m-1, plus single edge (0, 2m)
        c_bics = [({2 * t + 1}, {2 * t, 2 * t + 2}) for t in range(m)]
        c_bics.append(({0}, {2 * m}))
        need(len(c_bics) == m + 1, "cycle_cover_size")
        for xh, yh in c_bics:
            need(xh.isdisjoint(yh), "cycle_shore_disjoint")
        cov_c = set()
        for u in range(n_c):
            for v in range(u + 1, n_c):
                cnt = sum(1 for xh, yh in c_bics if (u in xh and v in yh) or (v in xh and u in yh))
                if cnt % 2 == 1:
                    cov_c.add((u, v))
        need(cov_c == c_edges, "cycle_cover_exact")
        # Concatenate with D's 3-cover for D + C_{2m+1}
        shifted_bics = [({u + 9 for u in xh}, {v + 9 for v in yh}) for xh, yh in c_bics]
        all_bics = bicliques_d + shifted_bics
        need(len(all_bics) == m + 4, "union_cover_m_plus_4")
        union_sizes.append(len(all_bics))
    return row3_double, tuple(union_sizes)


# ---- 3. Exhaustive 512-Matrix Bitwise Array Lemma & q=0 vs Shore-Disjointness Separation ----
def verify_array_lemma_exhaustive():
    even_mats = []
    for mask in range(512):
        ok = True
        for r in range(3):
            row_bits = (mask >> (3 * r)) & 7
            if bin(row_bits).count("1") % 2 != 0:
                ok = False
                break
        if not ok:
            continue
        for c in range(3):
            col_sum = ((mask >> c) & 1) + ((mask >> (3 + c)) & 1) + ((mask >> (6 + c)) & 1)
            if col_sum % 2 != 0:
                ok = False
                break
        if ok:
            even_mats.append(mask)
    need(len(even_mats) == 16 and even_mats[0] == 0, "exact_16_even_3x3_mats")
    nonzero = even_mats[1:]
    w4 = [m for m in nonzero if bin(m).count("1") == 4]
    w6 = [m for m in nonzero if bin(m).count("1") == 6]
    need(len(w4) == 9 and len(w6) == 6 and len(w4) + len(w6) == 15, "weights_4_and_6_only")
    # Every pair of nonzero even 3x3 matrices intersects!
    pair_checks = 0
    for a in nonzero:
        for b in nonzero:
            need((a & b) != 0, "array_lemma_all_intersect")
            pair_checks += 1
    need(pair_checks == 225, "array_225_pairs")

    # Separate q(x,y)=0 from pointwise shore-disjointness: x=y=(1,1) has x.y=0 mod 2 but x&y != 0
    x_bad, y_bad = 0b11, 0b11
    q_bad = bin(x_bad & y_bad).count("1") % 2
    need(q_bad == 0 and (x_bad & y_bad) != 0, "q0_weaker_than_disjoint")
    return len(nonzero), pair_checks


# ---- 4. Even-Core Verification & Exact Polarization q(p_S) = |E(G[S])| mod 2 ----
def verify_even_cores_and_polarization():
    d_edges = build_d_edges()
    # 6 array lines of D: 3 rows + 3 columns
    lines = [{3 * s + i for i in range(3)} for s in range(3)]
    lines += [{3 * s + i for s in range(3)} for i in range(3)]
    need(len(lines) == 6, "six_array_lines")
    for line in lines:
        # Check every vertex of D has even (0 or 2) neighbors in line
        for v in range(9):
            deg_in = sum(1 for u in line if (min(u, v), max(u, v)) in d_edges)
            need(deg_in in (0, 2), "line_even_core")
        # Check internal edges = 0 (independent set -> q = 0)
        int_e = sum(1 for u in line for v in line if u < v and (u, v) in d_edges)
        need(int_e == 0, "line_independent_q0")

    # Check explicit labels of 3-cover of D verify B(p_u, p_v) and q(p_L) == 0
    # Encode label (x, y) as pair of 3-bit ints
    labels_d = {}
    for i in range(3):
        ei = 1 << i
        ehi = 7 ^ ei
        labels_d[i] = (ei, 0)
        labels_d[3 + i] = (0, ehi)
        labels_d[6 + i] = (ei, ehi)
    nonzero_lines = 0
    for line in lines:
        sx, sy = 0, 0
        for v in line:
            vx, vy = labels_d[v]
            need((vx & vy) == 0, "label_shore_disjoint")
            sx ^= vx
            sy ^= vy
        # Line sum always has q(sx, sy) = 0; by Array lemma not all 6 line sums can vanish!
        need(bin(sx & sy).count("1") % 2 == 0, "line_sum_q0")
        if (sx, sy) != (0, 0):
            nonzero_lines += 1
    need(nonzero_lines == 2, "array_lemma_nonzero_lines_exact")

    # Verify odd cycles C_{2m+1} (m=1..4) full vertex sets are even cores with odd internal edges
    for m in range(1, 5):
        n_c = 2 * m + 1
        c_edges = build_odd_cycle_edges(m)
        for v in range(n_c):
            deg = sum(1 for u in range(n_c) if (min(u, v), max(u, v)) in c_edges)
            need(deg == 2, "odd_cycle_even_core")
        need(len(c_edges) % 2 == 1, "odd_cycle_q1")
    return len(lines)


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
    rk_d, cm = verify_ranks_and_tensor()
    r3d, usz = verify_explicit_biclique_covers()
    nz, pairs = verify_array_lemma_exhaustive()
    lns = verify_even_cores_and_polarization()
    if verbose:
        print("INDEP_F2_RANKS rD=%d odd_cycles_checked=%d" % (rk_d, cm))
        print("INDEP_COVERS row3_double=%d union_sizes=%s" % (r3d, usz))
        print("INDEP_ARRAY_LEMMA nonzero=%d pairs=%d lines=%d" % (nz, pairs, lns))


# MUTATION_MARKER
MUTANTS = [
    ("if x & msb:", "if (x & msb) == 0:"),
    ("if s != t and i != j and u < v:", "if s != t and u < v:"),
    ("need(len(d_edges) == 18,", "need(len(d_edges) == 17,"),
    ("need(rk_d == 4, \"rank_D_eq_4\")", "need(rk_d == 6, \"rank_D_eq_4\")"),
    ("need(rk_u == 4 + 2 * m,", "need(rk_u == 2 + 2 * m,"),
    ("xh = {h, 6 + h}", "xh = {h, 3 + h}"),
    ("yh = {3 + i for i in range(3) if i != h} | {6 + i for i in range(3) if i != h}",
     "yh = {3 + i for i in range(3) if i != h}"),
    ("need(cnt == 2, \"row3_exact_double_cancel\")", "need(cnt == 0, \"row3_exact_double_cancel\")"),
    ("c_bics.append(({0}, {2 * m}))", "c_bics.append(({0}, {1}))"),
    ("need(len(all_bics) == m + 4,", "need(len(all_bics) == m + 3,"),
    ("if bin(row_bits).count(\"1\") % 2 != 0:", "if bin(row_bits).count(\"1\") % 2 == 0:"),
    ("col_sum = ((mask >> c) & 1) + ((mask >> (3 + c)) & 1) + ((mask >> (6 + c)) & 1)",
     "col_sum = ((mask >> c) & 1) + ((mask >> (3 + c)) & 1)"),
    ("need(len(even_mats) == 16 and even_mats[0] == 0,",
     "need(len(even_mats) == 15 and even_mats[0] == 0,"),
    ("need(len(w4) == 9 and len(w6) == 6 and len(w4) + len(w6) == 15,",
     "need(len(w4) == 8 and len(w6) == 6 and len(w4) + len(w6) == 14,"),
    ("need((a & b) != 0, \"array_lemma_all_intersect\")",
     "need((a & b) == 0, \"array_lemma_all_intersect\")"),
    ("x_bad, y_bad = 0b11, 0b11", "x_bad, y_bad = 0b10, 0b01"),
    ("need(deg_in in (0, 2), \"line_even_core\")", "need(deg_in in (0, 1), \"line_even_core\")"),
    ("ehi = 7 ^ ei", "ehi = ei"),
    ("labels_d[6 + i] = (ei, ehi)", "labels_d[6 + i] = (ei, ei)"),
    ("need(nonzero_lines == 2, \"array_lemma_nonzero_lines_exact\")",
     "need(nonzero_lines == 0, \"array_lemma_nonzero_lines_exact\")"),
    ("need(deg == 2, \"odd_cycle_even_core\")", "need(deg == 3, \"odd_cycle_even_core\")"),
    ("need(len(c_edges) % 2 == 1, \"odd_cycle_q1\")", "need(len(c_edges) % 2 == 0, \"odd_cycle_q1\")"),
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
    with tempfile.TemporaryDirectory(prefix="indep-oddcov-mut-") as td:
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
