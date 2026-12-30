import ast
import itertools
import math
import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Fail(Exception):
    pass


def need(cond, tag):
    if not cond:
        raise Fail(tag)


def q_int(n, q):
    return (q ** n - 1) // (q - 1)


def q_binom(n, k, q):
    num = 1
    den = 1
    for i in range(k):
        num *= (q ** (n - i) - 1)
        den *= (q ** (i + 1) - 1)
    need(num % den == 0, "q_binom_exact")
    return num // den


# ---- Exact Fraction Linear Algebra (zero shared code) ----
def rref_frac(rows, ncols):
    mat = [[Fraction(x) for x in r] for r in rows]
    pivots = []
    r = 0
    for c in range(ncols):
        piv = None
        for i in range(r, len(mat)):
            if mat[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        mat[r], mat[piv] = mat[piv], mat[r]
        pv = mat[r][c]
        inv_pv = Fraction(1, 1) * (pv ** -1)
        mat[r] = [v * inv_pv for v in mat[r]]
        for i in range(len(mat)):
            if i != r and mat[i][c] != 0:
                fac = mat[i][c]
                mat[i] = [mat[i][j] - fac * mat[r][j] for j in range(ncols)]
        pivots.append(c)
        r += 1
        if r == len(mat):
            break
    return mat, pivots


def nullspace_frac(rows, ncols):
    mat, pivots = rref_frac(rows, ncols)
    pset = set(pivots)
    free = [c for c in range(ncols) if c not in pset]
    basis = []
    for fc in free:
        vec = [Fraction(0)] * ncols
        vec[fc] = Fraction(1)
        for idx, pc in enumerate(pivots):
            vec[pc] = -mat[idx][fc]
        basis.append(vec)
    return basis


def col_rank_and_rows(col_basis):
    if not col_basis:
        return 0, 0
    n = len(col_basis[0])
    # Transpose to row-basis and rref to extract canonical independent columns
    mat, pivots = rref_frac(col_basis, n)
    rk = len(pivots)
    # Build matrix of shape n x rk
    cols = [mat[i] for i in range(rk)]
    distinct = set()
    for v in range(n):
        row = tuple(cols[j][v] for j in range(rk))
        if any(x != 0 for x in row):
            distinct.add(row)
    return rk, len(distinct)


# ---- 1. Exact Parametric Verification of Theorem 1 & 2 Gram Bounds ----
def verify_parametric_gram_obstructions():
    # Balanced Grassmann J_q(2D, D) for prime powers q and D >= 2
    grass_cnt = 0
    for q in (2, 3, 4, 5, 7):
        for d in range(2, 6):
            qd = q_int(d, q)
            k = q * qd * qd
            theta_d = -qd
            u = Fraction(theta_d, k)
            # Clique size L = [D+1]_q = 1 + q[D]_q = 1 - 1/u
            clq = q_int(d + 1, q)
            need(clq == 1 + q * qd, "grass_clique_id")
            need(Fraction(clq) == Fraction(1) - (u ** -1), "grass_delsarte_bound")
            # Intersection size q+1 => s = q
            s = q
            need(0 < s < clq - 1, "grass_s_range")
            gram_det = Fraction(s) * (Fraction(1) - u) * (Fraction(1) + Fraction(s) * u)
            need(gram_det > 0, "grass_gram_pos")
            # Check M^t has nontrivial kernel: [2D choose D]_q > [2D choose D-1]_q
            need(q_binom(2 * d, d, q) > q_binom(2 * d, d - 1, q), "grass_mt_kernel")
            # Check eigenvalue strict monotonicity theta_j = q^{j+1}[D-j]_q^2 - [j]_q
            eigs = [((q ** (j + 1)) * (q_int(d - j, q) ** 2) - q_int(j, q)) for j in range(d + 1)]
            need(eigs[0] == k and eigs[-1] == theta_d, "grass_eigs_endpoints")
            for j in range(d):
                need(eigs[j] > eigs[j + 1], "grass_eigs_decreasing")
            grass_cnt += 1

    # Balanced Johnson J(2D, D) and Halved Even Cubes 1/2 Q_{2D} for D >= 2
    for d in range(2, 8):
        # Johnson: k = D^2, theta_D = -D, L = D+1, s = 1
        u_j = Fraction(-d, d * d)
        need(Fraction(d + 1) == Fraction(1) - (u_j ** -1), "johnson_delsarte")
        det_j = Fraction(1) * (Fraction(1) - u_j) * (Fraction(1) + u_j)
        need(det_j > 0, "johnson_gram_pos")
        # Halved cube n=2D: k = n(n-1)/2, theta_D = -n/2, L = n, s = 1
        n = 2 * d
        k_h = (n * (n - 1)) // 2
        u_h = Fraction(-d, k_h)
        need(Fraction(n) == Fraction(1) - (u_h ** -1), "halved_delsarte")
        det_h = Fraction(1) * (Fraction(1) - u_h) * (Fraction(1) + u_h)
        need(det_h > 0, "halved_gram_pos")
        # Folded cube D >= 3: binom(2D, D-1) > 2D
        if d >= 3:
            need(math.comb(2 * d, d - 1) > 2 * d, "folded_penultimate_excess")
    return grass_cnt


# ---- 2. Direct Exact Matrix Verification of Cocktail Party K_{2,...,2} ----
def verify_cocktail_party():
    for r in (3, 4, 5):
        n = 2 * r
        # Vertices 0..n-1 with mate of i being i^1
        e0 = [[Fraction(1, n) for _ in range(n)] for _ in range(n)]
        e1 = [[Fraction(0) for _ in range(n)] for _ in range(n)]
        e2 = [[Fraction(0) for _ in range(n)] for _ in range(n)]
        for i in range(n):
            e1[i][i] = Fraction(1, 2)
            e1[i][i ^ 1] = Fraction(-1, 2)
            for j in range(n):
                s_ij = Fraction(1, 2) if (i == j or j == (i ^ 1)) else Fraction(0)
                e2[i][j] = s_ij - Fraction(1, n)
        # Verify E1 orthogonal to E0 (row sum 0), E1 o E1 == (E0 + E2)/2, and E1 o E2 == (1/2 - 1/n) E1
        for i in range(n):
            need(sum(e1[i]) == 0, "cp_e1_orth_e0")
            for j in range(n):
                need(e1[i][j] * e1[i][j] == Fraction(1, 2) * (e0[i][j] + e2[i][j]), "cp_krein_11")
                need(e1[i][j] * e2[i][j] == (Fraction(1, 2) - Fraction(1, n)) * e1[i][j], "cp_krein_12")
        # Compute nucleus N(0) = N0 + N1 + N2 directly from definition:
        # N0 = span(e_0), N2 = span(1), N1 = {v supported on B_1(0) : E2 v = 0}
        b1 = [v for v in range(n) if v != 1]  # 0 and its 2r-2 neighbors (all except mate 1)
        # E2 restricted to columns in b1
        sub_e2 = [[e2[row][col] for col in b1] for row in range(n)]
        ns_b1 = nullspace_frac(sub_e2, len(b1))
        cols = []
        # e_0
        e_base = [Fraction(1 if i == 0 else 0) for i in range(n)]
        cols.append(e_base)
        # all-ones
        cols.append([Fraction(1)] * n)
        # embed N1 vectors
        for vec in ns_b1:
            full = [Fraction(0)] * n
            for idx, v in enumerate(b1):
                full[v] = vec[idx]
            cols.append(full)
        rk, nrows = col_rank_and_rows(cols)
        need(rk == r + 2 and nrows == n, "cp_nucleus_r_%d" % r)
        if r == 3:
            need(rk == 5 and nrows == 6, "octahedron_5_6")


# ---- 3. Independent Construction & Exact Nucleus Check of J_2(4, 2) (35 vertices) ----
def gf2_rref_tuple(v1, v2):
    # Canonical basis of 2-subspace of F_2^4 as sorted pair of reduced nonzero 4-bit ints
    a, b = v1, v2
    if a < b:
        a, b = b, a
    # highest bit of a
    ha = a.bit_length() - 1
    if (b >> ha) & 1:
        b ^= a
    need(b != 0, "gf2_indep")
    hb = b.bit_length() - 1
    if (a >> hb) & 1:
        a ^= b
    return (a, b)


def verify_balanced_grassmann_j2_4_2():
    # Enumerate all 35 2-subspaces of F_2^4
    subspaces = set()
    for a in range(1, 16):
        for b in range(a + 1, 16):
            subspaces.add(gf2_rref_tuple(a, b))
    verts = sorted(subspaces)
    need(len(verts) == 35, "j2_4_2_count")
    # Map each subspace to its 3 nonzero vectors (lines = 1-subspaces)
    lines_of = [frozenset((a, b, a ^ b)) for (a, b) in verts]
    # Adjacency: intersection is a 1-subspace (exactly 1 common nonzero vector)
    n = 35
    adj = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            if i != j and len(lines_of[i] & lines_of[j]) == 1:
                adj[i][j] = 1
    # Verify valency k = 2 * 3^2 = 18 and incidence identity M M^t = 3 I + A
    for i in range(n):
        need(sum(adj[i]) == 18, "j2_4_2_valency")
    # M is 35 x 15 (vertices vs 15 nonzero vectors of F_2^4)
    for i in range(n):
        for j in range(n):
            mmt = len(lines_of[i] & lines_of[j])
            exp = 3 if i == j else adj[i][j]
            need(mmt == exp, "j2_4_2_mmt")
    # Eigenvalues of J_2(4,2): theta_0 = 18, theta_1 = 3, theta_2 = -3
    # Last idempotent E2 = (A - 18 I)(A - 3 I) / ((-3 - 18)(-3 - 3)) = (A^2 - 21 A + 54 I) / 126
    a2 = [[sum(adj[i][k] * adj[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
    e2 = [[Fraction(a2[i][j] - 21 * adj[i][j] + (54 if i == j else 0), 126) for j in range(n)]
          for i in range(n)]
    # Verify trace(E2) = 20 (multiplicity of -3 in J_2(4,2) is 35 - 1 - 14 = 20)
    tr_e2 = sum(e2[i][i] for i in range(n))
    need(tr_e2 == Fraction(20), "j2_4_2_m2_20")
    # Verify two 7-cliques through vertex 0 intersecting in 3 vertices give Gram det 14/9
    v0_lines = sorted(lines_of[0])
    u_line = v0_lines[0]
    c_clique = [i for i in range(n) if u_line in lines_of[i]]
    # Pick a 3-subspace H containing vertex 0: nonzero vectors orthogonal to a dual functional
    h_vecs = None
    for mask in range(1, 16):
        if all(bin(v & mask).count("1") % 2 == 0 for v in lines_of[0]):
            h_vecs = frozenset(v for v in range(1, 16) if bin(v & mask).count("1") % 2 == 0)
            break
    need(h_vecs is not None and len(h_vecs) == 7, "j2_4_2_hyperplane")
    c_prime = [i for i in range(n) if lines_of[i].issubset(h_vecs)]
    need(len(c_clique) == 7 and len(c_prime) == 7, "j2_4_2_cliques_7")
    inter = sorted(set(c_clique) & set(c_prime))
    need(len(inter) == 3 and 0 in inter, "j2_4_2_inter_3")
    # Check E2 annihilates both clique indicators
    for clq in (c_clique, c_prime):
        for r in range(n):
            need(sum(e2[r][j] for j in clq) == 0, "j2_4_2_clique_ann")
    # Check exact normalized Gram det of E2 e_0 and E2 1_F equals 14/9
    f_set = [v for v in inter if v != 0]
    c_diag = e2[0][0]
    g00 = e2[0][0] * (c_diag ** -1)
    g01 = sum(e2[0][j] for j in f_set) * (c_diag ** -1)
    g11 = sum(e2[i][j] for i in f_set for j in f_set) * (c_diag ** -1)
    need(g00 * g11 - g01 * g01 == Fraction(14, 9), "j2_4_2_gram_14_9")
    # Compute full nucleus N(0): N0 + N1 + N2 -> dim 7, distinct rows 11
    b1 = [0] + [j for j in range(n) if adj[0][j] == 1]
    sub_e2 = [[e2[r][c] for c in b1] for r in range(n)]
    ns = nullspace_frac(sub_e2, len(b1))
    cols = [[Fraction(1 if i == 0 else 0) for i in range(n)], [Fraction(1)] * n]
    for vec in ns:
        full = [Fraction(0)] * n
        for idx, v in enumerate(b1):
            full[v] = vec[idx]
        cols.append(full)
    rk, nrows = col_rank_and_rows(cols)
    need(rk == 7 and nrows == 11, "j2_4_2_nucleus_7_11")


# ---- 4. Independent Verification of Folded 6-Cube (D=3), Folded 4-Cube (D=2), & KG(7,2) ----
def verify_folded_and_kneser():
    # Folded 6-cube: 32 vertices represented by masks 0..31 (canonical rep with bit 5 == 0)
    n6 = 32
    adj6 = [[0] * n6 for _ in range(n6)]
    for x in range(n6):
        for bit in range(6):
            y = x ^ (1 << bit)
            if y >= 32:
                y ^= 63
            adj6[x][y] = 1
    # Check bipartite via parity of popcount (well-defined because 6 is even!)
    for x in range(n6):
        px = bin(x).count("1") % 2
        need(sum(adj6[x]) == 6, "f6_reg6")
        for y in range(n6):
            if adj6[x][y]:
                need(bin(y).count("1") % 2 != px, "f6_bipartite")
    # Penultimate shell (distance 2 from 0): pairs {S, [6]\S} with |S|=2 (popcount 2 or 4 in bit5=0 reps)
    shell2 = [x for x in range(n6) if bin(x).count("1") in (2, 4)]
    need(len(shell2) == 15, "f6_shell2_15")
    # Neighbor point masses e_{1<<i} (i=0..4) and e_{31} (flipping bit 5 gives 63^32=31)
    nbrs = [1 << b for b in range(5)] + [31]
    need(all(adj6[0][nb] == 1 for nb in nbrs), "f6_nbrs")
    # Entry of A^{D-2} e_nb = A e_nb at y in shell2 is adj6[y][nb]; check all 15 rows distinct!
    sig_rows = set()
    for y in shell2:
        row = tuple(adj6[y][nb] for nb in nbrs)
        sig_rows.add(row)
    need(len(sig_rows) == 15 and 15 > 6, "f6_15_rows_gt_6")

    # Folded 4-cube = K_{4,4}: 8 vertices, unique Q-order (4, 0, -4), nucleus dim 6 == 6 rows
    n4 = 8
    adj4 = [[0] * n4 for _ in range(n4)]
    for x in range(n4):
        for bit in range(4):
            y = x ^ (1 << bit)
            if y >= 8:
                y ^= 15
            adj4[x][y] = 1
    # Check it is K_{4,4}
    even4 = [x for x in range(n4) if bin(x).count("1") % 2 == 0]
    odd4 = [x for x in range(n4) if bin(x).count("1") % 2 == 1]
    need(len(even4) == 4 and len(odd4) == 4, "f4_parts")
    for x in even4:
        for y in range(n4):
            need(adj4[x][y] == (1 if y in odd4 else 0), "f4_is_k44")
    # Parity projector E2: E2[x][y] = (1/8) * (-1)^{par(x)+par(y)}
    e2_4 = [[Fraction(1 if (bin(x).count("1") + bin(y).count("1")) % 2 == 0 else -1, 8)
             for y in range(n4)] for x in range(n4)]
    b1_4 = [0] + odd4
    ns4 = nullspace_frac([[e2_4[r][c] for c in b1_4] for r in range(n4)], len(b1_4))
    cols4 = [[Fraction(1 if i == 0 else 0) for i in range(n4)], [Fraction(1)] * n4]
    for vec in ns4:
        full = [Fraction(0)] * n4
        for idx, v in enumerate(b1_4):
            full[v] = vec[idx]
        cols4.append(full)
    rk4, rows4 = col_rank_and_rows(cols4)
    need(rk4 == 6 and rows4 == 6, "f4_k44_partition_6_6")

    # Kneser KG(7, 2): 21 vertices, eigenvalues (10, 1, -4), nucleus dim 8 < 12 distinct rows
    kverts = list(itertools.combinations(range(7), 2))
    nk = len(kverts)
    need(nk == 21, "kg72_21")
    adjk = [[1 if not (set(kverts[i]) & set(kverts[j])) else 0 for j in range(nk)] for i in range(nk)]
    # E2 for eigenvalue -4: (A - 10 I)(A - I) / ((-4 - 10)(-4 - 1)) = (A^2 - 11 A + 10 I) / 70
    ak2 = [[sum(adjk[i][m] * adjk[m][j] for m in range(nk)) for j in range(nk)] for i in range(nk)]
    e2k = [[Fraction(ak2[i][j] - 11 * adjk[i][j] + (10 if i == j else 0), 70) for j in range(nk)]
           for i in range(nk)]
    need(sum(e2k[i][i] for i in range(nk)) == Fraction(6), "kg72_m2_6")
    b1k = [0] + [j for j in range(nk) if adjk[0][j] == 1]
    nsk = nullspace_frac([[e2k[r][c] for c in b1k] for r in range(nk)], len(b1k))
    colsk = [[Fraction(1 if i == 0 else 0) for i in range(nk)], [Fraction(1)] * nk]
    for vec in nsk:
        full = [Fraction(0)] * nk
        for idx, v in enumerate(b1k):
            full[v] = vec[idx]
        colsk.append(full)
    rkk, rowsk = col_rank_and_rows(colsk)
    need(rkk == 8 and rowsk == 12, "kg72_nucleus_8_12")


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
    g_cnt = verify_parametric_gram_obstructions()
    verify_cocktail_party()
    verify_balanced_grassmann_j2_4_2()
    verify_folded_and_kneser()
    if verbose:
        print("INDEP_PARAMETRIC grassmann_pairs=%d johnson_halved_folded=PASS" % g_cnt)
        print("INDEP_COCKTAIL r=3..5 octahedron=5/6 PASS")
        print("INDEP_J2_4_2 mmt=PASS cliques=7,7 inter=3 gram=14/9 nucleus=7/11 PASS")
        print("INDEP_FOLDED_KNESER f6_rows=15>6 f4_k44=6/6 kg72=8/12 PASS")


# MUTATION_MARKER
MUTANTS = [
    ("need(clq == 1 + q * qd, \"grass_clique_id\")",
     "need(clq == 2 + q * qd, \"grass_clique_id\")"),
    ("need(Fraction(clq) == Fraction(1) - (u ** -1), \"grass_delsarte_bound\")",
     "need(Fraction(clq) == Fraction(2) - (u ** -1), \"grass_delsarte_bound\")"),
    ("gram_det = Fraction(s) * (Fraction(1) - u) * (Fraction(1) + Fraction(s) * u)",
     "gram_det = Fraction(s) * (Fraction(1) + u) * (Fraction(1) + Fraction(s) * u) - Fraction(100)"),
    ("need(q_binom(2 * d, d, q) > q_binom(2 * d, d - 1, q), \"grass_mt_kernel\")",
     "need(q_binom(2 * d, d, q) < q_binom(2 * d, d - 1, q), \"grass_mt_kernel\")"),
    ("need(eigs[0] == k and eigs[-1] == theta_d, \"grass_eigs_endpoints\")",
     "need(eigs[0] == k and eigs[-1] == theta_d + 1, \"grass_eigs_endpoints\")"),
    ("need(Fraction(d + 1) == Fraction(1) - (u_j ** -1), \"johnson_delsarte\")",
     "need(Fraction(d + 2) == Fraction(1) - (u_j ** -1), \"johnson_delsarte\")"),
    ("need(Fraction(n) == Fraction(1) - (u_h ** -1), \"halved_delsarte\")",
     "need(Fraction(n + 1) == Fraction(1) - (u_h ** -1), \"halved_delsarte\")"),
    ("need(math.comb(2 * d, d - 1) > 2 * d, \"folded_penultimate_excess\")",
     "need(math.comb(2 * d, d - 1) < 2 * d, \"folded_penultimate_excess\")"),
    ("e1[i][i ^ 1] = Fraction(-1, 2)", "e1[i][i ^ 1] = Fraction(1, 2)"),
    ("need(rk == r + 2 and nrows == n, \"cp_nucleus_r_%d\" % r)",
     "need(rk == r + 3 and nrows == n, \"cp_nucleus_r_%d\" % r)"),
    ("need(len(verts) == 35, \"j2_4_2_count\")", "need(len(verts) == 36, \"j2_4_2_count\")"),
    ("need(sum(adj[i]) == 18, \"j2_4_2_valency\")", "need(sum(adj[i]) == 16, \"j2_4_2_valency\")"),
    ("exp = 3 if i == j else adj[i][j]", "exp = 4 if i == j else adj[i][j]"),
    ("need(tr_e2 == Fraction(20), \"j2_4_2_m2_20\")", "need(tr_e2 == Fraction(21), \"j2_4_2_m2_20\")"),
    ("need(len(c_clique) == 7 and len(c_prime) == 7, \"j2_4_2_cliques_7\")",
     "need(len(c_clique) == 6 and len(c_prime) == 7, \"j2_4_2_cliques_7\")"),
    ("need(g00 * g11 - g01 * g01 == Fraction(14, 9), \"j2_4_2_gram_14_9\")",
     "need(g00 * g11 - g01 * g01 == Fraction(13, 9), \"j2_4_2_gram_14_9\")"),
    ("need(rk == 7 and nrows == 11, \"j2_4_2_nucleus_7_11\")",
     "need(rk == 7 and nrows == 10, \"j2_4_2_nucleus_7_11\")"),
    ("need(len(shell2) == 15, \"f6_shell2_15\")", "need(len(shell2) == 14, \"f6_shell2_15\")"),
    ("need(len(sig_rows) == 15 and 15 > 6, \"f6_15_rows_gt_6\")",
     "need(len(sig_rows) == 14 and 15 > 6, \"f6_15_rows_gt_6\")"),
    ("need(rk4 == 6 and rows4 == 6, \"f4_k44_partition_6_6\")",
     "need(rk4 == 5 and rows4 == 6, \"f4_k44_partition_6_6\")"),
    ("need(sum(e2k[i][i] for i in range(nk)) == Fraction(6), \"kg72_m2_6\")",
     "need(sum(e2k[i][i] for i in range(nk)) == Fraction(7), \"kg72_m2_6\")"),
    ("need(rkk == 8 and rowsk == 12, \"kg72_nucleus_8_12\")",
     "need(rkk == 8 and rowsk == 11, \"kg72_nucleus_8_12\")"),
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
    with tempfile.TemporaryDirectory(prefix="indep-nuc-mut-") as td:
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
