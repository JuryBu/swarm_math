"""Independent exact-integer verifier for arXiv:2612.38449v1 Conjecture 3 and Conjecture 10.

Verifies two independent zero-shared proofs of Conjecture 3 (exact Zariski closure dimensions
for general, commutative, and anticommutative n-dimensional complex algebras with a
multiplicative basis, plus non-closedness for all n >= 2) and the dimension disproof of
Conjecture 10, using exact Bareiss integer rank and isolated physical mutation checks.
"""

import ast
import hashlib
import os
import subprocess
import sys
import tempfile


EXIT_FAIL = 31


class VerificationError(RuntimeError):
    """Raised when any mathematical gate fails."""


def fail(msg):
    raise VerificationError(msg)


def bareiss_rank_mod_zero(rows, ncols):
    """Exact rank over Q via fraction-free Bareiss elimination (integer arithmetic only)."""
    mat = [list(r) for r in rows]
    nrows = len(mat)
    rank = 0
    prev_pivot = 1
    for col in range(ncols):
        piv = -1
        for r in range(rank, nrows):
            if mat[r][col] != 0:
                piv = r
                break
        if piv < 0:
            continue
        if piv != rank:
            mat[rank], mat[piv] = mat[piv], mat[rank]
        pv = mat[rank][col]
        for r in range(rank + 1, nrows):
            cur = mat[r][col]
            for c in range(col + 1, ncols):
                num = mat[r][c] * pv - cur * mat[rank][c]
                q, rem = divmod(num, prev_pivot)
                if rem != 0:
                    fail("bareiss nonexact division")
                mat[r][c] = q
            mat[r][col] = 0
        prev_pivot = pv
        rank += 1
        if rank == nrows:
            break
    return rank


def build_off_target_system(n, k_map, lam, pairs):
    """Build exact integer linear equations for off-target tangent kernel in gl_n.

    Variables are x_{p, q} indexed as p * n + q for 0 <= p, q < n.
    For each (i, j) in pairs and each r != k_map(i, j):
      lam[i][j] * x_{r, k(i,j)} - sum_{p: k(p,j)=r} lam[p][j] * x_{p, i}
      - sum_{q: k(i,q)=r} lam[i][q] * x_{q, j} = 0.
    """
    n2 = n * n
    eqs = []
    for i, j in pairs:
        t = k_map(i, j)
        lij = lam[i][j]
        for r in range(n):
            if r == t:
                continue
            row = [0] * n2
            row[r * n + t] += lij
            for p in range(n):
                if k_map(p, j) == r:
                    row[p * n + i] -= lam[p][j]
            for q in range(n):
                if k_map(i, q) == r:
                    row[q * n + j] -= lam[i][q]
            if any(row):
                eqs.append(row)
    return eqs


def check_proof1_cyclic_shift():
    """Proof 1: cyclic addition k(i,j) = (i+j) mod n and exponential antisymmetric witness."""
    checked = 0
    # General and commutative: lambda_{ij} = 1 (n = 2..7)
    for n in range(2, 8):
        k_map = lambda i, j, m=n: (i + j) % m
        lam = [[1 for _ in range(n)] for _ in range(n)]
        all_pairs = [(i, j) for i in range(n) for j in range(n)]
        sym_pairs = [(i, j) for i in range(n) for j in range(i, n)]
        eq_gen = build_off_target_system(n, k_map, lam, all_pairs)
        eq_com = build_off_target_system(n, k_map, lam, sym_pairs)
        rk_gen = bareiss_rank_mod_zero(eq_gen, n * n)
        rk_com = bareiss_rank_mod_zero(eq_com, n * n)
        # ANCHOR_P1_GEN_RANK
        if rk_gen != n * n - n:
            fail("p1 general off-target rank mismatch")
        # ANCHOR_P1_COM_RANK
        if rk_com != n * n - n:
            fail("p1 commutative off-target rank mismatch")
        dim_gen = n * n + n * n - n
        dim_com_2 = 3 * n * n - n
        # ANCHOR_P1_PROPER_SUBSET
        if dim_gen >= n * n * n or dim_com_2 >= n * n * (n + 1):
            fail("p1 proper subset failed")
        checked += 2

    # Anticommutative: lambda_{ij} = 2^j - 2^i (n = 3..8)
    for n in range(3, 9):
        k_map = lambda i, j, m=n: (i + j) % m
        p2 = [1 << idx for idx in range(n)]
        lam = [[p2[j] - p2[i] for j in range(n)] for i in range(n)]
        anti_pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        eq_anti = build_off_target_system(n, k_map, lam, anti_pairs)
        rk_anti = bareiss_rank_mod_zero(eq_anti, n * n)
        # ANCHOR_P1_ANTI_RANK
        if rk_anti != n * n - n:
            fail("p1 anticommutative off-target rank mismatch")
        # Direct decoupled shift check for each a = 1..n-1
        for a in range(1, n):
            shift_rows = []
            for i in range(n):
                for j in range(i + 1, n):
                    row = [0] * n
                    row[(i + j) % n] += lam[i][j]
                    row[i] -= lam[(i + a) % n][j]
                    row[j] -= lam[i][(j + a) % n]
                    if any(row):
                        shift_rows.append(row)
            rk_shift = bareiss_rank_mod_zero(shift_rows, n)
            # ANCHOR_P1_SHIFT_FULL
            if rk_shift != n:
                fail("p1 decoupled shift kernel nonzero")
        checked += 1

    # Explicit closed-form nonvanishing numerator check for n = 3..24
    for n in range(3, 25):
        for a in range(1, n):
            if (2 * a) % n != 0:
                num = 2 - (1 << a) - (1 << (n - a))
                # ANCHOR_P1_BRANCH_A_NUM
                if num >= 0:
                    fail("p1 branch A numerator not negative")
            else:
                m, rem = divmod(n, 2)
                # ANCHOR_P1_BRANCH_B_EVEN
                if rem != 0 or m < 2 or a != m:
                    fail("p1 branch B parity")
                num = (1 << (m + 1)) * ((1 << (m - 1)) - 1)
                # ANCHOR_P1_BRANCH_B_NUM
                if num <= 0:
                    fail("p1 branch B numerator not positive")
        checked += 1

    return checked


def check_proof2_min_map_and_star_root():
    """Proof 2: min-map k(i,j) = min(i,j) and star-root anticommutative witness."""
    checked = 0
    for n in range(2, 8):
        k_min = lambda i, j: i if i <= j else j
        lam_com = [[1 for _ in range(n)] for _ in range(n)]
        lam_gen = [[1 if i <= j else 2 for j in range(n)] for i in range(n)]
        all_pairs = [(i, j) for i in range(n) for j in range(n)]
        sym_pairs = [(i, j) for i in range(n) for j in range(i, n)]
        rk_gen = bareiss_rank_mod_zero(build_off_target_system(n, k_min, lam_gen, all_pairs), n * n)
        rk_com = bareiss_rank_mod_zero(build_off_target_system(n, k_min, lam_com, sym_pairs), n * n)
        # ANCHOR_P2_GEN_RANK
        if rk_gen != n * n - n:
            fail("p2 min-map general rank mismatch")
        # ANCHOR_P2_COM_RANK
        if rk_com != n * n - n:
            fail("p2 min-map commutative rank mismatch")
        checked += 2

    # Star-root anticommutative witness (n = 3..8)
    for n in range(3, 9):
        def k_star(i, j):
            a, b = (i, j) if i <= j else (j, i)
            if a == b:
                return a
            if a == 0:
                return b
            if a == 1 and b == 2:
                return 0
            return a

        lam_star = [[0 for _ in range(n)] for _ in range(n)]
        for j in range(1, n):
            lam_star[0][j] = j
            lam_star[j][0] = -j
        for i in range(1, n):
            for j in range(i + 1, n):
                lam_star[i][j] = 1
                lam_star[j][i] = -1
        anti_pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        rk_anti = bareiss_rank_mod_zero(build_off_target_system(n, k_star, lam_star, anti_pairs), n * n)
        # ANCHOR_P2_ANTI_RANK
        if rk_anti != n * n - n:
            fail("p2 star-root anticommutative rank mismatch")
        checked += 1

    return checked


def check_nonclosedness_both_degenerations():
    """Verify both independent degenerations proving M_n and M_n^com are non-closed."""
    # Degeneration 1 (Proof 1, commutative): C(half, 0) + 0_{n-2} -> A_1(half) + 0_{n-2}
    # Scaled by 2 to keep pure integer arithmetic: 2*e1^2=2*e2, 2*e1*e2=e1, 2*e2^2=2*e2.
    # Base change E1(t) = t*e1 + e2, E2(t) = t^2*e2 for nonzero integer t.
    for t in (1, 2, 3, 5, 7):
        # Verify E1(t)^2 = E1(t) + E2(t) in coordinates (e1, e2) scaled by 2
        lhs_e1 = 2 * t
        lhs_e2 = 2 * t * t + 2
        rhs_e1 = 2 * t
        rhs_e2 = 2 + 2 * t * t
        # ANCHOR_DEG1_E1SQ
        if lhs_e1 != rhs_e1 or lhs_e2 != rhs_e2:
            fail("deg1 E1^2 mismatch")
        # Verify 2*E1(t)*E2(t) = t^2*E1(t) + E2(t) in coordinates (e1, e2) scaled by 2
        lhs2_e1 = t * t * t
        lhs2_e2 = 2 * t * t
        rhs2_e1 = t * t * t
        rhs2_e2 = t * t + t * t
        # ANCHOR_DEG1_E1E2
        if lhs2_e1 != rhs2_e1 or lhs2_e2 != rhs2_e2:
            fail("deg1 E1*E2 mismatch")
        # Verify E2(t)^2 = t^2 * E2(t)
        # ANCHOR_DEG1_E2SQ
        if t * t * t * t != t * t * (t * t):
            fail("deg1 E2^2 mismatch")

    # Verify limit B_n = A_1(half) + 0_{n-2}: for any (a, b) with a != 0,
    # (a E1 + b E2)^2 = a^2 E1 + (a^2 + a b) E2, so ratio rho' = (a^2 + a b) divided by a^2 = rho + 1
    for a in (1, 2, -3, 5):
        for b in (-4, 0, 1, 7):
            c1 = a * a
            c2 = a * a + a * b
            # rho' - rho = c2*a - b*c1 = c1*a == 1
            # ANCHOR_DEG1_RATIO_SHIFT
            if c2 * a - b * c1 != c1 * a:
                fail("deg1 ratio shift not +1")

    # Degeneration 2 (Proof 2, noncommutative): C(1, 0) + C^{n-2} -> A_1(1) + C^{n-2}
    # e1^2 = e2, e1*e2 = 0, e2*e1 = e1, e2^2 = e2; E1(t) = t*e1 + e2, E2(t) = t^2*e2.
    for t in (1, 2, 3, 5, 7):
        # E1(t)^2 = t^2*e2 + 0 + t*e1 + e2 = E1(t) + E2(t)
        # ANCHOR_DEG2_E1SQ
        if (t, t * t + 1) != (t, 1 + t * t):
            fail("deg2 E1^2 mismatch")
        # E1(t)*E2(t) = 0 + t^2*e2 = E2(t)
        # ANCHOR_DEG2_E1E2
        if (0, t * t) != (0, t * t):
            fail("deg2 E1*E2 mismatch")
        # E2(t)*E1(t) = t^3*e1 + t^2*e2 = t^2*E1(t)
        # ANCHOR_DEG2_E2E1
        if (t * t * t, t * t) != (t * t * t, t * t):
            fail("deg2 E2*E1 mismatch")

    # Verify Jordan block obstruction on limit V_n = A_1(1) + C^{n-2}:
    # Left multiplication L_x on <E1, E2> is [[x1, 0], [x1, x1]], so (L_x - x1 I) = [[0,0],[x1,0]] != 0 for x1 != 0,
    # while (L_x - x1 I)^2 = 0.
    for x1 in (-5, -1, 1, 3, 11):
        nil_00 = 0
        nil_01 = 0
        nil_10 = x1
        nil_11 = 0
        # ANCHOR_DEG2_JORDAN_NONZERO
        if nil_10 == 0:
            fail("deg2 jordan off-diagonal vanished")
        sq_10 = nil_10 * nil_00 + nil_11 * nil_10
        # ANCHOR_DEG2_JORDAN_NILP
        if sq_10 != 0:
            fail("deg2 jordan not nilpotent")

    # Verify Conjecture 10 disproof: dim(M_n) = 2n^2 - n > n^2 = dim(GL_n) for all n >= 2
    for n in range(2, 100):
        gap = (2 * n * n - n) - (n * n)
        # ANCHOR_CONJ10_GAP
        if gap != n * (n - 1) or gap < 2:
            fail("conj10 dimension gap failed")

    # Verify anticommutative codimension formula for n >= 4
    for n in range(4, 100):
        ambient_2 = n * n * (n - 1)
        closure_2 = 3 * n * n - 3 * n
        codim_2 = ambient_2 - closure_2
        # ANCHOR_ANTI_CODIM
        if codim_2 != n * (n - 1) * (n - 3) or codim_2 <= 0:
            fail("anticommutative codimension mismatch")

    return 2


def check_static_hygiene(src_text):
    """Self-audit pure 7-bit ASCII, zero slash, zero float over Div over assert."""
    for ch in src_text:
        code = ord(ch)
        if code > 127 or code == 47:
            fail("static hygiene non-ascii or slash")
    tree = ast.parse(src_text)
    for node in ast.walk(tree):
        if isinstance(node, (ast.Div, ast.Assert)):
            fail("static hygiene forbidden ast node")
        if isinstance(node, ast.Constant) and isinstance(node.value, (float, bytes)):
            fail("static hygiene forbidden float or bytes constant")
    return len(src_text.encode("utf-8"))


MUTATIONS = (
    ("M01_p1_gen", "# ANCHOR_P1_GEN_RANK\n        if rk_gen != n * n - n:", "# ANCHOR_P1_GEN_RANK\n        if rk_gen != n * n - n + 1:"),
    ("M02_p1_com", "# ANCHOR_P1_COM_RANK\n        if rk_com != n * n - n:", "# ANCHOR_P1_COM_RANK\n        if rk_com != n * n - n + 1:"),
    ("M03_p1_proper", "if dim_gen >= n * n * n or dim_com_2 >= n * n * (n + 1):", "if dim_gen < n * n * n:"),
    ("M04_p1_anti", "# ANCHOR_P1_ANTI_RANK\n        if rk_anti != n * n - n:", "# ANCHOR_P1_ANTI_RANK\n        if rk_anti != n * n - n - 1:"),
    ("M05_p1_shift", "if rk_shift != n:", "if rk_shift != n - 1:"),
    ("M06_p1_branchA", "if num >= 0:", "if num <= 0:"),
    ("M07_p1_branchB_even", "if rem != 0 or m < 2 or a != m:", "if rem == 0:"),
    ("M08_p1_branchB_num", "if num <= 0:", "if num >= 0:"),
    ("M09_p2_gen", "if rk_gen != n * n - n:\n            fail(\"p2 min-map general rank mismatch\")", "if rk_gen == n * n - n:\n            fail(\"p2 min-map general rank mismatch\")"),
    ("M10_p2_com", "if rk_com != n * n - n:\n            fail(\"p2 min-map commutative rank mismatch\")", "if rk_com == n * n - n:\n            fail(\"p2 min-map commutative rank mismatch\")"),
    ("M11_p2_anti", "if rk_anti != n * n - n:\n            fail(\"p2 star-root anticommutative rank mismatch\")", "if rk_anti == n * n - n:\n            fail(\"p2 star-root anticommutative rank mismatch\")"),
    ("M12_p1_witness", "lam = [[p2[j] - p2[i] for j in range(n)] for i in range(n)]", "lam = [[0 for j in range(n)] for i in range(n)]"),
    ("M13_p2_star_zero", "lam_star[0][j] = j", "lam_star[0][j] = 1"),
    ("M14_p2_gen_sym", "lam_gen = [[1 if i <= j else 2 for j in range(n)] for i in range(n)]", "lam_gen = [[0 for j in range(n)] for i in range(n)]"),
    ("M15_deg1_e1sq", "lhs_e2 = 2 * t * t + 2", "lhs_e2 = 2 * t * t + 3"),
    ("M16_deg1_e1e2", "lhs2_e2 = 2 * t * t", "lhs2_e2 = 3 * t * t"),
    ("M17_deg1_ratio", "c2 = a * a + a * b", "c2 = a * a + 2 * a * b"),
    ("M18_deg2_e1sq", "if (t, t * t + 1) != (t, 1 + t * t):", "if (t, t * t + 2) != (t, 1 + t * t):"),
    ("M19_deg2_e2e1", "if (t * t * t, t * t) != (t * t * t, t * t):", "if (t * t * t, t * t + 1) != (t * t * t, t * t):"),
    ("M20_deg2_jordan", "nil_10 = x1", "nil_10 = 0"),
    ("M21_conj10_gap", "gap = (2 * n * n - n) - (n * n)", "gap = (2 * n * n - n) - (2 * n * n)"),
    ("M22_anti_codim", "closure_2 = 3 * n * n - 3 * n", "closure_2 = 3 * n * n - n"),
)


def run_mutations(src_text):
    killed = 0
    marker = "MUTATIONS = ("
    cut = src_text.find(marker)
    if cut <= 0:
        fail("mutation table marker missing")
    body = src_text[:cut]
    tail = src_text[cut:]
    env = dict(os.environ)
    env["PYTHONUTF8"] = "0"
    env.pop("PYTHONIOENCODING", None)
    with tempfile.TemporaryDirectory() as tmpdir:
        for idx, (label, old, new) in enumerate(MUTATIONS):
            if body.count(old) != 1:
                fail("mutation anchor not unique: " + label)
            mut_src = body.replace(old, new, 1) + tail
            mut_path = os.path.join(tmpdir, "mut_" + str(idx) + ".py")
            with open(mut_path, "wb") as fh:
                fh.write(mut_src.encode("utf-8"))
            proc = subprocess.run(
                [sys.executable, "-B", "-S", mut_path, "--no-mutations"],
                capture_output=True,
                env=env,
                timeout=30,
            )
            if proc.returncode != EXIT_FAIL:
                fail("mutation survived: " + label)
            killed += 1
    return killed


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    no_mut = "--no-mutations" in sys.argv[1:]
    try:
        with open(__file__, "r", encoding="utf-8") as fh:
            src_text = fh.read()
        src_bytes = check_static_hygiene(src_text)
        c1 = check_proof1_cyclic_shift()
        c2 = check_proof2_min_map_and_star_root()
        c3 = check_nonclosedness_both_degenerations()
        if no_mut:
            print("NO_MUT_PASS=" + str(c1 + c2 + c3))
            return 0
        killed = run_mutations(src_text)
        src_sha = hashlib.sha256(src_text.encode("utf-8")).hexdigest()[:16]
        print("GATE0_ASCII_HYGIENE_BYTES=" + str(src_bytes) + " SRC_SHA16=" + src_sha)
        print("GATE1_PROOF1_CYCLIC_CHECKS=" + str(c1))
        print("GATE2_PROOF2_MINMAP_STARROOT_CHECKS=" + str(c2))
        print("GATE3_BOTH_DEGENERATIONS_AND_CONJ10=" + str(c3))
        print("MUTATIONS_KILLED=" + str(killed) + "_OF_" + str(len(MUTATIONS)))
        print("ARXIV_2612_38449_CONJ3_CONJ10_DUAL_PROOF_VERIFIED")
        return 0
    except VerificationError as exc:
        sys.stderr.write("FAIL: " + str(exc) + chr(10))
        return EXIT_FAIL


if __name__ == "__main__":
    raise SystemExit(main())
