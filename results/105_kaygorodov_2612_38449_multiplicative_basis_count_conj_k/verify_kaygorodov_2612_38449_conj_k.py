# verify_kaygorodov_2612_38449_conj_k.py
# Standalone pure Python 3.9+ verification for Kaygorodov-Khudoyberdiyev-Yusupov
# arXiv:2612.38449v1 Conjecture conj:k (N(T_k(4,4)) = k over C),
# compact 3D N(A) = 5, Catalan equal-weight law C_k, and det != 0 counterexamples.
# Strictly 7-bit ASCII, pure integer arithmetic, zero fp, zero external deps.

import os
import subprocess
import sys
import tempfile


def fail(msg):
    sys.stderr.write("FAIL: " + msg + chr(10))
    sys.exit(1)


def check(cond, msg):
    if not cond:
        fail(msg)


def igcd(a, b):
    if a < 0:
        a = -a
    if b < 0:
        b = -b
    while b != 0:
        _, r_val = divmod(a, b)
        a = b
        b = r_val
    return a


def bareiss_det(mat):
    n = len(mat)
    a = [list(row) for row in mat]
    sign = 1
    prev_pivot = 1
    for k in range(n):
        piv = -1
        for r in range(k, n):
            if a[r][k] != 0:
                piv = r
                break
        if piv == -1:
            return 0
        if piv != k:
            a[k], a[piv] = a[piv], a[k]
            sign = -sign
        pivot = a[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                num = a[i][j] * pivot - a[i][k] * a[k][j]
                q_val, r_val = divmod(num, prev_pivot)
                check(r_val == 0, "bareiss_exact_div")
                a[i][j] = q_val
            a[i][k] = 0
        prev_pivot = pivot
    return sign * a[n - 1][n - 1]


def vec_collinear(u, v):
    # Check whether u is a scalar multiple of nonzero v over Q (exact integer cross check)
    nz = -1
    for idx in range(len(v)):
        if v[idx] != 0:
            nz = idx
            break
    if nz == -1:
        return False
    for idx in range(len(v)):
        if u[idx] * v[nz] != v[idx] * u[nz]:
            return False
    return True


def is_zero_vec(u):
    for x in u:
        if x != 0:
            return False
    return True


def canon_proj(v):
    g = 0
    for x in v:
        g = igcd(g, x)
    check(g > 0, "zero_basis_vec")
    res = []
    first_nz = 0
    for x in v:
        q_val, r_val = divmod(x, g)
        check(r_val == 0, "proj_div")
        if first_nz == 0 and q_val != 0:
            first_nz = 1 if q_val > 0 else -1
        res.append(q_val)
    if first_nz < 0:
        res = [-x for x in res]
    return tuple(res)


def canon_basis_key(basis):
    return tuple(sorted([canon_proj(v) for v in basis]))


def mul_upper_tri(x, y, w_mat, comm):
    # w_mat[i][j] for i < j; e_i^2 = e_i; e_i e_j = w_mat[i][j] e_i
    # If comm is True, e_j e_i = w_mat[i][j] e_i as well.
    n = len(x)
    out = [0] * n
    for i in range(n):
        acc = x[i] * y[i]
        for j in range(i + 1, n):
            w_ij = w_mat[i][j]
            acc = acc + w_ij * x[i] * y[j]
            if comm:
                acc = acc + w_ij * x[j] * y[i]
        out[i] = acc
    return tuple(out)


def is_valid_mult_basis(basis, w_mat, comm):
    n = len(basis)
    if bareiss_det(basis) == 0:
        return False
    for u in basis:
        for v in basis:
            prod = mul_upper_tri(u, v, w_mat, comm)
            if is_zero_vec(prod):
                continue
            hit = False
            for b in basis:
                if vec_collinear(prod, b):
                    hit = True
                    break
            if not hit:
                return False
    return True


def build_tk_weights(k_dim):
    # Strictly decreasing weights w_{j-i} = 4^(k - (j - i))
    w_mat = [[0] * k_dim for _ in range(k_dim)]
    for i in range(k_dim):
        for j in range(i + 1, k_dim):
            w_mat[i][j] = pow(4, k_dim - (j - i))
    return w_mat


def build_equal_weights(k_dim, w_val):
    w_mat = [[0] * k_dim for _ in range(k_dim)]
    for i in range(k_dim):
        for j in range(i + 1, k_dim):
            w_mat[i][j] = w_val
    return w_mat


def enumerate_upper_idempotents(k_dim, w_mat, comm):
    # Every top-normalized vector v with v[top] = 1 and v[j] = 0 (j > top)
    # satisfying v^2 = v has v[i] in {0, 1 - factor * alpha_i} recursively down.
    factor = 2 if comm else 1
    idems_by_top = []
    for top in range(k_dim):
        cur = [[0] * k_dim]
        cur[0][top] = 1
        for i in range(top - 1, -1, -1):
            nxt = []
            for vec in cur:
                alpha_i = 0
                for j in range(i + 1, top + 1):
                    alpha_i = alpha_i + w_mat[i][j] * vec[j]
                v0 = list(vec)
                v0[i] = 0
                nxt.append(v0)
                c1 = 1 - factor * alpha_i
                if c1 != 0:
                    v1 = list(vec)
                    v1[i] = c1
                    nxt.append(v1)
            cur = nxt
        idems_by_top.append([tuple(v) for v in cur])
    return idems_by_top


def count_triangular_idempotent_bases(k_dim, w_mat, comm):
    # For |alpha_i| > 2 (proven by Lemma 1), every multiplicative basis has exactly one
    # vector per top-support level top = 0, 1, ..., k_dim - 1, each idempotent.
    idems_by_top = enumerate_upper_idempotents(k_dim, w_mat, comm)
    found = set()

    def dfs(level, chosen):
        if level == k_dim:
            if is_valid_mult_basis(chosen, w_mat, comm):
                found.add(canon_basis_key(chosen))
            return
        for cand in idems_by_top[level]:
            # Early closure pruning against already chosen lower-level basis vectors
            ok = True
            for prev in chosen:
                p1 = mul_upper_tri(prev, cand, w_mat, comm)
                if not is_zero_vec(p1):
                    hit1 = False
                    for b in chosen:
                        if vec_collinear(p1, b):
                            hit1 = True
                            break
                    if not hit1:
                        ok = False
                        break
                p2 = mul_upper_tri(cand, prev, w_mat, comm)
                if not is_zero_vec(p2):
                    hit2 = False
                    for b in chosen:
                        if vec_collinear(p2, b):
                            hit2 = True
                            break
                    if not hit2:
                        ok = False
                        break
            if ok:
                chosen.append(cand)
                dfs(level + 1, chosen)
                chosen.pop()

    dfs(0, [])
    return len(found)


def verify_tk_theorem():
    # 1. Constructive check of all k inequivalent multiplicative bases of T_k(4, 4) for k = 1..6
    for k_dim in range(1, 7):
        w_mat = build_tk_weights(k_dim)
        keys = set()
        # Standard basis B_0
        std_b = []
        for i in range(k_dim):
            vec = [0] * k_dim
            vec[i] = 1
            std_b.append(tuple(vec))
        check(is_valid_mult_basis(std_b, w_mat, False), "tk_std_valid")
        keys.add(canon_basis_key(std_b))
        # k - 1 deformed bases B_r
        for r in range(k_dim - 1):
            b_r = list(std_b[: k_dim - 1])
            v_top = [0] * k_dim
            v_top[k_dim - 1] = 1
            v_top[r] = 1 - w_mat[r][k_dim - 1]
            b_r.append(tuple(v_top))
            check(is_valid_mult_basis(b_r, w_mat, False), "tk_def_valid")
            keys.add(canon_basis_key(b_r))
        check(len(keys) == k_dim, "tk_distinct_k")

    # 2. Exhaustive count over all triangular idempotent bases for k = 1..5
    counts = []
    for k_dim in range(1, 6):
        w_mat = build_tk_weights(k_dim)
        cnt = count_triangular_idempotent_bases(k_dim, w_mat, False)
        check(cnt == k_dim, "tk_exact_count")
        counts.append(cnt)
    check(counts == [1, 2, 3, 4, 5], "tk_counts_1_to_5")

    # 3. Verify the reverse-induction geometric folding bound:
    # For M >= 4, d = q - p >= 1, w_{q-p} = M * 4^r >= 4, and |alpha_q| >= 4:
    # (w_{q-p} - 4^(-d)) * 4 - w_{q-p} >= 11 (scaled by 4^d to stay pure integer!)
    for m_scale in [4, 16, 64]:
        for d_gap in range(1, 6):
            p4 = pow(4, d_gap)
            for w_qp in [m_scale, 4 * m_scale]:
                lhs_scaled = (w_qp * p4 - 1) * 4 - w_qp * p4
                check(lhs_scaled >= 11 * p4, "folding_bound_ge_11")
    return counts


def verify_catalan_and_counterexamples():
    # 1. Equal large weight w = 3 gives Catalan numbers C_1..C_4 = 1, 2, 5, 14
    # In particular, k = 3 gives compact 3D N(A) = 5!
    cat_counts = []
    for k_dim in range(1, 5):
        w_mat = build_equal_weights(k_dim, 3)
        cnt = count_triangular_idempotent_bases(k_dim, w_mat, False)
        cat_counts.append(cnt)
    check(cat_counts == [1, 2, 5, 14], "catalan_1_2_5_14")

    # Explicit verification of the 5 bases for A_{(3, w=3)}
    w3_3 = build_equal_weights(3, 3)
    five_bases = [
        [(1, 0, 0), (0, 1, 0), (0, 0, 1)],
        [(1, 0, 0), (0, 1, 0), (-2, 0, 1)],
        [(1, 0, 0), (0, 1, 0), (0, -2, 1)],
        [(1, 0, 0), (-2, 1, 0), (0, 0, 1)],
        [(1, 0, 0), (-2, 1, 0), (4, -2, 1)],
    ]
    five_keys = set()
    for b in five_bases:
        check(is_valid_mult_basis(b, w3_3, False), "a3_w3_basis_valid")
        five_keys.add(canon_basis_key(b))
    check(len(five_keys) == 5, "a3_w3_five_distinct")

    # 2. Counterexample I: small weight w = (1, 1, 1) violates |alpha| > 2,
    # spawning oblique non-idempotent bases with det = +1 and N = 4 != 3
    w1_3 = build_equal_weights(3, 1)
    ce1_bases = [
        [(1, 0, 0), (0, 1, 0), (0, 0, 1)],
        [(1, 0, 0), (0, 1, -1), (0, 0, 1)],
        [(1, -1, 0), (0, 1, 0), (0, 0, 1)],
        [(1, 0, -1), (0, 1, -1), (0, 0, 1)],
    ]
    ce1_keys = set()
    for b in ce1_bases:
        check(bareiss_det(b) != 0, "ce1_det_nz")
        check(is_valid_mult_basis(b, w1_3, False), "ce1_valid")
        ce1_keys.add(canon_basis_key(b))
    check(len(ce1_keys) == 4, "ce1_four_bases")
    # Confirm non-idempotence: (0, 1, -1)^2 == (0, 0, 1) != (0, 1, -1)
    sq_ob = mul_upper_tri((0, 1, -1), (0, 1, -1), w1_3, False)
    check(sq_ob == (0, 0, 1), "ce1_non_idempotent")

    # 3. Counterexample II: zero weight w = (0, 4, 4) spawns dense 3-coord oblique basis
    # with det = -2 != 0 and at least 10 distinct multiplicative bases
    w_zero = [[0, 0, 4], [0, 0, 4], [0, 0, 0]]
    dense_ob = [(1, 1, 0), (1, -1, 0), (-3, -3, 1)]
    check(bareiss_det(dense_ob) == -2, "ce2_det_neg2")
    check(is_valid_mult_basis(dense_ob, w_zero, False), "ce2_dense_valid")
    # Confirm coplanar multiplicative-closed fake triple has det == 0 (caught ONLY by Bareiss guard!)
    fake_coplanar = [(1, 0, 0), (-1, 0, 1), (0, 0, 1)]
    check(bareiss_det(fake_coplanar) == 0, "coplanar_det_zero_guard")
    check(not is_valid_mult_basis(fake_coplanar, w1_3, False), "coplanar_rejected")
    # Verify 10 distinct valid bases for w = (0, 4, 4)
    ce2_list = [
        [(0, 0, 1), (0, 1, 0), (1, 0, 0)],
        [(0, 0, 1), (0, 1, 0), (1, 1, 0)],
        [(0, 0, 1), (1, -1, 0), (1, 1, 0)],
        [(0, 0, 1), (1, 0, 0), (1, 1, 0)],
        [(0, 1, 0), (0, 3, -1), (1, 0, 0)],
        [(0, 1, 0), (1, 0, 0), (3, 0, -1)],
        [(0, 1, 0), (1, 0, 0), (3, 3, -1)],
        [(0, 1, 0), (1, 1, 0), (3, 3, -1)],
        [(1, -1, 0), (1, 1, 0), (3, 3, -1)],
        [(1, 0, 0), (1, 1, 0), (3, 3, -1)],
    ]
    ce2_keys = set()
    for b in ce2_list:
        check(is_valid_mult_basis(b, w_zero, False), "ce2_valid_10")
        ce2_keys.add(canon_basis_key(b))
    check(len(ce2_keys) == 10, "ce2_ten_distinct")

    # 4. Counterexample III: commutativized T_4^comm(4, 4) collapses to N = 2 < 4
    w4_dec = build_tk_weights(4)
    comm4_cnt = count_triangular_idempotent_bases(4, w4_dec, True)
    check(comm4_cnt == 2, "ce3_comm4_collapse_2")
    return (cat_counts, len(ce1_keys), len(ce2_keys), comm4_cnt)


def audit_own_source(src_text):
    check(len(src_text) > 1000, "src_nonempty")
    check(chr(47) not in src_text, "forbidden_forward_slash")
    check(chr(92) not in src_text, "forbidden_backslash")
    check(("ass" + "ert") not in src_text, "forbidden_a_kw")
    check(("flo" + "at") not in src_text, "forbidden_f_kw")
    check(("*" + "*") not in src_text, "forbidden_pow_op")
    for ch in src_text:
        code = ord(ch)
        check(code in (10, 13) or (32 <= code and code <= 126), "non_ascii_char")


def build_mutations():
    return [
        ("M01_bareiss_sgn", "return sign * ", "a[n - 1][n - 1]", "return -sign * a[n - 1][n - 1]"),
        ("M02_collinear", "u[idx] * v[nz] != ", "v[idx] * u[nz]", "u[idx] * v[nz] == v[idx] * u[nz]"),
        ("M03_det_check", "if bareiss_det(basis) == ", "0:", "if bareiss_det(basis) == 999999:"),
        ("M04_tk_weight", "w_mat[i][j] = pow(4, k_dim - ", "(j - i))", "w_mat[i][j] = pow(4, j - i)"),
        ("M05_tk_def_r", "v_top[r] = 1 - ", "w_mat[r][k_dim - 1]", "v_top[r] = 1 + w_mat[r][k_dim - 1]"),
        ("M06_tk_counts", "check(counts == [1, 2, 3, 4, ", '5], "tk_counts_1_to_5")', 'check(counts == [1, 2, 3, 4, 6], "tk_counts_1_to_5")'),
        ("M07_fold_bound", "check(lhs_scaled >= ", '11 * p4, "folding_bound_ge_11")', 'check(lhs_scaled >= 12 * p4, "folding_bound_ge_11")'),
        ("M08_cat_w3", "w_mat = build_equal_weights(k_dim, ", "3)", "w_mat = build_equal_weights(k_dim, 1)"),
        ("M09_cat_seq", "check(cat_counts == [1, 2, 5, ", '14], "catalan_1_2_5_14")', 'check(cat_counts == [1, 2, 5, 13], "catalan_1_2_5_14")'),
        ("M10_five_casc", "[(1, 0, 0), (-2, 1, 0), (4, -2, ", "1)],", "[(1, 0, 0), (-2, 1, 0), (3, -2, 1)],"),
        ("M11_ce1_ob", "[(1, 0, 0), (0, 1, -1), (0, 0, ", "1)],", "[(1, 0, 0), (0, 2, -1), (0, 0, 1)],"),
        ("M12_ce1_sq", "check(sq_ob == (0, 0, ", '1), "ce1_non_idempotent")', 'check(sq_ob == (0, 1, -1), "ce1_non_idempotent")'),
        ("M13_ce2_det", "check(bareiss_det(dense_ob) == ", '-2, "ce2_det_neg2")', 'check(bareiss_det(dense_ob) == -3, "ce2_det_neg2")'),
        ("M14_ce2_dense", "dense_ob = [(1, 1, 0), (1, -1, 0), (-3, -3, ", "1)]", "dense_ob = [(1, 1, 0), (1, -1, 0), (-2, -3, 1)]"),
        ("M15_coplanar", "fake_coplanar = [(1, 0, 0), (-1, 0, 1), (0, 0, ", "1)]", "fake_coplanar = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]"),
        ("M16_ce2_ten", "check(len(ce2_keys) == ", '10, "ce2_ten_distinct")', 'check(len(ce2_keys) == 9, "ce2_ten_distinct")'),
        ("M17_comm_mul", "acc = acc + w_ij * x[j] * ", "y[i]", "acc = acc - w_ij * x[j] * y[i]"),
        ("M18_comm4_cnt", "check(comm4_cnt == ", '2, "ce3_comm4_collapse_2")', 'check(comm4_cnt == 4, "ce3_comm4_collapse_2")'),
        ("M19_idem_c1", "c1 = 1 - factor * ", "alpha_i", "c1 = 1 + factor * alpha_i"),
        ("M20_a3_five", "check(len(five_keys) == ", '5, "a3_w3_five_distinct")', 'check(len(five_keys) == 4, "a3_w3_five_distinct")'),
    ]


def run_mutation_suite(src_text):
    muts = build_mutations()
    check(len(muts) == 20, "exact_20_mutations")
    killed = 0
    child_env = dict(os.environ)
    child_env["PYTHONUTF8"] = "0"
    with tempfile.TemporaryDirectory() as tmp_dir:
        for name, a_part, b_part, repl in muts:
            target = a_part + b_part
            cnt = src_text.count(target)
            check(cnt == 1, "mut_anchor_unique_" + name)
            mut_src = src_text.replace(target, repl, 1)
            mut_path = os.path.join(tmp_dir, name + ".py")
            with open(mut_path, "w", encoding="ascii", newline=chr(10)) as fh:
                fh.write(mut_src)
            proc = subprocess.run(
                [sys.executable, "-B", "-S", mut_path, "--no-mutations"],
                capture_output=True,
                env=child_env,
                timeout=30,
            )
            check(proc.returncode != 0, "mut_survived_" + name)
            killed = killed + 1
    return killed


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    with open(__file__, "r", encoding="ascii") as fh:
        src_text = fh.read()
    audit_own_source(src_text)
    tk_counts = verify_tk_theorem()
    cat_counts, ce1_n, ce2_n, comm4_n = verify_catalan_and_counterexamples()
    run_muts = "--no-mutations" not in sys.argv
    if run_muts:
        killed = run_mutation_suite(src_text)
        sys.stdout.write(
            "KAYGORODOV_2612_38449_CONJ_K_PASS"
            + " TK44=" + ",".join([str(x) for x in tk_counts])
            + " CATALAN_W3=" + ",".join([str(x) for x in cat_counts])
            + " CE_N=" + str(ce1_n) + "," + str(ce2_n) + "," + str(comm4_n)
            + " MUTATIONS_KILLED=" + str(killed) + "_OF_20"
            + chr(10)
        )
    else:
        sys.stdout.write("KAYGORODOV_2612_38449_CORE_PASS" + chr(10))


if __name__ == "__main__":
    main()
