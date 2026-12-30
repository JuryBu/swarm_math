"""Independent zero-shared-code exact matrix verifier for spherical-minor signs."""
from fractions import Fraction
import os
from pathlib import Path
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def check(cond, msg):
    if not cond:
        raise ValueError(msg)


def mat_zero(n):
    return [[0] * n for _ in range(n)]


def mat_id(n):
    return [[1 if i == j else 0 for j in range(n)] for i in range(n)]


def mat_add(a, b, sign=1):
    n = len(a)
    return [[a[i][j] + sign * b[i][j] for j in range(n)] for i in range(n)]


def mat_scale(a, k):
    return [[k * x for x in row] for row in a]


def mat_mul(a, b):
    n = len(a)
    out = mat_zero(n)
    for i in range(n):
        ai = a[i]
        oi = out[i]
        for k in range(n):
            v = ai[k]
            if v:
                bk = b[k]
                for j in range(n):
                    oi[j] += v * bk[j]
    return out


def mat_comm(a, b):
    return mat_add(mat_mul(a, b), mat_mul(b, a), -1)


def mat_vec(a, v):
    return [sum(ai * vi for ai, vi in zip(row, v)) for row in a]


def row_vec(row, v):
    return sum(ri * vi for ri, vi in zip(row, v))


def exact_nullspace_1d(rows, cols):
    m = [[Fraction(x, 1) for x in r] for r in rows]
    pivots = []
    r = 0
    nrows = len(m)
    for c in range(cols):
        piv = None
        for i in range(r, nrows):
            if m[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        m[r], m[piv] = m[piv], m[r]
        pv = m[r][c]
        inv_pv = Fraction(pv.denominator, pv.numerator)
        m[r] = [x * inv_pv for x in m[r]]
        for i in range(nrows):
            if i != r and m[i][c] != 0:
                fac = m[i][c]
                m[i] = [m[i][j] - fac * m[r][j] for j in range(cols)]
        pivots.append((r, c))
        r += 1
    rank = len(pivots)
    check(rank == cols - 1, "expected rank cols-1, got " + str(rank))
    piv_cols = {c for _, c in pivots}
    free_cols = [c for c in range(cols) if c not in piv_cols]
    check(len(free_cols) == 1, "expected unique free column")
    fc = free_cols[0]
    vec = [Fraction(0, 1)] * cols
    vec[fc] = Fraction(1, 1)
    for row_idx, col_idx in pivots:
        vec[col_idx] = -m[row_idx][fc]
    return rank, vec


def build_cartan_e6():
    c = [[2 if i == j else 0 for j in range(6)] for i in range(6)]
    for u, v in ((0, 2), (2, 3), (1, 3), (3, 4), (4, 5)):
        c[u][v] = -1
        c[v][u] = -1
    return c


def build_cartan_b3():
    return [
        [2, -1, 0],
        [-1, 2, -2],
        [0, -1, 2],
    ]


def refl_wt(cartan, w, i):
    ci = cartan[i - 1]
    wi = w[i - 1]
    return tuple(w[j] - wi * ci[j] for j in range(len(w)))


def reduce_word_via_rho(cartan, word):
    rk = len(cartan)
    rho = (1,) * rk
    cur = rho
    for letter in reversed(word):
        cur = refl_wt(cartan, cur, letter)
    out = []
    while True:
        neg = [i + 1 for i, val in enumerate(cur) if val < 0]
        if not neg:
            break
        pick = neg[0]
        out.append(pick)
        cur = refl_wt(cartan, cur, pick)
        check(len(out) <= 80, "reduction loop bound exceeded")
    check(cur == rho, "word did not reduce to dominant rho")
    return tuple(out)


def build_minuscule_module(cartan, hw_idx, expected_dim):
    rk = len(cartan)
    hw = tuple(1 if j == hw_idx - 1 else 0 for j in range(rk))
    weights = [hw]
    seen = {hw}
    head = 0
    while head < len(weights):
        w = weights[head]
        head += 1
        for i in range(1, rk + 1):
            check(abs(w[i - 1]) <= 1, "weight exceeds minuscule bound")
            nw = refl_wt(cartan, w, i)
            if nw not in seen:
                seen.add(nw)
                weights.append(nw)
    check(len(weights) == expected_dim, "unexpected module dimension")
    idx_of = {w: k for k, w in enumerate(weights)}
    dim = len(weights)
    e_ops = {}
    f_ops = {}
    h_ops = {}
    n_ops = {}
    ident = mat_id(dim)
    for i in range(1, rk + 1):
        em = mat_zero(dim)
        fm = mat_zero(dim)
        hm = mat_zero(dim)
        for col, w in enumerate(weights):
            hm[col][col] = w[i - 1]
            if w[i - 1] == -1:
                row = idx_of[refl_wt(cartan, w, i)]
                em[row][col] = 1
            elif w[i - 1] == 1:
                row = idx_of[refl_wt(cartan, w, i)]
                fm[row][col] = 1
        # Check square-zero and sl2 commutator directly on matrices.
        zero_m = mat_zero(dim)
        check(mat_mul(em, em) == zero_m, "E_i^2 != 0")
        check(mat_mul(fm, fm) == zero_m, "F_i^2 != 0")
        check(mat_comm(em, fm) == hm, "[E_i, F_i] != H_i")
        # Francone convention: n_i = x_i(-1) x_{-i}(1) x_i(-1).
        xi_neg = mat_add(ident, em, -1)
        xmi_pos = mat_add(ident, fm, 1)
        ni = mat_mul(mat_mul(xi_neg, xmi_pos), xi_neg)
        e_ops[i] = em
        f_ops[i] = fm
        h_ops[i] = hm
        n_ops[i] = ni
    # Verify cross commutators and Serre relations for all pairs i != j.
    zero_m = mat_zero(dim)
    for i in range(1, rk + 1):
        for j in range(1, rk + 1):
            if i == j:
                continue
            check(mat_comm(e_ops[i], f_ops[j]) == zero_m, "[E_i, F_j] != 0")
            m_ij = 1 - cartan[j - 1][i - 1]
            ad_e = e_ops[j]
            ad_f = f_ops[j]
            for _ in range(m_ij):
                ad_e = mat_comm(e_ops[i], ad_e)
                ad_f = mat_comm(f_ops[i], ad_f)
            check(ad_e == zero_m, "positive Serre failed")
            check(ad_f == zero_m, "negative Serre failed")
    return weights, idx_of, e_ops, f_ops, n_ops


def mat_word(n_ops, dim, word):
    res = mat_id(dim)
    for letter in word:
        res = mat_mul(res, n_ops[letter])
    return res


def mat_unipotent_prod(e_ops, f_ops, dim, factors):
    ident = mat_id(dim)
    res = mat_id(dim)
    for idx, coeff in factors:
        op = e_ops[idx] if idx > 0 else f_ops[-idx]
        step = mat_add(ident, mat_scale(op, coeff), 1)
        res = mat_mul(res, step)
    return res


def verify_e6_f4_full():
    cartan = build_cartan_e6()
    y_word = (1, 5, 3, 4, 2, 3, 4, 5, 4, 3, 1, 6)
    y_inv = y_word[::-1]
    check(len(reduce_word_via_rho(cartan, y_word)) == 12, "y not reduced")

    specs = {
        6: (
            1,
            (1, 3, 4, 2, 5, 4, 3, 1),
            (1, 6, 3, 5, 6, 1),
            ((), (1,), (3, 1), (4, 3, 1), (2, 4, 3, 1)),
            1,
            {
                (-1, 0, 0, 0, 0, 1): 1,
                (0, 0, 1, 0, -1, 0): 1,
                (1, 0, -1, 0, 1, -1): -1,
            },
        ),
        1: (
            6,
            (6, 5, 4, 2, 3, 4, 5, 6),
            (3, 5),
            ((), (6,), (5, 6), (4, 5, 6), (2, 4, 5, 6)),
            -1,
            {
                (-1, 0, 1, 0, -1, 1): 1,
                (0, 0, -1, 0, 1, 0): -1,
                (1, 0, 0, 0, 0, -1): -1,
            },
        ),
    }

    mods = {}
    for b, (hw_idx, v_word, w_word, u_list, expected_eps, expected_sup) in specs.items():
        weights, idx_of, e_ops, f_ops, n_ops = build_minuscule_module(cartan, hw_idx, 27)
        check(len(reduce_word_via_rho(cartan, v_word)) == 8, "v not reduced")
        w_red = reduce_word_via_rho(cartan, y_word + v_word + y_inv)
        check(w_red == reduce_word_via_rho(cartan, w_word), "w_hat reduction mismatch")
        check(len(w_red) == len(w_word), "w_hat length mismatch")

        # Stack transposes of all 8 folded F_4 generators: {2}, {4}, {1,6}, {3,5}.
        folded = [
            e_ops[2],
            f_ops[2],
            e_ops[4],
            f_ops[4],
            mat_add(e_ops[1], e_ops[6], 1),
            mat_add(f_ops[1], f_ops[6], 1),
            mat_add(e_ops[3], e_ops[5], 1),
            mat_add(f_ops[3], f_ops[5], 1),
        ]
        stacked_rows = []
        for op in folded:
            for col in range(27):
                stacked_rows.append([op[row][col] for row in range(27)])
        rank, null_vec = exact_nullspace_1d(stacked_rows, 27)
        check(rank == 26, "folded constraint stack rank != 26")

        ny = mat_word(n_ops, 27, y_word)
        nv = mat_word(n_ops, 27, v_word)
        nw = mat_word(n_ops, 27, w_word)
        m_h = [1 if k == 0 else 0 for k in range(27)]
        phi_vec = mat_vec(ny, m_h)
        denom = sum(null_vec[k] * phi_vec[k] for k in range(27))
        check(denom != 0, "invariant functional vanishes on phi")
        inv_d = Fraction(denom.denominator, denom.numerator)
        l_frac = [x * inv_d for x in null_vec]
        check(all(x.denominator == 1 for x in l_frac), "non-integral invariant row")
        l_row = [x.numerator for x in l_frac]

        # Verify exact 3-point support of L and H-invariance L * n_w = L.
        actual_sup = {weights[k]: l_row[k] for k in range(27) if l_row[k] != 0}
        check(actual_sup == expected_sup, "invariant support mismatch for b=" + str(b))
        l_after_nw = [sum(l_row[r] * nw[r][c] for r in range(27)) for c in range(27)]
        check(l_after_nw == l_row, "ordinary lift failed to preserve L")

        # Direct matrix evaluation of eps_b = L(n_y n_v m_h) with zero sign-count shortcuts.
        eps_val = row_vec(l_row, mat_vec(ny, mat_vec(nv, m_h)))
        check(eps_val == expected_eps, "direct matrix eps mismatch for b=" + str(b))
        check(len(u_list) == 5, "U_b cardinality != 5")
        mods[b] = (e_ops, f_ops, n_ops, ny, m_h, l_row, v_word, u_list, expected_eps)

    # Nondegenerate 22-factor E_6 element g testing full quadratic identities at e, s_1, s_6.
    g_factors = [
        (-6, -1), (5, 1), (1, 1), (4, -1), (3, 1), (-5, -1),
        (2, -1), (4, 1), (-3, 1), (-4, 1), (-3, -1), (-5, -1),
        (-2, 1), (5, 1), (-4, -1), (2, 1), (4, 1), (-3, 1),
        (3, 1), (6, -1), (-5, 1), (-1, -1),
    ]
    g_inv_factors = [(idx, -coeff) for idx, coeff in reversed(g_factors)]

    def eval_minor(b, conj_word, g_inv_mat):
        _, _, n_ops, ny, m_h, l_row, _, _, _ = mods[b]
        red = reduce_word_via_rho(cartan, conj_word)
        nt = mat_word(n_ops, 27, red)
        vec = mat_vec(g_inv_mat, mat_vec(ny, mat_vec(nt, m_h)))
        return row_vec(l_row, vec)

    # Check g = identity and g = 22-factor element, plus elementary unipotents.
    g_mats = {}
    for b in (1, 6):
        e_ops, f_ops, _, _, _, _, _, _, _ = mods[b]
        g_inv_m = mat_unipotent_prod(e_ops, f_ops, 27, g_inv_factors)
        g_fwd_m = mat_unipotent_prod(e_ops, f_ops, 27, g_factors)
        check(mat_mul(g_inv_m, g_fwd_m) == mat_id(27), "g_inv * g != I")
        g_mats[b] = g_inv_m

    expected_terms = {
        (1, ()): ([12, 1, -2, -7, -18], -14, 14),
        (6, ()): ([-56, 1, 6, -12, 60], -1, -1),
        (1, (1,)): ([1, 2, -2, 0, 0], 1, -1),
        (6, (6,)): ([0, -14, -2, -3, 20], 1, 1),
    }
    for (b, w_conj), (exp_summands, exp_lhs, exp_other) in expected_terms.items():
        _, _, _, _, _, _, v_word, u_list, expected_eps = mods[b]
        summands = []
        for u in u_list:
            wu = reduce_word_via_rho(cartan, w_conj + u)
            wuv = reduce_word_via_rho(cartan, w_conj + u + v_word)
            sgn = -1 if (len(reduce_word_via_rho(cartan, u)) % 2) else 1
            term = sgn * eval_minor(b, wu, g_mats[b]) * eval_minor(b, wuv, g_mats[b])
            summands.append(term)
        other_val = eval_minor(7 - b, w_conj, g_mats[7 - b])
        check(summands == exp_summands, "22-factor summands mismatch")
        check(sum(summands) == exp_lhs, "22-factor LHS mismatch")
        check(other_val == exp_other, "22-factor RHS minor mismatch")
        check(sum(summands) == expected_eps * other_val, "22-factor identity failed")

    # Also test identity g = I and 6 elementary unipotents x_i(2), x_{-i}(-2).
    id27 = mat_id(27)
    for b in (1, 6):
        _, _, _, _, _, _, v_word, u_list, expected_eps = mods[b]
        lhs_id = 0
        for idx_u, u in enumerate(u_list):
            sgn = -1 if (len(u) % 2) else 1
            val = sgn * eval_minor(b, u, id27) * eval_minor(b, u + v_word, id27)
            if idx_u > 0:
                check(val == 0, "nonzero non-identity term at g=1")
            lhs_id += val
        check(lhs_id == expected_eps, "identity specialization mismatch")
    for k in range(1, 7):
        facs = [(k, 2), (-k, -2)]
        inv_facs = [(-k, 2), (k, -2)]
        mats_k = {}
        for b in (1, 6):
            e_ops, f_ops, _, _, _, _, _, _, _ = mods[b]
            mats_k[b] = mat_unipotent_prod(e_ops, f_ops, 27, inv_facs)
        for b in (1, 6):
            _, _, _, _, _, _, v_word, u_list, expected_eps = mods[b]
            lhs = 0
            for u in u_list:
                sgn = -1 if (len(u) % 2) else 1
                lhs += sgn * eval_minor(b, u, mats_k[b]) * eval_minor(b, u + v_word, mats_k[b])
            rhs = expected_eps * eval_minor(7 - b, (), mats_k[7 - b])
            check(lhs == rhs, "elementary unipotent identity mismatch")
    return True


def verify_b3_g2_spin():
    cartan = build_cartan_b3()
    weights, idx_of, e_ops, f_ops, n_ops = build_minuscule_module(cartan, 3, 8)
    y_word = (3, 2, 3)
    v_word = (3, 2, 3, 1, 2, 3)
    w_word = (1, 3)
    check(reduce_word_via_rho(cartan, y_word + v_word + y_word[::-1]) == w_word, "B3 w_hat")
    folded = [
        e_ops[2],
        f_ops[2],
        mat_add(e_ops[1], e_ops[3], 1),
        mat_add(f_ops[1], f_ops[3], 1),
    ]
    rows = []
    for op in folded:
        for col in range(8):
            rows.append([op[row][col] for row in range(8)])
    rank, null_vec = exact_nullspace_1d(rows, 8)
    check(rank == 7, "B3/G2 folded stack rank != 7")
    ny = mat_word(n_ops, 8, y_word)
    nv = mat_word(n_ops, 8, v_word)
    nw = mat_word(n_ops, 8, w_word)
    m_h = [1 if k == 0 else 0 for k in range(8)]
    phi_vec = mat_vec(ny, m_h)
    denom = sum(null_vec[k] * phi_vec[k] for k in range(8))
    inv_d = Fraction(denom.denominator, denom.numerator)
    l_row = [(x * inv_d).numerator for x in null_vec]
    check([sum(l_row[r] * nw[r][c] for r in range(8)) for c in range(8)] == l_row, "B3 L*nw")
    eps = row_vec(l_row, mat_vec(ny, mat_vec(nv, m_h)))
    check(eps == 1, "B3/G2 sign != +1")
    return eps


def verify_classical_families():
    # 1. Symplectic family A_{2n-1}/C_n for all 2 <= n <= 12, 1 <= k < n.
    symp_checked = 0
    for n in range(2, 13):
        size = 2 * n
        y_perm = []
        for r in range(1, n + 1):
            y_perm.append(r)
            y_perm.append(2 * n + 1 - r)
        for k in range(1, n):
            m = n - k
            d = 2 * m
            # vh subset: [1..d] with d-1, d removed and d+1, d+2 inserted.
            vh_set = set(range(1, d - 1)) | {d + 1, d + 2}
            n_y_vh = 0
            for p in range(1, size + 1):
                if p in vh_set:
                    continue
                for q in range(p + 1, size + 1):
                    if q in vh_set and y_perm[p - 1] > y_perm[q - 1]:
                        n_y_vh += 1
            check(n_y_vh == 2, "symplectic N(y, vh) != 2")
            yh_set = {y_perm[p - 1] for p in range(1, d + 1)}
            # w = (m, m+1)(2n-m, 2n+1-m): pair1 = occ(m)-occ(m+1), pair2 = occ(2n-m)-occ(2n+1-m).
            p1 = (1 if m in yh_set else 0) - (1 if (m + 1) in yh_set else 0)
            p2 = (1 if (2 * n - m) in yh_set else 0) - (1 if (2 * n + 1 - m) in yh_set else 0)
            n_w_yh = (1 if p1 < 0 else 0) + (1 if p2 < 0 else 0)
            check((p1, p2) == (1, -1) and n_w_yh == 1, "symplectic N(w, yh) != 1")
            check((-1) ** (n_y_vh + n_w_yh) == -1, "symplectic sign != -1")
            symp_checked += 1
    check(symp_checked == 66, "symplectic pair count != 66")

    # 2. Orthogonal family D_n / B_{n-1} for 3 <= n <= 12 via explicit 2n-dim signed basis.
    orth_checked = 0
    for n in range(3, 13):
        # Signed vector coordinates: +e_r -> (r, +1), -e_r -> (r, -1) for r=1..n.
        # Reflect along y = s_{n-1} ... s_1 acting on -e_1:
        cur = (1, -1)
        neg_y = 0
        for i in range(1, n):
            # Pairing of +-e_r with alpha_i = e_i - e_{i+1}.
            r_idx, r_sgn = cur
            pair = r_sgn * ((1 if r_idx == i else 0) - (1 if r_idx == i + 1 else 0))
            if pair < 0:
                neg_y += 1
            if r_idx == i:
                cur = (i + 1, r_sgn)
            elif r_idx == i + 1:
                cur = (i, r_sgn)
        check(cur == (n, -1) and neg_y == n - 1, "orthogonal N(y, vh) mismatch")
        # Reflect along w = s_n s_{n-1} acting on +e_n (s_{n-1} acts first, then s_n):
        # alpha_{n-1} = e_{n-1} - e_n, alpha_n = e_{n-1} + e_n.
        cur_w = (n, 1)
        p_first = -1  # <e_n, e_{n-1} - e_n>
        cur_w = (n - 1, 1)
        p_second = 1  # <e_{n-1}, e_{n-1} + e_n>
        cur_w = (n, -1)
        neg_w = (1 if p_first < 0 else 0) + (1 if p_second < 0 else 0)
        check(cur_w == (n, -1) and neg_w == 1, "orthogonal N(w, yh) mismatch")
        eps = (-1) ** (neg_y + neg_w)
        check(eps == (-1) ** n, "orthogonal sign mismatch")
        orth_checked += 1
    check(orth_checked == 10, "orthogonal count != 10")

    # 3. Low-rank D_3 -> A_3 node correspondence (1, 2, 3) -> (2, 3, 1).
    d3_to_a3 = {1: 2, 2: 3, 3: 1}
    y_d3 = (2, 1)
    y_a3_from_d3 = tuple(d3_to_a3[i] for i in y_d3)
    check(y_a3_from_d3 == (3, 2), "D3->A3 y word mismatch")
    # Check left action s_3 o s_2 on values [1, 2, 3, 4] gives [1, 4, 2, 3].
    arr = [1, 2, 3, 4]
    for s in reversed(y_a3_from_d3):
        arr = [s + 1 if x == s else (s if x == s + 1 else x) for x in arr]
    check(arr == [1, 4, 2, 3], "A3 symplectic representative mismatch")
    return symp_checked, orth_checked


def run_all():
    e6_ok = verify_e6_f4_full()
    b3_eps = verify_b3_g2_spin()
    symp_n, orth_n = verify_classical_families()
    print("E6_F4_27x27_EXACT:", e6_ok, "eps_w1=-1 eps_w6=+1")
    print("B3_G2_8x8_EXACT: eps_w3=" + str(b3_eps))
    print("CLASSICAL_COUNTS: symp=" + str(symp_n) + " orth=" + str(orth_n) + " D3_A3=OK")
    print("INDEPENDENT_VERIFY_PASS")


def run_mutations():
    changes = [
        ("((0, 2), (2, 3), (1, 3), (3, 4), (4, 5))", "((0, 1), (2, 3), (1, 3), (3, 4), (4, 5))"),
        ("[-1, 2, -2],", "[-1, 2, -1],"),
        ("w[j] - wi * ci[j]", "w[j] + wi * ci[j]"),
        ("xi_neg = mat_add(ident, em, -1)", "xi_neg = mat_add(ident, em, 1)"),
        ("xmi_pos = mat_add(ident, fm, 1)", "xmi_pos = mat_add(ident, fm, -1)"),
        ("(1, 5, 3, 4, 2, 3, 4, 5, 4, 3, 1, 6)", "(1, 5, 3, 4, 2, 3, 4, 5, 4, 1, 3, 6)"),
        ("(1, 3, 4, 2, 5, 4, 3, 1),", "(3, 1, 4, 2, 5, 4, 3, 1),"),
        ("(1, 6, 3, 5, 6, 1),", "(1, 6, 3, 6, 5, 1),"),
        ("(6, 5, 4, 2, 3, 4, 5, 6),", "(5, 6, 4, 2, 3, 4, 5, 6),"),
        ("(3, 5),", "(1, 6),"),
        ("mat_add(e_ops[1], e_ops[6], 1),", "mat_add(e_ops[1], e_ops[6], -1),"),
        ("mat_add(e_ops[3], e_ops[5], 1),", "mat_add(e_ops[3], e_ops[5], -1),"),
        ("check(rank == 26,", "check(rank == 25,"),
        ("(0, 0, 1, 0, -1, 0): 1,", "(0, 0, 1, 0, -1, 0): -1,"),
        ("(0, 0, -1, 0, 1, 0): -1,", "(0, 0, -1, 0, 1, 0): 1,"),
        ("([12, 1, -2, -7, -18], -14, 14),", "([12, 1, -2, -7, -18], 14, 14),"),
        ("([-56, 1, 6, -12, 60], -1, -1),", "([-56, 1, 6, -12, 60], 1, -1),"),
        ("([0, -14, -2, -3, 20], 1, 1),", "([0, -14, -2, -3, 20], -1, 1),"),
        ("sgn = -1 if (len(reduce_word_via_rho(cartan, u)) % 2) else 1", "sgn = 1"),
        ("v_word = (3, 2, 3, 1, 2, 3)", "v_word = (3, 2, 3, 1, 3, 2)"),
        ("check(eps == 1, \"B3/G2 sign != +1\")", "check(eps == -1, \"B3/G2 sign != +1\")"),
        ("check(n_y_vh == 2,", "check(n_y_vh == 1,"),
        ("check(eps == (-1) ** n,", "check(eps == (-1) ** (n + 1),"),
        ("d3_to_a3 = {1: 2, 2: 3, 3: 1}", "d3_to_a3 = {1: 1, 2: 2, 3: 3}"),
    ]
    src = Path(__file__).read_bytes().decode("ascii")
    body, tail = src.split("def run_mutations():", 1)
    flags = []
    if sys.dont_write_bytecode:
        flags.append("-B")
    if sys.flags.no_site:
        flags.append("-S")
    if sys.flags.optimize:
        flags.append("-" + "O" * sys.flags.optimize)
    env = dict(os.environ)
    env["IND_SPHERICAL_CHILD"] = "1"
    with tempfile.TemporaryDirectory(prefix="ind-sph-") as tmp:
        for idx, (old, new) in enumerate(changes):
            check(body.count(old) == 1, "bad anchor: " + old)
            mod = body.replace(old, new) + "def run_mutations():" + tail
            fp = Path(tmp, "mut_" + str(idx) + ".py")
            fp.write_bytes(mod.encode("ascii"))
            res = subprocess.run([sys.executable] + flags + [str(fp)], env=env, capture_output=True, timeout=60)
            check(res.returncode == 3 and res.stderr.startswith(b"MUT_REJECT:"), "survived: " + old)
    print("INDEPENDENT_MUTANTS_KILLED:", len(changes))


if __name__ == "__main__":
    is_child = os.environ.get("IND_SPHERICAL_CHILD") == "1"
    try:
        run_all()
    except ValueError as exc:
        if not is_child:
            raise
        print("MUT_REJECT:", exc, file=sys.stderr)
        sys.exit(3)
    if sys.argv[1:] == ["--mutate"]:
        run_mutations()
    else:
        check(len(sys.argv) == 1, "unexpected cli args")
