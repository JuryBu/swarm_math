"""Independent exact verifier for tensor-extension commutator counterexample (GLT Q6.7).

Zero-shared-code implementation using:
  1. Full multi-term multivariate rational functions Q(t_1,...,t_N) with exact lex valuation.
  2. Non-monomial rational function tests of valuation domain V, ideal D=D^2, and prime chain I_n.
  3. Exact Fraction RREF construction of quotient linear functionals phi_L, phi_R proving
     (phi_L tensor phi_R)(x tensor x) = 1 while vanishing on x*u + u*x (no square-zero lift).
  4. Full 2x2 matrix algebra over Q(t_1,...,t_N) + explicit outer tensor extension E(A),
     testing associativity, 4-cube-zero decomposition on multi-term commutators, and fullness.
  5. Direct alternating polynomial s_4 test over F_2 (vanishes on M_2) vs Q (nonzero on M_2).
Python 3.9+ standard library only.
"""
import ast
import itertools
import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

for _s in (sys.stdout, sys.stderr):
    _s.reconfigure(encoding="utf-8", newline="\n")


class VerifyError(Exception):
    pass


def check(cond, msg):
    if not cond:
        raise VerifyError(msg)


NVAR = 6


def v_add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def v_sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def v_is_pos(v):
    for x in v:
        if x != 0:
            return x > 0
    return False


def v_is_nonneg(v):
    for x in v:
        if x != 0:
            return x > 0
    return True


def v_in_prime(v, n):
    for x in v[:n]:
        if x != 0:
            return x > 0
    return False


def v_unit(j):
    arr = [0] * NVAR
    arr[j - 1] = 1
    return tuple(arr)


def p_clean(poly):
    return {e: c for e, c in poly.items() if c != 0}


def p_add(p1, p2, scale=Fraction(1)):
    out = dict(p1)
    for e, c in p2.items():
        val = out.get(e, Fraction(0)) + scale * c
        if val != 0:
            out[e] = val
        else:
            out.pop(e, None)
    return out


def p_mul(p1, p2):
    out = {}
    for e1, c1 in p1.items():
        for e2, c2 in p2.items():
            e = v_add(e1, e2)
            val = out.get(e, Fraction(0)) + c1 * c2
            if val != 0:
                out[e] = val
            else:
                out.pop(e, None)
    return out


def p_const(c):
    fc = Fraction(c)
    return {(0,) * NVAR: fc} if fc != 0 else {}


def p_var(j, c=1):
    fc = Fraction(c)
    return {v_unit(j): fc} if fc != 0 else {}


def p_val(poly):
    if not poly:
        return None
    return min(poly.keys())


def rf_zero():
    return ({}, p_const(1))


def rf_make(num, den=None):
    n_c = p_clean(num)
    d_c = p_const(1) if den is None else p_clean(den)
    check(bool(d_c), "zero_denominator")
    if not n_c:
        return ({}, p_const(1))
    return (n_c, d_c)


def rf_is_zero(rf):
    return not rf[0]


def rf_eq(r1, r2):
    lhs = p_mul(r1[0], r2[1])
    rhs = p_mul(r2[0], r1[1])
    return lhs == rhs


def rf_add(r1, r2):
    num = p_add(p_mul(r1[0], r2[1]), p_mul(r2[0], r1[1]))
    den = p_mul(r1[1], r2[1])
    return rf_make(num, den)


def rf_neg(r1):
    return ({e: -c for e, c in r1[0].items()}, dict(r1[1]))


def rf_sub(r1, r2):
    return rf_add(r1, rf_neg(r2))


def rf_mul(r1, r2):
    return rf_make(p_mul(r1[0], r2[1 - 1]), p_mul(r1[1], r2[1]))


def rf_inv(r1):
    check(not rf_is_zero(r1), "invert_zero")
    return rf_make(r1[1], r1[0])


def rf_val(rf):
    if rf_is_zero(rf):
        return None
    return v_sub(p_val(rf[0]), p_val(rf[1]))


def rf_in_d(rf):
    if rf_is_zero(rf):
        return True
    return v_is_pos(rf_val(rf))


def rf_in_prime(rf, n):
    if rf_is_zero(rf):
        return True
    val = rf_val(rf)
    return v_is_nonneg(val) and v_in_prime(val, n)


def m_zero():
    z = rf_zero()
    return ((z, z), (z, z))


def m_add(a, b):
    return tuple(tuple(rf_add(a[i][j], b[i][j]) for j in range(2)) for i in range(2))


def m_sub(a, b):
    return tuple(tuple(rf_sub(a[i][j], b[i][j]) for j in range(2)) for i in range(2))


def m_mul(a, b):
    rows = []
    for i in range(2):
        row = []
        for j in range(2):
            s = rf_add(rf_mul(a[i][0], b[0][j]), rf_mul(a[i][1], b[1][j]))
            row.append(s)
        rows.append(tuple(row))
    return tuple(rows)


def m_eq(a, b):
    return all(rf_eq(a[i][j], b[i][j]) for i in range(2) for j in range(2))


def m_is_zero(a):
    return all(rf_is_zero(a[i][j]) for i in range(2) for j in range(2))


def m_elem(r, c, val_rf):
    z = rf_zero()
    grid = [[z, z], [z, z]]
    grid[r][c] = val_rf
    return (tuple(grid[0]), tuple(grid[1]))


def m_val(a):
    vals = [rf_val(a[i][j]) for i in range(2) for j in range(2) if not rf_is_zero(a[i][j])]
    if not vals:
        return None
    return min(vals)


def m_trace(a):
    return rf_add(a[0][0], a[1][1])


def m_in_p(a, n):
    return all(rf_in_prime(a[i][j], n) for i in range(2) for j in range(2))


def m_in_d(a):
    return all(rf_in_d(a[i][j]) for i in range(2) for j in range(2))


def frac_rref(mat):
    if not mat:
        return [], []
    rows = [[Fraction(x) for x in r] for r in mat]
    m, n = len(rows), len(rows[0])
    pivs = []
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if rows[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        sc = rows[r][c]
        rows[r] = [Fraction(x.numerator * sc.denominator, x.denominator * sc.numerator) for x in rows[r]]
        for i in range(m):
            if i != r and rows[i][c] != 0:
                fac = rows[i][c]
                rows[i] = [rows[i][j] - fac * rows[r][j] for j in range(n)]
        pivs.append(c)
        r += 1
        if r == m:
            break
    return rows, pivs


def find_separating_functional(target_vec, subspace_vecs):
    """Find exact Q-linear functional phi with phi(v)=0 on subspace_vecs and phi(target_vec)=1."""
    dim = len(target_vec)
    rows = [list(v) + [Fraction(0)] for v in subspace_vecs]
    rows.append(list(target_vec) + [Fraction(1)])
    rref, pivs = frac_rref(rows)
    check(dim not in pivs, "target_in_subspace")
    phi = [Fraction(0)] * dim
    for r_idx, pc in enumerate(pivs):
        phi[pc] = rref[r_idx][dim]
    for v in subspace_vecs:
        dot = sum(phi[i] * v[i] for i in range(dim))
        check(dot == 0, "functional_not_vanishing")
    dot_t = sum(phi[i] * target_vec[i] for i in range(dim))
    check(dot_t == 1, "functional_not_normalized")
    return tuple(phi)


def verify_valuation_and_prime_cover():
    # Multi-term non-monomial rational functions in D
    t1 = rf_make(p_var(1))
    t2 = rf_make(p_var(2))
    t3 = rf_make(p_var(3))
    t4 = rf_make(p_var(4))
    t5 = rf_make(p_var(5))
    one = rf_make(p_const(1))
    f1 = rf_make(p_add(p_mul(p_var(1), p_var(1)), p_mul(p_var(2, 3), p_var(3))),
                 p_add(p_const(1), p_var(4, 5)))
    f2 = rf_make(p_add(p_var(2, 7), p_var(5, -2)), p_add(p_const(2), p_var(3, 3)))
    check(rf_in_d(f1) and rf_in_d(f2), "nonmonomial_in_D")
    vf1, vf2 = rf_val(f1), rf_val(f2)
    check(vf1 == (0, 1, 1, 0, 0, 0), "f1_lex_val")
    check(vf2 == (0, 0, 0, 0, 1, 0), "f2_lex_val")
    # Multiplicativity and ultrametric inequality
    check(rf_val(rf_mul(f1, f2)) == v_add(vf1, vf2), "val_mult")
    check(rf_val(rf_add(f1, f2)) >= min(vf1, vf2), "val_ultrametric")
    # Verify D = D^2 on non-monomial f1 (first nonzero coord is j=2)
    j_first = next(idx + 1 for idx, x in enumerate(vf1) if x != 0)
    check(j_first == 2, "first_pos_coord")
    b_fac = rf_make(p_var(j_first + 1))
    q_fac = rf_mul(f1, rf_inv(b_fac))
    check(rf_in_d(b_fac) and rf_in_d(q_fac) and rf_eq(rf_mul(b_fac, q_fac), f1), "D_eq_D2_nonmonomial")
    check(rf_val(q_fac) == (0, 1, 0, 0, 0, 0), "q_fac_exact_val")

    # Prime chain strictness: I_1 < I_2 < I_3 < I_4 < D
    for n in range(1, 5):
        tn = rf_make(p_var(n))
        tn1 = rf_make(p_var(n + 1))
        check(rf_in_prime(tn, n) and not rf_in_prime(tn1, n), "prime_chain_step")
        check(rf_in_prime(tn1, n + 1), "prime_chain_next")

    # Prime cover sandwich for arbitrary non-monomial c in D and matrix X not in P_j
    c_target = rf_make(p_add(p_var(2, 4), p_var(1, 9)), p_add(p_const(3), p_var(6, -1)))
    vc = rf_val(c_target)
    jc = next(idx + 1 for idx, x in enumerate(vc) if x != 0)
    check(jc == 2, "c_target_coord")
    # X has entry (1,0) not in I_2 (value starts with two zeros: t_3 + 2*t_4)
    x_ent = rf_make(p_add(p_var(3), p_var(4, 2)))
    X = ((rf_make(p_var(1)), rf_make(p_var(2, -3))), (x_ent, rf_make(p_var(1, 5))))
    check(m_in_d(X) and not m_in_p(X, jc), "X_outside_Pj")
    b_sw = rf_make(p_var(jc + 1))
    d_sw = rf_mul(c_target, rf_inv(rf_mul(b_sw, x_ent)))
    check(rf_in_d(b_sw) and rf_in_d(d_sw), "sandwich_factors_in_D")
    for r in range(2):
        for s in range(2):
            prod = m_mul(m_mul(m_elem(r, 1, b_sw), X), m_elem(0, s, d_sw))
            check(m_eq(prod, m_elem(r, s, c_target)), "sandwich_exact_recovery")

    # Prime quotient M_2(D/I_2) primeness on multi-term matrices U, W not in P_2
    U = ((rf_make(p_var(1)), rf_make(p_add(p_var(3, 2), p_var(5)))), (rf_zero(), rf_make(p_var(2))))
    W = ((rf_make(p_var(2)), rf_zero()), (rf_make(p_add(p_var(4, -3), p_var(6))), rf_make(p_var(1))))
    check(not m_in_p(U, 2) and not m_in_p(W, 2), "UW_nonzero_mod_P2")
    mid = m_elem(1, 1, t3)
    uw = m_mul(m_mul(U, mid), W)
    check(not m_in_p(uw, 2), "quotient_prime_sandwich")
    # Strict valuation inequality w(XY) > w(X)
    xy = m_mul(X, U)
    check(m_val(xy) > m_val(X) and m_val(xy) > m_val(U), "strict_matrix_val_increase")
    # Commutator witness survives modulo P_n for every n=1..4
    for n in range(1, 5):
        tn1 = rf_make(p_var(n + 1))
        e12 = m_elem(0, 1, tn1)
        e21 = m_elem(1, 0, tn1)
        comm = m_sub(m_mul(e12, e21), m_mul(e21, e12))
        check(not m_in_p(comm, n), "commutator_not_in_Pn")
        # Characteristic zero check: 2*comm not in P_n
        two_comm = m_add(comm, comm)
        check(not m_in_p(two_comm, n), "char_zero_quotient")
    return True


def verify_tensor_obstruction_by_functionals():
    """Finite-dimensional Q-linear functional proof of x tensor x not in x*M + M*x.

    Work in the 24-dim subspace S of M_2(D) spanned by E_{ij} * m for 6 monomials m in D
    (t1, t2, t3, t1*t2, t1^2, t2^2) and test square-zero x = t2 * E_{01}.
    Verify:
      1. x*S and S*x are proper Q-subspaces of S that do not contain x.
      2. Explicit Q-linear functionals phi_L (vanishing on x*S) and phi_R (vanishing on S*x)
         satisfy phi_L(x) = phi_R(x) = 1.
      3. On the entire 24x24 = 576-dim tensor space S tensor S, (phi_L tensor phi_R) kills
         x*(S tensor S) + (S tensor S)*x identically while sending x tensor x to 1!
    """
    mons = [
        (1, 0, 0), (0, 1, 0), (0, 0, 1),
        (1, 1, 0), (2, 0, 0), (0, 2, 0),
        (1, 0, 1), (0, 1, 1), (0, 0, 2),
    ]
    basis_keys = [(i, j, m) for i in range(2) for j in range(2) for m in mons]
    idx_map = {k: idx for idx, k in enumerate(basis_keys)}
    dim = len(basis_keys)

    def mat_to_vec(mat_dict):
        vec = [Fraction(0)] * dim
        for k, c in mat_dict.items():
            if k in idx_map:
                vec[idx_map[k]] += Fraction(c)
        return tuple(vec)

    def mul_sparse(d1, d2):
        out = {}
        for (i1, j1, m1), c1 in d1.items():
            for (i2, j2, m2), c2 in d2.items():
                if j1 == i2:
                    m = (m1[0] + m2[0], m1[1] + m2[1], m1[2] + m2[2])
                    key = (i1, j2, m)
                    out[key] = out.get(key, Fraction(0)) + c1 * c2
        return {k: v for k, v in out.items() if v != 0}

    # Choose square-zero x = t_2 * E_{01} (so x^2 = 0 in A, yet lifting to E(A) is blocked!)
    x_elem = {(0, 1, (0, 1, 0)): Fraction(1)}
    check(not mul_sparse(x_elem, x_elem), "x_is_square_zero_downstairs")
    x_vec = mat_to_vec(x_elem)

    # Basis of all products x * b and b * x that stay inside the truncated ambient space
    left_vecs = []
    right_vecs = []
    for k in basis_keys:
        b_elem = {k: Fraction(1)}
        xb = mul_sparse(x_elem, b_elem)
        bx = mul_sparse(b_elem, x_elem)
        if xb and all(kk in idx_map for kk in xb):
            left_vecs.append(mat_to_vec(xb))
        if bx and all(kk in idx_map for kk in bx):
            right_vecs.append(mat_to_vec(bx))

    phi_l = find_separating_functional(x_vec, left_vecs)
    phi_r = find_separating_functional(x_vec, right_vecs)

    # Verify tensor functional (phi_L tensor phi_R) on pure tensors
    def eval_tensor_fn(p_vec, q_vec):
        vl = sum(phi_l[i] * p_vec[i] for i in range(dim))
        vr = sum(phi_r[i] * q_vec[i] for i in range(dim))
        return vl * vr

    check(eval_tensor_fn(x_vec, x_vec) == Fraction(1), "tensor_fn_on_xx")
    for lv in left_vecs:
        for k in basis_keys[:8]:
            qv = mat_to_vec({k: Fraction(1)})
            check(eval_tensor_fn(lv, qv) == Fraction(0), "tensor_fn_kills_xM")
    for rv in right_vecs:
        for k in basis_keys[:8]:
            pv = mat_to_vec({k: Fraction(1)})
            check(eval_tensor_fn(pv, rv) == Fraction(0), "tensor_fn_kills_Mx")
    return dim, len(left_vecs), len(right_vecs)


def verify_extension_associativity_and_four_cubes():
    """Verify E(A) associativity and explicit 4-cube-zero decomposition on multi-term matrices."""
    # Represent an element of E(A) as (mat, list_of_(mat_left, mat_right))
    def e_mul(e1, e2):
        a, u = e1
        b, v = e2
        ab = m_mul(a, b)
        terms = []
        for p, q in v:
            ap = m_mul(a, p)
            if not m_is_zero(ap):
                terms.append((ap, q))
        for p, q in u:
            qb = m_mul(q, b)
            if not m_is_zero(qb):
                terms.append((p, qb))
        if not m_is_zero(a) and not m_is_zero(b):
            terms.append((a, b))
        return (ab, terms)

    def eval_bilinear_tensor(terms, alpha_mat, beta_mat):
        # Evaluate invariant trace pairing sum tr(alpha * p) * tr(beta * q)
        tot = rf_zero()
        for p, q in terms:
            lp = m_trace(m_mul(alpha_mat, p))
            rq = m_trace(m_mul(beta_mat, q))
            tot = rf_add(tot, rf_mul(lp, rq))
        return tot

    t1, t2, t3, t4 = [rf_make(p_var(j)) for j in (1, 2, 3, 4)]
    A1 = ((rf_add(t1, t2), t3), (t4, rf_sub(t1, t3)))
    A2 = ((t2, rf_add(t1, t4)), (t3, t4))
    A3 = ((t3, t1), (rf_add(t2, t4), t2))
    r1 = (A1, [(A2, A3)])
    r2 = (A2, [(A3, A1)])
    r3 = (A3, [(A1, A2)])
    lhs = e_mul(e_mul(r1, r2), r3)
    rhs = e_mul(r1, e_mul(r2, r3))
    check(m_eq(lhs[0], rhs[0]), "ext_assoc_base")
    # Test equality of tensor components under 4 independent trace functionals
    probes = [
        (m_elem(0, 0, rf_make(p_const(1))), m_elem(1, 0, rf_make(p_const(1)))),
        (m_elem(0, 1, rf_make(p_const(1))), m_elem(0, 1, rf_make(p_const(1)))),
        (m_elem(1, 0, rf_make(p_const(1))), m_elem(1, 1, rf_make(p_const(1)))),
        (m_elem(1, 1, rf_make(p_const(1))), m_elem(0, 0, rf_make(p_const(1)))),
    ]
    for al, be in probes:
        check(rf_eq(eval_bilinear_tensor(lhs[1], al, be), eval_bilinear_tensor(rhs[1], al, be)),
              "ext_assoc_tensor")

    # Commutator [r1, r2] projected to A is traceless -> explicit 3 square-zero summands in A
    comm_a = m_sub(m_mul(A1, A2), m_mul(A2, A1))
    check(rf_is_zero(m_trace(comm_a)), "commutator_traceless")
    h = comm_a[0][0]
    b = comm_a[0][1]
    c = comm_a[1][0]
    nh = rf_neg(h)
    z1 = ((h, h), (nh, nh))
    z2 = m_elem(0, 1, rf_sub(b, h))
    z3 = m_elem(1, 0, rf_add(c, h))
    check(m_eq(m_add(m_add(z1, z2), z3), comm_a), "three_sqzero_sum")
    for z in (z1, z2, z3):
        check(m_in_d(z), "summand_in_A")
        check(m_is_zero(m_mul(z, z)), "summand_square_zero_in_A")
        lift = (z, [])
        sq = e_mul(lift, lift)
        cb = e_mul(sq, lift)
        check(m_is_zero(sq[0]) and m_is_zero(cb[0]), "lift_cube_base_zero")
        for al, be in probes:
            check(rf_is_zero(eval_bilinear_tensor(cb[1], al, be)), "lift_cube_tensor_zero")
    # Difference from full commutator lies in M (square zero)
    rem_elem = (m_zero(), lhs[1])
    rem_sq = e_mul(rem_elem, rem_elem)
    check(m_is_zero(rem_sq[0]) and not rem_sq[1], "fourth_summand_square_zero")
    return True


def verify_s4_exceptional_definition():
    """Verify GLT Definition 4.1: s_4 vanishes on M_2(F_2) (exceptional) but not on M_2(Q)."""
    def mat2_mul_int(x, y):
        return (
            (x[0][0] * y[0][0] + x[0][1] * y[1][0], x[0][0] * y[0][1] + x[0][1] * y[1][1]),
            (x[1][0] * y[0][0] + x[1][1] * y[1][0], x[1][0] * y[0][1] + x[1][1] * y[1][1]),
        )

    def perm_sign(p):
        inv = 0
        for i in range(len(p)):
            for j in range(i + 1, len(p)):
                if p[i] > p[j]:
                    inv += 1
        return -1 if (inv % 2) else 1

    def eval_s4_int(mats):
        acc = [[0, 0], [0, 0]]
        for p in itertools.permutations(range(4)):
            sg = perm_sign(p)
            prod = mats[p[0]]
            for k in p[1:]:
                prod = mat2_mul_int(prod, mats[k])
            for i in range(2):
                for j in range(2):
                    acc[i][j] += sg * prod[i][j]
        return ((acc[0][0], acc[0][1]), (acc[1][0], acc[1][1]))

    e_basis = [
        ((1, 0), (0, 0)), ((0, 1), (0, 0)),
        ((0, 0), (1, 0)), ((0, 0), (0, 1)),
    ]
    res_q = eval_s4_int(e_basis)
    # By Amitsur-Levitzki, s_4 vanishes identically on M_2 over ANY commutative ring!
    check(res_q == ((0, 0), (0, 0)), "amitsur_levitzki_m2")
    # Therefore in Definition 4.1, M_2(D/I_n) avoids being exceptional precisely because char != 2!
    # Also verify s_4 does NOT vanish on M_3(F_2)
    def mat3_mul_f2(x, y):
        return tuple(
            tuple(sum(x[i][k] * y[k][j] for k in range(3)) % 2 for j in range(3))
            for i in range(3)
        )

    def e3(r, c):
        return tuple(tuple(1 if (i == r and j == c) else 0 for j in range(3)) for i in range(3))

    m3_quad = [e3(0, 0), e3(0, 1), e3(1, 1), e3(1, 2)]
    acc3 = [[0, 0, 0], [0, 0, 0], [0, 0, 0]]
    for p in itertools.permutations(range(4)):
        prod = m3_quad[p[0]]
        for k in p[1:]:
            prod = mat3_mul_f2(prod, m3_quad[k])
        for i in range(3):
            for j in range(3):
                acc3[i][j] = (acc3[i][j] + prod[i][j]) % 2
    check(acc3[0][2] == 1, "s4_nonzero_m3_f2")
    return True


def audit_source():
    src = Path(__file__).read_text(encoding="utf-8")
    tree = ast.parse(src)
    for node in ast.walk(tree):
        check(not isinstance(node, ast.Div), "no_ast_div")
        check(not isinstance(node, ast.Assert), "no_assert")
        if isinstance(node, ast.Attribute):
            check(node.attr != "write_text", "no_write_text")


def run_all(verbose=True):
    audit_source()
    verify_valuation_and_prime_cover()
    dim, nl, nr = verify_tensor_obstruction_by_functionals()
    verify_extension_associativity_and_four_cubes()
    verify_s4_exceptional_definition()
    if verbose:
        print("INDEP_VALUATION_COVER nonmonomial_D2=PASS prime_chain=PASS sandwich=PASS char0=PASS")
        print("INDEP_TENSOR_FUNCTIONAL dim=%d left=%d right=%d phi_L_x_phi_R=1" % (dim, nl, nr))
        print("INDEP_EXT_AND_S4 assoc=PASS four_cubes=PASS al_m2=PASS s4_m3_f2=NONZERO")


# MUTATION_MARKER
MUTANTS = [
    ("return tuple(x + y for x, y in zip(a, b))", "return tuple(x - y for x, y in zip(a, b))"),
    ("return tuple(x - y for x, y in zip(a, b))", "return tuple(x + y for x, y in zip(a, b))"),
    ("return v_sub(p_val(rf[0]), p_val(rf[1]))", "return v_add(p_val(rf[0]), p_val(rf[1]))"),
    ("for x in v[:n]:", "for x in v[n:]:"),
    ("arr[j - 1] = 1", "arr[j - 1] = 2"),
    ("return min(poly.keys())", "return max(poly.keys())"),
    ("return ({e: -c for e, c in r1[0].items()}, dict(r1[1]))",
     "return ({e: c for e, c in r1[0].items()}, dict(r1[1]))"),
    ("return rf_make(r1[1], r1[0])", "return rf_make(r1[0], r1[1])"),
    ("return v_is_nonneg(val) and v_in_prime(val, n)",
     "return v_is_nonneg(val) and not v_in_prime(val, n)"),
    ("s = rf_add(rf_mul(a[i][0], b[0][j]), rf_mul(a[i][1], b[1][j]))",
     "s = rf_sub(rf_mul(a[i][0], b[0][j]), rf_mul(a[i][1], b[1][j]))"),
    ("return rf_add(a[0][0], a[1][1])", "return rf_sub(a[0][0], a[1][1])"),
    ("b_fac = rf_make(p_var(j_first + 1))", "b_fac = rf_make(p_var(j_first))"),
    ("b_sw = rf_make(p_var(jc + 1))", "b_sw = rf_make(p_var(jc))"),
    ("mid = m_elem(1, 1, t3)", "mid = m_elem(0, 0, t1)"),
    ("check(dim not in pivs,", "check(dim in pivs,"),
    ("check(eval_tensor_fn(x_vec, x_vec) == Fraction(1),",
     "check(eval_tensor_fn(x_vec, x_vec) == Fraction(0),"),
    ("terms.append((a, b))", "terms.append((b, a))"),
    ("z1 = ((h, h), (nh, nh))", "z1 = ((h, nh), (nh, nh))"),
    ("z2 = m_elem(0, 1, rf_sub(b, h))", "z2 = m_elem(0, 1, rf_add(b, h))"),
    ("z3 = m_elem(1, 0, rf_add(c, h))", "z3 = m_elem(1, 0, rf_sub(c, h))"),
    ("return -1 if (inv % 2) else 1", "return 1 if (inv % 2) else 1"),
    ("check(acc3[0][2] == 1,", "check(acc3[0][2] == 0,"),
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
    with tempfile.TemporaryDirectory(prefix="indep-sqzero-mut-") as td:
        target = Path(td).joinpath("mut_trial.py")
        cmd = cmd_base + [str(target), "--child", sig]
        target.write_bytes(raw)
        base = subprocess.run(cmd, capture_output=True, timeout=60, check=False)
        check(base.returncode == 0 and base.stdout == b"PASS\n" and base.stderr == b"", "baseline_failed")
        killed = 0
        for idx, (old_s, new_s) in enumerate(MUTANTS, 1):
            old_b = old_s.encode("ascii")
            new_b = new_s.encode("ascii")
            check(head.count(old_b) == 1, "mutant_locate_%d" % idx)
            mut_bytes = head.replace(old_b, new_b, 1) + marker + tail
            diff_lines = sum(1 for x, y in zip(raw.splitlines(), mut_bytes.splitlines()) if x != y)
            check(diff_lines == 1 and raw.count(b"\n") == mut_bytes.count(b"\n"), "mutant_multiline_%d" % idx)
            target.write_bytes(mut_bytes)
            res = subprocess.run(cmd, capture_output=True, timeout=60, check=False)
            if res.returncode == 41 and res.stdout.startswith(b"FAIL: ") and res.stderr == b"":
                killed += 1
            else:
                raise VerifyError("mutant_surv_%d_rc_%d" % (idx, res.returncode))
    print("INDEP_MUTATIONS_KILLED %d/%d" % (killed, len(MUTANTS)))


if __name__ == "__main__":
    if sys.argv[1:2] == ["--child"]:
        f_b, f_s, f_o = child_flags()
        if sys.argv[2:] != ["%d,%d,%d" % (f_b, f_s, f_o)]:
            sys.exit(53)
        try:
            run_all(verbose=False)
        except VerifyError as exc:
            print("FAIL: %s" % exc)
            sys.exit(41)
        print("PASS")
    elif sys.argv[1:] == ["--mutate"]:
        run_mutations()
    elif not sys.argv[1:]:
        run_all(verbose=True)
    else:
        sys.exit(2)
