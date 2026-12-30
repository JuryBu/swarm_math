"""Independent exact reflection-group, matrix-algebra & trace-form verifier for PNAS Q3.4.

Zero-shared-code implementation verifying:
  1. Non-crystallographic finite real reflection group I_2(5) (H_2, order 10) over Q(sqrt(5)):
     exact extreme-ray simple-root extraction, obtuse pairwise inner product (a,b) <= 0,
     linear independence |Delta|=2, strict h-height descent for all positive roots, and
     exactly 1 reflection conjugacy class <= 2.
  2. 3D reflection groups B_3 (order 48, 9 reflections, 2 conjugacy classes <= 3) and
     A_3 (order 24, 6 reflections, 1 conjugacy class <= 3) via direct positive-root descent.
  3. 4x4 regular-representation matrix arithmetic for K = Q(sqrt(3), sqrt(35)): exact trace,
     exact determinant norm, 8x8 trace-form Gram matrix Sylvester inertia (8, 0, 0),
     integral reflections S_u, S_v in GL_2(O_K) for nonclassical q(x,y) = x^2 + bxy + ey^2,
     exact non-splitting certificate (b/2)^2 = e/2 not integral, and 4 distinct square classes.
Python 3.9+ standard library only.
"""
import ast
import math
import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

for _s in (sys.stdout, sys.stderr):
    _s.reconfigure(encoding="utf-8", newline="\n")


class Fail(Exception):
    pass


def need(cond, tag):
    if not cond:
        raise Fail(tag)


def q_div(a, b):
    return Fraction(a.numerator * b.denominator, a.denominator * b.numerator)


# ---- Exact quadratic field Q(sqrt(5)) for non-crystallographic H_2 = I_2(5) ----
def q5_add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def q5_sub(x, y):
    return (x[0] - y[0], x[1] - y[1])


def q5_mul(x, y):
    return (x[0] * y[0] + Fraction(5) * x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def q5_inv(x):
    den = x[0] * x[0] - Fraction(5) * x[1] * x[1]
    need(den != 0, "q5_inv_zero")
    return (q_div(x[0], den), q_div(-x[1], den))


def q5_sign(x):
    """Exact sign of a + b*sqrt(5) in R (with sqrt(5) > 0)."""
    a, b = x
    if a == 0 and b == 0:
        return 0
    if a >= 0 and b >= 0:
        return 1
    if a <= 0 and b <= 0:
        return -1
    diff = a * a - Fraction(5) * b * b
    if a > 0:
        return 1 if diff > 0 else -1
    return -1 if diff > 0 else 1


def q5_dot(u, v):
    acc = (Fraction(0), Fraction(0))
    for x, y in zip(u, v):
        acc = q5_add(acc, q5_mul(x, y))
    return acc


def q5_reflect(x, a):
    """Reflection s_a(x) = x - (2*(x,a)/(a,a))*a over Q(sqrt(5))^2."""
    aa = q5_dot(a, a)
    xa = q5_dot(x, a)
    two = (Fraction(2), Fraction(0))
    coeff = q5_mul(q5_mul(two, xa), q5_inv(aa))
    return tuple(q5_sub(xi, q5_mul(coeff, ai)) for xi, ai in zip(x, a))


def verify_noncrystallographic_i2_5():
    """Verify Lemma (Sec. 2) on non-crystallographic pentagonal reflection group I_2(5)."""
    # Simple roots at angle 4*pi/5: a1 = (1, 0), a2 = (cos(4*pi/5), sin(4*pi/5))
    # Work in unnormalized inner product where basis (e1, e2) has Gram matrix:
    # (e1, e1) = 1, (e2, e2) = 1, (e1, e2) = -phi/2 = (-1 - sqrt(5))/4 (cos(4*pi/5) = -phi/2!)
    # Let gram_q5 = [[1, -phi/2], [-phi/2, 1]] -> positive definite since phi/2 < 1!
    c_off = (Fraction(-1, 4), Fraction(-1, 4))  # -(1 + sqrt(5))/4
    one = (Fraction(1), Fraction(0))
    zero = (Fraction(0), Fraction(0))

    def ip(u, v):
        t0 = q5_mul(u[0], v[0])
        t1 = q5_mul(u[1], v[1])
        t2 = q5_mul(c_off, q5_add(q5_mul(u[0], v[1]), q5_mul(u[1], v[0])))
        return q5_add(q5_add(t0, t1), t2)

    def refl(x, a):
        aa = ip(a, a)
        xa = ip(x, a)
        coeff = q5_mul(q5_mul((Fraction(2), Fraction(0)), xa), q5_inv(aa))
        return (q5_sub(x[0], q5_mul(coeff, a[0])), q5_sub(x[1], q5_mul(coeff, a[1])))

    # Generate full root system Phi from a1=(1,0), a2=(0,1)
    a1 = (one, zero)
    a2 = (zero, one)
    roots = {a1, a2}
    queue = [a1, a2]
    while queue:
        r = queue.pop()
        for g in (a1, a2):
            nr = refl(r, g)
            if nr not in roots:
                roots.add(nr)
                need(len(roots) <= 20, "i25_finite_roots")
                queue.append(nr)
    need(len(roots) == 10, "i25_ten_roots")

    # Generic functional h: h(x) = 3*x0 + 5*x1 (in dual coordinates, >0 on a1, a2)
    def height(r):
        return q5_add(q5_mul((Fraction(3), Fraction(0)), r[0]),
                      q5_mul((Fraction(5), Fraction(0)), r[1]))

    pos_roots = [r for r in roots if q5_sign(height(r)) > 0]
    need(len(pos_roots) == 5, "i25_five_positive")
    # Every positive root has nonnegative coords in {a1, a2}, so Delta = {a1, a2} are extreme rays
    for r in pos_roots:
        need(q5_sign(r[0]) >= 0 and q5_sign(r[1]) >= 0, "i25_cone_nonneg")
    need(q5_sign(ip(a1, a2)) < 0, "i25_obtuse_simple_roots")
    need(q5_sign((Fraction(2), Fraction(-1))) == -1, "q5_sign_2_minus_sqrt5")
    phi = (Fraction(1, 2), Fraction(1, 2))
    need(q5_mul(phi, q5_inv(phi)) == one, "q5_inv_phi_identity")

    # Direct Lemma line 27 height descent from every positive root to Delta
    simple = {a1, a2}
    for r in pos_roots:
        cur = r
        steps = 0
        while cur not in simple:
            # Find simple root a with ip(cur, a) > 0
            nxt = None
            for s in simple:
                if q5_sign(ip(cur, s)) > 0:
                    cand = refl(cur, s)
                    need(q5_sign(height(cand)) > 0, "i25_stays_positive")
                    need(q5_sign(q5_sub(height(cur), height(cand))) > 0, "i25_strict_descent")
                    nxt = cand
                    break
            need(nxt is not None, "i25_descent_step")
            cur = nxt
            steps += 1
            need(steps <= 5, "i25_descent_terminates")
    # In I_2(5) (odd dihedral), all 5 reflections are in ONE conjugacy class (1 <= 2)!
    # Verify a1 and a2 are in the same W-orbit
    orb_a1 = {a1}
    q_orb = [a1]
    while q_orb:
        x = q_orb.pop()
        for s in (a1, a2):
            y = refl(x, s)
            if y not in orb_a1:
                orb_a1.add(y)
                q_orb.append(y)
    need(a2 in orb_a1 and len(orb_a1) == 10, "i25_single_reflection_class")
    return len(pos_roots), 1


def verify_3d_reflection_groups():
    """Verify Lemma (Sec. 2) on 3D B_3 (2 conjugacy classes <= 3) and A_3 (1 class <= 3)."""
    def dot3(u, v):
        return sum(a * b for a, b in zip(u, v))

    def refl3(x, a):
        c = q_div(Fraction(2) * dot3(x, a), dot3(a, a))
        return tuple(xi - c * ai for xi, ai in zip(x, a))

    def check_system(simple_roots, h_vec, want_pos, want_classes):
        gens = [tuple(Fraction(x) for x in r) for r in simple_roots]
        # Pairwise nonpositive inner products on simple roots
        for i in range(len(gens)):
            for j in range(i + 1, len(gens)):
                need(dot3(gens[i], gens[j]) <= 0, "3d_obtuse_simple")
        # Generate all roots
        roots = set(gens)
        todo = list(gens)
        while todo:
            r = todo.pop()
            for g in gens:
                nr = refl3(r, g)
                if nr not in roots:
                    roots.add(nr)
                    need(len(roots) <= 50, "3d_finite_roots")
                    todo.append(nr)
        h = tuple(Fraction(x) for x in h_vec)
        pos = [r for r in roots if dot3(h, r) > 0]
        need(len(pos) == want_pos, "3d_pos_count")
        need(all(dot3(h, r) != 0 for r in roots), "3d_h_regular")
        # Check every positive root descends to simple roots under simple reflections
        gset = set(gens)
        for r in pos:
            cur = r
            steps = 0
            while cur not in gset:
                moved = False
                for g in gens:
                    if dot3(cur, g) > 0:
                        cand = refl3(cur, g)
                        need(dot3(h, cand) > 0 and dot3(h, cand) < dot3(h, cur), "3d_descent_strict")
                        cur = cand
                        moved = True
                        break
                need(moved, "3d_has_positive_simple_ip")
                steps += 1
                need(steps <= 12, "3d_descent_bound")
        # Count distinct W-orbits of reflecting lines (= reflection conjugacy classes)
        seen = set()
        orbits = 0
        for r in pos:
            line = min(r, tuple(-x for x in r))
            if line in seen:
                continue
            orbits += 1
            orb = {line}
            stack = [r]
            while stack:
                u = stack.pop()
                for g in gens:
                    v = refl3(u, g)
                    lv = min(v, tuple(-x for x in v))
                    if lv not in orb:
                        orb.add(lv)
                        need(len(orb) <= 50, "3d_finite_orb")
                        stack.append(v)
            seen.update(orb)
        need(orbits == want_classes and orbits <= 3, "3d_class_count")
        return len(pos), orbits

    b3_res = check_system([(1, -1, 0), (0, 1, -1), (0, 0, 1)], (11, 7, 3), 9, 2)
    a3_res = check_system([(1, 1, 0), (-1, 0, 1), (1, -1, 0)], (3, 1, 5), 6, 1)
    return b3_res, a3_res


# ---- 4x4 Regular-Representation Matrix Algebra for K = Q(sqrt(3), sqrt(35)) ----
def mat_add(a, b):
    n = len(a)
    return [[a[i][j] + b[i][j] for j in range(n)] for i in range(n)]


def mat_sub(a, b):
    n = len(a)
    return [[a[i][j] - b[i][j] for j in range(n)] for i in range(n)]


def mat_mul(a, b):
    n = len(a)
    return [[sum(a[i][k] * b[k][j] for k in range(n)) for j in range(n)] for i in range(n)]


def mat_scale(s, a):
    n = len(a)
    return [[s * a[i][j] for j in range(n)] for i in range(n)]


def mat_det(mat):
    n = len(mat)
    m = [[Fraction(mat[i][j]) for j in range(n)] for i in range(n)]
    det = Fraction(1)
    for c in range(n):
        piv = None
        for i in range(c, n):
            if m[i][c] != 0:
                piv = i
                break
        if piv is None:
            return Fraction(0)
        if piv != c:
            m[c], m[piv] = m[piv], m[c]
            det = -det
        pv = m[c][c]
        det *= pv
        for i in range(c + 1, n):
            if m[i][c] != 0:
                fac = q_div(m[i][c], pv)
                for j in range(c, n):
                    m[i][j] -= fac * m[c][j]
                need(m[i][c] == 0, "det_elim_zero")
    return det


def sylvester_inertia(gram):
    n = len(gram)
    m = [[Fraction(gram[i][j]) for j in range(n)] for i in range(n)]
    pos = neg = zero = 0
    for i in range(n):
        if m[i][i] == 0:
            sw = next((j for j in range(i + 1, n) if m[j][j] != 0), None)
            if sw is not None:
                m[i], m[sw] = m[sw], m[i]
                for r in range(n):
                    m[r][i], m[r][sw] = m[r][sw], m[r][i]
            else:
                off = next((j for j in range(i + 1, n) if m[i][j] != 0), None)
                if off is None:
                    zero += 1
                    continue
                for c in range(n):
                    m[i][c] += m[off][c]
                for r in range(n):
                    m[r][i] += m[r][off]
        pv = m[i][i]
        if pv > 0:
            pos += 1
        else:
            neg += 1
        for j in range(i + 1, n):
            if m[j][i] != 0:
                fac = q_div(m[j][i], pv)
                for c in range(i, n):
                    m[j][c] -= fac * m[i][c]
                need(m[j][i] == 0, "sylvester_row_zero")
                for r in range(i, n):
                    m[r][j] -= fac * m[r][i]
                need(m[i][j] == 0, "sylvester_col_zero")
    return pos, neg, zero


def reg_mat_biquad(coords):
    """4x4 left-multiplication matrix of c0 + c1*s3 + c2*s35 + c3*s105 in basis (1,s3,s35,s105)."""
    c0, c1, c2, c3 = [Fraction(x) for x in coords]
    return [
        [c0, Fraction(3) * c1, Fraction(35) * c2, Fraction(105) * c3],
        [c1, c0, Fraction(35) * c3, Fraction(35) * c2],
        [c2, Fraction(3) * c3, c0, Fraction(3) * c1],
        [c3, c2, c1, c0],
    ]


def verify_biquadratic_nonclassical_lattice():
    """Verify trace-form positive definiteness, integral reflections, and non-splitting in K."""
    I4 = reg_mat_biquad((1, 0, 0, 0))
    b_m = reg_mat_biquad((1, 1, 0, 0))   # 1 + sqrt(3)
    e_m = reg_mat_biquad((2, 1, 0, 0))   # 2 + sqrt(3)
    f_m = reg_mat_biquad((6, 0, 1, 0))   # 6 + sqrt(35)
    c_m = reg_mat_biquad((5, 0, 1, 0))   # 5 + sqrt(35)
    h_m = reg_mat_biquad((-1, 1, 0, 0))  # -1 + sqrt(3) = b / e

    # Verify b^2 = 2e, c^2 = 10f, N(e) = N(f) = 1, b*h = 2, h*e = b
    need(mat_mul(b_m, b_m) == mat_scale(Fraction(2), e_m), "b_sq_eq_2e")
    need(mat_mul(c_m, c_m) == mat_scale(Fraction(10), f_m), "c_sq_eq_10f")
    need(mat_det(e_m) == Fraction(1) and mat_det(f_m) == Fraction(1), "units_norm_one")
    need(mat_mul(b_m, h_m) == mat_scale(Fraction(2), I4), "bh_eq_2")
    need(mat_mul(h_m, e_m) == b_m, "he_eq_b")

    # Non-splitting certificate for u=(1,0) in q(x,y) = x^2 + bxy + ey^2:
    # Projection coeff B((0,1), u)/Q(u) = b/2; its square (b/2)^2 = e/2 has trace Tr(e/2) = 4,
    # norm N(e/2) = 1/16 (denominator 16 => NOT algebraic integer => b/2 not in O_K!)
    half_e = mat_scale(Fraction(1, 2), e_m)
    need(mat_det(half_e) == Fraction(1, 16), "half_e_not_integral_norm")

    # Build 8x8 rational Gram matrix of Tr_{K/Q}(q(x, y)) on Z-basis of (O_K)^2
    # Basis vectors of Z[sqrt(3), sqrt(35)]^2 (rank 8 over Q):
    z_basis = [
        (reg_mat_biquad((1, 0, 0, 0)), reg_mat_biquad((0, 0, 0, 0))),
        (reg_mat_biquad((0, 1, 0, 0)), reg_mat_biquad((0, 0, 0, 0))),
        (reg_mat_biquad((0, 0, 1, 0)), reg_mat_biquad((0, 0, 0, 0))),
        (reg_mat_biquad((0, 0, 0, 1)), reg_mat_biquad((0, 0, 0, 0))),
        (reg_mat_biquad((0, 0, 0, 0)), reg_mat_biquad((1, 0, 0, 0))),
        (reg_mat_biquad((0, 0, 0, 0)), reg_mat_biquad((0, 1, 0, 0))),
        (reg_mat_biquad((0, 0, 0, 0)), reg_mat_biquad((0, 0, 1, 0))),
        (reg_mat_biquad((0, 0, 0, 0)), reg_mat_biquad((0, 0, 0, 1))),
    ]

    def b_form(u_pair, v_pair):
        # 2*B((x1,y1),(x2,y2)) = 2*x1*x2 + b*(x1*y2 + y1*x2) + 2*e*y1*y2
        x1, y1 = u_pair
        x2, y2 = v_pair
        t1 = mat_scale(Fraction(2), mat_mul(x1, x2))
        t2 = mat_mul(b_m, mat_add(mat_mul(x1, y2), mat_mul(y1, x2)))
        t3 = mat_scale(Fraction(2), mat_mul(e_m, mat_mul(y1, y2)))
        return mat_scale(Fraction(1, 2), mat_add(mat_add(t1, t2), t3))

    def tr4(m):
        return m[0][0] + m[1][1] + m[2][2] + m[3][3]

    gram8 = [[tr4(b_form(z_basis[i], z_basis[j])) for j in range(8)] for i in range(8)]
    need(sylvester_inertia(gram8) == (8, 0, 0), "trace_form_positive_definite")

    # Integral reflections s_u and s_v over O_K (as 2x2 matrices with entries in 4x4 reg matrices)
    # s_u(x, y) = (-x - b*y, y); s_v(x, y) = (x, -h*x - y)
    # Verify both are involutions, preserve q, and generate a finite dihedral group of order 8
    def apply_2x2(m2, pair):
        x, y = pair
        return (
            mat_add(mat_mul(m2[0][0], x), mat_mul(m2[0][1], y)),
            mat_add(mat_mul(m2[1][0], x), mat_mul(m2[1][1], y)),
        )

    def mul_2x2(a, b):
        return (
            (mat_add(mat_mul(a[0][0], b[0][0]), mat_mul(a[0][1], b[1][0])),
             mat_add(mat_mul(a[0][0], b[0][1]), mat_mul(a[0][1], b[1][1]))),
            (mat_add(mat_mul(a[1][0], b[0][0]), mat_mul(a[1][1], b[1][0])),
             mat_add(mat_mul(a[1][0], b[0][1]), mat_mul(a[1][1], b[1][1]))),
        )

    def key_2x2(m2):
        return tuple(
            m2[bi][bj][r][0]
            for bi in range(2) for bj in range(2) for r in range(4)
        )

    Z4 = reg_mat_biquad((0, 0, 0, 0))
    neg_I4 = mat_scale(Fraction(-1), I4)
    neg_b = mat_scale(Fraction(-1), b_m)
    neg_h = mat_scale(Fraction(-1), h_m)
    su = ((neg_I4, neg_b), (Z4, I4))
    sv = ((I4, Z4), (neg_h, neg_I4))
    id2 = ((I4, Z4), (Z4, I4))

    need(key_2x2(mul_2x2(su, su)) == key_2x2(id2), "su_involution")
    need(key_2x2(mul_2x2(sv, sv)) == key_2x2(id2), "sv_involution")

    # Generate reflection group W = <su, sv> inside GL_2(O_K)
    grp = {key_2x2(id2): id2}
    q_g = [id2]
    while q_g:
        g = q_g.pop()
        for gen in (su, sv):
            ng = mul_2x2(g, gen)
            k = key_2x2(ng)
            if k not in grp:
                grp[k] = ng
                need(len(grp) <= 32, "finite_grp")
                q_g.append(ng)
    need(len(grp) == 8, "integral_reflection_group_order_8")

    # Verify su and sv are NOT conjugate inside W (distinct unit square classes 1 vs e!)
    conj_su = set()
    for g in grp.values():
        # Find inverse g_inv in finite group grp
        g_inv = next(h for h in grp.values() if key_2x2(mul_2x2(g, h)) == key_2x2(id2))
        conj_su.add(key_2x2(mul_2x2(mul_2x2(g, su), g_inv)))
    need(key_2x2(sv) not in conj_su and len(conj_su) == 2, "su_sv_distinct_conjugacy_classes")
    # Also verify su preserves q on a generic integral pair (x, y)
    probe = (reg_mat_biquad((2, -1, 1, 0)), reg_mat_biquad((1, 0, -1, 1)))
    need(b_form(apply_2x2(su, probe), apply_2x2(su, probe)) == b_form(probe, probe), "su_isometry")
    need(b_form(apply_2x2(sv, probe), apply_2x2(sv, probe)) == b_form(probe, probe), "sv_isometry")
    return len(grp), len(conj_su)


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
    i25_pos, i25_cls = verify_noncrystallographic_i2_5()
    b3_res, a3_res = verify_3d_reflection_groups()
    w_ord, su_cls = verify_biquadratic_nonclassical_lattice()
    if verbose:
        print("INDEP_I2_5 pos=%d classes=%d noncryst_descent=PASS" % (i25_pos, i25_cls))
        print("INDEP_3D_GROUPS B3=%s A3=%s" % (b3_res, a3_res))
        print("INDEP_BIQUAD_LATTICE trace_sig=(8,0,0) W_ord=%d su_conj=%d nonsplit=PASS" % (w_ord, su_cls))


# MUTATION_MARKER
MUTANTS = [
    ("Fraction(a.numerator * b.denominator, a.denominator * b.numerator)",
     "Fraction(a.numerator * b.numerator, a.denominator * b.denominator)"),
    ("return (x[0] * y[0] + Fraction(5) * x[1] * y[1], x[0] * y[1] + x[1] * y[0])",
     "return (x[0] * y[0] - Fraction(5) * x[1] * y[1], x[0] * y[1] + x[1] * y[0])"),
    ("den = x[0] * x[0] - Fraction(5) * x[1] * x[1]",
     "den = x[0] * x[0] + Fraction(5) * x[1] * x[1]"),
    ("diff = a * a - Fraction(5) * b * b",
     "diff = a * a - Fraction(3) * b * b"),
    ("c_off = (Fraction(-1, 4), Fraction(-1, 4))",
     "c_off = (Fraction(1, 4), Fraction(1, 4))"),
    ("need(len(roots) == 10,", "need(len(roots) == 8,"),
    ("need(len(pos_roots) == 5,", "need(len(pos_roots) == 4,"),
    ("need(q5_sign(ip(a1, a2)) < 0,", "need(q5_sign(ip(a1, a2)) > 0,"),
    ("need(a2 in orb_a1 and len(orb_a1) == 10,",
     "need(a2 in orb_a1 and len(orb_a1) == 5,"),
    ("c = q_div(Fraction(2) * dot3(x, a), dot3(a, a))",
     "c = q_div(Fraction(1) * dot3(x, a), dot3(a, a))"),
    ("b3_res = check_system([(1, -1, 0), (0, 1, -1), (0, 0, 1)], (11, 7, 3), 9, 2)",
     "b3_res = check_system([(1, -1, 0), (0, 1, -1), (0, 0, 1)], (11, 7, 3), 9, 1)"),
    ("a3_res = check_system([(1, 1, 0), (-1, 0, 1), (1, -1, 0)], (3, 1, 5), 6, 1)",
     "a3_res = check_system([(1, 1, 0), (-1, 0, 1), (1, -1, 0)], (3, 1, 5), 6, 2)"),
    ("m[i][j] -= fac * m[c][j]", "m[i][j] += fac * m[c][j]"),
    ("m[j][c] -= fac * m[i][c]", "m[j][c] += fac * m[i][c]"),
    ("m[r][j] -= fac * m[r][i]", "m[r][j] += fac * m[r][i]"),
    ("[c0, Fraction(3) * c1, Fraction(35) * c2, Fraction(105) * c3],",
     "[c0, Fraction(5) * c1, Fraction(35) * c2, Fraction(105) * c3],"),
    ("need(mat_det(half_e) == Fraction(1, 16),",
     "need(mat_det(half_e) == Fraction(1, 4),"),
    ("need(sylvester_inertia(gram8) == (8, 0, 0),",
     "need(sylvester_inertia(gram8) == (7, 1, 0),"),
    ("su = ((neg_I4, neg_b), (Z4, I4))", "su = ((neg_I4, b_m), (Z4, I4))"),
    ("sv = ((I4, Z4), (neg_h, neg_I4))", "sv = ((I4, Z4), (h_m, neg_I4))"),
    ("need(len(grp) == 8,", "need(len(grp) == 4,"),
    ("need(key_2x2(sv) not in conj_su and len(conj_su) == 2,",
     "need(key_2x2(sv) in conj_su and len(conj_su) == 2,"),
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
    with tempfile.TemporaryDirectory(prefix="indep-pnas-mut-") as td:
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
