"""Independent symbolic multivariate polynomial verifier for polynomial reciprocal complements."""
import ast
from fractions import Fraction
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")

SPEC = {
    "shear_n2_deg": 7,  # mut_01
    "shear_n2_lead": -5,  # mut_02
    "shear_n3_deg": 23,  # mut_03
    "shear_n3_lead": 7,  # mut_04
    "shear_n4_deg": 14,  # mut_05
    "shear_n4_lead": -3,  # mut_06
    "roundtrip_ok": 1,  # mut_07
    "collision_deg": 0,  # mut_08
    "unit_m2_ok": 1,  # mut_09
    "unit_m3_ok": 1,  # mut_10
    "egypt_cases": 5,  # mut_11
    "egypt_min_terms": 2,  # mut_12
    "w2_escape_val": 4,  # mut_13
    "w2_cand1_val": 5,  # mut_14
    "w2_cand2_val": 6,  # mut_15
    "w2_gap": 1,  # mut_16
    "w3_escape_val": 9,  # mut_17
    "w3_cand_val": 13,  # mut_18
    "w3_gap": 4,  # mut_19
    "frac_scale_val": 8,  # mut_20
    "frac_cand_val": 10,  # mut_21
    "s_unit_val": 0,  # mut_22
}

MUTATION_DELTAS = (
    ("shear_n2_deg", "7", "8"),
    ("shear_n2_lead", "-5", "5"),
    ("shear_n3_deg", "23", "22"),
    ("shear_n3_lead", "7", "6"),
    ("shear_n4_deg", "14", "13"),
    ("shear_n4_lead", "-3", "3"),
    ("roundtrip_ok", "1", "0"),
    ("collision_deg", "0", "1"),
    ("unit_m2_ok", "1", "0"),
    ("unit_m3_ok", "1", "0"),
    ("egypt_cases", "5", "4"),
    ("egypt_min_terms", "2", "10"),
    ("w2_escape_val", "4", "5"),
    ("w2_cand1_val", "5", "4"),
    ("w2_cand2_val", "6", "5"),
    ("w2_gap", "1", "2"),
    ("w3_escape_val", "9", "8"),
    ("w3_cand_val", "13", "12"),
    ("w3_gap", "4", "3"),
    ("frac_scale_val", "8", "7"),
    ("frac_cand_val", "10", "8"),
    ("s_unit_val", "0", "1"),
)


def fail_if(cond, code):
    if cond:
        raise ValueError(code)


# --- Exact sparse multivariate polynomials over Q: dict[tuple[int, ...], Fraction] ---


def mp_clean(poly):
    return {e: c for e, c in poly.items() if c != 0}


def mp_const(nvars, val):
    c = Fraction(val, 1)
    return {(0,) * nvars: c} if c != 0 else {}


def mp_var(nvars, idx, coeff=1):
    e = [0] * nvars
    e[idx] = 1
    return {tuple(e): Fraction(coeff, 1)}


def mp_add(p, q):
    out = dict(p)
    for e, c in q.items():
        nc = out.get(e, Fraction(0, 1)) + c
        if nc == 0:
            out.pop(e, None)
        else:
            out[e] = nc
    return out


def mp_neg(p):
    return {e: -c for e, c in p.items()}


def mp_sub(p, q):
    return mp_add(p, mp_neg(q))


def mp_mul(p, q):
    if not p or not q:
        return {}
    out = {}
    for e1, c1 in p.items():
        for e2, c2 in q.items():
            e = tuple(a + b for a, b in zip(e1, e2))
            nc = out.get(e, Fraction(0, 1)) + c1 * c2
            if nc == 0:
                out.pop(e, None)
            else:
                out[e] = nc
    return out


def mp_pow(p, exp, nvars):
    acc = mp_const(nvars, 1)
    base = p
    k = exp
    while k > 0:
        if k & 1:
            acc = mp_mul(acc, base)
        k >>= 1
        if k:
            base = mp_mul(base, base)
    return acc


def mp_subst(poly, images, nvars):
    # Substitute variable i -> images[i] (multivariate polynomials in nvars variables).
    out = {}
    for exps, coeff in poly.items():
        term = mp_const(nvars, 1)
        term = {e: c * coeff for e, c in term.items()}
        for idx, e_i in enumerate(exps):
            if e_i:
                term = mp_mul(term, mp_pow(images[idx], e_i, nvars))
        out = mp_add(out, term)
    return out


def mp_deg_var0(poly):
    # Degree in variable 0 (t) when poly is viewed in Q[u_2,...,u_n][t].
    if not poly:
        return -1
    return max(e[0] for e in poly)


def mp_lead_coeff_var0(poly):
    # Leading coefficient in Q[u_2,...,u_n] (dict of remaining exponents -> Fraction).
    d = mp_deg_var0(poly)
    fail_if(d < 0, "ZERO_POLY_LEAD")
    out = {}
    for e, c in poly.items():
        if e[0] == d:
            out[e[1:]] = c
    return mp_clean(out)


def mp_total_deg(poly):
    if not poly:
        return -1
    return max(sum(e) for e in poly)


# --- Exact rational functions over Q[x_1,...,x_n]: pair (num, den) with den != 0 ---


def rf_eq(r1, r2):
    n1, d1 = r1
    n2, d2 = r2
    fail_if((not d1) or (not d2), "RF_ZERO_DEN")
    return mp_mul(n1, d2) == mp_mul(n2, d1)


def rf_add(r1, r2):
    n1, d1 = r1
    n2, d2 = r2
    return (mp_add(mp_mul(n1, d2), mp_mul(n2, d1)), mp_mul(d1, d2))


def rf_sub(r1, r2):
    n1, d1 = r1
    n2, d2 = r2
    return (mp_sub(mp_mul(n1, d2), mp_mul(n2, d1)), mp_mul(d1, d2))


def rf_mul(r1, r2):
    return (mp_mul(r1[0], r2[0]), mp_mul(r1[1], r2[1]))


def rf_inv(r):
    fail_if(not r[0], "RF_INV_ZERO")
    return (r[1], r[0])


def val_t(r):
    # Degree-at-infinity valuation v(num/den) = deg_t(den) - deg_t(num) in L(t).
    n, d = r
    fail_if((not n) or (not d), "VAL_ZERO")
    return mp_deg_var0(d) - mp_deg_var0(n)


# --- Audit 1: Unspecialized symbolic triangular coordinate shears for n = 2, 3, 4 ---


def audit_symbolic_shears():
    # n = 2, B = 3: f(x1,x2) = -5*x1*x2^2 + 4*x1^2*x2 + 2*x2 - 1
    # Weights base 3: (1,2)->1+6=7 (lead -5), (2,1)->2+3=5, (0,1)->3, (0,0)->0
    f2 = {
        (1, 2): Fraction(-5, 1),
        (2, 1): Fraction(4, 1),
        (0, 1): Fraction(2, 1),
        (0, 0): Fraction(-1, 1),
    }
    b2 = 3
    fwd2 = [mp_var(2, 0), mp_add(mp_var(2, 1), mp_pow(mp_var(2, 0), b2, 2))]
    inv2 = [mp_var(2, 0), mp_sub(mp_var(2, 1), mp_pow(mp_var(2, 0), b2, 2))]
    s2 = mp_subst(f2, fwd2, 2)
    fail_if(mp_deg_var0(s2) != SPEC["shear_n2_deg"], "SHEAR_N2_DEG")
    lc2 = mp_lead_coeff_var0(s2)
    fail_if(lc2 != {(0,): Fraction(SPEC["shear_n2_lead"], 1)}, "SHEAR_N2_LEAD")
    rt2 = mp_subst(s2, inv2, 2)
    fail_if((rt2 == f2) != (SPEC["roundtrip_ok"] == 1), "SHEAR_N2_RT")

    # n = 3, B = 3: f3 has max exponents <= 2 -> weights base 3 unique
    # (2,1,2) -> 2 + 3 + 18 = 23 (lead 7); (1,2,1) -> 1 + 6 + 9 = 16; (2,2,0) -> 8
    f3 = {
        (2, 1, 2): Fraction(7, 1),
        (1, 2, 1): Fraction(-9, 1),
        (2, 2, 0): Fraction(3, 1),
        (0, 0, 1): Fraction(-2, 1),
    }
    b3 = 3
    t3 = mp_var(3, 0)
    fwd3 = [
        t3,
        mp_add(mp_var(3, 1), mp_pow(t3, b3, 3)),
        mp_add(mp_var(3, 2), mp_pow(t3, b3 * b3, 3)),
    ]
    inv3 = [
        t3,
        mp_sub(mp_var(3, 1), mp_pow(t3, b3, 3)),
        mp_sub(mp_var(3, 2), mp_pow(t3, b3 * b3, 3)),
    ]
    s3 = mp_subst(f3, fwd3, 3)
    fail_if(mp_deg_var0(s3) != SPEC["shear_n3_deg"], "SHEAR_N3_DEG")
    lc3 = mp_lead_coeff_var0(s3)
    fail_if(lc3 != {(0, 0): Fraction(SPEC["shear_n3_lead"], 1)}, "SHEAR_N3_LEAD")
    fail_if(mp_subst(s3, inv3, 3) != f3, "SHEAR_N3_RT")

    # n = 4, B = 2: max exponent 1 -> (0,1,1,1) weight 0+2+4+8=14 (lead -3), (1,0,1,1) weight 1+0+4+8=13
    f4 = {
        (0, 1, 1, 1): Fraction(-3, 1),
        (1, 0, 1, 1): Fraction(5, 1),
        (1, 1, 0, 1): Fraction(2, 1),
    }
    b4 = 2
    t4 = mp_var(4, 0)
    fwd4 = [
        t4,
        mp_add(mp_var(4, 1), mp_pow(t4, b4, 4)),
        mp_add(mp_var(4, 2), mp_pow(t4, b4 * b4, 4)),
        mp_add(mp_var(4, 3), mp_pow(t4, b4 * b4 * b4, 4)),
    ]
    inv4 = [
        t4,
        mp_sub(mp_var(4, 1), mp_pow(t4, b4, 4)),
        mp_sub(mp_var(4, 2), mp_pow(t4, b4 * b4, 4)),
        mp_sub(mp_var(4, 3), mp_pow(t4, b4 * b4 * b4, 4)),
    ]
    s4 = mp_subst(f4, fwd4, 4)
    fail_if(mp_deg_var0(s4) != SPEC["shear_n4_deg"], "SHEAR_N4_DEG")
    lc4 = mp_lead_coeff_var0(s4)
    fail_if(lc4 != {(0, 0, 0): Fraction(SPEC["shear_n4_lead"], 1)}, "SHEAR_N4_LEAD")
    fail_if(mp_subst(s4, inv4, 4) != f4, "SHEAR_N4_RT")

    # Insufficient base B=2 collision counterexample: f = x2 - x1^2 becomes u2 (deg_t = 0!)
    f_col = {(0, 1): Fraction(1, 1), (2, 0): Fraction(-1, 1)}
    fwd_col = [mp_var(2, 0), mp_add(mp_var(2, 1), mp_pow(mp_var(2, 0), 2, 2))]
    s_col = mp_subst(f_col, fwd_col, 2)
    fail_if(mp_deg_var0(s_col) != SPEC["collision_deg"], "SHEAR_COLLISION_DEG")
    return 3


# --- Audit 2: Symbolic descending-induction unit inversion in Q(x1, x2) ---


def audit_symbolic_unit_descent():
    n = 2
    one = mp_const(n, 1)
    x1 = mp_var(n, 0)
    x2 = mp_var(n, 1)
    f1 = mp_add(x1, one)
    f2 = mp_sub(x2, mp_const(n, 2))
    f3 = mp_add(mp_mul(x1, x2), mp_sub(x1, one))

    for fs, flag_key in (((f1, f2), "unit_m2_ok"), ((f1, f2, f3), "unit_m3_ok")):
        zs = [(one, f) for f in fs]
        h = (one, one)
        for z in zs:
            h = rf_add(h, z)
        # Build P_j = prod_{i<=j} z_i
        ps = [(one, one)]
        for z in zs:
            ps.append(rf_mul(ps[-1], z))
        # Starting polynomial D = prod f_i + sum_i prod_{k!=i} f_k; verify P_m / H = 1 / D
        prod_all = one
        for f in fs:
            prod_all = mp_mul(prod_all, f)
        d_poly = prod_all
        for i in range(len(fs)):
            sub_prod = one
            for k, f in enumerate(fs):
                if k != i:
                    sub_prod = mp_mul(sub_prod, f)
            d_poly = mp_add(d_poly, sub_prod)
        fail_if(mp_total_deg(d_poly) != sum(mp_total_deg(f) for f in fs), "UNIT_D_DEG")
        pm_over_h = rf_mul(ps[-1], rf_inv(h))
        fail_if(not rf_eq(pm_over_h, (one, d_poly)), "UNIT_PM_OVER_H")
        # Verify descending identity (H - z_j) * (P_{j-1} / H) == P_{j-1} - P_j / H
        for j in range(len(fs), 0, -1):
            lhs = rf_mul(rf_sub(h, zs[j - 1]), rf_mul(ps[j - 1], rf_inv(h)))
            rhs = rf_sub(ps[j - 1], rf_mul(ps[j], rf_inv(h)))
            fail_if(not rf_eq(lhs, rhs), "UNIT_DESCENT_STEP")
        fail_if(SPEC[flag_key] != 1, "UNIT_FLAG_" + flag_key)
    return 2


# --- Audit 3: Symbolic Euclidean Egyptian decomposition in L[t], L = Q(u) ---


def poly_u_clean(a):
    out = list(a)
    while out and out[-1] == 0:
        out.pop()
    return tuple(out)


def poly_u_add(a, b):
    n = max(len(a), len(b))
    out = [Fraction(0, 1)] * n
    for i, c in enumerate(a):
        out[i] += c
    for i, c in enumerate(b):
        out[i] += c
    return poly_u_clean(out)


def poly_u_mul(a, b):
    if not a or not b:
        return ()
    out = [Fraction(0, 1)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return poly_u_clean(out)


def poly_u_neg(a):
    return tuple(-c for c in a)


def poly_u_divmod(a, b):
    fail_if(not b, "PU_DIV_ZERO")
    q = ()
    r = poly_u_clean(a)
    lb = b[-1]
    inv_lb = Fraction(lb.denominator, lb.numerator)
    while r and len(r) >= len(b):
        sh = len(r) - len(b)
        c = r[-1] * inv_lb
        term = (Fraction(0, 1),) * sh + (c,)
        q = poly_u_add(q, term)
        r = poly_u_add(r, poly_u_neg(poly_u_mul(b, term)))
    return q, r


def poly_u_gcd(a, b):
    x = poly_u_clean(a)
    y = poly_u_clean(b)
    while y:
        _, r = poly_u_divmod(x, y)
        x, y = y, r
    if not x:
        return (Fraction(1, 1),)
    lead = x[-1]
    inv_l = Fraction(lead.denominator, lead.numerator)
    return tuple(c * inv_l for c in x)


def q_u_clean(num, den):
    fail_if(not den, "QU_ZERO_DEN")
    num = poly_u_clean(num)
    den = poly_u_clean(den)
    if not num:
        return ((), (Fraction(1, 1),))
    g = poly_u_gcd(num, den)
    if len(g) > 1:
        num, rem1 = poly_u_divmod(num, g)
        den, rem2 = poly_u_divmod(den, g)
        fail_if(bool(rem1) or bool(rem2), "QU_GCD_REM")
    lead = den[-1]
    inv_lead = Fraction(lead.denominator, lead.numerator)
    return (tuple(c * inv_lead for c in num), tuple(c * inv_lead for c in den))


def q_u_add(x, y):
    return q_u_clean(poly_u_add(poly_u_mul(x[0], y[1]), poly_u_mul(y[0], x[1])), poly_u_mul(x[1], y[1]))


def q_u_neg(x):
    return (poly_u_neg(x[0]), x[1])


def q_u_mul(x, y):
    return q_u_clean(poly_u_mul(x[0], y[0]), poly_u_mul(x[1], y[1]))


def q_u_inv(x):
    fail_if(not x[0], "QU_INV_ZERO")
    return q_u_clean(x[1], x[0])


def q_u_zero(x):
    return not x[0]


def lt_clean(p):
    out = list(p)
    while out and q_u_zero(out[-1]):
        out.pop()
    return tuple(out)


def lt_add(p, q):
    z = ((), (Fraction(1, 1),))
    n = max(len(p), len(q))
    out = [z] * n
    for i, c in enumerate(p):
        out[i] = q_u_add(out[i], c)
    for i, c in enumerate(q):
        out[i] = q_u_add(out[i], c)
    return lt_clean(out)


def lt_neg(p):
    return tuple(q_u_neg(c) for c in p)


def lt_mul(p, q):
    if not p or not q:
        return ()
    z = ((), (Fraction(1, 1),))
    out = [z] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            out[i + j] = q_u_add(out[i + j], q_u_mul(x, y))
    return lt_clean(out)


def lt_divmod(h, g):
    fail_if(not g, "LT_DIV_ZERO")
    z = ((), (Fraction(1, 1),))
    q = ()
    r = h
    inv_lc = q_u_inv(g[-1])
    while r and len(r) >= len(g):
        shift = len(r) - len(g)
        coeff = q_u_mul(r[-1], inv_lc)
        term = (z,) * shift + (coeff,)
        q = lt_add(q, term)
        old_len = len(r)
        r = lt_add(r, lt_neg(lt_mul(g, term)))
        fail_if(len(r) >= old_len, "LT_NO_DESCENT")
    return q, r


def lt_egypt(g, h):
    if not g:
        return []
    if len(g) == 1:
        # g[0] / h = 1 / (g[0]^{-1} * h)
        return [(1, lt_mul((q_u_inv(g[0]),), h))]
    q, r = lt_divmod(h, g)
    fail_if(not q, "LT_ZERO_Q")
    sub = lt_egypt(r, lt_mul(q, h))
    return [(1, q)] + [(-sgn, den) for sgn, den in sub]


def lt_eq(p, q):
    if len(p) != len(q):
        return False
    for a, b in zip(p, q):
        if poly_u_mul(a[0], b[1]) != poly_u_mul(b[0], a[1]):
            return False
    return True


def audit_symbolic_egypt():
    # Coefficients in L = Q(u): u_el = ((0,1), (1,)), one_el = ((1,), (1,))
    f0 = Fraction(0, 1)
    f1 = Fraction(1, 1)
    f2 = Fraction(2, 1)
    one_u = ((f1,), (f1,))
    u_el = ((f0, f1), (f1,))
    u_plus_1 = ((f1, f1), (f1,))
    u2_minus_1 = ((Fraction(-1, 1), f0, f1), (f1,))
    inv_u = ((f1,), (f0, f1))

    cases = (
        ((u_el, one_u), (one_u, u_plus_1, one_u)),
        ((one_u, u_plus_1), (u_el, one_u, u_el)),
        ((inv_u, u_el), (u2_minus_1, one_u, u_plus_1)),
        ((one_u, u_el), (u_plus_1, u_el, one_u)),
        ((u_plus_1, one_u), (one_u, u_el, u_plus_1)),
    )
    checked = 0
    min_terms = 999
    for g, h in cases:
        fail_if(len(g) > len(h), "EGYPT_BAD_DEG")
        terms = lt_egypt(g, h)
        if len(terms) < min_terms:
            min_terms = len(terms)
        # Recombine sum sgn / den_k == g / h in L(t)
        num = ()
        den = (one_u,)
        for sgn, d in terms:
            fail_if(not d, "EGYPT_ZERO_TERM")
            sgn_poly = (one_u,) if sgn == 1 else (q_u_neg(one_u),)
            num = lt_add(lt_mul(num, d), lt_mul(sgn_poly, den))
            den = lt_mul(den, d)
        fail_if(not lt_eq(lt_mul(g, den), lt_mul(num, h)), "EGYPT_SUM_MISMATCH")
        checked += 1
    fail_if(checked != SPEC["egypt_cases"], "EGYPT_COUNT")
    fail_if(min_terms < SPEC["egypt_min_terms"], "EGYPT_MIN_TERMS")
    return checked


# --- Audit 4: Symbolic escape-element certificates (2-ideal, 3-ideal, and fractional reduction) ---


def audit_symbolic_escape_witnesses():
    # 2-ideal case in Q[t, u]: x1 = t, x2 = u + t^4 (B = 4)
    # a1 = 1/x1, a2 = 1/x2; candidates c1 = 1/(x1*x2), c2 = 1/(x1^2*x2) + 1/(x1*x2^2)
    n2 = 2
    one2 = mp_const(n2, 1)
    t = mp_var(n2, 0)
    u = mp_var(n2, 1)
    x1 = t
    x2 = mp_add(u, mp_pow(t, 4, n2))
    a1 = (one2, x1)
    a2 = (one2, x2)
    c1 = (one2, mp_mul(x1, x2))
    c2 = rf_add((one2, mp_mul(mp_pow(x1, 2, n2), x2)), (one2, mp_mul(x1, mp_pow(x2, 2, n2))))
    # Escape element c = s * a2 with s = 1/u in S (so v(s) = 0)
    s_elem = (one2, u)
    fail_if(val_t(s_elem) != SPEC["s_unit_val"], "W2_S_VAL")
    esc = rf_mul(s_elem, a2)
    # Check c / a1 == (1/u - 1/x2) * (1/t^3) explicitly in R
    quot_a1 = rf_mul(esc, rf_inv(a1))
    explicit_r = rf_mul(rf_sub((one2, u), (one2, x2)), (one2, mp_pow(t, 3, n2)))
    fail_if(not rf_eq(quot_a1, explicit_r), "W2_MEMB_A1")
    fail_if(not rf_eq(rf_mul(esc, rf_inv(a2)), s_elem), "W2_MEMB_A2")
    ve = val_t(esc)
    vc1 = val_t(c1)
    vc2 = val_t(c2)
    fail_if(ve != SPEC["w2_escape_val"], "W2_VAL_ESC")
    fail_if(vc1 != SPEC["w2_cand1_val"], "W2_VAL_C1")
    fail_if(vc2 != SPEC["w2_cand2_val"], "W2_VAL_C2")
    fail_if(min(vc1, vc2) - ve != SPEC["w2_gap"], "W2_GAP")

    # Fractional principal ideal reduction check: a1_f = x2/x1, a2_f = x1/x2
    # Multiply by common nonzero denominator d = 1/(x1*x2) in R -> a1_int = 1/x1^2, a2_int = 1/x2^2
    # Candidate in integral intersection: c_int = 1/(x1^2 * x2^2) has v = 2 + 8 = 10;
    # Escape element c_esc = (1/u^2) * (1/x2^2) has v = 8 < 10 and c_esc / (1/x1^2) = x1^2 / (u^2 x2^2)
    # = ((1/u - 1/x2) / t^3)^2 in R!
    a1_int = (one2, mp_pow(x1, 2, n2))
    a2_int = (one2, mp_pow(x2, 2, n2))
    c_int = (one2, mp_mul(mp_pow(x1, 2, n2), mp_pow(x2, 2, n2)))
    esc_f = (one2, mp_mul(mp_pow(u, 2, n2), mp_pow(x2, 2, n2)))
    quot_f1 = rf_mul(esc_f, rf_inv(a1_int))
    fail_if(not rf_eq(quot_f1, rf_mul(explicit_r, explicit_r)), "FRAC_MEMB_A1")
    fail_if(val_t(esc_f) != SPEC["frac_scale_val"], "FRAC_ESC_VAL")
    fail_if(val_t(c_int) != SPEC["frac_cand_val"], "FRAC_CAND_VAL")

    # 3-ideal case in Q[t, u2, u3] with B = 3: x1 = t, x2 = u2 + t^3, x3 = u3 + t^9
    n3 = 3
    one3 = mp_const(n3, 1)
    t3 = mp_var(n3, 0)
    u2 = mp_var(n3, 1)
    u3 = mp_var(n3, 2)
    y1 = t3
    y2 = mp_add(u2, mp_pow(t3, 3, n3))
    y3 = mp_add(u3, mp_pow(t3, 9, n3))
    # Escape element c3 = 1 / (u2 * u3 * y3), v(c3) = 9; candidate 1/(y1*y2*y3) has v = 1+3+9 = 13
    c3_esc = (one3, mp_mul(mp_mul(u2, u3), y3))
    c3_cand = (one3, mp_mul(mp_mul(y1, y2), y3))
    # Verify c3_esc / (1/y1) = (1/u3 - 1/y3) / (u2 * t^8) in R
    r_y1 = rf_mul(rf_sub((one3, u3), (one3, y3)), (one3, mp_mul(u2, mp_pow(t3, 8, n3))))
    fail_if(not rf_eq(rf_mul(c3_esc, (y1, one3)), r_y1), "W3_MEMB_Y1")
    # Verify c3_esc / (1/y2) = 1/(u3*y3) + (1/u3 - 1/y3)/(u2*t^6) in R
    r_y2 = rf_add(
        (one3, mp_mul(u3, y3)),
        rf_mul(rf_sub((one3, u3), (one3, y3)), (one3, mp_mul(u2, mp_pow(t3, 6, n3)))),
    )
    fail_if(not rf_eq(rf_mul(c3_esc, (y2, one3)), r_y2), "W3_MEMB_Y2")
    # Verify c3_esc / (1/y3) = 1/(u2*u3) in R
    fail_if(not rf_eq(rf_mul(c3_esc, (y3, one3)), (one3, mp_mul(u2, u3))), "W3_MEMB_Y3")
    v3e = val_t(c3_esc)
    v3c = val_t(c3_cand)
    fail_if(v3e != SPEC["w3_escape_val"], "W3_VAL_ESC")
    fail_if(v3c != SPEC["w3_cand_val"], "W3_VAL_CAND")
    fail_if(v3c - v3e != SPEC["w3_gap"], "W3_GAP")
    return 3


def verify_all():
    s = audit_symbolic_shears()
    u = audit_symbolic_unit_descent()
    e = audit_symbolic_egypt()
    w = audit_symbolic_escape_witnesses()
    return s, u, e, w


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
    print("independent symbolic single-line mutants killed:", killed)


def main():
    if sys.argv[1:] == ["--mutate"]:
        run_mutations()
        return
    fail_if(bool(sys.argv[1:]), "BAD_ARGS")
    s, u, e, w = verify_all()
    print("independent_ok: shears=%d unit_descents=%d egypt_cases=%d witnesses=%d" % (s, u, e, w))


if __name__ == "__main__":
    try:
        main()
    except ValueError as err:
        print("REJECT", err)
        sys.exit(3)
