"""Independent exact verifier for ICM 2026 Zhuang Q5.3 disproof (6D biquadratic & 3D CLPP quartic)."""
import os
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from operator import truediv as divide


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


# Exact biquadratic arithmetic in Q(sqrt(13), sqrt(33)) with basis (1, s13, s33, s429)
def bq_add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def bq_sub(x, y):
    return tuple(a - b for a, b in zip(x, y))


def bq_mul(x, y):
    a0, a1, a2, a3 = x
    b0, b1, b2, b3 = y
    c0 = a0 * b0 + 13 * a1 * b1 + 33 * a2 * b2 + 429 * a3 * b3
    c1 = a0 * b1 + a1 * b0 + 33 * (a2 * b3 + a3 * b2)
    c2 = a0 * b2 + a2 * b0 + 13 * (a1 * b3 + a3 * b1)
    c3 = a0 * b3 + a3 * b0 + a1 * b2 + a2 * b1
    return (c0, c1, c2, c3)


def bq_scale(c, x):
    return tuple(c * a for a in x)


def bq_inv(x):
    # Invert in Q(sqrt(13), sqrt(33)) via norm chain to Q(sqrt(13)) then Q
    a0, a1, a2, a3 = x
    conj_33 = (a0, a1, -a2, -a3)
    p = bq_mul(x, conj_33)
    require(p[2] == 0 and p[3] == 0, "norm_in_q13")
    conj_13 = (p[0], -p[1], Q(0), Q(0))
    n_val = bq_mul(p, conj_13)
    require(n_val[1] == 0 and n_val[2] == 0 and n_val[3] == 0 and n_val[0] != 0, "nonzero_norm")
    num = bq_mul(conj_33, conj_13)
    return tuple(divide(u, n_val[0]) for u in num)


def bq_eval_poly(coeffs, x):
    # coeffs in descending degree order
    acc = (Q(0), Q(0), Q(0), Q(0))
    for c in coeffs:
        acc = bq_add(bq_mul(acc, x), (Q(c), Q(0), Q(0), Q(0)))
    return acc


def bq_poly_mul_linear(poly, root):
    # Multiply polynomial (descending coeffs in bq) by (T - root)
    zero = (Q(0), Q(0), Q(0), Q(0))
    neg_r = bq_scale(Q(-1), root)
    out = [zero] * (len(poly) + 1)
    for i, c in enumerate(poly):
        out[i] = bq_add(out[i], c)
        out[i + 1] = bq_add(out[i + 1], bq_mul(c, neg_r))
    return out


def fan_vol_bq(verts, a_bq):
    # Sum det(P, Q) over ((1 + a*(u+v))*(1 + a*(s+t))) for CCW moment polygon verts
    one = (Q(1), Q(0), Q(0), Q(0))
    tot = (Q(0), Q(0), Q(0), Q(0))
    n = len(verts)
    for i in range(n):
        u, v = verts[i]
        s, t = verts[(i + 1) % n]
        det_pq = Q(u * t - v * s)
        require(det_pq > 0, "ccw_det")
        d1 = bq_add(one, bq_scale(Q(u + v), a_bq))
        d2 = bq_add(one, bq_scale(Q(s + t), a_bq))
        term = bq_scale(det_pq, bq_inv(bq_mul(d1, d2)))
        tot = bq_add(tot, term)
    return tot


def poly_mod7_div(a, b):
    # Polynomial division in F_7[T], descending coeffs
    rem = [c % 7 for c in a]
    deg_b = len(b) - 1
    inv_lb = pow(b[0] % 7, 5, 7)
    for i in range(len(rem) - deg_b):
        coef = (rem[i] * inv_lb) % 7
        if coef:
            for j in range(len(b)):
                rem[i + j] = (rem[i + j] - coef * b[j]) % 7
    return rem[-deg_b:]


def check_core():
    # 1) Triangulation-derived volumes f(a) and g(b) on P1 (Bl_p P^2) and P2 (Bl_p(P^1 x P^1))
    p1 = [(-1, 0), (0, -1), (2, -1), (-1, 2)]
    p2 = [(-1, 0), (0, -1), (1, -1), (1, 1), (-1, 1)]

    # Verify closed-form rational expressions at rational test points
    for r in (Q(-1, 4), Q(0), Q(1, 5), Q(1, 3)):
        r_bq = (r, Q(0), Q(0), Q(0))
        f_tri = fan_vol_bq(p1, r_bq)[0]
        f_cf = divide(4 * (2 - r), pow(1 - r * r, 2))
        require(f_tri == f_cf, "f_closed_form")
        g_tri = fan_vol_bq(p2, r_bq)[0]
        g_cf = divide(7 - 4 * r, pow(1 - r, 2) * (1 + 2 * r))
        require(g_tri == g_cf, "g_closed_form")

    # 2) Exact minimizers a = (4 - sqrt(13)) over 3 and b = (19 - 3*sqrt(33)) over 16
    a_bq = (Q(4, 3), Q(-1, 3), Q(0), Q(0))
    b_bq = (Q(19, 16), Q(0), Q(-3, 16), Q(0))
    zero = (Q(0), Q(0), Q(0), Q(0))
    require(bq_eval_poly([3, -8, 1], a_bq) == zero, "a_crit_eq")
    require(bq_eval_poly([8, -19, 2], b_bq) == zero, "b_crit_eq")
    # Domain inequalities: -1 < a < 1 (since 3 < sqrt(13) < 4) and -1 over 2 < b < 1 (since 5 < sqrt(33) < 6)
    require(9 < 13 < 16 and 25 < 33 < 36, "root_brackets")

    f_val = fan_vol_bq(p1, a_bq)
    g_val = fan_vol_bq(p2, b_bq)
    require(f_val == (Q(46, 12), Q(13, 12), Q(0), Q(0)), "f_exact")
    require(g_val == (Q(59, 18), Q(0), Q(11, 18), Q(0)), "g_exact")
    require(bq_eval_poly([48, -368, -27], f_val) == zero, "f_minpoly")
    require(bq_eval_poly([81, -531, -128], g_val) == zero, "g_minpoly")

    # 3) Product volume V = 64 * F * G, rational rank 3 vs algebraic degree 4
    v_val = bq_scale(Q(64), bq_mul(f_val, g_val))
    want_v = (Q(8 * 2714, 27), Q(8 * 767, 27), Q(8 * 506, 27), Q(8 * 143, 27))
    require(v_val == want_v, "v_exact")

    # Value group Q-span of (1, a, b) has zero sqrt(429) component -> exact dimension 3
    basis_rows = [
        (Q(1), Q(0), Q(0), Q(0)),
        a_bq,
        b_bq,
    ]
    require(all(row[3] == 0 for row in basis_rows), "rat_rank_no_429")
    # Linear independence of (1, a, b) via nonzero 3x3 determinant on first 3 coords
    det3 = basis_rows[1][1] * basis_rows[2][2] - basis_rows[1][2] * basis_rows[2][1]
    require(det3 != 0, "rat_rank_is_3")

    # Four distinct Galois conjugates and exact primitive quartic minimal polynomial
    conjs = [
        (v_val[0], s1 * v_val[1], s2 * v_val[2], s1 * s2 * v_val[3])
        for s1 in (1, -1)
        for s2 in (1, -1)
    ]
    require(len(set(conjs)) == 4, "four_distinct_conjs")
    poly = [(Q(1), Q(0), Q(0), Q(0))]
    for c in conjs:
        poly = bq_poly_mul_linear(poly, c)
    for coef in poly:
        require(coef[1] == 0 and coef[2] == 0 and coef[3] == 0, "rational_quartic")
    int_poly = [int(c[0] * 729) for c in poly]
    require(int_poly == [729, -2344896, -354838784, -8537505792, 9663676416], "v_minpoly")

    # 4) Prior-literature 3D CLPP L^{1,5,2} quartic & F_7 irreducibility certificate (7 roots + 49 quadratics)
    clpp = [177147, 157464, -35325, -5598, -40]
    inv_lead = pow(clpp[0] % 7, 5, 7)
    monic7 = [(c * inv_lead) % 7 for c in clpp]
    require(monic7 == [1, 4, 5, 6, 6], "clpp_mod7")
    for x in range(7):
        val = (pow(x, 4) + 4 * pow(x, 3) + 5 * pow(x, 2) + 6 * x + 6) % 7
        require(val != 0, "clpp_no_root_mod7")
    for c1 in range(7):
        for c0 in range(7):
            rem = poly_mod7_div(monic7, [1, c1, c0])
            require(any(r != 0 for r in rem), "clpp_no_quad_mod7")
    return 3, 4, 49


MUTANTS = [
    ("a_bq = (Q(4, 3), Q(-1, 3), Q(0), Q(0))", "a_bq = (Q(4, 3), Q(1, 3), Q(0), Q(0))"),
    ("v_val = bq_scale(Q(64), bq_mul(f_val, g_val))", "v_val = bq_scale(Q(32), bq_mul(f_val, g_val))"),
    ("require(len(set(conjs)) == 4", "require(len(set(conjs)) == 3"),
    ("monic7 == [1, 4, 5, 6, 6]", "monic7 == [1, 4, 5, 6, 5]"),
    ("p2 = [(-1, 0), (0, -1), (1, -1), (1, 1), (-1, 1)]", "p2 = [(-1, 0), (0, -1), (1, -1), (1, 1)]"),
    ("require(all(row[3] == 0 for row in basis_rows)", "require(any(row[3] != 0 for row in basis_rows)"),
]


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if len(sys.argv) == 2 and sys.argv[1] == "--probe":
        try:
            check_core()
        except ValueError:
            print("SEMANTIC_REJECT")
            return 19
        return 0
    res = check_core()
    src = pathlib.Path(__file__).read_bytes().decode("ascii")
    head, tail = src.split(chr(10) + "MUTANTS = [", 1)
    killed = 0
    with tempfile.TemporaryDirectory() as tmp:
        for idx, (old, new) in enumerate(MUTANTS):
            require(head.count(old) == 1 and old != new, "anchor_" + str(idx))
            mut = head.replace(old, new) + chr(10) + "MUTANTS = [" + tail
            f = pathlib.Path(tmp).joinpath("m" + str(idx) + ".py")
            f.write_bytes(mut.encode("ascii"))
            for fl in ([], ["-O"]):
                r = subprocess.run([sys.executable, "-B", "-S"] + fl + [os.fspath(f), "--probe"],
                                   capture_output=True, timeout=60)
                require((r.returncode, r.stdout, r.stderr) == (19, b"SEMANTIC_REJECT" + bytes([10]), b""),
                        "survivor_" + str(idx))
            killed += 1
    print("ICM 2026 Zhuang Q5.3 disproof (6D biquadratic & 3D CLPP) OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
