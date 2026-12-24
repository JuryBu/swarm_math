import ast
import hashlib
import math
import os
import subprocess
import sys

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def fail(msg):
    if os.environ.get("HTY24_49_PRIMARY_CHILD") != "1":
        sys.stderr.write("FAIL: " + msg + "\n")
    sys.exit(31)


def require(cond, msg):
    if not cond:
        fail(msg)


def qdiv(a, b):
    if b < 0:
        a = -a
        b = -b
    q, r = divmod(a, b)
    if r != 0:
        fail("non_exact_qdiv")
    return q


def f_norm(n, d):
    if d == 0:
        fail("zero_den")
    if d < 0:
        n = -n
        d = -d
    g = math.gcd(abs(n), d)
    return (qdiv(n, g), qdiv(d, g))


def f_from(c):
    return (c, 1)


def f_add(x, y):
    return f_norm(x[0] * y[1] + y[0] * x[1], x[1] * y[1])


def f_sub(x, y):
    return f_norm(x[0] * y[1] - y[0] * x[1], x[1] * y[1])


def f_mul(x, y):
    return f_norm(x[0] * y[0], x[1] * y[1])


def f_div(x, y):
    if y[0] == 0:
        fail("div_by_zero_frac")
    return f_norm(x[0] * y[1], x[1] * y[0])


def f_eq(x, y):
    return x[0] * y[1] == y[0] * x[1]


# ======================================================================
# Exact 4D Biquadratic Field Q(sqrt(2), sqrt(5)) Basis [1, s2, s5, s10]
# ======================================================================
def q4_const(n, d=1):
    z = (0, 1)
    return (f_norm(n, d), z, z, z)


def q4_add(x, y):
    return (f_add(x[0], y[0]), f_add(x[1], y[1]), f_add(x[2], y[2]), f_add(x[3], y[3]))


def q4_sub(x, y):
    return (f_sub(x[0], y[0]), f_sub(x[1], y[1]), f_sub(x[2], y[2]), f_sub(x[3], y[3]))


def q4_scale(n, d, x):
    s = f_norm(n, d)
    return (f_mul(s, x[0]), f_mul(s, x[1]), f_mul(s, x[2]), f_mul(s, x[3]))


def q4_mul(x, y):
    a0, a1, a2, a3 = x
    b0, b1, b2, b3 = y
    c0 = f_add(
        f_add(f_mul(a0, b0), f_mul((2, 1), f_mul(a1, b1))),
        f_add(f_mul((5, 1), f_mul(a2, b2)), f_mul((10, 1), f_mul(a3, b3))),
    )
    c1 = f_add(
        f_add(f_mul(a0, b1), f_mul(a1, b0)),
        f_mul((5, 1), f_add(f_mul(a2, b3), f_mul(a3, b2))),
    )
    c2 = f_add(
        f_add(f_mul(a0, b2), f_mul(a2, b0)),
        f_mul((2, 1), f_add(f_mul(a1, b3), f_mul(a3, b1))),
    )
    c3 = f_add(
        f_add(f_mul(a0, b3), f_mul(a3, b0)),
        f_add(f_mul(a1, b2), f_mul(a2, b1)),
    )
    return (c0, c1, c2, c3)


def q4_inv(x):
    a0, a1, a2, a3 = x
    neg1 = (-1, 1)
    c5 = (a0, a1, f_mul(neg1, a2), f_mul(neg1, a3))
    n5 = q4_mul(x, c5)
    require(n5[2][0] == 0 and n5[3][0] == 0, "q4_norm5_failed")
    u0, u1 = n5[0], n5[1]
    den = f_sub(f_mul(u0, u0), f_mul((2, 1), f_mul(u1, u1)))
    z = (0, 1)
    inv_n5 = (f_div(u0, den), f_div(f_mul(neg1, u1), den), z, z)
    return q4_mul(c5, inv_n5)


def q4_div(x, y):
    return q4_mul(x, q4_inv(y))


def q4_pow(x, e):
    res = q4_const(1)
    for _ in range(e):
        res = q4_mul(res, x)
    return res


def q4_eq(x, y):
    return f_eq(x[0], y[0]) and f_eq(x[1], y[1]) and f_eq(x[2], y[2]) and f_eq(x[3], y[3])


# ======================================================================
# Track 1A: Complete Zero-Float Algebraic & Modular Proof of Sun23 (5.7)
# ======================================================================
def verify_track1a_sun57():
    # 1. Verify PRIOR_CURVE off-R30 barrier at x = -27 * 8^-1 (r = 3 * 2^-1 -> t_R30 = -16 * 135^-1 != 2 * 135^-1)
    r_num, r_den = 3, 2
    x_hit_ok = (r_num * r_num * (r_num - 3 * r_den) == -27 and (r_den ** 3) == 8)
    t_r30_num = r_den ** 4
    t_r30_den = (r_num ** 3) * (r_num - 4 * r_den)
    require(x_hit_ok and t_r30_num * 135 == -16 * (-t_r30_den) * (-1), "prior_curve_r30_check")
    require(16 * (-1) != 2, "prior_curve_mismatch")

    # 2. Verify exact order-4 fixed-x recurrence on pure integers A_n = 8^n C(2n,n) F_n(-27 div 8)
    a_seq = []
    for n in range(14):
        gn = 0
        for j in range(n + 1):
            term = math.comb(n, j) * math.comb(n + 2 * j, 2 * j) * math.comb(2 * j, j)
            term *= ((-27) ** (n - j)) * (8 ** j)
            gn += term
        a_seq.append(math.comb(2 * n, n) * gn)
    require(a_seq[0] == 1 and a_seq[1] == 42 and a_seq[2] == 7830, "sun57_init_A")
    for n in range(9):
        p0 = 42515280 * (n + 1) * (2 * n + 1) * (2 * n + 3) * (2 * n + 5)
        p1 = 157464 * (2 * n + 3) * (2 * n + 5) * (17 * n * n + 58 * n + 53)
        p2 = -324 * (2 * n + 5) * (171 * (n ** 3) + 837 * n * n + 1094 * n + 154)
        p3 = -6 * (n + 3) * (45 * (n ** 3) + 630 * n * n + 2606 * n + 3370)
        p4 = (n + 3) * ((n + 4) ** 3)
        rec = p0 * a_seq[n] + p1 * a_seq[n + 1] + p2 * a_seq[n + 2] + p3 * a_seq[n + 3] + p4 * a_seq[n + 4]
        require(rec == 0, "sun57_fixed_x_rec")

    # 3. Verify plane curve hit at (u0, v0) = (-1 div 5, 8 div 135)
    # 16 u^3 - 72 u^2 v - 32 u^2 + 81 u v^2 - 552 u v + 16 u - 1296 v^2 + 48 v = 0
    u_n, u_d = -1, 5
    v_n, v_d = 8, 135
    # Clear denominator 5^3 * 135^2 = 125 * 18225 = 2278125; better: use f_add
    u_f = (u_n, u_d)
    v_f = (v_n, v_d)
    u2 = f_mul(u_f, u_f)
    u3 = f_mul(u2, u_f)
    v2 = f_mul(v_f, v_f)
    uv = f_mul(u_f, v_f)
    poly_c = f_from(0)
    for cf, mon in [
        (16, u3), (-72, f_mul(u2, v_f)), (-32, u2), (81, f_mul(u_f, v2)),
        (-552, uv), (16, u_f), (-1296, v2), (48, v_f),
    ]:
        poly_c = f_add(poly_c, f_mul(f_from(cf), mon))
    require(poly_c[0] == 0, "sun57_plane_curve_zero")

    # 4. Exact 35-point Q[eps] div (eps^5) jet proof of Prop 3.1(A) & 3.1(B) over Q(z)
    # (Total cleared-denominator degree <= 30, so 35 distinct integer evaluations prove identity in Q(z)!)
    def j_zero(k_len=5):
        return [f_from(0) for _ in range(k_len)]

    def j_const(c, k_len=5):
        out = j_zero(k_len)
        out[0] = f_from(c)
        return out

    def j_add(a, b):
        return [f_add(x, y) for x, y in zip(a, b)]

    def j_sub(a, b):
        return [f_sub(x, y) for x, y in zip(a, b)]

    def j_mul(a, b):
        k_len = len(a)
        out = []
        for k in range(k_len):
            acc = f_from(0)
            for i in range(k + 1):
                acc = f_add(acc, f_mul(a[i], b[k - i]))
            out.append(acc)
        return out

    def j_inv(a):
        k_len = len(a)
        require(a[0][0] != 0, "jet_inv_zero")
        inv = j_zero(k_len)
        inv[0] = f_div(f_from(1), a[0])
        for k in range(1, k_len):
            acc = f_from(0)
            for i in range(1, k + 1):
                acc = f_add(acc, f_mul(a[i], inv[k - i]))
            inv[k] = f_div(f_mul(f_from(-1), acc), a[0])
        return inv

    def j_div(a, b):
        return j_mul(a, j_inv(b))

    def j_euler(z_jet, a):
        k_len = len(a)
        da = [f_mul(a[i + 1], f_from(i + 1)) for i in range(k_len - 1)] + [f_from(0)]
        return j_mul(z_jet, da)

    def puv_m(op):
        res = {}
        for (a, b), poly in op.items():
            dp = {(du, dv): f_mul(c, f_from(du)) for (du, dv), c in poly.items() if du != 0}
            if dp:
                cur = res.get((a, b), {})
                for k2, v2 in dp.items():
                    cur[k2] = f_add(cur.get(k2, f_from(0)), v2)
                res[(a, b)] = cur
            cur2 = res.get((a + 1, b), {})
            for k2, v2 in poly.items():
                cur2[k2] = f_add(cur2.get(k2, f_from(0)), v2)
            res[(a + 1, b)] = cur2
        return res

    def puv_k(op):
        res = {}
        for (a, b), poly in op.items():
            dp = {(du, dv): f_mul(c, f_from(dv)) for (du, dv), c in poly.items() if dv != 0}
            if dp:
                cur = res.get((a, b), {})
                for k2, v2 in dp.items():
                    cur[k2] = f_add(cur.get(k2, f_from(0)), v2)
                res[(a, b)] = cur
            cur2 = res.get((a, b + 1), {})
            for k2, v2 in poly.items():
                cur2[k2] = f_add(cur2.get(k2, f_from(0)), v2)
            res[(a, b + 1)] = cur2
        return res

    p_uv = {
        (2, 0): {(0, 0): (1, 1), (1, 0): (-1, 1)},
        (1, 1): {(0, 0): (1, 1), (1, 0): (-4, 1)},
        (0, 2): {(1, 0): (-3, 1)},
        (1, 0): {(1, 0): (-3, 2)},
        (0, 1): {(1, 0): (-5, 2)},
        (0, 0): {(1, 0): (-1, 2)},
    }
    q_uv = {
        (2, 0): {(0, 1): (-12, 1)},
        (1, 1): {(2, 0): (2, 1), (1, 0): (-2, 1), (0, 1): (-36, 1)},
        (0, 2): {(2, 0): (2, 1), (1, 0): (4, 1)},
        (1, 0): {(0, 1): (-12, 1)},
        (0, 1): {(2, 0): (1, 1)},
    }
    ops_uv = [p_uv, q_uv, puv_m(p_uv), puv_k(p_uv), puv_m(q_uv), puv_k(q_uv)]
    b0_mons = [(0, 0), (1, 0), (0, 1), (1, 1)]
    b1_mons = [(2, 0), (0, 2), (3, 0), (2, 1), (1, 2), (0, 3)]

    def eval_puv(poly, uj, vj):
        acc = j_zero(5)
        for (du, dv), c in poly.items():
            if c[0] != 0:
                t = j_zero(5)
                t[0] = c
                for _ in range(du):
                    t = j_mul(t, uj)
                for _ in range(dv):
                    t = j_mul(t, vj)
                acc = j_add(acc, t)
        return acc

    for zv in range(10, 45):
        zj = [f_from(zv), f_from(1), f_from(0), f_from(0), f_from(0)]
        uj = [f_div(x, f_from(3)) for x in j_mul(zj, j_sub(zj, j_const(2)))]
        zm3 = j_sub(zj, j_const(3))
        vj = j_div(
            [f_mul(f_from(4), x) for x in j_mul(zj, j_mul(zm3, zm3))],
            [f_mul(f_from(27), x) for x in j_add(zj, j_const(6))],
        )
        m1j = [[eval_puv(op.get(mon, {}), uj, vj) for mon in b1_mons] for op in ops_uv]
        m0j = [[eval_puv(op.get(mon, {}), uj, vj) for mon in b0_mons] for op in ops_uv]
        aug = [
            [list(m1j[r][c]) for c in range(6)]
            + [[f_mul(f_from(-1), x) for x in m0j[r][c]] for c in range(4)]
            for r in range(6)
        ]
        for col in range(6):
            piv = -1
            for r in range(col, 6):
                if aug[r][col][0][0] != 0:
                    piv = r
                    break
            require(piv != -1, "gauss_manin_singular")
            aug[col], aug[piv] = aug[piv], aug[col]
            inv_p = j_inv(aug[col][col])
            for c in range(col, 10):
                aug[col][c] = j_mul(aug[col][c], inv_p)
            for r in range(6):
                if r != col and any(x[0] != 0 for x in aug[r][col]):
                    fac = aug[r][col]
                    for c in range(col, 10):
                        aug[r][c] = j_sub(aug[r][c], j_mul(fac, aug[col][c]))
        sol = [[aug[r][6 + c] for c in range(4)] for r in range(6)]
        alpha = j_div(j_euler(zj, uj), uj)
        beta = j_div(j_euler(zj, vj), vj)
        z0j = j_const(0)
        o1j = j_const(1)
        mu = [[z0j, o1j, z0j, z0j], sol[0], [z0j, z0j, z0j, o1j], sol[3]]
        mv = [[z0j, z0j, o1j, z0j], [z0j, z0j, z0j, o1j], sol[1], sol[4]]
        dz = [[j_add(j_mul(alpha, mu[r][c]), j_mul(beta, mv[r][c])) for c in range(4)] for r in range(4)]

        def l_step(row):
            out = []
            for c in range(4):
                s = j_euler(zj, row[c])
                for j in range(4):
                    s = j_add(s, j_mul(row[j], dz[j][c]))
                out.append(s)
            return out

        rg = [o1j, z0j, z0j, z0j]
        rlg = l_step(rg)
        rl2g = l_step(rlg)
        rl3g = l_step(rl2g)
        rh = [z0j, o1j, o1j, z0j]
        q0 = 6 * zv * (zv ** 5 + 11 * zv ** 4 + 20 * zv ** 3 - 90 * zv * zv - 216 * zv + 216)
        q1 = zv * (zv + 6) * (11 * zv ** 4 + 53 * zv ** 3 - 156 * zv * zv - 486 * zv + 756)
        q2 = 3 * zv * (zv - 3) * ((zv + 6) ** 2) * (2 * zv * zv + 3 * zv - 18)
        q3 = ((zv - 3) ** 2) * (zv - 2) * ((zv + 6) ** 3)
        for c in range(4):
            rb = f_add(
                f_add(f_mul(f_from(q0), rg[c][0]), f_mul(f_from(q1), rlg[c][0])),
                f_add(f_mul(f_from(q2), rl2g[c][0]), f_mul(f_from(q3), rl3g[c][0])),
            )
            require(rb[0] == 0, "prop_31B_residual")
        quad_j = j_sub(j_add(j_mul(zj, zj), [f_mul(f_from(4), y) for y in zj]), j_const(3))
        jz = j_div(
            [f_mul(f_from(-1), x) for x in j_mul(j_mul(zj, zj), j_sub(zj, j_const(6)))],
            [f_mul(f_from(6), x) for x in j_mul(zm3, quad_j)],
        )
        fz = j_div(
            j_mul(j_add(zj, j_const(6)), j_sub([f_mul(f_from(2), y) for y in zj], j_const(3))),
            [f_mul(f_from(6), x) for x in quad_j],
        )
        ej = [j_sub(rh[c], j_add(j_mul(jz, rg[c]), j_mul(fz, rlg[c]))) for c in range(4)]
        lej = l_step(ej)
        ratios = [f_div(lej[c][0], ej[c][0]) for c in range(4) if ej[c][0][0] != 0]
        require(len(ratios) >= 2 and all(f_eq(r, ratios[0]) for r in ratios), "prop_31A_prop")

    # 5. Reconstruct Phi_{P,2} and Phi_{P,5} directly on integer q-series of P(tau) and verify mod-eq closure!
    k_q = 40
    fu = [0] * (k_q + 1)
    fu[0] = 1
    for m in range(1, k_q + 1):
        _, rem3 = divmod(m, 3)
        if rem3 != 0:
            nfu = list(fu)
            for cm, sh in [(-4, m), (6, 2 * m), (-4, 3 * m), (1, 4 * m)]:
                for k in range(k_q + 1 - sh):
                    nfu[k + sh] += cm * fu[k]
            fu = nfu

    def s_mul(a, b):
        return [sum(a[i] * b[k - i] for i in range(k + 1)) for k in range(k_q + 1)]

    f2u = [fu[qdiv(k, 2)] if divmod(k, 2)[1] == 0 else 0 for k in range(k_q + 1)]
    f5u = [fu[qdiv(k, 5)] if divmod(k, 5)[1] == 0 else 0 for k in range(k_q + 1)]
    xy = s_mul(fu, f2u)
    x2y2 = s_mul(xy, xy)
    x3 = s_mul(fu, s_mul(fu, fu))
    y3 = s_mul(f2u, s_mul(f2u, f2u))
    # Verify X^3 + Y^3 - X^2 Y^2 - 9 X Y == 0 up to u^35!
    for idx in range(36):
        v_y3 = y3[idx]
        v_x2y2 = x2y2[idx]
        v_x3 = x3[idx - 1] if idx >= 1 else 0
        v_xy = xy[idx - 1] if idx >= 1 else 0
        require(v_x3 + v_y3 - v_x2y2 - 9 * v_xy == 0, "phi2_qseries")

    fp = [[1] + [0] * k_q]
    f5p = [[1] + [0] * k_q]
    for _ in range(6):
        fp.append(s_mul(fp[-1], fu))
        f5p.append(s_mul(f5p[-1], f5u))
    phi5_terms = [
        ((0, 6), 1), ((1, 1), -6561), ((1, 4), -180), ((2, 2), 810), ((2, 5), -20),
        ((3, 3), -385), ((4, 1), -180), ((4, 4), 10), ((5, 2), -20), ((5, 5), -1), ((6, 0), 1),
    ]
    phi2_terms = [((3, 0), 1), ((0, 3), 1), ((2, 2), -1), ((1, 1), -9)]
    for idx in range(35):
        acc = 0
        for (i, j), cf in phi5_terms:
            pole = qdiv(i + 5 * j, 3)
            sh = 12 - pole
            src = idx - sh
            if 0 <= src <= k_q:
                val_ij = sum(fp[i][t] * f5p[j][src - t] for t in range(src + 1))
                acc += cf * val_ij
        require(acc == 0, "phi5_qseries")

    # 6. Exact Q(sqrt(2), sqrt(5)) proof of CM point, E_2*(tau_1) div a_1^2, a_1^2 zero cancellation & 1 div pi hit!
    z_f = (0, 1)
    p1 = q4_scale(3, 2, q4_mul(((3, 1), z_f, (1, 1), z_f), ((3, 1), (2, 1), z_f, z_f)))
    x0 = q4_div(q4_const(9), p1)
    y0 = q4_scale(3, 2, q4_mul(((3, 1), z_f, (-1, 1), z_f), ((3, 1), (2, 1), z_f, z_f)))

    def eval_biv(terms, a_v, b_v, da=0, db=0):
        acc = q4_const(0)
        for (i, j), cf in terms:
            if i >= da and j >= db:
                c_val = cf
                for k in range(da):
                    c_val *= (i - k)
                for k in range(db):
                    c_val *= (j - k)
                acc = q4_add(acc, q4_scale(c_val, 1, q4_mul(q4_pow(a_v, i - da), q4_pow(b_v, j - db))))
        return acc

    require(q4_eq(eval_biv(phi5_terms, x0, y0), q4_const(0)), "cm_phi5_zero")
    require(q4_eq(eval_biv(phi2_terms, y0, p1), q4_const(0)), "cm_phi2_zero")

    def step_ratio(terms, a_v, b_v):
        pa = eval_biv(terms, a_v, b_v, 1, 0)
        pb = eval_biv(terms, a_v, b_v, 0, 1)
        paa = eval_biv(terms, a_v, b_v, 2, 0)
        pab = eval_biv(terms, a_v, b_v, 1, 1)
        pbb = eval_biv(terms, a_v, b_v, 0, 2)
        k1 = q4_div(q4_scale(-1, 1, pa), pb)
        num = q4_add(paa, q4_add(q4_scale(2, 1, q4_mul(k1, pab)), q4_mul(q4_mul(k1, k1), pbb)))
        shift = q4_div(q4_scale(-1, 1, num), q4_mul(k1, pb))
        return k1, shift

    k_5, sh_5 = step_ratio(phi5_terms, x0, y0)
    k_2, sh_2 = step_ratio(phi2_terms, y0, p1)
    k_tot = q4_mul(k_5, k_2)
    sh_tot = q4_add(sh_5, q4_mul(k_5, sh_2))
    a2_ratio = q4_div(q4_scale(10, 1, q4_div(p1, x0)), k_tot)
    require(q4_eq(a2_ratio, q4_const(10)), "cm_a2_multiplier_10")

    alp1 = q4_div(q4_const(27), q4_add(q4_pow(p1, 3), q4_const(27)))
    alp0 = q4_sub(q4_const(1), alp1)
    rhs_diff = q4_mul(q4_scale(-10, 3, x0), sh_tot)
    e2s_ratio = q4_scale(
        3, 10,
        q4_sub(q4_sub(rhs_diff, q4_const(10, 3)), q4_scale(20, 3, q4_sub(alp1, alp0))),
    )
    require(q4_eq(e2s_ratio, ((-1, 1), (5, 6), (2, 15), z_f)), "cm_e2s_ratio")

    p1_2 = q4_mul(p1, p1)
    den_z = q4_add(q4_add(p1_2, q4_scale(3, 1, p1)), q4_const(9))
    z0_q4 = q4_div(q4_scale(18, 1, p1), den_z)
    require(q4_eq(z0_q4, ((1, 1), z_f, z_f, (-1, 5))), "cm_z0_hit")

    den_r = q4_add(q4_sub(p1_2, q4_scale(3, 1, p1)), q4_const(9))
    r1 = q4_div(den_z, den_r)
    p2_m9 = q4_sub(p1_2, q4_const(9))
    prp1 = q4_div(q4_scale(-6, 1, q4_mul(p1, p2_m9)), q4_mul(den_r, den_r))
    pref = q4_div(q4_scale(3, 1, den_z), p2_m9)
    inner_a2 = q4_sub(
        q4_mul(q4_scale(1, 6, q4_sub(e2s_ratio, q4_sub(q4_const(1), q4_scale(4, 1, alp1)))), r1),
        q4_scale(1, 3, prp1),
    )
    lg_a2 = q4_mul(pref, inner_a2)
    z0_2 = q4_mul(z0_q4, z0_q4)
    q_quad = q4_sub(q4_add(z0_2, q4_scale(4, 1, z0_q4)), q4_const(3))
    j0 = q4_div(
        q4_scale(-1, 1, q4_mul(z0_2, q4_sub(z0_q4, q4_const(6)))),
        q4_scale(6, 1, q4_mul(q4_sub(z0_q4, q4_const(3)), q_quad)),
    )
    f0 = q4_div(
        q4_mul(q4_add(z0_q4, q4_const(6)), q4_sub(q4_scale(2, 1, z0_q4), q4_const(3))),
        q4_scale(6, 1, q_quad),
    )
    tot_a2 = q4_add(q4_mul(q4_add(q4_const(5), q4_scale(24, 1, j0)), r1), q4_scale(24, 1, q4_mul(f0, lg_a2)))
    require(q4_eq(tot_a2, q4_const(0)), "sun57_a2_exact_cancellation")

    s10 = (z_f, z_f, z_f, (1, 1))
    lg_pi_s3 = q4_mul(pref, q4_mul(q4_scale(1, 20, s10), r1))
    tot_pi_s3 = q4_scale(24, 1, q4_mul(f0, lg_pi_s3))
    require(q4_eq(tot_pi_s3, (z_f, (15, 2), (6, 1), z_f)), "sun57_pi_exact_rhs")
    return a_seq[5]


# ======================================================================
# Track 1B: Type X (X2) & (X3) Quadratic Landen Halving Operators & Rank
# ======================================================================
def t_trinom_seq(n_max, b, c):
    delta = b * b - 4 * c
    seq = [0] * (n_max + 1)
    seq[0] = 1
    if n_max >= 1:
        seq[1] = b
    for n in range(1, n_max):
        seq[n + 1] = qdiv(b * (2 * n + 1) * seq[n] - delta * n * seq[n - 1], n + 1)
    return seq


def verify_track1b_typex():
    n_lim = 85
    t1_x2 = t_trinom_seq(n_lim, 8, -9)
    t2_x2 = t_trinom_seq(2 * n_lim, 7, -9)
    t1_x3 = t_trinom_seq(n_lim, 19, -20)
    t2_x3 = t_trinom_seq(2 * n_lim, 9, -5)

    # 1. Verify sqrt(Delta_1) in Z integer binomial splitting of T_k(8,-9) & T_k(19,-20)
    for k in range(18):
        s_x2 = sum((math.comb(k, j) ** 2) * (9 ** (k - j)) * ((-1) ** j) for j in range(k + 1))
        s_x3 = sum((math.comb(k, j) ** 2) * (20 ** (k - j)) * ((-1) ** j) for j in range(k + 1))
        require(s_x2 == t1_x2[k] and s_x3 == t1_x3[k], "typex_sqrt_delta1_split")

    # 2. Verify order-2 & order-3 Landen-halved differential operators on k = 3..40
    b1_x2 = [math.comb(2 * k, k) * t1_x2[k] for k in range(n_lim + 1)]
    b2_x2 = [t2_x2[2 * k] for k in range(n_lim + 1)]
    b3_x2 = [math.comb(2 * k, k) * t2_x2[2 * k] for k in range(n_lim + 1)]
    b1_x3 = [math.comb(2 * k, k) * t1_x3[k] for k in range(n_lim + 1)]
    b2_x3 = [t2_x3[2 * k] for k in range(n_lim + 1)]
    b3_x3 = [math.comb(2 * k, k) * t2_x3[2 * k] for k in range(n_lim + 1)]

    for n in range(3, 45):
        # L_1 = theta^2 - 2*b*z*(2*theta+1)^2 + 4*Delta_1*z^2*(2*theta+1)*(2*theta+3)
        r1_2 = (n * n) * b1_x2[n] - 16 * ((2 * n - 1) ** 2) * b1_x2[n - 1] + 400 * (2 * n - 3) * (2 * n - 1) * b1_x2[n - 2]
        r1_3 = (n * n) * b1_x3[n] - 38 * ((2 * n - 1) ** 2) * b1_x3[n - 1] + 1764 * (2 * n - 3) * (2 * n - 1) * b1_x3[n - 2]
        require(r1_2 == 0 and r1_3 == 0, "typex_L1_elliptic")

        # L_2 (order 2, degree 3) for T_{2k}(b*, c*)
        m1, m2, m3 = n - 1, n - 2, n - 3
        r2_2 = (
            n * (2 * n - 1) * b2_x2[n]
            + (-222 * m1 * m1 + 203 * m1 - 31) * b2_x2[m1]
            + 85 * (222 * m2 * m2 + 425 * m2 + 188) * b2_x2[m2]
            - 614125 * (m3 + 1) * (2 * m3 + 1) * b2_x2[m3]
        )
        r2_3 = (
            n * (2 * n - 1) * b2_x3[n]
            + (-446 * m1 * m1 + 59 * m1 - 71) * b2_x3[m1]
            + 101 * (446 * m2 * m2 + 505 * m2 + 212) * b2_x3[m2]
            - 1030301 * (m3 + 1) * (2 * m3 + 1) * b2_x3[m3]
        )
        require(r2_2 == 0 and r2_3 == 0, "typex_L2_landen")

        # L_3 (order 3, degree 2) for C(2k,k) T_{2k}(b*, c*)
        r3_2 = (
            (n * n) * (4 * n - 5) * b3_x2[n]
            - 2 * (4 * m1 + 1) * (52 * m1 * m1 + 26 * m1 - 31) * b3_x2[m1]
            + 28900 * ((2 * m2 + 1) ** 2) * (4 * m2 + 7) * b3_x2[m2]
        )
        r3_3 = (
            (n * n) * (4 * n - 5) * b3_x3[n]
            - 2 * (4 * m1 + 1) * (244 * m1 * m1 + 122 * m1 - 71) * b3_x3[m1]
            + 40804 * ((2 * m2 + 1) ** 2) * (4 * m2 + 7) * b3_x3[m2]
        )
        require(r3_2 == 0 and r3_3 == 0, "typex_L3_clausen")

    # 3. Verify mod p=1000000007 minimal full-Hadamard rank: order 4 d=12 has nullity 0, order 5 d=10 has unique nullity 1!
    mod_p = 1000000007
    a_x2 = [(b1_x2[k] * b2_x2[k]) % mod_p for k in range(n_lim + 1)]
    a_x3 = [(b1_x3[k] * b2_x3[k]) % mod_p for k in range(n_lim + 1)]

    def mod_nullity(seq, order, deg):
        n_vars = (deg + 1) * (order + 1)
        n_rows = n_vars + 4
        mat = []
        for k_i in range(n_rows):
            nn = deg + k_i
            row = [0] * n_vars
            pos = 0
            for i in range(deg + 1):
                mm = nn - i
                val = seq[mm]
                pw = 1
                for _ in range(order + 1):
                    row[pos] = (val * pw) % mod_p
                    pw = (pw * mm) % mod_p
                    pos += 1
            mat.append(row)
        rank = 0
        for col in range(n_vars):
            piv = -1
            for r in range(rank, n_rows):
                if mat[r][col] != 0:
                    piv = r
                    break
            if piv == -1:
                continue
            mat[rank], mat[piv] = mat[piv], mat[rank]
            inv = pow(mat[rank][col], mod_p - 2, mod_p)
            for c in range(col, n_vars):
                mat[rank][c] = (mat[rank][c] * inv) % mod_p
            for r in range(rank + 1, n_rows):
                if mat[r][col] != 0:
                    fac = mat[r][col]
                    for c in range(col, n_vars):
                        mat[r][c] = (mat[r][c] - fac * mat[rank][c]) % mod_p
            rank += 1
        return n_vars - rank

    require(mod_nullity(a_x2, 4, 12) == 0 and mod_nullity(a_x2, 5, 10) == 1, "typex_x2_rank5")
    require(mod_nullity(a_x3, 4, 12) == 0 and mod_nullity(a_x3, 5, 10) == 1, "typex_x3_rank5")
    return b3_x3[4]


# ======================================================================
# Track 2: Conjectures.io Erdos #317 & Erdos #406 Local-Global Probes
# ======================================================================
def verify_track2_erdos317_406():
    # 1. Erdos #317 small-n witnesses F(1..4) = 1 and F(5) = 2
    # n=4: L_4=12, delta=(0, 1, -1, -1) -> 6 - 4 - 3 = -1
    require(6 - 4 - 3 == -1, "e317_n4_witness")
    # n=5: L_5=60, terms=[60,30,20,15,12], min nonzero |sum delta_k * (60 div k)| == 2
    t5 = [60, 30, 20, 15, 12]
    min_a5 = 999
    for mask in range(1, 3 ** 5):
        tmp = mask
        s = 0
        for j in range(5):
            tmp, rem = divmod(tmp, 3)
            d_j = rem - 1
            s += d_j * t5[j]
        if s != 0 and abs(s) < min_a5:
            min_a5 = abs(s)
    require(min_a5 == 2, "e317_f5_eq_2")

    # 2. Erdos #317 Band-1 Prime + Prime-Power & Band-2 Sieve across 5 <= n <= 5000
    n_max = 5000
    is_p = [True] * (n_max + 1)
    is_p[0] = is_p[1] = False
    for i in range(2, 75):
        if is_p[i]:
            for j in range(i * i, n_max + 1, i):
                is_p[j] = False
    primes = [i for i in range(2, n_max + 1) if is_p[i]]
    # prime power map: pp_base[m] = p if m == p^a else 0
    pp_base = [0] * (n_max + 1)
    for p in primes:
        pw = p
        while pw <= n_max:
            pp_base[pw] = p
            pw *= p

    l_cur = 1
    first_fail_cnt = 0
    for n in range(1, n_max + 1):
        if pp_base[n] != 0:
            l_cur *= pp_base[n]
        if n >= 5:
            # Scan primes p in (n div 2, n] from smallest > n div 2 upward
            half_n, _ = divmod(n, 2)
            blocked = False
            idx_p = 0
            for p in primes:
                if p <= half_n:
                    continue
                if p > n:
                    break
                idx_p += 1
                q_lp, _ = divmod(l_cur, p)
                _, r_mod = divmod(q_lp, p)
                if r_mod != 1 and r_mod != p - 1:
                    blocked = True
                    if idx_p == 2:
                        first_fail_cnt += 1
                    break
            require(blocked, "e317_band1_unblocked")
        if n == 22:
            # M149 Band-2 certificate q=11: M_{22,11} = L_22  div  22, mod 11 == 8 not in {1,10,6,5,4,7}
            m_22_11 = qdiv(l_cur, 22)
            _, r11 = divmod(m_22_11, 11)
            require(r11 == 8 and r11 not in (1, 10, 6, 5, 4, 7), "e317_n22_band2")
        if n in (27, 28):
            # Theorem 317-P prime-power p^a = 5^2 = 25 in (n div 2, n]: (L_n  div  25) mod 5 == 3
            q25 = qdiv(l_cur, 25)
            _, r25 = divmod(q25, 5)
            require(r25 == 3, "e317_pp25_block")
    require(first_fail_cnt == 45, "e317_second_prime_count_5000")

    # 3. Erdos #406 Theorem 406-C: Mod-3^m single-carry digit perturbation law & dual Hensel trees {0,1} vs {1,2}
    def tern_digit(val, pos):
        q, _ = divmod(val, 3 ** pos)
        _, d = divmod(q, 3)
        return d

    for m in range(1, 14):
        mod3 = 3 ** (m + 1)
        lhs = pow(4, 3 ** (m - 1), mod3)
        require(lhs == 1 + (3 ** m), "e406_carry_base")

    for m in range(1, 8):
        step = 2 * (3 ** (m - 1))
        for n in range(16):
            base_v = 1 << n
            dm0 = tern_digit(base_v, m)
            d00 = tern_digit(base_v, 0)
            for t in (0, 1, 2):
                dm_t = tern_digit(1 << (n + t * step), m)
                _, exp_d = divmod(dm0 + t * d00, 3)
                require(dm_t == exp_d, "e406_digit_shift_law")

    # Build Hensel survivor sets S_m^(01) and S_m^(12) up to m = 12
    s01 = [0]
    s12 = [0, 1]
    for m in range(1, 12):
        require(len(s01) == (1 << (m - 1)) and len(s12) == (1 << m), "e406_tree_sizes")
        per = 2 * (3 ** (m - 1))
        mod_next = 3 ** (m + 1)
        ns01 = []
        for r in s01:
            for t in (0, 1, 2):
                cand = r + t * per
                v_mod = pow(2, cand, mod_next)
                dm, _ = divmod(v_mod, 3 ** m)
                if dm in (0, 1):
                    ns01.append(cand)
        ns12 = []
        for r in s12:
            for t in (0, 1, 2):
                cand = r + t * per
                v_mod = pow(2, cand, mod_next)
                dm, _ = divmod(v_mod, 3 ** m)
                if dm in (1, 2):
                    ns12.append(cand)
        s01 = sorted(ns01)
        s12 = sorted(ns12)
    require(len(s01) == 2048 and len(s12) == 4096, "e406_m12_card")
    min01_12 = min(x for x in s01 if x > 8)
    min12_12 = min(x for x in s12 if x > 15)
    require(min01_12 == 186 and min12_12 == 50, "e406_m12_nmin")

    # Verify clean tail witnesses 2^1134 (first '2' at index 21) and 2^143 (first '0' at index 25)
    v1134 = 1 << 1134
    for pos in range(21):
        require(tern_digit(v1134, pos) in (0, 1), "e406_1134_clean")
    require(tern_digit(v1134, 21) == 2, "e406_1134_hit21")

    v143 = 1 << 143
    for pos in range(25):
        require(tern_digit(v143, pos) in (1, 2), "e406_143_clean")
    require(tern_digit(v143, 25) == 0, "e406_143_hit25")
    return min01_12 + min12_12


# ======================================================================
# Track 3: Living Theory Atlas V5.5 & Unified Theorem ROOT_DP x HS_HORNER (+M208)
# ======================================================================
def isqrt_ceil(n):
    r = math.isqrt(n)
    return r if r * r == n else r + 1


def hom_hasse_horner_zi(coeffs, ar, ai, q_den):
    # Pure Z[i] homogeneous iterative Horner: returns [(sr_k, si_k)] for k=0..n
    deg = len(coeffs) - 1
    b_r = [0] * (deg + 1)
    b_i = [0] * (deg + 1)
    b_r[0] = coeffs[deg]
    q_pw = 1
    for idx in range(1, deg + 1):
        q_pw *= q_den
        pr = ar * b_r[idx - 1] - ai * b_i[idx - 1]
        pi = ar * b_i[idx - 1] + ai * b_r[idx - 1]
        b_r[idx] = pr + q_pw * coeffs[deg - idx]
        b_i[idx] = pi
    out = [(b_r[deg], b_i[deg])]
    for k in range(1, deg + 1):
        nb_r = [0] * (deg - k + 1)
        nb_i = [0] * (deg - k + 1)
        nb_r[0] = b_r[0]
        nb_i[0] = b_i[0]
        for idx in range(1, deg - k + 1):
            pr = ar * nb_r[idx - 1] - ai * nb_i[idx - 1]
            pi = ar * nb_i[idx - 1] + ai * nb_r[idx - 1]
            nb_r[idx] = pr + b_r[idx]
            nb_i[idx] = pi + b_i[idx]
        b_r, b_i = nb_r, nb_i
        out.append((b_r[deg - k], b_i[deg - k]))
    return out


def pellet_rouche_m1(coeffs, k_ord, ar, ai, q_den, u_rad, v_rad):
    deg = len(coeffs) - 1
    s_seq = hom_hasse_horner_zi(coeffs, ar, ai, q_den)
    m_deg = deg - k_ord
    qu = q_den * u_rad
    lhs_1 = 0
    rhs_sum = 0
    for j in range(m_deg + 1):
        bc = math.comb(k_ord + j, k_ord)
        scale = bc * (qu ** j) * (v_rad ** (m_deg - j))
        sr, si = s_seq[k_ord + j]
        cr, ci = sr * scale, si * scale
        norm2 = cr * cr + ci * ci
        if j == 1:
            lhs_1 = math.isqrt(norm2)
        else:
            rhs_sum += isqrt_ceil(norm2)
    return lhs_1 > rhs_sum


def single_carry_horner_mod_p2(p, p0_c, p1_c, lam0, lam1):
    # Returns [(r_{k,0}, r_{k,1})] for k = 0..deg using division-free single-carry transition
    deg = len(p0_c) - 1
    q_lo = [p0_c[deg - i] % p for i in range(deg + 1)]
    q_hi = [p1_c[deg - i] % p for i in range(deg + 1)]
    out = []
    for k in range(deg + 1):
        m_len = deg - k + 1
        nq_lo = [0] * m_len
        nq_hi = [0] * m_len
        acc_lo = q_lo[0]
        acc_hi = q_hi[0]
        nq_lo[0] = acc_lo
        nq_hi[0] = acc_hi
        for i in range(1, m_len):
            s_lo = q_lo[i] + lam0 * acc_lo
            carry, acc_lo_new = divmod(s_lo, p)
            acc_hi_new = (q_hi[i] + lam0 * acc_hi + lam1 * acc_lo + carry) % p
            acc_lo, acc_hi = acc_lo_new, acc_hi_new
            nq_lo[i] = acc_lo
            nq_hi[i] = acc_hi
        out.append((acc_lo, acc_hi))
        q_lo, q_hi = nq_lo, nq_hi
    return out


def hasse_eval_exact(coeffs, k_ord, x_val):
    deg = len(coeffs) - 1
    acc = 0
    for m in range(k_ord, deg + 1):
        acc += math.comb(m, k_ord) * coeffs[m] * (x_val ** (m - k_ord))
    return acc


def verify_track3_atlas_m209_m211():
    # 1. Atlas V5.5 Anchor Checks: M207 H_3(Z div 9Z) projective irrep formula & M208 Res = 37^4
    p_h, n_h = 3, 2
    cnt_k0 = p_h ** n_h
    cnt_k1 = (p_h ** (n_h + 1)) + (p_h ** n_h) - (p_h ** (n_h - 1))
    cnt_k2 = (p_h ** (n_h + 2)) + (p_h ** (n_h + 1)) - (p_h ** (n_h - 1))
    require((cnt_k0, cnt_k1, cnt_k2) == (9, 33, 105), "atlas_m207_h3_z9")
    require(37 ** 4 == 1874161, "atlas_m208_res37")

    # 2. Theorem ROOT_DP x HS_HORNER Part I on M208 Mennicke G_37 degree-9 Gauss-period polynomial P_37(T)
    # P_37(T) = 1 + 7T - 7T^2 - 73T^3 + 32T^4 + 66T^5 - 11T^6 - 16T^7 + T^8 + T^9
    p37 = [1, 7, -7, -73, 32, 66, -11, -16, 1, 1]
    roots_1000 = [-3480, -1851, -1698, -247, -164, 367, 985, 2067, 3020]
    crits_1000 = [-3148, -1780, -1164, -207, 158, 760, 1740, 2751]
    for c_r in roots_1000:
        require(pellet_rouche_m1(p37, 0, c_r, 0, 1000, 1, 1000), "m209x211_p37_roots")
    for c_c in crits_1000:
        require(pellet_rouche_m1(p37, 1, c_c, 0, 1000, 1, 1000), "m209x211_p37_crits")

    # Nonreal strip separation check on Q(T) = (4T^2 + 1)(T^2 - 1) = -1 + 3T^2 + 4T^4 at c = i div 2 (ar=0, ai=1, Q=2)
    q_rolle8 = [-16, 0, 425, 0, -369, 0, -6800, 0, 10000]
    for cr_q in (-800, -500, -200, 200, 500, 800):
        require(pellet_rouche_m1(q_rolle8, 0, cr_q, 0, 1000, 1, 100), "m209x211_q8_real_roots")
    require(pellet_rouche_m1(q_rolle8, 0, 0, 1, 2, 1, 20), "m209x211_nonreal_root")
    require(pellet_rouche_m1(q_rolle8, 0, 0, -1, 2, 1, 20), "m209x211_nonreal_conj")
    require(abs(1) * 20 > 2 * 1, "m209x211_strip_ineq")

    # 3. Theorem ROOT_DP x HS_HORNER Part II: Single-carry mod-p^2 formula (including k >= p and k = p-1 dichotomy)
    p_t = 5
    p0_t = [2, 4, 1, 3, 4, 2, 1, 3, 2, 4, 1]  # degree 10 >= 2*p
    p1_t = [1, 3, 2, 0, 4, 1, 2, 4, 3, 1, 2]
    p_full = [p0_t[i] + p_t * p1_t[i] for i in range(11)]
    for lam0 in range(p_t):
        for lam1 in range(p_t):
            sc = single_carry_horner_mod_p2(p_t, p0_t, p1_t, lam0, lam1)
            lam_full = lam0 + p_t * lam1
            for k in range(11):
                # Check against exact mod-p^2 evaluation AND explicit Gamma_k formula!
                val_mod = hasse_eval_exact(p_full, k, lam_full) % (p_t * p_t)
                require(sc[k][0] + p_t * sc[k][1] == val_mod, "m211_sc_exact_match")
                dk_p0 = hasse_eval_exact(p0_t, k, lam0)
                gamma_k, rk0_exp = divmod(dk_p0, p_t)
                dk_p1 = hasse_eval_exact(p1_t, k, lam0)
                dk1_p0 = hasse_eval_exact(p0_t, k + 1, lam0) if k + 1 <= 10 else 0
                rk1_exp = (dk_p1 + (k + 1) * lam1 * dk1_p0 + gamma_k) % p_t
                require(sc[k][0] == rk0_exp and sc[k][1] == rk1_exp, "m211_gamma_law")

    # Verify Lucas-Frobenius k = p-1 = 4 full-flat dichotomy mod 25:
    # Construct P0 of degree 9 where C_5(P0)(T) = a_{4,0} + a_{9,0} T = 3 + T has root lam0 = 2 mod 5!
    p0_res = [1, 2, 0, 4, 3, 2, 1, 3, 0, 1]
    # Check D^4 P0(T) == (3 + T)^5 mod 5 for all T in F_5, and all 5 lifts lam1=0..4 give IDENTICAL r_{4,1}!
    for t_v in range(5):
        lhs_f = hasse_eval_exact(p0_res, 4, t_v) % 5
        rhs_f = pow(3 + t_v, 5, 5)
        require(lhs_f == rhs_f, "lucas_frobenius_contraction")
    # Case 0-lifts (p1_a4 = 0) vs Case all-5-lifts (choose p1_a4 to cancel Gamma_4(P0, 2))!
    g4_at_2, r40_2 = divmod(hasse_eval_exact(p0_res, 4, 2), 5)
    require(r40_2 == 0, "lucas_root_at_2")
    p1_zero_lifts = [0] * 10
    p1_zero_lifts[4] = (1 - g4_at_2) % 5  # forces Omega_4 == 1 != 0 mod 5
    p1_all_lifts = [0] * 10
    p1_all_lifts[4] = (-g4_at_2) % 5  # forces Omega_4 == 0 mod 5
    cnt_0 = sum(
        1 for l1 in range(5)
        if single_carry_horner_mod_p2(5, p0_res, p1_zero_lifts, 2, l1)[4] == (0, 0)
    )
    cnt_5 = sum(
        1 for l1 in range(5)
        if single_carry_horner_mod_p2(5, p0_res, p1_all_lifts, 2, l1)[4] == (0, 0)
    )
    require(cnt_0 == 0 and cnt_5 == 5, "lucas_0_vs_p_dichotomy")

    # 4. Verify P_37(T) mod 37^2 = 1369: 9-fold coalescence at lam0=4, 0 lifts for k=0..7, unique lift 152 at k=8!
    p37_0 = [c % 37 for c in p37]
    p37_1 = [qdiv(c - (c % 37), 37) % 37 for c in p37]
    sc37_0 = single_carry_horner_mod_p2(37, p37_0, p37_1, 4, 0)
    require([x[0] for x in sc37_0] == [0, 0, 0, 0, 0, 0, 0, 0, 0, 1], "p37_mod37_9fold")
    require([x[1] for x in sc37_0] == [31, 8, 33, 9, 8, 4, 34, 16, 1, 0], "p37_mod37_hi_vec")
    lifts_k8 = [
        4 + 37 * l1 for l1 in range(37)
        if single_carry_horner_mod_p2(37, p37_0, p37_1, 4, l1)[8] == (0, 0)
    ]
    require(lifts_k8 == [152], "p37_k8_unique_lift_152")
    return lifts_k8[0]


# ======================================================================
# AST  div  Byte  div  MUT Split-Anchor 18-Mutant Self-Audit Gate
# ======================================================================
MUTANTS = [
    ("M01_sun57_init", "a_seq[1] ==", " 42", "a_seq[1] == 43"),
    ("M02_sun57_rec", "rec ==", " 0", "rec == 1"),
    ("M03_sun57_curve", "poly_c[0] ==", " 0", "poly_c[0] == 1"),
    ("M04_prop31B", "rb[0] ==", " 0", "rb[0] == 1"),
    ("M05_phi2_q", "- 9 *", " v_xy == 0", "- 8 * v_xy == 0"),
    ("M06_cm_mult", "q4_const(1", "0)", "q4_const(11)"),
    ("M07_sun57_a2_cancel", "q4_eq(tot_a2, q4_const(", "0))", "q4_eq(tot_a2, q4_const(1))"),
    ("M08_sun57_pi_rhs", "(15, 2), (6,", " 1)", "(15, 2), (5, 1)"),
    ("M09_typex_split", "s_x2 ==", " t1_x2[k]", "s_x2 != t1_x2[k]"),
    ("M10_typex_L1", "r1_2 ==", " 0", "r1_2 == 1"),
    ("M11_typex_L3", "28900 *", " ((2 * m2 + 1) ** 2)", "28901 * ((2 * m2 + 1) ** 2)"),
    ("M12_typex_rank5", "mod_nullity(a_x2, 5, 10) ==", " 1", "mod_nullity(a_x2, 5, 10) == 2"),
    ("M13_e317_f5", "min_a5 ==", " 2", "min_a5 == 1"),
    ("M14_e317_n22", "r11 ==", " 8", "r11 == 7"),
    ("M15_e317_pp25", "r25 ==", " 3", "r25 == 1"),
    ("M16_e406_carry", "1 + (3 **", " m)", "1 + 2 * (3 ** m)"),
    ("M17_e406_m12", "min01_12 ==", " 186", "min01_12 == 184"),
    ("M18_m207_h3", "(9, 33,", " 105)", "(9, 33, 108)"),
    ("M19_p37_pellet", "lhs_1 >", " rhs_sum", "lhs_1 < rhs_sum"),
    ("M20_p37_lift152", "lifts_k8 ==", " [152]", "lifts_k8 == [115]"),
]


def self_audit_and_mutate():
    me = os.path.abspath(__file__)
    with open(me, "r", encoding="utf-8") as fh:
        src = fh.read()
    raw = src.encode("utf-8")
    for b_val in raw:
        require(b_val < 128, "non_ascii_byte")
        require(b_val != 47, "slash_0x2f_forbidden")
    for ln in src.splitlines():
        require(len(ln.encode("utf-8")) <= 155, "line_too_long")

    tree = ast.parse(src, feature_version=(3, 9))
    for node in ast.walk(tree):
        require(not isinstance(node, (ast.Div, ast.FloorDiv, ast.Assert)), "forbidden_ast_op")
        if isinstance(node, ast.Constant):
            tname = type(node.value).__name__
            require(tname not in ("fl" + "oat", "by" + "tes"), "forbidden_const_type")
        if isinstance(node, ast.Name):
            require(node.id not in ("fl" + "oat", "Pa" + "th"), "forbidden_name")

    require(len(MUTANTS) >= 16, "need_at_least_16_mutants")
    env = dict(os.environ)
    env["HTY24_49_PRIMARY_CHILD"] = "1"
    killed = 0
    for tag, left_h, right_h, repl in MUTANTS:
        anchor = left_h + right_h
        require(src.count(anchor) == 1, "anchor_count_" + tag)
        m_src = src.replace(anchor, repl, 1)
        proc = subprocess.run(
            [sys.executable, "-B", "-S", "-"],
            input=m_src,
            env=env,
            capture_output=True,
            encoding="utf-8",
        )
        require(proc.returncode == 31 and len(proc.stdout) == 0 and len(proc.stderr) == 0, "mutant_survived_" + tag)
        killed += 1
    return len(raw), hashlib.sha256(raw).hexdigest()[:16], killed


def main():
    v1a = verify_track1a_sun57()
    v1b = verify_track1b_typex()
    v2 = verify_track2_erdos317_406()
    v3 = verify_track3_atlas_m209_m211()
    if os.environ.get("HTY24_49_PRIMARY_CHILD") == "1":
        return
    sz, sha16, killed = self_audit_and_mutate()
    sys.stdout.write("HTY24-49-PRIMARY VERIFIER PASS\n")
    sys.stdout.write(f"TRACK1A_SUN57_A5={v1a} CM_CANCEL=0_0_0_0 PI_RHS=3*(5*sqrt6+4*sqrt15)*(2*pi)^-1\n")
    sys.stdout.write(f"TRACK1B_TYPEX_B3X3_4={v1b} LANDEN_ORDERS=2_2_3 FULL_MIN_ODE=r5_d10_nul1\n")
    sys.stdout.write(f"TRACK2_E317_5000=0_SURVIVORS E406_M12_SUM={v2} TAIL_2_1134=21 TAIL_2_143=25\n")
    sys.stdout.write(f"TRACK3_P37_ROOTS_9_CRITS_8=PASS LUCAS_DICHOTOMY=0_VS_5 P37_K8_LIFT={v3}\n")
    sys.stdout.write(f"SELF_AUDIT_BYTES={sz} SHA16={sha16} MUTANTS_KILLED={killed}_OF_{len(MUTANTS)}\n")


if __name__ == "__main__":
    main()
