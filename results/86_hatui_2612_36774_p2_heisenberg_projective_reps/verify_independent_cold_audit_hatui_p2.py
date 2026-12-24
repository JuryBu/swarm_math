import ast
import hashlib
import subprocess
import sys
from itertools import combinations, product

sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))


class CheckError(Exception):
    pass


def require(cond, msg):
    if not cond:
        raise CheckError(msg)


def qdiv(a, b):
    if b == 0:
        raise CheckError("zero divisor")
    if b < 0:
        a = -a
        b = -b
    q, _ = divmod(a, b)
    return q


def exact_div(a, b):
    if b == 0:
        raise CheckError("zero exact divisor")
    if b < 0:
        a = -a
        b = -b
    q, r = divmod(a, b)
    require(r == 0, "non-exact integer division")
    return q


def gcd_int(a, b):
    if a < 0:
        a = -a
    if b < 0:
        b = -b
    while b != 0:
        _, r = divmod(a, b)
        a, b = b, r
    return a


def rat_norm(n, d):
    require(d != 0, "zero denominator")
    if d < 0:
        n = -n
        d = -d
    g = gcd_int(n, d)
    return (exact_div(n, g), exact_div(d, g))


def det_bareiss(mat):
    n = len(mat)
    if n == 0:
        return 1
    m = [list(row) for row in mat]
    prev = 1
    sign = 1
    for k in range(n):
        if m[k][k] == 0:
            swapped = False
            for r in range(k + 1, n):
                if m[r][k] != 0:
                    m[k], m[r] = m[r], m[k]
                    sign = -sign
                    swapped = True
                    break
            if not swapped:
                return 0
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                num = m[k][k] * m[i][j] - m[i][k] * m[k][j]
                m[i][j] = exact_div(num, prev)
        prev = m[k][k]
    return sign * m[n - 1][n - 1]


def rank_mod_p(mat, p):
    if not mat or not mat[0]:
        return 0
    rows = len(mat)
    cols = len(mat[0])
    m = [[x % p for x in row] for row in mat]
    r = 0
    for c in range(cols):
        piv = -1
        for i in range(r, rows):
            if m[i][c] != 0:
                piv = i
                break
        if piv == -1:
            continue
        m[r], m[piv] = m[piv], m[r]
        inv = pow(m[r][c], p - 2, p)
        for j in range(c, cols):
            m[r][j] = (m[r][j] * inv) % p
        for i in range(rows):
            if i != r and m[i][c] != 0:
                fac = m[i][c]
                for j in range(c, cols):
                    m[i][j] = (m[i][j] - fac * m[r][j]) % p
        r += 1
    return r


def ring_mul(kind, p, delta, x, y):
    x0, x1 = x
    y0, y1 = y
    if kind == 1:
        return ((x0 * y0 + delta * x1 * y1) % p, (x0 * y1 + x1 * y0) % p)
    if kind == 2:
        return ((x0 * y0) % p, (x0 * y1 + x1 * y0) % p)
    return ((x0 * y0) % p, (x1 * y1) % p)


def ring_add(p, x, y):
    return ((x[0] + y[0]) % p, (x[1] + y[1]) % p)


def ring_sub(p, x, y):
    return ((x[0] - y[0]) % p, (x[1] - y[1]) % p)


def ring_scale(p, s, x):
    return ((s * x[0]) % p, (s * x[1]) % p)


def heis_mul(kind, p, delta, g1, g2):
    a1, b1, c1 = g1
    a2, b2, c2 = g2
    ab = ring_mul(kind, p, delta, a1, b2)
    c_new = ring_add(p, ring_add(p, c1, c2), ab)
    return (ring_add(p, a1, a2), ring_add(p, b1, b2), c_new)


def cocycle_val(kind, p, delta, inv2, params, g1, g2):
    l0, l1, m0, m1, w1, w2, w3, w4 = params
    a1, b1, c1 = g1
    a2, b2, c2 = g2
    a1_sq = ring_mul(kind, p, delta, a1, a1)
    b2_sq = ring_mul(kind, p, delta, b2, b2)
    t1_cub = ring_scale(p, inv2, ring_mul(kind, p, delta, a1_sq, b2))
    t2_cub = ring_scale(p, inv2, ring_mul(kind, p, delta, a1, b2_sq))
    t1 = ring_add(p, ring_mul(kind, p, delta, a1, c2), t1_cub)
    t2 = ring_add(p, ring_mul(kind, p, delta, c1, b2), t2_cub)
    f1 = (l0 * t1[0] + l1 * t1[1]) % p
    f2 = (m0 * t2[0] + m1 * t2[1]) % p
    if kind in (1, 2):
        inf = (
            w1 * a1[0] * a2[1]
            + w2 * b1[0] * b2[1]
            + w3 * a1[1] * b2[0]
            + w4 * a1[1] * b2[1]
        ) % p
    else:
        inf = (
            w1 * a1[0] * a2[1]
            + w2 * b1[0] * b2[1]
            + w3 * a1[0] * b2[1]
            + w4 * a1[1] * b2[0]
        ) % p
    return (f1 + f2 + inf) % p


def eval_strata_polys(p):
    p2 = p * p
    p3 = p2 * p
    p4 = p3 * p
    p5 = p4 * p
    p6 = p5 * p
    p7 = p6 * p
    p8 = p7 * p
    r1 = [
        ("R1-B0", 1, p4 + p2 - 1, {0: p4, 2: p2 - 1}),
        ("R1-B1", p3 - p2 + p - 1, 2 * p2 - 1, {1: p2, 2: p2 - 1}),
        (
            "R1-B2",
            p4 - p3 + p2 - p,
            p3 + 2 * p2 - p - 1,
            {1: (p + 1) * p2, 2: p2 - p - 1},
        ),
        ("R1-A1", p7 - p3, p2, {2: p2}),
        ("R1-A2", p8 - p7 - p4 + p3, 1, {3: 1}),
    ]
    r2 = [
        ("R2-C0", 1, p4 + p3 - p, {0: p4, 1: p2 * (p - 1), 2: p2 - p}),
        (
            "R2-C2",
            exact_div(p * (p2 - 1), 2),
            2 * p3 + p2 - 2 * p,
            {1: 2 * p3, 2: p2 - 2 * p},
        ),
        ("R2-C1", p2 - 1, p3 + p2 - p, {1: p3, 2: p2 - p}),
        ("R2-C3", p4 - p3, p3 + p2 - p, {1: p3, 2: p2 - p}),
        ("R2-B1", p4 - p2, p3 + p2 - p, {1: p3, 2: p2 - p}),
        ("R2-C4", exact_div(p * (p - 1) * (p - 1), 2), p2, {2: p2}),
        ("R2-B2", p6 - 2 * p4 + p2, p2, {2: p2}),
        ("R2-A1", p7 - p5, p2, {2: p2}),
        ("R2-A2", p8 - p7 - p6 + p5, 1, {3: 1}),
    ]
    r3 = [
        (
            "R3-C0",
            1,
            (p2 + p - 1) * (p2 + p - 1),
            {0: p4, 1: 2 * p2 * (p - 1), 2: (p - 1) * (p - 1)},
        ),
        (
            "R3-C1",
            p3 + p2 - p - 1,
            2 * p3 - 2 * p + 1,
            {1: (2 * p - 1) * p2, 2: (p - 1) * (p - 1)},
        ),
        (
            "R3-C2",
            p4 - p3 - p2 + p,
            p3 - p + 1,
            {1: (p - 1) * p2, 2: p2 - p + 1},
        ),
        ("R3-B1", 2 * p2 * (p2 - 1), p3 + p2 - p, {1: p3, 2: p2 - p}),
        ("R3-B2", 2 * p2 * (p2 - 1) * (p2 - 1), p2, {2: p2}),
        ("R3-A1", p3 * (p2 - 1) * (p2 - 1), p2, {2: p2}),
        ("R3-A2", p3 * (p - 1) * (p2 - 1) * (p2 - 1), 1, {3: 1}),
    ]
    return r1, r2, r3


def classify_stratum(kind, p, delta, qr_set, params):
    l0, l1, m0, m1, w1, w2, w3, w4 = params
    if kind == 1:
        r = 0 if (l0 == 0 and l1 == 0 and m0 == 0 and m1 == 0) else 2
        if r == 0:
            if w1 == 0 and w2 == 0 and w3 == 0 and w4 == 0:
                return "R1-B0"
            d1_t = (delta * w3 * w3 - w4 * w4 - 4 * delta * w1 * w2) % p
            return "R1-B1" if d1_t == 0 else "R1-B2"
        phi1 = (
            (delta * m0 * m0 - m1 * m1) * w1
            + (delta * l0 * l0 - l1 * l1) * w2
            + (m1 * l1 - delta * m0 * l0) * w3
            + (m1 * l0 - m0 * l1) * w4
        ) % p
        return "R1-A1" if phi1 == 0 else "R1-A2"
    if kind == 2:
        if l0 == 0 and l1 == 0 and m0 == 0 and m1 == 0:
            r = 0
        elif l1 == 0 and m1 == 0:
            r = 1
        else:
            r = 2
        if r == 0:
            if w1 == 0 and w2 == 0 and w3 == 0 and w4 == 0:
                return "R2-C0"
            if w4 != 0:
                return "R2-C3"
            d4 = (w3 * w3 - 4 * w1 * w2) % p
            if d4 == 0:
                return "R2-C1"
            return "R2-C2" if d4 in qr_set else "R2-C4"
        if r == 1:
            phi2b = (m0 * (m0 * w1 - l0 * w3) + l0 * l0 * w2) % p
            return "R2-B1" if (w4 == 0 and phi2b == 0) else "R2-B2"
        phi2a = (
            m1 * m1 * w1
            + l1 * l1 * w2
            - l1 * m1 * w3
            + (m0 * l1 - l0 * m1) * w4
        ) % p
        return "R2-A1" if phi2a == 0 else "R2-A2"
    r = (1 if (l0 != 0 or m0 != 0) else 0) + (1 if (l1 != 0 or m1 != 0) else 0)
    if r == 0:
        if w1 == 0 and w2 == 0 and w3 == 0 and w4 == 0:
            return "R3-C0"
        det_w = (w1 * w2 + w3 * w4) % p
        return "R3-C1" if det_w == 0 else "R3-C2"
    if r == 1:
        if l0 != 0 or m0 != 0:
            v0 = (m0 * w1 - l0 * w4) % p
            v1 = (m0 * w3 + l0 * w2) % p
            return "R3-B1" if (v0 == 0 and v1 == 0) else "R3-B2"
        v0 = (w1 * m1 + w3 * l1) % p
        v1 = (-w4 * m1 + w2 * l1) % p
        return "R3-B1" if (v0 == 0 and v1 == 0) else "R3-B2"
    bil = (m0 * (w1 * m1 + w3 * l1) + l0 * (-w4 * m1 + w2 * l1)) % p
    return "R3-A1" if bil == 0 else "R3-A2"


def canonical_spectrum(kind, p, delta, lm_tuple, w_tuple):
    l0, l1, m0, m1 = lm_tuple
    w1, w2, w3, w4 = w_tuple
    tau_mat = []
    v_basis = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
    for c in ((1, 0), (0, 1)):
        row = []
        for vb in v_basis:
            a = (vb[0], vb[1])
            b = (vb[2], vb[3])
            ac = ring_mul(kind, p, delta, a, c)
            bc = ring_mul(kind, p, delta, b, c)
            val = (l0 * ac[0] + l1 * ac[1] - m0 * bc[0] - m1 * bc[1]) % p
            row.append(val)
        tau_mat.append(row)
    r = rank_mod_p(tau_mat, p)
    ker_vecs = []
    for vec in product(range(p), repeat=4):
        if all(sum(row[i] * vec[i] for i in range(4)) % p == 0 for row in tau_mat):
            ker_vecs.append(vec)
    require(len(ker_vecs) == pow(p, 4 - r), "kernel size mismatch")
    ker_basis = []
    cur_span = [(0, 0, 0, 0)]
    span_set = set(cur_span)
    for kv in ker_vecs:
        if kv not in span_set:
            ker_basis.append(kv)
            new_pts = []
            for sp in cur_span:
                for s in range(1, p):
                    pt = tuple((sp[i] + s * kv[i]) % p for i in range(4))
                    new_pts.append(pt)
            cur_span.extend(new_pts)
            span_set.update(new_pts)
    require(len(ker_basis) == 4 - r, "kernel basis dim mismatch")
    im_tau = set()
    for vec in product(range(p), repeat=4):
        y0 = sum(tau_mat[0][i] * vec[i] for i in range(4)) % p
        y1 = sum(tau_mat[1][i] * vec[i] for i in range(4)) % p
        im_tau.add((y0, y1))
    seen_chi = set()
    multiset = {}
    dim_kb = len(ker_basis)
    for chi in product(range(p), repeat=2):
        if chi in seen_chi:
            continue
        for shift in im_tau:
            seen_chi.add(((chi[0] + shift[0]) % p, (chi[1] + shift[1]) % p))
        psi_mat = [[0] * dim_kb for _ in range(dim_kb)]
        for i in range(dim_kb):
            u = ker_basis[i]
            au, bu = (u[0], u[1]), (u[2], u[3])
            for j in range(i + 1, dim_kb):
                v = ker_basis[j]
                av, bv = (v[0], v[1]), (v[2], v[3])
                z0 = ring_sub(
                    p,
                    ring_mul(kind, p, delta, au, bv),
                    ring_mul(kind, p, delta, av, bu),
                )
                if kind in (1, 2):
                    om = (
                        w1 * (au[0] * av[1] - av[0] * au[1])
                        + w2 * (bu[0] * bv[1] - bv[0] * bu[1])
                        + w3 * (au[1] * bv[0] - av[1] * bu[0])
                        + w4 * (au[1] * bv[1] - av[1] * bu[1])
                    ) % p
                else:
                    om = (
                        w1 * (au[0] * av[1] - av[0] * au[1])
                        + w2 * (bu[0] * bv[1] - bv[0] * bu[1])
                        + w3 * (au[0] * bv[1] - av[0] * bu[1])
                        + w4 * (au[1] * bv[0] - av[1] * bu[0])
                    ) % p
                val = (om + chi[0] * z0[0] + chi[1] * z0[1]) % p
                psi_mat[i][j] = val
                psi_mat[j][i] = (-val) % p
        rk_psi = rank_mod_p(psi_mat, p)
        t_val = exact_div(rk_psi, 2)
        d_exp = r + t_val
        cnt_orb = pow(p, 4 - r - 2 * t_val)
        multiset[d_exp] = multiset.get(d_exp, 0) + cnt_orb
    return multiset


def build_group_conj_forms(kind, p, delta, inv2):
    elts = [
        ((a0, a1), (b0, b1), (c0, c1))
        for a0, a1, b0, b1, c0, c1 in product(range(p), repeat=6)
    ]
    visited = set()
    ab_elts = [((x0, x1), (y0, y1)) for x0, x1, y0, y1 in product(range(p), repeat=4)]
    units_8 = [tuple(1 if j == idx else 0 for j in range(8)) for idx in range(8)]
    rep_forms = []
    for g in elts:
        if g in visited:
            continue
        a, b, c = g
        cent_basis = []
        span = {(0, 0, 0, 0)}
        for x, y in ab_elts:
            xb = ring_mul(kind, p, delta, x, b)
            ay = ring_mul(kind, p, delta, a, y)
            diff = ring_sub(p, xb, ay)
            visited.add((a, b, ring_add(p, c, diff)))
            if diff == (0, 0):
                vec4 = (x[0], x[1], y[0], y[1])
                if vec4 not in span:
                    cent_basis.append((x, y, (0, 0)))
                    new_s = set()
                    for sv in span:
                        for sc in range(1, p):
                            new_s.add(tuple((sv[t] + sc * vec4[t]) % p for t in range(4)))
                    span.update(new_s)
        cent_gens = [((0, 0), (0, 0), (1, 0)), ((0, 0), (0, 0), (0, 1))] + cent_basis
        forms = []
        for h in cent_gens:
            fvec = tuple(
                (
                    cocycle_val(kind, p, delta, inv2, u8, g, h)
                    - cocycle_val(kind, p, delta, inv2, u8, h, g)
                )
                % p
                for u8 in units_8
            )
            if any(v != 0 for v in fvec):
                forms.append(fvec)
        rep_forms.append(forms)
    return rep_forms


def count_omega_regular_fast(p, params, rep_forms):
    p0, p1, p2, p3, p4, p5, p6, p7 = params
    cnt = 0
    for forms in rep_forms:
        ok = True
        for f0, f1, f2, f3, f4, f5, f6, f7 in forms:
            s_val = (
                f0 * p0 + f1 * p1 + f2 * p2 + f3 * p3
                + f4 * p4 + f5 * p5 + f6 * p6 + f7 * p7
            )
            if s_val % p != 0:
                ok = False
                break
        if ok:
            cnt += 1
    return cnt


def run_suite1():
    primes_10 = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31]
    for p in primes_10:
        p6 = pow(p, 6)
        p8 = pow(p, 8)
        for strata in eval_strata_polys(p):
            require(sum(row[1] for row in strata) == p8, "class count sum != p^8")
            for name, c_cnt, irr_cnt, mset in strata:
                require(c_cnt > 0, f"non-positive class count in {name}")
                require(sum(mset.values()) == irr_cnt, f"Irr sum mismatch in {name}")
                burn = sum(mult * pow(p, 2 * d) for d, mult in mset.items())
                require(burn == p6, f"Burnside mismatch in {name}")

    delta3 = 2
    inv2_3 = 2
    qr3 = {1}
    r1_3, r2_3, r3_3 = eval_strata_polys(3)
    expected_3 = {
        row[0]: (row[1], row[2], row[3])
        for grp in (r1_3, r2_3, r3_3)
        for row in grp
    }
    reps_3 = {
        1: build_group_conj_forms(1, 3, delta3, inv2_3),
        2: build_group_conj_forms(2, 3, delta3, inv2_3),
        3: build_group_conj_forms(3, 3, delta3, inv2_3),
    }
    require(
        (len(reps_3[1]), len(reps_3[2]), len(reps_3[3])) == (89, 105, 121),
        "p=3 conj class count mismatch",
    )

    sample_g = [
        ((1, 2), (2, 1), (0, 2)),
        ((2, 1), (1, 1), (2, 0)),
        ((1, 1), (0, 2), (1, 2)),
        ((0, 1), (2, 2), (1, 1)),
    ]
    for kind in (1, 2, 3):
        comm_pairs = []
        ab_list = [(x0, x1) for x0, x1 in product(range(3), repeat=2)]
        for a1 in ab_list:
            for b1 in ab_list:
                for a2 in ab_list:
                    for b2 in ab_list:
                        if ring_mul(kind, 3, delta3, a1, b2) == ring_mul(
                            kind, 3, delta3, a2, b1
                        ):
                            comm_pairs.append(((a1, b1, (0, 0)), (a2, b2, (0, 0))))
        for a1 in ab_list:
            for b1 in ab_list:
                comm_pairs.append(((a1, b1, (0, 0)), ((0, 0), (0, 0), (1, 0))))
                comm_pairs.append(((a1, b1, (0, 0)), ((0, 0), (0, 0), (0, 1))))
        omega_mat = []
        for idx in range(8):
            unit_p = [1 if j == idx else 0 for j in range(8)]
            for g1, g2, g3 in product(sample_g, repeat=3):
                g12 = heis_mul(kind, 3, delta3, g1, g2)
                g23 = heis_mul(kind, 3, delta3, g2, g3)
                lhs = cocycle_val(kind, 3, delta3, inv2_3, unit_p, g1, g2) + cocycle_val(
                    kind, 3, delta3, inv2_3, unit_p, g12, g3
                )
                rhs = cocycle_val(kind, 3, delta3, inv2_3, unit_p, g2, g3) + cocycle_val(
                    kind, 3, delta3, inv2_3, unit_p, g1, g23
                )
                require((lhs - rhs) % 3 == 0, "2-cocycle condition failed")
            row = [
                (
                    cocycle_val(kind, 3, delta3, inv2_3, unit_p, gh[0], gh[1])
                    - cocycle_val(kind, 3, delta3, inv2_3, unit_p, gh[1], gh[0])
                )
                % 3
                for gh in comm_pairs
            ]
            omega_mat.append(row)
        require(rank_mod_p(omega_mat, 3) == 8, "8 generators not independent")

        for l0, l1, m0, m1 in product(range(3), repeat=4):
            p_cubic = (l0, l1, m0, m1, 0, 0, 0, 0)
            pts_sub = [(0, 0), (1, 0), (0, 1), (1, 2)]
            for a1, b1 in product(pts_sub, repeat=2):
                for a2, b2 in product(pts_sub, repeat=2):
                    s1 = (a1, b1, ring_scale(3, inv2_3, ring_mul(kind, 3, delta3, a1, b1)))
                    s2 = (a2, b2, ring_scale(3, inv2_3, ring_mul(kind, 3, delta3, a2, b2)))
                    z0 = ring_sub(
                        3,
                        ring_mul(kind, 3, delta3, a1, b2),
                        ring_mul(kind, 3, delta3, a2, b1),
                    )
                    s21 = heis_mul(kind, 3, delta3, s2, s1)
                    s12_chk = heis_mul(kind, 3, delta3, ((0, 0), (0, 0), z0), s21)
                    require(
                        s12_chk == heis_mul(kind, 3, delta3, s1, s2),
                        "section commutator identity failed",
                    )
                    cubic_diff = (
                        cocycle_val(kind, 3, delta3, inv2_3, p_cubic, s1, s2)
                        - cocycle_val(kind, 3, delta3, inv2_3, p_cubic, s2, s1)
                        - cocycle_val(
                            kind, 3, delta3, inv2_3, p_cubic, ((0, 0), (0, 0), z0), s21
                        )
                    ) % 3
                    a_sum = ring_add(3, a1, a2)
                    b_sum = ring_add(3, b1, b2)
                    az = ring_mul(kind, 3, delta3, a_sum, z0)
                    bz = ring_mul(kind, 3, delta3, b_sum, z0)
                    tau_val = (
                        inv2_3 * (l0 * az[0] + l1 * az[1] - m0 * bz[0] - m1 * bz[1])
                    ) % 3
                    require(cubic_diff == tau_val, "cubic cancellation failed")

    total_p3_checked = 0
    for kind in (1, 2, 3):
        counts_k = {}
        for params in product(range(3), repeat=8):
            st = classify_stratum(kind, 3, delta3, qr3, params)
            counts_k[st] = counts_k.get(st, 0) + 1
            reg_c = count_omega_regular_fast(3, params, reps_3[kind])
            require(reg_c == expected_3[st][1], f"p=3 raw Irr mismatch on {st}")
            if counts_k[st] <= 2:
                mset = canonical_spectrum(kind, 3, delta3, params[:4], params[4:])
                require(mset == expected_3[st][2], f"p=3 dim multiset mismatch on {st}")
            total_p3_checked += 1
        for st, cnt_val in counts_k.items():
            require(cnt_val == expected_3[st][0], f"p=3 count mismatch on {st}")
    require(total_p3_checked == 19683, "p=3 total algebras != 19683")

    delta5 = 2
    inv2_5 = 3
    qr5 = {1, 4}
    r1_5, r2_5, r3_5 = eval_strata_polys(5)
    expected_5 = {
        row[0]: (row[1], row[2], row[3])
        for grp in (r1_5, r2_5, r3_5)
        for row in grp
    }
    reps_5 = {
        1: build_group_conj_forms(1, 5, delta5, inv2_5),
        2: build_group_conj_forms(2, 5, delta5, inv2_5),
        3: build_group_conj_forms(3, 5, delta5, inv2_5),
    }
    require(
        (len(reps_5[1]), len(reps_5[2]), len(reps_5[3])) == (649, 745, 841),
        "p=5 conj class count mismatch",
    )
    w_all_5 = list(product(range(5), repeat=4))
    lm_all_5 = list(product(range(5), repeat=4))
    for kind, strata_grp in ((1, r1_5), (2, r2_5), (3, r3_5)):
        counts_5 = {row[0]: 0 for row in strata_grp}
        rep_param_5 = {}
        if kind == 1:
            for w in w_all_5:
                p0 = (0, 0, 0, 0) + w
                st = classify_stratum(1, 5, delta5, qr5, p0)
                counts_5[st] += 1
                rep_param_5.setdefault(st, p0)
            for lm in lm_all_5:
                if lm == (0, 0, 0, 0):
                    continue
                l0, l1, m0, m1 = lm
                c1 = (delta5 * m0 * m0 - m1 * m1) % 5
                c2 = (delta5 * l0 * l0 - l1 * l1) % 5
                c3 = (m1 * l1 - delta5 * m0 * l0) % 5
                c4 = (m1 * l0 - m0 * l1) % 5
                require((c1, c2, c3, c4) != (0, 0, 0, 0), "R1 Phi1 zero functional")
                counts_5["R1-A1"] += 125
                counts_5["R1-A2"] += 500
                if "R1-A1" not in rep_param_5 or "R1-A2" not in rep_param_5:
                    for w in w_all_5:
                        st = classify_stratum(1, 5, delta5, qr5, lm + w)
                        rep_param_5.setdefault(st, lm + w)
        elif kind == 2:
            for lm in lm_all_5:
                l0, l1, m0, m1 = lm
                if l1 == 0 and m1 == 0:
                    for w in w_all_5:
                        p0 = lm + w
                        st = classify_stratum(2, 5, delta5, qr5, p0)
                        counts_5[st] += 1
                        rep_param_5.setdefault(st, p0)
                else:
                    c1 = (m1 * m1) % 5
                    c2 = (l1 * l1) % 5
                    c3 = (-l1 * m1) % 5
                    c4 = (m0 * l1 - l0 * m1) % 5
                    require((c1, c2, c3, c4) != (0, 0, 0, 0), "R2 Phi2A zero functional")
                    counts_5["R2-A1"] += 125
                    counts_5["R2-A2"] += 500
                    if "R2-A1" not in rep_param_5 or "R2-A2" not in rep_param_5:
                        for w in w_all_5:
                            st = classify_stratum(2, 5, delta5, qr5, lm + w)
                            rep_param_5.setdefault(st, lm + w)
        else:
            for lm in lm_all_5:
                l0, l1, m0, m1 = lm
                r_rk = (1 if (l0 != 0 or m0 != 0) else 0) + (
                    1 if (l1 != 0 or m1 != 0) else 0
                )
                if r_rk < 2:
                    for w in w_all_5:
                        p0 = lm + w
                        st = classify_stratum(3, 5, delta5, qr5, p0)
                        counts_5[st] += 1
                        rep_param_5.setdefault(st, p0)
                else:
                    c1 = (m0 * m1) % 5
                    c2 = (l0 * l1) % 5
                    c3 = (m0 * l1) % 5
                    c4 = (-l0 * m1) % 5
                    require((c1, c2, c3, c4) != (0, 0, 0, 0), "R3 bil zero functional")
                    counts_5["R3-A1"] += 125
                    counts_5["R3-A2"] += 500
                    if "R3-A1" not in rep_param_5 or "R3-A2" not in rep_param_5:
                        for w in w_all_5:
                            st = classify_stratum(3, 5, delta5, qr5, lm + w)
                            rep_param_5.setdefault(st, lm + w)
        require(sum(counts_5.values()) == 390625, "p=5 total != 390625")
        for row in strata_grp:
            st = row[0]
            require(counts_5[st] == expected_5[st][0], f"p=5 count mismatch on {st}")
            rp = rep_param_5[st]
            mset5 = canonical_spectrum(kind, 5, delta5, rp[:4], rp[4:])
            require(mset5 == expected_5[st][2], f"p=5 spectrum mismatch on {st}")
            reg5 = count_omega_regular_fast(5, rp, reps_5[kind])
            require(reg5 == expected_5[st][1], f"p=5 raw Irr mismatch on {st}")

    r0_counts_9 = {0: set(), 1: set(), 2: set()}
    reps_z9 = []
    for a in range(9):
        for b in range(9):
            gab = gcd_int(gcd_int(a, b), 9)
            cxy = [
                (x, y)
                for x in range(9)
                for y in range(9)
                if (x * b - a * y) % 9 == 0
            ]
            for c in range(gab):
                reps_z9.append((a, b, c, cxy))
    require(len(reps_z9) == 105, "H3(Z_9) conj count != 105")
    for r0 in range(9):
        for s0 in range(9):
            vr = 2 if r0 == 0 else (1 if r0 % 3 == 0 else 0)
            vs = 2 if s0 == 0 else (1 if s0 % 3 == 0 else 0)
            kd = min(vr, vs)
            rc = 0
            for a, b, c, cxy in reps_z9:
                if (r0 * a - s0 * b) % 9 != 0:
                    continue
                ok = True
                for x, y in cxy:
                    lhs = (r0 * 5 * a * a * y + s0 * (c * y + 5 * a * y * y)) % 9
                    rhs = (r0 * (x * c + 5 * x * x * b) + s0 * 5 * x * b * b) % 9
                    if lhs != rhs:
                        ok = False
                        break
                if ok:
                    rc += 1
            r0_counts_9[kd].add(rc)
    require(r0_counts_9 == {0: {9}, 1: {33}, 2: {105}}, "R0 Z_9 raw audit mismatch")
    return 19683, 1171875


def gi_add(u, v):
    return (u[0] * v[2] + v[0] * u[2], u[1] * v[2] + v[1] * u[2], u[2] * v[2])


def gi_sub(u, v):
    return (u[0] * v[2] - v[0] * u[2], u[1] * v[2] - v[1] * u[2], u[2] * v[2])


def gi_mul(u, v):
    r = u[0] * v[0] - u[1] * v[1]
    im = u[0] * v[1] + u[1] * v[0]
    d = u[2] * v[2]
    g = gcd_int(gcd_int(r, im), d)
    return (exact_div(r, g), exact_div(im, g), exact_div(d, g))


def gi_norm2(u):
    return rat_norm(u[0] * u[0] + u[1] * u[1], u[2] * u[2])


def rat_add(a, b):
    return rat_norm(a[0] * b[1] + b[0] * a[1], a[1] * b[1])


def rat_sub(a, b):
    return rat_norm(a[0] * b[1] - b[0] * a[1], a[1] * b[1])


def rat_mul(a, b):
    return rat_norm(a[0] * b[0], a[1] * b[1])


def rat_div(a, b):
    require(b[0] != 0, "rat zero div")
    return rat_norm(a[0] * b[1], a[1] * b[0])


def run_suite2():
    roots_mult = [(1, 0, 1), (1, 0, 1), (-1, 0, 1)]
    w_pt = (-1, 0, 3)
    centers = [(0, 0, 1), (3, 4, 10), (-6, 7, 5)]
    inv_sq = []
    tot_inv = (0, 1)
    for zj in roots_mult:
        nsq = gi_norm2(gi_sub(w_pt, zj))
        require(nsq[0] > 0, "zero distance in non-multiple w")
        inv_j = (nsq[1], nsq[0])
        inv_sq.append(inv_j)
        tot_inv = rat_add(tot_inv, inv_j)
    alphas = [rat_div(iv, tot_inv) for iv in inv_sq]
    require(alphas == [(1, 6), (1, 6), (2, 3)], "multiple-root alpha weights mismatch")
    for c_pt in centers:
        acc = (0, 1)
        wc2 = gi_norm2(gi_sub(w_pt, c_pt))
        for j, zj in enumerate(roots_mult):
            zc2 = gi_norm2(gi_sub(zj, c_pt))
            zw2 = gi_norm2(gi_sub(zj, w_pt))
            term = rat_sub(rat_sub(zc2, wc2), zw2)
            acc = rat_add(acc, rat_mul(alphas[j], term))
        require(acc == (0, 1), "harmonic orthogonal identity failed")

    for n in range(2, 26):
        mu1 = rat_norm(2 - n, n)
        one_minus_mu2 = rat_sub((1, 1), rat_mul(mu1, mu1))
        sq_sum = (0, 1)
        for k in range(n - 1):
            zk = rat_norm(n - 2 * k, n)
            zk1 = rat_norm(n - 2 * (k + 1), n)
            dk = rat_sub(zk, zk1)
            sq_sum = rat_add(sq_sum, rat_mul(dk, dk))
        require(sq_sum == one_minus_mu2, "anchor family L2 energy not tight")
        l_mov_sq = rat_norm(4 * (n - 1) * (n - 1), n * n)
        bound_sq = rat_mul((n - 1, 1), one_minus_mu2)
        require(l_mov_sq == bound_sq, "anchor family CS equality mismatch")
        if n <= 16:
            require(n - 1 < 16, "n<=16 strict bound failed")
        if n == 17:
            require(n - 1 == 16, "n=17 boundary value mismatch")

    test_roots = [(1, 0, 1), (0, 1, 1), (-3, 4, 5), (2, -1, 3), (-1, -2, 3)]
    n_deg = len(test_roots)
    coeffs = [(1, 0, 1)]
    for rt in test_roots:
        nxt = [(0, 0, 1)] * (len(coeffs) + 1)
        neg_rt = (-rt[0], -rt[1], rt[2])
        for idx, cf in enumerate(coeffs):
            nxt[idx] = gi_add(nxt[idx], cf)
            nxt[idx + 1] = gi_add(nxt[idx + 1], gi_mul(cf, neg_rt))
        coeffs = nxt
    mu_g = gi_mul((-coeffs[1][0], -coeffs[1][1], coeffs[1][2]), (1, 0, n_deg))
    m2_list = []
    cur_c = list(coeffs)
    for k in range(n_deg):
        deg_k = n_deg - k
        lead_inv = (cur_c[0][2], 0, cur_c[0][0])
        a1 = gi_mul(cur_c[1], lead_inv)
        mu_k = gi_mul((-a1[0], -a1[1], a1[2]), (1, 0, deg_k))
        require(gi_sub(mu_k, mu_g)[:2] == (0, 0), "centroid drift across derivatives")
        if deg_k >= 2:
            a2 = gi_mul(cur_c[2], lead_inv)
            s1_sq = gi_mul(a1, a1)
            p2 = gi_sub(s1_sq, gi_mul((2, 0, 1), a2))
            mean_sq = gi_mul(p2, (1, 0, deg_k))
            m2_k = gi_sub(mean_sq, gi_mul(mu_g, mu_g))
        else:
            m2_k = (0, 0, 1)
        m2_list.append(m2_k)
        if deg_k >= 1:
            cur_c = [gi_mul(cur_c[i], (deg_k - i, 0, 1)) for i in range(deg_k)]
    for k in range(n_deg):
        expected_m2 = gi_mul(m2_list[0], (n_deg - k - 1, 0, n_deg - 1))
        require(
            gi_sub(m2_list[k], expected_m2)[:2] == (0, 0),
            "m_{2,k} contraction ratio failed",
        )

    for num_x in range(1, 60):
        den_x = 100
        lhs = 16 * (den_x * den_x - num_x * num_x)
        rhs = (4 * den_x - num_x) * (4 * den_x - num_x)
        if num_x * 17 < 8 * den_x:
            require(lhs > rhs, "n=18 g(x) > 4 barrier check failed")
        elif num_x * 17 > 8 * den_x:
            require(lhs < rhs, "n=18 g(x) < 4 above 8_17 failed")
    require(289 < 64 * 17, "max delta^2 = 1_17 not inside (0, 8_17)")
    return True


def solve_neg_pell(d_val):
    a0 = 0
    bit = 1 << 30
    rem = d_val
    while bit > rem:
        bit >>= 2
    while bit != 0:
        if rem >= a0 + bit:
            rem -= a0 + bit
            a0 = (a0 >> 1) + bit
        else:
            a0 >>= 1
        bit >>= 2
    if a0 * a0 == d_val:
        return None
    m_v, d_v, a_v = 0, 1, a0
    p_prev, p_curr = 1, a0
    q_prev, q_curr = 0, 1
    period = 0
    while True:
        m_v = d_v * a_v - m_v
        d_v = exact_div(d_val - m_v * m_v, d_v)
        a_v = qdiv(a0 + m_v, d_v)
        p_prev, p_curr = p_curr, a_v * p_curr + p_prev
        q_prev, q_curr = q_curr, a_v * q_curr + q_prev
        period += 1
        if a_v == 2 * a0:
            break
    if period % 2 == 1:
        require(
            p_prev * p_prev - d_val * q_prev * q_prev == -1,
            "neg Pell check failed",
        )
        return (p_prev, q_prev)
    return None


def factor_over_basis(val, basis):
    rem = val
    exps = []
    for p in basis:
        c = 0
        while True:
            q, r = divmod(rem, p)
            if r != 0:
                break
            rem = q
            c += 1
        exps.append(c)
    return (rem == 1, tuple(exps))


def run_suite3():
    for k in range(-20, 40):
        uk = k * k + 1
        uk1 = (k + 1) * (k + 1) + 1
        idx = k * k + k + 1
        require(uk * uk1 == idx * idx + 1, "Stormer mult chain failed")

    b4 = (2, 5, 13, 17)
    s12_ks = [1, 2, 3, 4, 5, 7, 8, 13, 18, 21, 38, 47]
    s12_exps = {}
    for k in s12_ks:
        ok, exps = factor_over_basis(k * k + 1, b4)
        require(ok, f"S12 element k={k} not B4-smooth")
        s12_exps[k] = exps
    require(s12_exps[47] == (1, 1, 1, 1), "u_47 factorization mismatch")

    unimodular_15 = 0
    for v_mask in range(1, 16):
        v2 = tuple((v_mask >> i) & 1 for i in range(4))
        qnr_ks = [
            k
            for k in s12_ks
            if sum(s12_exps[k][i] * v2[i] for i in range(4)) % 2 == 1
        ]
        require(len(qnr_ks) >= 4, "fewer than 4 QNR rows in S12")
        g_det = 0
        for comb in combinations(qnr_ks, 4):
            d_val = abs(det_bareiss([s12_exps[k] for k in comb]))
            if d_val != 0:
                g_det = gcd_int(g_det, d_val)
        require(g_det == 1, f"S12 config {v2} not unimodular")
        unimodular_15 += 1
        if v2 == (0, 0, 0, 1):
            require(qnr_ks == [4, 13, 21, 47], "v2=(0,0,0,1) rows mismatch")
            require(
                det_bareiss([s12_exps[k] for k in qnr_ks]) == 1,
                "v2=(0,0,0,1) det != 1",
            )
        if v2 == (1, 1, 1, 0):
            d_old = det_bareiss([s12_exps[k] for k in (1, 2, 18, 38)])
            d_new = det_bareiss([s12_exps[k] for k in (1, 2, 18, 47)])
            require(
                d_old == 2 and d_new == 1,
                "v2=(1,1,1,0) det correction failed",
            )
    require(unimodular_15 == 15, "S12 unimodular count != 15")

    b5 = (2, 5, 13, 17, 29)
    stormer_b5 = {}
    for mask in range(1, 32):
        d_sqf = 1
        for i in range(5):
            if (mask >> i) & 1:
                d_sqf *= b5[i]
        sol = solve_neg_pell(d_sqf)
        if sol is not None:
            x1, y1 = sol
            xk, yk = x1, y1
            u2, v2_p = x1 * x1 + d_sqf * y1 * y1, 2 * x1 * y1
            for _ in range(16):
                ok, exps = factor_over_basis(xk * xk + 1, b5)
                if ok:
                    stormer_b5[xk] = exps
                xk, yk = xk * u2 + d_sqf * yk * v2_p, xk * v2_p + yk * u2
    require(len(stormer_b5) == 22, "Stormer B5 total smooth count != 22")
    s15_ks = [1, 2, 3, 4, 5, 8, 12, 13, 17, 18, 21, 47, 70, 157, 307]
    for k in s15_ks:
        require(k in stormer_b5, "S15 element missing from Stormer B5")
    uni_b5 = 0
    for v_mask in range(1, 32):
        v2 = tuple((v_mask >> i) & 1 for i in range(5))
        qnr_ks = [
            k
            for k in s15_ks
            if sum(stormer_b5[k][i] * v2[i] for i in range(5)) % 2 == 1
        ]
        require(len(qnr_ks) >= 5, "S15 QNR rows < 5")
        g_det = 0
        for comb in combinations(qnr_ks, 5):
            d_val = abs(det_bareiss([stormer_b5[k] for k in comb]))
            if d_val != 0:
                g_det = gcd_int(g_det, d_val)
                if g_det == 1:
                    break
        if v2 == (0, 0, 0, 0, 1):
            require(g_det == 5, "B5 (0,0,0,0,1) det gcd != 5")
        else:
            require(g_det == 1, f"B5 config {v2} not unimodular")
            uni_b5 += 1
    require(uni_b5 == 30, "B5 unimodular count != 30")
    for k, exps in stormer_b5.items():
        if exps[4] % 2 == 1:
            rel_mod5 = (-exps[1] + 2 * exps[2] + exps[3] + exps[4]) % 5
            require(rel_mod5 == 0, "B5 mod-5 hyperplane law violated")

    b6 = (2, 5, 13, 17, 29, 37)
    s20_ks = [
        1, 2, 3, 4, 5, 6, 8, 12, 13, 17,
        18, 31, 43, 47, 157, 191, 302, 307, 327, 18543,
    ]
    s20_exps = {}
    for k in s20_ks:
        ok, exps = factor_over_basis(k * k + 1, b6)
        require(ok, f"S20 element k={k} not B6-smooth")
        s20_exps[k] = exps
    uni_b6 = 0
    for v_mask in range(1, 64):
        v2 = tuple((v_mask >> i) & 1 for i in range(6))
        qnr_ks = [
            k
            for k in s20_ks
            if sum(s20_exps[k][i] * v2[i] for i in range(6)) % 2 == 1
        ]
        require(len(qnr_ks) >= 6, "S20 QNR rows < 6")
        found_one = False
        for comb in combinations(qnr_ks, 6):
            if abs(det_bareiss([s20_exps[k] for k in comb])) == 1:
                found_one = True
                break
        require(found_one, f"B6 config {v2} missing unimodular witness")
        uni_b6 += 1
    require(uni_b6 == 63, "B6 unimodular count != 63")
    return unimodular_15, uni_b5, uni_b6


def check_finite_ring_collapse(elts, one_idx, zero_idx, mul_fn, sub_fn):
    n_el = len(elts)
    units = set()
    idems = set()
    for i in range(n_el):
        if i != zero_idx and mul_fn(i, i) == i:
            idems.add(i)
        has_r = any(mul_fn(i, j) == one_idx for j in range(n_el))
        has_l = any(mul_fn(j, i) == one_idx for j in range(n_el))
        if has_r and has_l:
            units.add(i)
    nabla_hat = set()
    nabla_tilde = set()
    tot_set = set()
    for r in range(n_el):
        if all(sub_fn(one_idx, mul_fn(s, r)) in units for s in range(n_el)):
            nabla_hat.add(r)
        ok_tilde = True
        for s in range(n_el):
            x = sub_fn(one_idx, mul_fn(s, r))
            if any(t != zero_idx and mul_fn(t, x) == zero_idx for t in range(n_el)):
                ok_tilde = False
                break
        if ok_tilde:
            nabla_tilde.add(r)
        if all(mul_fn(s, r) not in idems for s in range(n_el)):
            tot_set.add(r)
    require(
        nabla_hat == nabla_tilde and nabla_tilde == tot_set,
        "Artinian collapse failed",
    )
    return len(nabla_hat)


def run_suite4():
    for a in (-2, -1, 0, 1, 2, 3):
        for b in (0, 1):
            for d in (0, 1):
                in_tot = d == 0 and a not in (1, -1)
                in_tilde = True
                for x in range(-3, 4):
                    for y in (0, 1):
                        for z in (0, 1):
                            u11 = 1 - x * a
                            u12 = (x * b + y * d) % 2
                            u22 = (1 - z * d) % 2
                            for p_v in (-2, -1, 0, 1, 2):
                                for q_v in (0, 1):
                                    for w_v in (0, 1):
                                        if (p_v, q_v, w_v) == (0, 0, 0):
                                            continue
                                        c_ann = (
                                            p_v * u11 == 0
                                            and (p_v * u12 + q_v * u22) % 2 == 0
                                            and (w_v * u22) % 2 == 0
                                        )
                                        if c_ann:
                                            in_tilde = False
                require(in_tot == in_tilde, "R_4.1 tilde_nabla != Tot")

    e_f22 = [(0, 0), (1, 0), (0, 1), (1, 1)]
    j1 = check_finite_ring_collapse(
        e_f22,
        3,
        0,
        lambda i, j: e_f22.index(
            (e_f22[i][0] & e_f22[j][0], e_f22[i][1] & e_f22[j][1])
        ),
        lambda i, j: e_f22.index(
            (e_f22[i][0] ^ e_f22[j][0], e_f22[i][1] ^ e_f22[j][1])
        ),
    )
    require(j1 == 1, "J(F2xF2) size != 1")

    e_t2 = list(product(range(2), repeat=3))
    j2 = check_finite_ring_collapse(
        e_t2,
        e_t2.index((1, 0, 1)),
        0,
        lambda i, j: e_t2.index(
            (
                e_t2[i][0] & e_t2[j][0],
                (e_t2[i][0] & e_t2[j][1]) ^ (e_t2[i][1] & e_t2[j][2]),
                e_t2[i][2] & e_t2[j][2],
            )
        ),
        lambda i, j: e_t2.index(tuple(e_t2[i][t] ^ e_t2[j][t] for t in range(3))),
    )
    require(j2 == 2, "J(T2(F2)) size != 2")

    e_r8 = list(product(range(2), repeat=3))
    j3 = check_finite_ring_collapse(
        e_r8,
        e_r8.index((1, 0, 0)),
        0,
        lambda i, j: e_r8.index(
            (
                e_r8[i][0] & e_r8[j][0],
                (e_r8[i][0] & e_r8[j][1]) ^ (e_r8[i][1] & e_r8[j][0]),
                (e_r8[i][0] & e_r8[j][2]) ^ (e_r8[i][2] & e_r8[j][0]),
            )
        ),
        lambda i, j: e_r8.index(tuple(e_r8[i][t] ^ e_r8[j][t] for t in range(3))),
    )
    require(j3 == 4, "J(R8) size != 4")

    def rinf_mul(u, v):
        ax, py = u
        bx, qy = v
        cx = (ax & qy[0]) ^ (bx & py[0])
        deg_u = len(py)
        deg_v = len(qy)
        ry = [0] * (deg_u + deg_v - 1)
        for i in range(deg_u):
            if py[i]:
                for j in range(deg_v):
                    ry[i + j] ^= qy[j]
        while len(ry) > 1 and ry[-1] == 0:
            ry.pop()
        return (cx, tuple(ry))

    def rinf_sub1(u):
        ax, py = u
        ry = list(py)
        ry[0] ^= 1
        while len(ry) > 1 and ry[-1] == 0:
            ry.pop()
        return (ax, tuple(ry))

    s_pool = [(ax, py) for ax in (0, 1) for py in product(range(2), repeat=4)]
    el_x = (1, (0,))
    el_y = (0, (0, 1))
    el_1y = (0, (1, 1))
    for s in s_pool:
        u_x = rinf_sub1(rinf_mul(s, el_x))
        require(u_x[1] == (1,), "x not in J(R_inf)")
        u_y = rinf_sub1(rinf_mul(s, el_y))
        require(u_y[1][0] == 1, "1 - s*y constant term != 1")
        sr_1y = rinf_mul(s, el_1y)
        require(
            sr_1y == (0, (0,)) or rinf_mul(sr_1y, sr_1y) != sr_1y,
            "1+y generated nonzero idempotent",
        )
    ann_1y = rinf_mul(el_x, rinf_sub1(rinf_mul((0, (1,)), el_1y)))
    require(ann_1y == (0, (0,)), "1+y failed to exit tilde_nabla")

    w_mod = 10101
    for n in range(60):
        xn = pow(10, n, w_mod) + 3367 * n + 9980
        require(gcd_int(xn, w_mod) > 1, "REF hybrid cover failed")

    wheels = [
        (1, 2, 1, 1, [3, 5, 7]),
        (1, 2, 1, 1, [5, 7, 11]),
        (1, 10, 1, 1, [7, 11, 13]),
        (1, 2, 3, 3, [3, 5, 7]),
    ]
    for k_v, a_v, b_v, c_v, plist in wheels:
        d_ord = 1
        for p in plist:
            ord_p = 1
            cur = a_v % p
            while cur != 1:
                cur = (cur * a_v) % p
                ord_p += 1
            d_ord = exact_div(d_ord * ord_p, gcd_int(d_ord, ord_p))
        u_primes = [p for p in plist if (b_v % p != 0) and (d_ord % p != 0)]
        core_primes = [p for p in plist if p not in u_primes]
        per_core = d_ord
        for p in core_primes:
            if b_v % p != 0:
                per_core = exact_div(per_core * p, gcd_int(per_core, p))
        per_full = per_core
        for p in u_primes:
            per_full = per_full * p
        s_core = sum(
            1
            for n in range(per_core)
            if all(
                (k_v * pow(a_v, n, p) + b_v * n + c_v) % p != 0
                for p in core_primes
            )
        )
        s_full = sum(
            1
            for n in range(per_full)
            if all((k_v * pow(a_v, n, p) + b_v * n + c_v) % p != 0 for p in plist)
        )
        prod_u = 1
        for p in u_primes:
            prod_u *= p - 1
        require(s_full == s_core * prod_u, "REF wheel survival formula failed")

    lp_cases = [
        (32, 16, (2, 15), (11, 15), (19, 240), 5, 4, 16),
        (16, 2, (5, 62), (26, 31), (9, 124), 6, 4, 16),
        (16, 4, (5, 62), (26, 31), (9, 124), 6, 4, 16),
        (16, 8, (5, 62), (26, 31), (9, 124), 6, 3, 16),
        (8, 16, (2, 15), (11, 15), (19, 240), 5, 3, 16),
        (8, 32, (3, 14), (4, 7), (3, 28), 4, 2, 16),
        (8, 64, (1, 3), (1, 3), (1, 6), 3, 2, 16),
        (8, 128, (1, 2), (0, 1), (1, 4), 2, 1, 16),
        (8, 256, (1, 2), (0, 1), (1, 4), 1, 1, 16),
        (8, 8, (5, 62), (26, 31), (9, 124), 6, 3, 9),
    ]
    for q_v, z_v, al, be, ga, imax, jmax, target_e in lp_cases:
        for i in range(1, imax + 1):
            lhs_i = rat_sub((i, 1), rat_add(rat_mul(al, (1 << i, 1)), be))
            require(lhs_i[0] >= 0, "Harada LP i-constraint failed")
        for j in range(1, jmax + 1):
            rhs_j = rat_sub(rat_add(rat_mul(ga, (1 << (2 * j), 1)), be), (j, 1))
            require(rhs_j[0] >= 0, "Harada LP j-constraint failed")
        bd = rat_sub(
            rat_add(
                rat_mul((1024, 1), rat_sub(al, ga)),
                rat_mul(rat_add(ga, be), (q_v, 1)),
            ),
            rat_mul(rat_add(al, be), (z_v, 1)),
        )
        q_fl, r_fl = divmod(bd[0], bd[1])
        ceil_e = q_fl + (1 if r_fl != 0 else 0)
        require(ceil_e >= target_e, "Harada LP bound below target_e")

    for n in range(4, 33):
        c_lg = 0
        while (1 << c_lg) < n:
            c_lg += 1
        beta_1 = n * (c_lg + 1) - (1 << c_lg) + 1
        beta_2 = n
        for k in range(2, n + 1):
            ck = 0
            while (1 << ck) < k:
                ck += 1
            beta_2 += ck
        require(beta_1 == beta_2, "Petrov-Potapov tree formula mismatch")
        require(2 * beta_1 < n * (n + 1), "Petrov-Potapov Conj 6.3 refutation failed")
    return True


MUTATIONS = [
    (
        "M01_R1_PHI1_SIGN",
        "(delta * m0 * m0 -",
        " m1 * m1) * w1",
        "(delta * m0 * m0 + m1 * m1) * w1",
    ),
    (
        "M02_R2_PHI2A_SIGN",
        "+ (m0 * l1 -",
        " l0 * m1) * w4",
        "- (m0 * l1 - l0 * m1) * w4",
    ),
    (
        "M03_R3_DETW_SIGN",
        "det_w = (w1 * w2 +",
        " w3 * w4) % p",
        "det_w = (w1 * w2 - w3 * w4) % p",
    ),
    (
        "M04_R3_SYMP_TRANSPOSE",
        "v0 = (m0 * w1 -",
        " l0 * w4) % p",
        "v0 = (l0 * w1 - m0 * w4) % p",
    ),
    (
        "M05_BURNSIDE_EXP",
        "pow(p, 2 *",
        " d)",
        "pow(p, d)",
    ),
    (
        "M06_CANONICAL_SEC_CUBIC",
        "l0 * az[0] + l1 * az[1] -",
        " m0 * bz[0] - m1 * bz[1]",
        "l0 * az[0] + l1 * az[1] + m0 * bz[0] + m1 * bz[1]",
    ),
    (
        "M07_ORTHO_ENERGY_SIGN",
        "term = rat_sub(rat_sub(zc2, wc2),",
        " zw2)",
        "term = rat_add(rat_sub(zc2, wc2), zw2)",
    ),
    (
        "M08_ANCHOR_CS_BOUND",
        "bound_sq = rat_mul((n - 1,",
        " 1), one_minus_mu2)",
        "bound_sq = rat_mul((n - 2, 1), one_minus_mu2)",
    ),
    (
        "M09_MOMENT_M2K_RATIO",
        "expected_m2 = gi_mul(m2_list[0], (n_deg - k - 1, 0,",
        " n_deg - 1))",
        "expected_m2 = gi_mul(m2_list[0], (n_deg - k - 1, 0, n_deg))",
    ),
    (
        "M10_N18_BARRIER_THRESH",
        "if num_x * 17 <",
        " 8 * den_x:",
        "if num_x * 17 < 12 * den_x:",
    ),
    (
        "M11_STORMER_MULT_IDX",
        "idx = k * k +",
        " k + 1",
        "idx = k * k + k - 1",
    ),
    (
        "M12_S12_V2_1110_DET",
        "d_old == 2 and d_new ==",
        " 1,",
        "d_old == 2 and d_new == 2,",
    ),
    (
        "M13_B5_MOD5_HYPERPLANE",
        "rel_mod5 = (-exps[1] + 2 * exps[2] +",
        " exps[3] + exps[4]) % 5",
        "rel_mod5 = (-exps[1] + 3 * exps[2] + exps[3] + exps[4]) % 5",
    ),
    (
        "M14_B6_UNIMODULAR_CNT",
        "require(uni_b6 ==",
        " 63,",
        "require(uni_b6 == 62,",
    ),
    (
        "M15_R41_TOT_COND",
        "in_tot = d == 0 and a not in (1,",
        " -1)",
        "in_tot = d == 0 and a != 1",
    ),
    (
        "M16_RINF_1Y_ANN",
        "ann_1y = rinf_mul(el_x,",
        " rinf_sub1(rinf_mul((0, (1,)), el_1y)))",
        "ann_1y = rinf_mul(el_y, rinf_sub1(rinf_mul((0, (1,)), el_1y)))",
    ),
    (
        "M17_M219_HYBRID_CONST",
        "xn = pow(10, n, w_mod) + 3367 * n +",
        " 9980",
        "xn = pow(10, n, w_mod) + 3367 * n + 9981",
    ),
    (
        "M18_HARADA_1024_TARGET",
        "(16, 8, (5, 62), (26, 31), (9, 124), 6, 3,",
        " 16),",
        "(16, 8, (5, 62), (26, 31), (9, 124), 6, 3, 17),",
    ),
]


def self_audit_source(src):
    for idx, ch in enumerate(src):
        code = ord(ch)
        require(code < 128, f"non-ASCII char at {idx}")
        require(code != 47, f"forbidden slash char 47 at {idx}")
    for lno, line in enumerate(src.splitlines(), 1):
        require(len(line) <= 120, f"line {lno} exceeds 120 bytes")
    tree = ast.parse(src, feature_version=(3, 9))
    for node in ast.walk(tree):
        require(not isinstance(node, ast.Div), "forbidden ast.Div")
        require(not isinstance(node, ast.FloorDiv), "forbidden ast.FloorDiv")
        require(not isinstance(node, ast.Assert), "forbidden ast.Assert")
        bad_f = "flo" + "at"
        bad_b = "by" + "tes"
        if isinstance(node, ast.Constant):
            tname = type(node.value).__name__
            require(tname != bad_f, "forbidden fp literal")
            require(tname != bad_b, "forbidden raw-byte literal")
        if isinstance(node, ast.Name):
            require(node.id != bad_f, "forbidden fp call")


def run_mutations(src):
    require(len(MUTATIONS) >= 16, "fewer than 16 mutations")
    killed = 0
    for tag, left_a, right_a, repl in MUTATIONS:
        anchor = left_a + right_a
        require(src.count(anchor) == 1, f"anchor count != 1 for {tag}")
        mut_src = src.replace(anchor, repl, 1)
        proc = subprocess.run(
            [sys.executable, "-B", "-S", "-", "--child-mutant"],
            input=mut_src,
            capture_output=True,
            text=True,
            encoding="utf-8",
        )
        require(
            proc.returncode == 31 and proc.stderr == "",
            f"mutant survived or crashed: {tag} rc={proc.returncode}",
        )
        killed += 1
    return killed


def main():
    is_child = "--child-mutant" in sys.argv
    try:
        p3_tot, p5_tot = run_suite1()
        run_suite2()
        u4, u5, u6 = run_suite3()
        run_suite4()
        if not is_child:
            with open(__file__, "r", encoding="ascii") as fh:
                src = fh.read()
            self_audit_source(src)
            killed = run_mutations(src)
            summary = (
                f"INDEPENDENT_COLD_AUDIT_HATUI_P2_VERIFY_PASS|p3_algebras={p3_tot}|p5_algebras={p5_tot}"
                f"|stormer_uni={u4}_{u5}_{u6}|mutants_killed={killed}_{len(MUTATIONS)}"
            )
            digest = hashlib.sha256(summary.encode("ascii")).hexdigest()[:16]
            sys.stdout.write(f"{summary}|sha256={digest}" + chr(10))
    except CheckError:
        if is_child:
            sys.exit(31)
        raise


if __name__ == "__main__":
    main()
