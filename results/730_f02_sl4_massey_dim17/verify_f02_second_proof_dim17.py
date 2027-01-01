"""Exponential-free second proof and dim TC = 17 certificate for SL_4(4_1).

Run without arguments, with or without -O, under pure stdlib (-B -S).
"""
import ast
import hashlib
import itertools
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from pathlib import Path

EXPECTED_MUTANT_COUNT = 28


class Failure(Exception):
    pass


def need(value, label):
    if not value:
        raise Failure(label)


def q_mmul(a, b):
    n = len(a)
    return [[sum(a[i][k] * b[k][j] for k in range(n)) for j in range(n)] for i in range(n)]


def q_det4(a):
    total = F(0)
    for p in itertools.permutations(range(4)):
        inv = sum(p[i] > p[j] for i in range(4) for j in range(i + 1, 4))
        prod = F(1)
        for i in range(4):
            prod *= a[i][p[i]]
        total += prod if inv % 2 == 0 else -prod
    return total


def q_rref(rows, ncols):
    a = [[F(x) for x in r] for r in rows]
    piv = []
    for j in range(ncols):
        i = len(piv)
        k = next((r for r in range(i, len(a)) if a[r][j]), None)
        if k is None:
            continue
        a[i], a[k] = a[k], a[i]
        inv = F(1, a[i][j])
        a[i] = [x * inv if x else F(0) for x in a[i]]
        for r, row in enumerate(a):
            if r != i and row[j]:
                c = row[j]
                a[r] = [x - c * y if y else x for x, y in zip(row, a[i])]
        piv.append(j)
    return a, piv


def q_rank(rows, ncols):
    return len(q_rref(rows, ncols)[1])


def q_kernel(rows, ncols):
    rr, pp = q_rref(rows, ncols)
    return [[F(1) if j == f else (-rr[pp.index(j)][f] if j in pp else F(0))
             for j in range(ncols)] for f in range(ncols) if f not in pp]


def q_solve(mat, rhs):
    n = len(mat[0])
    rr, pp = q_rref([list(row) + [F(y)] for row, y in zip(mat, rhs)], n)
    need(not any(row[-1] for row in rr[len(pp):]), "linear.solve")
    return [rr[pp.index(i)][-1] if i in pp else F(0) for i in range(n)]


def q_inv_det(mat):
    n = len(mat)
    a = [[F(x) for x in row] + [F(1 if i == j else 0) for j in range(n)]
         for i, row in enumerate(mat)]
    det = F(1)
    for col in range(n):
        piv = next((r for r in range(col, n) if a[r][col]), None)
        need(piv is not None, "matrix.singular")
        if piv != col:
            a[col], a[piv] = a[piv], a[col]
            det = -det
        pv = a[col][col]
        det *= pv
        invp = F(1, pv)
        a[col] = [x * invp for x in a[col]]
        for r in range(n):
            if r != col and a[r][col]:
                fac = a[r][col]
                a[r] = [x - fac * y for x, y in zip(a[r], a[col])]
    return det, [row[n:] for row in a]


def sl4_basis():
    out = []
    for k in range(3):
        m = [[F(0)] * 4 for _ in range(4)]
        m[k][k] = F(1)
        m[k + 1][k + 1] = F(-1)
        out.append(m)
    for i in range(4):
        for j in range(4):
            if i != j:
                m = [[F(0)] * 4 for _ in range(4)]
                m[i][j] = F(1)
                out.append(m)
    return out


def sl4_coords(mat):
    tr = sum(mat[i][i] for i in range(4))
    need(tr == 0, "sl4.trace")
    out = [sum(mat[i][i] for i in range(k + 1)) for k in range(3)]
    for i in range(4):
        for j in range(4):
            if i != j:
                out.append(mat[i][j])
    return out


def mat_from_sl4(vec):
    bas = sl4_basis()
    out = [[F(0)] * 4 for _ in range(4)]
    for c, b in zip(vec, bas):
        if c:
            for i in range(4):
                for j in range(4):
                    if b[i][j]:
                        out[i][j] += c * b[i][j]
    return out


def base_m0():
    m0 = [[F(0), F(-1), F(0), F(0)],
          [F(1), F(3), F(0), F(0)],
          [F(0), F(0), F(1), F(1)],
          [F(0), F(0), F(0), F(1)]]
    m0i = [[F(3), F(1), F(0), F(0)],
           [F(-1), F(0), F(0), F(0)],
           [F(0), F(0), F(1), F(-1)],
           [F(0), F(0), F(0), F(1)]]
    return m0, m0i


def p_add(a, b):
    c = dict(a)
    for k, v in b.items():
        nv = c.get(k, F(0)) + v
        if nv:
            c[k] = nv
        elif k in c:
            del c[k]
    return c


def p_scale(s, a):
    if not s:
        return {}
    return {k: s * v for k, v in a.items()}


def p_mul(a, b, maxd):
    c = {}
    for k1, v1 in a.items():
        d1 = sum(k1)
        for k2, v2 in b.items():
            if d1 + sum(k2) <= maxd:
                k = tuple(x + y for x, y in zip(k1, k2))
                c[k] = c.get(k, F(0)) + v1 * v2
    return {k: v for k, v in c.items() if v}


def p_deg(p, d):
    return {k: v for k, v in p.items() if sum(k) == d}


def p_mod_s3(p):
    return {k: v for k, v in p.items() if k[2] == 0}


def mp_add(a, b):
    return [[p_add(a[i][j], b[i][j]) for j in range(4)] for i in range(4)]


def mp_sub(a, b):
    return [[p_add(a[i][j], p_scale(F(-1), b[i][j])) for j in range(4)] for i in range(4)]


def mp_mul(a, b, maxd):
    c = [[{} for _ in range(4)] for _ in range(4)]
    for i in range(4):
        for k in range(4):
            aik = a[i][k]
            if not aik:
                continue
            for j in range(4):
                bkj = b[k][j]
                if bkj:
                    c[i][j] = p_add(c[i][j], p_mul(aik, bkj, maxd))
    return c


def mp_det4(mat, maxd):
    total = {}
    for p in itertools.permutations(range(4)):
        inv = sum(p[i] > p[j] for i in range(4) for j in range(i + 1, 4))
        zkey = None
        for row in mat:
            for cell in row:
                if cell:
                    zkey = (0,) * len(next(iter(cell)))
                    break
            if zkey is not None:
                break
        term = {zkey: F(1 if inv % 2 == 0 else -1)}
        for i in range(4):
            term = p_mul(term, mat[i][p[i]], maxd)
            if not term:
                break
        if term:
            total = p_add(total, term)
    return total


def poly1_inv(mat, maxd):
    # mat = I + N where N has degree >= 1 in 1 variable (key=(d,))
    ident = [[{(0,): F(1)} if i == j else {} for j in range(4)] for i in range(4)]
    nmat = [[{k: v for k, v in mat[i][j].items() if k[0] >= 1} for j in range(4)] for i in range(4)]
    inv = [row[:] for row in ident]
    cur = [row[:] for row in ident]
    for d in range(1, maxd + 1):
        cur = mp_mul(cur, nmat, maxd)
        sgn = F(-1) if d % 2 else F(1)
        for i in range(4):
            for j in range(4):
                if cur[i][j]:
                    inv[i][j] = p_add(inv[i][j], p_scale(sgn, cur[i][j]))
    return inv


def check_centralizer():
    m0, m0i = base_m0()
    ident = [[F(1 if i == j else 0) for j in range(4)] for i in range(4)]
    need(q_det4(m0) == 1 and q_mmul(m0, m0i) == ident, "base.sl4")
    bas = sl4_basis()
    adj_cols = []
    for x in bas:
        diff = q_mmul(q_mmul(m0, x), m0i)
        res = [[x[i][j] - diff[i][j] for j in range(4)] for i in range(4)]
        adj_cols.append(sl4_coords(res))
    d0 = [[adj_cols[c][r] for c in range(15)] for r in range(15)]
    h0_vecs = q_kernel(d0, 15)
    b1_dim = q_rank(d0, 15)
    need(len(h0_vecs) == 3 and b1_dim == 12, "centralizer.dims")
    h0_mats = [mat_from_sl4(v) for v in h0_vecs]
    for x in h0_mats:
        for y in h0_mats:
            xy = q_mmul(x, y)
            yx = q_mmul(y, x)
            need(xy == yx, "centralizer.abelian")
    # Explicit orthogonal basis of H^0 for restricted sl_4 trace form tr(XY)
    e34 = [[F(1 if (i, j) == (2, 3) else 0) for j in range(4)] for i in range(4)]
    c_sh = [[F(-3, 2), F(-1), F(0), F(0)],
            [F(1), F(3, 2), F(0), F(0)],
            [F(0), F(0), F(0), F(0)],
            [F(0), F(0), F(0), F(0)]]
    d_sh = [[F(-1 if i < 2 else 1) if i == j else F(0) for j in range(4)] for i in range(4)]
    explicit = [e34, c_sh, d_sh]
    for x in explicit:
        need(q_mmul(q_mmul(m0, x), m0i) == x, "centralizer.basis")
    need(q_rank([sl4_coords(x) for x in explicit], 15) == 3, "centralizer.span")
    gram = [[sum(q_mmul(x, y)[i][i] for i in range(4)) for y in explicit] for x in explicit]
    want_gram = [[F(0), F(0), F(0)], [F(0), F(5, 2), F(0)], [F(0), F(0), F(4)]]
    need(gram == want_gram, "killing.radical")
    msg = "CENTRALIZER %d %d RADICAL_1D_E34 %s %s" % (
        len(h0_vecs), b1_dim, gram[1][1], gram[2][2])
    return [sl4_coords(q_mmul(q_mmul(m0, x), m0i)) for x in bas], d0, msg


def check_poly_jet():
    m0, m0i = base_m0()
    m0p = [[{(0,): m0[i][j]} if m0[i][j] else {} for j in range(4)] for i in range(4)]
    m0ip = [[{(0,): m0i[i][j]} if m0i[i][j] else {} for j in range(4)] for i in range(4)]
    ident = [[{(0,): F(1)} if i == j else {} for j in range(4)] for i in range(4)]
    # Pure polynomial SL_4 jet (zero exponentials):
    # u_a = H2 + E14, u_b = H2; w_poly_a = -2/5 E13 + 3/5 E23 + 1/2(E22+E33)
    ua = [[F(0)] * 4 for _ in range(4)]
    ub = [[F(0)] * 4 for _ in range(4)]
    ua[1][1] = F(1)
    ua[2][2] = F(-1)
    ua[0][3] = F(1)
    ub[1][1] = F(1)
    ub[2][2] = F(-1)
    wa = [[F(0)] * 4 for _ in range(4)]
    wb = [[F(0)] * 4 for _ in range(4)]
    wa[0][2] = F(-2, 5)
    wa[1][2] = F(3, 5)
    wa[1][1] = F(1, 2)
    wa[2][2] = F(1, 2)
    wb[1][1] = F(1, 2)
    wb[2][2] = F(1, 2)

    def make_l(u, w):
        out = [[{} for _ in range(4)] for _ in range(4)]
        for i in range(4):
            for j in range(4):
                cell = {}
                if i == j:
                    cell[(0,)] = F(1)
                if u[i][j]:
                    cell[(1,)] = u[i][j]
                if w[i][j]:
                    cell[(2,)] = w[i][j]
                out[i][j] = cell
        return out

    la = make_l(ua, wa)
    lb = make_l(ub, wb)
    need(mp_det4(la, 2) == {(0,): F(1)}, "polyjet.det.a")
    need(mp_det4(lb, 2) == {(0,): F(1)}, "polyjet.det.b")

    # Verify R^(2)(u, 0) = -E24 on zero-w affine jet
    la0 = make_l(ua, [[F(0)] * 4 for _ in range(4)])
    lb0 = make_l(ub, [[F(0)] * 4 for _ in range(4)])
    b0 = mp_mul(lb0, m0p, 2)
    bi0 = mp_mul(m0ip, poly1_inv(lb0, 2), 2)
    u0 = mp_mul(la0, poly1_inv(lb0, 2), 2)
    ui0 = poly1_inv(u0, 2)
    f0 = mp_sub(mp_mul(mp_mul(u0, mp_mul(mp_mul(bi0, ui0, 2), b0, 2), 2), u0, 2),
                mp_mul(mp_mul(mp_mul(b0, u0, 2), bi0, 2), ui0, 2))
    r2_only = [[f0[i][j].get((2,), F(0)) for j in range(4)] for i in range(4)]
    want_r2 = [[F(-1) if (i, j) == (1, 3) else F(0) for j in range(4)] for i in range(4)]
    need(r2_only == want_r2, "polyjet.r2")

    # Full degree-3 polynomial evaluation of F(U, B) = U (B^-1 U^-1 B) U - (B U B^-1) U^-1
    bmat = mp_mul(lb, m0p, 3)
    bimat = mp_mul(m0ip, poly1_inv(lb, 3), 3)
    umat = mp_mul(la, poly1_inv(lb, 3), 3)
    uimat = poly1_inv(umat, 3)
    fjet = mp_sub(mp_mul(mp_mul(umat, mp_mul(mp_mul(bimat, uimat, 3), bmat, 3), 3), umat, 3),
                  mp_mul(mp_mul(mp_mul(bmat, umat, 3), bimat, 3), uimat, 3))
    for deg in (0, 1, 2):
        for i in range(4):
            for j in range(4):
                need(fjet[i][j].get((deg,), F(0)) == 0, "polyjet.vanish.%d" % deg)
    r3 = [[fjet[i][j].get((3,), F(0)) for j in range(4)] for i in range(4)]
    want_r3 = [[F(0)] * 4 for _ in range(4)]
    want_r3[0][2] = F(3, 5)
    want_r3[1][2] = F(-12, 5)
    want_r3[1][3] = F(23, 10)
    need(r3 == want_r3, "polyjet.r3")
    psi_val = 2 * r3[0][2] + 3 * r3[1][2]
    need(psi_val == -6, "polyjet.psi")
    # Also verify exact group-word identity W(A,B) - I = F(U,B) * B * (B^-1 A B A^-1 B^-1) mod t^4
    amat = mp_mul(la, m0p, 3)
    aimat = mp_mul(m0ip, poly1_inv(la, 3), 3)
    wmat = ident
    for step in (amat, bimat, aimat, bmat, amat, bimat, amat, bmat, aimat, bimat):
        wmat = mp_mul(wmat, step, 3)
    rhs = mp_mul(fjet, mp_mul(bmat, mp_mul(mp_mul(mp_mul(bimat, amat, 3),
                                                  mp_mul(bmat, aimat, 3), 3), bimat, 3), 3), 3)
    need(mp_sub(wmat, ident) == rhs, "polyjet.group_identity")
    return "POLYJET DET_1_MOD_T3 R2=-E24 PSI_R3=%d" % psi_val


def check_arnold_slice(d0):
    m0, m0i = base_m0()
    z0 = (0,) * 7
    def v7(idx):
        t = [0] * 7
        t[idx] = 1
        return {tuple(t): F(1)}
    def c7(val):
        v = F(val)
        return {z0: v} if v else {}

    s1, s2, s3, a1, a2, b1, b2 = [v7(i) for i in range(7)]
    inv1ps2 = {}
    for k in range(5):
        e = [0] * 7
        e[1] = k
        inv1ps2[tuple(e)] = F(-1 if k % 2 else 1)

    bmat = [[{} for _ in range(4)] for _ in range(4)]
    bmat[0][1] = p_add(c7(-1), p_scale(F(-1), s2))
    bmat[1][0] = c7(1)
    bmat[1][1] = p_add(c7(3), s1)
    bmat[2][2] = c7(1)
    bmat[2][3] = c7(1)
    bmat[3][2] = s3
    bmat[3][3] = p_add(inv1ps2, s3)

    bimat = [[{} for _ in range(4)] for _ in range(4)]
    bimat[0][0] = p_mul(inv1ps2, p_add(c7(3), s1), 4)
    bimat[0][1] = c7(1)
    bimat[1][0] = p_scale(F(-1), inv1ps2)
    bimat[2][2] = p_add(c7(1), p_mul(p_add(c7(1), s2), s3, 4))
    bimat[2][3] = p_add(c7(-1), p_scale(F(-1), s2))
    bimat[3][2] = p_scale(F(-1), p_mul(p_add(c7(1), s2), s3, 4))
    bimat[3][3] = p_add(c7(1), s2)

    i4 = [[c7(1 if i == j else 0) for j in range(4)] for i in range(4)]
    need(mp_mul(bmat, bimat, 4) == i4, "arnold.inv")
    need(mp_det4(bmat, 4) == {z0: F(1)}, "arnold.det")

    # Etale rank check: 3 slice tangent vectors + 12D B^1 = 15 = dim sl_4
    db_list = []
    for var_i in range(3):
        key = tuple(1 if j == var_i else 0 for j in range(7))
        dm = [[bmat[i][j].get(key, F(0)) for j in range(4)] for i in range(4)]
        db_list.append(sl4_coords(q_mmul(dm, m0i)))
    b1_cols = [[d0[r][c] for r in range(15)] for c in range(15)]
    need(q_rank(db_list + b1_cols, 15) == 15, "arnold.etale")

    # Solve exact (s1, s2, s3) slice coordinates of H2 = E22 - E33 mod B^1
    h2 = [[F(0)] * 4 for _ in range(4)]
    h2[1][1] = F(1)
    h2[2][2] = F(-1)
    cols_etale = db_list + b1_cols
    mat_etale = [[cols_etale[c][r] for c in range(18)] for r in range(15)]
    sol_h2 = q_solve(mat_etale, sl4_coords(h2))
    hs1, hs2, hs3 = sol_h2[0], sol_h2[1], sol_h2[2]
    need((hs1, hs2, hs3) == (F(3), F(1), F(0)), "arnold.h2coords")

    # Compute P_L on gl_4 and invert L_12
    def pl_op(zmat):
        t1 = q_mmul(q_mmul(m0, zmat), m0i)
        t2 = q_mmul(q_mmul(m0i, zmat), m0)
        return [[-t1[i][j] + 3 * zmat[i][j] - t2[i][j] for j in range(4)] for i in range(4)]

    ker_idx = [(0, 3), (1, 3), (2, 0), (2, 1)]
    coker_idx = [(0, 2), (1, 2), (3, 0), (3, 1)]
    non_ker = [(i, j) for i in range(4) for j in range(4) if (i, j) not in ker_idx]
    non_coker = [(i, j) for i in range(4) for j in range(4) if (i, j) not in coker_idx]
    need(len(non_ker) == 12 and len(non_coker) == 12, "arnold.index")

    l12_cols = []
    for ci, cj in non_ker:
        emat = [[F(1 if (i, j) == (ci, cj) else 0) for j in range(4)] for i in range(4)]
        pm = pl_op(emat)
        l12_cols.append([pm[ri][rj] for ri, rj in non_coker])
    l12 = [[l12_cols[c][r] for c in range(12)] for r in range(12)]
    det_l12, l12_inv = q_inv_det(l12)
    need(det_l12 == 400, "arnold.det400")

    def eval_f7(zmat, maxd):
        u = mp_add(i4, zmat)
        z2 = mp_mul(zmat, zmat, maxd)
        z3 = mp_mul(z2, zmat, maxd)
        z4 = mp_mul(z3, zmat, maxd)
        ui = mp_add(mp_sub(mp_add(mp_sub(i4, zmat), z2), z3), z4)
        t1 = mp_mul(mp_mul(u, mp_mul(mp_mul(bimat, ui, maxd), bmat, maxd), maxd), u, maxd)
        t2 = mp_mul(mp_mul(mp_mul(bmat, u, maxd), bimat, maxd), ui, maxd)
        return mp_sub(t1, t2)

    zmat = [[{} for _ in range(4)] for _ in range(4)]
    zmat[0][3] = a1
    zmat[1][3] = a2
    zmat[2][0] = b1
    zmat[2][1] = b2
    for deg in (2, 3, 4):
        res = eval_f7(zmat, deg)
        for ci_idx, (ci, cj) in enumerate(non_ker):
            acc = {}
            for ri_idx, (ri, rj) in enumerate(non_coker):
                coef = -l12_inv[ci_idx][ri_idx]
                rd = p_deg(res[ri][rj], deg)
                if coef and rd:
                    acc = p_add(acc, p_scale(coef, rd))
            if acc:
                zmat[ci][cj] = p_add(zmat[ci][cj], acc)

    fin = eval_f7(zmat, 4)
    for ri, rj in non_coker:
        need(not fin[ri][rj], "arnold.elim")
    k13, k23, k41, k42 = fin[0][2], fin[1][2], fin[3][0], fin[3][1]

    l13 = p_add(p_scale(F(-3), a1), p_scale(F(-2), a2))
    l23 = p_add(p_scale(F(2), a1), p_scale(F(3), a2))
    l41 = p_add(p_scale(F(-3), b1), p_scale(F(2), b2))
    l42 = p_add(p_scale(F(-2), b1), p_scale(F(3), b2))
    need(p_deg(k13, 2) == p_mul(s3, l13, 2), "kuranishi.deg2.13")
    need(p_deg(k23, 2) == p_mul(s3, l23, 2), "kuranishi.deg2.23")
    need(p_deg(k41, 2) == p_mul(s3, l41, 2), "kuranishi.deg2.41")
    need(p_deg(k42, 2) == p_mul(s3, l42, 2), "kuranishi.deg2.42")

    # All 6 pairwise Koszul syzygies
    pairs = [(l13, k13, l23, k23), (l41, k41, l42, k42),
             (l13, k13, l41, k41), (l13, k13, l42, k42),
             (l23, k23, l41, k41), (l23, k23, l42, k42)]
    syz4 = []
    for la, ka, lb, kb in pairs:
        syz = p_add(p_mul(lb, ka, 4), p_scale(F(-1), p_mul(la, kb, 4)))
        for d in (0, 1, 2, 3):
            need(not p_deg(syz, d), "koszul.lowdeg")
        syz4.append(p_mod_s3(p_deg(syz, 4)))

    # Exact closed forms for the 4 independent quartic syzygies mod s3
    fac = p_mul(s2, p_add(p_scale(F(2), s1), p_scale(F(-3), s2)), 4)
    qa = p_add(p_add(p_mul(a1, a1, 4), p_scale(F(3), p_mul(a1, a2, 4))), p_mul(a2, a2, 4))
    qb = p_add(p_add(p_mul(b1, b1, 4), p_scale(F(-3), p_mul(b1, b2, 4))), p_mul(b2, b2, 4))
    qc1 = p_add(p_mul(a1, b2, 4), p_mul(a2, b1, 4))
    qc2 = p_add(p_add(p_mul(a1, b1, 4), p_scale(F(-3), p_mul(a1, b2, 4))),
                p_scale(F(-1), p_mul(a2, b2, 4)))
    f_up = p_scale(F(-2), p_mul(fac, qa, 4))
    f_lo = p_scale(F(2), p_mul(fac, qb, 4))
    f_c1 = p_scale(F(-2), p_mul(fac, qc1, 4))
    f_c2 = p_scale(F(2), p_mul(fac, qc2, 4))
    need(syz4[0] == f_up and syz4[1] == f_lo, "koszul.upper_lower")

    monoms = sorted({m for poly in syz4 + [f_up, f_lo, f_c1, f_c2] for m in poly})
    def vec_m(poly):
        return [poly.get(m, F(0)) for m in monoms]

    r_syz = q_rank([vec_m(p) for p in syz4], len(monoms))
    r_four = q_rank([vec_m(p) for p in (f_up, f_lo, f_c1, f_c2)], len(monoms))
    r_comb = q_rank([vec_m(p) for p in syz4 + [f_up, f_lo, f_c1, f_c2]], len(monoms))
    need(r_syz == 4 and r_four == 4 and r_comb == 4, "koszul.rank4")

    # Evaluate F_upper at u = (hs1=3, hs2=1, hs3=0, a1=1, a2=0, b1=0, b2=0)
    pt_u = (hs1, hs2, hs3, F(1), F(0), F(0), F(0))
    val_u = F(0)
    for exp, coef in f_up.items():
        term = coef
        for x, e in zip(pt_u, exp):
            if e:
                term *= x ** e
        val_u += term
    need(val_u == -6, "koszul.eval_u")
    return "ARNOLD_KOSZUL DET_L12=%d SYZ_RANK=%d F_UPPER_U=%d" % (det_l12, r_syz, val_u)


def b_add(x, y):
    c = dict(x)
    for k, v in y.items():
        nv = c.get(k, F(0)) + v
        if nv:
            c[k] = nv
        elif k in c:
            del c[k]
    return c


def b_sub(x, y):
    return b_add(x, {k: -v for k, v in y.items()})


def b_mul(x, y):
    c = {}
    for (m1, z1), v1 in x.items():
        for (m2, z2), v2 in y.items():
            k = (m1 + m2, z1 + z2)
            c[k] = c.get(k, F(0)) + v1 * v2
    return {k: v for k, v in c.items() if v}


def b_mm2(a, b):
    return [[b_add(b_mul(a[i][0], b[0][j]), b_mul(a[i][1], b[1][j]))
             for j in range(2)] for i in range(2)]


def check_riley_symbolic():
    one = {(0, 0): F(1)}
    m = {(1, 0): F(1)}
    mi = {(-1, 0): F(1)}
    a2 = [[m, one], [{}, mi]]
    a2i = [[mi, {(0, 0): F(-1)}], [{}, m]]
    b2 = [[m, {}], [{(0, 1): F(-1)}, mi]]
    b2i = [[mi, {}], [{(0, 1): F(1)}, m]]
    i2 = [[one, {}], [{}, one]]
    need(b_mm2(a2, a2i) == i2 and b_mm2(b2, b2i) == i2, "riley.sym.inv")
    t1 = b_mm2(b_mm2(b_mm2(b_mm2(a2, b2i), a2i), b2), a2)
    t2 = b_mm2(b_mm2(b_mm2(b_mm2(b2, a2), b2i), a2i), b2)
    e2 = [[b_sub(t1[i][j], t2[i][j]) for j in range(2)] for i in range(2)]
    riley_poly = {(2, 2): F(1), (4, 1): F(-1), (4, 0): F(-1),
                  (2, 1): F(3), (2, 0): F(3), (0, 1): F(-1), (0, 0): F(-1)}
    need(not e2[0][0] and not e2[1][1], "riley.sym.diag")
    need(e2[0][1] == b_mul({(-2, 0): F(1)}, riley_poly), "riley.sym.e01")
    need(e2[1][0] == b_mul({(-2, 1): F(1)}, riley_poly), "riley.sym.e10")
    # Independent 3-variable Laurent check in Q[m, m^-1, p, q] with z = -p*q:
    def t_add(x, y):
        c = dict(x)
        for k, v in y.items():
            nv = c.get(k, F(0)) + v
            if nv:
                c[k] = nv
            elif k in c:
                del c[k]
        return c
    def t_sub(x, y):
        return t_add(x, {k: -v for k, v in y.items()})
    def t_mul(x, y):
        c = {}
        for (m1, p1, q1), v1 in x.items():
            for (m2, p2, q2), v2 in y.items():
                k = (m1 + m2, p1 + p2, q1 + q2)
                c[k] = c.get(k, F(0)) + v1 * v2
        return {k: v for k, v in c.items() if v}
    def t_mm2(a, b):
        return [[t_add(t_mul(a[i][0], b[0][j]), t_mul(a[i][1], b[1][j]))
                 for j in range(2)] for i in range(2)]
    t_one = {(0, 0, 0): F(1)}
    tm, tmi = {(1, 0, 0): F(1)}, {(-1, 0, 0): F(1)}
    tp, tq = {(0, 1, 0): F(1)}, {(0, 0, 1): F(1)}
    ta = [[tm, tp], [{}, tmi]]
    tai = [[tmi, {(0, 1, 0): F(-1)}], [{}, tm]]
    tb = [[tm, {}], [tq, tmi]]
    tbi = [[tmi, {}], [{(0, 0, 1): F(-1)}, tm]]
    ti2 = [[t_one, {}], [{}, t_one]]
    need(t_mm2(ta, tai) == ti2 and t_mm2(tb, tbi) == ti2, "riley.sym3.inv")
    w1 = t_mm2(t_mm2(t_mm2(t_mm2(ta, tbi), tai), tb), ta)
    w2 = t_mm2(t_mm2(t_mm2(t_mm2(tb, ta), tbi), tai), tb)
    e3 = [[t_sub(w1[i][j], w2[i][j]) for j in range(2)] for i in range(2)]
    # R(m, -pq) = m^2 p^2 q^2 - (m^4 - 3m^2 + 1)(-pq + 1)
    r3p = {}
    for (me, ze), cv in riley_poly.items():
        # z^ze = (-1)^ze p^ze q^ze
        sgn = F(-1) if (ze % 2) else F(1)
        r3p[(me, ze, ze)] = r3p.get((me, ze, ze), F(0)) + cv * sgn
    r3p = {k: v for k, v in r3p.items() if v}
    need(not e3[0][0] and not e3[1][1], "riley.sym3.diag")
    need(e3[0][1] == t_mul({(-2, 1, 0): F(1)}, r3p), "riley.sym3.e01")
    need(e3[1][0] == t_mul({(-2, 0, 1): F(-1)}, r3p), "riley.sym3.e10")
    return "RILEY_SYMBOLIC EXACT_FACTOR_M-2_R_2VAR_AND_3VAR"


class Q5:
    __slots__ = ("a", "b")

    def __init__(self, a, b=0):
        self.a = a if isinstance(a, F) else F(a)
        self.b = b if isinstance(b, F) else F(b)

    def __add__(self, o):
        if not isinstance(o, Q5):
            o = Q5(o)
        return Q5(self.a + o.a, self.b + o.b)

    def __sub__(self, o):
        if not isinstance(o, Q5):
            o = Q5(o)
        return Q5(self.a - o.a, self.b - o.b)

    def __neg__(self):
        return Q5(-self.a, -self.b)

    def __mul__(self, o):
        if not isinstance(o, Q5):
            o = Q5(o)
        return Q5(self.a * o.a + 5 * self.b * o.b, self.a * o.b + self.b * o.a)

    def inv(self):
        norm = self.a * self.a - 5 * self.b * self.b
        need(norm != 0, "q5.zero_inv")
        inv_n = F(1, norm)
        return Q5(self.a * inv_n, -self.b * inv_n)

    def __bool__(self):
        return bool(self.a or self.b)

    def __eq__(self, o):
        if not isinstance(o, Q5):
            o = Q5(o)
        return self.a == o.a and self.b == o.b


Q0 = Q5(0)
Q1 = Q5(1)
S5 = Q5(0, 1)
ALPHA = Q5(F(3, 2), F(1, 2))
M0_SQ = Q5(F(1, 2), F(1, 2))


def l_add(x, y):
    c = dict(x)
    for k, v in y.items():
        nv = c.get(k, Q0) + v
        if nv:
            c[k] = nv
        elif k in c:
            del c[k]
    return c


def l_mul(x, y, max_ord):
    c = {}
    for k1, v1 in x.items():
        for k2, v2 in y.items():
            if k1 + k2 <= max_ord:
                c[k1 + k2] = c.get(k1 + k2, Q0) + v1 * v2
    return {k: v for k, v in c.items() if v}


def l_inv_unit(x, max_ord):
    c0i = x[0].inv()
    y = {0: c0i}
    for d in range(1, max_ord + 1):
        acc = Q0
        for k in range(1, d + 1):
            if k in x and (d - k) in y:
                acc = acc + x[k] * y[d - k]
        val = -(acc * c0i)
        if val:
            y[d] = val
    return y


def l_mmul(a, b, max_ord):
    c = [[{} for _ in range(4)] for _ in range(4)]
    for i in range(4):
        for k in range(4):
            if not a[i][k]:
                continue
            for j in range(4):
                if b[k][j]:
                    c[i][j] = l_add(c[i][j], l_mul(a[i][k], b[k][j], max_ord))
    return c


def l_det4(mat, max_ord):
    total = {}
    for p in itertools.permutations(range(4)):
        inv = sum(p[i] > p[j] for i in range(4) for j in range(i + 1, 4))
        term = {0: Q1 if inv % 2 == 0 else Q5(-1)}
        for i in range(4):
            term = l_mul(term, mat[i][p[i]], max_ord)
            if not term:
                break
        if term:
            total = l_add(total, term)
    return total


def l_mat_inv(mat, max_ord):
    m0i = [[Q5(3), Q1, Q0, Q0], [Q5(-1), Q0, Q0, Q0],
           [Q0, Q0, Q1, Q5(-1)], [Q0, Q0, Q0, Q1]]
    m0i_l = [[{0: m0i[i][j]} if m0i[i][j] else {} for j in range(4)] for i in range(4)]
    i_l = [[{0: Q1} if i == j else {} for j in range(4)] for i in range(4)]
    prod = l_mmul(m0i_l, mat, max_ord)
    nmat = [[{k: v for k, v in prod[i][j].items() if k >= 1} for j in range(4)] for i in range(4)]
    inv = [row[:] for row in i_l]
    cur = [row[:] for row in i_l]
    for d in range(1, max_ord + 1):
        cur = l_mmul(cur, nmat, max_ord)
        sgn = Q5(-1) if d % 2 else Q1
        for i in range(4):
            for j in range(4):
                if cur[i][j]:
                    inv[i][j] = l_add(inv[i][j], {k: sgn * v for k, v in cur[i][j].items()})
    return l_mmul(inv, m0i_l, max_ord)


def q5_rank(rows, ncols):
    a = [list(r) for r in rows]
    piv = []
    for j in range(ncols):
        i = len(piv)
        k = next((r for r in range(i, len(a)) if a[r][j]), None)
        if k is None:
            continue
        a[i], a[k] = a[k], a[i]
        inv = a[i][j].inv()
        a[i] = [x * inv if x else Q0 for x in a[i]]
        for r, row in enumerate(a):
            if r != i and row[j]:
                c = row[j]
                a[r] = [x - c * y if y else x for x, y in zip(row, a[i])]
        piv.append(j)
    return len(piv)


def l_sqrt_unit(u, root0, max_ord):
    s = {0: root0}
    inv2 = (Q5(2) * root0).inv()
    for n in range(1, max_ord + 1):
        acc = u.get(n, Q0)
        for k in range(1, n):
            ak = s.get(k)
            bk = s.get(n - k)
            if ak and bk:
                acc = acc - ak * bk
        val = acc * inv2
        if val:
            s[n] = val
    return s


def solve_riley_m_series(z_ser, max_ord):
    one_plus_z = l_add({0: Q1}, z_ser)
    inv_1pz = l_inv_unit(one_plus_z, max_ord)
    z2 = l_mul(z_ser, z_ser, max_ord)
    h = l_add({0: Q5(3)}, l_mul(z2, inv_1pz, max_ord))
    h2m4 = l_add(l_mul(h, h, max_ord), {0: Q5(-4)})
    rt = l_sqrt_unit(h2m4, S5, max_ord)
    half = Q5(F(1, 2))
    x = {k: val * half for k, val in l_add(h, rt).items()}
    xi = l_inv_unit(x, max_ord)
    need(l_add(x, xi) == h, "riley.x_eq_h")
    m = l_sqrt_unit(x, M0_SQ, max_ord)
    m2 = l_mul(m, m, max_ord)
    m4 = l_mul(m2, m2, max_ord)
    poly = l_add(l_add(m4, {k: Q5(-3) * v for k, v in m2.items()}), {0: Q1})
    lhs = l_mul(m2, z2, max_ord)
    rhs = l_mul(poly, one_plus_z, max_ord)
    need(l_add(lhs, {k: -v for k, v in rhs.items()}) == {}, "riley.R_zero")
    return m


def build_riley_arc(eta, ap, bp, am, bm, max_ord):
    eta, ap, bp, am, bm = Q5(eta), Q5(ap), Q5(bp), Q5(am), Q5(bm)
    need(bool(eta), "riley.eta_nonzero")
    ord_in = max_ord + 1
    mu = {0: Q1, 1: eta}
    mui = l_inv_unit(mu, ord_in)
    c3_1 = Q5(-2) * eta * ap * bp
    c3_2 = Q5(-2) * eta * am * bm
    z1 = {3: c3_1} if c3_1 else {}
    z2 = {3: c3_2} if c3_2 else {}
    m1 = solve_riley_m_series(z1, ord_in)
    m1i = l_inv_unit(m1, ord_in)
    m2 = solve_riley_m_series(z2, ord_in)
    m2i = l_inv_unit(m2, ord_in)
    f1 = l_mul(mu, {0: M0_SQ}, ord_in)
    f2 = l_mul(mui, {0: M0_SQ.inv()}, ord_in)

    amat = [[{} for _ in range(4)] for _ in range(4)]
    bmat = [[{} for _ in range(4)] for _ in range(4)]
    amat[0][0] = l_mul(f1, m1, ord_in)
    amat[0][2] = l_mul(f1, {2: Q5(2) * eta * ap} if ap else {}, ord_in)
    amat[2][2] = l_mul(f1, m1i, ord_in)
    bmat[0][0] = l_mul(f1, m1, ord_in)
    bmat[2][0] = l_mul(f1, {1: bp} if bp else {}, ord_in)
    bmat[2][2] = l_mul(f1, m1i, ord_in)

    amat[3][3] = l_mul(f2, m2, ord_in)
    amat[3][1] = l_mul(f2, {2: Q5(2) * eta * bm} if bm else {}, ord_in)
    amat[1][1] = l_mul(f2, m2i, ord_in)
    bmat[3][3] = l_mul(f2, m2, ord_in)
    bmat[1][3] = l_mul(f2, {1: am} if am else {}, ord_in)
    bmat[1][1] = l_mul(f2, m2i, ord_in)

    s5i = S5.inv()
    c_m1 = -(Q5(2) * eta).inv()
    gmat = [[{} for _ in range(4)] for _ in range(4)]
    gimat = [[{} for _ in range(4)] for _ in range(4)]
    gmat[0][0] = {0: Q1}
    gmat[0][1] = {0: Q1}
    gmat[1][0] = {0: -ALPHA}
    gmat[1][1] = {0: ALPHA - Q5(3)}
    gmat[2][2] = {0: Q1}
    gmat[2][3] = {-1: c_m1}
    gmat[3][3] = {0: Q1}
    gimat[0][0] = {0: (ALPHA - Q5(3)) * s5i}
    gimat[0][1] = {0: -s5i}
    gimat[1][0] = {0: ALPHA * s5i}
    gimat[1][1] = {0: s5i}
    gimat[2][2] = {0: Q1}
    gimat[2][3] = {-1: -c_m1}
    gimat[3][3] = {0: Q1}

    ac = l_mmul(l_mmul(gmat, amat, ord_in), gimat, max_ord)
    bc = l_mmul(l_mmul(gmat, bmat, ord_in), gimat, max_ord)
    return ac, bc


def check_riley_dim17(d0):
    need(M0_SQ * M0_SQ == ALPHA and ALPHA * ALPHA - Q5(3) * ALPHA + Q1 == Q0, "riley.alpha")
    m0_q5 = [[Q0, Q5(-1), Q0, Q0], [Q1, Q5(3), Q0, Q0],
             [Q0, Q0, Q1, Q1], [Q0, Q0, Q0, Q1]]
    m0i_q5 = [[Q5(3), Q1, Q0, Q0], [Q5(-1), Q0, Q0, Q0],
              [Q0, Q0, Q1, Q5(-1)], [Q0, Q0, Q0, Q1]]

    # Generic fully non-degenerate check to t^12 (mod t^13) using exact Hensel Riley root
    check_ord = 12
    ac, bc = build_riley_arc(1, 2, 3, 5, 7, check_ord)
    for mat in (ac, bc):
        for i in range(4):
            for j in range(4):
                need(all(k >= 0 for k in mat[i][j]), "riley.pole")
                need(mat[i][j].get(0, Q0) == m0_q5[i][j], "riley.limit")
    need(l_det4(ac, check_ord) == {0: Q1} and l_det4(bc, check_ord) == {0: Q1}, "riley.det")
    ai = l_mat_inv(ac, check_ord)
    bi = l_mat_inv(bc, check_ord)
    wmat = [[{0: Q1} if i == j else {} for j in range(4)] for i in range(4)]
    for step in (ac, bi, ai, bc, ac, bi, ac, bc, ai, bi):
        wmat = l_mmul(wmat, step, check_ord)
    i_l = [[{0: Q1} if i == j else {} for j in range(4)] for i in range(4)]
    need(wmat == i_l, "riley.word_mod_t13")

    # Verify exact linearity of the 5-parameter velocity map on the dense open set eta != 0
    def q5_mm(x, y):
        return [[sum((x[i][k] * y[k][j] for k in range(4)), Q0)
                 for j in range(4)] for i in range(4)]

    def sl4_q5(mat):
        tr = sum((mat[i][i] for i in range(4)), Q0)
        need(tr == Q0, "riley.vel_trace")
        out = [sum((mat[i][i] for i in range(k + 1)), Q0) for k in range(3)]
        for i in range(4):
            for j in range(4):
                if i != j:
                    out.append(mat[i][j])
        return out

    def extract_vel(pars):
        ax, bx = build_riley_arc(pars[0], pars[1], pars[2], pars[3], pars[4], 2)
        a1 = [[ax[i][j].get(1, Q0) for j in range(4)] for i in range(4)]
        b1 = [[bx[i][j].get(1, Q0) for j in range(4)] for i in range(4)]
        xa = q5_mm(a1, m0i_q5)
        yb = q5_mm(b1, m0i_q5)
        need(yb[3][2] == Q0 and yb[0][0] + yb[1][1] == Q0, "riley.on_HA")
        return sl4_q5(xa) + sl4_q5(yb)

    s5i = S5.inv()
    gtop = [[Q1, Q1, Q0, Q0], [-ALPHA, ALPHA - Q5(3), Q0, Q0],
            [Q0, Q0, Q1, Q0], [Q0, Q0, Q0, Q1]]
    gtopi = [[(ALPHA - Q5(3)) * s5i, -s5i, Q0, Q0], [ALPHA * s5i, s5i, Q0, Q0],
             [Q0, Q0, Q1, Q0], [Q0, Q0, Q0, Q1]]

    def analytic_vel(eta, ap, bp, am, bm):
        et, apq, bpq, amq, bmq = Q5(eta), Q5(ap), Q5(bp), Q5(am), Q5(bm)
        alpi = ALPHA.inv()
        m0i_s = M0_SQ.inv()
        com = [[et * ALPHA, Q0, Q0, Q0],
               [Q0, -et * alpi, Q0, Q0],
               [Q0, Q0, et, -et * Q5(F(1, 2))],
               [Q0, Q0, Q0, -et]]
        apre = [row[:] for row in com]
        bpre = [row[:] for row in com]
        apre[0][3] = M0_SQ * apq
        apre[2][1] = -m0i_s * bmq
        bpre[2][0] = M0_SQ * bpq
        bpre[1][3] = m0i_s * amq
        xa = q5_mm(q5_mm(q5_mm(gtop, apre), gtopi), m0i_q5)
        yb = q5_mm(q5_mm(q5_mm(gtop, bpre), gtopi), m0i_q5)
        return sl4_q5(xa) + sl4_q5(yb)

    v_eta = extract_vel((1, 0, 0, 0, 0))
    v_ap = [x - y for x, y in zip(extract_vel((1, 1, 0, 0, 0)), v_eta)]
    v_bp = [x - y for x, y in zip(extract_vel((1, 0, 1, 0, 0)), v_eta)]
    v_am = [x - y for x, y in zip(extract_vel((1, 0, 0, 1, 0)), v_eta)]
    v_bm = [x - y for x, y in zip(extract_vel((1, 0, 0, 0, 1)), v_eta)]
    basis_vel = [v_eta, v_ap, v_bp, v_am, v_bm]

    # Verify analytic closed formula & linear superposition across non-unit eta != 0 tuples
    for pars in ((1, 2, 3, 5, 7), (2, 3, -5, 7, -11), (-3, 5, 2, -1, 4)):
        got = extract_vel(pars)
        ana = analytic_vel(*pars)
        lin = [sum((Q5(c) * bv[j] for c, bv in zip(pars, basis_vel)), Q0) for j in range(30)]
        need(got == ana, "riley.vel_formula")
        need(got == lin, "riley.vel_linear")

    # Verify defining conditions of H_A are independent already on diagonal variations (Y, Y) in Z^1
    bas = sl4_basis()
    ha_conds = [[Q5(m[3][2]), Q5(m[0][0] + m[1][1])] for m in bas]
    need(q5_rank(ha_conds, 2) == 2, "riley.ha_codim2")

    b1_rows = [[Q5(d0[r][c]) for r in range(15)] + [Q5(d0[r][c]) for r in range(15)]
               for c in range(15)]
    rk_b1 = q5_rank(b1_rows, 30)
    rk_vel = q5_rank(basis_vel, 30)
    rk_tot = q5_rank(b1_rows + basis_vel, 30)
    need(rk_b1 == 12 and rk_vel == 5 and rk_tot == 17, "riley.dim17")
    return "RILEY_DIM17_LINEAR RK_B1=%d RK_VEL=%d RK_JOINT=%d MOD_T13=PASS" % (
        rk_b1, rk_vel, rk_tot)


def check_w4b_and_w3():
    # W4b: Borromean rings 6^3_2 at unipotent M0 = diag(I_2, J_2(1)) in SL_4(Z)
    m4 = [[F(1 if i == j else 0) for j in range(4)] for i in range(4)]
    m4[2][3] = F(1)
    m4i = [[F(1 if i == j else 0) for j in range(4)] for i in range(4)]
    m4i[2][3] = F(-1)
    need(q_det4(m4) == 1 and q_mmul(m4, m4i) == [[F(1 if i == j else 0) for j in range(4)]
                                                 for i in range(4)], "w4b.base")
    bas = sl4_basis()
    d0_cols = []
    for x in bas:
        df = q_mmul(q_mmul(m4, x), m4i)
        d0_cols.append(sl4_coords([[x[i][j] - df[i][j] for j in range(4)] for i in range(4)]))
    d0 = [[d0_cols[c][r] for c in range(15)] for r in range(15)]
    h0 = q_kernel(d0, 15)
    need(len(h0) == 9 and q_rank(d0, 15) == 6, "w4b.h0_b1")
    h0_mats = [mat_from_sl4(v) for v in h0]
    gram = [[sum(q_mmul(x, y)[i][i] for i in range(4)) for y in h0_mats] for x in h0_mats]
    need(len(q_kernel(gram, 9)) == 5, "w4b.radical5")

    # Relators [a, [b^-1, c]] and [b, [c^-1, a]] via pure polynomial SL_4 jets
    m4p = [[{(0,): m4[i][j]} if m4[i][j] else {} for j in range(4)] for i in range(4)]
    m4ip = [[{(0,): m4i[i][j]} if m4i[i][j] else {} for j in range(4)] for i in range(4)]
    ident = [[{(0,): F(1)} if i == j else {} for j in range(4)] for i in range(4)]
    # Words on 3 generators (1=a, 2=b, 3=c): [1, [-2, 3]] = 1, -2, 3, 2, -3, -1, 3, -2, -3, 2
    words = [[1, -2, 3, 2, -3, -1, 3, -2, -3, 2],
             [2, -3, 1, 3, -1, -2, 1, -3, -1, 3]]

    def eval_w4(u3, w3, deg):
        mats = {}
        for idx in range(3):
            u, w = u3[idx], w3[idx]
            lmat = [[{} for _ in range(4)] for _ in range(4)]
            for i in range(4):
                for j in range(4):
                    c = {}
                    if i == j:
                        c[(0,)] = F(1)
                    if u[i][j]:
                        c[(1,)] = u[i][j]
                    if w[i][j]:
                        c[(2,)] = w[i][j]
                    lmat[i][j] = c
            mats[idx + 1] = mp_mul(lmat, m4p, deg)
            mats[-(idx + 1)] = mp_mul(m4ip, poly1_inv(lmat, deg), deg)
        out = []
        for wd in words:
            cur = ident
            for k in wd:
                cur = mp_mul(cur, mats[k], deg)
            out.append([[cur[i][j].get((deg,), F(0)) for j in range(4)] for i in range(4)])
        return sl4_coords(out[0]) + sl4_coords(out[1])

    z4 = [[F(0)] * 4 for _ in range(4)]
    d1_cols = []
    for gen in range(3):
        for b in bas:
            u3 = [z4, z4, z4]
            u3[gen] = b
            d1_cols.append(eval_w4(u3, [z4, z4, z4], 1))
    d1 = [[d1_cols[c][r] for c in range(45)] for r in range(30)]
    z1 = q_kernel(d1, 45)
    rk_d1 = q_rank(d1, 45)
    need(len(z1) == 43 and rk_d1 == 2, "w4b.z1_h2")

    # Witness u = (E12, E12, E21): strictly nilpotent -> det(I + t u) = 1 identically!
    e12 = [[F(1 if (i, j) == (0, 1) else 0) for j in range(4)] for i in range(4)]
    e21 = [[F(1 if (i, j) == (1, 0) else 0) for j in range(4)] for i in range(4)]
    u_wit = [e12, e12, e21]
    need(eval_w4(u_wit, [z4, z4, z4], 1) == [F(0)] * 30, "w4b.cocycle")
    q2_u = eval_w4(u_wit, [z4, z4, z4], 2)
    need(q2_u == [F(0)] * 30, "w4b.q2_zero")
    r3_u = eval_w4(u_wit, [z4, z4, z4], 3)

    # Indeterminacy = im(d1) + B2(u, Z1)
    ind_rows = list(d1_cols)
    for zv in z1:
        z_mats = [mat_from_sl4(zv[k:k + 15]) for k in (0, 15, 30)]
        sum_u = [[[u_wit[g][i][j] + z_mats[g][i][j] for j in range(4)] for i in range(4)]
                 for g in range(3)]
        q_sum = eval_w4(sum_u, [z4, z4, z4], 2)
        q_z = eval_w4(z_mats, [z4, z4, z4], 2)
        ind_rows.append([a - b for a, b in zip(q_sum, q_z)])
    rk_ind = q_rank(ind_rows, 30)
    rk_aug = q_rank(ind_rows + [r3_u], 30)
    need(rk_ind == 10 and rk_aug == 11, "w4b.massey")

    # Coupled witness u2 = (E12 + E14, E12 + H2, E21) with pure-poly SL4 lift 1/2(E22 + E33)
    e14 = [[F(1 if (i, j) == (0, 3) else 0) for j in range(4)] for i in range(4)]
    h2 = [[F(1 if (i, j) == (1, 1) else (-1 if (i, j) == (2, 2) else 0)) for j in range(4)]
          for i in range(4)]
    u_wit2 = [[[e12[i][j] + e14[i][j] for j in range(4)] for i in range(4)],
              [[e12[i][j] + h2[i][j] for j in range(4)] for i in range(4)], e21]
    wf2 = [z4, [[F(1, 2) if (i, j) in ((1, 1), (2, 2)) else F(0) for j in range(4)]
                for i in range(4)], z4]
    for g in range(3):
        lmat = [[{} for _ in range(4)] for _ in range(4)]
        for i in range(4):
            for j in range(4):
                c = {}
                if i == j:
                    c[(0,)] = F(1)
                if u_wit2[g][i][j]:
                    c[(1,)] = u_wit2[g][i][j]
                if wf2[g][i][j]:
                    c[(2,)] = wf2[g][i][j]
                lmat[i][j] = c
        need(mp_det4(lmat, 2) == {(0,): F(1)}, "w4b.u2.det")
    need(eval_w4(u_wit2, wf2, 1) == [F(0)] * 30, "w4b.u2.cocycle")
    def half_sq(v3):
        return [[[F(1, 2) * q_mmul(v3[g], v3[g])[i][j] for j in range(4)]
                 for i in range(4)] for g in range(3)]

    q2_u2_raw = eval_w4(u_wit2, half_sq(u_wit2), 2)
    need(eval_w4(u_wit2, wf2, 2) == [F(0)] * 30, "w4b.u2.q2")
    r3_u2 = eval_w4(u_wit2, wf2, 3)
    ind_rows2 = list(d1_cols)
    for zv in z1:
        zm = [mat_from_sl4(zv[k:k + 15]) for k in (0, 15, 30)]
        su = [[[u_wit2[g][i][j] + zm[g][i][j] for j in range(4)] for i in range(4)]
              for g in range(3)]
        q_sum2 = eval_w4(su, half_sq(su), 2)
        q_z2 = eval_w4(zm, half_sq(zm), 2)
        ind_rows2.append([a - b - c for a, b, c in zip(q_sum2, q2_u2_raw, q_z2)])
    rk_ind2 = q_rank(ind_rows2, 30)
    rk_aug2 = q_rank(ind_rows2 + [r3_u2], 30)
    need(rk_ind2 == 11 and rk_aug2 == 12, "w4b.u2.massey")

    # W3 contrast: 8_20 double-root Alexander (t^2 - t + 1)^2 at diag(C_{t^2-t+1}, J_2(1))
    m3 = [[F(0), F(-1), F(0), F(0)], [F(1), F(1), F(0), F(0)],
          [F(0), F(0), F(1), F(1)], [F(0), F(0), F(0), F(1)]]
    m3i = [[F(1), F(1), F(0), F(0)], [F(-1), F(0), F(0), F(0)],
           [F(0), F(0), F(1), F(-1)], [F(0), F(0), F(0), F(1)]]

    def reduce_w(wd):
        out = []
        for k in wd:
            if out and out[-1] == -k:
                out.pop()
            else:
                out.append(k)
        return out

    # 3-braid closure of sigma1^3 sigma2^-1 sigma1^-3 sigma2^-1
    x = [[1], [2], [3]]
    for op in (1, 1, 1, -2, -1, -1, -1, -2):
        if op == 1:
            x = [x[0] + x[1] + [-k for k in reversed(x[0])], x[0], x[2]]
        elif op == -1:
            x = [x[1], [-k for k in reversed(x[1])] + x[0] + x[1], x[2]]
        else:
            x = [x[0], x[2], [-k for k in reversed(x[2])] + x[1] + x[2]]
    w3_braid = [reduce_w(x[idx] + [-(idx + 1)]) for idx in (0, 1)]

    # P(3, -3, 2) 3-generator pretzel presentation matching Proof I
    top_p = [[-1], [2], [3]]
    bot_p = []
    for j, turns in enumerate((3, -3, 2)):
        aa, bb = [-k for k in reversed(top_p[j - 1])], list(top_p[j])
        for _ in range(abs(turns)):
            if turns > 0:
                aa, bb = reduce_w(aa + bb + [-k for k in reversed(aa)]), aa
            else:
                aa, bb = bb, reduce_w([-k for k in reversed(bb)] + aa + bb)
        bot_p.append((aa, bb))
    w3_pretzel = [reduce_w(bot_p[j][1] + bot_p[j + 1][0]) for j in range(2)]

    m3p = [[{(0,): m3[i][j]} if m3[i][j] else {} for j in range(4)] for i in range(4)]
    m3ip = [[{(0,): m3i[i][j]} if m3i[i][j] else {} for j in range(4)] for i in range(4)]

    def eval_w3_words(wlist, u3, w3, deg):
        mats = {}
        for idx in range(3):
            u, w = u3[idx], w3[idx]
            lmat = [[{} for _ in range(4)] for _ in range(4)]
            for i in range(4):
                for j in range(4):
                    c = {}
                    if i == j:
                        c[(0,)] = F(1)
                    if u[i][j]:
                        c[(1,)] = u[i][j]
                    if w[i][j]:
                        c[(2,)] = w[i][j]
                    lmat[i][j] = c
            mats[idx + 1] = mp_mul(lmat, m3p, deg)
            mats[-(idx + 1)] = mp_mul(m3ip, poly1_inv(lmat, deg), deg)
        out = []
        for wd in wlist:
            cur = ident
            for k in wd:
                cur = mp_mul(cur, mats[k], deg)
            out.append([[cur[i][j].get((deg,), F(0)) for j in range(4)] for i in range(4)])
        return sl4_coords(out[0]) + sl4_coords(out[1])

    d1_3_cols = []
    for gen in range(3):
        for b in bas:
            u3 = [z4, z4, z4]
            u3[gen] = b
            d1_3_cols.append(eval_w3_words(w3_braid, u3, [z4, z4, z4], 1))
    d1_3 = [[d1_3_cols[c][r] for c in range(45)] for r in range(30)]
    z1_3 = q_kernel(d1_3, 45)
    rk_d1_3 = q_rank(d1_3, 45)
    need(len(z1_3) == 23 and rk_d1_3 == 22, "w3.dims")

    # Pretzel presentation: verify identical dims and explicit single-block witnesses u_a, u_b
    d1_p_cols = []
    for gen in range(3):
        for b in bas:
            u3 = [z4, z4, z4]
            u3[gen] = b
            d1_p_cols.append(eval_w3_words(w3_pretzel, u3, [z4, z4, z4], 1))
    d1_p = [[d1_p_cols[c][r] for c in range(45)] for r in range(30)]
    z1_p = q_kernel(d1_p, 45)
    rk_d1_p = q_rank(d1_p, 45)
    need(len(z1_p) == 23 and rk_d1_p == 22, "w3.pretzel_dims")

    e24 = [[F(1 if (i, j) == (1, 3) else 0) for j in range(4)] for i in range(4)]
    w3_single_rks = []
    for e_off in (e14, e24):
        u_sb = [[[h2[i][j] + e_off[i][j] for j in range(4)] for i in range(4)], h2, h2]
        need(eval_w3_words(w3_pretzel, u_sb, [z4, z4, z4], 1) == [F(0)] * 30, "w3.sb.cocycle")
        half_u2 = [[[F(1, 2) * q_mmul(u_sb[g], u_sb[g])[i][j] for j in range(4)]
                    for i in range(4)] for g in range(3)]
        q2_sb = eval_w3_words(w3_pretzel, u_sb, half_u2, 2)
        w0_vec = q_solve(d1_p, [-x for x in q2_sb])
        w0_mats = [mat_from_sl4(w0_vec[k:k + 15]) for k in (0, 15, 30)]
        w_poly = [[[w0_mats[g][i][j] + half_u2[g][i][j] for j in range(4)]
                   for i in range(4)] for g in range(3)]
        for g in range(3):
            lmat = [[{} for _ in range(4)] for _ in range(4)]
            for i in range(4):
                for j in range(4):
                    c = {}
                    if i == j:
                        c[(0,)] = F(1)
                    if u_sb[g][i][j]:
                        c[(1,)] = u_sb[g][i][j]
                    if w_poly[g][i][j]:
                        c[(2,)] = w_poly[g][i][j]
                    lmat[i][j] = c
            need(mp_det4(lmat, 2) == {(0,): F(1)}, "w3.sb.det")
        need(eval_w3_words(w3_pretzel, u_sb, w_poly, 2) == [F(0)] * 30, "w3.sb.q2_lifted")
        r3_sb = eval_w3_words(w3_pretzel, u_sb, w_poly, 3)
        q2_u_raw = eval_w3_words(w3_pretzel, u_sb, half_sq(u_sb), 2)
        ind_sb = list(d1_p_cols)
        for zv in z1_p:
            zm = [mat_from_sl4(zv[k:k + 15]) for k in (0, 15, 30)]
            su = [[[u_sb[g][i][j] + zm[g][i][j] for j in range(4)] for i in range(4)]
                  for g in range(3)]
            qs = eval_w3_words(w3_pretzel, su, half_sq(su), 2)
            qz = eval_w3_words(w3_pretzel, zm, half_sq(zm), 2)
            ind_sb.append([a - b - c for a, b, c in zip(qs, q2_u_raw, qz)])
        rk_i = q_rank(ind_sb, 30)
        rk_a = q_rank(ind_sb + [r3_sb], 30)
        need(rk_i == 26 and rk_a == 26, "w3.single_block")
        w3_single_rks.append((rk_i, rk_a))
    return "CONTRAST_W4B_W3 W4B_U1=%d/%d W4B_U2=%d/%d W3_Z1=%d_H2=%d W3_SB_E14=%d/%d W3_SB_E24=%d/%d" % (
        rk_ind, rk_aug, rk_ind2, rk_aug2, len(z1_3), 30 - rk_d1_3,
        w3_single_rks[0][0], w3_single_rks[0][1], w3_single_rks[1][0], w3_single_rks[1][1])


def verify():
    _, d0, m1 = check_centralizer()
    m2 = check_poly_jet()
    m3 = check_arnold_slice(d0)
    m4 = check_riley_symbolic()
    m5 = check_riley_dim17(d0)
    m6 = check_w4b_and_w3()
    print("\n".join([m1, m2, m3, m4, m5, m6, "ALL_SECOND_PROOF_VERIFIED"]))


# Physical implementation mutations:
def controls():
    return [
        ("M01", "q_det4", "total += prod if inv % 2 == 0 else -prod",
         "total += prod if inv % 2 == 1 else -prod", "base.sl4"),
        ("M02", "q_rref", "a[i] = [x * inv if x else F(0) for x in a[i]]",
         "a[i] = [x * inv + F(1) if x else F(0) for x in a[i]]", "centralizer.abelian"),
        ("M03", "q_inv_det", "det *= pv", "det *= pv + F(1)", "arnold.det400"),
        ("M04", "base_m0", "[F(1), F(3), F(0), F(0)]",
         "[F(1), F(2), F(0), F(0)]", "base.sl4"),
        ("M05", "p_mul", "if d1 + sum(k2) <= maxd:",
         "if d1 + sum(k2) < maxd:", "polyjet.r2"),
        ("M06", "p_mod_s3", "return {k: v for k, v in p.items() if k[2] == 0}",
         "return {k: v for k, v in p.items() if k[1] == 0}", "koszul.upper_lower"),
        ("M07", "poly1_inv", "sgn = F(-1) if d % 2 else F(1)",
         "sgn = F(1) if d % 2 else F(-1)", "polyjet.r2"),
        ("M08", "check_centralizer", "c_sh = [[F(-3, 2), F(-1), F(0), F(0)],",
         "c_sh = [[F(-1, 2), F(-1), F(0), F(0)],", "centralizer.basis"),
        ("M09", "check_poly_jet", "wa[0][2] = F(-2, 5)",
         "wa[0][2] = F(2, 5)", "polyjet.vanish.2"),
        ("M10", "check_poly_jet", "wa[1][1] = F(1, 2)",
         "wa[1][1] = F(0)", "polyjet.det.a"),
        ("M11", "check_poly_jet", "psi_val = 2 * r3[0][2] + 3 * r3[1][2]",
         "psi_val = 2 * r3[0][2] - 3 * r3[1][2]", "polyjet.psi"),
        ("M12", "check_arnold_slice", "bmat[3][3] = p_add(inv1ps2, s3)",
         "bmat[3][3] = p_add(inv1ps2, p_scale(F(2), s3))", "arnold.inv"),
        ("M13", "check_arnold_slice", "return [[-t1[i][j] + 3 * zmat[i][j] - t2[i][j]",
         "return [[-t1[i][j] + 2 * zmat[i][j] - t2[i][j]", "matrix.singular"),
        ("M14", "check_arnold_slice", "coef = -l12_inv[ci_idx][ri_idx]",
         "coef = l12_inv[ci_idx][ri_idx]", "arnold.elim"),
        ("M15", "check_arnold_slice",
         "syz = p_add(p_mul(lb, ka, 4), p_scale(F(-1), p_mul(la, kb, 4)))",
         "syz = p_add(p_mul(lb, ka, 4), p_scale(F(1), p_mul(la, kb, 4)))", "koszul.lowdeg"),
        ("M16", "check_arnold_slice", "pt_u = (hs1, hs2, hs3, F(1), F(0), F(0), F(0))",
         "pt_u = (hs1, hs2, hs3, F(1), F(1), F(0), F(0))", "koszul.eval_u"),
        ("M17", "check_riley_symbolic", "t1 = b_mm2(b_mm2(b_mm2(b_mm2(a2, b2i), a2i), b2), a2)",
         "t1 = b_mm2(b_mm2(b_mm2(b_mm2(a2, b2i), a2i), b2), a2i)", "riley.sym.diag"),
        ("M18", "Q5", "return Q5(self.a * o.a + 5 * self.b * o.b, self.a * o.b + self.b * o.a)",
         "return Q5(self.a * o.a + 3 * self.b * o.b, self.a * o.b + self.b * o.a)", "riley.alpha"),
        ("M19", "l_inv_unit", "val = -(acc * c0i)", "val = acc * c0i", "riley.x_eq_h"),
        ("M20", "build_riley_arc", "c_m1 = -(Q5(2) * eta).inv()",
         "c_m1 = (Q5(2) * eta).inv()", "riley.limit"),
        ("M21", "build_riley_arc",
         "amat[0][2] = l_mul(f1, {2: Q5(2) * eta * ap} if ap else {}, ord_in)",
         "amat[0][1] = l_mul(f1, {2: Q5(2) * eta * ap} if ap else {}, ord_in)",
         "riley.word_mod_t13"),
        ("M22", "build_riley_arc", "gmat[1][1] = {0: ALPHA - Q5(3)}",
         "gmat[1][1] = {0: ALPHA - Q5(2)}", "riley.limit"),
        ("M23", "solve_riley_m_series", "h = l_add({0: Q5(3)}, l_mul(z2, inv_1pz, max_ord))",
         "h = l_add({0: Q5(3)}, l_mul(z_ser, inv_1pz, max_ord))", "riley.R_zero"),
        ("M24", "check_w4b_and_w3", "m4[2][3] = F(1)", "m4[2][3] = F(0)", "w4b.base"),
        ("M25", "check_w4b_and_w3", "u_wit = [e12, e12, e21]",
         "u_wit = [e12, e12, e12]", "w4b.massey"),
        ("M26", "check_w4b_and_w3", "for op in (1, 1, 1, -2, -1, -1, -1, -2):",
         "for op in (1, 1, -2, -1, -1, -2):", "w3.dims"),
        ("M27", "l_sqrt_unit", "inv2 = (Q5(2) * root0).inv()",
         "inv2 = (Q5(3) * root0).inv()", "riley.x_eq_h"),
        ("M28", "check_w4b_and_w3", "w0_vec = q_solve(d1_p, [-x for x in q2_sb])",
         "w0_vec = q_solve(d1_p, [x for x in q2_sb])", "w3.sb.q2_lifted"),
    ]


def ast_fingerprint(src_text):
    tree = ast.parse(src_text)
    dumped = ast.dump(tree, include_attributes=False).encode("utf-8")
    return hashlib.sha256(dumped).hexdigest()


def top_def_map(src_text):
    tree = ast.parse(src_text)
    out = {}
    for i, node in enumerate(tree.body):
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            key = node.name
        else:
            key = "__stmt_%d__" % i
        out[key] = ast.dump(node, include_attributes=False)
    return out


def mutants():
    source = Path(__file__).read_text(encoding="ascii")
    payload, tail_part = source.split("# Physical implementation mutations:", 1)
    base_ast = ast_fingerprint(source)
    base_defs = top_def_map(payload)
    items = controls()
    need(len(items) == EXPECTED_MUTANT_COUNT, "mutation.count")
    seen_ids = set()
    seen_old = set()
    seen_sha = set()
    seen_ast = {base_ast}
    opt = ["-O"] if sys.flags.optimize else []
    with tempfile.TemporaryDirectory() as fresh:
        for n, (cid, target_fn, old, new, expected_label) in enumerate(items, 1):
            need(cid == ("M%02d" % n) and cid not in seen_ids, "mutation.id.%d" % n)
            seen_ids.add(cid)
            need(old != new and old not in seen_old and payload.count(old) == 1,
                 "mutation.anchor.%d" % n)
            seen_old.add(old)
            mut_payload = payload.replace(old, new)
            mut_defs = top_def_map(mut_payload)
            changed = [k for k in base_defs if base_defs[k] != mut_defs.get(k)]
            need(changed == [target_fn], "mutation.target.%d" % n)
            mutant = mut_payload + "# Physical implementation mutations:" + tail_part
            f = Path(fresh).joinpath("mutant_%02d.py" % n)
            f.write_bytes(mutant.encode("ascii"))
            raw = f.read_bytes()
            digest = hashlib.sha256(raw).hexdigest()
            need(digest == hashlib.sha256(mutant.encode("ascii")).hexdigest(), "mutation.write")
            need(digest not in seen_sha, "mutation.unique.sha.%d" % n)
            seen_sha.add(digest)
            mast = ast_fingerprint(mutant)
            need(mast not in seen_ast, "mutation.unique.ast.%d" % n)
            seen_ast.add(mast)
            launch = (
                "import runpy,sys;v=sys.argv[1:];"
                "sys.stdout.reconfigure(encoding='utf-8',newline='\\n');"
                "sys.stderr.reconfigure(encoding='utf-8',newline='\\n');"
                "mode=(sys.flags.optimize,sys.flags.no_site,sys.flags.dont_write_bytecode);"
                "sys.exit(97) if mode!=(%d,1,1) else None;"
                "ns=runpy.run_path(v[0],run_name='__mutant__')\n"
                "try:\n ns['verify']()\n"
                "except ns['Failure'] as exc:\n print('REJECT:'+str(exc));sys.exit(1)"
            ) % sys.flags.optimize
            cmd = [sys.executable, "-B", "-S"] + opt + ["-c", launch, str(f)]
            proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)
            want = ("REJECT:" + expected_label + "\n").encode("ascii")
            need(proc.returncode == 1 and proc.stdout == want and not proc.stderr,
                 "mutation.label-or-crash.%d" % n)
            print("KILL", cid, digest, proc.stdout.decode("ascii").strip())
    need(len(seen_sha) == EXPECTED_MUTANT_COUNT, "mutation.final.sha")
    need(len(seen_ast) == EXPECTED_MUTANT_COUNT + 1, "mutation.final.ast")
    print("PHYSICAL", len(seen_sha))


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    if sys.argv[1:]:
        print("CLI_USAGE")
        sys.exit(2)
    try:
        verify()
        mutants()
    except Failure as exc:
        print("REJECT:" + str(exc))
        sys.exit(1)
