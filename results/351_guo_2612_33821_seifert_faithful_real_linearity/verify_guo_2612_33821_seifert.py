from __future__ import annotations
"""Exact verifier for Guo arXiv 2612.33821v1 Seifert faithful real linearity theorems."""
import ast
from collections import Counter
from fractions import Fraction
from functools import lru_cache
import hashlib
import itertools as it
import os
import pathlib
import subprocess
import sys
import tempfile


def check(cond, tag):
    if not cond:
        raise ValueError("CHECK:" + tag)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def pair(a, b):
    return sum(dot(x, y) for x, y in zip(a, b))


def rig_idx(spec):
    return pair(spec, spec) - pow(sum(spec[0]), 2)


def is_self_conj(spec, sg):
    shift = 1 if sg == -1 else 0
    return all(
        all(row[j] == row[(-j - shift) % len(row)] for j in range(len(row)))
        for row in spec
    )


@lru_cache(None)
def gen_rows(m, d, sg):
    out = []
    modv = m if sg == 1 else 2 * m
    for inds in it.combinations_with_replacement(range(m), d):
        total = sum(inds) if sg == 1 else (2 * sum(inds) + d)
        if total % modv != 0:
            continue
        row = tuple(inds.count(i) for i in range(m))
        if d > 1 and max(row) == d:
            continue
        out.append(row)
    return tuple(out)


@lru_cache(None)
def gen_specs(sg, d):
    if sg == -1 and (d % 2 != 0):
        return ()
    return tuple(
        s for s in it.product(*(gen_rows(m, d, sg) for m in (2, 3, 7)))
        if rig_idx(s) <= 2 and (sg == -1 or d == 1 or sum(r[0] for r in s) <= d)
    )


def make_spec(mults):
    return tuple(tuple(seq.count(j) for j in range(n)) for seq, n in zip(mults, (2, 3, 7)))


ONE_S = make_spec(((0,), (0,), (0,)))
W3_S = make_spec(((0, 1, 1), (0, 1, 2), (1, 2, 4)))
W3B_S = make_spec(((0, 1, 1), (0, 1, 2), (3, 5, 6)))
V6_S = make_spec(((0, 0, 1, 1, 1, 1), (0, 0, 1, 1, 2, 2), tuple(range(1, 7))))
M7_S = make_spec(((0, 0, 0, 1, 1, 1, 1), (0, 1, 1, 1, 2, 2, 2), tuple(range(7))))
SYM3_S = make_spec(((0, 0, 1, 1), (0, 1, 1, 2), (1, 2, 4, 5)))


def weil_upper(a, b):
    same_bonus = 2 if a == b else 0
    return sum(a[0]) * sum(b[0]) - pair(a, b) + same_bonus


def real_options(sg, d):
    for s in gen_specs(sg, d):
        if is_self_conj(s, sg):
            yield s
    if d % 2 == 0:
        half = divmod(d, 2)[0]
        if half > 1:
            for s in gen_specs(sg, half):
                yield s


def qt_add(u, v):
    return tuple(x + y for x, y in zip(u, v))


def qt_sub(u, v):
    return tuple(x - y for x, y in zip(u, v))


def qt_mul(u, v):
    # Q[t]/(t^3 - t^2 - 2t + 1): t^3 = t^2 + 2t - 1, t^4 = 3t^2 + t - 1
    p = [Fraction(0)] * 5
    for i in range(3):
        for j in range(3):
            p[i + j] += u[i] * v[j]
    c0, c1, c2, c3, c4 = p
    return (c0 - c3 - c4, c1 + 2 * c3 + c4, c2 + c3 + 3 * c4)


def qit_add(x, y):
    return (qt_add(x[0], y[0]), qt_add(x[1], y[1]))


def qit_sub(x, y):
    return (qt_sub(x[0], y[0]), qt_sub(x[1], y[1]))


def qit_mul(x, y):
    re = qt_sub(qt_mul(x[0], y[0]), qt_mul(x[1], y[1]))
    im = qt_add(qt_mul(x[0], y[1]), qt_mul(x[1], y[0]))
    return (re, im)


def qit_conj(x):
    return (x[0], tuple(-c for c in x[1]))


def qit_mat_mul(m1, m2):
    out = []
    for i in range(2):
        row = []
        for j in range(2):
            s = qit_add(qit_mul(m1[i][0], m2[0][j]), qit_mul(m1[i][1], m2[1][j]))
            row.append(s)
        out.append(tuple(row))
    return tuple(out)


def qit_mat_pow(m, n):
    z0 = ((Fraction(0), Fraction(0), Fraction(0)), (Fraction(0), Fraction(0), Fraction(0)))
    o1 = ((Fraction(1), Fraction(0), Fraction(0)), (Fraction(0), Fraction(0), Fraction(0)))
    acc = ((o1, z0), (z0, o1))
    for _ in range(n):
        acc = qit_mat_mul(acc, m)
    return acc


def qit_mat_conj(m):
    return tuple(tuple(qit_conj(c) for c in r) for r in m)


def check_spectrum():
    counts_pos = tuple(
        (len(gen_specs(1, d)), sum(1 for s in gen_specs(1, d) if is_self_conj(s, 1)))
        for d in range(1, 10)
    )
    counts_neg = tuple(
        (len(gen_specs(-1, d)), sum(1 for s in gen_specs(-1, d) if is_self_conj(s, -1)))
        for d in range(1, 10)
    )
    check(
        counts_pos == ((1, 1), (0, 0), (5, 3), (3, 3), (3, 3), (2, 2), (2, 2), (16, 4), (11, 3)),
        "POS_TABLE",
    )
    check(
        counts_neg == ((0, 0), (3, 3), (0, 0), (5, 3), (0, 0), (16, 4), (0, 0), (17, 5), (0, 0)),
        "NEG_TABLE",
    )
    split_nu1 = make_spec(((0, 1), (0, 2), (0, 6)))
    check(split_nu1 in gen_specs(-1, 2), "SPLIT_NU1_SPEC")
    neg_hits = []
    pos_hits = []
    for sg in (1, -1):
        for p in range(1, 5):
            for q in range(1, 10 - 2 * p):
                for a, b in it.product(real_options(sg, p), real_options(sg, q)):
                    if sg == -1 and a != split_nu1:
                        continue
                    if weil_upper(a, b) > 0:
                        if sg == 1:
                            pos_hits.append((p, q, a, b))
                        else:
                            neg_hits.append((p, q, a, b))
    exp_pos = {(1, 6, ONE_S, W3_S), (1, 6, ONE_S, W3B_S), (1, 6, ONE_S, V6_S), (1, 7, ONE_S, M7_S)}
    check(set(pos_hits) == exp_pos, "POS_HITS")
    check(set(neg_hits) == {(2, 4, split_nu1, SYM3_S)}, "NEG_HITS")
    check([dot(x, y) for x, y in zip(W3_S, V6_S)] == [10, 6, 3] and weil_upper(W3_S, V6_S) == -1, "WEIL_V6")
    check(all(rig_idx(s) == 2 for s in (W3_S, W3B_S, M7_S, SYM3_S)), "RIGID_IDX")

    def sym_cube(n, nu):
        exps = [(w * nu) % (2 * n) for w in (-3, -1, 1, 3)]
        return tuple(exps.count(2 * j + 1) for j in range(n))

    check(tuple(sym_cube(n, nu) for n, nu in ((2, 1), (3, 1), (7, 3))) == SYM3_S, "SYM3_SPEC")

    # Exact Q[i, t]/(t^3 - t^2 - 2t + 1) realization of 2x2 (A, B, Z) and antilinear J
    z0 = ((Fraction(0), Fraction(0), Fraction(0)), (Fraction(0), Fraction(0), Fraction(0)))
    o1 = ((Fraction(1), Fraction(0), Fraction(0)), (Fraction(0), Fraction(0), Fraction(0)))
    m1 = ((Fraction(-1), Fraction(0), Fraction(0)), (Fraction(0), Fraction(0), Fraction(0)))
    ii = ((Fraction(0), Fraction(0), Fraction(0)), (Fraction(1), Fraction(0), Fraction(0)))
    mi = ((Fraction(0), Fraction(0), Fraction(0)), (Fraction(-1), Fraction(0), Fraction(0)))
    tt = ((Fraction(0), Fraction(1), Fraction(0)), (Fraction(0), Fraction(0), Fraction(0)))
    lval = ((Fraction(-3, 4), Fraction(0), Fraction(1, 4)), (Fraction(0), Fraction(0), Fraction(0)))
    b00 = ((Fraction(1, 2), Fraction(0), Fraction(0)), (Fraction(0), Fraction(-1, 2), Fraction(0)))
    b11 = ((Fraction(1, 2), Fraction(0), Fraction(0)), (Fraction(0), Fraction(1, 2), Fraction(0)))
    mat_a = ((ii, z0), (z0, mi))
    mat_b = ((b00, o1), (lval, b11))
    mat_ab = qit_mat_mul(mat_a, mat_b)
    neg_id = ((m1, z0), (z0, m1))
    check(qit_mat_pow(mat_a, 2) == neg_id, "NEG2D_A2")
    check(qit_mat_pow(mat_b, 3) == neg_id, "NEG2D_B3")
    check(qit_add(mat_ab[0][0], mat_ab[1][1]) == tt, "NEG2D_TR_AB")
    det_b = qit_sub(qit_mul(mat_b[0][0], mat_b[1][1]), qit_mul(mat_b[0][1], mat_b[1][0]))
    check(det_b == o1, "NEG2D_DET_B")
    check(qit_mat_pow(mat_ab, 7) == neg_id, "NEG2D_Z7")
    mat_j = ((z0, o1), (lval, z0))
    check(qit_mat_mul(mat_j, qit_mat_conj(mat_a)) == qit_mat_mul(mat_a, mat_j), "NEG2D_JA")
    check(qit_mat_mul(mat_j, qit_mat_conj(mat_b)) == qit_mat_mul(mat_b, mat_j), "NEG2D_JB")
    check(qit_mat_mul(mat_j, qit_mat_conj(mat_j)) == ((lval, z0), (z0, lval)), "NEG2D_J2")

    def poly_f(t):
        return pow(t, 3) - pow(t, 2) - 2 * t + 1

    def poly_q(v):
        return pow(v, 3) + 2 * pow(v, 2) - 8 * v - 8

    for k in range(-4, 5):
        tk = Fraction(k, 3)
        check(poly_q(-2 * tk) == -8 * poly_f(tk), "V_EQ_NEG2T")

    intervals = (
        (Fraction(-5, 4), Fraction(-6, 5)),
        (Fraction(2, 5), Fraction(1, 2)),
        (Fraction(9, 5), Fraction(19, 10)),
    )
    check(all(poly_f(a) * poly_f(b) < 0 for a, b in intervals), "COS_ROOTS")
    check(max(max(a * a, b * b) for a, b in intervals[:2]) < 3 < pow(intervals[2][0], 2), "REAL_QUAT_TYPE")
    return len(pos_hits), len(neg_hits)


def perm_comp(g, h):
    return tuple(g[i] for i in h)


def perm_inv(g):
    out = [0] * len(g)
    for i, j in enumerate(g):
        out[j] = i
    return tuple(out)


def perm_pow(g, k):
    out = tuple(range(len(g)))
    for _ in range(k):
        out = perm_comp(out, g)
    return out


def perm_order(g):
    ident_p = tuple(range(len(g)))
    cur = g
    ordv = 1
    while cur != ident_p:
        cur = perm_comp(cur, g)
        ordv += 1
    return ordv


def psl_gens(q):
    def fadd(a, b):
        return (a + b) % 7 if q == 7 else (a ^ b)

    def fmul(a, b):
        if q == 7:
            return (a * b) % 7
        res = 0
        aa, bb = a, b
        while bb:
            if bb & 1:
                res ^= aa
            aa <<= 1
            if aa & 8:
                aa ^= 11
            bb >>= 1
        return res

    def fdiv(a, b):
        if b == 0:
            return q
        return next(r for r in range(q) if fmul(r, b) == a)

    def mob(a, b, c, d):
        return tuple(fdiv(fadd(fmul(a, i), b), fadd(fmul(c, i), d)) for i in range(q)) + (fdiv(a, c),)

    if q == 7:
        return mob(0, 6, 1, 0), mob(0, 6, 1, 1)
    return mob(1, 2, 0, 1), mob(0, 1, 1, 1)


def zu_add(a, b):
    return a[0] + b[0], a[1] + b[1]


def zu_mul(a, b):
    x, y = a
    z, w = b
    return x * z - 2 * y * w, x * w + y * z - y * w


def zu_scale(n, a):
    return n * a[0], n * a[1]


def zu_sum(items):
    acc = (0, 0)
    for itm in items:
        acc = zu_add(acc, itm)
    return acc


def zu_conj(a):
    return a[0] - a[1], -a[1]


def check_psl(q):
    x, y = psl_gens(q)
    z = perm_inv(perm_comp(x, y))
    e = perm_pow(x, 0)
    check([perm_order(g) for g in (x, y, z)] == [2, 3, 7], "PSL_REL")
    grp = [e]
    seen = {e}
    for g in grp:
        for h in (x, y):
            t = perm_comp(g, h)
            if t not in seen:
                seen.add(t)
                grp.append(t)
    exp_ords = {1: 1, 2: 21, 3: 56, 4: 42, 7: 48} if q == 7 else {1: 1, 2: 63, 3: 56, 7: 216, 9: 168}
    check(Counter(map(perm_order, grp)) == exp_ords, "PSL_ORDERS")
    invs = {g: perm_inv(g) for g in grp}
    classes = []
    tag = {}
    for g in grp:
        if g in tag:
            continue
        cls = {perm_comp(perm_comp(h, g), invs[h]) for h in grp}
        for t in cls:
            tag[t] = len(classes)
        classes.append(tuple(sorted(cls)))
    exp_cls = [1, 21, 24, 24, 42, 56] if q == 7 else [1, 56, 56, 56, 56, 63, 72, 72, 72]
    check(sorted(map(len, classes)) == exp_cls, "PSL_CLASSES")

    def chi(g):
        n = perm_order(g)
        if q == 7:
            if n == 7:
                return (0, 1) if tag[g] == tag[z] else (-1, -1)
            return ({1: 3, 2: -1, 3: 0, 4: 1}[n], 0)
        return ({1: 7, 2: -1, 3: -2, 7: 0, 9: 1}[n], 0)

    vals = {g: chi(g) for g in grp}
    deg = vals[e][0]
    eqs = 0
    for c_t in classes:
        s_el = c_t[0]
        for c_c in classes:
            lhs = zu_scale(deg, zu_sum(vals[perm_comp(invs[g], s_el)] for g in c_c))
            rhs = zu_scale(len(c_c), zu_mul(vals[invs[c_c[0]]], vals[s_el]))
            check(lhs == rhs, "PSL_CENTRE")
            eqs += 1
    check(eqs == (36 if q == 7 else 81), "PSL_EQ_COUNT")
    check(zu_sum(zu_mul(zu_conj(v), v) for v in vals.values()) == (len(grp), 0), "PSL_NORM")
    fs = zu_sum(vals[perm_comp(g, g)] for g in grp)
    check(fs == ((0, 0) if q == 7 else (len(grp), 0)), "PSL_FS")
    check(sum(1 for v in vals.values() if v == (deg, 0)) == 1, "PSL_FAITHFUL")

    target_spec = W3_S if q == 7 else M7_S
    for n, g, row in zip((2, 3, 7), (x, y, z), target_spec):
        for k in range(n):
            coeffs = [0] * n
            for j, mult in enumerate(row):
                coeffs[(j * k) % n] += mult
            a, b = vals[perm_pow(g, k)]
            coeffs[0] -= a
            if n == 7:
                for j in (1, 2, 4):
                    coeffs[j] -= b
            else:
                check(b == 0, "PSL_CYCLIC")
            check(len(set(coeffs)) == 1, "PSL_CYCLIC")
    return len(grp), len(classes), eqs, fs[0]


def mat_ident(n):
    return tuple(tuple(1 if i == j else 0 for j in range(n)) for i in range(n))


def mat_mul(a, b):
    return tuple(tuple(dot(r, c) for c in zip(*b)) for r in a)


def mat_add(a, b):
    return tuple(tuple(x + y for x, y in zip(r1, r2)) for r1, r2 in zip(a, b))


def mat_sub(a, b):
    return tuple(tuple(x - y for x, y in zip(r1, r2)) for r1, r2 in zip(a, b))


def mat_scale(s, a):
    return tuple(tuple(s * x for x in r) for r in a)


def mat_pow(a, n):
    out = mat_ident(len(a))
    for _ in range(n):
        out = mat_mul(out, a)
    return out


def mat_det(a):
    if len(a) == 0:
        return 1
    return sum(
        pow(-1, j) * v * mat_det(tuple(r[:j] + r[j + 1:] for r in a[1:]))
        for j, v in enumerate(a[0])
    )


def mat_vec(a, v):
    return tuple(dot(r, v) for r in a)


def vec_mat(v, a):
    return tuple(dot(v, c) for c in zip(*a))


def vec_sub(v, w):
    return tuple(x - y for x, y in zip(v, w))


def inv2(a):
    (x, y), (z, w) = a
    dv = mat_det(a)
    return tuple(tuple(Fraction(t, dv) for t in r) for r in ((w, -y), (-z, x)))


def adj_sl2(a):
    basis = (((1, 0), (0, -1)), ((0, 1), (0, 0)), ((0, 0), (1, 0)))
    cols = []
    ai = inv2(a)
    for bv in basis:
        m = mat_mul(mat_mul(a, bv), ai)
        cols.append((m[0][0], m[0][1], m[1][0]))
    return tuple(zip(*cols))


def check_flag():
    rel = ((2, 0, 0, 1), (0, 3, 0, -1), (0, 0, 7, -1), (1, 1, 1, 0))
    check(abs(mat_det(rel)) == 1, "PERFECT_DET")

    def partitions(n, upper):
        if n == 0:
            yield ()
            return
        for j in range(1, min(n, upper) + 1):
            for rest in partitions(n - j, j):
                yield (j,) + rest

    trials = 0
    for d in range(1, 10):
        for part in partitions(d, d):
            if max(part) < 2:
                continue
            survivors = {(i, j) for i, ell in enumerate(part) for j in range(ell) if j + 2 >= ell}
            edges = {(i, j): (i, j - 1) for i, j in survivors if (i, j - 1) in survivors}
            rk = len(set(edges.values()))
            ker_dim = len(survivors) - rk
            check(rk > 0 and all(v not in edges for v in edges.values()), "FLAG_N2")
            check(rk == sum(1 for ell in part if ell > 1) and ker_dim - rk == part.count(1), "FLAG_RANK")
            trials += 1
    check(trials == 87, "JORDAN_COUNT")

    def pack2(a, c):
        z = (0, 0)
        return tuple(a[i] + c[i] for i in range(2)) + tuple(z + a[i] for i in range(2))

    def pack3(a, d, b, c, e):
        z = (0, 0)
        top = tuple(a[i] + b[i] + c[i] for i in range(2))
        mid = tuple(z + d[i] + e[i] for i in range(2))
        bot = tuple(z + z + a[i] for i in range(2))
        return top + mid + bot

    def tr2(m):
        return m[0][0] + m[1][1]

    a = ((1, 1), (0, 1))
    d = ((1, 0), (2, 1))
    b = ((2, 3), (1, 1))
    c = ((0, 1), (-1, 0))
    # M = 0 degenerate 2-block trace additivity
    p2u = pack2(a, b)
    p2v = pack2(d, c)
    p2uv = mat_mul(p2u, p2v)
    t2_u = tr2(mat_mul(b, inv2(a)))
    t2_v = tr2(mat_mul(c, inv2(d)))
    t2_uv = tr2(mat_mul(tuple(r[2:] for r in p2uv[:2]), inv2(tuple(r[:2] for r in p2uv[:2]))))
    check(t2_uv == t2_u + t2_v, "BLOCK2_M0_ADD")

    u = pack3(a, d, b, c, d)
    v = pack3(d, a, c, b, a)
    uv = mat_mul(u, v)

    def tr_block(w):
        hblk = tuple(r[:2] for r in w[:2])
        cblk = tuple(r[4:] for r in w[:2])
        tmat = mat_mul(cblk, inv2(hblk))
        return tmat[0][0] + tmat[1][1]

    cross_term = mat_mul(mat_mul(b, a), inv2(mat_mul(a, d)))
    check(tr_block(uv) - tr_block(u) - tr_block(v) == tr2(cross_term), "TRACE_CUP")

    # lambda = -1 central scalar cancellation: alpha(g h) == alpha(g), beta(g h) == beta(g)
    id2 = mat_ident(2)
    z2 = ((0, 0), (0, 0))
    h_neg = pack3(mat_scale(-1, id2), mat_scale(-1, id2), z2, mat_scale(-1, id2), z2)
    uh = mat_mul(u, h_neg)
    hu = mat_mul(h_neg, u)
    alpha_u = mat_mul(tuple(r[2:4] for r in u[:2]), inv2(tuple(r[2:4] for r in u[2:4])))
    alpha_uh = mat_mul(tuple(r[2:4] for r in uh[:2]), inv2(tuple(r[2:4] for r in uh[2:4])))
    alpha_hu = mat_mul(tuple(r[2:4] for r in hu[:2]), inv2(tuple(r[2:4] for r in hu[2:4])))
    beta_u = mat_mul(tuple(r[4:] for r in u[2:4]), inv2(tuple(r[4:] for r in u[4:])))
    beta_uh = mat_mul(tuple(r[4:] for r in uh[2:4]), inv2(tuple(r[4:] for r in uh[4:])))
    beta_hu = mat_mul(tuple(r[4:] for r in hu[2:4]), inv2(tuple(r[4:] for r in hu[4:])))
    check(alpha_uh == alpha_u and alpha_hu == alpha_u, "CENTRAL_CANCEL")
    check(beta_uh == beta_u and beta_hu == beta_u, "CENTRAL_CANCEL")

    # 1-coboundary trivialization psi_beta and psi_alpha across all ordered pairs + asymmetric regression
    x_mat = ((1, -2), (3, 1))
    y_mat = ((2, 1), (-1, 3))
    beta_cb = lambda ag, dg: mat_sub(mat_mul(dg, x_mat), mat_mul(x_mat, ag))
    alpha_cb = lambda ag, dg: mat_sub(mat_mul(ag, y_mat), mat_mul(y_mat, dg))
    c_asym = ((0, 2), (-1, 0))
    gens_b = (
        (a, d, b),
        (d, a, c),
        (d, a, c_asym),
    )
    # Exact transported primitive: psi_beta(g) = tr(alpha(g) * (g . X)) = tr(B(g) * X * A(g)^-1)
    psi_b_exact = lambda bg, ag: tr2(mat_mul(mat_mul(bg, x_mat), inv2(ag)))
    psi_b_wrong = lambda bg, dg: tr2(mat_mul(mat_mul(bg, inv2(dg)), x_mat))
    wrong_b_mismatches = 0
    expected_pairs = {(i, j) for i in range(3) for j in range(3)}
    seen_b_pairs = set()
    for ib, (ag, dg, bg) in enumerate(gens_b):
        for jb, (ah, dh, bh) in enumerate(gens_b):
            seen_b_pairs.add((ib, jb))
            agh = mat_mul(ag, ah)
            dgh = mat_mul(dg, dh)
            bgh = mat_add(mat_mul(ag, bh), mat_mul(bg, dh))
            eh = mat_mul(beta_cb(ah, dh), inv2(ah))
            cross_b = tr2(mat_mul(mat_mul(bg, eh), inv2(ag)))
            diff_exact = psi_b_exact(bgh, agh) - psi_b_exact(bg, ag) - psi_b_exact(bh, ah)
            check(cross_b == diff_exact, "COBOUND_BETA")
            diff_wrong = psi_b_wrong(bgh, dgh) - psi_b_wrong(bg, dg) - psi_b_wrong(bh, dh)
            if diff_wrong != cross_b:
                wrong_b_mismatches += 1
    check(seen_b_pairs == expected_pairs, "COBOUND_BETA_COVERAGE")
    check(wrong_b_mismatches >= 5, "COBOUND_BETA_REJECT_UNTWISTED")

    # Exact transported primitive: psi_alpha(g) = -tr(Y * E(g) * A(g)^-1) = -tr(Y * beta(g))
    # Wait: check alpha(g) = A(g) Y D(g)^-1 - Y => tr(alpha(g) D(g) beta(h) A(g)^-1)
    # = tr(A(g) Y beta(h) A(g)^-1) - tr(Y D(g) beta(h) A(g)^-1) = tr(Y beta(h)) - tr(Y (beta(gh) - beta(g)))
    # = -tr(Y beta(gh)) + tr(Y beta(g)) + tr(Y beta(h)) = psi_a(gh) - psi_a(g) - psi_a(h) for ALL pairs!
    gens_a = (
        (a, d, d),
        (d, a, a),
        (d, a, c_asym),
    )
    psi_a_exact = lambda eg, ag: -tr2(mat_mul(y_mat, mat_mul(eg, inv2(ag))))
    seen_a_pairs = set()
    for ia, (ag, dg, eg) in enumerate(gens_a):
        for ja, (ah, dh, eh) in enumerate(gens_a):
            seen_a_pairs.add((ia, ja))
            agh = mat_mul(ag, ah)
            egh = mat_add(mat_mul(dg, eh), mat_mul(eg, ah))
            bh = mat_mul(eh, inv2(ah))
            cross_a = tr2(mat_mul(mat_mul(alpha_cb(ag, dg), inv2(dg)), mat_mul(dg, mat_mul(bh, inv2(ag)))))
            diff_a = psi_a_exact(egh, agh) - psi_a_exact(eg, ag) - psi_a_exact(eh, ah)
            check(cross_a == diff_a, "COBOUND_ALPHA")
    check(seen_a_pairs == expected_pairs, "COBOUND_ALPHA_COVERAGE")
    return trials


def check_topology():
    id3 = mat_ident(3)
    flip = ((1, 0), (0, -1))
    a0 = ((2, 1), (1, 1))
    kform = ((2, 0, 0), (0, 0, 1), (0, 1, 0))
    for mat in (flip, a0, mat_mul(flip, a0)):
        dmat = adj_sl2(mat)
        kchk = mat_mul(mat_mul(tuple(zip(*dmat)), kform), dmat)
        check(mat_det(dmat) == 1 and kchk == kform, "AD_KILLING")

    row = (1, -2, 3)
    col = (3, 1, 2)

    def block5(eps, dmat, top_val):
        bvec = vec_sub(vec_mat(row, dmat), tuple(eps * i for i in row))
        evec = vec_sub(col, mat_vec(dmat, col))
        r0 = ((eps,) + bvec + (top_val - dot(bvec, col),),)
        rmid = tuple((0,) + r + (s,) for r, s in zip(dmat, evec))
        rlast = ((0, 0, 0, 0, 1),)
        return r0 + rmid + rlast

    g = adj_sl2(flip)
    h = adj_sl2(a0)
    check(mat_mul(block5(-1, g, 4), block5(1, h, 7)) == block5(-1, mat_mul(g, h), 4 - 7), "TWIST_LAW")
    check(mat_mul(block5(1, h, 7), block5(-1, g, 4)) == block5(-1, mat_mul(h, g), 7 + 4), "TWIST_MIX")

    # Non-coboundary twisted 2-cocycle on D_4 across all 64 pairs: R^4 = h^1, S^2 = 1, SRS = h^0 R^-1
    d4_elems = [(a, b) for b in (0, 1) for a in range(4)]

    def d4_eps(el):
        return 1 if el[1] == 0 else -1

    def d4_mul(x, y):
        a, b = x
        c, d = y
        if b == 0:
            s_a = a + c
            return (s_a % 4, d), (1 if s_a >= 4 else 0)
        # s r^c = r^{-c} s; in extension S R^c = h^q R^{(-c)%4} S where for c in 1..3, R^c R^{4-c} = h^1
        # S R^c S = h^{-1} R^{4-c} for c in 1..3 (since S R^4 S = h^-1 and (S R S)^4 = (R^-1)^4 = h^-1)
        # Check: (r^a s)(r^c s^d) = r^a (s r^c s) s^{1-d}:
        if c == 0:
            return (a, 1 - d), 0
        # R^a * (h^-1 R^{4-c}) = h^-1 R^{a + 4 - c}
        tot = a + (4 - c)
        carry = 1 if tot >= 4 else 0
        return (tot % 4, 1 - d), carry - 1

    cocycle_pairs = 0
    for x in d4_elems:
        for y in d4_elems:
            xy, c_xy = d4_mul(x, y)
            cocycle_pairs += 1
            for z in d4_elems:
                yz, c_yz = d4_mul(y, z)
                xy_z, c_xy_z = d4_mul(xy, z)
                x_yz, c_x_yz = d4_mul(x, yz)
                check(xy_z == x_yz, "D4_ASSOC")
                check(c_xy + c_xy_z == d4_eps(x) * c_yz + c_x_yz, "D4_COCYCLE")
    check(cocycle_pairs == 64, "D4_PAIRS")
    # Prove c is NOT an integral twisted 1-coboundary: sum_{j=0..3} c(r^j, r) = 1 != 0 (mod 4)
    r_power_sum = sum(d4_mul((j, 0), (1, 0))[1] for j in range(4))
    check(r_power_sum == 1 and r_power_sum % 4 != 0, "D4_NONCOBOUND")
    # Verify exact GL_5(Q) twisted (1,3,1) representation realizing D_4 extension with f(r^a s^b) = a/4
    rot_mat = adj_sl2(((1, -1), (1, 1)))  # order 4 in SL_3(Q)
    ref_mat = adj_sl2(((1, 0), (0, -1)))  # order 2, conjugates rot_mat to rot_mat^-1
    conj_rot = mat_mul(mat_mul(ref_mat, rot_mat), ref_mat)
    check(mat_pow(rot_mat, 4) == id3 and conj_rot == mat_pow(rot_mat, 3), "D4_MAT")

    def d4_rep(el, n_val):
        a, b = el
        dmat = mat_pow(rot_mat, a) if b == 0 else mat_mul(mat_pow(rot_mat, a), ref_mat)
        fval = Fraction(a, 4)
        return block5(d4_eps(el), dmat, n_val + fval)

    for x in d4_elems:
        for y in d4_elems:
            xy, c_xy = d4_mul(x, y)
            check(mat_mul(d4_rep(x, 0), d4_rep(y, 0)) == d4_rep(xy, c_xy), "D4_BLOCK5")

    cone_tests = 0
    for m, lmat in (
        (2, ((0, -1), (1, 0))),
        (3, ((0, -1), (1, 1))),
        (4, ((1, -1), (1, 1))),
        (6, ((0, -1), (3, 3))),
    ):
        rmat = adj_sl2(lmat)
        check(mat_pow(rmat, m) == id3 and all(mat_pow(rmat, k) != id3 for k in range(1, m)), "CONE_ORDER")
        for p in (-3, -1, 1, 2):
            check(mat_pow(block5(1, rmat, Fraction(p, m)), m) == block5(1, id3, p), "CONE_POWER")
            cone_tests += 1

    # Sweep bounded hyperbolic (k, ms) tuples: 1 <= k <= 5, 0 <= s <= 4, 2 <= m_i <= 7
    hyp_count = 0
    min_by_k = {}
    for k in range(1, 6):
        for s in range(0, 5):
            for ms in it.combinations_with_replacement(range(2, 8), s):
                chi = 2 - k - sum(1 - Fraction(1, m) for m in ms)
                if chi < 0:
                    dim = 3 * k - 6 + 2 * s
                    check(dim >= 1, "DECK_DIM")
                    if k not in min_by_k or dim < min_by_k[k]:
                        min_by_k[k] = dim
                    hyp_count += 1
    check(min_by_k == {1: 1, 2: 2, 3: 3, 4: 6, 5: 9} and hyp_count > 500, "DECK_SWEEP")
    return cone_tests, hyp_count


SECTIONS = {
    "flag": check_flag,
    "spec": check_spectrum,
    "psl7": lambda: check_psl(7),
    "psl8": lambda: check_psl(8),
    "top": check_topology,
}


MUTANTS = (
    ("perf_sign", "flag", "PERFECT_DET", "(0, 0, 7, ", "-1)", "1)"),
    ("flag_quot", "flag", "FLAG_N2", "if j + ", "2 >= ell", "1 >= ell"),
    ("flag_rank", "flag", "FLAG_RANK", "ker_dim - rk == part.count(", "1)", "2)"),
    ("jordan_cnt", "flag", "JORDAN_COUNT",
     "check(trials == ", '87, "JORDAN_COUNT")', '86, "JORDAN_COUNT")'),
    ("blk2_add", "flag", "BLOCK2_M0_ADD", "t2_u + ", "t2_v", "2 * t2_v"),
    ("trace_inv", "flag", "TRACE_CUP", "mat_mul(b, a), ", "inv2(mat_mul(a, d))", "mat_mul(a, d)"),
    ("cent_neg", "flag", "CENTRAL_CANCEL",
     "h_neg = pack3(mat_scale(-1, id2), mat_scale(", "-1, id2),", "1, id2),"),
    ("cb_beta", "flag", "COBOUND_BETA",
     "psi_b_exact = lambda bg, ag: tr2(mat_mul(mat_mul(bg, x_mat), ", "inv2(ag)))", "ag))"),
    ("cb_alpha", "flag", "COBOUND_ALPHA",
     "psi_a_exact = lambda eg, ag: ", "-tr2(mat_mul(y_mat, mat_mul(eg, inv2(ag))))",
     "tr2(mat_mul(y_mat, mat_mul(eg, inv2(ag))))"),
    ("cb_beta_cov", "flag", "COBOUND_BETA_COVERAGE",
     "for ib, (ag, dg, bg) in enumerate(", "gens_b):", "gens_b[:1]):"),
    ("cb_alpha_cov", "flag", "COBOUND_ALPHA_COVERAGE",
     "for ia, (ag, dg, eg) in enumerate(", "gens_a):", "gens_a[:1]):"),
    ("pos_tbl", "spec", "POS_TABLE", "(16, 4), (11, ", "3))", "2))"),
    ("neg_tbl", "spec", "NEG_TABLE", "(17, 5), (0, ", "0))", "1))"),
    ("split_nu1", "spec", "SPLIT_NU1_SPEC", "split_nu1 = make_spec(((0, 1), (0, 2), (0, ", "6)))", "5)))"),
    ("pos_budget", "spec", "POS_HITS", "for q in range(1, ", "10 - 2 * p):", "9 - 2 * p):"),
    ("neg_hit", "spec", "NEG_HITS", "(2, 4, split_nu1, ", "SYM3_S)}", "V6_S)}"),
    ("weil_v6", "spec", "WEIL_V6", "[10, 6, ", "3]", "2]"),
    ("rigid_idx", "spec", "RIGID_IDX", "all(rig_idx(s) == ", "2 for s", "1 for s"),
    ("sym3_nu", "spec", "SYM3_SPEC", "(7, ", "3))) == SYM3_S", "1))) == SYM3_S"),
    ("neg2d_a2", "spec", "NEG2D_A2", "mat_a = ((", "ii, z0), (z0, mi))", "o1, z0), (z0, mi))"),
    ("neg2d_b3", "spec", "NEG2D_B3",
     "b11 = ((Fraction(1, 2), Fraction(0), Fraction(0)), (Fraction(0), Fraction(", "1, 2),", "1, 3),"),
    ("neg2d_det", "spec", "NEG2D_DET_B", "check(det_b == ", "o1,", "m1,"),
    ("neg2d_tr", "spec", "NEG2D_TR_AB",
     "check(qit_add(mat_ab[0][0], mat_ab[1][1]) == ", 'tt, "NEG2D_TR_AB")', 'o1, "NEG2D_TR_AB")'),
    ("neg2d_lval", "spec", "NEG2D_B3", "lval = ((Fraction(", "-3, 4),", "-1, 4),"),
    ("neg2d_z7", "spec", "NEG2D_Z7", "qit_mat_pow(mat_ab, ", "7) == neg_id", "6) == neg_id"),
    ("neg2d_ja", "spec", "NEG2D_JA",
     "qit_mat_mul(mat_j, qit_mat_conj(mat_a)) == ",
     "qit_mat_mul(mat_a, mat_j)", "qit_mat_mul(mat_b, mat_j)"),
    ("neg2d_j2", "spec", "NEG2D_J2",
     "qit_mat_mul(mat_j, qit_mat_conj(mat_j)) == ((", "lval, z0),", "o1, z0),"),
    ("v_neg2t", "spec", "V_EQ_NEG2T", "poly_q(", "-2 * tk)", "2 * tk)"),
    ("cos_iso", "spec", "COS_ROOTS",
     "(Fraction(", "2, 5), Fraction(1, 2))", "1, 2), Fraction(3, 5))"),
    ("real_quat", "spec", "REAL_QUAT_TYPE", "intervals[:2]) < ", "3 < pow(", "4 < pow("),
    ("psl7_cent", "psl7", "PSL_CENTRE",
     "zu_mul(vals[", "invs[c_c[0]]], vals[s_el])", "c_c[0]], vals[s_el])"),
    ("psl7_cnt", "psl7", "PSL_EQ_COUNT", "eqs += ", "1", "2"),
    ("psl7_cyc", "psl7", "PSL_CYCLIC", "for j in ", "(1, 2, 4):", "(3, 5, 6):"),
    ("psl8_gen", "psl8", "PSL_REL", "return mob(1, ", "2, 0, 1)", "1, 0, 1)"),
    ("psl8_chi", "psl8", "PSL_CENTRE", "3: ", "-2, 7: 0", "-1, 7: 0"),
    ("psl8_fs", "psl8", "PSL_FS",
     "fs = zu_sum(vals[", "perm_comp(g, g)] for g in grp)", "g] for g in grp)"),
    ("twist_sgn", "top", "TWIST_LAW", "mat_mul(g, h), ", "4 - 7)", "4 + 7)"),
    ("twist_dot", "top", "TWIST_LAW", "top_val ", "- dot(bvec, col)", "+ dot(bvec, col)"),
    ("d4_cocyc", "top", "D4_COCYCLE", "return (tot % 4, 1 - d), ", "carry - 1", "carry"),
    ("d4_block5", "top", "D4_BLOCK5", "fval = Fraction(a, ", "4)", "2)"),
    ("cone_den", "top", "CONE_POWER", "Fraction(p, ", "m)), m)", "m + 1)), m)"),
    ("deck_swp", "top", "DECK_SWEEP", "dim = 3 * k - ", "6 + 2 * s", "5 + 2 * s"),
)


def _extract_flag_targets(tree):
    out = {}
    for node in tree.body:
        if isinstance(node, ast.FunctionDef) and node.name == "check_flag":
            for stmt in node.body:
                if (
                    isinstance(stmt, ast.Assign)
                    and len(stmt.targets) == 1
                    and isinstance(stmt.targets[0], ast.Name)
                ):
                    tid = stmt.targets[0].id
                    if tid in ("psi_b_exact", "psi_a_exact"):
                        out[tid] = ast.dump(stmt, include_attributes=False)
                elif (
                    isinstance(stmt, ast.For)
                    and isinstance(stmt.target, ast.Tuple)
                    and len(stmt.target.elts) == 2
                ):
                    t0 = stmt.target.elts[0]
                    if isinstance(t0, ast.Name) and t0.id in ("ib", "ia"):
                        out["loop_" + t0.id] = ast.dump(stmt.iter, include_attributes=False)
    return out


def run_mutants():
    total_expected = 42
    names = [m[0] for m in MUTANTS]
    edit_pairs = {(m[1], m[3] + m[4], m[3] + m[5]) for m in MUTANTS}
    check(len(MUTANTS) == total_expected and len(set(names)) == total_expected, "MUTANT_MANIFEST")
    check(len(edit_pairs) == total_expected, "MUTANT_UNIQUE_SOURCE")
    # Independent pinned target/tag contract outside MUTANTS tuple
    pinned_controls = {
        "cb_beta": ("flag", "COBOUND_BETA", "psi_b_exact"),
        "cb_alpha": ("flag", "COBOUND_ALPHA", "psi_a_exact"),
        "cb_beta_cov": ("flag", "COBOUND_BETA_COVERAGE", "loop_ib"),
        "cb_alpha_cov": ("flag", "COBOUND_ALPHA_COVERAGE", "loop_ia"),
    }
    src = pathlib.Path(__file__).read_bytes().decode("ascii")
    sep = chr(10) + "MUTANTS = ("
    head, tail_src = src.split(sep, 1)
    base_tree = ast.parse(head)
    base_dump = ast.dump(base_tree, include_attributes=False).encode("ascii")
    base_ast_digest = hashlib.sha256(base_dump).hexdigest()
    base_targets = _extract_flag_targets(base_tree)
    check(set(base_targets.keys()) == {"psi_b_exact", "psi_a_exact", "loop_ib", "loop_ia"}, "PINNED_BASE_TARGETS")
    mode_sets = (["-B", "-S"], ["-B", "-S", "-O"])
    drv_src = (
        "import importlib.util, sys\n"
        "sp = importlib.util.spec_from_file_location('cand', sys.argv[1])\n"
        "m = importlib.util.module_from_spec(sp)\n"
        "sp.loader.exec_module(m)\n"
        "m.SECTIONS[sys.argv[2]]()\n"
    )
    killed = 0
    seen_mut_hashes = set()
    seen_ast_hashes = set()
    verified_pinned = set()
    with tempfile.TemporaryDirectory() as td:
        drv = pathlib.Path(td).joinpath("run_sec.py")
        with open(drv, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(drv_src)
        for idx, (name, sec, expected, m_left, m_right, m_new) in enumerate(MUTANTS, 1):
            old = m_left + m_right
            new = m_left + m_new
            check(head.count(old) == 1 and old != new, "ANCHOR_" + name)
            mut_head = head.replace(old, new, 1)
            check(mut_head != head, "MUTANT_NOOP_" + name)
            mut_digest = hashlib.sha256(mut_head.encode("ascii")).hexdigest()
            check(mut_digest not in seen_mut_hashes, "MUTANT_UNIQUE_SOURCE")
            seen_mut_hashes.add(mut_digest)
            mut_tree = ast.parse(mut_head)
            mut_dump = ast.dump(mut_tree, include_attributes=False).encode("ascii")
            mut_ast_digest = hashlib.sha256(mut_dump).hexdigest()
            check(mut_ast_digest != base_ast_digest, "MUTANT_AST_NOOP_" + name)
            check(mut_ast_digest not in seen_ast_hashes, "MUTANT_UNIQUE_AST")
            seen_ast_hashes.add(mut_ast_digest)
            if name in pinned_controls:
                p_sec, p_tag, p_key = pinned_controls[name]
                check(sec == p_sec and expected == p_tag, "PINNED_CONTRACT_" + name)
                mut_targets = _extract_flag_targets(mut_tree)
                check(set(mut_targets.keys()) == set(base_targets.keys()), "PINNED_TARGET_KEYS_" + name)
                changed = [k for k in base_targets if mut_targets[k] != base_targets[k]]
                check(changed == [p_key], "PINNED_TARGET_AST_" + name)
                verified_pinned.add(name)
            mp = pathlib.Path(td).joinpath("mut_" + str(idx) + ".py")
            with open(mp, "w", encoding="utf-8", newline="\n") as fh:
                fh.write(mut_head + sep + tail_src)
            for flags in mode_sets:
                proc = subprocess.run(
                    [sys.executable] + flags + [os.fspath(drv), os.fspath(mp), sec],
                    stdout=subprocess.PIPE,
                    stderr=subprocess.PIPE,
                    timeout=90,
                )
                marker = ("ValueError: CHECK:" + expected).encode("ascii")
                err_lines = proc.stderr.splitlines()
                last_line = err_lines[-1] if err_lines else b""
                check(proc.returncode != 0 and last_line == marker, "SURVIVOR_" + name)
            killed += 1
    check(len(seen_mut_hashes) == len(MUTANTS) == total_expected, "MUTANT_UNIQUE_SOURCE")
    check(len(seen_ast_hashes) == len(MUTANTS) == total_expected, "MUTANT_UNIQUE_AST")
    check(verified_pinned == set(pinned_controls.keys()), "PINNED_COVERAGE")
    return killed


def main():
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    if hasattr(sys.stderr, "reconfigure"):
        sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    check(len(sys.argv) == 1, "CLI_USAGE")
    jordan_n = check_flag()
    pos_n, neg_n = check_spectrum()
    p7 = check_psl(7)
    p8 = check_psl(8)
    cones_n, hyp_n = check_topology()
    check(jordan_n == 87 and pos_n == 4 and neg_n == 1, "SUMMARY_SPEC")
    check(p7 == (168, 6, 36, 0) and p8 == (504, 9, 81, 504), "SUMMARY_PSL")
    check(cones_n == 16 and hyp_n == 1041, "SUMMARY_TOP")
    killed = run_mutants()
    check(killed == 42 and len(MUTANTS) == 42, "SUMMARY_MUTANTS")
    print("GUO_2612_33821_SEIFERT_LINEARITY_VERIFIED")
    print("jordan_patterns=%d pos_hits=%d neg_hits=%d weil_v6=-1" % (jordan_n, pos_n, neg_n))
    print("psl7_order=%d classes=%d eqs=%d fs=%d" % p7)
    print("psl8_order=%d classes=%d eqs=%d fs=%d" % p8)
    print("twisted_blocks=ok d4_pairs=64 cone_powers=%d hyp_orbifolds=%d" % (cones_n, hyp_n))
    print("mutants_killed=%d_of_%d dual_mode=yes" % (killed, len(MUTANTS)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
