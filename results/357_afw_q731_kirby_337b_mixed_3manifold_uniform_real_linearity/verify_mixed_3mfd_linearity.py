"""Exact stdlib verifier for Entry 357: marked-cusp wall, GL4/GL14/GL28, and GL13 mixed 3-manifolds."""

import ast
from fractions import Fraction as R
from itertools import combinations, combinations_with_replacement, product
import math
from pathlib import Path
import subprocess
import sys
import tempfile


class VerifyError(Exception):
    pass


def ck(cond, label):
    if not cond:
        raise VerifyError(label)


def simple(m):
    return {k: v for k, v in m.items() if v}


def add(*ms):
    out = {}
    for m in ms:
        for k, v in m.items():
            out[k] = out.get(k, 0) + v
    return simple(out)


def sc(c, m):
    if not c:
        return {}
    return simple({k: c * v for k, v in m.items()})


def mul(a, b):
    out = {}
    for (i, j), x in a.items():
        for (k, l), y in b.items():
            if j == k:
                out[i, l] = out.get((i, l), 0) + x * y
    return simple(out)


def sub(a, b):
    return add(a, sc(-1, b))


def E(i, j):
    return {(i, j): 1}


def ident(n):
    return {(i, i): 1 for i in range(n)}


def br(a, b):
    return add(mul(a, b), sc(-1, mul(b, a)))


def tr(a):
    return sum(v for (i, j), v in a.items() if i == j)


def ent(m, i, j):
    return m.get((i, j), 0)


def mpow_sparse(a, n, dim):
    out = ident(dim)
    base = a
    while n:
        if n & 1:
            out = mul(out, base)
        base = mul(base, base)
        n = n >> 1
    return out


def dense_from_sparse(m, rows, cols):
    return [[R(ent(m, i, j)) for j in range(cols)] for i in range(rows)]


def dense_rank(rows):
    a = [list(map(R, row)) for row in rows]
    m = len(a)
    n = len(a[0])
    r = 0
    for j in range(n):
        piv = next((i for i in range(r, m) if a[i][j]), None)
        if piv is None:
            continue
        a[r], a[piv] = a[piv], a[r]
        inv = pow(a[r][j], -1)
        a[r] = [x * inv for x in a[r]]
        for i in range(r + 1, m):
            s = a[i][j]
            if s:
                a[i] = [u - s * v for u, v in zip(a[i], a[r])]
        r += 1
    return r


def sparse_rank(m, dim):
    return dense_rank(dense_from_sparse(m, dim, dim))


def mat2(a, b, c, d):
    return simple({(0, 0): a, (0, 1): b, (1, 0): c, (1, 1): d})


def det2(m):
    return ent(m, 0, 0) * ent(m, 1, 1) - ent(m, 1, 0) * ent(m, 0, 1)


def adj2(m):
    return mat2(ent(m, 1, 1), -ent(m, 0, 1), -ent(m, 1, 0), ent(m, 0, 0))


def mpow2(m, n):
    out = ident(2)
    step = m if n >= 0 else adj2(m)
    for _ in range(abs(n)):
        out = mul(out, step)
    return out


def diag_sparse(vals):
    return simple({(i, i): R(v) for i, v in enumerate(vals)})


def block_diag_sparse(blocks):
    out = {}
    off = 0
    for dim, b in blocks:
        for (i, j), v in b.items():
            out[off + i, off + j] = v
        off += dim
    return simple(out)


def lcm_list(vals):
    ans = 1
    for v in vals:
        ans = int(R(ans * v, math.gcd(ans, v)))
    return ans


def sym_pencil(a, b, x, y):
    ix = tuple(product(range(a + 1), range(b + 1)))
    pos = {pair: idx for idx, pair in enumerate(ix)}
    out = {}
    for col, (i, j) in enumerate(ix):
        if i:
            out[pos[i - 1, j], col] = R(i * x)  # M01
        if j:
            out[pos[i, j - 1], col] = R(j * y)
    return len(ix), simple(out)


def real_pencil(n, x, y):
    blk = ((R(x), R(-y)), (R(y), R(x)))
    out = {}
    for i in range(2 * n):
        for j in range(2 * n):
            if (j >> 1) == (i >> 1) + 1:
                out[i, j] = blk[i & 1][j & 1]
    return simple(out)


def check_theorem_p_and_sym2():
    mods = ((3, 0), (2, 1), (1, 2), (0, 3), (1, 0), (0, 1), (0, 0))
    top_deg = max(a + b for a, b in mods)
    totals = []
    for x, y in ((2, -3), (0, 2), (3, 0), (0, 0)):
        tot = 0
        for a, b in mods:
            dim, m = sym_pencil(a, b, x, y)
            top = mpow_sparse(m, top_deg, dim)
            want = R(math.factorial(top_deg) * pow(x, a) * pow(y, b)) if a + b == top_deg else R(0)
            ck(top == sc(want, E(0, dim - 1)), "wall-top-power")
            ck(not mul(top, m), "wall-nilpotent")
            tot += sparse_rank(top, dim)
        totals.append(tot)
    ck(totals == [4, 1, 1, 0], "wall-rank-drop")

    for n in (2, 3):
        a = real_pencil(n, 1, 0)
        b = real_pencil(n, 0, 1)
        c = real_pencil(n, 0, 2)
        ck(sparse_rank(b, 2 * n) == 2 * (n - 1) and mul(a, b) == mul(b, a), "cusp-pencil")
        if n == 3:
            ck(mul(b, b) == sc(-1, mul(a, a)) and mul(c, c) == sc(-4, mul(a, a)), "adj-mismatch")
        else:
            q = simple({(i, j): ent(b, i, 2 + j) for i in range(2) for j in range(2)})
            w = simple({(i, j): ent(c, i, 2 + j) for i in range(2) for j in range(2)})
            ck(mul(q, q) == sc(-1, ident(2)) and mul(w, w) == sc(-4, ident(2)), "std-mismatch")
        s = diag_sparse([1, -1] * n)  # M02
        ck(mul(s, b) == mul(sc(-1, b), s) and mul(s, a) == mul(a, s), "anti-intertwiner")

    alpha, beta = R(3, 2), R(-1, 2)
    for u, v in product((-5, 0, 1, 4), (-3, 0, 1, 2)):
        ck(((alpha + beta) * u, (alpha - beta) * v) == (u, 2 * v), "scalar-decomp")

    i3 = ident(3)
    e12, e23 = E(0, 1), E(1, 2)
    z = add(i3, E(0, 2))
    u1, u2 = add(i3, e12), add(i3, e23)
    comm3 = mul(mul(u1, u2), mul(sub(i3, e12), sub(i3, e23)))
    ck(comm3 == z, "heis-comm")
    ij = tuple(combinations_with_replacement(range(3), 2))

    def sym2_mat(m):
        out = {}
        for r_idx, (p, q) in enumerate(ij):
            for c_idx, (r, s) in enumerate(ij):
                val = ent(m, p, r) * ent(m, q, s)
                if p != q:  # M03
                    val += ent(m, q, r) * ent(m, p, s)
                if val:
                    out[r_idx, c_idx] = val
        return out

    ck(sym2_mat(mul(u1, u2)) == mul(sym2_mat(u1), sym2_mat(u2)), "sym-functor")
    nilp = sub(sym2_mat(z), ident(6))
    ck(tuple(sparse_rank(mpow_sparse(nilp, k, 6), 6) for k in (1, 2, 3)) == (3, 1, 0), "sym-jordan")
    a1, b1 = mat2(2, 1, 1, 1), mat2(3, -2, 5, 4)
    a2, b2 = mat2(3, 2, 1, 1), mat2(-1, 7, 2, -3)
    a12 = mul(a1, a2)
    b12 = add(mul(a1, b2), mul(b1, a2))

    def dual_phi(a, b):
        return tr(mul(sc(pow(det2(a), -1), adj2(a)), b))

    ck(dual_phi(a12, b12) == dual_phi(a1, b1) + dual_phi(a2, b2) and dual_phi(ident(2), ident(2)) == 2,
       "dual-trace")


def lor_nilp(x, y):
    return simple({(0, 1): R(x), (0, 2): R(y), (1, 3): R(x), (2, 3): R(y)})


def lor_uni(x, y):
    n = lor_nilp(x, y)
    return add(ident(4), n, sc(R(1, 2), mul(n, n)))  # M04


def pmul4(a, b):
    out = [{} for _ in range(len(a) + len(b) - 1)]
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] = add(out[i + j], mul(x, y))
    while len(out) > 1 and not out[-1]:
        out.pop()
    return out


def check_lorentz_turns_and_gl14():
    k4 = E(0, 3)
    ck(mul(lor_nilp(2, 3), lor_nilp(2, 3)) == sc(13, k4), "lor-norm")
    ck(mul(lor_uni(1, 2), lor_uni(3, 5)) == lor_uni(4, 7), "lor-add")
    rot = simple({(0, 0): 1, (1, 2): -1, (2, 1): 1, (3, 3): 1})
    ck(mul(rot, lor_uni(3, 5)) == mul(lor_uni(-5, 3), rot), "lor-rotation")
    form = diag_sparse((-1, 1, 1, 1))
    ref = diag_sparse((1, -1, 1, 1))  # M05
    ray = simple({(0, 0): 5, (1, 0): 3, (2, 0): 4})
    other = mul(ref, ray)
    row = mul({(0, i): v for (i, _), v in ray.items()}, form)
    ck(ent(other, 0, 0) == 5 and mul(mul(ref, form), ref) == form, "lor-reflection")
    ck(ent(mul(row, ray), 0, 0) == 0 and ent(mul(row, other), 0, 0) == -18, "lor-null-pair")

    c4 = simple({(0, 3): 1, (1, 1): 1, (2, 2): 1, (3, 0): 1})
    fwd = [c4, mul(k4, c4)]
    rev = [c4, sc(-1, mul(c4, k4))]
    ck(pmul4(fwd, rev) == [ident(4)] and pmul4(rev, fwd) == [ident(4)], "shear-reverse")
    ua = lor_uni(1, 2)
    ub = mul(mul(c4, ua), c4)
    ck(pmul4(pmul4(fwd, [ub]), rev) == [ua], "shear-pinch")
    w = pmul4(pmul4(fwd, [ua]), rev)
    ck(len(w) == 3 and sparse_rank(w[2], 4) == 1, "shear-britton")

    def edge_rec(c, r):
        u = {(0, 0): R(1), (1, 0): R(r)}
        p = {(0, 0): R(-r), (0, 1): R(1)}
        return (c, u, p, mul(adj2(c), u), mul(p, c))

    def edge_term(rec, sign, t):
        c, u, p, _, _ = rec
        rk1 = mul(u, p)
        if sign == 1:
            return mul(add(ident(2), sc(t, rk1)), c)
        return mul(adj2(c), add(ident(2), sc(-t, rk1)))

    def edge_ends(rec, sign):
        _, u, p, v, q = rec
        return (u, q) if sign == 1 else (sc(-1, v), p)  # M06

    rp = edge_rec(mat2(2, 1, 1, 1), 3)
    rq = edge_rec(mat2(1, 2, 1, 3), -2)
    gv = mat2(3, 2, 1, 1)
    for s1, s2, s3 in product((1, -1), repeat=3):
        u1, r1 = edge_ends(rp, s1)
        u2, r2 = edge_ends(rq, s2)
        u3, r3 = edge_ends(rp, s3)
        inner = ent(mul(mul(r1, gv), u2), 0, 0) * ent(mul(mul(r2, gv), u3), 0, 0)
        ck(inner != 0, "turn-nonzero")
        goal = sc(6 * inner, mul(u1, r3))
        vals = [mul(mul(mul(mul(edge_term(rp, s1, t), gv), edge_term(rq, s2, t)), gv),
                    edge_term(rp, s3, t)) for t in range(4)]
        for _ in range(3):
            vals = [sub(y, x) for x, y in zip(vals, vals[1:])]
        ck(vals == [goal], "turn-leading")

    ep, h0 = E(0, 1), mat2(1, 0, 0, -1)
    for g in (mat2(2, 1, 3, 2), mat2(1, 2, 0, 1), mat2(0, 1, -1, 0), mat2(2, 3, 1, 2)):
        ie = mul(mul(g, ep), adj2(g))
        ih = mul(mul(g, h0), adj2(g))
        ck(ent(ie, 1, 0) == -ent(g, 1, 0) * ent(g, 1, 0), "adj-cusp-pair")
        ck(R(1, 2) * (ent(ih, 0, 0) - ent(ih, 1, 1)) - 1 == 2 * ent(g, 0, 1) * ent(g, 1, 0),
           "adj-axis-pair")
    ck(R(1, 2) * (ent(mul(mul(mat2(0, 1, -1, 0), h0), adj2(mat2(0, 1, -1, 0))), 0, 0)
                  - ent(mul(mul(mat2(0, 1, -1, 0), h0), adj2(mat2(0, 1, -1, 0))), 1, 1)) - 1 == -2,
       "adj-swap")

    orders, nums = (101, 1031, 8191), (3, 8, 17)
    h_eul, z_val, first = 4, R(17), R(41)
    roots = tuple(R(b, a) * z_val for a, b in zip(orders, nums))  # M07
    spare = h_eul * z_val - sum(roots) - first

    def tr3(qv):
        return add(ident(3), sc(qv, E(0, 2)))

    for val, a_ord, b_num in zip(roots, orders, nums):
        ck(mpow_sparse(tr3(val), a_ord, 3) == mpow_sparse(tr3(z_val), b_num, 3), "cone-power")
    prod3 = ident(3)
    for val in roots + (first, spare):
        prod3 = mul(prod3, tr3(val))
    ck(prod3 == mpow_sparse(tr3(z_val), h_eul, 3), "spare-balance")

    def cmul(a, b):
        return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])

    def cdiag(vals):
        out = {}
        for idx, (re, im) in enumerate(vals):
            o = 2 * idx
            out[o, o] = re
            out[o, o + 1] = -im
            out[o + 1, o] = im
            out[o + 1, o + 1] = re
        return simple(out)

    def exp_ad(x, y):
        a = real_pencil(3, x, y)
        return add(ident(6), a, sc(R(1, 2), mul(a, a)))

    d_rat = (R(2, 29), R(-5, 29))
    v_int = cdiag((cmul(d_rat, d_rat), d_rat, (1, 0)))
    inter = block_diag_sparse(((6, v_int), (6, ident(6)), (2, ident(2))))
    for p, q in ((1, 0), (0, 1), (2, 5), (1, 3), (7, -3)):
        nz, nc = 3 * p - q, -5 * p + 2 * q
        local = (nz + nc * R(17, 29), nc * R(1, 29))
        ck(local == cmul(d_rat, (p, q)), "mixed-periods")
        lp = pow(R(4), nc)
        blk2 = cdiag(((lp, 0), (1, 0), (pow(lp, -1), 0)))
        hyp = block_diag_sparse(((6, exp_ad(p, q)), (6, blk2), (2, ident(2))))
        seif = block_diag_sparse(((6, exp_ad(*local)), (6, blk2), (2, ident(2))))
        ck(mul(inter, hyp) == mul(seif, inter), "mixed-intertwiner-14d")

    m_mob = mat2(0, 1, 10, -20)  # M08
    ell = mat2(0, -1, 1, 1)
    hyp2 = mat2(2, 0, 0, 1)
    ck(mpow2(ell, 3) == sc(-1, ident(2)), "elliptic-order3")
    for g, exps in ((ell, (1, 2)), (hyp2, range(1, 8)), (adj2(hyp2), range(1, 8))):
        for k in exps:
            rm = mul(mul(m_mob, mpow2(g, k)), adj2(m_mob))
            ck(abs(ent(rm, 0, 0)) + abs(ent(rm, 0, 1)) < abs(ent(rm, 1, 0)) - abs(ent(rm, 1, 1)),
               "pingpong-disk")
    n_mob = mul(mat2(1, 6, 0, 1), m_mob)
    word = mul(mul(mul(m_mob, ell), adj2(m_mob)), mul(mul(n_mob, hyp2), adj2(n_mob)))
    tw = tr(word)
    ck(tw * tw > 4 * det2(word), "pingpong-loxodromic")


def shifts(a, b):
    return range(max(0, b - a), b)  # M09


def toeplitz(ds):
    pos = [sum(ds[:i]) for i in range(len(ds))]
    out = []
    for i, a in enumerate(ds):
        for j, b in enumerate(ds):
            for h in shifts(a, b):
                out.append({(pos[i] + k, pos[j] + k + h): 1 for k in range(min(a, b - h))})
    return out


def cut_jet(ds, s, x, offset):
    starts = [sum(ds[:i]) for i, d in enumerate(ds) if d > s]
    return simple({(i, j): ent(x, p, q + offset)
                   for i, p in enumerate(starts) for j, q in enumerate(starts)})


def check_gap_jets():
    for ds, s in (([4, 1, 3, 4], 2), ([2, 2, 3], 1), ([1, 5, 2, 4], 3)):
        base = toeplitz(ds)
        ck(len(base) == sum(min(a, b) for a in ds for b in ds), "centralizer-dim")
        seq = sorted(set(sum(ds[:i]) + j for i, d in enumerate(ds) for j in range(d - 1)))
        n_mat = {(i, i + 1): 1 for i in seq}
        ck(all(not br(x, n_mat) for x in base), "toeplitz-commutes")
        for x, y in product(base, repeat=2):
            xy = mul(x, y)
            u, v = cut_jet(ds, s, x, 0), cut_jet(ds, s, y, 0)
            ck(cut_jet(ds, s, xy, 0) == mul(u, v), "gap-zero")
            want1 = add(mul(u, cut_jet(ds, s, y, 1)), mul(cut_jet(ds, s, x, 1), v))
            ck(cut_jet(ds, s, xy, 1) == want1, "gap-one")
        ck(tr(cut_jet(ds, s, n_mat, 1)) == sum(d > s for d in ds), "theta-n")
    ds = [3, 2]
    edge = [x for x in toeplitz(ds) if (0, 3) in x or (3, 1) in x]
    ck(any(cut_jet(ds, 2, mul(x, y), 1) and not cut_jet(ds, 2, x, 0)
           for x, y in product(edge, repeat=2)), "nongap-leak")


I6 = ident(6)
A = add(E(0, 3), E(1, 4))  # M10
B = add(E(3, 1), E(4, 2))  # M11
C = E(3, 5)  # M12
D = E(5, 4)  # M13
P = add(E(0, 1), E(1, 2))  # M14
Q = E(3, 4)  # M15
U = E(0, 5)  # M16
V = E(5, 2)  # M17
F = E(0, 4)  # M18
G = E(3, 2)  # M19
T = E(0, 2)  # M20
N6 = add(P, Q)
BASE11 = (A, B, C, D, P, Q, U, V, F, G, T)
WT6 = (4, 2, 0, 3, 1, 2)


def lin(cs, bs):
    return add(*(sc(v, t) for v, t in zip(cs, bs)))


def graded(m, deg):
    return {(i, j): v for (i, j), v in m.items() if WT6[i] - WT6[j] == deg}


def check_graded_basis_and_brackets():
    zero = [x for x in toeplitz([3, 2, 1]) if x == graded(x, 0)]
    groups = (zero, BASE11[:4], BASE11[4:8], BASE11[8:10], BASE11[10:])
    ck(len(zero) == 3 and all(x == graded(x, j) for j, grp in enumerate(groups) for x in grp),
       "basis-degrees")
    ck(all(x in list(BASE11) + zero for x in toeplitz([3, 2, 1])), "complete-graded-basis")
    tab = {
        (0, 1): add(P, sc(-1, Q)), (0, 2): U, (1, 3): sc(-1, V), (2, 3): Q,
        (0, 4): sc(-1, F), (0, 5): F, (1, 4): G, (1, 5): sc(-1, G),
        (2, 7): G, (3, 6): sc(-1, F), (0, 9): T, (1, 8): sc(-1, T), (6, 7): T,
    }
    for i, j in combinations(range(11), 2):
        ck(br(BASE11[i], BASE11[j]) == tab.get((i, j), {}), "full-55-brackets")


def invun6(x):
    p = ans = I6
    for _ in range(4):
        p = sc(-1, mul(p, x))
        ans = add(ans, p)
    ck(mul(add(I6, x), ans) == I6, "unipotent-inverse")
    return ans


def comm6(x, y):
    return mul(mul(mul(add(I6, x), add(I6, y)), invun6(x)), invun6(y))


def solve_handle(p, q, u, v, f, g, w):
    if any((p, q, u, v)):
        x = lin((1, -v, p + q), (A, B, C))  # M21
        y = lin((1, p, u), (D, B, C))  # M22
    else:
        x, y = add(A, B, D), {}  # M23
    start = comm6(x, y)
    target = add(I6, lin((p, q, u, v, f, g, w), BASE11[4:]))
    ck(graded(start, 2) == graded(target, 2), "quadratic-target")
    cols = [br(t, y) for t in BASE11[4:8]] + [br(x, t) for t in BASE11[4:8]]
    vec = [(ent(z, 0, 4), ent(z, 3, 2)) for z in cols]
    for i, j in combinations(range(8), 2):
        a, c = vec[i]
        b, d = vec[j]
        det = a * d - b * c
        if det:
            break
    else:
        raise VerifyError("singular-cubic-correction")
    df = f - ent(start, 0, 4)
    dg = g - ent(start, 3, 2)
    fac = [0] * 8
    fac[i] = R(d * df - b * dg, det)  # M24
    fac[j] = R(a * dg - c * df, det)  # M25
    x = add(x, lin(fac[:4], BASE11[4:8]))
    y = add(y, lin(fac[4:], BASE11[4:8]))
    mid = comm6(x, y)
    ck(graded(mid, 3) == graded(target, 3), "cubic-lift")
    y = add(y, sc(w - ent(mid, 0, 2), G))  # M26
    ck(comm6(x, y) == target and not br(x, N6) and not br(y, N6), "quartic-lift")


def check_89_commutators():
    for p, q, u, v in product((-1, 0, 1), repeat=4):
        solve_handle(p, q, u, v, 2, -3, 7)
    for j in range(7):
        t = [0] * 7
        t[j] = R(-5, 7)
        solve_handle(*t)
    solve_handle(0, 0, 0, 0, 0, 0, 0)


def herm(a, b, t):
    z = lin((a, t, -b, -b), (P, Q, U, V))  # M27
    return add(I6, z, sc(R(1, 2), mul(z, z)))  # M28


def masses_rule(ws):
    w = sorted(ws, reverse=True)
    if len(w) >= 4:  # M29
        return True
    if len(w) == 3:
        return w[0] >= w[1] + w[2]  # M30
    return len(w) == 2 and w[0] == w[1]  # M31


def masses_by_partition(ws):
    for mask in range(1, (1 << len(ws)) - 1):
        a = [v for j, v in enumerate(ws) if mask & (1 << j)]
        b = [v for j, v in enumerate(ws) if not (mask & (1 << j))]
        if (len(a) > 1 or sum(a) >= sum(b)) and (len(b) > 1 or sum(b) >= sum(a)):
            return True
    return False


def check_hermitian_and_masses():
    a, b, t = 3, -5, 7
    edge = herm(a, b, t)
    old = (4, 1, 6, -2, 8, -3)
    h, x, v, l, r, ny = old
    want = [h + a * x - b * ny + R(a * a + b * b, 2) * v, x + a * v, v, l + t * r, r, ny - b * v]
    ck([sum(ent(edge, i, j) * old[j] for j in range(6)) for i in range(6)] == want, "hermitian-action")
    ck(mul(edge, herm(-a, -b, -t)) == I6, "hermitian-inverse")
    conj = dict(I6)
    conj[5, 5] = -1
    ck(mul(conj, mul(edge, conj)) == herm(a, -b, t), "real-conjugator")
    ck(mul(conj, mul(herm(1, 0, 1), conj)) == herm(1, 0, 1), "p1-fixed")

    for n in range(1, 6):
        for ws in product((1, 2, 4), repeat=n):
            ck(masses_rule(ws) == masses_by_partition(ws), "mass-intervals")
    for ws, ss in (([4, 2, 2], [1, -1, -1]), ([5, 2, 2], [1, -2, R(-1, 2)]),
                   ([3, 3], [4, -4]), ([2, 2, 2, 2], [1, 2, -1, -2])):
        ck(not sum(b0 * s0 for b0, s0 in zip(ws, ss)), "first-moment")
        ck(not sum(R(b0, s0) for b0, s0 in zip(ws, ss)), "second-moment")
        edges = []
        for b0, s0 in zip(ws, ss):
            z = lin((-R(b0, s0), -b0 * s0), (U, V))  # M32
            edges.append(add(I6, z, sc(R(1, 2), mul(z, z))))
        for order in (edges, list(reversed(edges))):
            out = I6
            for em in order:
                out = mul(out, em)
            ck(sub(out, I6) == graded(out, 4), "deg-2-3-vanish")
            k = R(-ent(out, 0, 2), ent(order[0], 5, 2))
            rep = mul(add(I6, sc(k, U)), mul(order[0], add(I6, sc(-k, U))))  # M33
            for em in order[1:]:
                rep = mul(rep, em)
            ck(rep == I6, "central-correction")


class Gauss:
    def __init__(self, a=0, b=0):
        if isinstance(a, Gauss):
            self.a, self.b = a.a, a.b
        else:
            self.a, self.b = R(a), R(b)

    def __add__(self, v):
        v = Gauss(v)
        return Gauss(self.a + v.a, self.b + v.b)

    __radd__ = __add__

    def __neg__(self):
        return Gauss(-self.a, -self.b)

    def __sub__(self, v):
        return self + (-Gauss(v))

    def __rsub__(self, v):
        return v + (-self)

    def __mul__(self, v):
        v = Gauss(v)
        return Gauss(self.a * v.a - self.b * v.b, self.b * v.a + self.a * v.b)

    __rmul__ = __mul__

    def inv(self):
        t = self.a * self.a + self.b * self.b
        return Gauss(R(self.a, t), R(-self.b, t))

    def __eq__(self, v):
        v = Gauss(v)
        return (self.a, self.b) == (v.a, v.b)

    def __bool__(self):
        return bool(self.a or self.b)


def pants_mat(lam, x, y):
    il = lam.inv()
    s = (y - il * x) * (lam - il).inv()  # M34
    d = x - s
    return mat2(s, 1, s * d - 1, d)  # M35


def self_pants_mat(lam, s):
    return mat2(s, s, lam * s - R(1, s), lam * s)  # M36


def check_cone_pants_and_self_seam():
    for lam in (Gauss(0, 1), Gauss(2), Gauss(1, 2)):
        for x, y in ((0, 9), (1, 7), (4, 11)):
            a = mat2(lam, 0, 0, lam.inv())
            b = pants_mat(lam, x, y)
            ck(det2(b) == 1 and tr(b) == x and tr(mul(a, b)) == y, "fricke-chart")
            ck(ent(b, 0, 1) and ent(b, 1, 0), "irreducible-witness")
            if x == 0:
                ck(mpow2(b, 2) == sc(-1, ident(2)), "order-2-projective")
            if x == 1:
                ck(mpow2(b, 3) == sc(-1, ident(2)), "order-3-projective")
    for lam in (Gauss(2), Gauss(-2), Gauss(0, 2), Gauss(2, 1)):
        a = mat2(lam, 0, 0, lam.inv())
        p, q = lam.inv(), Gauss(-1)
        lead = mat2(1, 1, lam, lam)
        rev = adj2(lead)
        ck(ent(lead, 0, 0) == p * ent(lead, 1, 0) and ent(lead, 0, 0) * q + ent(lead, 0, 1) == 0,
           "limit-image-kernel")
        ck(ent(rev, 0, 0) == q * ent(rev, 1, 0) and ent(rev, 0, 0) * p + ent(rev, 0, 1) == 0,
           "inverse-image-kernel")
        for n in range(-5, 6):
            z = mpow2(a, n)
            ck(ent(z, 0, 0) * p != q * ent(z, 1, 1), "disjoint-a-orbits")
        for s in (3, 19):
            b = self_pants_mat(lam, s)
            ck(det2(b) == 1 and tr(b) == (1 + lam) * s and tr(mul(a, b)) == tr(b), "self-seam-trace")
            ck(sub(b, sc(s, lead)) == sc(-R(1, s), E(1, 0)), "exact-remainder")
            for n in (-5, -2, -1, 1, 2, 5):
                ck(ent(mpow2(b, n), 0, 1), "noncentral-b-power")
    a = mat2(2, 1, 1, 1)
    for n in range(1, 6):
        ck(tr(mpow2(mul(a, E(0, 1)), n)) == 1, "torsion-rank1")
        ck(tr(mpow2(mul(a, sc(-1, E(0, 1))), n)) == pow(-1, n), "inverse-lift-sign")


def polyprod(p, c, m, u):
    out = {}
    for k, a in p.items():
        for h, b in ((k, c), (tuple(i + j for i, j in zip(k, u)), m)):
            out[h] = add(out.get(h, {}), mul(a, b))
    return out


def check_cyclic_shear_and_12d_detector():
    i2 = ident(2)
    a, b = mat2(2, 1, 1, 1), mat2(1, 2, 1, 3)
    q1, q2 = mat2(1, 0, 1, 1), mat2(0, -1, 1, 0)
    r = E(0, 1)
    first = mul(q1, r)
    second = sc(-1, mul(r, adj2(q2)))  # M37
    for n in (1, 2, 3):
        p = {(0, 0): i2}
        l1, l2 = mul(first, a), mul(second, b)
        for _ in range(n):
            p = polyprod(p, mul(q1, a), l1, (1, 0))
            p = polyprod(p, mul(adj2(q2), b), l2, (0, 1))
        h1 = ent(a, 1, 0)
        h2 = ent(mul(adj2(q2), mul(b, q1)), 1, 0)
        ck(h1 * h2 != 0 and tr(p[n, n]) == pow(-h1 * h2, n), "cyclic-top-term")
        ck(all(k == (n, n) or sum(k) < 2 * n for k in p), "unique-highest")
    fwd, back = E(0, 0), E(1, 1)
    ck(tr(mul(fwd, mul(a, mul(back, b)))) == ent(a, 0, 1) * ent(b, 1, 0) and not mul(fwd, back),
       "self-seam-projectors")

    def aff(x, y):
        return (x[0] * y[0], x[0] * y[1] + x[1])

    def ai(x):
        return (R(1, x[0]), -R(x[1], x[0]))

    qs = ((2, 1), (3, -4), (R(1, 2), 3), (5, -6))
    frames = [(1, 0)]
    for qm in qs[:3]:
        frames.append(aff(qm, frames[-1]))
    ck(aff(qs[-1], frames[-1]) == (15, R(13, 2)), "stable-letter")
    ck(all(aff(ai(frames[k + 1]), aff(qs[k], frames[k])) == (1, 0) for k in range(3)), "tree-trivial")

    one6 = herm(1, 0, 1)
    for j, (p0, q0, r0, s0) in enumerate(((1, 0, 1, 1), (1, 1, 0, 1), (2, 1, 1, 1), (1, 2, 0, 1))):
        aa, bb, tt = j - 2, j + 1, 2 * j + 1
        mu = herm(s0 - aa * q0, -bb * q0, s0 - tt * q0)
        lo = herm(-r0 + aa * p0, bb * p0, -r0 + tt * p0)
        lo0 = herm(aa, bb, tt)
        hgot = mul(mpow_sparse(mu, p0, 6), mpow_sparse(lo, q0, 6))
        dgot = mul(mpow_sparse(mu, r0, 6), mpow_sparse(lo, s0, 6))
        ck(hgot == one6 and dgot == lo0, "marked-torus-basis")
        eta = j + 2
        dm = add(I6, sc(eta - 1, E(5, 5)))
        sd = add(I6, lin((aa, tt, -R(bb, eta), -bb * eta), (P, Q, U, V)),
                 sc(R(aa * aa + bb * bb, 2), T))
        ck(mul(dm, hgot) == mul(one6, dm) and mul(dm, dgot) == mul(sd, dm), "rank2-edge-intertwine")

    i13 = ident(13)
    h13 = add(i13, sc(4, E(1, 0)), sc(4, E(2, 1)), sc(8, E(2, 0)))
    g2 = mat2(2, 1, 1, 1)
    hh, ee, ff = mat2(1, 0, 0, -1), E(0, 1), E(1, 0)
    s13 = add(ident(6), E(12, 12))
    for off in (6, 9):
        for j, bas in enumerate((hh, ee, ff)):
            bm = mul(g2, mul(bas, adj2(g2)))
            for k, (u0, v0) in enumerate(((0, 0), (0, 1), (1, 0))):
                s13 = add(s13, sc(ent(bm, u0, v0), E(off + k, off + j)))
    col = add(E(0, 0), E(6, 0), E(12, 0))
    row = add(sc(3, E(0, 2)), E(0, 6), sc(-1, E(0, 12)))
    top = mul(col, row)
    ck(not mul(top, top), "13d-square-zero")
    ck(ent(mul(row, mul(h13, col)), 0, 0) == 24 and ent(mul(row, mul(s13, col)), 0, 0) == 2,
       "13d-detectors")
    p13 = {(0, 0): i13}
    for _ in range(2):
        p13 = polyprod(p13, h13, mul(top, h13), (1, 0))
        p13 = polyprod(p13, s13, sc(-1, mul(top, s13)), (0, 1))
    ck(tr(p13[2, 2]) == 48 * 48, "13d-parallel-cycle")
    c12 = sub(col, E(12, 0))
    r12 = add(row, E(0, 12))  # M38
    ck(ent(c12, 12, 0) == 0 and ent(r12, 0, 12) == 0, "12d-no-trivial-line")
    ck(ent(mul(r12, c12), 0, 0) == 1, "12d-pointed-baseline")
    ck(ent(mul(r12, mul(h13, c12)), 0, 0) == 25 and ent(mul(r12, mul(s13, c12)), 0, 0) == 3,
       "12d-wuye-detector")


def cyc5_mul(a, b):
    v = [0] * 7
    for i, aa in enumerate(a):
        for j, bb in enumerate(b):
            v[i + j] += aa * bb
    for i in (6, 5, 4):
        for j in range(1, 5):
            v[i - j] -= v[i]
    return tuple(v[:4])


def cyc5_pow(k):
    out = (1, 0, 0, 0)
    for _ in range(k % 5):
        out = cyc5_mul(out, (0, 1, 0, 0))
    return out


def cone_phase(alphas, aa, b, theta, twists):
    e_num = b + sum(R(a, n) for a, n in zip(aa, alphas))  # M39
    roots = [R(-2 * a * theta + k, n) for a, n, k in zip(aa, alphas, twists)]
    det_edge = 2 * b * theta - sum(roots)
    return e_num, det_edge


def check_cone_phase_non_double_and_obstructions():
    ck(cyc5_pow(4) == (-1, -1, -1, -1) and cyc5_mul(cyc5_pow(4), cyc5_pow(1)) == (1, 0, 0, 0),
       "cyclotomic-order")
    for k in (1, 2, -1):
        eig1 = tuple(3 * v for v in cyc5_pow(k))
        eig2 = tuple(R(1, 3) * v for v in cyc5_pow(k))
        ck(cyc5_mul(eig1, eig2) == cyc5_pow(2 * k), "eigenphase-det")
    ck(cyc5_mul(tuple(2 * v for v in cyc5_pow(1)), tuple(R(1, 2) * v for v in cyc5_pow(1))) != cyc5_pow(4),
       "phase-rejected")

    for al, aa in (([], []), ([2], [1]), ([2, 3, 4], [1, -1, 3])):
        for ks in product(*(range(n) for n in al)):
            for n_ord in (3, 4, 13):
                th = R(1, n_ord)
                l_lcm = lcm_list(al)
                ck((2 * th) % 1 != 0, "distinct-root-eigenlines")
                e_num, d_ang = cone_phase(al, aa, 2, th, ks)
                want = 2 * (2 + sum(R(a, j) for a, j in zip(aa, al))) * th - sum(
                    R(k, j) for k, j in zip(ks, al))
                ck(d_ang == want and (l_lcm * (d_ang - 2 * e_num * th)).denominator == 1,
                   "cone-det-congruence")
                ck((l_lcm * (d_ang - 2 * e_num * th + R(1, 2 * l_lcm))).denominator != 1,
                   "phase-obstruction")

    for b in (-7, -1, 1, 8):
        for a0, d0 in product((-1, 1), repeat=2):
            img = (-a0 * b, d0)
            wedge = -b * img[1] - img[0]  # M40
            ck((not wedge) == (a0 == d0) and (wedge or a0 * d0 > 0), "three-invariant-lines")

    for p0 in (0, 2, -1):
        z = add(sc(2, P), sc(p0, Q), sc(2, T))
        ck(sparse_rank(z, 6) == 2 + int(bool(p0)), "homology-loss-rank")

    for x, y, z in product((-2, 0, 3), repeat=3):
        total = [[0, x, y, 0, z], [0, 0, 1, 0, x], [0, 0, 0, 1, y], [0, 0, 0, 0, z], [0] * 5]
        ck(dense_rank(total) >= dense_rank([r[1:4] for r in total[1:4]]) == 2, "cup-middle-rank")

    def ext4(rr, be, al, ga):
        return add(E(0, 0), E(3, 3), sc(ga, E(0, 3)),
                   {(i + 1, j + 1): v for (i, j), v in rr.items()},
                   {(0, i + 1): v for i, v in enumerate(be)},
                   {(i + 1, 3): v for i, v in enumerate(al)})

    m1 = ext4(mat2(2, 1, 1, 1), (1, -2), (3, 4), 5)  # M41
    m2 = ext4(mat2(1, 2, 1, 3), (-1, 3), (2, 5), -6)
    ck(mul(m1, m2) == ext4(mul(mat2(2, 1, 1, 1), mat2(1, 2, 1, 3)), (-2, -1), (12, 11), -9),
       "extension-cup-product")

    def adj_per(z):
        return add(ident(3), simple({(0, 1): -2 * z, (1, 2): z, (0, 2): -z * z}))

    dh, de = sub(adj_per(1), ident(3)), sub(adj_per(3), ident(3))
    ck(mul(dh, mul(de, E(2, 0))) == mul(de, mul(dh, E(2, 0))) and bool(mul(dh, E(2, 0))),
       "peripheral-cocycle")

    for x, y in product(range(2), repeat=2):
        signs = (x, y, (x + y) % 2, 0)  # M42
        ck(sum(signs[:3]) % 2 == 0 and signs[3] == 0, "linked-spin-signs")


def suite():
    check_theorem_p_and_sym2()
    check_lorentz_turns_and_gl14()
    check_gap_jets()
    check_graded_basis_and_brackets()
    check_89_commutators()
    check_hermitian_and_masses()
    check_cone_pants_and_self_seam()
    check_cyclic_shear_and_12d_detector()
    check_cone_phase_non_double_and_obstructions()


MUTATIONS = (
    ("R(i * x)", "R(i * y)", "wall-top-power"),
    ("[1, -1] * n", "[1, 1] * n", "anti-intertwiner"),
    ("if p != q:", "if p == q:", "sym-functor"),
    ("R(1, 2)", "R(1, 3)", "lor-add"),
    ("(1, -1, 1, 1)", "(-1, -1, 1, 1)", "lor-reflection"),
    ("(sc(-1, v), p)", "(v, p)", "turn-leading"),
    ("R(b, a)", "R(b + 1, a)", "cone-power"),
    ("(0, 1, 10, -20)", "(0, 1, 1, -2)", "pingpong-disk"),
    ("b - a", "a - b", "centralizer-dim"),
    ("E(1, 4)", "E(1, 3)", "basis-degrees"),
    ("E(4, 2)", "E(4, 1)", "basis-degrees"),
    ("E(3, 5)", "E(5, 3)", "basis-degrees"),
    ("E(5, 4)", "E(4, 5)", "basis-degrees"),
    ("E(1, 2)", "E(0, 2)", "basis-degrees"),
    ("E(3, 4)", "E(4, 3)", "basis-degrees"),
    ("E(0, 5)", "E(5, 0)", "basis-degrees"),
    ("E(5, 2)", "E(2, 5)", "basis-degrees"),
    ("E(0, 4)", "E(4, 0)", "basis-degrees"),
    ("E(3, 2)", "E(2, 3)", "basis-degrees"),
    ("E(0, 2)", "E(2, 0)", "basis-degrees"),
    ("-v, p + q", "v, p + q", "quadratic-target"),
    ("(1, p, u)", "(1, p, -u)", "quadratic-target"),
    ("add(A, B, D)", "A", "singular-cubic-correction"),
    ("d * df - b * dg", "-d * df - b * dg", "cubic-lift"),
    ("a * dg - c * df", "-a * dg - c * df", "cubic-lift"),
    ("w - ent", "-w - ent", "quartic-lift"),
    ("-b, -b", "b, b", "hermitian-action"),
    ("R(1, 2)", "R(1, 3)", "hermitian-action"),
    (">= 4", ">= 5", "mass-intervals"),
    (">= w[1]", "> w[1]", "mass-intervals"),
    ("== w[1]", "!= w[1]", "mass-intervals"),
    ("-R(b0, s0)", "-R(b0, s0 * s0)", "deg-2-3-vanish"),
    ("sc(-k, U)", "sc(k, U)", "central-correction"),
    ("y - il * x", "y + il * x", "fricke-chart"),
    ("s * d - 1", "s * d + 1", "fricke-chart"),
    ("lam * s - R(1, s)", "lam * s + R(1, s)", "self-seam-trace"),
    ("sc(-1,", "sc(1,", "cyclic-top-term"),
    ("add(row, E(0, 12))", "sub(row, E(0, 12))", "12d-no-trivial-line"),
    ("b + sum", "b - sum", "cone-det-congruence"),
    ("-b * img[1]", "b * img[1]", "three-invariant-lines"),
    ("(3, 4), 5", "(3, 4), 6", "extension-cup-product"),
    ("x + y", "x + 1", "linked-spin-signs"),
)


def validate_source(src):
    raw = src.encode("ascii")
    ck(b"\r" not in raw and raw.endswith(b"\n") and not raw.startswith(b"#!"), "source-ascii-lf")
    ck(max(map(len, raw.splitlines())) <= 115, "source-line-width")
    ban_bc = bytes((98, 105, 116, 95, 99, 111, 117, 110, 116)).decode("ascii")
    ban_wt = bytes((119, 114, 105, 116, 101, 95, 116, 101, 120, 116, 40)).decode("ascii")
    ban_fl = bytes((102, 108, 111, 97, 116)).decode("ascii")
    ck(ban_bc not in src and ban_wt not in src and ban_fl not in src, "banned-methods")
    tree = ast.parse(src, feature_version=(3, 9))
    allowed_const = (int, str, bytes, bool, type(None))
    for node in ast.walk(tree):
        ck(not isinstance(node, (ast.Div, ast.FloorDiv, ast.Pow, ast.Assert)), "banned-ast")
        if isinstance(node, ast.Constant):
            ck(type(node.value) in allowed_const, "const-type")
        if isinstance(node, ast.Name) and node.id == ban_fl:
            raise VerifyError("banned-fp")
    main_fn = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "main")
    ck([ast.get_source_segment(src, n) for n in main_fn.body[:2]] == [
        'sys.stdout.reconfigure(encoding="utf-8", newline="\\n")',
        'sys.stderr.reconfigure(encoding="utf-8", newline="\\n")',
    ], "main-prelude")


def run_mutations(src):
    lines = src.splitlines(True)
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp, "physical_mutant.py")
        for idx, (old, new, label) in enumerate(MUTATIONS, 1):
            tag = "# M%02d" % idx
            hits = [i for i, line in enumerate(lines) if line.rstrip().endswith(tag)]
            ck(len(hits) == 1 and lines[hits[0]].count(old) == 1, "mutation-anchor-" + tag)
            altered = lines.copy()
            altered[hits[0]] = altered[hits[0]].replace(old, new, 1)
            data = "".join(altered).encode("ascii")
            path.write_bytes(data)
            ck(path.read_bytes() == data and data != src.encode("ascii"), "mutant-persist-" + tag)
            flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            proc = subprocess.run([sys.executable, *flags, str(path), "--child"],
                                  capture_output=True, timeout=30)
            want = ("FAIL " + label + "\n").encode("ascii")
            ck(proc.returncode == 71 and proc.stdout == want and not proc.stderr,
               "mutant-kill-%02d: rc=%d out=%r err=%r" % (idx, proc.returncode, proc.stdout, proc.stderr))
    print("PASS physical semantic mutants: %d/%d killed by exact checks" % (len(MUTATIONS), len(MUTATIONS)))


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    arg = sys.argv[1:]
    if arg == ["--child"]:
        try:
            suite()
        except VerifyError as exc:
            print("FAIL " + str(exc))
            return 71
        return 0
    ck(arg in ([], ["--mutate"]), "usage: optional --mutate")
    src = Path(__file__).read_bytes().decode("ascii")
    validate_source(src)
    suite()
    print("PASS theorem_p_wall, sym2_dual_trace, lorentz_gl4, oriented_turns, gl14_pingpong")
    print("PASS gap_jets, nongap_leak, complete_11d_graded_basis, all_55_positive_brackets")
    print("PASS 89_single_handle_commutators: ternary_cube, fractional_axes, zero_target")
    print("PASS hermitian_action, 363_g0_mass_profiles, equality_and_central_corrections")
    print("PASS cone_pants, self_seam_projectors, real_complex_orbit_witnesses")
    print("PASS cyclic_shear_48sq, tree_stable_letter, 13d_shear, 12d_wuye_pointed_detector")
    print("PASS cone_phase_congruence, three_invariant_lines, middle_rank_cup, linked_spin_signs")
    if arg == ["--mutate"]:
        run_mutations(src)
    return 0


if __name__ == "__main__":
    sys.exit(main())
