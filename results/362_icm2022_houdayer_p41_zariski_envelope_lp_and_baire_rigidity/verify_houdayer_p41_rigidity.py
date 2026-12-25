"""Exact finite-algebraic verifier for Houdayer ICM 2022 Problem 4.1 rigidity.

Standalone Python 3.9+ standard-library certificate (offline, zero third-party
dependencies, pure integer / Gaussian-integer / exact Fraction arithmetic).
Verifies finite algebraic and combinatorial identities supporting the proofs
of Theorems 1-5 and the finite-index collapse obstruction; does not substitute
for the infinite-dimensional analytic proofs in proof.md.

Run without arguments for baseline checks, or with --mutate to execute 44
physical temporary-file source-level semantic mutants in isolated subprocesses
under the same interpreter optimization flags (-B -S and -B -S -O).
"""

import hashlib
import itertools as it
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from pathlib import Path


class CheckFailed(Exception):
    pass


def ck(ok, why):
    if not ok:
        raise CheckFailed(why)


def qdiv(a, b):
    fa = Q(a)
    fb = Q(b)
    ck(fb != 0, "zero divisor")
    return Q(fa.numerator * fb.denominator, fa.denominator * fb.numerator)


def mat(rows):
    return tuple(map(tuple, rows))


def mm(a, b):
    return mat([[sum(x * y for x, y in zip(row, col)) for col in zip(*b)]
                for row in a])


def eye(n):
    return mat([[int(i == j) for j in range(n)] for i in range(n)])


def plus(a, b):
    return mat([[x + y for x, y in zip(r, s)] for r, s in zip(a, b)])


def scale(a, k):
    return mat([[k * x for x in row] for row in a])


def power(a, n):
    v = eye(len(a))
    for _ in range(n):
        v = mm(a, v)
    return v


def det3(a):
    (x0, x1, x2), (y0, y1, y2), (z0, z1, z2) = a
    return (x0 * (y1 * z2 - y2 * z1)
            - x1 * (y0 * z2 - y2 * z0)
            + x2 * (y0 * z1 - y1 * z0))


def elem3(i, j, t):
    return mat([[int(r == c) + t * int((r, c) == (i, j)) for c in range(3)]
                for r in range(3)])


# SL_2(F_3) acting on four projective lines with nontrivial +-1 fiber signs.
LINES = ((1, 0), (1, 1), (1, 2), (0, 1))
G24 = tuple((a, b, c, d) for a, b, c, d in it.product(range(3), repeat=4)
            if (a * d - b * c) % 3 == 1)
ONE = (1, 0, 0, 1)
NEG = (2, 0, 0, 2)


def mul24(g, h):
    a, b, c, d = g
    x, y, z, w = h
    return tuple(n % 3 for n in (a * x + b * z, a * y + b * w,
                                 c * x + d * z, c * y + d * w))


def inv24(g):
    a, b, c, d = g
    return (d, (-b) % 3, (-c) % 3, a)


def act24(g, i):
    x, y = LINES[i]
    a, b, c, d = g
    u, v = (a * x + b * y) % 3, (c * x + d * y) % 3
    sign = 1 if (u or v) == 1 else -1
    return LINES.index(((sign * u) % 3, (sign * v) % 3)), sign


def convolve24(u, v):
    d = {}
    for g, x in u.items():
        for h, y in v.items():
            k = mul24(g, h)
            d[k] = d.get(k, Q(0)) + x * y
    return d


def fano_act(a, x):
    val = 0
    for j in range(3):
        if x & (1 << j):
            val ^= a[j]
    return val


def fano_comp(a, b):
    return tuple(fano_act(a, x) for x in b)


def cov_projective_fibers():
    ck(len(G24) == 24, "sl2_f3 order")
    labels = (2, 3, 5, 11)
    for i in range(4):
        ck(act24(ONE, i) == (i, 1) and act24(NEG, i) == (i, -1),
           "central fiber sign")
    cocycle = 0
    for g in G24:
        ck(mul24(inv24(g), g) == ONE == mul24(g, inv24(g)), "sl2_f3 inverse")
        for i in range(4):
            ck(len({act24(h, i)[0] for h in G24}) == 4, "sl2_f3 transitive")
            k, t = act24(inv24(g), i)
            l, q = act24(g, k)
            ck(l == i and q * t * labels[k] == labels[k], "sl2_f3 covariance")
            for h in G24:
                k, t = act24(h, i)
                l, q = act24(g, k)
                ck(act24(mul24(g, h), i) == (l, t * q), "fiber cocycle")
                cocycle += 1
    ck(cocycle == 2304, "cocycle count")

    # GL_3(F_2) = SL_3(F_2) on the 7 Fano projective points and coset fibers.
    grp = [a for a in it.permutations(range(1, 8), 3) if a[0] ^ a[1] != a[2]]
    qset = set(grp)
    ck(len(qset) == 168, "gl3_f2 order")
    ck(all(fano_comp(a, b) in qset for a in qset for b in qset),
       "gl3_f2 closure")
    stab1 = {a for a in qset if fano_act(a, 1) == 1}
    ck(len(stab1) == 24, "fano stabilizer")
    fixed = {}
    inc = 0
    for a in grp:
        fp = sum(fano_act(a, j) == j for j in range(1, 8))
        fixed[fp] = fixed.get(fp, 0) + 1
        for j in range(1, 8):
            for x in range(1, 8):
                ck(int(fano_act(a, x) == fano_act(a, j)) == int(x == j),
                   "fano covariance")
                inc += 1
    ck(fixed == {0: 48, 1: 98, 3: 21, 7: 1}, "fano fixed profile")
    ck(inc == 8232, "fano incidences")
    for j in range(1, 8):
        fiber = {a for a in qset if fano_act(a, 1) == j}
        rep = min(fiber)
        ck({fano_comp(rep, t) for t in stab1} == fiber, "fano coset fiber")
    return "projective=SL2(F3):24,GL3(F2):168; cocycle=2304; fano-inc=8232"


def apply_conj_T(law, vec):
    out = {}
    for g, mass in law.items():
        ig = inv24(g)
        for x, val in vec.items():
            y = mul24(mul24(ig, x), g)
            out[y] = out.get(y, Q(0)) + mass * val
    return {k: v for k, v in out.items() if v != 0}


def first_hit_and_reflected_reset():
    p = ((0, 1, 0), (0, 0, 1), (1, 0, 0))
    r = ((0, 1, 0), (1, 0, 0), (0, 0, 1))
    ck(mm(p, r) != mm(r, p), "perm noncommutativity")
    for t in (Q(1, 3), Q(3, 7)):
        tm = plus(scale(p, 1 - t), scale(r, t))
        for n in range(1, 7):
            out = scale(power(p, n), (1 - t) ** n)
            for j in range(n):
                word = mm(mm(power(tm, n - 1 - j), r), power(p, j))
                out = plus(out, scale(word, t * (1 - t) ** j))
            ck(out == power(tm, n), "first-hit identity")
            leaves = scale(eye(3), Q(0))
            for seq in it.product((0, 1), repeat=n):
                w = eye(3)
                for bit in seq:
                    w = mm((p, r)[bit], w)
                wt = (t ** sum(seq)) * ((1 - t) ** (n - sum(seq)))
                leaves = plus(leaves, scale(w, wt))
            ck(out == leaves, "binary word expansion")

    # Non-commuting rational Markov matrices: right (input) and left (output)
    # renewal decompositions up to horizon 8.
    pm = mat([[Q(0), Q(0), Q(1)], [Q(1), Q(0), Q(0)], [Q(0), Q(1), Q(0)]])
    rm = mat([[Q(1, 2), Q(1, 3), Q(1, 6)],
              [Q(1, 3), Q(1, 3), Q(1, 3)],
              [Q(1, 6), Q(1, 3), Q(1, 2)]])
    d = Q(2, 7)
    tm2 = plus(scale(pm, 1 - d), scale(rm, d))
    ck(mm(pm, rm) != mm(rm, pm), "markov noncommutativity")
    for n in range(1, 9):
        rhs = scale(power(pm, n), (1 - d) ** n)
        lhs = scale(power(pm, n), (1 - d) ** n)
        for j in range(n):
            p_r = mm(power(tm2, n - 1 - j), mm(rm, power(pm, j)))
            p_l = mm(power(pm, j), mm(rm, power(tm2, n - 1 - j)))
            coeff = d * ((1 - d) ** j)
            rhs = plus(rhs, scale(p_r, coeff))
            lhs = plus(lhs, scale(p_l, coeff))
        ck(rhs == power(tm2, n), "right renewal")
        ck(lhs == power(tm2, n), "left renewal")
    ck((1 - d) ** 8 == Q(390625, 5764801), "horizon-8 tail")

    # Reflected reset ordering: T_{check_rho} o T_rho = T_{rho * check_rho}.
    a, b = (1, 1, 0, 1), (0, 1, 2, 0)
    rho = {a: Q(2, 3), b: Q(1, 3)}
    ref = {inv24(g): v for g, v in rho.items()}
    left = convolve24(rho, ref)
    right = convolve24(ref, rho)
    ck(left != right, "reflection order distinct")
    ck(all(left.get(inv24(g), Q(0)) == v for g, v in left.items()),
       "reflected reset symmetric")
    probe = {a: Q(1), b: Q(2), (1, 0, 1, 1): Q(5)}
    comp_val = apply_conj_T(ref, apply_conj_T(rho, probe))
    ck(comp_val == apply_conj_T(left, probe), "operator order rho*check_rho")
    ck(comp_val != apply_conj_T(right, probe), "wrong order check_rho*rho")

    # Exact symmetric uniform-concentration identity on projective lines:
    # ((rho * check_rho) * delta_y)(U) = sum_h check_rho(h) (rho * delta_{hy})(U).
    for mask in range(1, 15):
        u_set = {i for i in range(4) if mask & (1 << i)}
        rho_mass = [sum(m for g, m in rho.items() if act24(g, y)[0] in u_set)
                    for y in range(4)]
        floor_val = min(rho_mass)
        for y in range(4):
            direct = sum(m for g, m in left.items() if act24(g, y)[0] in u_set)
            avg_ref = sum(m * rho_mass[act24(h, y)[0]] for h, m in ref.items())
            ck(direct == avg_ref and direct >= floor_val,
               "symmetric concentration preservation")
    return "first-hit=12; renewal-horizons=8; reflected-reset=ordered,sym-conc"


def ga(x, y):
    return x[0] + y[0], x[1] + y[1]


def gm(x, y):
    return x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0]


def gbar(z):
    return z[0], -z[1]


def gs(t, z):
    return t * z[0], t * z[1]


def gnorm(z):
    return z[0] ** 2 + z[1] ** 2


def gdot(v, w):
    z = (Q(0), Q(0))
    for x, y in zip(v, w):
        z = ga(z, gm(x, gbar(y)))
    return z


def permute24(g, v):
    out = [None] * len(v)
    for i, x in enumerate(v):
        j, s = act24(g, i)
        out[j] = gs(s, x)
    return tuple(out)


def conj_law():
    a = (1, 1, 0, 1)
    b = (1, 0, 1, 1)
    law = {a: Q(1, 4), b: Q(3, 4)}
    d = {ONE: Q(1)}
    weights = {}
    for _ in range(4):
        for w, mass in d.items():
            u = mul24(mul24(inv24(w), a), w)
            weights[u] = weights.get(u, Q(0)) + mass * Q(1, 4)
        d = convolve24(d, law)
    exp = {}
    for j in range(4):
        for word in it.product((a, b), repeat=j):
            cur = a
            pr = Q(1, 4)
            for h in word:
                cur = mul24(inv24(h), mul24(cur, h))
                pr *= law[h]
            exp[cur] = exp.get(cur, Q(0)) + pr
    ck(weights == exp and sum(weights.values()) == 1 and len(weights) > 1,
       "conjugate law")
    ck(any(weights.get(inv24(h), Q(0)) != p for h, p in weights.items()),
       "asymmetric law")
    return weights


def tensor_entry(v, idx):
    z = (Q(1), Q(0))
    for i, j in enumerate(idx):
        a = v[j]
        z = gm(z, a if i % 2 == 0 else gbar(a))
    return z


def conjugate_tensor_spectral():
    beta = conj_law()
    v = ((1, 1), (0, 1), (-1, 2), (2, 0))
    w = ((2, -1), (1, 0), (1, 1), (0, -1))
    ck(gdot(v, w) == (2, 9), "complex pairing")
    nprod = gdot(v, v)[0] * gdot(w, w)[0]
    ck(nprod == 108, "norm product")
    cs = {h: gdot(permute24(h, v), w) for h in beta}
    avg = (Q(0), Q(0))
    for h, m in beta.items():
        avg = ga(avg, gs(m, cs[h]))
    for k in (1, 2):
        total = Q(0)
        inds = tuple(it.product(range(4), repeat=2 * k))
        vc = [tensor_entry(v, z) for z in inds]
        wc = {z: tensor_entry(w, z) for z in inds}
        for h, m in beta.items():
            inner = (Q(0), Q(0))
            for idx, val in zip(inds, vc):
                pairs = [act24(h, i) for i in idx]
                js = tuple(j for j, _ in pairs)
                sg = 1
                for _, s in pairs:
                    sg *= s
                inner = ga(inner, gm(gs(sg, val), gbar(wc[js])))
            ck(inner == (gnorm(cs[h]) ** k, 0), "mixed tensor coefficient")
            total += m * inner[0]
        ck(gnorm(avg) ** k < total <= nprod ** k, "complex Jensen")

    reg = tuple(tuple(beta.get(mul24(y, inv24(x)), Q(0)) for x in G24)
                for y in G24)
    ck(all(sum(row) == 1 for row in reg)
       and all(sum(col) == 1 for col in zip(*reg)), "regular doubly stochastic")
    ck(reg != tuple(zip(*reg)), "regular nonselfadjoint")
    for h in beta:
        for x in G24:
            for i, j in it.product(range(4), repeat=2):
                u, s = act24(h, i)
                v0, t = act24(h, j)
                a1, p = act24(inv24(x), u)
                b1, q = act24(inv24(x), v0)
                z = inv24(mul24(inv24(h), x))
                c1, r = act24(z, i)
                d1, vv = act24(z, j)
                ck((a1, b1, s * t * p * q) == (c1, d1, r * vv),
                   "tensor intertwiner")

    # Rational higher-order tensor coefficient factorization (orders 1..8).
    vals = (Q(-3, 5), Q(4, 5), Q(1, 5))
    prob = (Q(1, 2), Q(1, 3), Q(1, 6))
    ravg = sum(x * p for x, p in zip(vals, prob))
    ck(ravg == Q(0), "signed mean")
    for k in range(1, 5):
        mom = sum(p * (x ** (2 * k)) for x, p in zip(vals, prob))
        ck(mom > abs(ravg) ** (2 * k), "even moment gap")
    u2 = (Q(3, 5), Q(4, 5))
    v2 = (Q(5, 13), Q(12, 13))
    rot = ((0, -1), (1, 0))
    gu = tuple(sum(a * b for a, b in zip(row, u2)) for row in rot)
    ck(gu == (Q(-4, 5), Q(3, 5)), "rational rotation")
    cur, ref = (Q(1),), (Q(1),)
    for j in range(1, 9):
        cur = tuple(a * b for a in cur for b in gu)
        ref = tuple(a * b for a in ref for b in v2)
        ck(sum(a * b for a, b in zip(cur, ref)) == Q(16, 65) ** j,
           "rational tensor order")
    return ("conjugate-support=%d; complex-Jensen=k1,k2; tensor-orders=8"
            % len(beta))


def adjug3(a):
    def minor(i, j):
        u, v = [r for r in range(3) if r != i]
        k, l = [c for c in range(3) if c != j]
        return a[u][k] * a[v][l] - a[u][l] * a[v][k]
    return mat([[((-1) ** (i + j)) * minor(j, i) for j in range(3)]
                for i in range(3)])


def wedge9(mats):
    rows = [sum((list(r) for r in m), []) for m in mats]
    return tuple(det3([[r[i] for i in c] for r in rows])
                 for c in it.combinations(range(9), 3))


def pluecker_sl3_flags_and_block():
    ups = ((0, 1), (0, 2), (1, 2))
    pos = ups + ((1, 0), (2, 0), (2, 1))
    basis = [mat([[int((r, c) == ij) for c in range(3)] for r in range(3)])
             for ij in ups]
    tor = ((2, 0, 0), (0, 1, 0), (0, 0, Q(1, 2)))
    mats = [tor]
    for p in it.permutations(range(3)):
        s = mat([[int(p[c] == r) for c in range(3)] for r in range(3)])
        if det3(s) == -1:
            s = (tuple(-v for v in s[0]),) + s[1:]
        for i, j in pos:
            mats.append(mm(s, elem3(i, j, 2)))
    good = 0
    for g in mats:
        ck(det3(g) == 1 and mm(g, adjug3(g)) == eye(3), "sl3 matrix inverse")
        cols = []
        for z in basis:
            v = mm(mm(g, z), adjug3(g))
            ck(sum(v[i][i] for i in range(3)) == 0, "sl3 trace zero")
            cols.append([v[i][j] for i, j in pos] + [v[0][0], -v[2][2]])
        coords = {idx: det3([[col[i] for col in cols] for i in idx])
                  for idx in it.combinations(range(8), 3)}
        ck(len(coords) == 56, "wedge3 dim")
        supp = {key for key, val in coords.items() if val}
        fixed = supp == {(0, 1, 2)}
        upper = all(g[i][j] == 0 for i, j in ((1, 0), (2, 0), (2, 1)))
        ck(fixed == upper, "Pluecker flag stabilizer")
        if g == elem3(1, 0, 2):
            ck(coords[(1, 2, 6)] == -2, "Cartan Pluecker coord")
        if g == tor:
            ck(coords[(0, 1, 2)] == 16, "Pluecker torus scalar")
        good += int(fixed)
    ck(good == 4, "flag stabilizer count")

    # Upper-left sl_2 block embedded in M_3 (84 Pluecker minors).
    e_b = mat([[0, 1, 0], [0, 0, 0], [0, 0, 0]])
    f_b = mat([[0, 0, 0], [1, 0, 0], [0, 0, 0]])
    h_b = mat([[1, 0, 0], [0, -1, 0], [0, 0, 0]])
    b_sl2 = (e_b, f_b, h_b)
    w0 = wedge9(b_sl2)
    ck((len(w0), w0.count(1), w0.count(-1)) == (84, 1, 1), "sl2 wedge support")
    a_blk = elem3(0, 1, 2)
    a_inv = elem3(0, 1, -2)
    ck(mm(a_blk, a_inv) == eye(3), "block shear inverse")
    w_stab = wedge9([mm(mm(a_blk, t), a_inv) for t in b_sl2])
    ck(w_stab == w0, "sl2 block stabilized")
    b_out = elem3(2, 0, 2)
    b_inv = elem3(2, 0, -2)
    w_mov = wedge9([mm(mm(b_out, t), b_inv) for t in b_sl2])
    ck(w_mov not in (w0, tuple(-x for x in w0)), "sl2 block moved")
    moved_sq = sum(x * x for x in w_mov)
    ck(moved_sq == 30, "sl2 moved squared norm")
    return "sl3=wedge3/56,block/84; samples=%d; flags=%d" % (len(mats), good)


def tree_step(w, k):
    return w[:-1] if w and w[-1] == -k else w + (k,)


def tree_height(w):
    n = 0
    for k in w:
        if k != 1:
            break
        n += 1
    return 2 * n - len(w)


def free_trees_and_nonselfadjoint_norm():
    alphabet = (1, -1, 2, -2)
    shell = {()}
    count = 0
    for r in range(6):
        ck(len(shell) == (1 if r == 0 else 4 * (3 ** (r - 1))), "4-tree shell")
        for v in shell:
            neigh = [tree_step(v, k) for k in alphabet]
            delta = sorted(tree_height(w) - tree_height(v) for w in neigh)
            ck(delta == [-1, -1, -1, 1], "4-tree orientation")
            count += 1
        shell = {tree_step(v, k) for v in shell for k in alphabet
                 if len(tree_step(v, k)) == r + 1}
    # Schur ratios in units of sqrt(3): (1 + 3*(1/3)) / 4.
    factor = (Q(1) + 3 * Q(1, 3)) * Q(1, 4)
    ck(3 * (factor ** 2) == Q(3, 4) and 3 * (factor ** 2) < 1, "Schur 4-tree")
    for rad in range(1, 13):
        norm = Q(1) + sum(Q(4 * (3 ** (i - 1)), 3 ** i)
                          for i in range(1, rad + 1))
        num = sum(Q(2 * 4 * (3 ** (i - 1)), 4 * (3 ** i))
                  for i in range(1, rad + 1))
        ray = qdiv(num, norm)
        ck(qdiv(ray, factor) == Q(4 * rad, 3 + 4 * rad), "4-tree Rayleigh")
    sa = mat([[1, 2], [0, 1]])
    sb = mat([[1, 0], [2, 1]])
    ck(mm(sa, sb) == mat([[5, 2], [2, 1]])
       and mm(sb, sa) == mat([[1, 2], [2, 5]]), "sanov free generators")

    # Nonsymmetric uniform average of three free conjugates b^-i a b^i (i=0..2).
    gen = [(-2,) * i + (1,) + (2,) * i for i in range(3)]
    rev = [tuple(-x for x in reversed(w)) for w in gen]
    seen = {(0, ())}
    dshell = seen.copy()
    for r in range(8):
        ck(len(dshell) == (1 if r == 0 else 3 * (2 ** (r - 1))),
           "dilation tree shells")
        nxt_set = set()
        for side, w in dshell:
            for step in (gen if side == 0 else rev):
                u = w
                for sym in step:
                    u = tree_step(u, sym)
                nxt_set.add((1 - side, u))
        dshell = nxt_set - seen
        seen.update(dshell)
    dfac = (Q(1) + 2 * Q(1, 2)) * Q(1, 3)
    ck(2 * (dfac ** 2) == Q(8, 9) and 2 * (dfac ** 2) < 1,
       "directed Schur gap")
    for r in (1, 3, 7):
        dnorm = Q(1) + Q(3 * r, 2)
        dray = qdiv(Q(r, 1), dnorm)
        ck(qdiv(dray, dfac) == Q(3 * r, 2 + 3 * r), "directed Rayleigh")
    return "free-tree=F2:%d,norm^2=3/4; nonsym-conj=3,norm^2=8/9" % count


def positive_semigroup_zariski():
    gen = tuple(elem3(i, j, 1) for i, j in it.permutations(range(3), 2))
    ck(len(set(gen)) == 6 and elem3(0, 1, -1)[0][1] < 0, "directed generators")
    level = [eye(3)]
    total = 0
    for _ in range(4):
        for g in level:
            ck(det3(g) == 1 and min(map(min, g)) >= 0, "positive word")
        total += len(level)
        level = [mm(g, h) for g in level for h in gen]
    ck(total == 259 and mm(gen[0], elem3(0, 1, -1)) == eye(3),
       "inverse outside cone")
    seen = {eye(3)}
    todo = [eye(3)]
    while todo:
        cur = todo.pop()
        for h in gen:
            g = mat([[v % 2 for v in row] for row in mm(cur, h)])
            if g not in seen:
                seen.add(g)
                todo.append(g)
    ck(len(seen) == 168, "mod2 positive quotient")
    coeffs = (5, -10, 10, -5, 1)
    for i, j in it.permutations(range(3), 2):
        for deg in range(5):
            lhs = sum(coeffs[t] * (power(elem3(i, j, 1), t)[i][j] ** deg)
                      for t in range(5))
            ck(lhs == (-1) ** deg, "root group interpolation")
    return "positive-words=%d; mod2=168; interp-deg=4" % total


def finite_index_collapse():
    # Finite-index subgroup H0 = Q_8 (order 8, index 3) in G = SL_2(F_3).
    h0 = tuple(g for g in G24 if mul24(mul24(g, g), mul24(g, g)) == ONE)
    h0_set = set(h0)
    ck(len(h0) == 8, "q8 order")
    ck(all(mul24(a, b) in h0_set and inv24(a) in h0_set
           for a in h0 for b in h0), "q8 subgroup")
    cosets = []
    reps = []
    covered = set()
    for g in G24:
        if g not in covered:
            c = frozenset(mul24(g, h) for h in h0)
            cosets.append(c)
            reps.append(g)
            covered.update(c)
    ck(len(cosets) == 3 and len(covered) == 24, "index-3 cosets")
    coset_of = {g: idx for idx, c in enumerate(cosets) for g in c}

    # Explicit Mackey isomorphism Phi: Ind_{H0}^G(pi|_{H0}) -> l^2(G/H0) x C^4
    # defined by (Phi F)(g H0) = pi(g) F(g) on F(gh) = pi(h^-1) F(g).
    seeds = (((1, 0), (0, 1), (2, -1), (1, 1)),
             ((0, 2), (-1, 1), (1, 0), (2, 1)),
             ((2, 1), (1, -2), (0, 1), (-1, 0)))
    f_gen = {}
    for rep, u in zip(reps, seeds):
        for h in h0:
            f_gen[mul24(rep, h)] = permute24(inv24(h), u)
    ck(len(f_gen) == 24, "induced domain")
    for g in G24:
        for h in h0:
            ck(f_gen[mul24(g, h)] == permute24(inv24(h), f_gen[g]),
               "mackey condition")
    phi_gen = {}
    for g in G24:
        val = permute24(g, f_gen[g])
        cid = coset_of[g]
        if cid in phi_gen:
            ck(phi_gen[cid] == val, "phi coset invariance")
        else:
            phi_gen[cid] = val
    for x in G24:
        ix = inv24(x)
        for g in G24:
            lhs = permute24(g, f_gen[mul24(ix, g)])
            rhs = permute24(x, phi_gen[coset_of[mul24(ix, g)]])
            ck(lhs == rhs, "mackey intertwiner")

    # Constant-on-cosets subspace F_v(g) = pi(g^-1) v embeds pi into Ind(pi|H0).
    v = ((1, 1), (0, 1), (-1, 2), (2, 0))
    w = ((2, -1), (1, 0), (1, 1), (0, -1))
    fv = {g: permute24(inv24(g), v) for g in G24}
    fw = {g: permute24(inv24(g), w) for g in G24}
    for g in G24:
        for h in h0:
            ck(fv[mul24(g, h)] == permute24(inv24(h), fv[g]), "const mackey")
        ck(permute24(g, fv[g]) == v, "const phi image")
    for x in G24:
        ix = inv24(x)
        pv = permute24(x, v)
        for g in G24:
            ck(fv[mul24(ix, g)] == permute24(inv24(g), pv),
               "subrepresentation invariance")
        ind_ip = (Q(0), Q(0))
        for rep in reps:
            ind_ip = ga(ind_ip, gdot(fv[mul24(ix, rep)], fw[rep]))
        ck(ind_ip == gs(3, gdot(pv, w)), "exact coefficient containment")
    return "finite-index-collapse=Q8<SL2(F3):index3; containment=exact"


CASES = (
    ("cov", cov_projective_fibers),
    ("first", first_hit_and_reflected_reset),
    ("tensor", conjugate_tensor_spectral),
    ("pluck", pluecker_sl3_flags_and_block),
    ("trees", free_trees_and_nonselfadjoint_norm),
    ("semi", positive_semigroup_zariski),
    ("collapse", finite_index_collapse),
)


# MUTATION TABLE
# Each entry modifies one uniquely located executable expression above this
# marker, writes a distinct physical .py file in a temporary directory, and
# runs it in an isolated subprocess under the exact same interpreter flags.
MUTANTS = (
    # cov (7)
    ("cov", "if (a * d - b * c) % 3 == 1", "if (a * d - b * c) % 3 == 2"),
    ("cov", "return (d, (-b) % 3, (-c) % 3, a)",
     "return (d, b, (-c) % 3, a)"),
    ("cov", "a * x + b * z, a * y + b * w",
     "a * x + b * z, a * y - b * w"),
    ("cov", "((sign * u) % 3, (sign * v) % 3)), sign",
     "((sign * u) % 3, (sign * v) % 3)), -sign"),
    ("cov", "val ^= a[j]", "val |= a[j]"),
    ("cov", "if a[0] ^ a[1] != a[2]", "if a[0] ^ a[1] == a[2]"),
    ("cov", "{fano_comp(rep, t) for t in stab1}",
     "{fano_comp(t, rep) for t in stab1}"),
    # first (7)
    ("first", "t * (1 - t) ** j", "t * (1 - t) ** (j + 1)"),
    ("first", "power(tm, n - 1 - j), r", "power(tm, n - j), r"),
    ("first", "r), power(p, j)", "r), power(p, j + 1)"),
    ("first", "(1 - t) ** n)", "(1 - t) ** (n + 1))"),
    ("first", "mm(rm, power(tm2, n - 1 - j))",
     "mm(power(tm2, n - 1 - j), rm)"),
    ("first", "k = mul24(g, h)", "k = mul24(g, inv24(h))"),
    ("first", "apply_conj_T(ref, apply_conj_T(rho, probe))",
     "apply_conj_T(rho, apply_conj_T(ref, probe))"),
    # tensor (8)
    ("tensor", "mass * Q(1, 4)", "mass * Q(1, 5)"),
    ("tensor", "u = mul24(mul24(inv24(w), a), w)",
     "u = mul24(mul24(w, a), inv24(w))"),
    ("tensor", "return z[0], -z[1]", "return z[0], z[1]"),
    ("tensor", "x[0] * y[0] - x[1] * y[1]", "x[0] * y[0] + x[1] * y[1]"),
    ("tensor", "x[0] * y[1] + x[1] * y[0]", "x[0] * y[1] - x[1] * y[0]"),
    ("tensor", "else gbar(a))", "else a)"),
    ("tensor", "z = inv24(mul24(inv24(h), x))", "z = inv24(mul24(h, x))"),
    ("tensor", "tuple(a * b for a in cur for b in gu)",
     "tuple(a + b for a in cur for b in gu)"),
    # pluck (7)
    ("pluck", "minor(j, i) for j", "minor(i, j) for j"),
    ("pluck", "- x1 * (y0 * z2 - y2 * z0)", "+ x1 * (y0 * z2 - y2 * z0)"),
    ("pluck", "if val}", "if val == 1}"),
    ("pluck", "mm(mm(g, z), adjug3(g))", "mm(mm(g, z), g)"),
    ("pluck", "[v[0][0], -v[2][2]]", "[0, 0]"),
    ("pluck", "combinations(range(9), 3)", "combinations(range(8), 3)"),
    ("pluck", "moved_sq = sum(x * x for x in w_mov)",
     "moved_sq = sum(x for x in w_mov)"),
    # trees (7)
    ("trees", "return 2 * n - len(w)", "return n - len(w)"),
    ("trees", "if k != 1:", "if k == 1:"),
    ("trees", "w[-1] == -k", "w[-1] == k"),
    ("trees", "3 * Q(1, 3)", "2 * Q(1, 3)"),
    ("trees", "Q(2 * 4 * (3 ** (i - 1)), 4 * (3 ** i))",
     "Q(4 * (3 ** (i - 1)), 4 * (3 ** i))"),
    ("trees", "for step in (gen if side == 0 else rev)", "for step in gen"),
    ("trees", "Q(1) + 2 * Q(1, 2)", "Q(1) + 2 * Q(1, 3)"),
    # semi (4)
    ("semi", "t * int((r, c) == (i, j))", "t * int((r, c) == (j, i))"),
    ("semi", "level = [mm(g, h) for g in level for h in gen]",
     "level = [mm(g, h) for g in level for h in gen[:3]]"),
    ("semi", "v % 2 for v", "v % 1 for v"),
    ("semi", "coeffs = (5, -10, 10, -5, 1)", "coeffs = (5, -10, 9, -5, 1)"),
    # collapse (4)
    ("collapse", "if mul24(mul24(g, g), mul24(g, g)) == ONE",
     "if mul24(g, g) == ONE"),
    ("collapse", "f_gen[mul24(rep, h)] = permute24(inv24(h), u)",
     "f_gen[mul24(rep, h)] = permute24(h, u)"),
    ("collapse", "val = permute24(g, f_gen[g])",
     "val = permute24(inv24(g), f_gen[g])"),
    ("collapse", "fv = {g: permute24(inv24(g), v) for g in G24}",
     "fv = {g: permute24(g, v) for g in G24}"),
)


def run_mutations():
    raw = Path(__file__).read_bytes()
    ck(raw.isascii() and raw.endswith(b"\n") and b"\r" not in raw,
       "source ascii lf")
    marker = "\n# MUTATION TABLE\n"
    head, tail = raw.decode("ascii").split(marker, 1)
    flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
    env = dict(os.environ, PYTHONUTF8="0")
    digests = set()
    with tempfile.TemporaryDirectory() as tmp:
        tmp_path = Path(tmp)
        for idx, (case, old, new) in enumerate(MUTANTS, 1):
            ck(head.count(old) == 1 and old != new,
               "unique locator %d" % idx)
            mutated = head.replace(old, new, 1) + marker + tail
            target = tmp_path.joinpath("mut_%02d.py" % idx)
            target.write_bytes(mutated.encode("ascii"))
            digests.add(hashlib.sha256(target.read_bytes()).hexdigest())
            res = subprocess.run(
                [sys.executable] + flags + [str(target), "--case", case],
                env=env, capture_output=True, check=False,
            )
            ck(res.returncode == 3
               and res.stderr.startswith(b"CHECK FAILED: "),
               "mutant %d (%s) not cleanly killed: rc=%d err=%r"
               % (idx, case, res.returncode, res.stderr[:80]))
    ck(len(digests) == len(MUTANTS), "distinct mutant digests")
    return "physical-mutants=%d/%d; survived=0" % (len(MUTANTS), len(MUTANTS))


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    case_map = dict(CASES)
    args = sys.argv[1:]
    if len(args) == 2 and args[0] == "--case" and args[1] in case_map:
        print(case_map[args[1]]())
        return
    if args not in ([], ["--mutate"]):
        raise SystemExit("usage: verify_houdayer_p41_rigidity.py [--mutate]")
    for _, fn in CASES:
        print(fn())
    if args:
        print(run_mutations())


if __name__ == "__main__":
    try:
        main()
    except CheckFailed as exc:
        print("CHECK FAILED: " + str(exc), file=sys.stderr)
        sys.exit(3)
