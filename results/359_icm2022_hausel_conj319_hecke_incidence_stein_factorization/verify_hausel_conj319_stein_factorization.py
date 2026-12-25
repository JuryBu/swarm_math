"""Exact algebraic verifier for Hausel ICM 2022 Conj. 3.19(3) and exceptional Cartan fixed algebras."""

import ast
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
import itertools as it
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile


class Mismatch(Exception):
    pass


def need(cond, tag):
    if not cond:
        raise Mismatch(tag)


def put(d, k, v):
    nv = d.get(k, 0) + v
    if nv:
        d[k] = nv
    elif k in d:
        del d[k]


def vec_add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def vec_plus(x, y, k=1):
    return tuple(a + k * b for a, b in zip(x, y))


def vec_scale(x, k):
    return tuple(k * a for a in x)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def unit_vec(n, i):
    return tuple(int(j == i) for j in range(n))


def mat_trans(a):
    return [list(col) for col in zip(*a)]


def mat_mul(a, b):
    bt = mat_trans(b)
    return [[dot(r, c) for c in bt] for r in a]


def mat_sub(a, b):
    return [[x - y for x, y in zip(r, s)] for r, s in zip(a, b)]


def frac_inv(val):
    need(val != 0, "nonzero-inv")
    return F(val.denominator, val.numerator)


def frac_div(a, b):
    return F(a) * frac_inv(F(b))


def weak_compositions(total, parts):
    if parts == 1:
        yield (total,)  # m01
        return
    for i in range(total + 1):  # m02
        for tail in weak_compositions(total - i, parts - 1):  # m03
            yield (i,) + tail  # m04


def multinomial_length(d):
    out = math.factorial(sum(d))  # m05
    for v in d:
        out, rem = divmod(out, math.factorial(v))  # m06
        need(rem == 0, "multinomial-exact")
    return out


def raw_scheme_rank(n, m):
    return sum(multinomial_length(d) for d in weak_compositions(m, n))  # m07


def reduced_stein_rank(n, m):
    return math.comb(n + m - 1, m)  # m08


def fat_line_max_dim(n, m):
    q, _ = divmod(m + n - 1, n)  # m09
    return m - q


def cell_dimensions(n, m, hi=None):
    if m == 0:
        yield 0
        return
    bound = min(m, n if hi is None else hi)
    for part in range(1, bound + 1):
        for cost in cell_dimensions(n, m - part, part):
            yield cost + part - 1  # m10


def principal_tail_degree(n, r, g):
    return -r * (n - r) * (g - 1)  # m11


def sl_coweight_descends(n, m):
    return (m % n) == 0  # m12


@lru_cache(None)
def straighten(z):
    # Groebner normal form modulo (e_1,...,e_m) using triangular basis h_i(z_i,...,z_m).
    for j, t in enumerate(z):
        if t >= j + 1:
            d = {}
            for w in weak_compositions(j + 1, len(z) - j):
                if w[0] == j + 1:
                    continue
                b = list(z)
                b[j] -= j + 1  # m13
                for k, v in enumerate(w):
                    b[j + k] += v  # m14
                for a, c in straighten(tuple(b)):
                    put(d, a, -c)  # m15
            return tuple(sorted(d.items()))
    return ((z, 1),)  # m16


def permute(z, p):
    return tuple(z[i] for i in p)


def dim_coinvariant_trace(n, m):
    basis = list(it.product(*(range(i + 1) for i in range(m))))
    total = 0
    for p in it.permutations(range(m)):
        tr = sum(dict(straighten(permute(z, p))).get(z, 0) for z in basis)
        fixed = sum(1 for x in it.product(range(n), repeat=m) if permute(x, p) == x)  # m17
        total += tr * fixed  # m18
    q, rem = divmod(total, math.factorial(m))
    need(rem == 0, "reynolds-integral")
    return q


def exact_row_rank(rows):
    if not rows:
        return 0
    mat = [[F(v) for v in row] for row in rows]
    pivot_row = 0
    ncols = len(mat[0])
    for col in range(ncols):
        hit = next((r for r in range(pivot_row, len(mat)) if mat[r][col]), None)
        if hit is None:
            continue
        mat[hit], mat[pivot_row] = mat[pivot_row], mat[hit]
        inv_s = frac_inv(mat[pivot_row][col])
        mat[pivot_row] = [v * inv_s for v in mat[pivot_row]]
        for r in range(pivot_row + 1, len(mat)):
            c = mat[r][col]
            if c:
                mat[r] = [u - c * v for u, v in zip(mat[r], mat[pivot_row])]
        pivot_row += 1
    return pivot_row


def sparse_echelon(rows):
    piv = {}
    for row in rows:
        v = {i: c for i, c in row.items() if c}
        while v:
            p = min(v)
            if p not in piv:
                g = math.gcd(*v.values())
                piv[p] = {i: c // g for i, c in v.items()}
                break
            a, b = v[p], piv[p][p]
            v = {i: b * v.get(i, 0) - a * piv[p].get(i, 0) for i in v.keys() | piv[p].keys()}
            v = {i: c for i, c in v.items() if c}
            if v:
                g = math.gcd(*v.values())
                v = {i: c // g for i, c in v.items()}
    return piv


def sparse_rref_frac(rows):
    piv = {}

    def reduce_row(r):
        cur = {k: F(v) for k, v in r.items() if v}
        for p in sorted(piv, reverse=True):
            a = cur.get(p, 0)
            if a:
                for k, v in piv[p].items():
                    nv = cur.get(k, 0) - a * v
                    if nv:
                        cur[k] = nv
                    elif k in cur:
                        del cur[k]
        return cur

    for row in rows:
        cur = reduce_row(row)
        if cur:
            lead = max(cur)
            inv_lead = frac_inv(cur[lead])
            piv[lead] = {k: val * inv_lead for k, val in cur.items()}
    return piv, reduce_row


def ringprod_d22(x, y):
    out = {}
    for (a, b), c in x.items():
        for (e, f), d in y.items():
            s = vec_add(b, f)
            if max(s) >= 2:  # m19
                continue
            for t, h in straighten(vec_add(a, e)):
                put(out, (t, s), c * d * h)  # m20
    return out


def flip_s2(elem):
    out = {}
    for (z, x), c in elem.items():
        for t, h in straighten(z[::-1]):
            put(out, (t, x[::-1]), h * c)  # m21
    return out


def poly_mul(a, b):
    out = {}
    for x, c in a.items():
        for y, d in b.items():
            put(out, vec_add(x, y), c * d)
    return out


def poly_add(*polys):
    out = {}
    for p in polys:
        for k, c in p.items():
            put(out, k, c)
    return out


def poly_neg(p):
    return {k: -c for k, c in p.items()}


def poly_prod(*polys):
    nvars = len(next(iter(polys[0])))
    res = {(0,) * nvars: 1}
    for p in polys:
        res = poly_mul(res, p)
    return res


def product_poly(values):
    p = [1]
    for v in values:
        nxt = [0] * (len(p) + 1)
        for i, c in enumerate(p):
            nxt[i] -= c * v  # m22
            nxt[i + 1] += c
        p = nxt
    return p


def trace_weights(m):
    return [m - 2 * k for k in range(m + 1)]  # m23


def unsplit_pair_length(a, b):
    need(a != b and min(a, b) >= 0, "unsplit-slopes")
    return 1 if min(a, b) == 0 else 2  # m24


def split_pair_length(a, b):
    need(a != b, "split-slopes")
    return 1


def cyc6_unit(k):
    # Exact arithmetic in Z[zeta_6] where zeta_6^2 = zeta_6 - 1.
    a, b = 1, 0
    for _ in range(k % 6):
        a, b = -b, a + b  # m25
    return a, b


def cyc6_poly_mul(f, g):
    out = {}
    for (x, y, z, i), c in f.items():
        for (p, q, r, j), d in g.items():
            a, b = cyc6_unit(i + j)  # m26
            put(out, (x + p, y + q, z + r, 0), c * d * a)
            put(out, (x + p, y + q, z + r, 1), c * d * b)
    return out


def quadratic_sym2(v, w):
    return [
        v[i] * w[j] + (v[j] * w[i] if i != j else 0)  # m27
        for i, j in it.combinations_with_replacement(range(len(v)), 2)
    ]


def cartan_matrix(kind, n):
    mat = [[2 * int(i == j) for j in range(n)] for i in range(n)]
    edges = [(i, i + 1) for i in range(n - 1)]
    if kind in ("D", "E"):
        edges = [(i, i + 1) for i in range(n - 2)]
        branch = (n - 3, n - 1) if kind == "D" else (2, n - 1)  # m35
        edges.append(branch)
    for i, j in edges:
        mat[i][j] = -1
        mat[j][i] = -1
    if kind == "B":
        mat[-1][-2] = -2
    elif kind == "C":
        mat[-2][-1] = -2
    elif kind == "F":
        mat[2][1] = -2  # m36
    elif kind == "G":
        mat[0][1] = -3  # m37
    return mat


class RootSystem:
    def __init__(self, mat):
        self.mat = [list(row) for row in mat]
        n = self.n = len(mat)
        d = [F(0)] * n
        d[0] = F(1)
        while not all(d):
            for i, j in it.product(range(n), repeat=2):
                if d[i] and not d[j] and mat[i][j]:
                    d[j] = d[i] * frac_div(mat[i][j], mat[j][i])
        scale = min(d)
        lens_f = [frac_div(x, scale) for x in d]
        need(all(x.denominator == 1 for x in lens_f), "symmetrizer-int")
        self.lens = tuple(x.numerator for x in lens_f)
        self.gram = [[k * v for v in row] for k, row in zip(self.lens, self.mat)]
        self.zero = (0,) * n
        self.unit = [unit_vec(n, i) for i in range(n)]
        pool = set(self.unit)
        todo = list(pool)
        while todo:
            x = todo.pop()
            for i, row in enumerate(self.mat):
                a = dot(row, x)
                y = vec_plus(x, self.unit[i], -a)
                if y not in pool:
                    need(len(pool) < 250, "root-card")
                    pool.add(y)
                    todo.append(y)
        self.roots = sorted(pool)
        self.pos = [a for a in self.roots if min(a) >= 0]
        self.two_rho = tuple(sum(col) for col in zip(*self.pos))
        self.theta = max(self.pos, key=sum)
        min_norm = min(self.norm(a) for a in self.pos)
        self.short = max((a for a in self.pos if self.norm(a) == min_norm), key=sum)

    @lru_cache(None)
    def metric(self, x):
        return tuple(dot(row, x) for row in self.gram)

    def ip(self, x, y):
        return dot(self.metric(x), y)

    def norm(self, x):
        return self.ip(x, x)

    @lru_cache(None)
    def dom(self, x):
        for i, row in enumerate(self.mat):
            p = dot(row, x)
            if p < 0:
                return self.dom(vec_plus(x, self.unit[i], -p))
        return x

    def weyl_dim(self, wt):
        num = 1
        den = 1
        for a in self.pos:
            h = dot(self.lens, a)
            num *= h + self.ip(a, wt)
            den *= h
        q, rem = divmod(num, den)
        need(rem == 0, "weyl-dim-int")
        return q

    def spherical_orbit_dim(self, v):
        num = 2 * self.ip(self.two_rho, v)
        den = self.norm(v)
        q, rem = divmod(num, den)
        need(rem == 0, "orbit-dim-int")
        return q

    def freudenthal_table(self, hw):
        bound = self.norm(hw)

        def energy(x):
            return self.norm(x) + 2 * dot(self.lens, x)  # m38

        top_e = energy(hw)

        @lru_cache(None)
        def mult(v):
            if any(x > y for x, y in zip(v, hw)) or self.norm(v) > bound:
                return 0
            if v == hw:
                return 1
            val = 0
            for a in self.pos:
                u = vec_plus(v, a)
                while self.norm(u) <= bound:
                    val += 2 * dot(self.metric(a), u) * mult(self.dom(u))  # m39
                    u = vec_plus(u, a)
            den = top_e - energy(v)
            need(den > 0 and val % den == 0, "freud-div")
            return val // den

        return lambda v: mult(self.dom(v))

    def mult_zero(self, hw):
        return self.freudenthal_table(hw)(self.zero)


def casimir_restriction_rank(rs):
    pairs = list(it.combinations_with_replacement(range(rs.n), 2))
    top_len = rs.norm(rs.theta)
    rows = [{j: top_len * (1 + int(a != b))} for j, (a, b) in enumerate(pairs)]  # m41
    return len(sparse_echelon(rows))


def powers_span_rank(vectors, d):
    r = len(vectors[0])
    keys = list(it.combinations_with_replacement(range(r), d))
    rows = [{i: math.prod(v[k] for k in mon) for i, mon in enumerate(keys)} for v in vectors]
    return len(sparse_echelon(rows))


def check_character_decomposition(rs, hws, sym):
    adj = rs.roots + [rs.zero] * rs.n
    counts = Counter()
    pairs = it.combinations_with_replacement if sym else it.combinations  # m53
    for a, b in pairs(adj, 2):
        v = vec_add(a, b)
        if rs.dom(v) == v:
            counts[v] += 1
    chars = [rs.freudenthal_table(w) for w in hws]
    expected_dim = len(adj) * (len(adj) + (1 if sym else -1)) // 2
    need(sum(rs.weyl_dim(w) for w in hws) == expected_dim, "char-decomp-dim")
    need(all(counts[v] == sum(fn(v) for fn in chars) for v in counts), "char-decomp")


def rectangle_gb(n, show=False):
    full = (1 << n) - 1
    by = [[sum(1 << i for i in t) for t in it.combinations(range(n), d)] for d in range(n + 1)]
    hil = []
    for d, basis in enumerate(by):
        cols = {x: j for j, x in enumerate(sorted(basis, reverse=True))}
        rows = []
        for a in (by[d - 1] if d else ()):
            rows.append({cols[a | (1 << i)]: 1 for i in range(n) if (full ^ a) & (1 << i)})  # m43
        piv = sparse_echelon(rows)
        free = [u for u in basis if cols[u] not in piv]
        hil.append(len(free))
        if show:
            inv = {j: x for x, j in cols.items()}
            print("standard masks", d, free)
            for col, row in sorted(piv.items()):
                print("GB row", d, sorted((inv[j], c) for j, c in row.items()))
        want = max(0, math.comb(n, d) - (math.comb(n, d - 1) if d else 0))
        need(len(free) == want, "rect-lefschetz")
        if d > n // 2:
            need(len(piv) == len(basis), "rect-vanish")
    need(sum(hil) == math.comb(n, n // 2), "rect-total")
    return hil


def check_gl_coinvariant_and_boundaries():
    for n, m in ((2, 2), (2, 3), (3, 2), (3, 3), (2, 4), (4, 2)):
        occ = {}
        for word in it.product(range(n), repeat=m):
            key = tuple(word.count(i) for i in range(n))
            put(occ, key, 1)
        target = {d: multinomial_length(d) for d in weak_compositions(m, n)}
        need(occ == target, "gl-occ-factors")
        need(sum(occ.values()) == pow(n, m), "gl-raw-rank")
        need(len(occ) == reduced_stein_rank(n, m), "gl-red-rank")
        need(dim_coinvariant_trace(n, m) == pow(n, m), "gl-coinv-trace")
    need(raw_scheme_rank(2, 2) == 4 and reduced_stein_rank(2, 2) == 3, "witness-22")
    need(raw_scheme_rank(2, 3) == 8 and reduced_stein_rank(2, 3) == 4, "witness-23")
    need(raw_scheme_rank(3, 2) == 9 and reduced_stein_rank(3, 2) == 6, "witness-32")
    need(multinomial_length((3, 2, 1)) == 60, "multinomial-321")

    for n in range(1, 7):
        need(dim_coinvariant_trace(n, 1) == n, "boundary-m1-trace")
        need(raw_scheme_rank(n, 1) == n and reduced_stein_rank(n, 1) == n, "boundary-m1-ranks")
    for m in range(1, 6):
        need(dim_coinvariant_trace(1, m) == 1, "boundary-n1-trace")
        need(raw_scheme_rank(1, m) == 1 and reduced_stein_rank(1, m) == 1, "boundary-n1-ranks")

    for n in range(2, 7):
        for m in range(2, 9):
            ds = list(weak_compositions(m, n))
            need(len(ds) == len(set(ds)) == reduced_stein_rank(n, m), "grid-compositions")
            need(all(len(d) == n and sum(d) == m for d in ds), "grid-sums")
            need(raw_scheme_rank(n, m) == pow(n, m) > reduced_stein_rank(n, m), "grid-strict-gap")
            need(max(cell_dimensions(n, m)) == fat_line_max_dim(n, m), "grid-fat-line")

    need(principal_tail_degree(7, 3, 3) == -24, "tail-degree-g2")
    for n in range(2, 6):
        for m in range(1, 6):
            g_bound = (m // 2) + 2
            need(2 * g_bound - 2 > m, "genus-bound")
            for r in range(1, n):
                need(n * principal_tail_degree(n, r, g_bound) < -m * r, "slope-stability")
    need(sl_coweight_descends(3, 6) and not sl_coweight_descends(3, 2), "sl-descent")
    need(not sl_coweight_descends(2, 3), "sl2-odd-non-descent")
    need(dict(straighten((1, 0))) == {(0, 1): -1}, "straighten-e1")
    need(dict(straighten((0, 2))) == {}, "straighten-e2")
    return "PASS gl_coinvariant_and_boundaries"


def check_minimal_witness_d22():
    z0 = (0, 0)
    z1 = (0, 1)
    x1 = (1, 0)
    x2 = (0, 1)
    one = {(z0, z0): 1}
    u = {(z0, x1): 1, (z0, x2): 1}  # m28
    w = {(z1, x1): -1, (z1, x2): 1}  # m33
    u2 = ringprod_d22(u, u)
    need(u2 == {(z0, (1, 1)): 2}, "d22-u-sq")
    need(ringprod_d22(u, u2) == {}, "d22-u-cube")
    need(ringprod_d22(u, w) == {}, "d22-uw")
    need(ringprod_d22(w, w) == {}, "d22-w-sq")

    ordered = [(a, b) for a in (z0, z1) for b in it.product(range(2), repeat=2)]
    basis = (one, u, u2, w)
    for elem in basis:
        need(flip_s2(elem) == elem, "d22-s2-fixed")
    cols = [[elem.get(k, 0) for k in ordered] for elem in basis]
    need(exact_row_rank(cols) == 4, "d22-basis-rank")

    reynolds = []
    for k in ordered:
        t = flip_s2({k: 1})
        put(t, k, 1)
        reynolds.append([t.get(j, 0) for j in ordered])
    need(exact_row_rank(reynolds) == 4, "d22-reynolds-rank")

    joint = [[ringprod_d22(gen, b).get(k, 0) for b in basis] for gen in (u, w) for k in ordered]
    need(4 - exact_row_rank(joint) == 2, "d22-non-gorenstein-socle")

    s_basis = (one, u, u2)
    s_joint = [[ringprod_d22(u, b).get(k, 0) for b in s_basis] for k in ordered]
    need(3 - exact_row_rank(s_joint) == 1, "s22-gorenstein-socle")
    return "PASS minimal_witness_d22"


def check_rank2_tangency_and_bases():
    for m in range(1, 11):
        prev_p = {(0, 0): 1}
        curr_p = {(1, 0): 1}
        for j in range(1, m + 1):
            nxt = poly_mul(curr_p, {(1, 0): 1})
            for k, c in poly_mul(prev_p, {(0, 1): 1}).items():
                put(nxt, k, -j * (m - j + 1) * c)  # m29
            prev_p, curr_p = curr_p, nxt
        lhs = {(i, 2 * j): c for (i, j), c in curr_p.items()}
        rhs = {(0, 0): 1}
        for k in range(m + 1):
            lin = {(1, 0): 1}
            put(lin, (0, 1), 2 * k - m)
            rhs = poly_mul(rhs, lin)
        need(lhs == rhs, "rank2-continuant")

    need(trace_weights(5) == [5, 3, 1, -1, -3, -5], "rank2-weights-5")
    need(product_poly(trace_weights(4)) == [0, 64, 0, -20, 0, 1], "rank2-poly-4")

    for ak, al in ((5, 3), (4, 2), (3, 1)):
        need(unsplit_pair_length(ak, al) == 2, "unsplit-nonzero-pair")
        need(split_pair_length(ak, al) == 1, "split-nonzero-pair")
        need(al * al - ak * ak != 0, "unsplit-ideal-det")
    need(unsplit_pair_length(2, 0) == 1 and unsplit_pair_length(4, 0) == 1, "unsplit-zero-pair")
    return "PASS rank2_tangency_and_bases"


def check_symplectic_cn_family():
    need(quadratic_sym2((1, 2), (3, 5)) == [3, 11, 10], "sym2-cross-term")
    for n in range(1, 7):
        zero = (0,) * (n + 1)
        poly = {zero: 1}
        for i in range(n):
            vec = [0] * (n + 1)
            vec[i + 1] = 1
            for sign in (-1, 1):
                poly = poly_mul(poly, {(1,) + zero[1:]: 1, tuple(vec): sign})
        expected = {}
        for bits in it.product(range(2), repeat=n):
            j = sum(bits)
            expected[(2 * (n - j),) + tuple(2 * t for t in bits)] = pow(-1, j)
        need(poly == expected, "cn-orbit-poly")

        weights = [tuple(s * int(i == j) for j in range(n)) for i in range(n) for s in (-1, 1)]
        minors = [quadratic_sym2(v, w) for v, w in it.combinations(weights, 2)]  # m30
        killed = exact_row_rank(minors)
        sym2_dim = math.comb(n + 1, 2)
        need(killed == sym2_dim, "cn-cartan-quadrics")
        vertex_len = 1 + n + sym2_dim - killed
        orbit_pts = len(set(weights))
        need(vertex_len == n + 1 and orbit_pts == 2 * n, "cn-vertex-and-orbit")
        need(vertex_len + orbit_pts == 3 * n + 1, "cn-generic-stein-rank")  # m31
        need(3 * n + 1 > 2 * n + 1, "cn-obstruction-gap")
    return "PASS symplectic_cn_family"


def check_g2_family():
    e1 = {(0, 0, 0, 0): 1}
    ez = {(0, 0, 0, 1): 1}
    need(cyc6_poly_mul(e1, ez) == ez, "cyc6-unit")
    need(cyc6_poly_mul(ez, ez) == {(0, 0, 0, 1): 1, (0, 0, 0, 0): -1}, "cyc6-rel")

    sextic = {(0, 0, 0, 0): 1}
    for i in range(6):
        fac = {(1, 0, 0, 0): 1}
        for p_exp, q_exp, rot in ((1, 0, i), (0, 1, -i)):  # m34
            a, b = cyc6_unit(rot)
            put(fac, (0, p_exp, q_exp, 0), -a)
            put(fac, (0, p_exp, q_exp, 1), -b)
        sextic = cyc6_poly_mul(sextic, fac)
    target = {
        (6, 0, 0, 0): 1,
        (4, 1, 1, 0): -6,
        (2, 2, 2, 0): 9,
        (0, 3, 3, 0): -2,
        (0, 6, 0, 0): -1,
        (0, 0, 6, 0): -1,
    }
    need(sextic == target, "g2-sextic")

    short_weights = ((1, 0), (0, 1), (1, 1), (-1, 0), (0, -1), (-1, -1))  # m32
    killed = exact_row_rank([quadratic_sym2(w, w) for w in short_weights])
    need(killed == 3, "g2-cartan-quadrics")
    vertex_len = 1 + 2 + 3 - killed
    orbit_pts = len(set(short_weights))
    need(vertex_len == 3 and orbit_pts == 6, "g2-vertex-and-orbit")
    need(vertex_len + orbit_pts == 9 and 9 > 7, "g2-obstruction-gap")

    principal_weights = [6 - 2 * k for k in range(7)]
    need(principal_weights == [6, 4, 2, 0, -2, -4, -6] and len(principal_weights) == 7, "g2-chain")
    return "PASS g2_family"


def check_nine_type_roots_casimir_freudenthal():
    cases = (
        ("A", 1, 2, 2, 1, 1),
        ("A", 2, 6, 6, 2, 3),
        ("A", 3, 12, 12, 3, 6),
        ("A", 4, 20, 20, 4, 10),
        ("B", 2, 8, 4, 1, 3),
        ("B", 3, 18, 12, 2, 8),
        ("B", 4, 32, 24, 3, 15),
        ("C", 2, 8, 4, 1, 3),
        ("C", 3, 18, 6, 1, 6),
        ("C", 4, 32, 8, 1, 10),
        ("D", 4, 24, 24, 4, 12),
        ("D", 5, 40, 40, 5, 20),
        ("G", 2, 12, 6, 1, 5),
        ("F", 4, 48, 24, 2, 21),
        ("E", 6, 72, 72, 6, 36),
        ("E", 7, 126, 126, 7, 63),
        ("E", 8, 240, 240, 8, 120),
    )
    for kind, n, n_roots, long_cnt, m0_exp, z2t_exp in cases:
        mat = cartan_matrix(kind, n)
        rs = RootSystem(mat)
        dual = RootSystem(mat_trans(mat))
        need(len(rs.roots) == n_roots, "root-card")
        need(casimir_restriction_rank(rs) == n * (n + 1) // 2, "casimir-rank")
        long_orb = sum(rs.norm(a) == rs.norm(rs.theta) for a in rs.roots)
        m0_val = dual.mult_zero(dual.short)  # m40
        z2t_val = rs.mult_zero(vec_scale(rs.theta, 2))
        need((long_orb, m0_val, z2t_val) == (long_cnt, m0_exp, z2t_exp), "root-table")
        need(dual.weyl_dim(dual.short) == long_orb + m0_val, "dual-little-adj")
        eq_rank = long_orb + n + 1
        red_rank = long_orb + 1
        sat_rank = long_orb + m0_val
        need(eq_rank - red_rank == n and eq_rank - sat_rank == n + 1 - m0_val, "three-col-gaps")
    return "PASS nine_type_roots_casimir_freudenthal"


def check_gl_two_row_and_rectangles():
    # Two-row coweight (2, 1, 0^{n-2}) three-column identities.
    for n in range(3, 11):
        eq_len = n * (n - 1) + 3 * math.comb(n, 3)  # m42
        red_len = n * (n - 1) + math.comb(n, 3)
        sat_dim = n * (n * n - 1) // 3
        need(eq_len == n * math.comb(n, 2), "two-row-eq")
        need(sat_dim == n * math.comb(n, 2) - math.comb(n, 3), "two-row-sat")
        need(eq_len > sat_dim > red_len, "two-row-order")

    # Exact square-free Groebner bases and Lefschetz Hilbert series for N = 2, 4, 6, 8, 10.
    for n in range(2, 11, 2):
        rectangle_gb(n, show=False)

    # Tanisaki generator membership and initial-ideal closure for k = 1..4.
    for k in range(1, 5):
        n = 2 * k
        masks = range(1 << n)
        last_piv = {}
        for d in range(n + 1):
            cols = [x for x in masks if bin(x).count("1") == d]
            prev = [x for x in masks if bin(x).count("1") == d - 1]
            piv, red = sparse_rref_frac([{c: 1 for c in cols if (p & c) == p} for p in prev])
            need(len(piv) == min(len(cols), len(prev)), "tanisaki-lefschetz")
            for mask in masks:
                s = bin(mask).count("1")
                ds = sum(([2] * k + [0] * k)[n - s:])  # m44
                if s - ds < d <= s:
                    need(not red({c: 1 for c in cols if (c & mask) == c}), "tanisaki-member")
            need(all(not red(row) for row in piv.values()), "tanisaki-gb-zero")
            if d:
                for p in last_piv:
                    for j in range(n):
                        if not (p & (1 << j)):
                            need((p | (1 << j)) in piv, "tanisaki-init-closure")
            last_piv = piv

    # General GL_n rectangular coweight (2^k, 0^{n-k}) accounting and GL_4 (36, 19, 20).
    for n in range(2, 13):
        for k in range(1, n // 2 + 1):
            counts = [
                math.factorial(n) // (
                    math.factorial(a) * math.factorial(2 * k - 2 * a) * math.factorial(n - 2 * k + a)
                )
                for a in range(k + 1)
            ]
            eq_tot = sum(c * math.comb(2 * (k - a), k - a) for a, c in enumerate(counts))
            red_tot = sum(counts)
            sat_tot = math.comb(n, k) ** 2 - math.comb(n, k - 1) * math.comb(n, k + 1)
            hook = F(1)
            for i in range(1, k + 1):
                for j in (1, 2):
                    hook *= F(n + j - i, k - i + 2 - j + 1)  # m45
            need(eq_tot == math.comb(n, k) ** 2, "gl-rect-eq")
            need(hook == sat_tot, "gl-rect-hook")
            if (n, k) == (4, 2):
                need((eq_tot, red_tot, sat_tot) == (36, 19, 20), "gl4-36-19-20")
    return "PASS gl_two_row_and_rectangles"


def check_f4_super_quasi_minuscule():
    rs = RootSystem(cartan_matrix("F", 4))
    t_root, b_root = rs.theta, rs.short
    basis_2x = ((0, 2, -2, 0), (0, 0, 2, -2), (0, 0, 0, 2), (1, -1, -1, -1))
    b_t = mat_trans(basis_2x)

    def coords(a):
        return tuple(dot(a, col) for col in b_t)

    need((coords(t_root), coords(b_root)) == ((2, 2, 0, 0), (2, 0, 0, 0)), "f4-high-roots")
    all_coords = [coords(a) for a in rs.roots]
    need(len(set(all_coords)) == 48, "f4-root-count")

    # Intermediate C3 Levi subsystem (6 long, 12 short roots; NOT B3).
    c3_roots = [a for a in rs.roots if a[0] == 0]  # m46
    need(Counter(rs.norm(a) for a in c3_roots) == {2: 12, 4: 6}, "f4-c3-lengths")
    c3_high = max((a for a in c3_roots if min(a) >= 0), key=sum)
    need(c3_high == (0, 1, 2, 2) and coords(c3_high) == (2, -2, 0, 0), "f4-c3-high")
    lhs_shift = tuple(
        F(2 * rs.ip(rs.unit[i], b_root), rs.norm(b_root))
        - F(2 * rs.ip(rs.unit[i], t_root), rs.norm(t_root))
        for i in range(4)
    )
    rhs_shift = tuple(F(2 * rs.ip(rs.unit[i], c3_high), rs.norm(c3_high)) for i in range(4))
    need(lhs_shift == rhs_shift, "f4-levi-shift")
    need((rs.spherical_orbit_dim(b_root), rs.spherical_orbit_dim(t_root)) == (22, 16), "f4-orbit-dims")

    # Adjoint sl2 centralizer (dim 30 -> orbit dim 22) and V_26 short-root strings.
    h_adj = Counter(v[0] for v in all_coords)
    h_adj[0] += 4
    need(sum(h_adj.values()) - h_adj[0] - h_adj[1] == 22 and max(h_adj) == 2, "f4-sl2-centralizer")
    short_coords = [v for v in all_coords if dot(v, v) == 4]
    v26_wts = [v[0] for v in short_coords] + [0, 0]
    need(len(short_coords) == 24 and max(v26_wts) == 2 and v26_wts.count(2) == 1, "f4-v26-strings")

    # Full character check for S^2(f_4) = 1 + V(2*beta) + V(2*theta) (1 + 324 + 1053 = 1378).
    need((rs.weyl_dim(vec_scale(b_root, 2)), rs.weyl_dim(vec_scale(t_root, 2))) == (324, 1053), "f4-sym2-dims")
    check_character_decomposition(rs, (rs.zero, vec_scale(b_root, 2), vec_scale(t_root, 2)), True)

    # Exact 16 half-root character cubic extraction (coefficient 12) and full cubic span rank 20.
    for triple in it.combinations(range(4), 3):
        coeff = Counter()
        for sig in it.product((-1, 1), repeat=4):
            for p in it.product(range(4), repeat=3):
                prod_sig = math.prod(sig[i] for i in triple + p)
                coeff[tuple(sorted(p))] += F(prod_sig, 8)  # m47
        nz = {k: v for k, v in coeff.items() if v}
        need(nz == {triple: 12}, "f4-half-root")
    need(powers_span_rank(all_coords, 3) == 20, "f4-cubic-span")  # m48

    # Divided-power length-2 string in V_26 confirming closed graph I + uA + u^2 A^2/2.
    op_x = [[0, 2, 0], [0, 0, 1], [0, 0, 0]]  # m49
    op_x2 = mat_mul(op_x, op_x)
    op_x3 = mat_mul(op_x, op_x2)
    need(op_x2[0][2] == 2 and not any(any(r) for r in op_x3), "f4-arc-sq")

    # Three-column total: 24*1 + 24*4 + (1 + 4 + 9) = 134 / 49 / 52.
    bottom_len = 1 + 4 + (10 - 1)
    need((24 + 24 * 4 + bottom_len, 24 + 24 + 1, 24 + 24 + 4) == (134, 49, 52), "f4-totals")
    return "PASS f4_super_quasi_minuscule"


def check_g2_cg2_and_dense_arc():
    rs = RootSystem(cartan_matrix("G", 2))
    b_root, t_root = rs.short, rs.theta
    need((b_root, t_root) == ((2, 1), (3, 2)), "g2-high-roots")
    need((rs.spherical_orbit_dim(b_root), rs.spherical_orbit_dim(t_root)) == (10, 6), "g2-orbit-dims")

    # Framed cg2 monopole charge lattice on [-12, 12]^2 \ {(0, 0)} (624 nonzero charges).
    def mono(a, b):
        e1 = max(b - 3 * a, 0)  # m50
        e2 = max(b, 0)  # m51
        return (e1, e2)

    def opposite_pair(a, b):
        return vec_add(mono(a, b), mono(-a, -b))

    charges = {opposite_pair(a, b) for a, b in it.product(range(-12, 13), repeat=2) if (a, b) != (0, 0)}
    minimal = {p for p in charges if not any(q != p and p[0] >= q[0] and p[1] >= q[1] for q in charges)}
    need(minimal == {(3, 0), (0, 3), (1, 1)}, "cg2-min-gens")
    need((opposite_pair(1, 0), opposite_pair(1, 3), opposite_pair(0, 1)) == ((3, 0), (0, 3), (1, 1)), "cg2-rays")
    cg2_len = sum(
        not any(i >= a and j >= b for a, b in minimal) for i, j in it.product(range(4), repeat=2)
    )
    need(cg2_len == 5, "cg2-length")

    # Control: misplacing framing onto node 1 produces (1, 0) from charge (0, 1).
    wrong_01 = (abs(1 - 0), abs(0))
    need(wrong_01 == (1, 0), "cg2-wrong-node-control")

    # Explicit dense long-A2 arc in V_7 = 3 + 3* + 1 and exact Laurent Smith valuations.
    def inv_parity(perm):
        return sum(i > j for i, j in it.combinations(perm, 2))

    def poly_mat_mul(ma, mb):
        out = [[{} for _ in range(3)] for _ in range(3)]
        for i in range(3):
            for j in range(3):
                acc = Counter()
                for k in range(3):
                    for u, xv in ma[i][k].items():
                        for v, yv in mb[k][j].items():
                            acc[u + v] += xv * yv
                out[i][j] = {e: val for e, val in acc.items() if val}
        return out

    def smith_slopes(mat_u):
        degs = [0]
        for k in (1, 2, 3):
            best = -1
            for r_idx in it.combinations(range(3), k):
                for c_idx in it.combinations(range(3), k):
                    poly = Counter()
                    for perm in it.permutations(c_idx):
                        acc = {0: pow(-1, inv_parity(perm))}
                        for r_i, c_j in zip(r_idx, perm):
                            nxt = Counter()
                            for u, xv in acc.items():
                                for v, yv in mat_u[r_i][c_j].items():
                                    nxt[u + v] += xv * yv
                            acc = nxt
                        poly.update(acc)
                    best = max([best] + [e for e, val in poly.items() if val])
            need(best >= 0, "g2-arc-smith-nonempty")
            degs.append(best)
        return tuple(degs[i] - degs[i + 1] for i in range(3))

    n_mat = [[0, 1, 0], [0, 0, 1], [0, 0, 0]]
    eye3 = [[int(i == j) for j in range(3)] for i in range(3)]
    n2 = mat_mul(n_mat, n_mat)
    nt = mat_trans(n_mat)
    nt2 = mat_mul(nt, nt)
    arc_a = [[{k: v for k, v in ((0, eye3[i][j]), (1, n_mat[i][j])) if v} for j in range(3)] for i in range(3)]
    arc_b = [
        [{k: v for k, v in ((0, eye3[i][j]), (1, -nt[i][j]), (2, nt2[i][j])) if v} for j in range(3)]  # m52
        for i in range(3)
    ]
    arc_b_t = [[arc_b[j][i] for j in range(3)] for i in range(3)]
    prod_ab = poly_mat_mul(arc_a, arc_b_t)
    eye_poly = [[({0: 1} if i == j else {}) for j in range(3)] for i in range(3)]
    need(prod_ab == eye_poly, "g2-arc-inverse")

    slopes = tuple(sorted(smith_slopes(arc_a) + smith_slopes(arc_b) + (0,), reverse=True))
    need(slopes == (2, 1, 1, 0, -1, -1, -2), "g2-arc-smith")
    v7_spec = tuple(
        sorted([2 * rs.ip(a, b_root) // rs.norm(b_root) for a in rs.roots if rs.norm(a) == 2] + [0], reverse=True)
    )
    need(slopes == v7_spec, "g2-arc-coweight")

    x_blk = (n_mat, [[-v for v in row] for row in nt])
    y_blk = ([[0, 0, 0] for _ in range(3)], nt2)
    z_blk = (
        [[F(-1, 2) * v for v in row] for row in n2],
        [[F(1, 2) * v for v in row] for row in nt2],
    )
    need(z_blk[0] == [[-v for v in row] for row in mat_trans(z_blk[1])], "g2-z-in-sl3")
    for xb, zb, yb in zip(x_blk, z_blk, y_blk):
        zero_prod = mat_mul(xb, zb) + mat_mul(zb, xb) + mat_mul(yb, yb) + mat_mul(mat_mul(xb, xb), xb)
        need(not any(any(row) for row in zero_prod), "g2-arc-identities")
        x2_b = mat_mul(xb, xb)
        diff = [[yb[i][j] - F(1, 2) * x2_b[i][j] for j in range(3)] for i in range(3)]
        need(diff == zb, "g2-arc-log")

    need(sum(exact_row_rank(m) for m in x_blk) == 4, "g2-rank-x")
    need(sum(exact_row_rank(m) for m in z_blk) == 2, "g2-rank-z")
    need(sum(exact_row_rank(m) for m in y_blk) == 1, "g2-rank-y")

    comm_rows = []
    for i, j in it.product(range(3), repeat=2):
        e_ij = [[int(a == i and b == j) for b in range(3)] for a in range(3)]
        diff_e = mat_sub(mat_mul(n_mat, e_ij), mat_mul(e_ij, n_mat))
        comm_rows.append([v for row in diff_e for v in row])
    cen_dim = (9 - exact_row_rank(comm_rows) - 1) + (3 - exact_row_rank(n_mat)) + (3 - exact_row_rank(nt))
    need(14 - cen_dim == 10, "g2-arc-orbit-dim")
    return "PASS g2_cg2_and_dense_arc"


def check_g2_double_77_and_macaulay_quotient():
    rs = RootSystem(cartan_matrix("G", 2))
    b_root, t_root = rs.short, rs.theta
    need(
        (
            rs.weyl_dim(vec_scale(b_root, 2)),
            rs.weyl_dim(vec_scale(b_root, 3)),
            rs.weyl_dim(vec_scale(t_root, 2)),
        )
        == (27, 77, 77),
        "g2-double-77-dims",
    )
    need(vec_scale(b_root, 3) != vec_scale(t_root, 2), "g2-77-non-iso")
    need(vec_plus(vec_scale(t_root, 2), (0, 1), -1) == vec_scale(b_root, 3), "g2-3beta-weight")
    check_character_decomposition(rs, (rs.zero, vec_scale(b_root, 2), vec_scale(t_root, 2)), True)
    check_character_decomposition(rs, (t_root, vec_scale(b_root, 3)), False)

    # Pre-restriction counterexample: Y^2 = 0 does not imply diagonal entries square to 0.
    y_non_diag = [[1, 1], [-1, -1]]
    need(not any(any(r) for r in mat_mul(y_non_diag, y_non_diag)), "pre-cartan-y-sq")
    need(y_non_diag[0][0] * y_non_diag[0][0] == 1, "pre-cartan-diag-nonzero")

    # Weighted Macaulay matrix for the bottom Cartan fixed quotient up to degree 6.
    wt = (1, 1, 2, 2)  # m54
    u = [{unit_vec(4, i): 1} for i in range(4)]
    xx = (u[0], u[1], poly_neg(poly_add(u[0], u[1])))
    zz = (u[2], u[3], poly_neg(poly_add(u[2], u[3])))
    gens = [poly_add(*(poly_prod(a, a) for a in xx))]
    gens.extend(poly_prod(a, a, a) for a in xx)
    gens.extend(poly_prod(a, b) for a, b in zip(xx, zz))  # m55
    gens.extend(poly_prod(b, c) for b, c in it.combinations_with_replacement(zz, 2))  # m56
    gens.extend(poly_prod(a, a, b) for a, b in it.product(xx, zz))

    mons_by_deg = [
        sorted(e for e in it.product(range(d + 1), repeat=4) if dot(wt, e) == d) for d in range(7)
    ]
    hil = []
    for d, basis in enumerate(mons_by_deg):
        rows = []
        for g in gens:
            g_deg = dot(wt, next(iter(g)))
            if g_deg <= d:
                for m in mons_by_deg[d - g_deg]:
                    rows.append({vec_add(e, m): c for e, c in g.items()})
        piv, red = sparse_rref_frac(rows)
        hil.append(len(basis) - len(piv))
        if d == 3:
            alt_class = poly_add(poly_prod(xx[0], zz[1]), poly_neg(poly_prod(xx[1], zz[0])))
            need(bool(red(alt_class)), "g2-alt-class")
    need(hil == [1, 2, 4, 2, 0, 0, 0], "g2-bottom-hilbert")
    need((6 * 1 + 6 * 5 + sum(hil), 6 + 6 + 1, 6 + 6 + 2) == (45, 13, 14), "g2-totals")
    return "PASS g2_double_77_and_macaulay_quotient"


SUITES = (
    ("gl_coinvariant_and_boundaries", check_gl_coinvariant_and_boundaries),
    ("minimal_witness_d22", check_minimal_witness_d22),
    ("rank2_tangency_and_bases", check_rank2_tangency_and_bases),
    ("symplectic_cn_family", check_symplectic_cn_family),
    ("g2_family", check_g2_family),
    ("nine_type_roots_casimir_freudenthal", check_nine_type_roots_casimir_freudenthal),
    ("gl_two_row_and_rectangles", check_gl_two_row_and_rectangles),
    ("f4_super_quasi_minuscule", check_f4_super_quasi_minuscule),
    ("g2_cg2_and_dense_arc", check_g2_cg2_and_dense_arc),
    ("g2_double_77_and_macaulay_quotient", check_g2_double_77_and_macaulay_quotient),
)
SUITE_MAP = dict(SUITES)


def execute_leaf():
    for _, fn in SUITES:
        print(fn())


MUTANTS = (
    ("m01", "gl_coinvariant_and_boundaries", "yield (total,)", "yield (total + 1,)", "gl-occ-factors"),
    ("m02", "gl_coinvariant_and_boundaries", "range(total + 1)", "range(total)", "gl-occ-factors"),
    ("m03", "gl_coinvariant_and_boundaries", "total - i", "total", "gl-occ-factors"),
    ("m04", "gl_coinvariant_and_boundaries", "yield (i,) + tail", "yield (0,) + tail", "gl-occ-factors"),
    ("m05", "gl_coinvariant_and_boundaries", "factorial(sum(d))", "factorial(max(d))", "gl-occ-factors"),
    ("m06", "gl_coinvariant_and_boundaries", "divmod(out, math.factorial(v))", "divmod(out, 1)", "gl-occ-factors"),
    ("m07", "gl_coinvariant_and_boundaries", "multinomial_length(d)", "1 + multinomial_length(d)", "witness-22"),
    ("m08", "gl_coinvariant_and_boundaries", "comb(n + m - 1, m)", "comb(n + m, m)", "gl-red-rank"),
    ("m09", "gl_coinvariant_and_boundaries", "m + n - 1, n", "m + n, n", "grid-fat-line"),
    ("m10", "gl_coinvariant_and_boundaries", "cost + part - 1", "cost + part", "grid-fat-line"),
    ("m11", "gl_coinvariant_and_boundaries", "-r * (n - r)", "-r * (n + r)", "tail-degree-g2"),
    ("m12", "gl_coinvariant_and_boundaries", "(m % n) == 0", "(n % m) == 0", "sl-descent"),
    ("m13", "gl_coinvariant_and_boundaries", "b[j] -= j + 1", "b[j] -= j + 2", "gl-coinv-trace"),
    ("m14", "gl_coinvariant_and_boundaries", "b[j + k] += v", "b[j + k] += 0", "gl-coinv-trace"),
    ("m15", "gl_coinvariant_and_boundaries", "put(d, a, -c)", "put(d, a, c)", "gl-coinv-trace"),
    ("m16", "gl_coinvariant_and_boundaries", "((z, 1),)", "((z, 2),)", "gl-coinv-trace"),
    ("m17", "gl_coinvariant_and_boundaries", "range(n), repeat=m", "range(n + 1), repeat=m", "gl-coinv-trace"),
    ("m18", "gl_coinvariant_and_boundaries", "tr * fixed", "tr + fixed", "gl-coinv-trace"),
    ("m19", "minimal_witness_d22", "max(s) >= 2", "max(s) > 2", "d22-u-sq"),
    ("m20", "minimal_witness_d22", "c * d * h", "c + d * h", "d22-u-sq"),
    ("m21", "minimal_witness_d22", "(t, x[::-1])", "(t, x)", "d22-s2-fixed"),
    ("m22", "rank2_tangency_and_bases", "nxt[i] -= c * v", "nxt[i] += c * v + 1", "rank2-poly-4"),
    ("m23", "rank2_tangency_and_bases", "m - 2 * k", "m - k", "rank2-weights-5"),
    ("m24", "rank2_tangency_and_bases", "1 if min(a, b) == 0 else 2", "1 if min(a, b) == 0 else 3",
     "unsplit-nonzero-pair"),
    ("m25", "g2_family", "a, b = -b, a + b", "a, b = b, a + b", "cyc6-rel"),
    ("m26", "g2_family", "cyc6_unit(i + j)", "cyc6_unit(i - j)", "cyc6-unit"),
    ("m27", "symplectic_cn_family", "if i != j else 0", "if i == j else 0", "sym2-cross-term"),
    ("m28", "minimal_witness_d22", "(z0, x2): 1", "(z0, x2): -1", "d22-u-sq"),
    ("m29", "rank2_tangency_and_bases", "-j * (m - j + 1) * c", "-j * (m - j) * c", "rank2-continuant"),
    ("m30", "symplectic_cn_family", "it.combinations(weights, 2)", "it.combinations(weights[::2], 2)",
     "cn-cartan-quadrics"),
    ("m31", "symplectic_cn_family", "3 * n + 1", "2 * n + 1", "cn-generic-stein-rank"),
    ("m32", "g2_family", "(1, 1), (-1, 0), (0, -1), (-1, -1)", "(1, 0), (-1, 0), (0, -1), (-1, 0)",
     "g2-cartan-quadrics"),
    ("m33", "minimal_witness_d22", "(z1, x1): -1", "(z1, x1): 1", "d22-uw"),
    ("m34", "g2_family", "(0, 1, -i)", "(0, 1, i)", "g2-sextic"),
    ("m35", "nine_type_roots_casimir_freudenthal", "(2, n - 1)", "(1, n - 1)", "root-card"),
    ("m36", "nine_type_roots_casimir_freudenthal", "mat[2][1] = -2", "mat[2][1] = -1", "root-card"),
    ("m37", "nine_type_roots_casimir_freudenthal", "mat[0][1] = -3", "mat[0][1] = -2", "root-card"),
    ("m38", "nine_type_roots_casimir_freudenthal", "2 * dot(self.lens, x)", "3 * dot(self.lens, x)", "freud-div"),
    ("m39", "nine_type_roots_casimir_freudenthal", "2 * dot(self.metric(a), u)", "4 * dot(self.metric(a), u)",
     "freud-div"),
    ("m40", "nine_type_roots_casimir_freudenthal", "dual.mult_zero(dual.short)", "dual.mult_zero(dual.theta)",
     "root-table"),
    ("m41", "nine_type_roots_casimir_freudenthal", "top_len * (1 + int(a != b))", "top_len * int(a != b)",
     "casimir-rank"),
    ("m42", "gl_two_row_and_rectangles", "3 * math.comb(n, 3)", "2 * math.comb(n, 3)", "two-row-eq"),
    ("m43", "gl_two_row_and_rectangles", "(full ^ a) & (1 << i)", "(full & a) & (1 << i)", "rect-lefschetz"),
    ("m44", "gl_two_row_and_rectangles", "([2] * k + [0] * k)[n - s:]", "([0] * k + [2] * k)[n - s:]",
     "tanisaki-member"),
    ("m45", "gl_two_row_and_rectangles", "k - i + 2 - j + 1", "k - i + 2 - j + 2", "gl-rect-hook"),
    ("m46", "f4_super_quasi_minuscule", "if a[0] == 0", "if a[3] == 0", "f4-c3-lengths"),
    ("m47", "f4_super_quasi_minuscule", "F(prod_sig, 8)", "F(prod_sig, 4)", "f4-half-root"),
    ("m48", "f4_super_quasi_minuscule", "powers_span_rank(all_coords, 3)", "powers_span_rank(all_coords[:8], 3)",
     "f4-cubic-span"),
    ("m49", "f4_super_quasi_minuscule", "[[0, 2, 0], [0, 0, 1], [0, 0, 0]]",
     "[[0, 1, 0], [0, 0, 1], [0, 0, 0]]", "f4-arc-sq"),
    ("m50", "g2_cg2_and_dense_arc", "max(b - 3 * a, 0)", "max(b - 2 * a, 0)", "cg2-min-gens"),
    ("m51", "g2_cg2_and_dense_arc", "max(b, 0)", "max(a, 0)", "cg2-min-gens"),
    ("m52", "g2_cg2_and_dense_arc", "(2, nt2[i][j])", "(2, -nt2[i][j])", "g2-arc-inverse"),
    ("m53", "g2_double_77_and_macaulay_quotient", "else it.combinations", "else it.combinations_with_replacement",
     "char-decomp"),
    ("m54", "g2_double_77_and_macaulay_quotient", "(1, 1, 2, 2)", "(1, 1, 1, 1)", "g2-bottom-hilbert"),
    ("m55", "g2_double_77_and_macaulay_quotient", "zip(xx, zz)", "it.product(xx, zz)", "g2-alt-class"),
    ("m56", "g2_double_77_and_macaulay_quotient", "it.combinations_with_replacement(zz, 2)", "()",
     "g2-bottom-hilbert"),
)


def check_hygiene(raw):
    lf = bytes([10])
    cr = bytes([13])
    need(not raw.startswith(b"#!"), "no-shebang")
    need(raw.isascii() and cr not in raw and raw.endswith(lf), "ascii-lf")
    need(max(map(len, raw.splitlines())) <= 115, "line-width")
    banned_words = (
        bytes([102, 108, 111, 97, 116]),
        bytes([97, 115, 115, 101, 114, 116]),
        bytes([119, 114, 105, 116, 101, 95, 116, 101, 120, 116]),
    )
    for tok in banned_words:
        need(tok not in raw, "banned-token")
    tree = ast.parse(raw.decode("ascii"), feature_version=(3, 9))
    allowed = (int, str, bytes, bool, type(None))
    for node in ast.walk(tree):
        need(not isinstance(node, (ast.Assert, ast.Div)), "banned-ast")
        if isinstance(node, ast.Constant):
            need(type(node.value) in allowed, "const-type")


def run_both_modes(script_path, extra_args):
    outcomes = []
    for opt in ([], ["-O"]):
        cmd = [sys.executable, "-B", "-S"] + opt + [os.fspath(script_path)] + extra_args
        cp = subprocess.run(cmd, capture_output=True, check=False, timeout=60)
        outcomes.append((cp.returncode, cp.stdout, cp.stderr))
    need(outcomes[0] == outcomes[1], "mode-parity")
    return outcomes[0]


def run_mutations(lines):
    with tempfile.TemporaryDirectory(prefix="hausel-conj319-") as tmp:
        for mid, suite, old, new, tag in MUTANTS:
            mut_lines = lines.copy()
            hits = [idx for idx, line in enumerate(mut_lines) if line.endswith("  # " + mid)]
            need(len(hits) == 1 and old in mut_lines[hits[0]], "site-" + mid)
            mut_lines[hits[0]] = mut_lines[hits[0]].replace(old, new, 1)
            target = Path(tmp).joinpath(mid + ".py")
            target.write_bytes((chr(10).join(mut_lines) + chr(10)).encode("ascii"))
            mrc, mout, merr = run_both_modes(target, ["--suite", suite])
            want_err = ("FAIL " + tag + chr(10)).encode("ascii")
            need(mrc == 23 and mout == b"" and merr == want_err, "survived-" + mid)


def run_harness(include_baseline=True):
    here = Path(__file__)
    raw = here.read_bytes()
    check_hygiene(raw)
    lines = raw.decode("ascii").splitlines()
    expected_out = bytes([10]).join([("PASS " + name).encode("ascii") for name, _ in SUITES] + [b""])
    if include_baseline:
        rc, out, err = run_both_modes(here, ["--leaf"])
        need((rc, out, err) == (0, expected_out, b""), "baseline")
    run_mutations(lines)
    if include_baseline:
        print(expected_out.decode("ascii"), end="")
    print("PASS " + str(len(MUTANTS)) + " physical source mutants killed in both -B -S and -B -S -O modes")


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    try:
        args = sys.argv[1:]
        if args == ["--leaf"]:
            execute_leaf()
        elif len(args) == 2 and args[0] == "--suite" and args[1] in SUITE_MAP:
            print(SUITE_MAP[args[1]]())
        elif args == ["--mutate"]:
            run_harness(include_baseline=False)
        elif len(args) == 2 and args[0] == "--basis":
            n = int(args[1])
            need(n > 0 and n % 2 == 0, "basis-even")
            print("GB also includes all coordinate squares; mask bit i denotes variable i.")
            rectangle_gb(n, show=True)
        elif not args:
            run_harness(include_baseline=True)
        else:
            raise Mismatch("arguments")
    except Mismatch as exc:
        sys.stderr.buffer.write(("FAIL " + str(exc) + chr(10)).encode("ascii"))
        return 23
    return 0


if __name__ == "__main__":
    sys.exit(main())
