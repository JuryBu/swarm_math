"""Exact verifier for ICM 2022 Richard Schwartz Conjecture 5.11.

Pure Python 3.9+ standard library only. Zero floats, zero bare assert,
pure 7-bit ASCII, pure LF, <=115 columns, exact arithmetic in Q(sqrt(3))
and Z[zeta_6][t, t^-1]. Includes 14 true-source physical mutants.
"""
from collections import Counter
from fractions import Fraction as F
from functools import total_ordering
import hashlib
import os
import subprocess
import sys
import tempfile


def need(ok, reason):
    if not ok:
        raise ArithmeticError(reason)


def ad(x, y):
    return (x[0] + y[0], x[1] + y[1])


def su(x, y):
    return (x[0] - y[0], x[1] - y[1])


def sc(k, x):
    return (k * x[0], k * x[1])


def det(x, y):
    return x[0] * y[1] - x[1] * y[0]


def dot(x, y):
    return x[0] * y[0] + x[1] * y[1]


def ends(s):
    return ((s + 1) % 3, (s + 2) % 3)


def sg_int(x):
    return int(x > 0) - int(x < 0)


def sign_q3(a, b):
    if not a or not b or sg_int(a) == sg_int(b):
        return sg_int(a) or sg_int(b)
    return sg_int(a) * sg_int(a * a - 3 * b * b)


def f_inv(frac):
    need(frac != 0, "zero fraction inverse")
    return F(frac.denominator, frac.numerator)


def f_div(num, den):
    return F(num) * f_inv(F(den))


@total_ordering
class Q3:
    __slots__ = ("a", "b")

    def __init__(self, a=0, b=0):
        if isinstance(a, Q3):
            self.a = a.a
            self.b = a.b
        else:
            self.a = F(a)
            self.b = F(b)

    def __repr__(self):
        return "(%s,%s)" % (self.a, self.b)

    def __add__(self, other):
        y = Q3(other)
        return Q3(self.a + y.a, self.b + y.b)

    __radd__ = __add__

    def __neg__(self):
        return Q3(-self.a, -self.b)

    def __sub__(self, other):
        return self + (-Q3(other))

    def __rsub__(self, other):
        return Q3(other) + (-self)

    def __mul__(self, other):
        y = Q3(other)
        return Q3(self.a * y.a + 3 * self.b * y.b, self.b * y.a + self.a * y.b)

    __rmul__ = __mul__

    def inv(self):
        d = self.a * self.a - 3 * self.b * self.b
        need(d != 0, "zero Q3 inverse")
        id_ = f_inv(d)
        return Q3(self.a * id_, -self.b * id_)

    def div(self, other):
        return self * Q3(other).inv()

    def __lt__(self, other):
        z = self - other
        return sign_q3(z.a, z.b) < 0

    def __eq__(self, other):
        if not isinstance(other, (int, Q3, F)):
            return False
        y = Q3(other)
        return self.a == y.a and self.b == y.b

    def __bool__(self):
        return bool(self.a or self.b)


ROOT6 = ((1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1))


def cm6(x, y):
    a, b = x
    c, d = y
    return (a * c - b * d, a * d + b * c + b * d)


def mon(n, k):
    return {k: ROOT6[n % 6]}


def poly_add(x, y, sg=1):
    z = dict(x)
    for k, c in y.items():
        z[k] = ad(z.get(k, (0, 0)), sc(sg, c))
    return {k: c for k, c in z.items() if c != (0, 0)}


def conjrot(x, n, k):
    r = ROOT6[n % 6]
    return {k - j: cm6(r, (a + b, -b)) for j, (a, b) in x.items()}


def moments(p):
    m0 = sum(2 * a + b for a, b in p.values())
    m1 = sum(b for a, b in p.values())
    m2 = sum(k * (2 * a + b) for k, (a, b) in p.items())
    return (m0, m1, m2)


def unfold(w, u, v):
    d = poly_add(mon(1, -u - v), mon(-1, u + v), -1)
    c = poly_add(mon(2, u + v), mon(0, u - v), -1)
    tri = [{}, d, c]
    b = [(-1, -v), (1, u), (0, 0)]
    phi = (0, 0)
    parity = 1
    walls = []
    for i, s in enumerate(w):
        a, h = ends(s)
        p, q = tri[a], tri[h]
        walls.append((p, q))
        if i == 0 or i == len(w) - 1:
            continue
        theta = ad(phi, sc(parity, b[s]))
        dv = poly_add(tri[s], p, -1)
        th2 = sc(2, theta)
        tri[s] = poly_add(p, conjrot(dv, th2[0], th2[1]), -1)
        phi = ad(phi, sc(2 * parity, b[s]))
        parity = -parity
    return (walls, d, c)


def gforms(w):
    o = (0, 0)
    sg = 1
    b = ((0, -1), (1, 0), (0, 0))
    out = [(0, 0)]
    for s in w[1:]:
        out.append(ad(o, sc(sg, b[s])))
        o = ad(o, sc(2 * sg, b[s]))
        sg = -sg
    return out


def classify(g):
    u, v = -g[1], g[0]
    t = (u, v, -u - v)
    if len(set(t)) < 3:
        return 0
    if 0 in t:
        return 1
    return 2


DATA = [
    ("F1", (-1, 2), "210", (0, 1), (0, 3), (2, 1), 1, 2, 10, 3, 13),
    ("F2", (1, 1), "210120102", (1, 1), (-18, 0), (2, -2), 4, 8, 25, 8, 91),
    ("F3", (-1, 0), "2102120", (0, 0), (0, 6), (0, 3), 3, 6, 200, 3, 57),
    ("F4", (0, 1), "2101210120102", (1, 1), (-17, -5), (6, 0), 6, 11, 200, 5, 183),
    ("F5", (5, -4), "201020120", (2, 2), (-36, -9), (-4, -5), 4, 8, 30, 15, 91),
    ("F6", (-1, 5), "21012101210120102", (1, 1), (-102, -48), (10, 2), 8, 15, 200, 24, 307),
]

EXTRA = [
    ("E8", (1, -2), "20120", 2, 9),
    ("E20", (7, -2), "20102010210", 1, 36),
    ("E28", (11, -4), "201020102010210", 1, 54),
]

EXPECTED_MINIMA = [4, 16, 12, 24, 16, 32]


def jet_data(w, u, v):
    walls, d, c = unfold(w, u, v)
    _, d_val, dp_val = moments(d)

    def jet(p):
        y, x, xp = moments(p)
        xf = f_div(x, d_val)
        slope = f_div(xp - xf * dp_val, d_val)
        ht = -f_div(y, 3 * d_val)
        return (xf, slope, ht)

    walls = [tuple(sorted(e, key=lambda p: jet(p)[0])) for e in walls]
    left = [jet(a)[:2] for a, b in walls]
    right = [jet(b)[:2] for a, b in walls]
    lower = max(left)
    upper = min(right)
    need(lower < upper, "zero or negative jet interval")
    forms = gforms(w)
    hor = [i for i, (a, b) in enumerate(walls) if jet(a)[2] == jet(b)[2]]
    m = len(w) - 1
    need(0 in hor and m in hor, "endpoints not horizontal")
    need(dot(forms[m], (u, v)) == 0, "terminal form not orthogonal")
    need(all(dot(forms[i], (u, v)) != 0 for i in hor if 0 < i < m), "premature normal prefix")
    fwd = w + w[-2:0:-1]
    need(all(fwd != fwd[k:] + fwd[:k] for k in range(1, len(fwd))), "non-primitive symbolic period")
    return (walls, d, c, lower, upper, 2 * jet(walls[-1][0])[2], hor, forms, jet)


def enumerate_words():
    tri = ((0, 0), (2, 0), (1, 1))
    cnt = Counter()
    mins = {}
    weak = Counter()
    vec = [(0, -1), (1, 0), (0, 0)]
    nbyj = {}
    for j in (-1, 0, 1, 2):
        nbyj[j] = tuple(2 * int((-j - 1) % 3 == i) + int((-j - 2) % 3 == i) for i in range(3))
    need(list(nbyj.values()) == [(2, 0, 1), (0, 1, 2), (1, 2, 0), (2, 0, 1)], "color vector")

    def visit(cur_tri, w, lo_x, hi_x, old_horiz, inc):
        if len(w) > 16:
            return
        for s in range(3):
            e0, e1 = ends(s)
            a, b = cur_tri[e0], cur_tri[e1]
            op = cur_tri[s]
            if (b[0] - a[0]) * det(su(b, a), su(op, a)) >= 0:
                continue
            nl = max(lo_x, min(a[0], b[0]))
            nr = min(hi_x, max(a[0], b[0]))
            if nl > nr:
                continue
            ww = w + (s,)
            m = len(ww) - 1
            need(all((-cur_tri[k][0]) % 3 == k for k in range(3)), "color transport")
            h = old_horiz
            inc2 = inc
            if a[1] == b[1]:
                need(m % 2 == 0, "unexpected odd horizontal")
                diag = w[-1]
                d0, d1 = ends(diag)
                j = min(cur_tri[d0][0], cur_tri[d1][0])
                need(j <= nl <= nr <= j + 1 and diag == (-j - 2) % 3, "slab diagonal")
                delta = nbyj[j]
                inc2 = tuple(i + t for i, t in zip(inc, delta))
                f_vec = gforms(ww)[-1]
                need(f_vec == (inc2[2] - inc2[0], inc2[2] - inc2[1]) and f_vec != (0, 0), "slab sum")
                rhs = ad((1, -1), (delta[2] - delta[0], delta[2] - delta[1]))
                need(sc(3, vec[diag]) == rhs, "local identity")
                weak[m] += 1
                if all(det(f_vec, old) != 0 for old in h):
                    key = (classify(f_vec), s == 2)
                    cnt[m] += 1
                    mins[key] = min(mins.get(key, 2 * m), 2 * m)
                if ww == (2, 1, 0, 1, 2, 0, 1, 0, 2):
                    need(inc2 == (2, 6, 4), "F2 color example")
                if ww == (2, 1, 0, 1, 2):
                    need(h == ((2, 1),) and f_vec == (4, 2) and (nl, nr) == (0, 1), "bad prefix 21012")
                h = h + (f_vec,)
            nxt = list(cur_tri)
            nxt[s] = su(ad(a, b), op)
            visit(tuple(nxt), ww, nl, nr, h, inc2)

    visit(tri, (2,), 0, 2, (), (0, 0, 0))
    seq_weak = [weak[m] for m in range(2, 17, 2)]
    seq_filt = [cnt[m] for m in range(2, 17, 2)]
    ms = [mins[i, s] for i in range(3) for s in (False, True)]
    need(seq_weak == [2, 4, 6, 10, 14, 22, 30, 46] and sum(seq_weak) == 134, "weak counts")
    need(seq_filt == [2, 2, 4, 6, 12, 14, 28, 30] and sum(seq_filt) == 98, "filtered counts")
    need(ms == EXPECTED_MINIMA, "six class minima")
    return (seq_weak, seq_filt, ms)


def imrep(m_val, k_max):
    d = m_val * m_val + 1
    a = m_val * m_val - 1
    b = 2 * m_val
    x = 1
    y = 0
    out = {}
    for k in range(k_max + 1):
        scale = pow(d, k_max - k)
        out[k] = (x * scale, y * scale)
        out[-k] = (x * scale, -y * scale)
        x, y = a * x - b * y, a * y + b * x
    return out


def eval_scaled(p, ir):
    a = 0
    b = 0
    c = 0
    d = 0
    for k, (v, w) in p.items():
        r, s = ir[k]
        a += (2 * v + w) * s
        b += w * r
        c -= (2 * v + w) * r
        d += w * s
    return ((a, b), (c, d))


def to_q3(pair):
    return Q3(pair[0], pair[1])


def tails(walls, d_poly, m0, k_bound, cap):
    support = max(abs(k) for e in walls for p in e for k in p)
    need(support <= k_bound, "frequency bound exceeded")
    rows = []
    sgs = []
    for m_val in range(m0, m0 + 2 * k_bound + 2):
        ir = imrep(m_val, k_bound)
        es = [(eval_scaled(a, ir), eval_scaled(b, ir)) for a, b in walls]
        scale = eval_scaled(d_poly, ir)[0]
        top = es[-1][0][1]
        gaps = [su(r[0], l[0]) for l, _ in es for _, r in es]
        slopes = [su(r[1], l[1]) for l, r in es[1:-1]]
        if m_val == m0:
            sgs = [sign_q3(s[0], s[1]) for s in slopes]
        need(all(sgs), "premature normal at M0")
        gaps.extend(sc(sgn, s) for s, sgn in zip(slopes, sgs))
        gaps.append(su(sc(cap, scale), sc(2, top)))
        gaps.append(top)
        gaps.append(scale)
        need(es[-1][0][1] == es[-1][1][1], "terminal height mismatch")
        rows.append(gaps)
    for col in zip(*rows):
        cur = list(col)
        for j in range(2 * k_bound + 2):
            sgn = sign_q3(cur[0][0], cur[0][1])
            if j == 0:
                need(sgn > 0, "Newton zero-order not positive")
            else:
                need(sgn >= 0, "Newton forward difference negative")
            if j == 2 * k_bound + 1:
                need(cur[0] == (0, 0), "Newton top difference nonzero")
            cur = [su(y, x) for x, y in zip(cur, cur[1:])]
    return (len(rows[0]), support)


def trig_q3(n, k, m_val):
    e = (Q3(F(1, 2)), Q3(0, F(1, 2)))

    def prod(x, y):
        return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])

    def power(x, exp):
        if exp < 0:
            return power((x[0], -x[1]), -exp)
        z = (Q3(1), Q3())
        base = x
        e_rem = exp
        while e_rem:
            e_rem, rem = divmod(e_rem, 2)
            if rem:
                z = prod(z, base)
            base = prod(base, base)
        return z

    t = (Q3(F(m_val * m_val - 1, m_val * m_val + 1)), Q3(F(2 * m_val, m_val * m_val + 1)))
    return prod(power(e, n), power(t, k))


def physical(w, u, v, walls, d_poly, m_val, cap):
    m = len(w) - 1
    ca, sa = trig_q3(1, u, m_val)
    cb, sb = trig_q3(1, v, m_val)
    cg, sg = trig_q3(1, -u - v, m_val)
    tri = ((Q3(), Q3()), (Q3(1), Q3()), ((ca * sb).div(sg), (sa * sb).div(sg)))
    need(all(s > 0 for s in (ca, sa, cb, sb, cg, sg)), "angles not acute")
    k_sup = max(abs(k) for e in walls for p in e for k in p)
    ir = imrep(m_val, k_sup)
    den = to_q3(eval_scaled(d_poly, ir)[0])
    need(den > 0, "scale sign nonpositive")
    lo = max(to_q3(eval_scaled(l, ir)[0]).div(den) for l, _ in walls)
    hi = min(to_q3(eval_scaled(r, ir)[0]).div(den) for _, r in walls)
    need(lo < hi, "empty physical corridor")
    x0 = (lo + hi) * Q3(F(1, 2))
    p = (x0, Q3())
    vel = (Q3(), Q3(1))
    init = p
    vinit = vel
    last = w[0]
    normals = []
    total = Q3()
    path = []
    for k in range(1, 2 * m + 1):
        hits = []
        for s in range(3):
            if s == last:
                continue
            i0, i1 = ends(s)
            a, b = tri[i0], tri[i1]
            e = su(b, a)
            dv = det(vel, e)
            if dv == 0:
                continue
            t_hit = det(su(a, p), e).div(dv)
            f_hit = det(su(a, p), vel).div(dv)
            if t_hit > 0 and Q3() <= f_hit <= Q3(1):
                hits.append((t_hit, s, f_hit, e))
        need(len(hits) == 1 and Q3() < hits[0][2] < Q3(1), "ambiguous or corner hit")
        t_hit, s, _, e = hits[0]
        nxt_p = ad(p, sc(t_hit, vel))
        exp_s = w[k] if k <= m else w[2 * m - k]
        need(s == exp_s, "wrong physical wall")
        for vert in tri:
            bv = su(vert, p)
            tt = min(t_hit, max(Q3(), dot(bv, vel)))
            res = su(bv, sc(tt, vel))
            need(dot(res, res) > 0, "zero vertex clearance")
        mid = sc(Q3(F(1, 2)), ad(p, nxt_p))
        for h_idx in range(3):
            v0 = tri[h_idx]
            v1 = tri[(h_idx + 1) % 3]
            need(det(su(v1, v0), su(mid, v0)) > 0, "midflight not interior")
        proj = (Q3(2) * dot(vel, e)).div(dot(e, e))
        newvel = su(sc(proj, e), vel)
        need(dot(newvel, newvel) == Q3(1), "non-unit reflected speed")
        need(dot(newvel, e) == dot(vel, e) and det(newvel, e) == -det(vel, e), "bad specular law")
        if dot(vel, e) == 0:
            normals.append(k)
        if k < 2 * m:
            need((nxt_p, newvel) != (init, vinit), "premature phase return")
        path.append(nxt_p)
        total = total + t_hit
        p = nxt_p
        vel = newvel
        last = s
    need((p, vel) == (init, vinit) and normals == [m, 2 * m], "bad closure")
    unfolded_len = Q3(2) * to_q3(eval_scaled(walls[-1][0], ir)[1]).div(den)
    need(unfolded_len == total, "unfolded length mismatch")
    if cap is not None:
        need(total < Q3(cap), "length cap violated")
    if w == (2, 1, 0):
        need(total == Q3(4) * sa * ca, "F1 exact length mismatch")
    if w[-1] == w[0]:
        need(path[m - 1] != init, "coincident same-side feet")
    return 2 * m


def all_length_local_table():
    expected = {-1: (2, 0, 1), 0: (0, 1, 2), 1: (1, 2, 0), 2: (2, 0, 1)}
    b = ((0, -1), (1, 0), (0, 0))
    for d in range(-3, 5):
        up = ((d, 0), (d + 2, 0), (d + 1, 1))
        for left in (True, False):
            opp = up[1] if left else up[0]
            a = up[0] if left else up[1]
            j = min(a[0], up[2][0])
            other = su(ad(a, up[2]), opp)
            down = (a, up[2], other)
            cs = Counter((-x) % 3 for x, _ in up + down if 2 * x > 2 * j + 1)
            n = tuple(cs[t] for t in range(3))
            want = expected[j % 3]
            need(n == want, "right incidences mismatch")
            dg = su(sc(3, b[(-opp[0]) % 3]), (1, -1))
            need(dg == (n[2] - n[0], n[2] - n[1]), "local gradient identity mismatch")
    g_map = {j: (n[2] - n[0], n[2] - n[1]) for j, n in expected.items()}
    specs = [
        ((0,), (1, 0), 2),
        ((1,), (0, 1), -2),
        ((-1, 0), (0, 1), 1),
        ((0, 1), (1, -1), 1),
        ((1, 2), (1, 0), -1),
    ]
    for jset, func, hval in specs:
        need(all(dot(func, g_map[j]) == hval for j in jset) and hval != 0, "unbounded slab functional")


def run_core():
    all_length_local_table()
    seq_weak, seq_filt, ms = enumerate_words()
    phys_count = 0
    vtx_checks = 0
    for idx, row in enumerate(DATA):
        name, (u, v), word, xx, jj, g_exp, h_exp, cap, m0, k_bnd, n_exp = row
        w = tuple(int(ch) for ch in word)
        walls, d_poly, _, lo, hi, length, hor, forms, jet = jet_data(w, u, v)
        need((2 * lo[0], 2 * hi[0]) == xx and (lo[1], hi[1]) == jj, "jets " + name)
        need(length == h_exp and forms[-1] == g_exp, "form or limit " + name)
        q_idx, r_idx = divmod(idx, 2)
        need((q_idx, r_idx == 1) == (classify(g_exp), w[-1] == 2), "class " + name)
        need(2 * (len(w) - 1) == EXPECTED_MINIMA[idx], "bounce " + name)
        if name == "F2":
            e4 = tuple(jet(p)[:2] for p in walls[4])
            need(e4 == ((0, -9), (1, -9)), "F2 edge four")
        if name == "F6":
            need((11, 4) in [forms[k] for k in hor[:-1]], "F6 prefix")
        need(4 * max(abs(u), abs(v), abs(u + v)) < m0, "acute perturbation margin")
        n_conds, sup = tails(walls, d_poly, m0, k_bnd, cap)
        need(n_conds == n_exp and sup == k_bnd, "tail count or support " + name)
        for q_m in (m0, m0 + 1):
            segs = physical(w, u, v, walls, d_poly, q_m, cap)
            phys_count += segs
            vtx_checks += 3 * segs
    for name, (u, v), ww, x_lim, w_der in EXTRA:
        w = tuple(int(ch) for ch in ww)
        walls, d_poly, _, lo, hi, _, _, forms, _ = jet_data(w, u, v)
        need(2 * (len(w) - 1) == int(name[1:]), "extra period")
        need(2 * lo[0] == 2 * hi[0] == x_lim and hi[1] - lo[1] == w_der, "extra jet")
        need(classify(forms[-1]) == (0 if name == "E8" else 2) and w[-1] != 2, "extra class")
        segs = physical(w, u, v, walls, d_poly, 1000, None)
        phys_count += segs
        vtx_checks += 3 * segs
    need(phys_count == 264 and vtx_checks == 792, "segment or vertex check total")
    return (seq_weak, seq_filt, ms, phys_count, vtx_checks)


MUTANTS = [
    ("m01_filtered_total_98", "sum(seq_filt) == 98", "sum(seq_filt) == 97"),
    ("m02_weak_total_134", "sum(seq_weak) == 134", "sum(seq_weak) == 135"),
    ("m03_bad_prefix_21012", "f_vec == (4, 2)", "f_vec == (4, 3)"),
    ("m04_f6_raw_grad", "(10, 2), 8, 15, 200, 24, 307", "(10, 3), 8, 15, 200, 24, 307"),
    ("m05_f6_jet_bounds", "(-102, -48), (10, 2)", "(-102, -47), (10, 2)"),
    ("m06_class_minima", "EXPECTED_MINIMA = [4, 16, 12, 24, 16, 32]", "EXPECTED_MINIMA = [4, 16, 12, 24, 16, 30]"),
    ("m07_f6_k_bound", "200, 24, 307", "200, 23, 307"),
    ("m08_f6_length_cap", "(10, 2), 8, 15, 200", "(10, 2), 8, 13, 200"),
    ("m09_newton_zero_pos", 'need(sgn > 0, "Newton zero-order not positive")',
     'need(sgn < 0, "Newton zero-order not positive")'),
    ("m10_local_slab_id", "dg = su(sc(3, b[(-opp[0]) % 3]), (1, -1))",
     "dg = su(sc(3, b[(-opp[0]) % 3]), (1, 1))"),
    ("m11_unbounded_func", "((0, 1), (1, -1), 1),", "((0, 1), (1, -1), 2),"),
    ("m12_phys_vertex_clear", 'need(dot(res, res) > 0, "zero vertex clearance")',
     'need(dot(res, res) < 0, "zero vertex clearance")'),
    ("m13_same_side_distinct", 'need(path[m - 1] != init, "coincident same-side feet")',
     'need(path[m - 1] == init, "coincident same-side feet")'),
    ("m14_extra_e28_width", '("E28", (11, -4), "201020102010210", 1, 54),',
     '("E28", (11, -4), "201020102010210", 1, 52),'),
]


def run_mutants():
    src = open(__file__, "r", encoding="ascii").read()
    marker = chr(10) + "MUTANTS = ["
    pos = src.find(marker)
    need(pos > 0, "mutant table marker missing")
    head = src[:pos]
    tail = src[pos:]
    killed = 0
    env = dict(os.environ)
    env["PYTHONUTF8"] = "0"
    flags = ["-B", "-S"]
    if not __debug__:
        flags.append("-O")
    with tempfile.TemporaryDirectory() as tmp:
        for mid, old, new in MUTANTS:
            need(head.count(old) == 1, "mutant target not unique: " + mid)
            mut_src = head.replace(old, new, 1) + tail
            mpath = os.path.join(tmp, mid + ".py")
            open(mpath, "wb").write(mut_src.encode("ascii"))
            proc = subprocess.run(
                [sys.executable] + flags + [mpath, "--probe"],
                capture_output=True,
                env=env,
            )
            need(proc.returncode != 0, "mutant survived: " + mid)
            killed += 1
    need(killed == len(MUTANTS), "mutant kill count mismatch")
    return killed


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    args = sys.argv[1:]
    if "--probe" in args:
        run_core()
        print("PROBE_OK")
        return
    seq_weak, seq_filt, ms, phys_count, vtx_checks = run_core()
    killed = 0 if "--skip-mutants" in args else run_mutants()
    digest = hashlib.sha256(
        ("%s|%s|%s|%d|%d" % (seq_weak, seq_filt, ms, phys_count, vtx_checks)).encode("ascii")
    ).hexdigest()[:16]
    print("ICM2022_SCHWARTZ_CONJ511_VERIFIED")
    print("weak_134=%s" % (seq_weak,))
    print("filtered_98=%s" % (seq_filt,))
    print("six_class_minima=%s" % (ms,))
    print("physical_segments=%d vertex_checks=%d" % (phys_count, vtx_checks))
    print("mutants_killed=%d digest=%s" % (killed, digest))


if __name__ == "__main__":
    main()
