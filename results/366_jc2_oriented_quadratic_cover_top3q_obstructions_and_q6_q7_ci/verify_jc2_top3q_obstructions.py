"""Exact verifier for top-3q obstructions of the oriented quadratic cover equation.

Covers Theorems 1-5 and Appendix A in pure Python 3.9+ standard-library exact arithmetic
(integers, exact fractions, sparse Q-polynomials, reduced rational functions, quadratic
etale/field arithmetic, and packed 64-bit-lane finite-field normal-word elimination).
"""
import argparse
import ast
from collections import Counter
from fractions import Fraction as Q
import hashlib
from itertools import combinations
from math import comb, isqrt
import operator
from pathlib import Path
import subprocess
import sys
import tempfile


def ck(value, tag):
    if not value:
        raise ValueError(tag)


def comb0(a, b):
    return comb(a, b) if 0 <= b <= a else 0


def addpoly(dst, src, coeff, p):
    for k, v in src.items():
        dst[k] = (dst.get(k, 0) + coeff * v) % p


def prodpoly(dst, left, right, coeff, p):
    if coeff:
        for k, v in left.items():
            for j, b in right.items():
                z = k + j
                dst[z] = (dst.get(z, 0) + coeff * v * b) % p


def make_rows(q, weights, p, ell, stop):
    """Build F_p homogeneous syzygy rows R_{d+1}..R_{stop} in 7-bit packed monomials."""
    d, big_a = 2 * q + 1, 4 * q + 1
    rho = (big_a * ell + 3) % p
    ck((big_a * ell * ell + 6 * ell - 3) % p == 0 and rho and big_a % p, "model-root")
    u = [{} for _ in range(stop + 1)]
    u[0] = {0: 1}
    for j, wt in enumerate(weights):
        u[wt] = {1 << (7 * j): 1}

    def square(series):
        out = [{} for _ in series]
        for i, poly in enumerate(series):
            for j in range(min(i, stop - i) + 1):
                prodpoly(out[i + j], poly, series[j], 1 if i == j else 2, p)
        return out

    u2 = square(u)
    u4 = square(u2)
    f = [{} for _ in u]
    f[0] = {0: ell}
    b_poly = {}
    rows = {}
    for k in range(1, stop + 1):
        t = {}
        for i in range(max(1, k - d), (k >> 1) + 1):
            prodpoly(t, f[i], f[k - i], (k - big_a) * (1 if 2 * i == k else 2), p)
        for i in range(max(1, k - d), k + 1):
            prodpoly(t, u2[i], f[k - i], -6, p)
        addpoly(t, u4[k], 3, p)
        if k > d:
            prodpoly(t, b_poly, f[k - d], 1, p)
            prodpoly(t, b_poly, u2[k - d], -3, p)
        if k < d:
            inv_a = -pow((2 * (k - big_a) * ell - 6) % p, -1, p)
            f[k] = {m: (v * inv_a) % p for m, v in t.items() if v}
        elif k == d:
            inv_rho = -pow(rho, -1, p)
            b_poly = {m: (v * inv_rho) % p for m, v in t.items() if v}
            f[k] = {m: (-v) % p for m, v in b_poly.items()}
        else:
            rows[k] = {m: v for m, v in t.items() if v}
    return rows


class Lanes:
    """Simultaneous exact integer arithmetic with 64-bit lanes per F_p coordinate."""

    def __init__(self, p, n):
        self.p = p
        self.n = n
        self.ones = ((1 << (64 * n)) - 1) // ((1 << 64) - 1)
        self.inv = ((1 << 40) + p - 1) // p
        self.mask = self.ones * ((1 << 24) - 1)

    def reduced(self, x):
        return x - self.p * (((x * self.inv) >> 40) & self.mask)

    def mkbytes(self, x):
        return x.to_bytes(8 * self.n, "little")[::8]

    def pack(self, raw_bytes):
        buf = bytearray(8 * len(raw_bytes))
        buf[::8] = raw_bytes
        return int.from_bytes(buf, "little")


def lin(vec, images, n, lanes):
    if not vec:
        return 0
    if (vec & (vec - 1)) == 0 and (vec.bit_length() - 1) % 64 == 0:
        return images[(vec.bit_length() - 1) >> 6]
    coeffs = vec.to_bytes(n * 8, "little")[::8]
    return lanes.reduced(sum(c * img for c, img in zip(coeffs, images) if c and img))


def fullrank(q, weights, p, ell, stop, cap):
    """Normal-word graded elimination over F_p returning upper-bound spanning dimensions."""
    weights = tuple(weights)
    gens = make_rows(q, weights, p, ell, stop)
    dim = [1]
    bas = [[(len(weights), 0)]]
    maps = {}
    rels = {0: []}
    max_w = max(weights)
    for w in range(1, cap + 1):
        src = [bas[w - wt] if w >= wt else [] for wt in weights]
        offsets = []
        n = 0
        for j, srcj in enumerate(src):
            offsets.append(n)
            n += sum(a >= j for a, _ in srcj)
        lanes = Lanes(p, n)
        oldlens = [len(t) for t in src]
        limit = (3 + max([n, len(gens.get(w, {}))] + oldlens)) * (p - 1) ** 2
        ck(
            limit * lanes.inv < (1 << 64)
            and limit * p < (1 << 40)
            and limit < (p << 24),
            "packed-bound",
        )
        cand = []
        u_ops = [[] for _ in weights]
        for j, t in enumerate(src):
            for k, (a, b) in enumerate(t):
                if a >= j:
                    z = 1 << (64 * (offsets[j] + k))
                    cand.append((j, k))
                else:
                    earlier = maps[w - weights[a]][j][b]
                    if a == 0:
                        z = earlier
                    else:
                        z = lin(earlier, u_ops[a], len(src[a]), lanes)
                u_ops[j].append(z)

        def mul(j, x):
            if not x:
                return 0
            if j == 0:
                return x
            return lin(x, u_ops[j], oldlens[j], lanes)

        raw = []
        for i, wt in enumerate(weights):
            if w < wt:
                continue
            for j, t_idx, nu in rels[w - wt]:
                if i > j:
                    v_img = maps[w - weights[j]][i][t_idx]
                    raw.append(lanes.reduced(mul(i, nu) + (p - 1) * mul(j, v_img)))
        if w in gens:
            for_gen = 0
            for m, c in gens[w].items():
                letters = []
                for j in range(len(weights)):
                    letters.extend([j] * ((m >> (7 * j)) & 127))
                cur_w = 0
                val = 1
                for j in reversed(letters):
                    cur_w += weights[j]
                    if cur_w == w:
                        val = mul(j, val)
                    else:
                        val = lin(
                            val,
                            maps[cur_w][j],
                            dim[cur_w - weights[j]],
                            Lanes(p, dim[cur_w]),
                        )
                for_gen += c * val
            raw.append(lanes.reduced(for_gen))
        piv = {}
        for z in raw:
            while z:
                idx = (z.bit_length() - 1) >> 6
                shift = 64 * idx
                top = z >> shift
                z -= top << shift
                c = top % p
                if c and idx in piv:
                    z += c * piv[idx]
                elif c:
                    inv_neg = (-pow(c, -1, p)) % p
                    piv[idx] = lanes.reduced(lanes.reduced(z) * inv_neg)
                    break
        free = sorted(set(range(n)) - set(piv), key=lambda idx: -cand[idx][0])
        lanes2 = Lanes(p, len(free))
        convert = [0] * n
        for k, idx in enumerate(free):
            convert[idx] = 1 << (64 * k)
        for idx, z in sorted(piv.items()):
            convert[idx] = lin(z, convert, n, lanes2)
        take = operator.itemgetter(*free) if len(free) > 1 else None
        pv = [(idx, convert[idx]) for idx in piv]

        def cv(z):
            if not z:
                return 0
            if (z & (z - 1)) == 0 and (z.bit_length() - 1) % 64 == 0:
                return convert[(z.bit_length() - 1) >> 6]
            b_arr = lanes.mkbytes(z)
            if take is None:
                z0 = b_arr[free[0]] if free else 0
            else:
                z0 = lanes2.pack(bytes(take(b_arr)))
            return lanes2.reduced(z0 + sum(b_arr[idx] * img for idx, img in pv if b_arr[idx]))

        maps[w] = [[cv(v_img) for v_img in t_list] for t_list in u_ops]
        bas.append([cand[idx] for idx in free])
        dim.append(len(free))
        rels[w] = [(cand[idx][0], cand[idx][1], convert[idx]) for idx in piv]
        if w > max_w and w > stop:
            maps.pop(w - max_w - 1, None)
            rels.pop(w - max_w - 1, None)
        if w >= max_w and not any(dim[-max_w:]):
            break
    return dim


def koszul(q, cap):
    n = q - 1
    d = 2 * q + 1
    h = [1] + [0] * cap
    for i in range(1, n + 1):
        for j in range(i, cap + 1):
            h[j] += h[j - i]
        for j in range(cap, d + i - 1, -1):
            h[j] -= h[j - d - i]
    return h


def raw_macaulay_size(q, k):
    h = [1] + [0] * k
    for wt in range(1, q):
        for z in range(wt, k + 1):
            h[z] += h[z - wt]
    return sum(h[k - (2 * q + 1) - i] for i in range(1, q)), h[k]


class Poly:
    """Sparse exact Q-polynomials with 8-bit exponent lanes."""

    def __init__(self, a=0):
        if isinstance(a, Poly):
            self.a = a.a
        elif isinstance(a, dict):
            self.a = {k: v for k, v in a.items() if v}
        else:
            self.a = {0: Q(a)} if a else {}

    def __eq__(self, other):
        return self.a == Poly(other).a

    def __neg__(self):
        return Poly({k: -v for k, v in self.a.items()})

    def __add__(self, other):
        other = Poly(other)
        z = self.a.copy()
        for k, v in other.a.items():
            z[k] = z.get(k, 0) + v
        return Poly(z)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-Poly(other))

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        other = Poly(other)
        z = {}
        for k, v in self.a.items():
            for m, c in other.a.items():
                z[k + m] = z.get(k + m, 0) + v * c
        return Poly(z)

    __rmul__ = __mul__

    def __pow__(self, n):
        acc = Poly(1)
        for _ in range(n):
            acc = acc * self
        return acc

    def diff(self, j):
        step = 1 << (8 * j)
        return Poly(
            {
                k - step: v * ((k >> (8 * j)) & 255)
                for k, v in self.a.items()
                if (k >> (8 * j)) & 255
            }
        )


def sym(j):
    return Poly({1 << (8 * j): Q(1)})


def poly_divmod(a, b):
    a = Poly(a)
    b = Poly(b)
    ck(bool(b.a), "poly-divisor")
    quot = Poly()
    k = max(b.a)
    lc = b.a[k]
    while a.a and max(a.a) >= k:
        deg = max(a.a)
        term = Poly({deg - k: Q(a.a[deg], lc)})
        a = a - term * b
        quot = quot + term
    return quot, a


class RF:
    """Reduced univariate rational functions in Q(h)."""

    def __init__(self, a, b=1):
        if isinstance(a, RF):
            self.a, self.b = a.a, a.b
            return
        a, b = Poly(a), Poly(b)
        u, v = a, b
        while v.a:
            u, v = v, poly_divmod(u, v)[1]
        denom = poly_divmod(b, u)[0]
        lc = denom.a[max(denom.a)]
        self.a = poly_divmod(a, u)[0] * Q(1, lc)
        self.b = denom * Q(1, lc)

    def __add__(self, other):
        other = RF(other)
        return RF(self.a * other.b + other.a * self.b, self.b * other.b)

    __radd__ = __add__

    def __neg__(self):
        return RF(-self.a, self.b)

    def __sub__(self, other):
        return self + (-RF(other))

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        other = RF(other)
        return RF(self.a * other.a, self.b * other.b)

    __rmul__ = __mul__

    def __pow__(self, n):
        return RF(self.a ** n, self.b ** n)

    def __eq__(self, other):
        other = RF(other)
        return self.a * other.b == self.b * other.a

    def inverse(self):
        return RF(self.b, self.a)


class Quad:
    """Exact quadratic algebra Q[sqrt(m)] with exact inversion."""

    def __init__(self, m, a=0, b=0):
        self.m = m
        self.a = Q(a)
        self.b = Q(b)

    def cast(self, x):
        if isinstance(x, Quad):
            ck(self.m == x.m, "quad-base")
            return x
        return Quad(self.m, x)

    def __neg__(self):
        return Quad(self.m, -self.a, -self.b)

    def __add__(self, x):
        x = self.cast(x)
        return Quad(self.m, self.a + x.a, self.b + x.b)

    __radd__ = __add__

    def __sub__(self, x):
        return self + (-self.cast(x))

    def __rsub__(self, x):
        return x + (-self)

    def __mul__(self, x):
        x = self.cast(x)
        return Quad(
            self.m,
            self.a * x.a + self.m * self.b * x.b,
            self.a * x.b + x.a * self.b,
        )

    __rmul__ = __mul__

    def __pow__(self, n):
        acc = self.cast(1)
        for _ in range(n):
            acc = acc * self
        return acc

    def __eq__(self, x):
        x = self.cast(x)
        return (self.a, self.b) == (x.a, x.b)

    def inverse(self):
        det = self.a ** 2 - self.m * self.b ** 2
        return Quad(self.m, Q(self.a, det), Q(-self.b, det))


def inv(x):
    return x.inverse() if hasattr(x, "inverse") else Q(1, x)


def dictionary_checks():
    w, s, u_var, u_d, c_var, z_var, l_var, l_d = map(sym, range(8))
    f_var, f_d, d_var, d_d, b_var, x_var, z_fib = map(sym, range(8, 15))
    poly_p = s * w ** 3 + l_var * w ** 2 + f_var * w + d_var
    poly_q = s * w ** 2 + c_var
    p_s = w ** 3 + l_d * w ** 2 + f_d * w + d_d
    q_s = w ** 2 + z_var
    bracket = (
        poly_p.diff(0) * (q_s - u_d * poly_q.diff(0))
        - (p_s - u_d * poly_p.diff(0)) * poly_q.diff(0)
    )
    expected_b = (
        s * w ** 4
        + (2 * l_var - 2 * s * l_d) * w ** 3
        + (f_var - 2 * s * f_d + 3 * s * z_var) * w ** 2
        + (2 * l_var * z_var - 2 * s * d_d) * w
        + f_var * z_var
    )
    ck(bracket == expected_b, "dictionary-bracket")
    rhs = s * (w + u_var) ** 4 - b_var * (w + u_var) ** 2 - 1
    eq2 = f_var - 2 * s * f_d + 3 * s * z_var - 6 * s * u_var ** 2 + b_var
    eq0 = f_var * z_var - s * u_var ** 4 + b_var * u_var ** 2 + 1
    big_e = (
        f_var * (f_var - 2 * s * f_d)
        - 6 * s * u_var ** 2 * f_var
        + b_var * f_var
        + 3 * s ** 2 * u_var ** 4
        - 3 * b_var * s * u_var ** 2
        - 3 * s
    )
    rows_diff = (
        w ** 3 * (2 * l_var - 2 * s * l_d - 4 * s * u_var)
        + w ** 2 * eq2
        + w * (2 * l_var * z_var - 2 * s * d_d - 4 * s * u_var ** 3 + 2 * b_var * u_var)
        + eq0
    )
    ck(bracket - rhs == rows_diff, "dictionary-rows")
    ck(f_var * eq2 - 3 * s * eq0 == big_e, "dictionary-eliminate")
    q_one = -2 * s * u_var
    poly_pp2 = l_var - 3 * s * u_var
    poly_pp1 = f_var - 2 * l_var * u_var + 3 * s * u_var ** 2
    ck(s * poly_pp1 - q_one * poly_pp2 + Q(3, 4) * q_one ** 2 == s * f_var, "vgg-dictionary")
    aux = s * f_var
    vgg = (
        6 * (aux - Q(1, 4) * q_one ** 2 + Q(1, 6) * b_var * s) ** 2
        - 4 * s * aux * (f_var + s * f_d)
        - 6 * (Q(1, 6) * b_var * s) ** 2
        - b_var * s * q_one ** 2
        - 6 * s ** 3
    )
    ck(vgg == 2 * s ** 2 * big_e, "vgg-equation")
    a_c, e_c, c_c = s, u_var, c_var
    s_fib = 2 * a_c * x_var + e_c
    delta = e_c ** 2 - 4 * a_c * (c_c - z_fib)
    ck(s_fib ** 2 - delta == 4 * a_c * (a_c * x_var ** 2 + e_c * x_var + c_c - z_fib),
       "fiber-discriminant")
    # Algebraic check of 2*S*d/dy(R*S) = 2*Delta*R_y + Delta_y*R using S^2=Delta, 2*S*S_y=Delta_y.
    r_sym, r_y, s_y, d_y, s_sq = u_d, l_d, f_d, d_d, l_var
    lhs_ode = 2 * s_sq * r_y + d_y * r_sym
    rhs_ode = 2 * (s_sq * r_y + r_sym * (Q(1, 2) * d_y))
    ck(lhs_ode == rhs_ode and 2 * s_sq * (2 * s_y) == 4 * s_sq * s_y, "fiber-ode")
    q_sym, t_sym = u_var, w
    d_sym = 2 * q_sym + 1
    ck(
        2 * (d_sym + t_sym) - (d_sym + d_sym + t_sym) == t_sym
        and 2 * d_sym - (d_sym + d_sym - t_sym) == t_sym
        and 2 * (d_sym + t_sym) - 2 * d_sym == 2 * t_sym
        and 2 * d_sym - 2 * (d_sym - t_sym) == 2 * t_sym,
        "degree-gaps",
    )
    a_sym = 4 * q_sym + 1
    k_sym = l_var
    ck(1 - (2 * d_sym - k_sym) == k_sym - a_sym and 2 * (a_sym - d_sym) + 1 == a_sym,
       "reverse-pivot")
    ck(
        36 * a_sym - 72 * (a_sym - k_sym) - 12 * (a_sym - k_sym) ** 2
        == -12 * ((4 * q_sym + 4 - k_sym) ** 2 - 12 * (q_sym + 1)),
        "etale-norm",
    )
    ck((2 * q_sym + 4) ** 2 - 12 * (q_sym + 1) == 4 * (q_sym ** 2 + q_sym + 1), "norm-bound")
    m_sym = w
    qs = 3 * m_sym ** 2 - 1
    ck(
        6 * m_sym * (2 * m_sym - 1) - 3 * qs == 3 * (m_sym - 1) ** 2
        and 6 * m_sym * (2 * m_sym + 1) - 2 * (2 * qs + 1) == 6 * m_sym + 2,
        "split-corridor",
    )


def cubic_checks():
    h, r = sym(0), sym(1)
    big_a = Q(1, 3) * (h * h - 9)
    d1 = -h * h - 3 * h + 3 * r
    d2 = -h * h - 3 * h + 6 * r
    tn = -6 * h
    en = -3 * (
        h ** 5
        + 6 * h ** 4
        - 6 * h ** 3 * r
        + 9 * h ** 3
        - 18 * h * h * r
        + 27 * h * r * r
        + 54 * r * r
    )
    ck(2 * tn * d1 + 12 * h * d1 == 0, "cubic-linear")
    ck(
        2 * en
        + (2 * r - big_a) * tn ** 2 * (3 + h)
        - 12 * tn * d1 * (3 + h)
        - 18 * d1 ** 2
        + 18 * (3 + h) * d1 ** 2
        == 0,
        "cubic-quadratic",
    )
    num = 2 * (3 * r - big_a) * tn * en - 12 * en * d1 - 6 * tn * d1 ** 2 * d2 + 12 * d1 ** 3 * d2
    ck(num == 648 * r ** 3 * ((h + 3) ** 2 + 3 * r), "cubic-identity")


def jet(n_deg, r, big_a, ell):
    y = [ell]
    piv = []
    rem = []
    for j in range(1, n_deg + 1):
        a = 2 * (j * r - big_a) * ell - 6
        v = (j * r - big_a) * sum(y[i] * y[j - i] for i in range(1, j))
        v -= 6 * sum(comb(2, k) * y[j - k] for k in range(1, min(2, j) + 1))
        v += 3 * comb0(4, j)
        piv.append(a)
        rem.append(v)
        if j < n_deg:
            y.append(-v * inv(a))
    return y, piv, rem


def polynomial(coeffs, h):
    acc = 0
    for c in coeffs:
        acc = acc * h + c
    return acc


QUINT = (323, 5688, 39056, 132096, 222912, 152064)


def quart(h):
    return -3 * h ** 2 * polynomial(QUINT, h) * inv((h + 4) ** 2 * (5 * h + 24) * (7 * h + 24) ** 4)


def binrat(a, n):
    v = Q(1)
    for i in range(n):
        v *= Q(a - i, i + 1)
    return v


def gcoef(n, c):
    return sum(binrat(Q(3, 2), k) * binrat(Q(1, 2), n - k) * c ** (n - k) for k in range(n + 1))


def generic_check(n_deg):
    h = RF(sym(0))
    r = h ** 2 * Q(1, 6 * n_deg)
    big_a = h ** 2 * Q(1, 3) - 3
    _, aa, cc = jet(n_deg, r, big_a, 3 * inv(3 + h))
    ck(
        all(aa[j - 1] == (-6 * h - (2 - Q(j, n_deg)) * h * h) * inv(h + 3)
            for j in range(1, n_deg + 1)),
        "generic-pivots",
    )
    y_n = -cc[-1] * inv(aa[-1])
    y0 = y_n.b.a.get(0, 0)
    ck(
        y0 != 0
        and y_n.a.a.get(0, 0) == 0
        and Q(y_n.a.a.get(1, 0), y0) == -Q(1, 3) * gcoef(n_deg, 1 - Q(2, n_deg)),
        "generic-leading",
    )
    if n_deg == 4:
        ck(cc[-1] == quart(h), "quart-rational")
    return cc[-1]


def physical(q, r, ell, stop):
    """Independent T-coordinate extraction on an axial input with r > 1 and r not dividing d."""
    cap = 2 * q + 1
    big_a = 4 * q + 1
    y = {0: ell}
    ck(r > 1 and cap % r != 0, "physical-sector")

    def resid(k):
        ff = sum(a * y.get(k - i, 0) for i, a in y.items())
        uf = y.get(k, 0) + 2 * y.get(k - r, 0) + y.get(k - 2 * r, 0)
        u4 = comb0(4, k // r) if k % r == 0 else 0
        return (k - big_a) * ff - 6 * uf + 3 * u4

    for k in range(r, cap + 1, r):
        t0 = resid(k)
        y[k] = 1
        delta = resid(k) - t0
        y[k] = -t0 * inv(delta)
        ck(resid(k) == 0, "physical-residual")
    return resid(stop)


def fixed_slope_checks():
    h, x, b_s, c_s = map(sym, range(4))
    ck(-3 * b_s ** 3 + 9 * c_s * x * b_s ** 2 - 9 * c_s ** 2 * x * x * b_s + 3 * c_s ** 3 * x ** 3
       == 3 * (c_s * x - b_s) ** 3, "g-third")
    big_w, big_v, v_z, w_z = map(sym, range(4, 8))
    big_y = big_w + h * big_v
    ck(
        (Q(1, 3) * h * h - 3) * big_y ** 2 + 6 * big_w * big_y - 3 * big_w ** 2
        == h * h * (Q(1, 3) * big_y ** 2 - 3 * big_v ** 2),
        "bivariate-cancellation",
    )
    ck((big_y ** 2).diff(4) * w_z + (big_y ** 2).diff(5) * v_z == 2 * big_y * (w_z + h * v_z),
       "bivariate-derivative")
    for n_deg in range(3, 33):
        c_val = 1 - Q(2, n_deg)
        kk = n_deg - 3
        terms = [
            binrat(Q(-3, 2), i) * binrat(Q(-5, 2), kk - i) * c_val ** (kk - i)
            for i in range(kk + 1)
        ]
        g_val = gcoef(n_deg, c_val)
        ck(
            all(term * (-1) ** kk > 0 for term in terms)
            and g_val * (-1) ** n_deg > 0
            and n_deg * (n_deg - 1) * (n_deg - 2) * g_val == Q(3, 8) * (c_val - 1) ** 3 * sum(terms),
            "g-sign",
        )
    for n_deg in (3, 4, 5, 6):
        generic_check(n_deg)
    ck(
        -polynomial(QUINT, -6 - x) == polynomial((323, 4002, 18824, 39984, 34416, 6048), x),
        "quint-shift",
    )
    ck(
        [polynomial(QUINT, k) for k in (Q(-4), Q(-24, 5), Q(-24, 7))]
        == [-256, Q(8460288, 3125), Q(-8930304, 16807)],
        "quint-poles",
    )
    for q in range(3, 102, 2):
        m = 12 * (q + 1)
        r = (q + 1) // 2
        big_a = 4 * q + 1
        for sign in (-1, 1):
            h_val = Q(sign * isqrt(m)) if isqrt(m) ** 2 == m else Quad(m, 0, sign)
            ell = 3 * inv(h_val + 3)
            c4 = jet(4, r, big_a, ell)[2][-1]
            ck(c4 == quart(h_val) and c4 == physical(q, r, ell, 2 * q + 2) and c4 != 0,
               "quart-branches")
    _, a_six, c_six = jet(6, 6, 45, Q(-1, 3))
    ck(a_six == [20, 16, 12, 8, 4, 0], "sixth-pivot")
    ck(
        c_six == [16, Q(212, 25), Q(33, 125), Q(-1941, 10000), Q(1467, 20000), Q(150093, 4000000)],
        "sixth-obstruction",
    )
    for sign in (-1, 1):
        h_val = Quad(84, 0, sign)
        r = 5
        c3 = jet(3, r, 25, 3 * inv(h_val + 3))[2][-1]
        d1 = -h_val ** 2 - 3 * h_val + 3 * r
        d2 = d1 + 3 * r
        ck(
            c3 == 648 * r ** 3 * ((h_val + 3) ** 2 + 3 * r) * inv(d1 ** 3 * d2)
            and c3 != 0
            and physical(6, r, 3 * inv(h_val + 3), 14) == 0
            and physical(6, r, 3 * inv(h_val + 3), 15) == c3,
            "q6-example",
        )
    rows = make_rows(7, [4, 5], 47, 5, 16)
    ck(set(rows[16]) == {4} and rows[16][4] != 0 and 16 % 5 != 0, "proper-face")
    ck((2 * 7 + 2) // 4 == 4 and 3 * 5 < 16, "band-sharp")


def is_prime(p):
    return p > 1 and all(p % i for i in range(2, isqrt(p) + 1))


def good_prime(q, p, ell):
    big_a = 4 * q + 1
    return (
        is_prime(p)
        and big_a % p
        and (big_a * ell + 3) % p
        and (big_a * ell ** 2 + 6 * ell - 3) % p == 0
        and all((2 * (k - big_a) * ell - 6) % p for k in range(1, 2 * q + 1))
    )


def axis_scalar(q, p, ell):
    """Scalar recursion for R_{2q+2}(1) on u = 1 + T (mod p when p > 0, else exact Q)."""
    d = 2 * q + 1
    big_a = 2 * d - 1
    y = [ell]
    b_val = 0
    for k in range(1, d + 2):
        f2 = sum(y[i] * y[k - i] for i in range(1, k))
        u2f = 2 * y[k - 1] + (y[k - 2] if k >= 2 else 0)
        t = (k - big_a) * f2 - 6 * u2f + 3 * comb0(4, k)
        if k > d:
            res = t + b_val * (y[k - d] - 3 * comb0(2, k - d))
            return res % p if p else res
        a = 2 * (k - big_a) * ell - 6 if k < d else -(big_a * ell + 3)
        v = (-t * pow(a, -1, p)) % p if p else -t * Q(1, a)
        y.append(v)
        if k == d:
            b_val = -v
    raise ValueError("axis-unreachable")


# Complete frozen table of all 84 minimal good-prime punctured v_1-axis witnesses (2 <= q <= 80).
EXPECTED_AXIS_WITNESSES = (
    (2, 1, 11, 4, 4), (2, -1, 7, 6, 5), (3, 0, 11, 5, 4), (4, 0, 43, 6, 33),
    (5, 0, 23, 5, 19), (6, 0, 17, 15, 4), (7, 0, 43, 32, 21), (8, 0, 23, 7, 5),
    (9, 0, 71, 17, 22), (10, 0, 31, 23, 18), (11, 1, 31, 25, 27), (11, -1, 37, 12, 8),
    (12, 0, 41, 2, 8), (13, 0, 47, 29, 16), (14, 0, 59, 7, 47), (15, 0, 37, 28, 36),
    (16, 0, 41, 31, 15), (17, 0, 47, 9, 17), (18, 0, 61, 39, 35), (19, 0, 43, 38, 23),
    (20, 0, 47, 43, 27), (21, 0, 59, 37, 3), (22, 0, 53, 34, 5), (23, 0, 79, 9, 67),
    (24, 0, 59, 11, 4), (25, 0, 83, 11, 1), (26, 1, 67, 48, 54), (26, -1, 97, 58, 74),
    (27, 0, 79, 17, 28), (28, 0, 79, 73, 8), (29, 0, 71, 25, 44), (30, 0, 103, 4, 26),
    (31, 0, 71, 33, 51), (32, 0, 89, 14, 62), (33, 0, 113, 26, 69), (34, 0, 97, 64, 15),
    (35, 0, 83, 13, 2), (36, 0, 79, 24, 75), (37, 0, 101, 9, 64), (38, 0, 103, 40, 97),
    (39, 0, 103, 58, 24), (40, 0, 149, 20, 21), (41, 0, 103, 57, 14), (42, 0, 97, 81, 11),
    (43, 0, 101, 17, 80), (44, 0, 113, 80, 77), (45, 0, 127, 20, 106), (46, 0, 157, 76, 49),
    (47, 1, 109, 97, 40), (47, -1, 173, 74, 8), (48, 0, 157, 41, 77), (49, 0, 167, 4, 159),
    (50, 0, 151, 35, 124), (51, 0, 137, 27, 73), (52, 0, 139, 90, 54), (53, 0, 127, 55, 15),
    (54, 0, 131, 116, 84), (55, 0, 139, 58, 11), (56, 0, 137, 72, 54), (57, 0, 197, 171, 187),
    (58, 0, 139, 98, 78), (59, 0, 131, 31, 32), (60, 0, 211, 139, 9), (61, 0, 137, 113, 31),
    (62, 0, 163, 139, 37), (63, 0, 157, 115, 96), (64, 0, 167, 58, 138), (65, 0, 163, 12, 82),
    (66, 0, 157, 134, 16), (67, 0, 157, 69, 73), (68, 0, 199, 36, 146), (69, 0, 173, 82, 149),
    (70, 0, 199, 6, 112), (71, 0, 193, 118, 178), (72, 0, 181, 59, 120), (73, 0, 199, 56, 176),
    (74, 1, 167, 76, 13), (74, -1, 271, 30, 55), (75, 0, 199, 104, 19), (76, 0, 167, 132, 67),
    (77, 0, 163, 105, 67), (78, 0, 173, 73, 128), (79, 0, 173, 65, 70), (80, 0, 179, 19, 61),
)

AXES_EXPECTED_SHA256 = "ed4edaf6683d17a080ffb4e16f15d618bf4e21049afee4eeb53435f288737cb8"

EXTRA_AXIS_SAMPLES = {
    2: [(11, 4, 4), (173, 58, 64), (11, 10, 5), (173, 172, 12)],
    3: [(23, 9, 16)],
    6: [(47, 8, 15)],
    7: [(43, 32, 21), (47, 5, 4)],
    11: [(37, 15, 20), (103, 62, 83), (37, 12, 8), (103, 34, 77)],
    26: [(131, 75, 121), (131, 26, 8)],
    47: [(223, 124, 56), (223, 191, 95)],
    74: [(331, 301, 46), (331, 147, 254)],
    80: [(179, 19, 61)],
}


def axis_witness_checks(emit=True):
    rows = []
    for q in range(2, 81):
        sq = isqrt(3 * (q + 1))
        split = sq * sq == 3 * (q + 1)
        for sign in ([1, -1] if split else [0]):
            found = False
            for p in range(3, 2000, 2):
                if not is_prime(p):
                    continue
                for ell in range(p):
                    if sign and ((4 * q + 1) * ell + 3 - 2 * sign * sq) % p:
                        continue
                    if not good_prime(q, p, ell):
                        continue
                    res = axis_scalar(q, p, ell)
                    if res:
                        rows.append((q, sign, p, ell, res))
                        found = True
                        break
                if found:
                    break
            ck(found, "axis-exists")
    ck(len(rows) == 84 and sum(s != 0 for _, s, _, _, _ in rows) == 10, "axis-count")
    ck(tuple(rows) == EXPECTED_AXIS_WITNESSES, "axis-table")
    for q, sign, p, ell, res in EXPECTED_AXIS_WITNESSES:
        ck(good_prime(q, p, ell) and res != 0 and axis_scalar(q, p, ell) == res, "axis-recheck")
        if sign:
            sq = isqrt(3 * (q + 1))
            ck(((4 * q + 1) * ell + 3 - 2 * sign * sq) % p == 0, "axis-branch")
    for q, entries in EXTRA_AXIS_SAMPLES.items():
        sq = isqrt(3 * (q + 1))
        split = sq * sq == 3 * (q + 1)
        for idx, (p, ell, res) in enumerate(entries):
            if split:
                sign = 1 if idx < len(entries) // 2 else -1
                ck(((4 * q + 1) * ell + 3 - 2 * sq * sign) % p == 0, "printed-branch")
            ck(good_prime(q, p, ell) and axis_scalar(q, p, ell) == res, "axis-sample")
    ck(
        [axis_scalar(2, 0, x) for x in (Q(1, 3), Q(-1))]
        == [Q(-48281373, 9655027600), Q(-1416, 15625)],
        "axis-exact",
    )
    payload = "AXES q:sign:p:ell:residue " + ";".join(":".join(map(str, r)) for r in rows) + "\n"
    sha = hashlib.sha256(payload.encode("ascii")).hexdigest()
    ck(sha == AXES_EXPECTED_SHA256, "axis-sha256")
    if emit:
        print("AXES_84: count=84 irred=74 split=10 q=2..80 sha256=" + sha, flush=True)
    return rows


def dense_macaulay(q, weights, p, ell, cap):
    gens = make_rows(q, weights, p, ell, 3 * q)
    mon = [[0]] + [[] for _ in range(cap)]
    for i, wt in enumerate(weights):
        step = 1 << (7 * i)
        for k in range(wt, cap + 1):
            mon[k] += [m + step for m in mon[k - wt]]
    dims = []
    for k, mm in enumerate(mon):
        idx_map = {m: i for i, m in enumerate(mm)}
        piv = {}
        for deg, row in gens.items():
            if deg > k:
                continue
            for t in mon[k - deg]:
                vec = {idx_map[t + m]: c for m, c in row.items()}
                while vec:
                    lead = max(vec)
                    coeff = vec[lead]
                    if lead not in piv:
                        inv_c = pow(coeff, -1, p)
                        piv[lead] = {j: (b * inv_c) % p for j, b in vec.items()}
                        break
                    for j, b in piv[lead].items():
                        vec[j] = (vec.get(j, 0) - coeff * b) % p
                        if vec[j] == 0:
                            del vec[j]
        dims.append(len(mm) - len(piv))
    return dims


def scalar_eval(q, weights, coords, p, ell, stop):
    d, big_a = 2 * q + 1, 4 * q + 1
    f = [ell] + [0] * stop
    u = [1] + [0] * stop
    for wt, val in zip(weights, coords):
        u[wt] = val

    def conv(x, y, k):
        return sum(x[j] * y[k - j] for j in range(k + 1)) % p

    u2 = [conv(u, u, k) for k in range(stop + 1)]
    u4 = [conv(u2, u2, k) for k in range(stop + 1)]
    b_val = 0

    def resid(k):
        val = (k - big_a) * conv(f, f, k) - 6 * conv(u2, f, k) + 3 * u4[k]
        if k >= d:
            val += b_val * (f[k - d] - 3 * u2[k - d])
        return val % p

    for k in range(1, d + 1):
        t0 = resid(k)
        f[k] = 1
        if k == d:
            b_val = -1
        slope = (resid(k) - t0) % p
        f[k] = (-t0 * pow(slope, -1, p)) % p
        if k == d:
            b_val = -f[k]
        ck(resid(k) == 0, "scalar-root")
    return {k: resid(k) for k in range(d + 1, stop + 1)}


def generator_checks():
    cases = [
        (3, 23, 9),
        (6, 47, 8),
        (7, 47, 5),
        (8, 59, 14),
        (11, 103, 62),
        (11, 103, 34),
    ]
    for q, p, ell in cases:
        ck(good_prime(q, p, ell), "generator-good-prime")
        weights = tuple(range(1, q))
        rows = make_rows(q, weights, p, ell, 3 * q)
        for offset in range(3):
            coords = [j * j + 1 + offset * (j + 3) for j in weights]
            truth = scalar_eval(q, weights, coords, p, ell, 3 * q)
            for k, row in rows.items():
                acc = 0
                for m, coeff in row.items():
                    term = coeff
                    for j, v in enumerate(coords):
                        term = (term * pow(v, (m >> (7 * j)) & 127, p)) % p
                    acc += term
                ck(acc % p == truth[k], "generator-agreement")


def border_checks():
    for weights in ((1, 2, 3), (1, 3), (2, 3)):
        q, p, ell = 4, 43, 6
        h = fullrank(q, weights, p, ell, 12, 30)
        ck(dense_macaulay(q, weights, p, ell, len(h) - 1) == h, "border-dense")


def small_ci_checks():
    for q, p, ell in ((3, 23, 9), (4, 43, 6), (5, 23, 5)):
        cap = (q - 1) * (2 * q + 2)
        weights = tuple(range(1, q))
        h = fullrank(q, weights, p, ell, 3 * q, cap)
        if h != koszul(q, cap):
            for cand_p in range(p + 1, 200):
                if not is_prime(cand_p):
                    continue
                for cand_ell in range(cand_p):
                    if good_prime(q, cand_p, cand_ell):
                        h = fullrank(q, weights, cand_p, cand_ell, 3 * q, cap)
                        if h == koszul(q, cap):
                            p, ell = cand_p, cand_ell
                            break
                if h == koszul(q, cap):
                    break
        ck(h == koszul(q, cap), "small-hilbert")
        top_deg = (q - 1) * (2 * q + 1)
        mon_cnt = raw_macaulay_size(q, top_deg)[1]
        ck((mon_cnt - 1, mon_cnt) == {3: (7, 8), 4: (74, 75), 5: (815, 816)}[q], "small-ranks")
        if q == 4:
            ck(dense_macaulay(q, weights, p, ell, cap) == h, "dense-full")
    w_sub = (2, 4, 5)
    h_sub = fullrank(6, w_sub, 47, 8, 18, 35)
    ck(dense_macaulay(6, w_sub, 47, 8, len(h_sub) - 1) == h_sub, "dense-slice")


def run_full_ci(q):
    p, ell, cap = {6: (47, 8, 70), 7: (47, 5, 96)}[q]
    ck(good_prime(q, p, ell), "full-good-prime-" + str(q))
    h = fullrank(q, range(1, q), p, ell, 3 * q, cap)
    ck(h == koszul(q, cap), "full-hilbert-" + str(q))
    peak = max(h)
    peak_w = h.index(peak)
    h_sha = hashlib.sha256(",".join(map(str, h)).encode("ascii")).hexdigest()
    print(
        "FULL_CI q=%d p=%d ell=%d layers=%d length=%d peak=%d@%d tail=%s sha256=%s"
        % (q, p, ell, len(h), sum(h), peak, peak_w, h[-8:], h_sha),
        flush=True,
    )
    return h


def slice_checks():
    ck(good_prime(8, 59, 14), "q8-good-prime")
    for weights, stop, start, data in (
        (tuple(range(2, 8)), 24, 60, [149, 122, 92, 62, 31]),
        (tuple(range(2, 8)), 32, 46, None),
        (tuple(range(1, 6)), 32, 42, None),
    ):
        h = fullrank(8, weights, 59, 14, stop, start + max(weights) - 1)
        ck(len(h) == start + max(weights) and h[start:] == [0] * max(weights), "q8-hyper")
        if data is not None:
            ck(h[55:60] == data and max(h) == 322, "q8-spans")
    dist8 = Counter()
    for weights in combinations(range(1, 8), 5):
        h = fullrank(8, weights, 59, 14, 24, 56)
        ck(h[-max(weights):] == [0] * max(weights), "five-var")
        dist8[len(h) - max(weights)] += 1
    ck(dict(dist8) == {44: 1, 45: 1, 46: 4, 47: 6, 48: 5, 49: 3, 50: 1}, "q8-hist")
    print(
        "Q8_SLICES: v1_zero_top24_empty=60..66 peak=322 ext_v1_zero=46..52 "
        "ext_1to5=42..46 five_var=21/21 hist=" + str(dict(sorted(dist8.items()))),
        flush=True,
    )
    q11_expected = {
        62: {
            38: 4, 39: 5, 40: 5, 41: 41, 42: 14, 43: 47, 44: 18,
            45: 43, 46: 18, 47: 8, 48: 2, 55: 1, 57: 2, 59: 2,
        },
        34: {
            38: 4, 39: 5, 40: 6, 41: 40, 42: 14, 43: 47, 44: 18,
            45: 43, 46: 18, 47: 8, 48: 2, 55: 1, 57: 2, 59: 2,
        },
    }
    for ell, sign in ((62, 1), (34, -1)):
        ck(good_prime(11, 103, ell) and (45 * ell + 3 - 12 * sign) % 103 == 0, "q11-branch")
        counts = Counter()
        for weights in combinations(range(1, 11), 4):
            h = fullrank(11, weights, 103, ell, 33, 68)
            ck(h[-max(weights):] == [0] * max(weights), "four-var")
            counts[len(h) - max(weights)] += 1
        ck((min(counts), max(counts), sum(counts.values())) == (38, 59, 210), "q11-hist")
        ck(dict(counts) == q11_expected[ell], "q11-hist-exact")
        print(
            "Q11_SLICES: sign=%+d ell=%d four_var=210/210 range=38..59 c40=%d c41=%d"
            % (sign, ell, counts[40], counts[41]),
            flush=True,
        )


def check_syntax(path):
    raw = Path(path).read_bytes()
    ck(raw.isascii() and b"\r" not in raw and raw.endswith(b"\n"), "ascii-lf")
    txt = raw.decode("ascii")
    lines = txt.splitlines()
    ck(not (lines and lines[0].startswith("#!")), "no-shebang")
    ck(all(len(line) <= 115 for line in lines), "line-width")
    tree = ast.parse(txt, filename=str(path), feature_version=(3, 9))
    for node in ast.walk(tree):
        ck(not isinstance(node, ast.Div), "no-ast-div")
        ck(not isinstance(node, ast.Assert), "no-ast-assert")
        ck(not (isinstance(node, ast.Constant) and isinstance(node.value, float)), "no-float-lit")


def run_default_suite():
    dictionary_checks()
    cubic_checks()
    fixed_slope_checks()
    ck(
        raw_macaulay_size(8, 120) == (3980022, 1579883)
        and raw_macaulay_size(11, 231) == (13457336406, 3846692681),
        "raw-sizes",
    )
    generator_checks()
    border_checks()
    small_ci_checks()
    print(
        "CORE_THEOREMS: dict=OK thm1_norm=OK thm2_cubic=OK thm3_N3to6_odd50=OK "
        "small_ci_q3to5=OK dense_cross=OK",
        flush=True,
    )
    axis_witness_checks(emit=True)
    run_full_ci(6)
    slice_checks()
    print("ALL_DEFAULT_CHECKS_PASS", flush=True)


def run_mutations():
    src_path = Path(__file__)
    marker = chr(10) + "# MUTATION SPECIFICATIONS" + chr(10)
    head, tail = src_path.read_bytes().decode("ascii").split(marker)
    ledger = []
    with tempfile.TemporaryDirectory() as dest:
        for idx, (old, new, unit, expected) in enumerate(MUTANTS, 1):
            ck(head.count(old) == 1, "mutation-site-" + str(idx))
            mutated = head.replace(old, new, 1) + marker + tail
            m_path = Path(dest).joinpath("mut_%02d.py" % idx)
            m_path.write_bytes(mutated.encode("ascii"))
            check_syntax(m_path)
            for mode in ([], ["-O"]):
                proc = subprocess.run(
                    [sys.executable, "-B", "-S"] + mode + [str(m_path), "--unit", unit],
                    capture_output=True,
                    text=True,
                )
                ck(
                    proc.returncode == 3 and proc.stderr.strip() == "REJECT " + expected,
                    "mutant-%d-%s-%s-rc%d" % (idx, unit, expected, proc.returncode),
                )
            ledger.append("%02d:%s:%s:2/2" % (idx, unit, expected))
    sha = hashlib.sha256(("\n".join(ledger) + "\n").encode("ascii")).hexdigest()
    print(
        "MUTATIONS: %d/%d physical source mutants killed (dual-mode 2/2 each) sha256=%s"
        % (len(MUTANTS), len(MUTANTS), sha),
        flush=True,
    )


# MUTATION SPECIFICATIONS
MUTANTS = (
    ("- (p_s - u_d * poly_p.diff(0))", "- (p_s + u_d * poly_p.diff(0))",
     "dictionary", "dictionary-bracket"),
    ("b_var * (w + u_var) ** 2 - 1", "b_var * (w + u_var) ** 2 + 1",
     "dictionary", "dictionary-rows"),
    ("3 * s ** 2 * u_var ** 4", "4 * s ** 2 * u_var ** 4",
     "dictionary", "dictionary-eliminate"),
    ("poly_pp2 = l_var - 3 * s * u_var", "poly_pp2 = l_var - 2 * s * u_var",
     "dictionary", "vgg-dictionary"),
    ("- b_var * s * q_one ** 2\n        - 6 * s ** 3",
     "- b_var * s * q_one ** 2\n        + 6 * s ** 3",
     "dictionary", "vgg-equation"),
    ("s_fib = 2 * a_c * x_var + e_c", "s_fib = 2 * a_c * x_var - e_c",
     "dictionary", "fiber-discriminant"),
    ("lhs_ode = 2 * s_sq * r_y + d_y * r_sym", "lhs_ode = 2 * s_sq * r_y - d_y * r_sym",
     "dictionary", "fiber-ode"),
    ("2 * (d_sym + t_sym) - (d_sym + d_sym + t_sym) == t_sym",
     "2 * (d_sym + t_sym) - (d_sym + d_sym + 2 * t_sym) == t_sym",
     "dictionary", "degree-gaps"),
    ("1 - (2 * d_sym - k_sym) == k_sym - a_sym", "1 - (2 * d_sym + k_sym) == k_sym - a_sym",
     "dictionary", "reverse-pivot"),
    ("36 * a_sym - 72 * (a_sym - k_sym) - 12 * (a_sym - k_sym) ** 2",
     "36 * a_sym - 71 * (a_sym - k_sym) - 12 * (a_sym - k_sym) ** 2",
     "dictionary", "etale-norm"),
    ("4 * (q_sym ** 2 + q_sym + 1)", "4 * (q_sym ** 2 + q_sym + 2)",
     "dictionary", "norm-bound"),
    ("6 * m_sym * (2 * m_sym - 1) - 3 * qs", "6 * m_sym * (2 * m_sym + 1) - 3 * qs",
     "dictionary", "split-corridor"),
    ("tn = -6 * h", "tn = -5 * h", "cubic", "cubic-linear"),
    ("- 18 * h * h * r\n        + 27 * h * r * r",
     "- 17 * h * h * r\n        + 27 * h * r * r",
     "cubic", "cubic-quadratic"),
    ("- 6 * tn * d1 ** 2 * d2", "- 7 * tn * d1 ** 2 * d2", "cubic", "cubic-identity"),
    ("c3 == 648 * r ** 3", "c3 == 649 * r ** 3", "fixed", "q6-example"),
    ("Q(1, 3) * big_y ** 2 - 3 * big_v ** 2", "Q(1, 3) * big_y ** 2 - 2 * big_v ** 2",
     "fixed", "bivariate-cancellation"),
    ("+ 3 * c_s ** 3 * x ** 3", "- 3 * c_s ** 3 * x ** 3", "fixed", "g-third"),
    ("binrat(Q(-5, 2), kk - i)", "binrat(Q(-3, 2), kk - i)", "fixed", "g-sign"),
    ("a = 2 * (j * r - big_a) * ell - 6", "a = 2 * (j * r - big_a) * ell - 5",
     "generic", "generic-pivots"),
    ("v += 3 * comb0(4, j)", "v += 3 * comb0(4, j) + j", "generic", "generic-leading"),
    ("-3 * h ** 2 * polynomial(QUINT, h)", "-4 * h ** 2 * polynomial(QUINT, h)",
     "generic", "quart-rational"),
    ("34416, 6048), x)", "34415, 6048), x)", "fixed", "quint-shift"),
    ("Q(-8930304, 16807)", "Q(8930304, 16807)", "fixed", "quint-poles"),
    ("c4 == quart(h_val) and c4 == physical", "c4 == quart(h_val) + 1 and c4 == physical",
     "fixed", "quart-branches"),
    ("jet(6, 6, 45, Q(-1, 3))", "jet(6, 5, 45, Q(-1, 3))", "fixed", "sixth-pivot"),
    ("Q(150093, 4000000)", "Q(150094, 4000000)", "fixed", "sixth-obstruction"),
    ("set(rows[16]) == {4}", "set(rows[16]) == {5}", "fixed", "proper-face"),
    ("prodpoly(t, u2[i], f[k - i], -6, p)", "prodpoly(t, u2[i], f[k - i], -5, p)",
     "gens", "generator-agreement"),
    ("addpoly(t, u4[k], 3, p)", "addpoly(t, u4[k], 2, p)", "gens", "generator-agreement"),
    ("prodpoly(t, b_poly, u2[k - d], -3, p)", "prodpoly(t, b_poly, u2[k - d], -4, p)",
     "gens", "generator-agreement"),
    ("inv_rho = -pow(rho, -1, p)", "inv_rho = pow(rho, -1, p)",
     "gens", "generator-agreement"),
    ("if i > j:\n                    v_img = maps",
     "if i > j + 1:\n                    v_img = maps",
     "border", "border-dense"),
    ("raw.append(lanes.reduced(for_gen))", "raw.append(0)", "border", "border-dense"),
    ("pv = [(idx, convert[idx]) for idx in piv]", "pv = []", "border", "border-dense"),
    ("h[j] -= h[j - d - i]", "h[j] += h[j - d - i]", "small", "small-hilbert"),
    ("Q(-48281373, 9655027600)", "Q(-48281374, 9655027600)", "axes", "axis-exact"),
    ("(80, 0, 179, 19, 61),", "(80, 0, 179, 19, 62),", "axes", "axis-table"),
)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    parser = argparse.ArgumentParser(description="Top-3q oriented quadratic cover verifier.")
    parser.add_argument("--q7", action="store_true", help="run the full 97-layer q=7 certificate")
    parser.add_argument("--mutate", action="store_true", help="run all 38 physical source mutants")
    parser.add_argument(
        "--unit",
        choices=["dictionary", "cubic", "fixed", "generic", "gens", "border", "small", "axes"],
        help="run a single semantic unit (used by --mutate)",
    )
    args = parser.parse_args()
    check_syntax(__file__)
    if args.unit:
        units = {
            "dictionary": dictionary_checks,
            "cubic": cubic_checks,
            "fixed": fixed_slope_checks,
            "generic": lambda: generic_check(4),
            "gens": generator_checks,
            "border": border_checks,
            "small": small_ci_checks,
            "axes": lambda: axis_witness_checks(emit=False),
        }
        units[args.unit]()
    elif args.mutate:
        run_mutations()
    elif args.q7:
        run_full_ci(7)
        print("Q7_97LAYER_PASS", flush=True)
    else:
        run_default_suite()


if __name__ == "__main__":
    try:
        main()
    except ValueError as exc:
        sys.stderr.write("REJECT " + str(exc) + chr(10))
        sys.exit(3)
