"""Exact rational and polynomial verifier for Bayer-Macri ICM 2022 Conjecture 4.7
exceptional-support Bogomolov-Gieseker envelopes on multi-point blowups of P^n.

Standalone Python 3.9+ standard-library certificate (offline, zero external
dependencies, pure 7-bit ASCII, pure LF, zero floats, zero ast.Div, zero bare
asserts). Verifies:
  1. Blowup Chow ring, ample polarization H = a*h - sum(E_i) (a > k), Todd
     classes, and dual-path HRR / Euler characteristic identities for n = 3..9
     with independent Koszul vs GRR pushforward calibration.
  2. Formal multivariate rational polynomial identities (checked across all
     monomial coefficients): ICM vs LLPZ coordinate dictionary, parallel H-shift
     covariance, orthogonal (Gamma, gamma_3) linear variation, rank-0 wall
     discriminant splitting and circle propagation equation, GRR normal form
     (*), thick-support slope jump, Koseki F(u) sandwich bounds, convex
     interpolation, common-slope Q/d additivity and Delta variance monotonicity,
     structure-sheaf linear pairing, and 4-component truncated kernel bounds.
  3. Wall admissibility, odd-V parity sentinel, nonzero-rank radius bound,
     exact H-orthogonal Gamma(g) cone (including Bl_p P^4, a = 3, V = 80),
     and staggered non-parallel B-field mesh covering radius and sharp raw-Q
     envelope verification for k = 1..12.
  4. Optional --mutate mode executing 60 physical single-site source mutations
     in fresh temporary files and isolated subprocesses.

Usage:
  PYTHONUTF8=0 python -B -S verify_bayer_macri_conj47_exceptional_bg.py
  PYTHONUTF8=0 python -B -S -O verify_bayer_macri_conj47_exceptional_bg.py
  PYTHONUTF8=0 python -B -S verify_bayer_macri_conj47_exceptional_bg.py --mutate
"""

from fractions import Fraction as F
from itertools import product
from math import factorial
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


def require(ok, label):
    if not ok:
        raise RuntimeError("FAIL: " + label)


def exact_inv(val):
    if isinstance(val, int):
        return F(1, val)
    return F(val.denominator, val.numerator)


def prod_seq(xs):
    acc = 1
    for item in xs:
        acc = acc * item
    return acc


def binz(x, n):
    acc = 1
    for j in range(n):
        acc = acc * (x - j)
    return acc // factorial(n)


def line_term(val, deg):
    return F(val ** deg, factorial(deg))


def series_mul(a_seq, b_seq, deg):
    out = []
    for i in range(deg + 1):
        tot = F(0)
        for j in range(i + 1):
            tot = tot + a_seq[j] * b_seq[i - j]
        out.append(tot)
    return out


def series_inv(a_seq, deg):
    inv0 = exact_inv(a_seq[0])
    out = [inv0]
    for j in range(1, deg + 1):
        tot = F(0)
        for i in range(1, j + 1):
            tot = tot + a_seq[i] * out[j - i]
        out.append(-tot * inv0)
    return out


def series_pow(a_seq, deg, exp):
    res = [F(1)] + [F(0)] * deg
    for _ in range(exp):
        res = series_mul(res, a_seq, deg)
    return res


class Poly:
    """Sparse exact-rational commutative multivariate polynomial ring."""

    def __init__(self, data=0):
        if isinstance(data, Poly):
            self.terms = dict(data.terms)
        elif isinstance(data, dict):
            self.terms = {m: F(c) for m, c in data.items() if c}
        elif isinstance(data, str):
            self.terms = {(data,): F(1)}
        else:
            val = F(data)
            self.terms = {(): val} if val else {}

    def __add__(self, other):
        other_p = Poly(other)
        out = dict(self.terms)
        for mon, coeff in other_p.terms.items():
            tot = out.get(mon, F(0)) + coeff
            if tot:
                out[mon] = tot
            elif mon in out:
                del out[mon]
        return Poly(out)

    __radd__ = __add__

    def __neg__(self):
        return Poly({m: -c for m, c in self.terms.items()})

    def __sub__(self, other):
        return self + (-Poly(other))

    def __rsub__(self, other):
        return Poly(other) + (-self)

    def __mul__(self, other):
        other_p = Poly(other)
        out = {}
        for m1, c1 in self.terms.items():
            for m2, c2 in other_p.terms.items():
                mon = tuple(sorted(m1 + m2))
                out[mon] = out.get(mon, F(0)) + c1 * c2
        return Poly(out)

    __rmul__ = __mul__

    def __pow__(self, exp):
        require(isinstance(exp, int) and exp >= 0, "poly-exp")
        res = Poly(1)
        for _ in range(exp):
            res = res * self
        return res

    def __eq__(self, other):
        return self.terms == Poly(other).terms


# MODEL-BEGIN
def top_e(n):
    return (-1) ** (n - 1)


def vol(n, k, a):
    return a ** n - k


def ample(n, a, k):
    return n >= 3 and k >= 1 and a > k


def intr(n, ds):
    cols = list(zip(*ds))
    return prod_seq(cols[0]) + ((-1) ** (n - 1)) * sum(prod_seq(c) for c in cols[1:])


def pairing(j):
    return (-1) ** (j - 1)


def euler(n, d, ms):
    return binz(d + n, n) - sum(binz(m + n - 1, n) for m in ms)


def td_pn(n, j):
    poly = [1]
    for i in range(1, n + 1):
        poly = [i * x + y for x, y in zip(poly + [0], [0] + poly)]
    return F(poly[n - j] * factorial(n - j), factorial(n))


def td_normal(j):
    co = [F(1)]
    for k in range(1, j + 1):
        co.append(-sum(co[k - q] * F(1, factorial(q + 1)) for q in range(1, k + 1)))
    return co[-1]


def xhrr(n, d, ms):
    result = F(1)
    for j in range(n):
        exc = ((-1) ** j) * sum(td_pn(n - 1, j - l) * td_normal(l) for l in range(j + 1))
        result = result + td_pn(n, j) * line_term(d, n - j)
        if j:
            result = result + ((-1) ** (n - 1)) * exc * sum(line_term(-m, n - j) for m in ms)
        else:
            result = result + ((-1) ** (n - 1)) * sum(line_term(-m, n) for m in ms)
    return result


def delta(v):
    r, d, p, _ = v
    return d * d - 2 * r * p


def q_form(A, b, v):
    r, d, p, z = v
    return A * delta(v) + b * (3 * r * z - d * p) + 2 * p * p - 3 * d * z


def parallel_shift(v, u):
    r, d, p, z = v
    u2 = u * u
    u3 = u2 * u
    return (
        r,
        d - u * r,
        p - u * d + F(1, 2) * u2 * r,
        z - u * p + F(1, 2) * u2 * d - F(1, 6) * u3 * r,
    )


def gamma_corr(v, rho, g_val, tau):
    return (v[0], v[1], v[2], v[3] - g_val + rho * tau)


def center(m, b):
    return m + F(1, 2) - b


def wall_p(s_val, A, b, r, d):
    return s_val * d + (A - s_val * b) * r


def split_deltas(x, d_rad, r):
    return (x * x - d_rad * r * r, (1 - x) ** 2 - d_rad * r * r)


def wall_admit(y, d0, d1):
    return 0 < y < 1 and d0 >= 0 and d1 >= 0


def lattice_ok(v_vol, b0, bi):
    return (b0 + v_vol * (F(1, 2) - bi)).denominator == 1


def nest_radius(d_val, v_vol, r_rank):
    require(r_rank != 0, "nonzero-rank-R")
    return F(d_val * d_val, 4 * v_vol * v_vol * r_rank * r_rank)


def grr_push(r_len, c_deg, z_ch2, b_val, g_val):
    p_val = c_deg + (F(1, 2) - b_val) * r_len
    z_val = (
        z_ch2
        + (F(1, 2) - b_val) * c_deg
        + (F(1, 6) - F(1, 2) * b_val + F(1, 2) * b_val * b_val - g_val) * r_len
    )
    return (0, r_len, p_val, z_val)


def star_form(beta, b_val, mu, t_val, g_val, dlt_g):
    diff = beta + b_val - mu - F(1, 2)
    return t_val + F(1, 2) * diff * diff + 3 * dlt_g - F(1, 8) + 3 * g_val


def thicken_p(p_val, r_len):
    return p_val + r_len


def convex_blend(y, u):
    return (y - u) ** 2 + u * (1 - u)


def koseki_f(u):
    return u * u - F(1, 2) * u


def gamma_h2(gs, a, n):
    return sum(gs, F(0)) * F(1, a ** (n - 2))


def b_h1(bs, a, n):
    return sum(bs, F(0)) * F(1, a ** (n - 1))


def d_star(q_val):
    frac = q_val - q_val.__floor__()
    return abs(frac - F(1, 2))


def envelope(beta, bs, gs):
    return max(
        F(1, 8) - F(1, 2) * (d_star(beta + b_val) ** 2) - 3 * g_val
        for b_val, g_val in zip(bs, gs)
    )


def stagger_floor(k):
    return F(k * k - 1, 8 * k * k)


def structure_q(beta, v_vol, tau):
    return 3 * beta * v_vol * tau


def kernel_form(k_val, s_val, t_val, r, d):
    return -2 * (k_val - 1) * t_val * t_val * r * r - (3 * s_val - k_val) * t_val * d * d


def ker_ok(k_val, s_val):
    return 1 < k_val < 3 * s_val
# MODEL-END


def verify_geometry():
    for n in range(3, 10):
        k = 2
        a = 6
        h_div = (1, 0, 0)
        e1 = (0, 1, 0)
        e2 = (0, 0, 1)
        h_pol = (a, -1, -1)
        require(ample(n, a, k) and (not ample(n, k, k)) and (not ample(2, a, k)), "ample")
        require(top_e(n) == prod_seq(-1 for _ in range(n - 1)), "top")
        require(vol(n, k, a) == a ** n + k * ((-1) ** n) * top_e(n), "volume")
        require(intr(n, [h_pol] * n) == vol(n, k, a), "intr-vol")
        require(intr(n, [h_pol] * (n - 2) + [e1, e1]) == -1, "intr-quad")
        require(intr(n, [h_pol] * (n - 3) + [e1, e1, e1]) == 1, "intr-cubic")
        require(intr(n, [e1] * n) == top_e(n), "intr-sign")
        require(intr(n, [e1] * (n - 1) + [e2]) == 0, "intr-mixed-e")
        require(intr(n, [h_div] * (n - 1) + [e1]) == 0, "intr-mixed-h")
        for j in range(1, n + 1):
            require(pairing(j) == ((-1) ** (n - j)) * top_e(n), "pair")

        # Independent series-inversion calibration of Todd classes on P^n and E_i.
        pos_inv = series_inv([F((-1) ** i, factorial(i + 1)) for i in range(n + 1)], n)
        neg_inv = series_inv([F(1, factorial(i + 1)) for i in range(n + 1)], n)
        td_h_ref = series_pow(pos_inv, n, n + 1)
        td_e_raw = series_mul(series_pow(pos_inv, n, n), neg_inv, n)
        require(td_h_ref[n] == 1, "todd-top")
        for j in range(n + 1):
            require(td_pn(n, j) == td_h_ref[j], "td-pn")
            require(td_normal(j) == neg_inv[j], "td-normal")

        # Dual-path HRR: direct ring integral vs generalized binomial vs signed Pascal telescoping.
        for d, m1, m2 in [(-5, -3, 1), (-3, 0, 2), (0, 0, 0), (3, -2, 4), (7, 2, 3)]:
            ms = (m1, m2)
            ref = F(binz(d + n, n))
            for m_val in ms:
                for idx in range(m_val):
                    ref = ref - binz(n - 1 + idx, n - 1)
                for idx in range(m_val, 0):
                    ref = ref + binz(n - 1 + idx, n - 1)
            require(euler(n, d, ms) == ref, "euler")
            require(xhrr(n, d, ms) == ref, "xhrr")
            # Cross-check independent series Todd integral.
            base = F(1)
            for j in range(1, n + 1):
                base = base + line_term(d, j) * td_h_ref[n - j]
                ef = ((-1) ** (n - j)) * td_e_raw[n - j] if j < n else F(1)
                for m_val in ms:
                    base = base + line_term(-m_val, j) * ef * top_e(n)
            require(base == ref, "todd-series")
            require(euler(n, d, ms) - euler(n, d, (m1 + 1, m2)) == binz(m1 + n - 1, n - 1), "pascal")

        # Koszul resolution vs GRR pushforward for O_{E_1}(m), j = 1, 2, 3.
        for m in range(-3, 4):
            vec = grr_push(1, F(m), F(m * m, 2), F(0), F(0))
            for j in (1, 2, 3):
                want = intr(n, [h_pol] * (n - j) + [e1] * j) * (line_term(-m, j) - line_term(-m - 1, j))
                require(vec[j] == want, "koszul")


def verify_formal_identities():
    names = "r d p z b S t x R mu zz g beta u G rho tau y K s nu r1 d1 z1 r2 d2 z2"
    (
        r, d, p, z, b, s_cen, t, x, r_len, mu, zz, g_val,
        beta, u, g_big, rho, tau, y, k_val, s_par, nu,
        r1, d1, z1, r2, d2, z2,
    ) = map(Poly, names.split())

    a_icm = F(1, 2) * b * b + t
    v = (r, d, p, z)

    # 1. Exact Q identity vs BMT/LLPZ twisted coordinates (2*Q_ICM = 2t*Delta + 4*p_b^2 - 6*d_b*z_b).
    db = d - b * r
    pb = p - b * d + F(1, 2) * b * b * r
    zb = z - b * p + F(1, 2) * b * b * d - F(1, 6) * (b ** 3) * r
    require(2 * q_form(a_icm, b, v) == 2 * t * (d * d - 2 * r * p) + 4 * pb * pb - 6 * db * zb, "Q")

    # 2. LLPZ vs ICM coordinate dictionary: alpha^2 = 2t, slope shift = -beta, invariant Delta.
    # Numerator of nu^LLPZ = pb - t*r = (p - A*r) - b*(d - b*r) = (nu_ICM - b)*(d - b*r).
    require(pb - t * r == (p - a_icm * r) - b * db, "llpz-slope")
    require(delta(parallel_shift(v, b)) == delta(v), "llpz-delta")

    # 3. Parallel H-shift covariance & discriminant invariance.
    require(
        q_form(a_icm - b * u + F(1, 2) * u * u, b - u, parallel_shift(v, u)) == q_form(a_icm, b, v),
        "shift",
    )
    require(delta(parallel_shift(v, u)) == delta(v), "shift-delta")

    # 4. Orthogonal (Gamma, gamma_3) linear variation (zero Gamma*gamma_3 cross-term).
    v_corr = gamma_corr(v, rho, g_big, tau)
    require(delta(v_corr) == delta(v), "corr-delta")
    require(
        q_form(a_icm, b, v_corr) - q_form(a_icm, b, v) == 3 * (d - b * r) * (g_big - rho * tau),
        "corr",
    )

    # 5. Rank-0 wall slope equation, discriminant splitting, and LLPZ Lemma 2.8 circle D = alpha_0^2.
    wp = wall_p(s_cen, a_icm, b, r, d)
    require(wp - a_icm * r == s_cen * (d - b * r), "wall-slope")
    d_rad = (b - s_cen) ** 2 + 2 * t
    u_d, w_d = split_deltas(d - s_cen * r, d_rad, r)
    require(u_d == delta((r, d, wp, 0)), "wall1")
    require(w_d == delta((-r, 1 - d, s_cen - wp, 0)), "wall2")

    # 6. GRR pushforward compared with independent three-factor power-series product.
    c_deg = mu * r_len
    v_push = grr_push(r_len, c_deg, zz * r_len, b, g_val)
    raw = series_mul(
        series_mul([r_len, c_deg, zz * r_len], [Poly(1), F(1, 2), F(1, 6)], 2),
        [Poly(1), -b, F(1, 2) * b * b],
        2,
    )
    require(v_push[1] == raw[0] and v_push[2] == raw[1], "push-p")
    require(v_push[3] == raw[2] - r_len * g_val, "push-z")

    # 7. Resolution of O_E(m) vs center & GRR pushforward.
    u2 = -F(1, 2) * (((-mu) ** 2) - ((-mu - 1) ** 2))
    u3 = F(1, 6) * (((-mu) ** 3) - ((-mu - 1) ** 3))
    require(center(mu, b) == u2 - b, "center")
    v_line = grr_push(1, mu, F(1, 2) * mu * mu, b, g_val)
    require(v_line[3] == u3 - b * u2 + F(1, 2) * b * b - g_val, "line-res")

    # 8. Exact normal form (*), thick-support slope jump, convex blend, Koseki F(u) sandwich.
    require(
        q_form(F(1, 2) * beta * beta + t, beta, v_push)
        == (r_len ** 2) * star_form(beta, b, mu, t, g_val, F(1, 2) * mu * mu - zz),
        "star",
    )
    require(thicken_p(p, r_len) == p - r_len * pairing(2), "thick")
    require(convex_blend(y, u) == (1 - u) * y * y + u * ((y - 1) ** 2), "convex")
    require(koseki_f(0) == 0 and koseki_f(1) == F(1, 2), "koseki-ends")
    require(u * u - F(1, 2) * u - koseki_f(u) == 0, "koseki-low")
    require(F(1, 2) * u * u - koseki_f(u) == F(1, 2) * u * (1 - u), "koseki-gap")

    # 9. Common-slope wall additivity (Q/d linear) and discriminant variance monotonicity.
    w1 = (r1, d1, t * r1 + nu * d1, z1)
    w2 = (r2, d2, t * r2 + nu * d2, z2)
    wt = tuple(a1 + a2 for a1, a2 in zip(w1, w2))
    require(
        q_form(t, 0, wt) * d1 * d2 == (d1 + d2) * (q_form(t, 0, w1) * d2 + q_form(t, 0, w2) * d1),
        "wall-add",
    )
    require(
        delta(wt) * d1 * d2 - (d1 + d2) * (delta(w1) * d2 + delta(w2) * d1)
        == 2 * t * ((r1 * d2 - r2 * d1) ** 2),
        "wall-var",
    )

    # 10. Structure sheaf pairing & 4-component truncated kernel diagonalization.
    require(q_form(a_icm, b, (r, 0, 0, tau)) == structure_q(b, r, tau), "unit")
    require(
        q_form(k_val * t, 0, (r, d, t * r, s_par * t * d)) == kernel_form(k_val, s_par, t, r, d),
        "kernel",
    )


def verify_walls_cone_and_staggered_mesh():
    # Wall admissibility boundary checks and odd-V parity sentinel.
    for y_val, d0, d1, want in [
        (F(0), 1, 1, False),
        (F(1), 1, 1, False),
        (F(1, 2), -1, 1, False),
        (F(1, 2), 1, -1, False),
        (F(1, 2), 0, 0, True),
    ]:
        require(wall_admit(y_val, d0, d1) == want, "wall-admit")

    require(
        lattice_ok(80, F(0), F(1, 2))
        and (not lattice_ok(81, F(0), F(0)))
        and lattice_ok(81, F(1, 2), F(0))
        and (not lattice_ok(80, F(1, 3), F(1, 2)))
        and (not lattice_ok(80, F(0), F(1, 3))),
        "lattice",
    )
    require(nest_radius(3, 7, 2) == F(9, 784), "radius")
    # Odd V = 3, R = 1: half-integer x = 1/2 admits a positive wall radius D = 1/36.
    v_odd = 3
    r_odd = v_odd
    x_odd = F(1, 2)
    rad_odd = nest_radius(1, v_odd, 1)
    require(wall_admit(x_odd, *split_deltas(x_odd, rad_odd, r_odd)), "parity-sentinel")

    # Concrete 4-fold Bl_p P^4 (a = 3, V = 80): v(T_{1,0}) = (0, 1, 1/2, 1/6), Gamma_* = h^2/216 + e1^2/24.
    require(vol(4, 1, 3) == 80, "blp4-vol")
    require(grr_push(1, F(0), F(0), F(0), F(0)) == (0, 1, F(1, 2), F(1, 6)), "blp4-vec")
    require(gamma_h2([F(1, 24)], 3, 4) == F(1, 216), "blp4-gamma")
    require(q_form(F(3, 16), F(1, 2), (0, 1, F(1, 2), F(1, 6))) == F(-1, 16), "untwisted-neg")
    require(d_star(F(-7, 4)) == F(1, 4), "dstar-per")

    # Exact Gamma(g) cone, staggered B-field covering radius, and raw-Q comparison for k = 1..12.
    for k in range(1, 13):
        a = 3 * k
        bs = [F(i, k) for i in range(k)]
        gs = [F(2 * i - 1, 11) for i in range(k)]
        nodes = sorted((F(1, 2) - b_val) % 1 for b_val in bs)
        pairs = list(zip(nodes, nodes[1:] + [1 + nodes[0]]))
        mids = [F(1, 2) * (x0 + x1) for x0, x1 in pairs]
        require(max(x1 - x0 for x0, x1 in pairs) == F(1, k), "mesh-gap")

        for n in range(3, 10):
            v_vol = vol(n, k, a)
            require((a ** (n - 2)) * gamma_h2(gs, a, n) + pairing(2) * sum(gs, F(0)) == 0, "gamma-orth")
            require((a ** (n - 1)) * b_h1(bs, a, n) - sum(bs, F(0)) == 0, "b-h1")
            require(all(lattice_ok(v_vol, F(0), b_val) for b_val in bs), "stagger-lattice")

        zeros = [F(0)] * k
        # Direct raw-Q verification across mesh nodes, exact arc midpoints, and off-grid rationals.
        sample_betas = mids + nodes + [F(-11, 7), F(8, 5)] + [F(j, 2 * k) for j in range(-k, 2 * k + 1)]
        for beta in sample_betas:
            env_val = envelope(beta, bs, zeros)
            raw_min = min(
                q_form(F(1, 2) * beta * beta, beta, grr_push(1, F(m), F(m * m, 2), b_val, F(0)))
                for b_val in bs
                for m in range(-3, 5)
            )
            require(env_val == -raw_min, "envelope")

        require(min(envelope(m_val, bs, zeros) for m_val in mids) == stagger_floor(k), "stagger-min")
        require(max(envelope(nd, bs, zeros) for nd in nodes) == F(1, 8), "stagger-max")
        require(max(envelope(nd, bs, gs) for nd in nodes) == F(1, 8) - 3 * min(gs), "cone-max")
        require(envelope(F(1, 2), bs, [F(1, 24)] * k) == 0, "tight-twist")

    # Structure-sheaf signs at beta = +-1/V across varied volumes V.
    for v_vol in (1, 2, 7, 80, 4294967297):
        for sign in (-1, 1):
            beta = F(sign, v_vol)
            r_val = -sign * v_vol
            require(-beta * r_val == 1, "unit-im")
            for tau in (F(-7, 9), F(0), F(11, 13)):
                require(q_form(F(9, 2), beta, (r_val, 0, 0, -sign * tau)) == sign * 3 * tau, "unit-sign")

    # Truncated 4-component kernel strict negativity boundary 1 < K < 3s.
    for s_val in (F(1, 4), F(1, 3), F(2, 3), F(4, 3), F(2)):
        for k_val in (F(-1), F(1), 3 * s_val, F(1, 2) * (1 + 3 * s_val), F(5, 2)):
            for t_val in (F(1, 17), F(4)):
                ax_r = kernel_form(k_val, s_val, t_val, 1, 0)
                ax_d = kernel_form(k_val, s_val, t_val, 0, 1)
                require(ker_ok(k_val, s_val) == (ax_r < 0 and ax_d < 0), "ker-axes")


def run_baseline():
    verify_geometry()
    verify_formal_identities()
    verify_walls_cone_and_staggered_mesh()


# 60 physical single-site semantic mutations applied exclusively inside MODEL-BEGIN..MODEL-END.
MUTATIONS = [
    ("top", "return (-1) ** (n - 1)", "return (-1) ** n"),
    ("volume", "return a ** n - k", "return a ** n + k"),
    ("ample", "a > k", "a >= k"),
    ("ample", "n >= 3", "n >= 2"),
    ("intr-vol", "prod_seq(cols[0]) +", "2 * prod_seq(cols[0]) +"),
    ("intr-vol", "((-1) ** (n - 1)) * sum(prod_seq(c)", "((-1) ** n) * sum(prod_seq(c)"),
    ("pair", "return (-1) ** (j - 1)", "return (-1) ** j"),
    ("pascal", "binz(d + n, n) - sum", "binz(d + n, n) + sum"),
    ("euler", "m + n - 1, n", "m + n, n"),
    ("euler", "binz(d + n, n)", "binz(d + n - 1, n)"),
    ("td-pn", "i * x + y", "i * x - y"),
    ("td-normal", "F(1, factorial(q + 1))", "F(1, factorial(q + 2))"),
    ("xhrr", "result = F(1)", "result = F(0)"),
    ("xhrr", "((-1) ** j) * sum", "((-1) ** (j + 1)) * sum"),
    ("xhrr", "line_term(-m, n - j)", "line_term(m, n - j)"),
    ("xhrr", "line_term(-m, n)", "line_term(m, n)"),
    ("xhrr", "td_pn(n - 1, j - l)", "td_pn(n, j - l)"),
    ("xhrr", "td_pn(n, j) * line_term", "td_pn(n - 1, j) * line_term"),
    ("Q", "d * d - 2 * r * p", "d * d - 3 * r * p"),
    ("Q", "3 * r * z - d * p", "2 * r * z - d * p"),
    ("Q", "3 * r * z - d * p", "3 * r * z + d * p"),
    ("Q", "+ 2 * p * p - 3 * d * z", "+ p * p - 3 * d * z"),
    ("Q", "- 3 * d * z", "- 2 * d * z"),
    ("llpz-delta", "p - u * d +", "p + u * d +"),
    ("shift", "F(1, 6) * u3 * r", "F(1, 5) * u3 * r"),
    ("corr", "v[3] - g_val + rho * tau", "v[3] + g_val + rho * tau"),
    ("corr", "v[3] - g_val + rho * tau", "v[3] - g_val - rho * tau"),
    ("center", "m + F(1, 2) - b", "m + F(1, 2) + b"),
    ("wall-slope", "(A - s_val * b) * r", "(A + s_val * b) * r"),
    ("wall1", "x * x - d_rad * r * r", "x * x + d_rad * r * r"),
    ("wall2", "(1 - x) ** 2 - d_rad * r * r", "(1 + x) ** 2 - d_rad * r * r"),
    ("wall-admit", "0 < y < 1", "0 <= y < 1"),
    ("wall-admit", "0 < y < 1", "0 < y <= 1"),
    ("wall-admit", "and d0 >= 0", "and True"),
    ("wall-admit", "and d1 >= 0", "and True"),
    ("lattice", "b0 + v_vol *", "0 * b0 + v_vol *"),
    ("lattice", "(F(1, 2) - bi)", "(F(1, 2) - 0 * bi)"),
    ("radius", "4 * v_vol * v_vol", "2 * v_vol * v_vol"),
    ("koszul", "c_deg + (F(1, 2) - b_val)", "c_deg - (F(1, 2) - b_val)"),
    ("koszul", "F(1, 6) - F(1, 2) * b_val", "F(1, 5) - F(1, 2) * b_val"),
    ("push-z", "F(1, 6) - F(1, 2) * b_val", "F(1, 6) + F(1, 2) * b_val"),
    ("push-z", "+ F(1, 2) * b_val * b_val", "- F(1, 2) * b_val * b_val"),
    ("push-z", "- g_val) * r_len", "+ g_val) * r_len"),
    ("star", "3 * dlt_g - F(1, 8)", "3 * dlt_g + F(1, 8)"),
    ("star", "beta + b_val - mu", "beta - b_val - mu"),
    ("star", "- F(1, 8) + 3 * g_val", "- F(1, 8) - 3 * g_val"),
    ("thick", "return p_val + r_len", "return p_val - r_len"),
    ("convex", "+ u * (1 - u)", "- u * (1 - u)"),
    ("koseki-ends", "u * u - F(1, 2) * u", "u * u + F(1, 2) * u"),
    ("blp4-gamma", "a ** (n - 2)", "a ** (n - 1)"),
    ("b-h1", "a ** (n - 1)", "a ** (n - 2)"),
    ("dstar-per", "abs(frac - F(1, 2))", "abs(frac - F(1, 3))"),
    ("envelope", "max(\n        F(1, 8)", "min(\n        F(1, 8)"),
    ("cone-max", "- 3 * g_val", "+ 3 * g_val"),
    ("stagger-min", "F(k * k - 1, 8 * k * k)", "F(k * k + 1, 8 * k * k)"),
    ("unit", "3 * beta * v_vol * tau", "-3 * beta * v_vol * tau"),
    ("kernel", "-2 * (k_val - 1)", "-2 * (k_val + 1)"),
    ("kernel", "- (3 * s_val - k_val)", "- (3 * s_val + k_val)"),
    ("ker-axes", "1 < k_val < 3 * s_val", "1 <= k_val < 3 * s_val"),
    ("ker-axes", "1 < k_val < 3 * s_val", "1 < k_val <= 3 * s_val"),
]


def run_mutations():
    raw = Path(__file__).read_bytes()
    require(raw.isascii() and (b"\r" not in raw), "source-ascii-lf")
    src = raw.decode("ascii")
    head, rest = src.split("# MODEL-BEGIN\n", 1)
    body, tail = rest.split("# MODEL-END\n", 1)
    env = dict(os.environ)
    env["PYTHONUTF8"] = "0"
    flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
    with TemporaryDirectory(prefix="bm47-mut-") as folder:
        for idx, (label, old, new) in enumerate(MUTATIONS, 1):
            require(body.count(old) == 1, "unique-target-" + str(idx))
            mut_body = body.replace(old, new, 1)
            mut_src = (head + "# MODEL-BEGIN\n" + mut_body + "# MODEL-END\n" + tail).encode("ascii")
            require(mut_src != raw, "nonempty-diff-" + str(idx))
            mut_path = Path(folder, "mutant_%02d.py" % idx)
            mut_path.write_bytes(mut_src)
            proc = subprocess.run(
                [sys.executable] + flags + [str(mut_path)],
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                env=env,
            )
            marker = ("RuntimeError: FAIL: " + label).encode("ascii")
            require(
                proc.returncode != 0 and (not proc.stdout) and (marker in proc.stderr),
                "mutant-kill-%02d-%s" % (idx, label),
            )
    print("Physical semantic source mutations: %d/%d killed" % (len(MUTATIONS), len(MUTATIONS)))


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    require(all(arg == "--mutate" for arg in sys.argv[1:]), "cli-usage")
    run_baseline()
    print("Blowup Chow/Todd/HRR/Koszul (n=3..9): OK")
    print("Formal Q/LLPZ/shift/Gamma/wall/GRR/star/Koseki/additivity/kernel identities: OK")
    print("Walls/parity/Bl_pP4/Gamma-cone/staggered B-mesh raw-Q (k=1..12): OK")
    if "--mutate" in sys.argv:
        run_mutations()


if __name__ == "__main__":
    main()
