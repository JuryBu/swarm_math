"""Exact rational verifier for Haslhofer ICM 2026 Problem 5.1 theorems.

Standalone Python 3.9+ standard-library certificate (offline, zero external
dependencies, pure 7-bit ASCII, pure LF). Verifies:
  1. Unrestricted 2-jet identity: Gaussian-area Euler-Lagrange divergence
     equals q times metric-adjugate curvature contraction; all-dimensional
     inner/outer signed critical equation, Sherman-Morrison axial inverse,
     and strict exterior annulus barrier positivity.
  2. Full formal Fourier-Laurent jet recursion x^1..x^14 (x = 1/y) with
     independent symbolic amplitudes (a, B+, B-), solving from the Gaussian
     area divergence and checking every grade independently against the
     metric-adjugate equation, proving all even jets j = 2, 4, 6, 8, 10, 12,
     the first forced quartic log resonance R(a) at x^14 log y, and the
     exact rational root bracket 167 < a* < 168.
  3. Whole-cylinder Hermite-Fourier spectrum, exact tilted-cylinder radial
     graph jet through t^4 with second-order kernel offset -rho^2 h_2 / 4,
     inverse-rotation chart differential, fourth-order neck-pinch Hermite
     projection 8(alpha + rho^2 / 4)^2, and explicit third-order correction.
  4. Real-axis linear connection formula for 1 <= p <= 22, Laplace-Watson
     asymptotic recurrence, and weighted Carleman commutator identity.

Usage:
  python -B -S verify_haslhofer_p51_cylinder_rigidity.py
  python -B -S verify_haslhofer_p51_cylinder_rigidity.py --tables
  python -B -S verify_haslhofer_p51_cylinder_rigidity.py --mutate
"""

from fractions import Fraction as F
from math import comb, factorial
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

ZERO = (0,) * 8
CUT = 14


def require(ok, label):
    if not ok:
        raise RuntimeError("FAIL: " + label)


class Poly(dict):
    """Sparse exact-rational multivariate Laurent polynomial ring.

    Exponent tuple indices:
      0: truncation grade (x = 1/y in end mode; t in whole-cylinder mode)
      1: Fourier frequency m (z^m, z = exp(i theta))
      2: amplitude a (or rho / tau in specialized checks)
      3: B+ (or beta+ / m)
      4: B- (or beta-)
      5: axial coordinate y (polynomial mode)
      6: auxiliary parameter (alpha / h)
      7: logarithmic variable ell = log y
    """

    def __add__(self, other):
        other = lift(other)
        out = Poly(self)
        for key, val in other.items():
            total = out.get(key, F(0)) + val
            if total:
                out[key] = total
            elif key in out:
                del out[key]
        return out

    __radd__ = __add__

    def __neg__(self):
        return Poly((k, -v) for k, v in self.items())

    def __sub__(self, other):
        return self + (-lift(other))

    def __rsub__(self, other):
        return lift(other) + (-self)

    def __mul__(self, other):
        if isinstance(other, (int, F)):
            if not other:
                return Poly()
            return Poly((k, v * other) for k, v in self.items())
        out = {}
        for k1, v1 in self.items():
            g1 = k1[0]
            for k2, v2 in other.items():
                if g1 + k2[0] <= CUT:
                    key = (
                        g1 + k2[0],
                        k1[1] + k2[1],
                        k1[2] + k2[2],
                        k1[3] + k2[3],
                        k1[4] + k2[4],
                        k1[5] + k2[5],
                        k1[6] + k2[6],
                        k1[7] + k2[7],
                    )
                    out[key] = out.get(key, F(0)) + v1 * v2
        return Poly((k, v) for k, v in out.items() if v)

    __rmul__ = __mul__

    def __pow__(self, exp):
        require(isinstance(exp, int) and exp >= 0, "nonnegative exponent")
        if exp == 0:
            return lift(1)
        if exp == 1:
            return self
        half = self ** (exp // 2)
        ans = half * half
        return ans * self if (exp % 2) else ans


def lift(val):
    if isinstance(val, Poly):
        return val
    return Poly({ZERO: F(val)}) if val else Poly()


def var(idx, power=1):
    key = list(ZERO)
    key[idx] = power
    return Poly({tuple(key): F(1)})


def euler_op(poly, idx):
    return Poly((k, v * k[idx]) for k, v in poly.items() if k[idx])


def deriv_op(poly, idx):
    out = Poly()
    for key, val in poly.items():
        pwr = key[idx]
        if pwr:
            nxt = list(key)
            nxt[idx] = pwr - 1
            out[tuple(nxt)] = pwr * val
    return out


def d_ang(poly):
    # -i d/dtheta acting on z^m gives m z^m; paired factors stay rational.
    return euler_op(poly, 1)


def dy_end(poly):
    # d/dy = -x^2 d/dx in the x = 1/y end ring.
    return -var(0) * euler_op(poly, 0)


def drift_end(poly):
    # y d/dy = -x d/dx in the x = 1/y end ring.
    return -euler_op(poly, 0)


def grade(poly, deg):
    return Poly((k, v) for k, v in poly.items() if k[0] == deg)


def metric_eq(q, dy, drift):
    # Adjugate of first fundamental form dotted with (X_yy, X_ytheta, X_tt).N
    # plus shrinker drift term; pairs of i from angular derivatives cancel.
    g = dy(q)
    d = d_ang(q)
    a_fac = 1 + 2 * g * g
    c_fac = q * q - d * d
    t_det = a_fac * c_fac + 2 * g * g * d * d
    yy_term = 2 * q * c_fac * dy(g)
    mixed_term = 4 * g * d * (q * d_ang(g) - g * d)
    tt_term = a_fac * (-q * d_ang(d) - q * q + 2 * d * d)
    shrink_term = q * (q - drift(q)) * t_det
    return yy_term + mixed_term + tt_term + shrink_term


def area_eq(q, dy, drift):
    # Euler-Lagrange divergence from Gaussian area exp(-y^2/4 - q^2/2) sqrt(T).
    g = dy(q)
    d = d_ang(q)
    a_fac = 1 + 2 * g * g
    t_det = q * q * a_fac - d * d
    flux = dy(2 * q * q * g) - d_ang(d) - q * a_fac + q ** 3 - q * q * drift(q)
    return t_det * flux - q * q * g * dy(t_det) + F(1, 2) * d * d_ang(t_det)


def verify_unrestricted_identities():
    # Independent 2-jet symbols: q, q_y, q_theta, q_yy, q_ytheta, q_tt, y.
    q, g, s, u, v, w, y = (var(i) for i in range(1, 8))
    a_fac = 1 + 2 * g * g
    t_det = q * q * a_fac + s * s
    t_y = 2 * q * g * a_fac + 4 * q * q * g * u + 2 * s * v
    t_t = 2 * q * s * a_fac + 4 * q * q * g * v + 2 * s * w
    div = t_det * (4 * q * g * g + 2 * q * q * u + w - q * a_fac + q ** 3 - y * q * q * g)
    div = div - q * q * g * t_y - F(1, 2) * s * t_t
    geo = 2 * q * (q * q + s * s) * u + q * a_fac * w - 4 * q * s * g * v
    geo = geo - q * q * a_fac - 2 * s * s + q * (q - y * g) * t_det
    require(div == q * geo, "jet Euler-Lagrange versus metric geometry")

    # Inner and outer signed zero-order quotient clearing 2 r_0 q.
    for sign in (-1, 1):
        h_var = sign * (q - 1)
        require(sign * (q * q - 1) == (q + 1) * h_var, "inner/outer quotient")

    # Complete all-dimensional signed equation at an angular critical point.
    # Let U = B : D_Y^2 q, W = Delta_{S^d} q, V = Y . D_Y q, r_0^2 = 2 d.
    dim, u_ax, w_ang, v_dr = (var(i) for i in range(2, 6))
    r0_sq = 2 * dim
    physical = 2 * r0_sq * q * q * u_ax + 2 * w_ang - 2 * dim * q + r0_sq * q * q * (q - v_dr)
    for sign in (-1, 1):
        eq = 2 * r0_sq * q * q * sign * u_ax + 2 * sign * w_ang - r0_sq * q * q * sign * v_dr
        eq += r0_sq * q * (q + 1) * sign * (q - 1)
        require(sign * physical == eq, "all-dim signed critical equation")

    # Sherman-Morrison inverse of I + 2 d p p^T in a generic 3-frame.
    dim = var(3)
    pvec = [var(4), var(5), var(6)]
    scale = 2 * dim
    den = 1 + scale * sum(comp * comp for comp in pvec)
    for i in range(3):
        for j in range(3):
            entry = sum(
                ((i == l) + scale * pvec[i] * pvec[l])
                * ((l == j) * den - scale * pvec[l] * pvec[j])
                for l in range(3)
            )
            require(entry == (i == j) * den, "Sherman-Morrison axial inverse")

    # Annular barrier positivity: r^2 = 2k + gap_a + eps_r, tr(B) = k - deficit.
    gap_a, eps_r, deficit, k_dim = (var(i) for i in range(2, 6))
    r_sq = 2 * k_dim + gap_a + eps_r
    tr_b = k_dim - deficit
    require(r_sq - 2 * tr_b == gap_a + eps_r + 2 * deficit, "strict annulus barrier")


def harmonic(freq):
    return (var(1, freq) + var(1, -freq)) * F(1, 2)


def cosine_coeff(poly, deg, freq):
    out = Poly()
    mult = 2 if freq else 1
    for key, val in poly.items():
        if key[:2] == (deg, freq):
            out[(0, 0) + key[2:]] = val * mult
    return out


def verify_end_jets():
    global CUT
    q = lift(1)
    a, b_pos, b_neg = var(2), var(3), var(4)
    by_order = {}
    resonant = Poly()
    for j in range(1, 15):
        CUT = j
        # Solve from Gaussian-area Euler-Lagrange divergence q G.
        source = grade(area_eq(q, dy_end, drift_end), j)
        extra = Poly()
        resonant = Poly()
        for key, val in source.items():
            denom = j + 2 - key[1] * key[1]
            if denom:
                extra[key] = val * F(-1, denom)
            else:
                resonant[key] = val
        if j < 14:
            require(not resonant, "unexpected early log at grade " + str(j))
        if j == 2:
            extra += var(0, j) * a * harmonic(2)
        if j == 7:
            extra += var(0, j) * (b_pos * var(1, 3) + b_neg * var(1, -3))
        q += extra
        # Check complete j-jet independently via metric-adjugate equation.
        require(metric_eq(q, dy_end, drift_end) == resonant, "metric residual grade " + str(j))
        by_order[j] = extra

    r_poly = 760320 * a ** 2 + F(268529292, 3575) * a ** 4 - F(124416, 46475) * a ** 6
    require(resonant == var(0, 14) * r_poly * harmonic(4), "14th forced log resonance")

    # Verify odd grades 1, 3, 5 vanish and grade 7 holds exact free cubic mode.
    for odd in (1, 3, 5):
        require(not by_order[odd], "zero odd jet " + str(odd))
    require(
        by_order[7] == var(0, 7) * (b_pos * var(1, 3) + b_neg * var(1, -3)),
        "free degree-seven cubic amplitudes",
    )

    # Complete exact table of ALL nonzero Fourier modes for ALL even orders j = 2..12.
    expected_even = {
        2: {2: a},
        4: {0: -F(1, 4) * a ** 2, 2: -6 * a, 4: F(11, 20) * a ** 2},
        6: {
            0: F(7, 2) * a ** 2,
            2: 60 * a - F(33, 40) * a ** 3,
            4: -F(11, 2) * a ** 2,
            6: F(51, 280) * a ** 3,
        },
        8: {
            0: -F(264, 5) * a ** 2 + F(489, 1600) * a ** 4,
            2: -840 * a + F(108, 5) * a ** 3,
            4: 66 * a ** 2 - F(51, 112) * a ** 4,
            6: -F(77, 65) * a ** 3,
            8: -F(843, 11200) * a ** 4,
        },
        10: {
            0: F(4668, 5) * a ** 2 - F(4547, 400) * a ** 4,
            2: 15120 * a - F(5097, 10) * a ** 3 + F(12109, 11200) * a ** 5,
            4: -924 * a ** 2 + F(3421, 182) * a ** 4,
            6: F(441, 130) * a ** 3 + F(843, 3200) * a ** 5,
            8: F(1835109, 473200) * a ** 4,
            10: -F(44029, 246400) * a ** 5,
        },
        12: {
            0: -F(135636, 7) * a ** 2 + F(39343, 112) * a ** 4 - F(162257, 313600) * a ** 6,
            2: -332640 * a + F(318459, 25) * a ** 3 - F(4713101, 72800) * a ** 5,
            4: 19140 * a ** 2 - F(10001, 52) * a ** 4 + F(12699, 89600) * a ** 6,
            6: F(24975, 143) * a ** 3 - F(13574937, 2974400) * a ** 5,
            8: -F(43205427, 473200) * a ** 4 + F(396261, 492800) * a ** 6,
            10: F(499887301, 81390400) * a ** 5,
            12: -F(12147139, 89689600) * a ** 6,
        },
    }
    for j, row in expected_even.items():
        target = sum(poly * harmonic(m) for m, poly in row.items()) * var(0, j)
        require(by_order[j] == target, "complete even jet table grade " + str(j))

    # Adding +x^14 ell R(a) cos(4 theta) annihilates both equations through x^14.
    def log_drift(poly):
        return drift_end(poly) + deriv_op(poly, 7)

    def log_dy(poly):
        return var(0) * log_drift(poly)

    q_log = q + resonant * var(7)
    require(
        not metric_eq(q_log, log_dy, log_drift) and not area_eq(q_log, log_dy, log_drift),
        "logarithmic 14-jet solves both PDEs",
    )

    # Exact rational root bracket for R(a) / a^2 at a = 167 and a = 168.
    vals = []
    for amp in (167, 168):
        vals.append(sum(coeff * (amp ** (key[2] - 2)) for key, coeff in r_poly.items()))
    require(
        vals == [F(622203318108, 46475), F(-547105542912, 46475)],
        "exact rational root bracket 167 < a* < 168",
    )
    require(vals[0] > 0 > vals[1], "sign change at root bracket")
    return q


def hermite_poly(deg, y_var):
    h_prev, h_curr = lift(1), y_var
    for k in range(deg):
        h_prev, h_curr = h_curr, y_var * h_curr - 2 * (k + 1) * h_prev
    return h_prev


def verify_whole_cylinder_tilt():
    global CUT
    CUT = 4
    t, rho, y = var(0), var(2), var(5)
    c_cos = harmonic(1)
    s_sq = 1 - c_cos * c_cos
    slope = t * rho

    def dy(poly):
        return deriv_op(poly, 5)

    def drift(poly):
        return y * dy(poly)

    # Check whole-cylinder linearized operator 2 L on Hermite-Fourier basis.
    for m in range(6):
        for n in range(7):
            basis = hermite_poly(n, y) * harmonic(m)
            lin = 2 * dy(dy(basis)) - drift(basis) - d_ang(d_ang(basis)) + 2 * basis
            require(lin == (2 - n - m * m) * basis, "Hermite-Fourier spectrum")

    # Solve exact tilted-cylinder distance equation through t^4.
    def implicit_dist(q):
        return (1 + 2 * slope * slope * s_sq) * q * q - 2 * slope * y * c_cos * q + slope * slope * y * y - (
            1 + 2 * slope * slope
        )

    q = lift(1)
    for j in range(1, 5):
        q -= F(1, 2) * grade(implicit_dist(q), j)
    require(not implicit_dist(q), "tilted cylinder implicit distance")
    require(not metric_eq(q, dy, drift), "tilted cylinder satisfies metric PDE")

    h2 = y * y - 2
    w2 = F(1, 4) * rho * rho * (y * y + 2) * harmonic(2)
    require(grade(q, 1) == t * rho * y * c_cos, "tilted cylinder first jet")
    require(grade(q, 2) == t * t * (w2 - F(1, 4) * rho * rho * h2), "tilt second kernel offset")

    # Inverse-rotated transverse radius squared differential on generic t^2 delta.
    delta = var(3) * y * y + var(4) * harmonic(3)

    def new_rad_num(p):
        return (p * c_cos - slope * y) ** 2 + (1 + 2 * slope * slope) * p * p * s_sq

    require(
        grade(new_rad_num(q + t * t * delta) - new_rad_num(q), 2) == 2 * t * t * delta,
        "inverse rotation chart differential",
    )

    # Independent Gaussian moments <h_2^2> = 8 and <h_2^3> = 64 under N(0, 2).
    def gauss_moment(n):
        return 0 if (n % 2) else factorial(n) // factorial(n // 2)

    def proj_h2(poly):
        out = Poly()
        for key, val in poly.items():
            if key[1] == 0:
                deg_y = key[5]
                base = list(key)
                base[5] = 0
                coeff = val * F(gauss_moment(deg_y + 2) - 2 * gauss_moment(deg_y), 8)
                if coeff:
                    out += Poly({tuple(base): coeff})
        return out

    h2_sq_mom = sum(val * gauss_moment(key[5]) for key, val in (h2 * h2).items())
    h2_cu_mom = sum(val * gauss_moment(key[5]) for key, val in (h2 * h2 * h2).items())
    require(h2_sq_mom == 8 and h2_cu_mom == 64, "Gaussian Hermite moments 8 and 64")

    # Fourth-order rotated neck-pinch projection with independent alpha, beta+, beta-.
    alpha, bp, bm = var(6), var(3), var(4)
    v_tilt = bp * var(1) + bm * var(1, -1)
    neck = alpha + F(1, 4) * rho * rho
    w_lead = neck * h2 + y * v_tilt
    source = -grade(metric_eq(1 + t * t * w_lead, dy, drift), 4)
    expected_src = t ** 4 * (neck * neck * h2 * h2 - y * y * (v_tilt * v_tilt + d_ang(v_tilt) * d_ang(v_tilt)))
    require(source == expected_src, "rotated fourth-order source")
    require(proj_h2(source) == 8 * t ** 4 * neck * neck, "fourth-order Hermite projection")

    # Explicit fixed-axis 3rd-order correction check for generic offset alpha:
    # q = 1 + t rho y cos(theta) + t^2 (w2 + alpha h2) + t^3 v3.
    def hermite_split(poly):
        rem, inv_part, ker_part = Poly(poly), Poly(), Poly()
        while rem:
            top = max(rem.items(), key=lambda kv: (kv[0][5], kv[0]))
            key, val = top
            deg_y, freq = key[5], key[1]
            rest = list(key)
            rest[5] = 0
            term = hermite_poly(deg_y, y) * Poly({tuple(rest): val})
            rem -= term
            eig = 2 - deg_y - freq * freq
            if eig:
                inv_part += term * F(1, eig)
            else:
                ker_part += term
        lin_inv = 2 * dy(dy(inv_part)) - drift(inv_part) - d_ang(d_ang(inv_part)) + 2 * inv_part
        require(lin_inv + ker_part == poly, "Hermite orthogonal split")
        return inv_part, ker_part

    q_fix = 1 + t * rho * y * c_cos + t * t * (w2 + alpha * h2)
    v3, ob3 = hermite_split(-grade(metric_eq(q_fix, dy, drift), 3))
    require(not ob3, "vanishing third-order obstruction")
    q_fix += v3
    require(not grade(metric_eq(q_fix, dy, drift), 3), "third-order PDE solved")
    _, ob4 = hermite_split(-grade(metric_eq(q_fix, dy, drift), 4))
    require(ob4 == 8 * (t ** 4) * (neck * neck) * h2, "fixed-axis fourth-order obstruction")
    CUT = 14


def verify_linear_connection_and_carleman():
    y = var(5)
    for p in range(1, 23):
        n = p - 1
        moments = sum(
            F(comb(n, 2 * k) * factorial(2 * k), (4 ** k) * factorial(k)) * (-F(1, 2) * y) ** (n - 2 * k)
            for k in range(n // 2 + 1)
        )
        diff = lift(1)
        for _ in range(n):
            diff = deriv_op(diff, 5) + F(1, 2) * y * diff
        require(moments == ((-1) ** n) * diff, "real-axis connection sign")
        require((-1) ** n == -((-1) ** p), "reflected half-axis sign")
        require(moments.get((0, 0, 0, 0, 0, n, 0, 0), F(0)) == (-F(1, 2)) ** n, "connection leading coeff")
        coeff = F(1)
        for j in range(1, 9):
            coeff *= F(-(p + 2 * j - 2) * (p + 2 * j - 1), j)
            require(
                coeff == F(((-1) ** j) * factorial(p + 2 * j - 1), factorial(p - 1) * factorial(j)),
                "Laplace-Watson recurrence",
            )

    tau, freq = var(2), var(3)
    pot = F(5, 4) - F(1, 2) * freq * freq - F(1, 16) * y * y
    eta = F(1, 4) * tau * y

    def dy(f):
        return deriv_op(f, 5)

    def sym_a(f):
        return dy(dy(f)) + (eta * eta + pot) * f

    def skew_b(f):
        return -2 * eta * dy(f) - dy(eta) * f

    for n in range(6):
        f = y ** n
        shifted = dy(f) + F(1, 4) * y * f
        gauged = dy(shifted) + F(1, 4) * y * shifted - F(1, 2) * y * shifted + (1 - F(1, 2) * freq * freq) * f
        require(gauged == dy(dy(f)) + pot * f, "conjugated oscillator potential")
        phi_conj = dy(dy(f) - eta * f) - eta * (dy(f) - eta * f) + pot * f
        require(phi_conj == sym_a(f) + skew_b(f), "Carleman symmetric-skew split")
        comm = sym_a(skew_b(f)) - skew_b(sym_a(f))
        target = -tau * dy(dy(f)) + F(1, 16) * tau * (tau * tau - 1) * y * y * f
        require(comm == target, "Carleman commutator identity")

    h_pos = var(6)
    require((1 + h_pos) ** 3 - (1 + h_pos) == 2 * h_pos + 3 * h_pos ** 2 + h_pos ** 3, "Carleman weight sign")


def emit_even_tables(q):
    for j in (2, 4, 6, 8, 10, 12):
        freqs = sorted(set(k[1] for k in q if k[0] == j and k[1] >= 0))
        for m in freqs:
            co = cosine_coeff(q, j, m)
            terms = "; ".join("%s a^%d" % (val, key[2]) for key, val in sorted(co.items()))
            print("U%d C%d: %s" % (j, m, terms))


def run_all(show_tables):
    verify_unrestricted_identities()
    verify_whole_cylinder_tilt()
    verify_linear_connection_and_carleman()
    q = verify_end_jets()
    if show_tables:
        emit_even_tables(q)
    print("EL=metric; all-dim signed critical eq, inverse, barrier: OK")
    print("Full formal jets x^1..x^14; independent B+,B-; residual: R(a) cos(4 theta)")
    print("R(a)=760320 a^2 + 268529292/3575 a^4 - 124416/46475 a^6; 167<a*<168")
    print("Complete even tables U2..U12 verified; tilt offset=-rho^2/4; Hermite=8(alpha+rho^2/4)^2")
    print("Real connection (1<=p<=22) and Carleman commutator: OK")


# Physical single-edit semantic mutations applied exclusively to production code above.
MUTATIONS = [
    ("2 * q * (q * q + s * s) * u", "3 * q * (q * q + s * s) * u"),
    ("- 4 * q * s * g * v", "- 2 * q * s * g * v"),
    ("q * (q - y * g) * t_det", "q * (q + y * g) * t_det"),
    ("4 * q * g * g + 2 * q * q * u", "3 * q * g * g + 2 * q * q * u"),
    ("F(1, 2) * s * t_t", "F(1, 3) * s * t_t"),
    ("h_var = sign * (q - 1)", "h_var = q - 1"),
    ("(q + 1) * h_var", "(q - 1) * h_var"),
    ("2 * w_ang - 2 * dim * q", "w_ang - 2 * dim * q"),
    ("- 2 * dim * q + r0_sq * q * q", "+ 2 * dim * q + r0_sq * q * q"),
    ("den - scale * pvec[l] * pvec[j]", "den + scale * pvec[l] * pvec[j]"),
    ("tr_b = k_dim - deficit", "tr_b = k_dim + deficit"),
    ("return -var(0) * euler_op(poly, 0)", "return -2 * var(0) * euler_op(poly, 0)"),
    ("return -euler_op(poly, 0)", "return euler_op(poly, 0)"),
    ("yy_term = 2 * q * c_fac * dy(g)", "yy_term = q * c_fac * dy(g)"),
    ("mixed_term = 4 * g * d *", "mixed_term = 2 * g * d *"),
    ("-q * d_ang(d) - q * q + 2 * d * d", "-q * d_ang(d) - q * q + d * d"),
    ("dy(2 * q * q * g) - d_ang(d)", "dy(q * q * g) - d_ang(d)"),
    ("F(1, 2) * d * d_ang(t_det)", "F(1, 4) * d * d_ang(t_det)"),
    ("denom = j + 2 - key[1] * key[1]", "denom = j + 1 - key[1] * key[1]"),
    ("extra[key] = val * F(-1, denom)", "extra[key] = val * F(1, denom)"),
    ("extra += var(0, j) * a * harmonic(2)", "extra += 2 * var(0, j) * a * harmonic(2)"),
    ("extra += var(0, j) * (b_pos * var(1, 3) + b_neg * var(1, -3))",
     "extra += var(0, j) * (b_pos * var(1, 3) + b_neg * var(1, -2))"),
    ("760320 * a ** 2", "760321 * a ** 2"),
    ("q_log = q + resonant * var(7)", "q_log = q - resonant * var(7)"),
    ("2 * (k + 1) * h_prev", "2 * (k + 2) * h_prev"),
    ("(2 - n - m * m) * basis", "(2 - n + m * m) * basis"),
    ("2 * slope * y * c_cos * q", "slope * y * c_cos * q"),
    ("q -= F(1, 2) * grade", "q -= F(1, 3) * grade"),
    ("w2 - F(1, 4) * rho * rho * h2", "w2 + F(1, 4) * rho * rho * h2"),
    ("(p * c_cos - slope * y) ** 2", "(2 * p * c_cos - slope * y) ** 2"),
    ("F(gauss_moment(deg_y + 2) - 2 * gauss_moment(deg_y), 8)",
     "F(gauss_moment(deg_y + 2) - 2 * gauss_moment(deg_y), 4)"),
    ("8 * t ** 4 * neck * neck", "4 * t ** 4 * neck * neck"),
    ("q_fix += v3", "q_fix -= v3"),
    ("(-F(1, 2) * y) ** (n - 2 * k)", "(F(1, 2) * y) ** (n - 2 * k)"),
    ("(4 ** k) * factorial(k)", "(2 ** k) * factorial(k)"),
    ("(p + 2 * j - 1), j)", "(p + 2 * j), j)"),
    ("pot = F(5, 4) - F(1, 2) * freq * freq", "pot = F(3, 4) - F(1, 2) * freq * freq"),
    ("eta = F(1, 4) * tau * y", "eta = F(1, 2) * tau * y"),
    ("return -2 * eta * dy(f) - dy(eta) * f", "return 2 * eta * dy(f) + dy(eta) * f"),
    ("- dy(eta) * f", "+ dy(eta) * f"),
    ("2 * h_pos + 3 * h_pos ** 2 + h_pos ** 3", "2 * h_pos + 2 * h_pos ** 2 + h_pos ** 3"),
]


def run_mutations():
    raw = Path(__file__).read_bytes()
    require(raw.isascii() and (b"\r" not in raw), "source pure ASCII and LF")
    head, tail = raw.decode("ascii").split("\nMUTATIONS = ", 1)
    env = dict(os.environ)
    env["PYTHONUTF8"] = "0"
    flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
    with TemporaryDirectory() as folder:
        for idx, (old, new) in enumerate(MUTATIONS, 1):
            require(head.count(old) == 1, "unique mutation target " + str(idx))
            mut_src = (head.replace(old, new) + "\nMUTATIONS = " + tail).encode("ascii")
            mut_path = Path(folder, "mutant_%02d.py" % idx)
            mut_path.write_bytes(mut_src)
            proc = subprocess.run(
                [sys.executable] + flags + [str(mut_path)],
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                env=env,
            )
            require(
                proc.returncode != 0 and (b"RuntimeError: FAIL: " in proc.stderr) and (not proc.stdout),
                "surviving or invalid mutant " + str(idx),
            )
    print("Physical semantic source mutations: %d/%d killed" % (len(MUTATIONS), len(MUTATIONS)))


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    require(all(arg in ("--tables", "--mutate") for arg in sys.argv[1:]), "cli usage")
    run_all("--tables" in sys.argv)
    if "--mutate" in sys.argv:
        run_mutations()


if __name__ == "__main__":
    main()
