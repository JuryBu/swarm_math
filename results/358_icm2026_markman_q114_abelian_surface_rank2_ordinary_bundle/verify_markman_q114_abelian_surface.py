"""Exact integer and symbolic verifier for the Markman ICM 2026 Q11.4 surface counterexample."""

import ast
from fractions import Fraction as F
from itertools import product
from math import comb, factorial
from pathlib import Path
import subprocess
import sys
import tempfile


class Mismatch(Exception):
    pass


def need(cond, tag):
    if not cond:
        raise Mismatch(tag)


class Poly:
    """Sparse exact arithmetic in Q[i, t, s] with i*i = -1 and formal conjugate s = conj(t)."""

    def __init__(self, x=0):
        if isinstance(x, Poly):
            self.d = x.d.copy()
        elif isinstance(x, dict):
            self.d = {k: F(v) for k, v in x.items() if v}
        else:
            self.d = {(0, 0, 0): F(x)} if x else {}

    def __add__(self, other):
        out = self.d.copy()
        for k, v in Poly(other).d.items():
            out[k] = out.get(k, 0) + v
        return Poly(out)

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.d.items()})

    def __sub__(self, other):
        return self + (-Poly(other))

    def __rsub__(self, other):
        return Poly(other) + (-self)

    def __mul__(self, other):
        out = {}
        for (x, y, z), a in self.d.items():
            for (u, v, w), b in Poly(other).d.items():
                ix = z + w
                k = (x + u, y + v, ix % 2)
                coeff = -a * b if ix == 2 else a * b
                out[k] = out.get(k, 0) + coeff
        return Poly(out)

    __rmul__ = __mul__

    def __eq__(self, other):
        return self.d == Poly(other).d

    def conj(self):
        return Poly({(v, u, k): (-c if k else c) for (u, v, k), c in self.d.items()})


def tr(m):
    return [list(c) for c in zip(*m)]


def mm(a, b):
    return [[sum(x * y for x, y in zip(r, c)) for c in zip(*b)] for r in a]


def scaled(m, s):
    return [[v * s for v in row] for row in m]


def symp_form(weights, u, v):
    return sum(h * (u[j] * v[j + 1] - u[j + 1] * v[j]) for j, h in zip((0, 2), weights))  # m01


def hkr_dims(g):
    top = comb(g, 2)
    mid = g * g  # m02
    sr_rows = sum(comb(g, p) * comb(g, p + 2) for p in range(g - 1))  # m03
    return (top, mid, top, sr_rows)


def deg_conv(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for k, x in enumerate(a):
        for j, y in enumerate(b):
            out[j + k] += x * y
    return tuple(out)


def elliptic_cohom(d):
    return (max(0, d), max(0, -d))


def check_hkr_and_surface_bundle():
    need(hkr_dims(1) == (0, 1, 0, 0), "hkr-curve")
    got_hkr = [hkr_dims(g) for g in (2, 3, 4)]
    need(got_hkr == [(1, 4, 1, 1), (3, 9, 3, 6), (6, 16, 6, 28)], "hkr-dims")

    pos = deg_conv(elliptic_cohom(1), elliptic_cohom(1))  # m04
    neg = deg_conv(elliptic_cohom(-1), elliptic_cohom(-1))  # m05
    sq = deg_conv(elliptic_cohom(2), elliptic_cohom(2))  # m06
    need(pos == (1, 0, 0) and neg == (0, 0, 1) and sq == (4, 0, 0), "kunneth")

    point = (1, 0, 0)  # m07
    q_cohom = tuple(neg[k] + (point[k - 1] if k else 0) for k in range(3))
    fm_ranks = tuple(a + b for a, b in zip(pos, q_cohom))
    need(q_cohom == (0, 1, 1) and fm_ranks == (1, 1, 1), "three-lines")

    # Basis (1, e1, e2, e1*e2) with e1*e2 = [p].
    ch_l = (1, 1, 1, 1)
    ch_linv = (1, -1, -1, 1)
    ch_pt = (0, 0, 0, 1)  # m08
    ch_e = tuple(a + b - c for a, b, c in zip(ch_l, ch_linv, ch_pt))
    need(ch_e == (2, 0, 0, 1), "chern")

    # Intersection pairing against h = e1 + 2*e2 on (e1, e2).
    slope_l = ch_l[1] * 2 + ch_l[2] * 1  # m09
    slope_e = ch_e[1] * 2 + ch_e[2] * 1
    need(slope_l == 3 and slope_e == 0 and slope_l > slope_e, "slope-destab")

    r, c1_x, c1_y, ch2 = ch_e
    c2 = -ch2  # m10
    chi_ee = 2 * r * ch2 - 2 * c1_x * c1_y  # m11
    dim_j = sq[0]
    dim_end = 1 + dim_j  # m12
    dim_ext1 = 2 * dim_end - chi_ee  # m13
    need((c2, dim_j, dim_end, dim_ext1, dim_end) == (-1, 4, 5, 6, 5), "ext-dims")

    # Full HKR contraction sigma*e(z, v1..v4, pi) = 2*z + pi_|[p].
    eval_trace = (r, c1_x, c1_y, 0, 0, ch2)  # m14
    need(eval_trace == (2, 0, 0, 0, 0, 1), "eval-trace")
    mixed_ker = (1, 0, 0, 0, 0, -2)  # m15
    need(sum(a * b for a, b in zip(eval_trace, mixed_ker)) == 0, "mixed-ker")
    need(mixed_ker[0] != 0 and mixed_ker[5] != 0, "mixed-nontrivial")
    return "PASS hkr_and_surface_bundle"


def check_polarized_disc_and_periods():
    i = Poly({(0, 0, 1): 1})
    t = Poly({(1, 0, 0): 1})
    s = t.conj()
    need(i * i == -1 and s == Poly({(0, 1, 0): 1}), "poly-ring")

    # Alternating verification on all 256 binary vector pairs.
    for u_bin in product((0, 1), repeat=4):
        for v_bin in product((0, 1), repeat=4):
            need(symp_form((2, 5), u_bin, v_bin) == -symp_form((2, 5), v_bin, u_bin), "alt-form")

    z1 = [1, -i, 0, 0]
    zb1 = [1, i, 0, 0]
    c_orient = symp_form((1, 0), z1, zb1)
    need(c_orient == 2 * i, "orient-const")

    u = [1, i, t, -i * t]  # m16
    v = [2 * t, -2 * i * t, 1, i]  # m17
    h_pol = (1, 2)  # m18
    need(symp_form(h_pol, u, v) == 0, "riemann-1")
    need(symp_form((1, 4), u, v) == 2 * c_orient * t, "hodge-leave")

    basis = (u, v)
    herm = [[i * symp_form(h_pol, x, [Poly(k).conj() for k in y]) for y in basis] for x in basis]  # m19
    delta = 1 - 2 * t * s
    need(herm == [[2 * delta, 0], [0, 4 * delta]], "riemann-2")

    # Transversality U intersect conj(U) = 0 for 2*|t|^2 < 1 via M * conj(M) = 2*t*s*I_2.
    m_mat = [[Poly(0), 2 * t], [t, Poly(0)]]
    m_conj = [[x.conj() for x in row] for row in m_mat]
    need(mm(m_mat, m_conj) == [[2 * t * s, Poly(0)], [Poly(0), 2 * t * s]], "transversal")

    # Normalized period matrix tau = A^{-1} B and weighted symmetry D_h * tau.
    aa = [[Poly(1), -2 * t], [-t, Poly(1)]]  # m20
    bb = [[i, 2 * i * t], [i * t, i]]  # m21
    det_a = aa[0][0] * aa[1][1] - aa[0][1] * aa[1][0]
    numer = [[i * (1 + 2 * t * t), 4 * i * t], [2 * i * t, i * (1 + 2 * t * t)]]  # m22
    need(det_a == 1 - 2 * t * t and mm(aa, numer) == scaled(bb, det_a), "period-tau")
    weighted = mm([[Poly(1), Poly(0)], [Poly(0), Poly(2)]], numer)
    need(weighted == tr(weighted), "weighted-sym")

    # Central fiber polarization isogeny lambda_h = lambda_l o ([1] x [2]).
    isog_scales = (1, 1, 2, 2)  # m23
    pull_s0 = (-isog_scales[0] * isog_scales[1], -isog_scales[2] * isog_scales[3])  # m24
    need(pull_s0 == (-1, -4) and symp_form(pull_s0, u, v) == -2 * c_orient * t, "isog-pull")

    # Check integer t samples directly in factored form (dividing out c_orient).
    for tv in range(-3, 4):
        u_fac = (0, tv, 1, 0)
        v_fac = (2 * tv, 0, 0, 1)
        val_h = sum(h_pol[k] * (u_fac[k] * v_fac[k + 2] - u_fac[k + 2] * v_fac[k]) for k in (0, 1))
        val_s0 = sum(pull_s0[k] * (u_fac[k] * v_fac[k + 2] - u_fac[k + 2] * v_fac[k]) for k in (0, 1))
        need(val_h == 0 and val_s0 == -2 * tv, "sample-eval")
    return "PASS polarized_disc_and_periods"


def jet(x0, x1, x2):
    return (F(x0), F(x1), F(x2))


def jet_add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def jet_neg(a):
    return tuple(-x for x in a)


def jet_mul(a, b, order):
    return tuple(sum(a[k] * b[j - k] for k in range(j + 1)) if j <= order else F(0) for j in range(3))  # m25


def inv_sqrt_unit(eta):
    # Inverse square root of 1 + eta in Q[t] mod t^3 for nilpotent eta = (0, e1, e2).
    one = jet(1, 0, 0)
    eta2 = jet_mul(eta, eta, 2)
    t1 = tuple(F(-1, 2) * x for x in eta)  # m26
    t2 = tuple(F(3, 8) * x for x in eta2)  # m27
    return jet_add(jet_add(one, t1), t2)


def check_truncated_bockstein_and_duality():
    zero = jet(0, 0, 0)
    one = jet(1, 0, 0)
    t_gen = jet(0, 1, 0)
    t2_gen = jet(0, 0, 1)
    need(jet_mul(t_gen, t_gen, 2) == t2_gen and jet_mul(t_gen, t_gen, 1) == zero, "jet-ring")
    need(jet_mul(t_gen, t2_gen, 2) == zero, "jet-cube")

    # Determinant square-root normalization and cocycle multiplicativity over R_2.
    etas = (jet(0, 2, -5), jet(0, F(-3, 4), F(7, 5)), jet(0, 0, 11))
    for e1 in etas:
        u1 = jet_add(one, e1)
        r1 = inv_sqrt_unit(e1)
        need(jet_mul(jet_mul(r1, r1, 2), u1, 2) == one, "det-norm")
        for e2 in etas:
            u2 = jet_add(one, e2)
            u12 = jet_mul(u1, u2, 2)
            e12 = jet_add(u12, jet_neg(one))
            r2 = inv_sqrt_unit(e2)
            r12 = inv_sqrt_unit(e12)
            need(jet_mul(r1, r2, 2) == r12, "det-cocycle")

    # Relative Serre duality cochain signs (-t*b^T, +t*a^T) under shift [2].
    a_val = F(3, 7)
    b_val = -a_val  # m28
    d0_base = jet(0, a_val, 0)
    d1_base = jet(0, b_val, 0)
    dual_pair = (jet_neg(d1_base), d0_base)  # m29
    need(b_val != 0 and dual_pair == (d0_base, jet_neg(d1_base)), "serre-signs")

    # First-order complex passes mod t^2; second-order fails mod t^3 for all (a', b').
    for ap in (F(0), F(1), F(-4, 7)):
        for bp in (F(0), F(-3), F(11, 3)):
            da = jet(0, a_val, ap)
            db = jet(0, b_val, bp)
            need(jet_mul(db, da, 1) == zero, "order1-ok")
            obs = jet_mul(db, da, 2)
            need(obs == jet(0, 0, a_val * b_val) and obs != zero, "order2-obs")

    # Contractible summand elimination over R_2 disguised by base change.
    x_chg = jet(3, 2, 1)
    y_chg = jet(-2, 1, 3)
    hidden = jet_add(da, jet_mul(x_chg, y_chg, 2))
    recovered = jet_add(hidden, jet_neg(jet_mul(x_chg, y_chg, 2)))
    tail = jet_neg(jet_mul(db, x_chg, 2))  # m30
    comp_a = jet_add(jet_mul(db, hidden, 2), jet_mul(tail, y_chg, 2))
    comp_b = jet_add(jet_mul(db, x_chg, 2), tail)
    need(recovered == da and (comp_a, comp_b) == (obs, zero), "elim-contractible")

    # Vanishing Bockstein a = 0 leaves H^0 free of rank 1 over R_1.
    unit_elem = jet(1, 2, 9)
    need(jet_mul(zero, unit_elem, 1) == zero and jet_mul(t_gen, unit_elem, 1) == t_gen, "h0-free")
    return "PASS truncated_bockstein_and_duality"


def spin_gram(q):
    # Coefficients of theta^k (not theta^k divided by k!) on a 4-fold with int(theta^4) = 24*delta.
    alpha = (F(1), F(0), -q * F(1, 2), F(0), q * q * F(1, 24))  # m31
    beta = (F(0), F(1), F(0), -q * F(1, 6), F(0))

    def pair(x, y):
        return factorial(4) * sum((-1 if k % 2 else 1) * x[k] * y[4 - k] for k in range(5))

    return (pair(alpha, alpha), pair(beta, beta), pair(alpha, beta))


def alt8(x, y):
    return sum(x[k] * y[k + 4] - x[k + 4] * y[k] for k in range(4))


def star_map(x):
    return [-7 * x[k] + x[k + 4] for k in range(4)] + [x[k] + 2 * x[k + 4] for k in range(4)]  # m32


def mod2_graph(w):
    a = w & 15
    b = w >> 4
    return (a ^ b) | (a << 4)  # m33


def check_high_dim_remark_invariants():
    for q in (F(1, 2), F(1), F(15)):
        need(spin_gram(q) == (8 * q * q, 8 * q, 0), "spin-gram")

    for i_idx, j_idx in product(range(8), repeat=2):
        x_vec = [int(i_idx == k) for k in range(8)]
        y_vec = [int(j_idx == k) for k in range(8)]
        need(alt8(star_map(x_vec), star_map(y_vec)) == -15 * alt8(x_vec, y_vec), "star-symp")
        need(star_map(x_vec)[j_idx] == star_map(y_vec)[i_idx], "star-sym")

    for w in range(1, 256):
        sw = mod2_graph(w)
        need((mod2_graph(sw) ^ sw ^ w) == 0, "mod2-cubic")
        need(sw != 0 and sw != w and not (w < 16 and sw == (w << 4)), "mod2-avoid")

    need(F(pow(2, 8) - 1, pow(2, 16) - 1) == F(1, 257), "lagrangian-ratio")

    # Translated HM partner derived fiber at (b, O_X): unshifted (0, 4), shifted [4] -> (-4, 0).
    unshifted_degs = (0, 4)
    shifted_degs = tuple(d - 4 for d in unshifted_degs)  # m34
    need(shifted_degs == (-4, 0) and len(set(shifted_degs)) == 2, "hm-shift")
    return "PASS high_dim_remark_invariants"


def execute_leaf():
    out = (
        check_hkr_and_surface_bundle(),
        check_polarized_disc_and_periods(),
        check_truncated_bockstein_and_duality(),
        check_high_dim_remark_invariants(),
    )
    for line in out:
        print(line)


MUTANTS = (
    ("m01", "- u[j + 1] * v[j]", "+ u[j + 1] * v[j]", "alt-form"),
    ("m02", "g * g", "g + g", "hkr-curve"),
    ("m03", "p + 2)", "p + 1)", "hkr-dims"),
    ("m04", "elliptic_cohom(1), elliptic_cohom(1)", "elliptic_cohom(2), elliptic_cohom(1)", "kunneth"),
    ("m05", "elliptic_cohom(-1)", "elliptic_cohom(1)", "kunneth"),
    ("m06", "elliptic_cohom(2)", "elliptic_cohom(1)", "kunneth"),
    ("m07", "(1, 0, 0)", "(0, 1, 0)", "three-lines"),
    ("m08", "(0, 0, 0, 1)", "(0, 0, 0, 2)", "chern"),
    ("m09", "ch_l[1] * 2", "ch_l[1] * 1", "slope-destab"),
    ("m10", "-ch2", "ch2", "ext-dims"),
    ("m11", "2 * r * ch2", "3 * r * ch2", "ext-dims"),
    ("m12", "1 + dim_j", "2 + dim_j", "ext-dims"),
    ("m13", "2 * dim_end - chi_ee", "dim_end - chi_ee", "ext-dims"),
    ("m14", "0, ch2)", "0, -ch2)", "eval-trace"),
    ("m15", "0, -2)", "0, 2)", "mixed-ker"),
    ("m16", "t, -i * t", "2 * t, -2 * i * t", "riemann-1"),
    ("m17", "2 * t, -2 * i * t", "-2 * t, 2 * i * t", "riemann-1"),
    ("m18", "(1, 2)", "(1, 1)", "riemann-1"),
    ("m19", "[[i *", "[[-i *", "riemann-2"),
    ("m20", "-2 * t", "2 * t", "period-tau"),
    ("m21", "2 * i * t", "3 * i * t", "period-tau"),
    ("m22", "4 * i * t", "3 * i * t", "period-tau"),
    ("m23", "(1, 1, 2, 2)", "(1, 1, 2, 1)", "isog-pull"),
    ("m24", "-isog_scales[2]", "isog_scales[2]", "isog-pull"),
    ("m25", "j <= order", "j < order", "jet-ring"),
    ("m26", "F(-1, 2)", "F(1, 2)", "det-norm"),
    ("m27", "F(3, 8)", "F(1, 8)", "det-norm"),
    ("m28", "-a_val", "a_val", "serre-signs"),
    ("m29", "jet_neg(d1_base), d0_base", "jet_neg(d0_base), d1_base", "serre-signs"),
    ("m30", "jet_neg(jet_mul(db, x_chg, 2))", "jet_mul(db, x_chg, 2)", "elim-contractible"),
    ("m31", "F(1, 24)", "F(1, 12)", "spin-gram"),
    ("m32", "-7 * x[k]", "-6 * x[k]", "star-symp"),
    ("m33", "(a ^ b)", "(a & b)", "mod2-cubic"),
    ("m34", "d - 4", "d + 4", "hm-shift"),
)


def check_hygiene(raw):
    lf = bytes([10])
    cr = bytes([13])
    need(not raw.startswith(b"#!"), "no-shebang")
    need(raw.isascii() and cr not in raw and raw.endswith(lf), "ascii-lf")
    need(max(map(len, raw.splitlines())) <= 115, "line-width")
    banned = (
        bytes([47]),
        bytes([92]),
        bytes([42, 42]),
        bytes([102, 108, 111, 97, 116]),
        bytes([97, 115, 115, 101, 114, 116]),
        bytes([98, 105, 116, 95, 99, 111, 117, 110, 116]),
    )
    for tok in banned:
        need(tok not in raw, "banned-bytes")
    allowed = (int, str, bytes, bool, type(None))
    for node in ast.walk(ast.parse(raw)):
        need(not isinstance(node, (ast.Assert, ast.Div, ast.FloorDiv, ast.Pow)), "banned-ast")
        if isinstance(node, ast.Constant):
            need(type(node.value) in allowed, "const-type")


def run_both_modes(script_path):
    outcomes = []
    for opt in ([], ["-O"]):
        cmd = [sys.executable, "-B", "-S"] + opt + [str(script_path), "--leaf"]
        cp = subprocess.run(cmd, capture_output=True, check=False, timeout=30)
        outcomes.append((cp.returncode, cp.stdout, cp.stderr))
    need(outcomes[0] == outcomes[1], "mode-parity")
    return outcomes[0]


def run_harness():
    here = Path(__file__)
    raw = here.read_bytes()
    check_hygiene(raw)
    lines = raw.decode("ascii").splitlines()
    rc, out, err = run_both_modes(here)
    expected_lines = [
        b"PASS hkr_and_surface_bundle",
        b"PASS polarized_disc_and_periods",
        b"PASS truncated_bockstein_and_duality",
        b"PASS high_dim_remark_invariants",
        b"",
    ]
    expected_out = bytes([10]).join(expected_lines)
    need((rc, out, err) == (0, expected_out, b""), "baseline")
    with tempfile.TemporaryDirectory() as tmp:
        for mid, old, new, tag in MUTANTS:
            mut_lines = lines.copy()
            hits = [idx for idx, line in enumerate(mut_lines) if line.endswith("  # " + mid)]
            need(len(hits) == 1 and old in mut_lines[hits[0]], "site-" + mid)
            mut_lines[hits[0]] = mut_lines[hits[0]].replace(old, new, 1)
            target = Path(tmp).joinpath(mid + ".py")
            target.write_bytes((chr(10).join(mut_lines) + chr(10)).encode("ascii"))
            mrc, mout, merr = run_both_modes(target)
            want_err = ("FAIL " + tag + chr(10)).encode("ascii")
            need(mrc == 23 and mout == b"" and merr == want_err, "survived-" + mid)
    print(expected_out.decode("ascii"), end="")
    print("PASS " + str(len(MUTANTS)) + " physical source mutants killed in both -B -S and -B -S -O modes")


def main():
    sys.stdout.reconfigure(encoding="ascii", newline=chr(10))
    try:
        if sys.argv[1:] == ["--leaf"]:
            execute_leaf()
        elif not sys.argv[1:]:
            run_harness()
        else:
            raise Mismatch("arguments")
    except Mismatch as exc:
        sys.stderr.buffer.write(("FAIL " + str(exc) + chr(10)).encode("ascii"))
        return 23
    return 0


if __name__ == "__main__":
    sys.exit(main())
