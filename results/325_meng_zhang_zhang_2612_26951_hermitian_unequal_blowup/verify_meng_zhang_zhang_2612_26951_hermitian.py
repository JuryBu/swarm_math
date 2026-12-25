"""Independent exact verifier for Meng-Zhang-Zhang 2612.26951v1 Section 7 Hermitian blow-ups."""
import itertools
import math
import os
import pathlib
import subprocess
import sys
import tempfile


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


def ipow(base, exp):
    res = 1
    for _ in range(exp):
        res *= base
    return res


class LaurentPoly:
    """Sparse exact polynomial in Z[a, b, c, d, X, z, z^-1]."""

    def __init__(self, terms=0):
        if not terms:
            self.d = {}
        elif isinstance(terms, dict):
            self.d = {k: v for k, v in terms.items() if v}
        else:
            self.d = {(0, 0, 0, 0, 0, 0): int(terms)}

    def __add__(self, other):
        if not isinstance(other, LaurentPoly):
            other = LaurentPoly(other)
        out = dict(self.d)
        for k, v in other.d.items():
            nv = out.get(k, 0) + v
            if nv:
                out[k] = nv
            elif k in out:
                del out[k]
        return LaurentPoly(out)

    __radd__ = __add__

    def __neg__(self):
        return LaurentPoly({k: -v for k, v in self.d.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        if not isinstance(other, LaurentPoly):
            other = LaurentPoly(other)
        out = {}
        for k1, v1 in self.d.items():
            for k2, v2 in other.d.items():
                kk = (k1[0] + k2[0], k1[1] + k2[1], k1[2] + k2[2],
                      k1[3] + k2[3], k1[4] + k2[4], k1[5] + k2[5])
                out[kk] = out.get(kk, 0) + v1 * v2
        return LaurentPoly(out)

    __rmul__ = __mul__

    def __eq__(self, other):
        if not isinstance(other, LaurentPoly):
            other = LaurentPoly(other)
        return self.d == other.d


def pvar(idx, power=1):
    return LaurentPoly({tuple(power if j == idx else 0 for j in range(6)): 1})


def det4(mat):
    total = LaurentPoly(0)
    for perm in itertools.permutations(range(4)):
        inv = 0
        for i in range(4):
            for j in range(i + 1, 4):
                if perm[i] > perm[j]:
                    inv += 1
        term = LaurentPoly(1 if inv % 2 == 0 else -1)
        for i in range(4):
            term = term * mat[i][perm[i]]
        total = total + term
    return total


VA, VB, VC, VD, VX, VZ = (pvar(i) for i in range(6))
VW = pvar(5, -1)


def char_poly(s_mask, k_mask, comp):
    sizes = (VA, VB, VC, VD)
    edges = [[0] * 4 for _ in range(4)]
    for i in range(4):
        edges[i][(i + 1) % 4] = 1
    edges[0][2] = s_mask & 1
    edges[2][0] = s_mask >> 1
    edges[1][3] = k_mask & 1
    edges[3][1] = k_mask >> 1
    mat = []
    weights = (LaurentPoly(0), VZ, VW, LaurentPoly(1))
    for i in range(4):
        row = []
        for j in range(4):
            if i == j:
                row.append(VX - sizes[i] if comp else VX)
            else:
                mk = (edges[i][j] + 2 * edges[j][i]) ^ (3 if comp else 0)
                row.append(-sizes[j] * weights[mk])
        mat.append(row)
    return det4(mat)


def target_diff(s_mask, k_mask, comp, b_sym, d_sym):
    t = VZ + VW
    g = d_sym * (1 + t) + b_sym * (1 - t - t * t)
    phi = t * (b_sym * (3 - t * t) - d_sym)
    j = 0 if k_mask == 0 else (1 if k_mask == 3 else 2)
    if not comp:
        if s_mask == 0:
            c0 = (LaurentPoly(0), 2 * t - 1, t * t - 1)[j]
            return -(VA * VC) * (VX * VX - phi * VX + b_sym * d_sym * c0)
        c1 = (LaurentPoly(0), LaurentPoly(2), t)[j]
        return (VA * VC) * (2 - t) * (b_sym * d_sym * c1 - VX * g)
    f_list = (4 - t * t, 2 - t * t, 2 + t - t * t)
    ff = f_list[j]
    if s_mask == 0:
        return (VA * VC) * (2 - t) * (b_sym * d_sym * ff - VX * g)
    extra = 1 if k_mask == 3 else 0
    return -(VA * VC) * (VX * VX - (b_sym + d_sym + phi) * VX + b_sym * d_sym * (extra + t * ff))


def eval_critical_univar(poly, vals):
    # Reduce z modulo z^2 - z + 1 = 0 (z^6 = 1)
    q_tab = ((1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1))
    acc = [[0, 0] for _ in range(5)]
    for (ea, eb, ec, ed, ex, ez), coef in poly.d.items():
        val = coef * ipow(vals[0], ea) * ipow(vals[1], eb) * ipow(vals[2], ec) * ipow(vals[3], ed)
        r0, r1 = q_tab[ez % 6]
        acc[ex][0] += val * r0
        acc[ex][1] += val * r1
    require(all(im == 0 for _, im in acc), "real_quartic")
    return [re for re, _ in acc]


def poly_above_root(coeffs, num, den):
    # Check all coefficients of p(num over den + y) are strictly positive using pure integers
    for j in range(5):
        s = 0
        for k in range(j, 5):
            s += coeffs[k] * math.comb(k, j) * ipow(num, k - j) * ipow(den, 4 - k)
        if s <= 0:
            return False
    return True


def dyadic_bracket(coeffs):
    # Exact dyadic bisection at denominator 2^18 = 262144 (lo = 0, hi = 128)
    lo_num, hi_num, den = 0, 128, 1
    require(poly_above_root(coeffs, hi_num, den) and not poly_above_root(coeffs, lo_num, den), "init_brk")
    for _ in range(25):
        lo_num *= 2
        hi_num *= 2
        den *= 2
        mid_num = (lo_num + hi_num) >> 1
        if poly_above_root(coeffs, mid_num, den):
            hi_num = mid_num
        else:
            lo_num = mid_num
    return lo_num, hi_num, den


def check_core():
    # 1) All 32 unmerged Laurent polynomial identities
    checked = 0
    for sig, comp, s_mask, k_mask in itertools.product((1, 2), (False, True), (0, 3), range(4)):
        p_in = char_poly(s_mask, k_mask, comp)
        p_out = char_poly(sig, k_mask, comp)
        b_sym, d_sym = (VB, VD) if sig == 2 else (VD, VB)
        require(p_out - p_in == target_diff(s_mask, k_mask, comp, b_sym, d_sym), "diff32_" + str(checked))
        checked += 1
    require(checked == 32, "count32")

    # 2) Exact symbolic critical-state identity h^4 * D * p(lambda*) == bd * [...]
    h = 2 * VD - VB
    num_l = 2 * VB * VD
    disc = 8 * VB * VD - VB * VB - 4 * VD * VD
    q_poly = -(VB * VB * VB) + 6 * VB * VB * VD + 12 * VB * VD * VD - 8 * VD * VD * VD
    rhs = VB * VD * (4 * VB * VB * VD * VD * disc * disc - 6 * VB * VB * VD * h * h * disc * (VA + VC)
                     - 2 * h * h * (VB - VD) * q_poly * VA * VC)
    re_tab = (1, 0, -1, -1, 0, 1)
    im_tab = (0, 1, 1, 0, -1, -1)
    val_re = LaurentPoly(0)
    val_im = LaurentPoly(0)
    for (ea, eb, ec, ed, ex, ez), coef in char_poly(3, 3, False).d.items():
        mon = LaurentPoly({(ea, eb, ec, ed, 0, 0): coef}) * ipow(num_l, ex) * ipow(h, 4 - ex)
        val_re = val_re + re_tab[ez % 6] * mon
        val_im = val_im + im_tab[ez % 6] * mon
    require(val_im == LaurentPoly(0) and val_re * disc == rhs, "crit_identity")

    # 3) Exact same-sum separation for (1,3,26,2) vs (13,3,14,2) at critical state
    p1_in = eval_critical_univar(char_poly(3, 3, False), (1, 3, 26, 2))
    p1_out = eval_critical_univar(char_poly(2, 3, False), (1, 3, 26, 2))
    require(p1_in == [0, 292, -167, 0, 1] and p1_out == [312, 266, -167, 0, 1], "poly_1_26")
    b1_in = dyadic_bracket(p1_in)
    b1_out = dyadic_bracket(p1_out)
    require(b1_in[0] > b1_out[1], "strict_dec_1_26")

    p2_in = eval_critical_univar(char_poly(3, 3, False), (13, 3, 14, 2))
    p2_out = eval_critical_univar(char_poly(2, 3, False), (13, 3, 14, 2))
    require(p2_in == [0, 1072, -323, 0, 1] and p2_out == [2184, 890, -323, 0, 1], "poly_13_14")
    # Exact root 16 for p2_in
    require(sum(p2_in[k] * ipow(16, k) for k in range(5)) == 0, "exact_root_16")
    b2_in = dyadic_bracket(p2_in)
    b2_out = dyadic_bracket(p2_out)
    require(b2_out[0] > b2_in[1], "strict_inc_13_14")

    # 4) Exact integer check of scalar repair counterexample: at t = -4 over 5, 1 + t*(2 - t^2) = -11 over 125
    # Multiply by 5^3 = 125: 125 + (-4)*(2*25 - 16) = 125 - 136 = -11
    require(125 + (-4) * (2 * 25 - 16) == -11, "scalar_repair_neg")
    return checked, (b1_in[0], b1_out[1]), (b2_in[1], b2_out[0])


MUTANTS = [
    ("phi = t * (b_sym * (3 - t * t) - d_sym)", "phi = t * (b_sym * (3 - t * t) + d_sym)"),
    ("return (VA * VC) * (2 - t) * (b_sym * d_sym * ff - VX * g)",
     "return (VA * VC) * (2 + t) * (b_sym * d_sym * ff - VX * g)"),
    ("b_sym, d_sym = (VB, VD) if sig == 2 else (VD, VB)",
     "b_sym, d_sym = (VD, VB) if sig == 2 else (VB, VD)"),
    ("disc = 8 * VB * VD - VB * VB - 4 * VD * VD", "disc = 8 * VB * VD - VB * VB - 3 * VD * VD"),
    ("require(b1_in[0] > b1_out[1]", "require(b1_in[0] < b1_out[1]"),
    ("require(125 + (-4) * (2 * 25 - 16) == -11", "require(125 + (-4) * (2 * 25 - 16) == 11"),
]


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if len(sys.argv) == 2 and sys.argv[1] == "--probe":
        try:
            check_core()
        except ValueError:
            print("SEMANTIC_REJECT")
            return 19
        return 0
    res = check_core()
    src = pathlib.Path(__file__).read_bytes().decode("ascii")
    head, tail = src.split(chr(10) + "MUTANTS = [", 1)
    killed = 0
    with tempfile.TemporaryDirectory() as tmp:
        for idx, (old, new) in enumerate(MUTANTS):
            require(head.count(old) == 1 and old != new, "anchor_" + str(idx))
            mut = head.replace(old, new) + chr(10) + "MUTANTS = [" + tail
            f = pathlib.Path(tmp).joinpath("m" + str(idx) + ".py")
            f.write_bytes(mut.encode("ascii"))
            for fl in ([], ["-O"]):
                r = subprocess.run([sys.executable, "-B", "-S"] + fl + [os.fspath(f), "--probe"],
                                   capture_output=True, timeout=60)
                require((r.returncode, r.stdout, r.stderr) == (19, b"SEMANTIC_REJECT" + bytes([10]), b""),
                        "survivor_" + str(idx))
            killed += 1
    print("Meng-Zhang-Zhang 2612.26951v1 Sec 7 Hermitian blow-up OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
